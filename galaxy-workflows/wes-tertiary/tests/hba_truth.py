#!/usr/bin/env python3
"""Alpha-globin genotypes of 1000 Genomes samples from their ONT long reads (truth for hba_eval.py).

Source: the 1KG-ONT-Vienna panel (Schloissnig et al., Nature 2025; 1,019 samples, hg38 CRAMs at
ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1KG_ONT_VIENNA/hg38/). Each CRAM is read remotely over the
alpha-globin cluster (chr16:140,000-200,000) only.

Alleles present. Every read with MAPQ >= 20 whose alignment (with its supplementary pieces, SA tag) covers
LEFT..RIGHT around the HBA2-HBA1 block is named by the large deletions or insertions inside the block:
  aa       no deletion or insertion over 2 kb                              2 alpha genes
  -a3.7    a 3.6-4.0 kb deletion over HBA2-HBA1 (rightward crossover)       1
  -a4.2    a 4.0-4.5 kb deletion over HBA2-HBA1 (leftward crossover)        1
  aaa      a 3.6-4.5 kb insertion (anti-3.7 / anti-4.2 triplication)       3
  --       a deletion of over 10 kb covering both genes (--SEA, --MED, ...)  0
  other    any other large event
(the aligner places breakpoints anywhere inside the homologous boxes, so the size names the allele).
A read of a deleted chromosome needs less read length to cover the window, so the counts are divided by SPAN_BIAS
(the relative chance of covering it at a typical read length). Two alleles when the second has at least TYPE_MIN
reads and HET_SHARE of the corrected count; one allele twice when no other allele has a read (at least HOM_READS[0]
reads) or one read (at least HOM_READS[1]); otherwise no truth.
Depth check. The reads covering a point of HBA2 and of HBA1 (outside a large deletion of the read) against the
median over four flank points give the share of alpha genes lost: 0.25 per -a, 0.5 per -- (an aaa triplication is
not on the reference and loses nothing). With about 17 reads per point this is too noisy to tell 3 genes from 4,
so it only removes genotypes more than TOLERANCE away (such as --/-- from a deletion read excess).
A sample is also left without truth with fewer than MIN_READS reads over the window, with 'other' reads at MINOR or
more, or with more than two alleles in TYPE_MIN reads.
History: a first rule took the alleles from raw read shares (it called two healthy adults --/--); a second decided
zygosity from depth within 0.15 (it left 349 of 966 without truth). Both were replaced before any exome was scored.

    hba_truth.py measure --samples ids.txt --reference GRCh38.fa --cache ont.jsonl [--jobs 8]
    hba_truth.py genotype --cache ont.jsonl --out truth.tsv
    hba_truth.py explain --bam slice.bam
"""
import argparse
import collections
import itertools
import json
import multiprocessing
import os
import re
import statistics
import subprocess
import tempfile

ONT = "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1KG_ONT_VIENNA/hg38/{s}.hg38.cram"
REGION = "chr16:140000-200000"
HBA2 = (172876, 173710)
HBA1 = (176680, 177522)
LEFT, RIGHT = 171000, 178500          # a read must cover LEFT..RIGHT to name an allele
NEAR = (140000, 200000)               # supplementary pieces elsewhere are ignored
GENE_POINTS = (173300, 177100)        # HBA2 and HBA1
FLANK_POINTS = (145000, 158000, 186000, 195000)   # outside segmental duplications
MIN_READS = 4
TYPE_MIN = 2
MINOR = 0.25
HET_SHARE = 0.2                       # share (after SPAN_BIAS) of the second allele for a heterozygote
HOM_READS = (6, 10)                   # reads for a homozygote with 0 / 1 read of another allele
TOLERANCE = 0.5                       # depth: a gross check only (sd 0.24 in people whose reads are all aa)
# relative chance that a read of a typical panel length (~20 kb) covers the window on each allele:
# (L - window on the allele) / (L - window on aa), window 7.5 kb on aa
SPAN_BIAS = {"aa": 1.0, "-a3.7": 1.3, "-a4.2": 1.34, "aaa": 0.7, "--": 1.6}
COPIES = {"aa": 2, "-a3.7": 1, "-a4.2": 1, "aaa": 3, "--": 0}
LOSS = {"aa": 0.0, "aaa": 0.0, "-a3.7": 0.25, "-a4.2": 0.25, "--": 0.5}
CIG = re.compile(r"(\d+)([MIDNSHP=X])")


def pieces(rec):
    """(ref start, cigar) of the primary alignment and its supplementary pieces near the cluster."""
    out = [(int(rec[3]), rec[5])]
    for tag in rec[11:]:
        if tag.startswith("SA:Z:"):
            for p in tag[5:].rstrip(";").split(";"):
                chrom, pos, _strand, cig, mapq, _nm = p.split(",")
                if chrom == "chr16" and int(mapq) >= 20 and NEAR[0] <= int(pos) <= NEAR[1]:
                    out.append((int(pos), cig))
    return out


def events(pos, cig):
    """Reference span and large (> 2 kb) deletions / insertions of one alignment piece."""
    ref = pos
    ev = []
    for n, op in CIG.findall(cig):
        n = int(n)
        if op in "DN":
            if n > 2000:
                ev.append(("D", ref, ref + n))
            ref += n
        elif op in "M=X":
            ref += n
        elif op == "I" and n > 2000:
            ev.append(("I", ref, n))
    return pos, ref, ev


def parts_of(rec):
    return sorted(events(p, c) for p, c in pieces(rec))


def covers(parts, x):
    """True when an aligned piece covers x outside its large deletions."""
    return any(a <= x < b and not any(e[0] == "D" and e[1] <= x < e[2] for e in ev) for a, b, ev in parts)


def classify(parts):
    lo = min(p[0] for p in parts)
    hi = max(p[1] for p in parts)
    if lo > LEFT or hi < RIGHT:
        return None
    ev = [e for p in parts for e in p[2]]
    for (a, b, _), (c, d, _) in zip(parts, parts[1:]):       # gap between split pieces = deletion
        if c - b > 2000:
            ev.append(("D", b, c))
    ev = [e for e in ev if e[0] == "I" and LEFT < e[1] < RIGHT
          or e[0] == "D" and e[1] < HBA1[1] and e[2] > HBA2[0]]
    if not ev:
        return "aa"
    if len(ev) > 1:
        return "other"
    kind, a, b = ev[0]
    if kind == "I":
        return "aaa" if 3600 <= b <= 4500 else "other"
    size = b - a
    if size > 10000 and a < HBA2[0] and b > HBA1[1]:
        return "--"
    if 3600 <= size < 4000:
        return "-a3.7"
    if 4000 <= size <= 4500:
        return "-a4.2"
    return "other"


def summarise(recs):
    counts = collections.Counter()
    depth = collections.Counter()
    for rec in recs:
        parts = parts_of(rec)
        c = classify(parts)
        if c:
            counts[c] += 1
        for x in GENE_POINTS + FLANK_POINTS:
            if covers(parts, x):
                depth[str(x)] += 1
    return counts, depth


def genotype(counts, depth):
    """(genotype, observed loss, why not)."""
    n = sum(counts.values())
    if n < MIN_READS:
        return None, None, "too few reads over the window"
    if counts.get("other", 0) >= MINOR * n:
        return None, None, "unclassified event"
    flank = statistics.median(depth.get(str(x), 0) for x in FLANK_POINTS)
    if flank < 4:
        return None, None, "too little flank depth"
    loss = 1 - sum(depth.get(str(x), 0) for x in GENE_POINTS) / (2 * flank)
    if sum(1 for a, c in counts.items() if a != "other" and c >= TYPE_MIN) > 2:
        return None, round(loss, 3), "more than two alleles seen"
    corr = {a: c / SPAN_BIAS[a] for a, c in counts.items() if a != "other" and c}
    ranked = sorted(corr, key=lambda a: -corr[a])
    first = ranked[0]
    second = ranked[1] if len(ranked) > 1 else None
    c2 = counts[second] if second else 0
    if second and c2 >= TYPE_MIN and corr[second] / sum(corr.values()) >= HET_SHARE:
        best = (first, second)
    elif c2 == 0 and n >= HOM_READS[0] or c2 == 1 and n >= HOM_READS[1]:
        best = (first, first)
    else:
        return None, round(loss, 3), "zygosity unclear from the reads"
    if abs(LOSS[best[0]] + LOSS[best[1]] - loss) > TOLERANCE:
        return None, round(loss, 3), f"depth does not fit ({'/'.join(best)} expects loss " \
                                     f"{LOSS[best[0]] + LOSS[best[1]]:.2f})"
    return tuple(sorted(best, key=lambda a: -COPIES[a])), round(loss, 3), ""


def reads_of(bam):
    out = subprocess.run(["samtools", "view", "-q", "20", "-F", "0x904", bam, REGION], capture_output=True,
                         text=True, check=True).stdout
    return [l.split("\t") for l in out.splitlines()]


def measure_one(args):
    s, reference = args
    with tempfile.TemporaryDirectory() as d:
        bam = os.path.join(d, "s.bam")
        r = subprocess.run(["samtools", "view", "-T", reference, "-b", "-o", bam, ONT.format(s=s), REGION],
                           capture_output=True, text=True, cwd=d)
        if r.returncode:
            return {"sample": s, "error": r.stderr.strip()[-200:]}
        subprocess.run(["samtools", "index", bam], check=True)
        counts, depth = summarise(reads_of(bam))
    return {"sample": s, "counts": counts, "depth": depth}


def cmd_measure(a):
    samples = [l.split()[0] for l in open(a.samples) if l.strip()]
    done = set()
    if os.path.exists(a.cache):
        done = {j["sample"] for j in map(json.loads, open(a.cache)) if "error" not in j}
    todo = [(s, a.reference) for s in samples if s not in done]
    print(f"{len(done)} cached, {len(todo)} to measure", flush=True)
    with open(a.cache, "a") as f, multiprocessing.Pool(a.jobs) as pool:
        for j in pool.imap_unordered(measure_one, todo):
            f.write(json.dumps(j) + "\n")
            f.flush()


def cmd_genotype(a):
    n = collections.Counter()
    with open(a.out, "w") as f:
        for j in map(json.loads, open(a.cache)):
            if "error" in j:
                continue
            gt, loss, why = genotype(collections.Counter(j["counts"]), j["depth"])
            c = ",".join(f"{k}:{v}" for k, v in sorted(j["counts"].items()))
            if gt:
                f.write(f"{j['sample']}\t{gt[0]}/{gt[1]}\t{COPIES[gt[0]] + COPIES[gt[1]]}\t{c}\t{loss}\t\n")
                n["/".join(gt)] += 1
            else:
                f.write(f"{j['sample']}\t\t\t{c}\t{loss if loss is not None else ''}\t{why}\n")
                n["no truth: " + why.split(" (")[0]] += 1
    for k, v in n.most_common():
        print(f"{v}\t{k}")


def cmd_explain(a):
    for rec in reads_of(a.bam):
        parts = parts_of(rec)
        print(rec[0][:12], classify(parts), [(p[0], p[1], p[2]) for p in parts])


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest="cmd", required=True)
    c = sub.add_parser("measure")
    c.add_argument("--samples", required=True)
    c.add_argument("--reference", required=True)
    c.add_argument("--cache", required=True)
    c.add_argument("--jobs", type=int, default=8)
    c.set_defaults(func=cmd_measure)
    g = sub.add_parser("genotype")
    g.add_argument("--cache", required=True)
    g.add_argument("--out", required=True)
    g.set_defaults(func=cmd_genotype)
    e = sub.add_parser("explain")
    e.add_argument("--bam", required=True)
    e.set_defaults(func=cmd_explain)
    a = p.parse_args()
    a.func(a)


if __name__ == "__main__":
    main()
