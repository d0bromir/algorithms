#!/usr/bin/env python3
"""Gene copies and their disease alleles in genes with near-identical pseudogenes, from phased assemblies
(truth for paralog_eval.py).

Source: the HPRC release 2 assemblies (hifiasm, both haplotypes of each person), aligned to GRCh38 by the HPRC with
winnowmap (data_tables/annotation/alignments_to_ref/alignments_to_ref_grch38_winnowmap_hprc_r2_v1.1.index.csv).
Each haplotype's BAM is read remotely over the gene's window only.

Per haplotype: the contig whose alignment spans the whole window (both anchors, outside the duplicated blocks) is cut
between the anchors; a haplotype without one such contig (assembly break, split alignment) has no truth. Every copy
of the gene on that piece is found by aligning the reference gene (with 200 bp flanks) to it with minimap2
(asm20, secondaries kept; a copy needs CDS_COVER of the query aligned). For each ClinVar pathogenic or likely
pathogenic variant of the gene, each copy carries the alternate allele, the reference allele, or neither (the
sequence 10 bp either side decides, so indels are read as well as substitutions).
A copy is functional when it carries no such allele. A haplotype with no functional copy is a disease haplotype
(a carrier has one, an affected person two). The reference genome itself is measured the same way as a check:
the gene's own copy carries none and the pseudogene's copy several.
Each copy is also read at every site of wes_paralog's table (--sites, data/paralog_sites.tsv) with the same anchored
comparison the tool makes on reads: 'g' the gene's sequence, 'p' the pseudogene's, 'o' other, '.' not covered. The
healthy copies at a site (copies with 'g', both haplotypes) are what the tool estimates from an exome.

    paralog_truth.py measure --index r2_grch38.csv --assemblies assemblies.csv --samples ids.txt --gene CYP21A2
        --reference GRCh38.fa --clinvar clinvar.vcf.gz --sites paralog_sites.tsv --cache truth.jsonl [--jobs 8]
    paralog_truth.py reference --gene CYP21A2 --reference GRCh38.fa --clinvar clinvar.vcf.gz --sites paralog_sites.tsv
"""
import argparse
import gzip
import json
import multiprocessing
import os
import re
import subprocess
import tempfile

import pysam

# gene span on GRCh38 (Ensembl names, 1-based inclusive), the window a contig must span (its ends lie in unique
# sequence outside the duplicated blocks), and the CDS of the MANE transcript the copies are named by
GENES = {
    "CYP21A2": {"chrom": "6", "gene": (32038265, 32041670), "window": (31955000, 32056000),
                "paralog": "CYP21A1P"},
    "GBA1": {"chrom": "1", "gene": (155234452, 155244627), "window": (155195000, 155262000),
             "paralog": "GBAP1"},
    "PMS2": {"chrom": "7", "gene": (5970925, 6009106), "window": (5960000, 6020000),
             "paralog": "PMS2CL"},
}
FLANK = 200
CONTEXT = 10
CDS_COVER = 0.5
S3 = "https://s3-us-west-2.amazonaws.com/human-pangenomics/"
PATHOGENIC = re.compile(r"CLNSIG=(Pathogenic|Likely_pathogenic|Pathogenic/Likely_pathogenic)[;|]")


def gene_query(ref, g):
    c, (s, e) = g["chrom"], g["gene"]
    with pysam.FastaFile(ref) as fa:
        return fa.fetch(c, s - 1 - FLANK, e + FLANK).upper(), s - FLANK


def clinvar_sites(path, g):
    c, (s, e) = g["chrom"], g["gene"]
    out = []
    with pysam.TabixFile(path) as tb:
        for line in tb.fetch(c, s - 1, e):
            t = line.split("\t")
            if not PATHOGENIC.search(t[7] + ";"):
                continue
            for alt in t[4].split(","):
                if re.fullmatch(r"[ACGT]+", alt) and re.fullmatch(r"[ACGT]+", t[3]):
                    out.append({"id": t[2], "pos": int(t[1]), "ref": t[3], "alt": alt})
    return out


def parse_cigar(cg):
    return [(int(n), op) for n, op in re.findall(r"(\d+)([MIDNSHP=X])", cg)]


def qmap(qs, ts, cigar):
    """query position -> target position (None in a deletion of the target)"""
    m, q, t = {}, qs, ts
    for n, op in cigar:
        if op in "M=X":
            for i in range(n):
                m[q + i] = t + i
            q += n
            t += n
        elif op == "I":
            q += n
        elif op == "D":
            t += n
    return m


def copies(query, target, tmp):
    qf, tf = os.path.join(tmp, "q.fa"), os.path.join(tmp, "t.fa")
    open(qf, "w").write(">q\n" + query + "\n")
    open(tf, "w").write(">t\n" + target + "\n")
    paf = subprocess.run(["minimap2", "-c", "-x", "asm20", "-N", "20", "-p", "0.2", "--secondary=yes", tf, qf],
                         capture_output=True, text=True, check=True).stdout
    hits = []
    for line in paf.splitlines():
        t = line.split("\t")
        qs, qe, strand, ts, te = int(t[2]), int(t[3]), t[4], int(t[7]), int(t[8])
        if strand != "+" or (qe - qs) < CDS_COVER * len(query):
            continue
        cg = next(x[5:] for x in t[12:] if x.startswith("cg:Z:"))
        hits.append({"qs": qs, "qe": qe, "ts": ts, "te": te, "map": qmap(qs, ts, parse_cigar(cg))})
    # overlapping hits on the target are the same copy: keep the longest
    hits.sort(key=lambda h: -(h["qe"] - h["qs"]))
    kept = []
    for h in hits:
        if all(h["te"] <= k["ts"] or h["ts"] >= k["te"] for k in kept):
            kept.append(h)
    return sorted(kept, key=lambda h: h["ts"])


def allele(query, q0, target, hit, site):
    """'alt', 'ref' or 'other' for one ClinVar site on one copy (None when the copy does not cover it)"""
    o = site["pos"] - q0
    n = len(site["ref"])
    if o - CONTEXT < hit["qs"] or o + n + CONTEXT > hit["qe"]:
        return None
    # the nearest aligned bases either side of the variant anchor it; only the sequence between them is compared,
    # so other differences nearby (a pseudogene copy has many) do not hide the allele
    for w in range(1, CONTEXT + 1):
        a, b = o - w, o + n - 1 + w
        ta, tb = hit["map"].get(a), hit["map"].get(b)
        if ta is not None and tb is not None:
            seq = target[ta + 1:tb]
            if seq == query[a + 1:b]:
                return "ref"
            if seq == query[a + 1:o] + site["alt"] + query[o + n:b]:
                return "alt"
            if w == 1 and len(seq) == b - a - 1 and len(site["ref"]) == len(site["alt"]):
                return "other"
    return "other"


def site_kind(query, q0, target, hit, site):
    """the copy's sequence at one wes_paralog site: 'g' the gene's, 'p' the pseudogene's, 'o' other, '' not
    covered (the same anchored comparison wes_paralog makes on reads)"""
    a, b = site["gl"] - q0, site["gr"] - q0
    if a < hit["qs"] or b >= hit["qe"]:
        return ""
    ta, tb = hit["map"].get(a), hit["map"].get(b)
    if ta is None or tb is None:
        return "o"
    seq = target[ta + 1:tb]
    return "g" if seq == site["gseq"] else "p" if seq == site["pseq"] else "o"


def describe(query, q0, target, sites):
    out = []
    for h in copies(query, target, W["tmp"]):
        calls = {}
        for s in sites:
            r = allele(query, q0, target, h, s)
            if r == "alt":
                calls[f'{s["pos"]}{s["ref"]}>{s["alt"]}'] = s["id"]
        cover = (h["qe"] - h["qs"]) / len(query)
        kinds = "".join(site_kind(query, q0, target, h, s) or "." for s in W["psites"])
        out.append({"at": h["ts"], "cover": round(cover, 3), "pathogenic": sorted(calls), "sites": kinds})
    return out


def contig_pos(r, q):
    """position on the whole contig (forward strand) of query_sequence index q of record r"""
    lead = r.cigartuples[0][1] if r.cigartuples[0][0] == 5 else 0
    full = q + lead
    return r.infer_read_length() - 1 - full if r.is_reverse else full


def anchor(r, ref_pos):
    """query index aligned at or nearest after (or before, at the window's right end) ref_pos"""
    best = None
    for q, t in r.get_aligned_pairs(matches_only=True):
        if t >= ref_pos:
            return q if t - ref_pos < 1000 else None
        best = q
    return None


def revcomp(s):
    return s.translate(str.maketrans("ACGTN", "TGCAN"))[::-1]


def segment(bam, fasta, g):
    """the haplotype's sequence between the window's anchors (stitched along one contig when its alignment to the
    reference is split, as around a deletion or duplication of a block), or a reason there is none"""
    c, (L, R) = g["chrom"], g["window"]
    ends = {}
    n = 0
    with pysam.AlignmentFile(bam) as f:
        for r in f.fetch("chr" + c, L - 1, R):
            if r.is_secondary:
                continue
            n += 1
            for side, pos in (("L", L - 1), ("R", R - 1)):
                if r.reference_start <= pos < r.reference_end:
                    q = anchor(r, pos)
                    if q is not None:
                        ends.setdefault(r.query_name, {})[side] = (contig_pos(r, q), r.is_reverse)
    for contig, e in ends.items():
        if "L" in e and "R" in e and e["L"][1] == e["R"][1]:
            a, b = e["L"][0], e["R"][0]
            rev = e["L"][1]
            if (b > a) == rev or abs(b - a) > 3 * (R - L):
                continue
            with pysam.FastaFile(fasta) as fa:
                s = fa.fetch(contig, min(a, b), max(a, b) + 1).upper()
            return (revcomp(s) if rev else s), contig + (" (stitched)" if n > 1 else "")
    return None, f"no contig spans the window ({n} pieces)"


W = {}


def load_psites(path, gene):
    out = []
    for line in open(path):
        t = line.rstrip("\n").split("\t")
        if line.startswith("#") or t[0] != gene:
            continue
        out.append({"gl": int(t[3]), "gr": int(t[4]), "gseq": "" if t[5] == "-" else t[5],
                    "pseq": "" if t[8] == "-" else t[8]})
    return out


def init(gene, ref, clinvar, psites):
    g = GENES[gene]
    q, q0 = gene_query(ref, g)
    W.update(g=g, q=q, q0=q0, sites=clinvar_sites(clinvar, g), psites=load_psites(psites, gene),
             tmp=tempfile.mkdtemp(prefix="ptruth"))


def measure_one(job):
    sample, hap, loc, fasta = job
    url = loc.replace("s3://human-pangenomics/", S3)
    g = W["g"]
    c, (L, R) = g["chrom"], g["window"]
    sl = os.path.join(W["tmp"], f"{sample}.{hap}.bam")
    try:
        subprocess.run(["samtools", "view", "-b", "-o", sl, "-X", url, url + ".bai",
                        f"chr{c}:{L - 5000}-{R + 5000}"], check=True, capture_output=True, timeout=600)
        subprocess.run(["samtools", "index", sl], check=True)
        seq, why = segment(sl, fasta.replace("s3://human-pangenomics/", S3), g)
    except Exception as e:  # noqa: BLE001 - recorded as no truth
        return {"sample": sample, "hap": hap, "error": str(e)[:200]}
    finally:
        for p in (sl, sl + ".bai"):
            if os.path.exists(p):
                os.remove(p)
    if seq is None:
        return {"sample": sample, "hap": hap, "error": why}
    return {"sample": sample, "hap": hap, "contig": why, "length": len(seq),
            "copies": describe(W["q"], W["q0"], seq, W["sites"])}


def measure(a):
    want = set(open(a.samples).read().split()) if a.samples else None
    done = set()
    if os.path.exists(a.cache):
        for line in open(a.cache):
            x = json.loads(line)
            done.add((x["sample"], x["hap"]))
    jobs = []
    fastas = {}
    for line in open(a.assemblies):
        t = line.rstrip("\n").split(",")
        if t[0] != "sample_id":
            fastas[(t[0], t[1])] = t[-1]
    for line in open(a.index):
        t = line.rstrip("\n").split(",")
        if t[0] == "sample_id" or (want and t[0] not in want) or (t[0], t[1]) in done:
            continue
        jobs.append((t[0], t[1], t[3], fastas[(t[0], t[1])]))
    print(len(jobs), "haplotypes to measure", flush=True)
    with multiprocessing.Pool(a.jobs, init, (a.gene, a.reference, a.clinvar, a.sites)) as p, \
            open(a.cache, "a") as out:
        for i, x in enumerate(p.imap_unordered(measure_one, jobs)):
            x["gene"] = a.gene
            out.write(json.dumps(x) + "\n")
            out.flush()
            if i % 20 == 0:
                print(i, x["sample"], x["hap"], x.get("error") or [len(c["pathogenic"]) for c in x["copies"]],
                      flush=True)


def reference(a):
    init(a.gene, a.reference, a.clinvar, a.sites)
    g = W["g"]
    with pysam.FastaFile(a.reference) as fa:
        seq = fa.fetch(g["chrom"], g["window"][0] - 1, g["window"][1]).upper()
    print(len(W["sites"]), "ClinVar P/LP sites")
    for c in describe(W["q"], W["q0"], seq, W["sites"]):
        print(g["window"][0] + c["at"], c["cover"], len(c["pathogenic"]), c["pathogenic"])


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    m = sub.add_parser("measure")
    for k in ("index", "assemblies", "gene", "reference", "clinvar", "sites", "cache"):
        m.add_argument("--" + k, required=True)
    m.add_argument("--samples")
    m.add_argument("--jobs", type=int, default=8)
    r = sub.add_parser("reference")
    for k in ("gene", "reference", "clinvar", "sites"):
        r.add_argument("--" + k, required=True)
    a = ap.parse_args(argv)
    {"measure": measure, "reference": reference}[a.cmd](a)


if __name__ == "__main__":
    main()
