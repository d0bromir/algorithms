#!/usr/bin/env python3
"""Possible mosaic (low allele-fraction) SNVs, and with --indels small insertions and deletions, in the coding exons,
from the reads of an exome.

    wes_mosaic.py --bam reads.bam --reference ref.fa --regions coding.bed --tsv mosaic.tsv --json summary.json
        [--germline calls.vcf.gz] [--gnomad gnomad.bcf] [--threads 8]

The germline caller of the workflow (FreeBayes, diploid) reports a variant carried by a fraction of the cells at a
low allele fraction as reference or drops it on quality. This tool piles up the reads of the regions (bcftools
mpileup, mapping and base quality >= 20, per chromosome in parallel) and keeps SNV alleles that:
  * have at least --min-alt reads, on both strands, at a depth of at least --min-depth;
  * have an allele fraction between --min-vaf and --max-vaf (above it the allele is germline heterozygous);
  * are unlikely to be sequencing errors: binomial P(>= alt reads | depth, --error) <= --max-p;
  * are not a germline call of the sample (--germline) and not common in gnomAD (AF >= --max-gnomad-af, --gnomad);
  * are not in a homopolymer of >= 6 bases (polymerase slippage), not in a segmental duplication (--segdups;
    paralogous reads) and not at a site that is noisy in other samples (--pon: a panel of normals, e.g. built with
    data/build_mosaic_pon.py from the laboratory's own exomes). A candidate within 10 bp of another is marked
    "clustered" (often misaligned reads) but kept.
With --indels (ROADMAP item 38) insertions and deletions of up to 20 bp are candidates too, with their own read
threshold (--min-alt-indel), error rate (--indel-error, --max-p-indel) and repeat filter: an indel whose repeated
unit runs for more than --max-repeat bases in the reference (homopolymers and short tandem repeats, where polymerase
slippage makes indels) is dropped; a germline call within 10 bp of it counts as its germline call.
Each call is looked up in ClinVar (--clinvar: classification and review status at the same allele) and in the missense
scores of the workflow (--missense: AlphaMissense and REVEL), so that the report can name what it does (ROADMAP
item 36; the effect on the transcript is worked out by the report).
Every call needs confirmation by an orthogonal method (deep amplicon sequencing, another tissue).
A BAM with other chromosome names than the reference and the regions (chr1 and chrM against 1 and MT, as DRAGEN
writes them) is read as it is: each chromosome's reads are streamed through samtools reheader with the names of the
reference (BAM records point to chromosomes by index, so only the header changes).
Standard library plus bcftools and samtools on the PATH.
"""
import argparse
import bisect
import collections
import concurrent.futures
import gzip
import json
import math
import os
import statistics
import subprocess
import sys
import time

VERSION = "0.4.0"
# defaults: chosen on the tuning mixtures (HG003 + HG004 reads; tests/mosaic_eval.py) for at most 20 calls in a
# pure exome; MAX_VAF 0.25 keeps germline heterozygotes with allelic imbalance out
MIN_ALT, MIN_DEPTH, MIN_VAF, MAX_VAF, ERROR, MAX_P = 6, 20, 0.01, 0.25, 0.002, 1e-6
# indels (--indels, item 38; tested, not adopted, off by default): chosen on the tuning mixtures
# (tests/mosaic_indel_eval.py) for at most 5 indel calls in a pure exome
MIN_ALT_INDEL, INDEL_ERROR, MAX_P_INDEL, MAX_REPEAT = 3, 0.02, 1e-4, 4
MAX_INDEL = 20
NOTES = ("clustered",)  # reported, not filtered (dropping clusters lost true variants on the tuning mixtures)
FLOOR_ALT, FLOOR_VAF = 2, 0.01  # candidates collected; calls need --min-alt and --min-vaf
COLS = ["chrom", "pos", "ref", "alt", "gene", "depth", "alt_reads", "alt_fwd", "alt_rev", "vaf", "p_error", "gnomad_af",
        "context", "flags", "clinvar", "clinvar_review", "am_score", "revel"]


def binom_sf(k, n, p):
    """P(X >= k) for X ~ Binomial(n, p), summed in log space (n up to thousands)."""
    if k <= 0:
        return 1.0
    lp, lq = math.log(p), math.log1p(-p)
    tot = 0.0
    for i in range(k, n + 1):
        t = math.lgamma(n + 1) - math.lgamma(i + 1) - math.lgamma(n - i + 1) + i * lp + (n - i) * lq
        tot += math.exp(t)
        if i > k + 50 and t < -50:
            break
    return min(1.0, tot)


def regions_by_chrom(bed):
    out = collections.defaultdict(list)
    with open(bed) as f:
        for line in f:
            t = line.split("\t")
            if len(t) >= 3 and not line.startswith(("#", "track", "browser")):
                out[t[0]].append((int(t[1]), int(t[2])))
    return out


def gene_index(bed):
    """chrom -> sorted [(start, end, gene)] from column 4 of the regions BED (coding exons with the gene symbol)."""
    out = collections.defaultdict(list)
    with open(bed) as f:
        for line in f:
            t = line.rstrip("\n").split("\t")
            if len(t) >= 4 and not line.startswith(("#", "track", "browser")):
                out[t[0]].append((int(t[1]), int(t[2]), t[3]))
    for v in out.values():
        v.sort()
    return out


def gene_at(idx, chrom, pos, pad=50):
    """Gene of the region containing pos (within pad bp: splice regions), "" if none."""
    v = idx.get(chrom, [])
    i = bisect.bisect_right(v, (pos + pad, float("inf"), "")) - 1
    while i >= 0 and v[i][0] - pad < pos:
        if v[i][1] + pad >= pos:
            return v[i][2]
        i -= 1
        if i >= 0 and pos - v[i][1] > 2_000_000:
            break
    return ""


def bam_names(bam, chroms, work):
    """chromosome of the regions -> its name in the BAM, and a header with the regions' names when they differ
    (chr1 -> 1, chrM -> MT), or None when the BAM already uses them"""
    hdr = subprocess.run(["samtools", "view", "-H", bam], capture_output=True, text=True, check=True).stdout
    names = {f[3:] for ln in hdr.splitlines() if ln.startswith("@SQ") for f in ln.split("\t") if f.startswith("SN:")}
    m = {}
    for c in chroms:
        for b in (c, "chr" + c, "chrM" if c == "MT" else None, c[3:] if c.startswith("chr") else None):
            if b in names:
                m[c] = b
                break
    if all(m.get(c, c) == c for c in chroms):
        return m, None
    back = {b: c for c, b in m.items()}
    out = []
    for ln in hdr.splitlines():
        if ln.startswith("@SQ"):
            ln = "\t".join("SN:" + back.get(f[3:], f[3:]) if f.startswith("SN:") else f for f in ln.split("\t"))
        out.append(ln)
    path = os.path.join(work, "header.sam")
    with open(path, "w") as f:
        f.write("\n".join(out) + "\n")
    return m, path


def pileup_chrom(bam, ref, chrom, ivs, work, a, names=None, header=None):
    """One chromosome: bcftools mpileup over its regions -> candidate SNV alleles (list of dicts)."""
    if names is not None and chrom not in names:
        return []  # a chromosome of the regions that the BAM does not have
    bed = os.path.join(work, f"{chrom}.bed")
    with open(bed, "w") as f:
        for s, e in ivs:
            f.write(f"{chrom}\t{s}\t{e}\n")
    bname = (names or {}).get(chrom, chrom)
    mp = ["bcftools", "mpileup", "--no-version", "-f", ref, "--ignore-RG", "-q", "20", "-Q", "20",
          "-d", "100000", "-a", "FORMAT/AD,FORMAT/ADF,FORMAT/ADR,FORMAT/DP", "-Ou"]
    # indels from 2 gapped reads and 0.2 % of the reads (bcftools' defaults), at any depth (the default stops
    # looking for indels above 250 reads)
    mp += ["-L", "100000", "-m", "2", "-F", "0.002"] if getattr(a, "indels", False) else ["-I"]
    p0 = None
    if header and bname != chrom:
        # this chromosome's reads streamed with the header renamed to the reference's names
        bbed = os.path.join(work, f"{chrom}.bam.bed")
        with open(bbed, "w") as f:
            for s, e in ivs:
                f.write(f"{bname}\t{s}\t{e}\n")
        v = subprocess.Popen(["samtools", "view", "-u", "-L", bbed, bam, bname], stdout=subprocess.PIPE,
                             stderr=subprocess.DEVNULL)
        p0 = subprocess.Popen(["samtools", "reheader", header, "-"], stdin=v.stdout, stdout=subprocess.PIPE,
                              stderr=subprocess.DEVNULL)
        v.stdout.close()
        p1 = subprocess.Popen(mp + ["-T", bed, "-"], stdin=p0.stdout, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL)
        p0.stdout.close()
    else:
        p1 = subprocess.Popen(mp + ["-R", bed, bam], stdout=subprocess.PIPE, stderr=subprocess.DEVNULL)
    p2 = subprocess.Popen(["bcftools", "view", "--no-version", "-e", 'N_ALT=1 && ALT="<*>"', "-Ov"], stdin=p1.stdout,
                          stdout=subprocess.PIPE, text=True)
    p1.stdout.close()
    out = []
    for line in p2.stdout:
        if line[0] == "#":
            continue
        t = line.rstrip("\n").split("\t")
        alts = t[4].split(",")
        fmt = dict(zip(t[8].split(":"), t[9].split(":")))
        ad = [int(x) for x in fmt["AD"].split(",")]
        adf = [int(x) for x in fmt["ADF"].split(",")]
        adr = [int(x) for x in fmt["ADR"].split(",")]
        depth = sum(ad)
        if depth < a.min_depth:
            continue
        indel = t[7].startswith("INDEL")
        for i, alt in enumerate(alts, 1):  # collected from 2 reads and 1 %: the cluster flag needs the weak ones too
            if alt == "<*>" or ad[i] < FLOOR_ALT:
                continue
            r = t[3]
            if indel:
                while len(r) > 1 and len(alt) > 1 and r[-1] == alt[-1]:  # mpileup writes REF of the longest allele
                    r, alt = r[:-1], alt[:-1]
                if min(len(r), len(alt)) != 1 or not 1 <= abs(len(r) - len(alt)) <= MAX_INDEL or r[0] != alt[0]:
                    continue
            elif len(alt) != 1 or len(r) != 1:
                continue
            vaf = ad[i] / depth
            if not FLOOR_VAF <= vaf <= a.max_vaf:
                continue
            out.append({"chrom": t[0], "pos": int(t[1]), "ref": r, "alt": alt, "depth": depth,
                        "alt_reads": ad[i], "alt_fwd": adf[i], "alt_rev": adr[i], "vaf": round(vaf, 4)})
    p2.wait()
    if p1.wait() or p2.returncode or (p0 is not None and p0.wait()):
        raise SystemExit(f"bcftools mpileup failed on {chrom}")
    return out


def load_germline(path):
    """(chrom, pos) of the sample's germline calls (any genotype with an ALT allele), under both chromosome namings
    (1 and chr1, MT and chrM), so a VCF or panel written with either matches the regions"""
    out = set()
    if not path:
        return out
    op = gzip.open if open(path, "rb").read(2) == b"\x1f\x8b" else open
    with op(path, "rt") as f:
        for line in f:
            if line[0] != "#":
                t = line.split("\t", 3)
                c, p = t[0], int(t[1])
                e = "MT" if c == "chrM" else c[3:] if c.startswith("chr") else c
                out.update({(c, p), (e, p), ("chrM" if e == "MT" else "chr" + e, p)})
    return out


def gnomad_af(path, cands, work):
    """(chrom, pos, ref, alt) -> gnomAD AF for the candidates (bcftools query on their positions)."""
    if not path or not cands:
        return {}
    reg = os.path.join(work, "cands.tsv")
    with open(reg, "w") as f:
        for c in sorted({(c["chrom"], c["pos"]) for c in cands}):
            f.write(f"{c[0]}\t{c[1]}\n")
    indexed = "##idx##" in path or any(os.path.exists(path + x) for x in (".csi", ".tbi"))
    q = subprocess.run(["bcftools", "query", "-R" if indexed else "-T", reg, "-f",
                        "%CHROM\t%POS\t%REF\t%ALT\t%INFO/gnomAD_AF\n", path], capture_output=True, text=True)
    out = {}
    for line in q.stdout.splitlines():
        t = line.split("\t")
        if len(t) == 5 and t[4] not in (".", ""):
            out[(t[0], int(t[1]), t[2], t[3])] = float(t[4].split(",")[0])
    return out


def lookup(path, rows, work, fields, name):
    """(chrom, pos, ref, alt) -> [field values] of an indexed VCF/BCF at the rows' positions (bcftools query)."""
    if not path or not rows:
        return {}
    reg = os.path.join(work, name + ".tsv")
    with open(reg, "w") as f:
        for c, p in sorted({(r[0], r[1]) for r in rows}):
            f.write(f"{c}\t{p}\n")
    indexed = any(os.path.exists(path + x) for x in (".csi", ".tbi"))
    hdr = subprocess.run(["bcftools", "view", "-h", path], capture_output=True, text=True).stdout
    have = [x for x in fields if f"##INFO=<ID={x}," in hdr]   # a field the file lacks is left empty
    per_alt = {x for x in have if f"##INFO=<ID={x},Number=A," in hdr}  # one value per ALT; others kept whole
    if not have:
        return {}
    q = subprocess.run(["bcftools", "query", "-R" if indexed else "-T", reg, "-f",
                        "%CHROM\t%POS\t%REF\t%ALT\t" + "\t".join(f"%INFO/{x}" for x in have) + "\n", path],
                       capture_output=True, text=True)
    if q.returncode != 0:
        print(f"bcftools query of {name} failed: {q.stderr.strip()[:300]}", file=sys.stderr)
    out = {}
    for line in q.stdout.splitlines():
        t = line.split("\t")
        if len(t) != 4 + len(have):
            continue
        for i, alt in enumerate(t[3].split(",")):
            got = {f: (x.split(",")[i] if f in per_alt and len(x.split(",")) > i else x) for f, x in zip(have, t[4:])}
            out[(t[0], int(t[1]), t[2], alt)] = ["" if got.get(x, ".") == "." else got[x] for x in fields]
    return out


def homopolymer(ref_seq, offset):
    """Length of the longest single-base run touching the position (offset into ref_seq)."""
    best = 1
    for b in "ACGT":
        i = j = offset
        while i - 1 >= 0 and ref_seq[i - 1] == b:
            i -= 1
        while j + 1 < len(ref_seq) and ref_seq[j + 1] == b:
            j += 1
        if ref_seq[offset] == b:
            best = max(best, j - i + 1)
        else:  # run next to the position on either side
            best = max(best, offset - i, j - offset)
    return best


def repeat_run(seq, ref, alt):
    """Bases of the reference (seq starts at the base after the indel's anchor) covered by a tandem run of the inserted
    or deleted sequence's smallest repeated unit."""
    u = alt[1:] if len(alt) > len(ref) else ref[1:]
    unit = next(u[:k] for k in range(1, len(u) + 1) if len(u) % k == 0 and u[:k] * (len(u) // k) == u)
    i = 0
    while i < len(seq) and seq[i] == unit[i % len(unit)]:
        i += 1
    return i


def indel_repeats(ref, cands):
    """(chrom, pos, ref, alt) -> repeat_run of each indel candidate (60 reference bases after the anchor)."""
    out = {}
    ind = [c for c in cands if len(c["ref"]) != len(c["alt"])]
    for i in range(0, len(ind), 2000):
        part = ind[i:i + 2000]
        r = subprocess.run(["samtools", "faidx", ref] + [f"{c['chrom']}:{c['pos'] + 1}-{c['pos'] + 60}" for c in part],
                           capture_output=True, text=True)
        seqs, cur = {}, None
        for line in r.stdout.splitlines():
            if line.startswith(">"):
                cur = line[1:]
                seqs[cur] = []
            elif cur:
                seqs[cur].append(line.strip().upper())
        for c in part:
            sq = "".join(seqs.get(f"{c['chrom']}:{c['pos'] + 1}-{c['pos'] + 60}", []))
            out[(c["chrom"], c["pos"], c["ref"], c["alt"])] = repeat_run(sq, c["ref"], c["alt"])
    return out


def contexts(ref, cands):
    """(chrom, pos) -> (11-bp context, homopolymer length) from samtools/bcftools-free FASTA access via faidx."""
    out = {}
    if not cands:
        return out
    regs = [f"{c['chrom']}:{max(1, c['pos'] - 8)}-{c['pos'] + 8}" for c in cands]
    for i in range(0, len(regs), 2000):
        r = subprocess.run(["samtools", "faidx", ref] + regs[i:i + 2000], capture_output=True, text=True)
        name, seq = None, []
        for line in r.stdout.splitlines() + [">end"]:
            if line.startswith(">"):
                if name:
                    ch, rg = name.rsplit(":", 1)
                    s0 = int(rg.split("-")[0])
                    sq = "".join(seq).upper()
                    for c in cands:
                        if c["chrom"] == ch and max(1, c["pos"] - 8) == s0:
                            off = c["pos"] - s0
                            out[(ch, c["pos"])] = (sq[max(0, off - 5):off + 6], homopolymer(sq, off))
                name, seq = line[1:], []
            else:
                seq.append(line)
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--bam", required=True)
    ap.add_argument("--reference", required=True)
    ap.add_argument("--regions", required=True, help="BED of the regions to scan (coding exons)")
    ap.add_argument("--germline", help="the sample's germline calls (VCF): their positions are not mosaic candidates")
    ap.add_argument("--gnomad", help="gnomAD frequency BCF/VCF of the workflow (INFO/gnomAD_AF)")
    ap.add_argument("--segdups", help="segmental duplications (BED, GIAB): candidates there are dropped")
    ap.add_argument("--pon", help="panel of normals: VCF (or chrom/pos TSV) of sites noisy in other samples")
    ap.add_argument("--clinvar", help="ClinVar VCF (bgzipped and indexed): CLNSIG and CLNREVSTAT of each call")
    ap.add_argument("--missense", help="missense scores BCF of the workflow (indexed): INFO/AM_score and INFO/REVEL")
    ap.add_argument("--tsv", required=True)
    ap.add_argument("--json", required=True)
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--min-alt", type=int, default=MIN_ALT)
    ap.add_argument("--min-depth", type=int, default=MIN_DEPTH)
    ap.add_argument("--min-vaf", type=float, default=MIN_VAF)
    ap.add_argument("--max-vaf", type=float, default=MAX_VAF)
    ap.add_argument("--error", type=float, default=ERROR, help="per-base error rate for the binomial test")
    ap.add_argument("--max-p", type=float, default=MAX_P)
    ap.add_argument("--max-gnomad-af", type=float, default=0.001)
    ap.add_argument("--indels", action="store_true", help=f"insertions and deletions up to {MAX_INDEL} bp too")
    ap.add_argument("--min-alt-indel", type=int, default=MIN_ALT_INDEL)
    ap.add_argument("--indel-error", type=float, default=INDEL_ERROR, help="per-read indel error rate")
    ap.add_argument("--max-p-indel", type=float, default=MAX_P_INDEL)
    ap.add_argument("--max-repeat", type=int, default=MAX_REPEAT,
                    help="indels whose repeated unit runs for more bases than this in the reference are dropped")
    ap.add_argument("--all", action="store_true", help="write the candidates that failed a filter too (flagged)")
    a = ap.parse_args(argv)
    t0 = time.time()
    # bcftools links OpenBLAS (through GSL), which starts one thread per core when it loads even though mpileup never
    # uses it: 128 threads per process on a 128-core host, enough with parallel chromosomes to exhaust the user's
    # process limit
    for k in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS"):
        os.environ.setdefault(k, "1")
    work = os.path.abspath(f"wes_mosaic_{os.getpid()}")
    os.makedirs(work, exist_ok=True)
    regs = regions_by_chrom(a.regions)
    names, header = bam_names(a.bam, sorted(regs), work)
    with concurrent.futures.ThreadPoolExecutor(max_workers=max(1, a.threads)) as ex:
        parts = list(ex.map(lambda c: pileup_chrom(a.bam, a.reference, c, regs[c], work, a, names, header),
                            sorted(regs)))
    cands = [c for p in parts for c in p]
    germ = load_germline(a.germline)
    genes = gene_index(a.regions)
    pon = load_germline(a.pon)  # same format: positions
    gn = gnomad_af(a.gnomad, cands, work)
    ctx = contexts(a.reference, cands)
    rep = indel_repeats(a.reference, cands) if a.indels else {}
    germ_by = collections.defaultdict(list)  # germline positions per chromosome: the window of an indel
    for ch, p in germ:
        germ_by[ch].append(p)
    for v in germ_by.values():
        v.sort()
    seg = regions_by_chrom(a.segdups) if a.segdups else {}
    for ivs in seg.values():
        ivs.sort()
    pos_by = collections.defaultdict(list)
    for c in cands:
        pos_by[c["chrom"]].append(c["pos"])
    for v in pos_by.values():
        v.sort()
    rows, n_flag = [], collections.Counter()
    for c in cands:
        flags = []
        isindel = len(c["ref"]) != len(c["alt"])
        if c["alt_reads"] < (a.min_alt_indel if isindel else a.min_alt) or c["vaf"] < a.min_vaf:
            flags.append("below thresholds")
        near = pos_by[c["chrom"]]
        i = bisect.bisect_left(near, c["pos"] - 10)
        if any(p != c["pos"] for p in near[i:bisect.bisect_right(near, c["pos"] + 10)]):
            flags.append("clustered")
        ivs = seg.get(c["chrom"], [])
        j = bisect.bisect_right(ivs, (c["pos"], float("inf"))) - 1
        if j >= 0 and ivs[j][0] < c["pos"] <= ivs[j][1]:
            flags.append("segmental duplication")
        if min(c["alt_fwd"], c["alt_rev"]) == 0:
            flags.append("one strand")
        pe = binom_sf(c["alt_reads"], c["depth"], a.indel_error if isindel else a.error)
        if pe > (a.max_p_indel if isindel else a.max_p):
            flags.append("possible sequencing error")
        if (c["chrom"], c["pos"]) in germ:
            flags.append("germline call at this position")
        elif isindel:
            g = germ_by.get(c["chrom"], [])
            k = bisect.bisect_left(g, c["pos"] - 10)
            if k < len(g) and g[k] <= c["pos"] + len(c["ref"]) + 10:
                flags.append("germline call within 10 bp")
        if (c["chrom"], c["pos"]) in pon:
            flags.append("panel of normals")
        af = gn.get((c["chrom"], c["pos"], c["ref"], c["alt"]))
        if af is not None and af >= a.max_gnomad_af:
            flags.append("common in gnomAD")
        cx, hp = ctx.get((c["chrom"], c["pos"]), ("", 1))
        if isindel:
            rr = rep.get((c["chrom"], c["pos"], c["ref"], c["alt"]), 0)
            if rr > a.max_repeat:
                flags.append(f"repeat ({rr} bp)")
        elif hp >= 6:
            flags.append(f"homopolymer ({hp})")
        for fl in flags:
            n_flag[fl.split(" (")[0]] += 1
        if [f for f in flags if not f.startswith(NOTES)] and not a.all:
            continue
        rows.append([c["chrom"], c["pos"], c["ref"], c["alt"], gene_at(genes, c["chrom"], c["pos"]), c["depth"],
                     c["alt_reads"], c["alt_fwd"], c["alt_rev"],
                     f"{c['vaf']:.4f}", f"{pe:.2e}", "" if af is None else f"{af:.2e}", cx, "; ".join(flags)])
    cv = lookup(a.clinvar, rows, work, ["CLNSIG", "CLNREVSTAT"], "clinvar")
    ms = lookup(a.missense, rows, work, ["AM_score", "REVEL"], "missense")
    for r in rows:
        k = (r[0], r[1], r[2], r[3])
        r += [x.replace("_", " ") for x in cv.get(k, ["", ""])] + ms.get(k, ["", ""])
    with open(a.tsv, "w", newline="\n") as f:
        f.write("\t".join(COLS) + "\n")
        for r in rows:
            f.write("\t".join(str(x) for x in r) + "\n")
    passed = [r for r in rows if not [f for f in r[-1].split("; ") if f and not f.startswith(NOTES)]]
    depths = [c["depth"] for c in cands]
    json.dump({"tool": f"wes_mosaic {VERSION}", "regions_bp": sum(e - s for iv in regs.values() for s, e in iv),
               "candidates": len(cands), "calls": len(passed), "filtered": dict(n_flag),
               "settings": {"min_alt": a.min_alt, "min_depth": a.min_depth, "min_vaf": a.min_vaf,
                            "max_vaf": a.max_vaf, "error": a.error, "max_p": a.max_p,
                            "max_gnomad_af": a.max_gnomad_af, "indels": a.indels,
                            "min_alt_indel": a.min_alt_indel, "indel_error": a.indel_error,
                            "max_p_indel": a.max_p_indel, "max_repeat": a.max_repeat},
               "indel_calls": sum(len(r[2]) != len(r[3]) for r in passed),
               "median_candidate_depth": statistics.median(depths) if depths else 0,
               "germline_given": bool(a.germline), "gnomad_given": bool(a.gnomad), "pon_given": bool(a.pon),
               "clinvar_given": bool(a.clinvar), "missense_given": bool(a.missense),
               "detection_limit_at_median_depth": round(a.min_alt / statistics.median(depths), 3) if depths else None,
               "seconds": round(time.time() - t0, 1)}, open(a.json, "w"), indent=1)
    subprocess.run(["rm", "-rf", work])
    print(f"{len(passed)} possible mosaic variants of {len(cands)} candidates in {time.time() - t0:.0f} s", file=sys.stderr)


if __name__ == "__main__":
    main()
