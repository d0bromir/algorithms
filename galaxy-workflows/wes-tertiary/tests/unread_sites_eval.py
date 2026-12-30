#!/usr/bin/env python3
"""At what read depth does an exome miss real variants? (threshold of the report's unread known disease positions)

Truth variants of a GIAB sample (v4.2.1, benchmark regions) in the coding exons: read depth at the position, counted as
the report counts it (MAPQ >= 20, base quality >= 20, no duplicates), and whether the workflow called the allele.
Prints the share found per depth bin, and per threshold T the share found at < T and at >= T reads.

    unread_sites_eval.py --truth truth.vcf.gz --regions cds_x_bench.bed --bam a.bam --vcf calls.vcf --samtools PATH
"""
import argparse
import bisect
import collections
import gzip
import subprocess
import sys

BINS = (0, 1, 3, 5, 8, 10, 15, 20, 30, 50, 10 ** 9)


def opener(p):
    with open(p, "rb") as f:
        gz = f.read(2) == b"\x1f\x8b"
    return gzip.open(p, "rt") if gz else open(p)


def trim(pos, ref, alt):
    """shortest form of an allele (both callers may write the same indel with other flanks)"""
    while len(ref) > 1 and len(alt) > 1 and ref[-1] == alt[-1]:
        ref, alt = ref[:-1], alt[:-1]
    while len(ref) > 1 and len(alt) > 1 and ref[0] == alt[0]:
        pos, ref, alt = pos + 1, ref[1:], alt[1:]
    return pos, ref, alt


def alleles(path, inside=None):
    for line in opener(path):
        if line[0] == "#":
            continue
        t = line.rstrip("\n").split("\t")
        c, p = t[0].replace("chr", ""), int(t[1])
        if inside and not inside(c, p):
            continue
        gt = t[9].split(":")[0].replace("|", "/").split("/") if len(t) > 9 else []
        for k, a in enumerate(t[4].split(","), 1):
            if str(k) in gt and a not in ("*", "."):
                yield (c,) + trim(p, t[3], a) + ("hom" if gt.count(str(k)) == 2 else "het",)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    for o in ("truth", "regions", "bam", "vcf", "samtools"):
        ap.add_argument("--" + o, required=True)
    a = ap.parse_args(argv)
    iv = collections.defaultdict(list)
    for line in open(a.regions):
        t = line.split("\t")
        iv[t[0].replace("chr", "")].append((int(t[1]), int(t[2])))
    st = {}
    for c in iv:
        iv[c].sort()
        st[c] = [x[0] for x in iv[c]]

    def inside(c, p):
        i = bisect.bisect_right(st.get(c, []), p - 1) - 1
        return i >= 0 and p <= iv[c][i][1]
    truth = list(alleles(a.truth, inside))
    called = {x[:4] for x in alleles(a.vcf)}
    names = {line.split("\t")[1][3:] for line in subprocess.run([a.samtools, "view", "-H", a.bam], capture_output=True,
             text=True, check=True).stdout.splitlines() if line.startswith("@SQ")}
    pre = "chr" if "chr1" in names else ""
    bed = "".join(f"{pre}{c}\t{p - 1}\t{p}\n" for c, p in sorted({x[:2] for x in truth}))
    r = subprocess.run([a.samtools, "depth", "-a", "-Q", "20", "-q", "20", "-b", "/dev/stdin", a.bam], input=bed,
                       capture_output=True, text=True, check=True)
    depth = {}
    for line in r.stdout.splitlines():
        t = line.split("\t")
        depth[(t[0][3:] if pre else t[0], int(t[1]))] = int(t[2])
    rows = [(depth.get(x[:2], 0), x[:4] in called, x[4], len(x[2]) == len(x[3])) for x in truth]
    print(f"{len(rows)} truth alleles, found {sum(r[1] for r in rows)}")
    for lo, hi in zip(BINS, BINS[1:]):
        s = [r for r in rows if lo <= r[0] < hi]
        if s:
            het = [r for r in s if r[2] == "het"]
            print(f"  {lo:>3}-{hi - 1 if hi < 10 ** 9 else ''} reads: {len(s)} alleles, found {100 * sum(r[1] for r in s) / len(s):.1f} %"
                  + (f"; heterozygous {len(het)}, found {100 * sum(r[1] for r in het) / len(het):.1f} %" if het else ""))
    for t in (5, 8, 10, 15, 20):
        lo, hi = [r for r in rows if r[0] < t], [r for r in rows if r[0] >= t]
        print(f"  T={t}: below {len(lo)} ({100 * len(lo) / len(rows):.1f} %), found {100 * sum(r[1] for r in lo) / max(len(lo), 1):.1f} %; "
              f"at or above found {100 * sum(r[1] for r in hi) / max(len(hi), 1):.2f} %; share of all misses below T "
              f"{100 * sum(not r[1] for r in lo) / max(sum(not r[1] for r in rows), 1):.0f} %")


if __name__ == "__main__":
    sys.exit(main())
