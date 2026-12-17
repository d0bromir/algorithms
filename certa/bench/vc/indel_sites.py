#!/usr/bin/env python3
"""indel_sites.py RUN.vcf.gz OTHER.vcf.gz > SITES.tsv: the indel errors hap.py finds in RUN (a false
negative in the truth sample, a false positive in the query sample; type INDEL), one line per site:
chrom, pos, FN / FP / FN+FP, ref, alt, and 1 if OTHER has an indel error within 10 bp (else 0).
The inputs are hap.py's output VCFs (e.g. S_wpair.v421.vcf.gz and minibwa.v421.vcf.gz)."""
import gzip
import sys
from bisect import bisect_left


def errors(path):
    out = []
    for line in gzip.open(path, "rt"):
        if line[0] == "#":
            continue
        f = line.rstrip("\n").split("\t")
        keys = f[8].split(":")
        t = dict(zip(keys, f[9].split(":")))
        q = dict(zip(keys, f[10].split(":")))
        kind = []
        if t.get("BD") == "FN" and t.get("BVT") == "INDEL":
            kind.append("FN")
        if q.get("BD") == "FP" and q.get("BVT") == "INDEL":
            kind.append("FP")
        if kind:
            out.append((f[0], int(f[1]), "+".join(kind), f[3], f[4]))
    return out


run, other = errors(sys.argv[1]), errors(sys.argv[2])
near = {}
for c, p, *_ in other:
    near.setdefault(c, []).append(p)
for v in near.values():
    v.sort()
for c, p, kind, ref, alt in run:
    ps = near.get(c, [])
    i = bisect_left(ps, p - 10)
    shared = int(i < len(ps) and ps[i] <= p + 10)
    print(f"{c}\t{p}\t{kind}\t{ref}\t{alt}\t{shared}")
