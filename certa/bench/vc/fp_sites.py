#!/usr/bin/env python3
"""fp_sites.py A.q B.q [--window 10] > SITES.tsv: the false SNV calls (hap.py PASS, QUERY BD=FP, BVT=SNP) that
only run A makes and those only run B makes; a call within WINDOW bp of one of the other run's false SNV calls
counts as shared and is left out. A.q, B.q: `bcftools query -f '%CHROM\\t%POS\\t%REF\\t%ALT\\t%INFO/Regions
[\\t%GT\\t%BD\\t%BVT]\\n'` of hap.py's output VCF (samples TRUTH, QUERY).

One line per site: set (A_only, B_only), chrom, pos, class (segdup: in segdups; lowmap: in lowmap_or_segdup
outside segdups; other), kind (fp: no truth variant on the record; geno: a truth variant there, called with
another genotype or allele), the truth's genotype class (none, het, homalt, hetalt), ref, alt, truth GT, query
GT, and the false allele(s): the query's alt alleles the truth lacks (its alt alleles if the truth has them all,
e.g. het called homalt), and the ref base where the truth is homalt and the query keeps a ref allele."""
import argparse
import bisect
import sys
from collections import Counter, defaultdict


def alleles(gt):
    return [int(x) for x in gt.replace("|", "/").split("/") if x not in (".", "")]


def gclass(gt):
    a = alleles(gt)
    if not a or all(x == 0 for x in a):
        return "none"
    if len(set(a)) == 1:
        return "homalt"
    return "het" if 0 in a else "hetalt"


def load(path):
    calls = []
    for line in open(path):
        f = line.rstrip("\n").split("\t")
        if len(f) != 11:
            sys.exit(f"{path}: expected 11 fields, got {len(f)}: {line[:200]}")
        chrom, pos, ref, alt, regions, tgt, tbd, tbvt, qgt, qbd, qbvt = f
        if qbd != "FP" or qbvt != "SNP":
            continue
        calls.append(dict(chrom=chrom, pos=int(pos), ref=ref, alt=alt, regions=set(regions.split(",")), tgt=tgt,
                          tbd=tbd, qgt=qgt))
    return calls


def site(c):
    reg = c["regions"]
    cls = "segdup" if "segdups" in reg else ("lowmap" if "lowmap_or_segdup" in reg else "other")
    kind = "geno" if c["tbd"] == "FN" else "fp"
    tcl = gclass(c["tgt"]) if kind == "geno" else "none"
    alts = c["alt"].split(",")
    qa, ta = set(alleles(c["qgt"])), set(alleles(c["tgt"])) if kind == "geno" else {0}
    if kind == "geno" and tcl == "homalt" and 0 in qa:
        ex = [c["ref"]]
    else:
        idx = sorted(a for a in qa if a != 0 and a not in ta) or sorted(a for a in qa if a != 0)
        ex = [alts[a - 1] for a in idx if 0 < a <= len(alts)]
    return cls, kind, tcl, ex


ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument("a")
ap.add_argument("b")
ap.add_argument("--window", type=int, default=10)
args = ap.parse_args()
runs = {"A": load(args.a), "B": load(args.b)}
pos = {k: defaultdict(list) for k in runs}
for k, calls in runs.items():
    for c in calls:
        pos[k][c["chrom"]].append(c["pos"])
    for v in pos[k].values():
        v.sort()


def near(k, chrom, p):
    v = pos[k].get(chrom, [])
    i = bisect.bisect_left(v, p - args.window)
    return i < len(v) and v[i] <= p + args.window


stats = Counter()
for k, other in (("A", "B"), ("B", "A")):
    for c in runs[k]:
        if near(other, c["chrom"], c["pos"]):
            stats[f"{k} shared"] += 1
            continue
        cls, kind, tcl, ex = site(c)
        if not ex or any(len(x) != 1 for x in ex) or len(c["ref"]) != 1:
            stats[f"{k} not single-base"] += 1
            continue
        stats[f"{k}_only {cls}"] += 1
        print("\t".join([f"{k}_only", c["chrom"], str(c["pos"]), cls, kind, tcl, c["ref"], c["alt"], c["tgt"], c["qgt"],
                         ",".join(ex)]))
print(f"A: {len(runs['A'])} false SNV calls, B: {len(runs['B'])}; " +
      ", ".join(f"{k} {v}" for k, v in sorted(stats.items())), file=sys.stderr)
