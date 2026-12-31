#!/usr/bin/env python3
"""near_sites.py OLD.tsv NEW.tsv: fp_sites.py's lists of CERTA-only (A_only) and
minibwa-only (B_only) false SNV calls, OLD from S_t2trefit against minibwa
(results/truth_2026-12_fp_reads/sites.tsv), NEW from S_t2tnear against the same
minibwa calls. Per class (lowmap, segdup, other): how many OLD CERTA-only sites
are still CERTA-only false calls at the same position, and how many NEW
CERTA-only sites OLD lacks (results/truth_2026-12_near)."""
import sys
from collections import Counter


def load(path):
    s = {}
    with open(path) as f:
        for line in f:
            t = line.rstrip("\n").split("\t")
            if t[0] == "A_only":
                s[(t[1], int(t[2]))] = t[3]
    return s


old, new = load(sys.argv[1]), load(sys.argv[2])
print("| class | CERTA-only before | still there | gone | new | CERTA-only now |\n|---|---:|---:|---:|---:|---:|")
tot = Counter()
for c in ("lowmap", "segdup", "other"):
    o = {k for k, v in old.items() if v == c}
    n = {k for k, v in new.items() if v == c}
    row = (len(o), len(o & set(new)), len(o - set(new)), len(n - set(old)), len(n))
    for i, x in enumerate(row):
        tot[i] += x
    print(f"| {c} | " + " | ".join(f"{x:,}" for x in row) + " |")
print("| all | " + " | ".join(f"{tot[i]:,}" for i in range(5)) + " |")
