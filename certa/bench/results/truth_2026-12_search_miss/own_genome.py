#!/usr/bin/env python3
"""own_genome.py (added after the results; not in PLAN.txt): truth_search_miss.py's lost and reverse mates by
their state in HG002's own genome, classed as truth_left_out.py classes test B's mates
(results/truth_2026-12_left_out).

  own_genome.py TRUTH.npz MINIBWA.npz RUN.npz MAT.npz PAT.npz > own_genome.md

MAT.npz, PAT.npz: truth_left_out.py hap's states on each haplotype genome."""
import os
import sys
from collections import Counter

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
from truth_left_out import CLASS, REP2, STATE, classes  # noqa: E402
from truth_search_miss import load, sets  # noqa: E402

t, mb, r = load(*sys.argv[1:4])
h0, h1 = np.load(sys.argv[4])["state"], np.load(sys.argv[5])["state"]
assert h0.shape == t["cls"].shape == h1.shape, "states and truth differ in shape"
c = classes(t["cls"], h0, h1)
s = sets(t, mb, r)
w = sys.stdout.write
w("Each set's mates by their class in HG002's own genome:\n\n| set | mates | " + " | ".join(CLASS) +
  " |\n|---|---:|" + "---:|" * len(CLASS) + "\n")
everyone = np.ones(c.shape, bool)
for name, x in (("lost (minibwa MAPQ >= 20, CERTA elsewhere)", s["lost"]),
                ("reverse (CERTA MAPQ >= 20, minibwa elsewhere)", s["rev"]), ("all of test B's mates", everyone)):
    k = Counter(c[x].tolist())
    w(f"| {name} | {int(x.sum()):,} | " + " | ".join(f"{k.get(i, 0):,}" for i in range(len(CLASS))) + " |\n")

qe, ql = (0, 4, 19, 59, 255), ("0", "1-4", "5-19", "20-59", "60")


def qbins(q):
    out = Counter()
    for v in q.tolist():
        out[next(lab for e, lab in zip(qe, ql) if v <= e)] += 1
    return " | ".join(f"{out.get(lab, 0):,}" for lab in ql)


w("\nAll of test B's mates in each class, and those each run places with MAPQ >= 20:\n\n"
  "| class | mates | CERTA, MAPQ >= 20 | minibwa, MAPQ >= 20 |\n|---|---:|---:|---:|\n")
for i, name in enumerate(CLASS):
    x = c == i
    if x.any():
        w(f"| {name} | {int(x.sum()):,} | {int((x & r['placed'] & (r['mapq'] >= 20)).sum()):,} | "
          f"{int((x & mb['placed'] & (mb['mapq'] >= 20)).sum()):,} |\n")

w("\nThe other run's MAPQ at the mates that are a repeat on both haplotypes:\n\n| set | whose MAPQ | " +
  " | ".join(ql) + " |\n|---|---|" + "---:|" * len(ql) + "\n")
w(f"| lost | CERTA's | {qbins(r['mapq'][s['lost'] & (c == REP2)])} |\n")
w(f"| reverse | minibwa's | {qbins(mb['mapq'][s['rev'] & (c == REP2)])} |\n")

w("\nTheir states on the two haplotypes (maternal, paternal), the six most frequent:\n\n"
  "| set | states | mates |\n|---|---|---:|\n")
for name, x in (("lost", s["lost"]), ("reverse", s["rev"])):
    sel = x & (c == REP2)
    k = Counter(zip(h0[sel].tolist(), h1[sel].tolist()))
    for (a, b), v in k.most_common(6):
        w(f"| {name} | {STATE[a]}, {STATE[b]} | {v:,} |\n")
