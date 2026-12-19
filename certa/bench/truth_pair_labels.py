#!/usr/bin/env python3
"""Placement on the mates a truth labels by their pair (truth_label.py, src 2:
mostly segmental duplications) and on those it labels by their own edit
certificate (src 1) (bench/VALIDATION_RESULTS.md, "Labels from the pair
certificate").

  truth_pair_labels.py truth.npz NAME=RUN.npz[,TIME] ... [--ref minibwa] > report.md

RUN.npz: truth_t2t.py place files of one read set; TIME: its
/usr/bin/time -f "%e\\t%U\\t%S\\t%M" file (wall s, user s, system s, max RSS
kB), for the time and memory columns. Per set of mates and run: at the locus
(150 bp) and within 20 bp of the truth, unplaced, confident (MAPQ >= 40) and
misplaced (placed, not at the locus) among the confident, and misplaced among
the N most confident, N the --ref run's confident count in that set
(matched sensitivity).
"""
import argparse
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(__file__))
from truth_lift import CLS_TRUTH, STRATA  # noqa: E402
from truth_mapq_pair import at_n  # noqa: E402

LOCUS, WINDOW = 150, 20


def cost(path):
    if not path:
        return "–", "–"
    with open(path) as f:
        wall, user, sys_, rss = f.read().split()[:4]
    return f"{float(wall):,.0f} s ({float(user) + float(sys_):,.0f} s CPU)", f"{int(rss) / 1024 ** 2:.1f} GiB"


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("truth")
    ap.add_argument("runs", nargs="+")
    ap.add_argument("--ref", default="minibwa", help="the run whose confident count sets N")
    a = ap.parse_args()
    t = np.load(a.truth)
    truth = t["cls"] == CLS_TRUTH
    src = t["src"]
    tl = t["tp"].astype(np.int64) - 1
    bit = {name: k for k, (name, _, _) in enumerate(STRATA)}
    segdup = ((t["st"] >> bit["segdup"]) & 1).astype(bool)
    runs = {}
    for spec in a.runs:
        name, files = spec.split("=", 1)
        p, _, tm = files.partition(",")
        r = dict(np.load(p))
        d = np.abs(r["left"].astype(np.int64) - tl)
        same = r["placed"] & (r["rc"] == t["tc"]) & (r["strand"] == t["ts"])
        runs[name] = dict(placed=r["placed"], mapq=r["mapq"].astype(np.int64), locus=same & (d <= LOCUS),
                          near=same & (d <= WINDOW), cost=cost(tm))
    if a.ref not in runs:
        sys.exit(f"--ref {a.ref}: no such run")
    sets = (("labelled by their own edit certificate", truth & (src == 1)),
            ("labelled by the pair", truth & (src == 2)),
            ("labelled by the pair, in segmental duplications", truth & (src == 2) & segdup),
            ("all mates with a truth", truth))
    print(f"Mates with a truth: {int(truth.sum()):,}; labelled by the pair {int((truth & (src == 2)).sum()):,}, "
          f"of which in segmental duplications {int((truth & (src == 2) & segdup).sum()):,}.\n")
    for title, sel in sets:
        n = int(sel.sum())
        if not n:
            continue
        ref = runs[a.ref]
        nref = int((sel & ref["placed"] & (ref["mapq"] >= 40)).sum())
        print(f"**{title}** ({n:,} mates). Misplaced: placed, not within {LOCUS} bp of the truth; N = {a.ref}'s "
              f"confident mates ({100 * nref / n:.2f} %).\n")
        print("| run | at the locus | within 20 bp | unplaced | MAPQ ≥ 40 | misplaced at MAPQ ≥ 40, per million "
              "(count) | misplaced among the N most confident, per million (count) | time | memory |")
        print("|---|---|---|---|---|---|---|---|---|")
        for name, r in runs.items():
            pl = sel & r["placed"]
            bad = pl & ~r["locus"]
            conf = pl & (r["mapq"] >= 40)
            nc = int(conf.sum())
            b = at_n(r["mapq"][pl], bad[pl], nref) if nref else 0.0
            print(f"| {name} | {100 * (sel & r['locus']).sum() / n:.3f} % | {100 * (sel & r['near']).sum() / n:.3f} % "
                  f"| {100 * (sel & ~r['placed']).sum() / n:.3f} % | {100 * nc / n:.2f} % "
                  f"| {1e6 * (conf & bad).sum() / max(nc, 1):,.0f} ({int((conf & bad).sum()):,}) "
                  f"| {1e6 * b / max(nref, 1):,.0f} ({b:,.0f}) | {r['cost'][0]} | {r['cost'][1]} |")
        print()


if __name__ == "__main__":
    main()
