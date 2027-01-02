#!/usr/bin/env python3
"""truth_nopar.py: a test's matched-N table with and without the labels in chrX's PARs (results/truth_2027-01_nopar/).

  truth_nopar.py TRUTH.npz FAI NAME=NPZ [NAME=NPZ ...] [--time NAME=FILE ...] [--label TEXT] [--tsv OUT.tsv]
      > report.md

NPZ: a run's placements, per mate (truth_far.py parse or truth_t2t.py place files: placed, rc, strand, left,
mapq), with placements in chrY's PARs already moved to chrX. --time: /usr/bin/time files (%e %U %S %M) by run
name.

Labelled: the truth's cls is CLS_TRUTH. PAR labels: those whose truth lies in GRCh38 chrX's PAR1 or PAR2. Ensembl's
chrY carries the same sequence there, and the scoring moves placements there to chrX (truth_lift.py's par_to_x),
so a mate there is at its truth on either copy. Each run is scored on all labels and without the PAR labels:
- at the truth: the share of labelled mates placed on the truth's contig and strand within 150 bp of its leftmost
  base (truth_far.py's ok_of);
- misplaced per million among the run's N most confident placed labelled mates (the boundary MAPQ pro rata,
  truth_mapq_pair.py's at_n), at N = each share of the labelled mates;
- at the run's own MAPQ >= 20: those mates' share of the labelled mates, and the misplaced among them per million.
Then the PAR labels alone: how many, and each run's share at the truth and at MAPQ >= 20 there."""

import argparse
import csv
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from truth_far import SHARES, ok_of  # noqa: E402
from truth_lift import CLS_TRUTH, Ref  # noqa: E402
from truth_mapq_pair import at_n  # noqa: E402
from truth_search_miss import MAPQ_MIN, times  # noqa: E402
from truth_tie_labels import PAR1, PAR2, cost  # noqa: E402


def par_mask(t, ref):
    tp = t["tp"].astype(np.int64)
    in_par = ((tp >= PAR1[0]) & (tp <= PAR1[1])) | ((tp >= PAR2[0]) & (tp <= PAR2[1]))
    return (t["tc"] == ref.index.get("X", -9)) & in_par


def score(r, t, lab):
    """One run on one set of labels: at the truth, per million at each share, MAPQ >= 20."""
    nt = int(lab.sum())
    sel = r["placed"] & lab
    ok = ok_of(r, t)
    mq = r["mapq"].astype(np.int64)
    ns = [int(round(s * nt)) for s in SHARES]
    per_m = [1e6 * at_n(mq[sel], ~ok[sel], k) / k for k in ns]
    conf = sel & (mq >= MAPQ_MIN)
    nc = int(conf.sum())
    return {"labelled": nt, "at_truth": int((lab & ok).sum()), "ns": ns, "per_m": per_m, "conf": nc,
            "conf_bad": int((conf & ~ok).sum())}


def main():
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("truth")
    p.add_argument("fai")
    p.add_argument("runs", nargs="+", help="NAME=NPZ")
    p.add_argument("--time", action="append")
    p.add_argument("--label", default="test")
    p.add_argument("--tsv")
    a = p.parse_args()
    t = dict(np.load(a.truth))
    ref = Ref(a.fai)
    lab = t["cls"] == CLS_TRUTH
    par = lab & par_mask(t, ref)
    sets = (("all labels", lab), ("without the PAR labels", lab & ~par))
    runs = {}
    for spec in a.runs:
        name, path = spec.split("=", 1)
        runs[name] = dict(np.load(path))
        assert runs[name]["placed"].shape == t["cls"].shape, f"{name}: the mate count differs from the truth's"
    tm = times(a.time)
    w = sys.stdout.write
    w(f"# {a.label}: with and without the labels in chrX's PARs\n\nProduced by `truth_nopar.py` "
      "(bench/truth_nopar.py).\n\n")
    w(f"Labelled mates: {int(lab.sum()):,}; with a truth in chrX's PARs: {int(par.sum()):,} "
      f"({100.0 * par.sum() / lab.sum():.3f} %).\n\n")
    rows = []
    for title, m in sets:
        res = {name: score(r, t, m) for name, r in runs.items()}
        ns = next(iter(res.values()))["ns"]
        w(f"**{title[0].upper() + title[1:]}** ({int(m.sum()):,} mates). Misplaced per million among each run's N "
          "most confident placed labelled mates, at N = each share of them; MAPQ >= 20: the run's own confident "
          "mates.\n\n")
        w("| run | at the truth | " + " | ".join(f"{100 * s:.2f} % (N = {k:,})" for s, k in zip(SHARES, ns)) +
          " | MAPQ >= 20: share / misplaced per million | CPU / memory |\n|---|---:|" + "---:|" * len(ns) +
          "---:|---:|\n")
        for name, v in res.items():
            conf_pm = 1e6 * v["conf_bad"] / v["conf"] if v["conf"] else float("nan")
            w(f"| {name} | {100.0 * v['at_truth'] / v['labelled']:.3f} % | " +
              " | ".join(f"{x:,.1f}" for x in v["per_m"]) +
              f" | {100.0 * v['conf'] / v['labelled']:.3f} % / {conf_pm:,.1f} | {cost(tm, name)} |\n")
            rows.append([a.label, title, name, v["labelled"], v["at_truth"]] + [f"{x:.3f}" for x in v["per_m"]] +
                        [v["conf"], v["conf_bad"]])
        w("\n")
    w("**The PAR labels alone.** At the truth, and at the run's own MAPQ >= 20 there (median MAPQ of the placed).\n\n"
      "| run | at the truth | MAPQ >= 20 | median MAPQ |\n|---|---:|---:|---:|\n")
    for name, r in runs.items():
        ok = ok_of(r, t)
        mq = r["mapq"].astype(np.int64)
        placed = par & r["placed"]
        n = int(par.sum())
        med = f"{float(np.median(mq[placed])):.0f}" if placed.any() else "–"
        w(f"| {name} | {100.0 * (par & ok).sum() / n:.2f} % | {100.0 * (placed & (mq >= MAPQ_MIN)).sum() / n:.2f} % "
          f"| {med} |\n" if n else f"| {name} | – | – | – |\n")
    w("\nCPU: user + system; memory: peak resident.\n")
    if a.tsv:
        with open(a.tsv, "w", newline="") as f:
            c = csv.writer(f, delimiter="\t", lineterminator="\n")
            c.writerow(["test", "labels", "run", "labelled", "at_truth"] + [f"per_m_{s}" for s in SHARES] +
                       ["mapq20", "mapq20_misplaced"])
            c.writerows(rows)


if __name__ == "__main__":
    main()
