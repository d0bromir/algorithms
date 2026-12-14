#!/usr/bin/env python3
"""Two builds that place reads that fit several loci equally in different orders
(bench/VALIDATION_RESULTS.md, "Ties between copies").

  truth_ties.py truth.npz OLD.npz NEW.npz [NAME=RUN.npz ...] > report.md

The runs are truth_t2t.py place's. A mate is at its locus within 150 bp of its
truth, on its contig and strand. Prints the share at the locus of every run,
NEW - OLD with a 95 % interval (bootstrap over 500 blocks of read pairs), the
mates that NEW moved, by the kind of contig they left and reached, and the
shares in the strata of truth_lift.py that hold repeats.
"""
import sys

import numpy as np

STRATA = (("segmental duplications", 4), ("low mappability", 5), ("tandem repeats", 6),
          ("falsely duplicated genes (CMRG)", 8))
CHROMOSOMES = {str(c) for c in range(1, 23)} | {"X", "Y", "M", "MT"}


def main():
    t = np.load(sys.argv[1])
    truth, pos = t["cls"] == 0, t["tp"].astype(np.int64) - 1
    chrom = np.array([str(c).removeprefix("chr") in CHROMOSOMES for c in t["ref"]])

    def load(path):
        r = np.load(path)
        r = {k: r[k] for k in ("placed", "rc", "left", "strand")}
        r["left"] = r["left"].astype(np.int64)
        r["ok"] = truth & r["placed"] & (r["rc"] == t["tc"]) & (r["strand"] == t["ts"]) & (np.abs(r["left"] - pos) <= 150)
        return r

    runs = {"old": load(sys.argv[2]), "new": load(sys.argv[3])}
    runs.update((a.split("=", 1)[0], load(a.split("=", 1)[1])) for a in sys.argv[4:])
    old, new, n = runs["old"], runs["new"], int(truth.sum())
    print(f"Mates with a GRCh38 truth: {n:,}\n\n| stratum | mates | " + " | ".join(runs) + " |\n|---|---|" + "---|" * len(runs))
    rows = [("all", truth)] + [(name, truth & ((t["st"] >> bit & 1) == 1)) for name, bit in STRATA]
    for name, m in rows:
        print(f"| {name} | {int(m.sum()):,} | " + " | ".join(f"{100 * r['ok'][m].mean():.4f} %" for r in runs.values()) + " |")

    pairs = len(truth)
    block = np.arange(pairs) * 500 // pairs
    gain = np.bincount(block, (new["ok"].astype(int) - old["ok"]).sum(1), 500)
    size = np.bincount(block, truth.sum(1), 500)
    k = np.random.default_rng(1).integers(0, 500, (4000, 500))
    lo, hi = np.percentile(100 * gain[k].sum(1) / size[k].sum(1), [2.5, 97.5])
    print(f"\nnew - old: {100 * gain.sum() / n:+.4f} points, 95 % [{lo:+.4f}, {hi:+.4f}]\n")

    moved = truth & old["placed"] & new["placed"] & (
        (old["rc"] != new["rc"]) | (old["strand"] != new["strand"]) | (np.abs(old["left"] - new["left"]) > 150))
    a, b = chrom[old["rc"]], chrom[new["rc"]]
    print("| moved | mates | to the truth | away from it |\n|---|---|---|---|")
    for name, m in (("all", moved), ("within the chromosomes", moved & a & b), ("chromosome to unplaced contig", moved & a & ~b),
                    ("unplaced contig to chromosome", moved & ~a & b), ("between unplaced contigs", moved & ~a & ~b)):
        print(f"| {name} | {int(m.sum()):,} | {int((m & new['ok'] & ~old['ok']).sum()):,} | {int((m & old['ok'] & ~new['ok']).sum()):,} |")


if __name__ == "__main__":
    main()
