#!/usr/bin/env python3
"""Post hoc (2027-01-02, after PLAN.txt's rule was read): where the R1 estimate's extra misplaced mates come from.

  posthoc.py TRUTH.npz FAI CHAIN STRAT_DIR DEFAULT.npz T2T.npz BWA_T2T.npz [--index T2T.cidx]
      [--time default=FILE --time t2t=FILE] > posthoc.md

It takes truth_t2t_regions.py's arguments. Counted class by class, R1 would keep 95-98 % of --t2t's gain,
while the estimate keeps 72-76 % at 98 and 95 %. For each N, without chrX's PAR labels: the misplaced mates in
the N of the default build, --t2t and the R1 estimate, by BWA-MEM2's T2T placement. Then the estimate's
misplaced mates in its N that lie outside R1 and that --t2t leaves out of its N ("extra"): whether BWA-MEM2
lifts them to their truth from T2T-CHM13, its MAPQ there, whether CERTA's placement lies in R1's regions, and
the MAPQ of each run.
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
from truth_far import SHARES, ok_of  # noqa: E402
from truth_t2t_regions import Setup, class_table, parser, top_weights  # noqa: E402


def main():
    e = Setup(parser().parse_args())
    t, d, x, w = e.t, e.d, e.x, e.w
    m = e.lab & ~e.par
    nl = int(m.sum())
    ns = [int(round(s * nl)) for s in SHARES]
    out = sys.stdout.write
    out("# Post hoc: the R1 estimate's extra misplaced mates (test H, without the PAR labels)\n\n"
        "Produced by `posthoc.py` (this folder), after PLAN.txt's rule was read.\n\n"
        "**Misplaced mates in each run's N**, by where BWA-MEM2 places them on T2T-CHM13.\n\n")
    class_table(e, m, ("default", "t2t", "R1"), ns, out)

    h = e.runs["R1"]
    ok_h = ok_of(h, t)
    wok = ok_of(w, t)
    dreg = e.reg["R1"].hit(np.where(d["placed"], d["rc"], -1), d["left"])
    cpu = " / ".join(f"{e.tm[k][0]:,.0f} s" if k in e.tm else "not measured" for k in ("default", "t2t"))
    mem = " / ".join(f"{e.tm[k][1]:.2f} GiB" if k in e.tm else "not measured" for k in ("default", "t2t"))
    out("\n**The extra mates**: misplaced, in the R1 estimate's N, outside R1, and outside --t2t's N.\n\n"
        "| N | extra | BWA-MEM2 lifts to the truth | its T2T MAPQ >= 20 | CERTA's placement in R1's regions "
        "| median MAPQ: default / --t2t | CPU: default / --t2t | memory: default / --t2t |\n"
        "|---|---:|---:|---:|---:|---:|---:|---:|\n")
    for s, k in zip(SHARES, ns):
        wh = top_weights(h["mapq"].astype(np.int64), h["placed"] & m, k)
        wx = top_weights(x["mapq"].astype(np.int64), x["placed"] & m, k)
        extra = (wh > 0) & ~ok_h & ~e.member["R1"] & (wx == 0)
        n = int(extra.sum())
        if not n:
            out(f"| {100 * s:.2f} % | 0 | – | – | – | – | {cpu} | {mem} |\n")
            continue

        def pc(v):
            return f"{100.0 * (v & extra).sum() / n:.0f} %"

        out(f"| {100 * s:.2f} % | {n:,} | {pc(wok)} | {pc(w['mapq'] >= 20)} | {pc(dreg)} | "
            f"{np.median(d['mapq'][extra]):.0f} / {np.median(x['mapq'][extra]):.0f} | {cpu} | {mem} |\n")
    out("\nWeights: a mate at a run's boundary MAPQ counts pro rata in the first table; the second counts each "
        "mate with any weight in the estimate's N once. CPU: user + system; memory: peak resident. The estimate's "
        "memory is --t2t's peak with the T2T index masked to R1, and its CPU is not measured.\n")


if __name__ == "__main__":
    main()
