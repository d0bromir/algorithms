#!/usr/bin/env python3
"""truth_far.py: --far-copies cap against off on test H (held out) and test B, judged by their pair labels
(results/truth_2027-01_far/PLAN.txt).

  samtools view -F 0x900 RUN.bam | truth_far.py parse N REF.fai RUN.npz
  truth_far.py score TRUTH.npz OFF.npz CAP.npz [--label NAME] [--minibwa MINIBWA.npz]
      [--other NAME=NPZ ...] [--time NAME=FILE ...] [--tsv OUT.tsv] > report.md

parse keeps each mate's primary record as truth_search_miss.py parse does (contig, strand, unclipped leftmost
base, chrY's PARs moved to chrX, MAPQ, tier, AS, proper), and XJ, the best other proper pair found with the
mate elsewhere.

score first checks that the cap changed MAPQ alone (placements, tiers, AS and proper the same, MAPQ never
higher, lower only with XJ, and no XJ in OFF); otherwise nothing is judged. Misplaced: a labelled mate not on
its truth's contig and strand within 150 bp of its leftmost base (truth_mapq_pair.py eval). At N = 99.75 %,
99.29 %, 98 % and 95 % of the labelled mates, the misplaced among each run's N most confident placed labelled
mates, the boundary MAPQ pro rata (truth_mapq_pair.py's at_n); rule (1) of the plan on them. --minibwa adds
PR 184's W (truth_search_miss.py's sets: CERTA's MAPQ >= 20 more than 1 kb from minibwa, minibwa at the locus,
from OFF) and how many the cap brings below MAPQ 20. --other adds other aligners' placements (truth_t2t.py
place npz files) at the same N. --time: /usr/bin/time files (%e %U %S %M) of the runs by name."""

import argparse
import os
import re
import sys
from collections import Counter

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from truth_lift import CLS_TRUTH, Ref  # noqa: E402
from truth_mapq_pair import at_n  # noqa: E402
from truth_search_miss import MAPQ_MIN, NA, TIER, TIERS, sets, times, unclipped_left  # noqa: E402

SHARES = (0.9975, 0.9929, 0.98, 0.95)
LOCUS = 150
TAGS = re.compile(r"(?:^|\t)(XT:Z|AS:i|XJ:i):([^\t\n]+)")
SAME = ("placed", "rc", "left", "strand", "tier", "asc", "proper")


def cmd_parse(a):
    n, ref = a.n, Ref(a.fai)
    out = dict(placed=np.zeros((n, 2), bool), rc=np.full((n, 2), -1, np.int64), left=np.zeros((n, 2), np.int64),
               strand=np.zeros((n, 2), np.int8), mapq=np.zeros((n, 2), np.uint8),
               tier=np.full((n, 2), -1, np.int8), asc=np.full((n, 2), NA, np.int16),
               xj=np.full((n, 2), NA, np.int16), proper=np.zeros((n, 2), bool), seen=np.zeros((n, 2), bool))
    records = 0
    for line in sys.stdin:
        if line[0] == "@":
            continue
        t = line.split("\t", 11)
        flag = int(t[1])
        if flag & 0x900:
            continue
        i, m = int(t[0][1:]), 1 if flag & 128 else 0
        records += 1
        out["seen"][i, m] = True
        tg = dict(TAGS.findall(t[11])) if len(t) > 11 else {}
        out["tier"][i, m] = TIER.get(tg.get("XT:Z", ""), -1)
        for k, key in (("asc", "AS:i"), ("xj", "XJ:i")):
            if key in tg:
                out[k][i, m] = max(NA + 1, min(32767, int(tg[key])))
        if flag & 4:
            continue
        c = ref.index.get(t[2])
        if c is None:
            continue
        out["placed"][i, m] = True
        out["rc"][i, m] = c
        out["left"][i, m] = unclipped_left(int(t[3]), t[5])
        out["strand"][i, m] = 1 if flag & 16 else 0
        out["mapq"][i, m] = min(int(t[4]), 255)
        out["proper"][i, m] = bool(flag & 2)
    ref.par_to_x(out["rc"], out["left"])
    out["rc"] = out["rc"].astype(np.int16)
    out["left"] = out["left"].astype(np.int32)
    np.savez(a.out, **out)
    print(f"[parse] {records} primary records; {int(out['seen'].sum())} mates seen, "
          f"{int(out['placed'].sum())} placed, {int((out['xj'] != NA).sum())} with XJ", file=sys.stderr)


def ok_of(r, t):
    return (r["placed"] & (r["rc"] == t["tc"]) & (r["strand"] == t["ts"])
            & (np.abs(r["left"].astype(np.int64) - (t["tp"].astype(np.int64) - 1)) <= LOCUS))


def cmd_score(a):
    t = dict(np.load(a.truth))
    off, cap = dict(np.load(a.off)), dict(np.load(a.cap))
    n = t["cls"].shape[0]
    assert off["placed"].shape[0] == n and cap["placed"].shape[0] == n, "pair counts differ"
    w = sys.stdout.write
    w(f"# --far-copies cap against off: {a.label}\n\nProduced by `truth_far.py score` (bench/truth_far.py); "
      "the plan is results/truth_2027-01_far/PLAN.txt.\n\n")

    # The cap changes MAPQ alone.
    bad = [k for k in SAME if not np.array_equal(off[k], cap[k])]
    fell = cap["mapq"] < off["mapq"]
    has = cap["xj"] != NA
    problems = bad[:]
    if (cap["mapq"] > off["mapq"]).any():
        problems.append(f"MAPQ higher on {int((cap['mapq'] > off['mapq']).sum()):,} mates")
    if (fell & ~has).any():
        problems.append(f"MAPQ lower without XJ on {int((fell & ~has).sum()):,} mates")
    if (off["xj"] != NA).any():
        problems.append(f"XJ in OFF on {int((off['xj'] != NA).sum()):,} mates")
    if not np.array_equal(off["seen"], cap["seen"]) or not off["seen"].all():
        problems.append("not every mate seen in both")
    if problems:
        w("**Check: FAILS, nothing is judged:** " + "; ".join(problems) + "\n")
        sys.exit(1)
    w("**Check:** the cap changed MAPQ alone: placements, tiers, AS and proper flags are the same; MAPQ is never "
      "higher and is lower only with XJ; OFF has no XJ.\n\n")

    lab = t["cls"] == CLS_TRUTH
    nt = int(lab.sum())
    ns = [int(round(s * nt)) for s in SHARES]
    runs = {"off": off, "cap": cap}
    for spec in a.other:
        name, p = spec.split("=", 1)
        runs[name] = dict(np.load(p))
    tm = times(a.time)
    res = {}
    for name, r in runs.items():
        sel = r["placed"] & lab
        ok = ok_of(r, t)
        mq = r["mapq"].astype(np.int64)
        res[name] = ([at_n(mq[sel], ~ok[sel], k) for k in ns],
                     int((sel & (mq >= MAPQ_MIN) & ~ok).sum()), int((sel & (mq >= MAPQ_MIN)).sum()))
    w(f"Labelled mates: {nt:,}. Misplaced among each run's N most confident placed labelled mates (the boundary "
      "MAPQ pro rata), at N = each share of the labelled mates; confident: MAPQ >= 20.\n\n")
    w("| run | " + " | ".join(f"{100 * s:.2f} % (N = {k:,})" for s, k in zip(SHARES, ns)) +
      " | sum | confident mates | confident errors | CPU | memory |\n|---|" + "---:|" * (len(ns) + 5) + "\n")
    for name, (row, ce, cm) in res.items():
        cpu, mem = tm.get(name, (None, None))
        w(f"| {name} | " + " | ".join(f"{v:,.1f}" for v in row) + f" | {sum(row):,.1f} | {cm:,} | {ce:,} | " +
          f"{f'{cpu:,.0f} s' if cpu else '–'} | {f'{mem:.2f} GiB' if mem else '–'} |\n")
    w("\nCPU: user + system; memory: peak resident. Other aligners' runs are earlier ones, on another host state.\n\n")

    # Rule (1).
    o, c = res["off"][0], res["cap"][0]
    worst = max((cv - ov) / ov if ov else (0.0 if cv == ov else float("inf")) for ov, cv in zip(o, c))
    holds = sum(c) < sum(o) and worst <= 0.01
    w(f"**Rule (1):** misplaced summed over the four N {sum(o):,.1f} -> {sum(c):,.1f} "
      f"({sum(c) - sum(o):+,.1f}); largest rise at one N {100 * worst:+.2f} % (at most +1 %): "
      f"**{'holds' if holds else 'fails'}**.\n\n")
    if a.tsv:
        with open(a.tsv, "w") as f:
            f.write("label\tshare\tN\toff\tcap\n")
            for s, k, ov, cv in zip(SHARES, ns, o, c):
                f.write(f"{a.label}\t{s}\t{k}\t{ov:.3f}\t{cv:.3f}\n")

    # At the off run's own confidence levels.
    sel = off["placed"] & lab
    w("At the off run's own MAPQ levels (N = its placed labelled mates at or above the level):\n\n"
      "| level | N | off | cap |\n|---|---:|---:|---:|\n")
    for lv in (20, 40, 60):
        k = int((sel & (off["mapq"] >= lv)).sum())
        vals = []
        for r in (off, cap):
            s2 = r["placed"] & lab
            vals.append(at_n(r["mapq"].astype(np.int64)[s2], ~ok_of(r, t)[s2], k))
        w(f"| MAPQ >= {lv} | {k:,} | {vals[0]:,.1f} | {vals[1]:,.1f} |\n")
    w("\n")

    # What the cap did.
    okc = ok_of(off, t)
    w(f"Mates with XJ: {int(has.sum()):,}; MAPQ lowered: {int(fell.sum()):,}, of them labelled "
      f"{int((fell & lab).sum()):,}: misplaced {int((fell & lab & ~okc).sum()):,}, at the locus "
      f"{int((fell & lab & okc).sum()):,}.\n\n")
    w("| tier | mapped | XJ | MAPQ lowered | lowered, misplaced | lowered, at the locus | off MAPQ >= 20 -> below |"
      "\n|---|---:|---:|---:|---:|---:|---:|\n")
    for k, name in enumerate(TIERS):
        m = off["placed"] & (off["tier"] == k)
        if not m.any():
            continue
        drop = m & (off["mapq"] >= MAPQ_MIN) & (cap["mapq"] < MAPQ_MIN)
        w(f"| {name} | {int(m.sum()):,} | {int((m & has).sum()):,} | {int((m & fell).sum()):,} | "
          f"{int((m & fell & lab & ~okc).sum()):,} | {int((m & fell & lab & okc).sum()):,} | {int(drop.sum()):,} |\n")
    s_pair = off["asc"].astype(np.int64).sum(axis=1, keepdims=True)
    d = np.broadcast_to(s_pair, off["asc"].shape) - cap["xj"].astype(np.int64)
    both = (off["asc"] != NA).all(axis=1, keepdims=True)
    for title, m in (("mates with XJ", has & both), ("mates whose MAPQ fell", fell & both)):
        cnt = Counter(d[m].tolist())
        w(f"\nS - XJ (S: the pair's two AS), {title}: " + ", ".join(f"{k}: {v:,}" for k, v in sorted(cnt.items())))
    dec = Counter(zip((off["mapq"][fell] // 10 * 10).tolist(), (cap["mapq"][fell] // 10 * 10).tolist()))
    w("\n\nMAPQ lowered, decade before -> after: " +
      ", ".join(f"{x}->{y}: {v:,}" for (x, y), v in sorted(dec.items(), reverse=True)) + "\n")

    if a.minibwa:
        mb = dict(np.load(a.minibwa))
        assert mb["placed"].shape[0] == n, "minibwa's pair count differs"
        W = sets(t, mb, off)["Mr"]
        k = int(W.sum())
        lo = W & (cap["mapq"] < MAPQ_MIN)
        w(f"\nPR 184's W (from the off run): {k:,} mates; the cap brings {int(lo.sum()):,} below MAPQ 20 "
          f"(MAPQ 0: {int((W & (cap['mapq'] == 0)).sum()):,}); with XJ {int((W & has).sum()):,}.\n")
        w("| tier | W | with XJ | below MAPQ 20 |\n|---|---:|---:|---:|\n")
        for j, name in enumerate(TIERS):
            m = W & (off["tier"] == j)
            if m.any():
                w(f"| {name} | {int(m.sum()):,} | {int((m & has).sum()):,} | {int((m & lo).sum()):,} |\n")


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest="cmd", required=True)
    q = sub.add_parser("parse")
    q.add_argument("n", type=int)
    q.add_argument("fai")
    q.add_argument("out")
    q.set_defaults(fn=cmd_parse)
    q = sub.add_parser("score")
    q.add_argument("truth")
    q.add_argument("off")
    q.add_argument("cap")
    q.add_argument("--label", default="")
    q.add_argument("--minibwa")
    q.add_argument("--other", action="append", default=[])
    q.add_argument("--time", action="append", default=[])
    q.add_argument("--tsv")
    q.set_defaults(fn=cmd_score)
    a = p.parse_args()
    a.fn(a)


if __name__ == "__main__":
    main()
