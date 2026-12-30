#!/usr/bin/env python3
"""truth_left_out.py: the MAPQ each aligner gives the test B mates that its labels leave out by design
(results/truth_2026-12_left_out/PLAN.txt).

  truth_left_out.py hap N OUT.npz < CERTA_ON_A_HAPLOTYPE.sam
  truth_left_out.py run N REF.fai OUT.npz < ON_GRCH38.sam        (or its first five fields)
  truth_left_out.py report REF.fai STRAT_DIR BENCH_BED PAIR_TRUTH.npz MAT.npz PAT.npz FEAT.npz
                    t2t=RUN.npz pair=RUN.npz minibwa=PLACE.npz [--time NAME=FILE.time ...] > report.md

- hap: each mate's own-genome state on one haplotype genome, from CERTA's default-mode records there
  (reads named b<pair index>), as vc/fp_unlabelled.py reads them: unique, tied, a second locus within 1 edit,
  SR, pair unique, pair within the margin, not placed (no record: the fallback FASTQ), other.
- run: each mate's primary placement on GRCh38 and its MAPQ.
- report: the plan's measure and rule, and what it reports besides. PAIR_TRUTH.npz: truth_label.py's truth
  with the pair labels; PLACE.npz: truth_t2t.py place's arrays (placed, rc, left, strand, mapq); FEAT.npz:
  truth_mapq_pair.py feat's arrays, for CERTA's tier; --time: /usr/bin/time -f '%e\t%U\t%S\t%M' files.
"""
import argparse
import os
import re
import sys
from collections import Counter

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from truth_eval import TIER, TIERS  # noqa: E402
from truth_lift import CLS_EXCL, CLS_NOLIN, CLS_TRUTH, CLS_UNLAB, STRATA, Ref, Strata  # noqa: E402

NO_SUB = -32768  # CERTA's XS when no other locus was found
MARGIN, PAIR_MARGIN = 2, 10  # truth_label.py's defaults, as test B's labels were made
TAG = re.compile(r"\t(XT:Z|XE:i|XR:i|XD:i|XB:i|AS:i|XS:i):([^\t\n]+)")
UNIQUE, TIED, NEAR, SR, PAIR_UNIQUE, PAIR_WITHIN, NOT_PLACED, OTHER = range(8)
STATE = ("unique", "tied", "a second locus within 1 edit", "SR", "pair unique", "pair within the margin",
         "not placed", "other")
REPEAT = (TIED, NEAR, SR, PAIR_WITHIN)
LAB, NOLIN, EXCL, UNIQ, REP2, REP1, NP2, OTH = range(8)
CLASS = ("labelled", "no linear truth", "excluded", "unique on a haplotype, unlabelled by the other rules",
         "a repeat on both haplotypes", "a repeat on one, not placed on the other", "not placed on either haplotype",
         "other")
U = (REP2, REP1, NP2)
SPAN, LOCUS, FLOOR = 150, 150, 5
BIT = {name: i for i, (name, _, _) in enumerate(STRATA)}
RUNS = (("t2t", "CERTA `--t2t` refit"), ("pair", "CERTA refit, no `--t2t`"), ("minibwa", "minibwa"))


def cmd_hap(a):
    n = a.n
    tier = np.full((n, 2), -1, np.int8)
    d = np.full((n, 2), -1, np.int16)
    margin = np.zeros((n, 2), np.int16)
    ties = np.zeros((n, 2), np.int16)
    score = np.zeros((n, 2), np.int32)
    xs = np.full((n, 2), NO_SUB, np.int32)
    records = 0
    for line in sys.stdin:
        if line[0] == "@":
            continue
        t = line.split("\t", 11)
        flag = int(t[1])
        if flag & 0x904:
            continue
        i, m = int(t[0][1:]), 1 if flag & 128 else 0
        tg = dict(TAG.findall("\t" + t[11])) if len(t) > 11 else {}
        records += 1
        tier[i, m] = TIER.get(tg.get("XT:Z", ""), 99)
        e = int(tg.get("XE:i", "-1"))
        d[i, m] = e
        if e >= 0:
            xd, xr = int(tg.get("XD:i", "-1")), int(tg.get("XR:i", "-1"))
            margin[i, m] = (xd if xd >= 0 else xr + 1) - e
            ties[i, m] = int(tg.get("XB:i", "1"))
        score[i, m] = int(tg.get("AS:i", "0"))
        xs[i, m] = int(tg.get("XS:i", str(NO_SUB)))
    placed = tier >= 0
    st = np.full((n, 2), NOT_PLACED, np.int8)
    st[placed] = OTHER
    s01 = placed & ((tier == TIER["S0"]) | (tier == TIER["S1"])) & (d >= 0)
    st[s01 & (ties == 1) & (margin >= MARGIN)] = UNIQUE
    st[s01 & (ties > 1)] = TIED
    st[s01 & (ties == 1) & (margin < MARGIN)] = NEAR
    st[placed & (tier == TIER["SR"])] = SR
    pr = placed & (tier == TIER["PR"])
    # The pair's score: this mate's AS and its mate's on the same haplotype (0 when the mate has no record).
    pu = pr & (xs > NO_SUB) & (score + score[:, ::-1] - xs >= PAIR_MARGIN)
    st[pu] = PAIR_UNIQUE
    st[pr & ~pu] = PAIR_WITHIN
    np.savez(a.out, state=st, ties=ties)
    print(f"[hap] {records:,} primary records; " +
          ", ".join(f"{STATE[k]} {int((st == k).sum()):,}" for k in range(len(STATE))), file=sys.stderr)


def cmd_run(a):
    n, ref = a.n, Ref(a.fai)
    placed = np.zeros((n, 2), bool)
    rc = np.full((n, 2), -1, np.int16)
    left = np.zeros((n, 2), np.int32)
    strand = np.zeros((n, 2), np.int8)
    mapq = np.zeros((n, 2), np.uint8)
    records = 0
    for line in sys.stdin:
        if line[0] == "@":
            continue
        t = line.split("\t", 5)
        flag = int(t[1])
        if flag & 0x900:
            continue
        records += 1
        if flag & 4:
            continue
        c = ref.index.get(t[2])
        if c is None:
            continue
        i, m = int(t[0][1:]), 1 if flag & 128 else 0
        placed[i, m] = True
        rc[i, m] = c
        left[i, m] = int(t[3]) - 1
        strand[i, m] = 1 if flag & 16 else 0
        mapq[i, m] = min(int(t[4]), 255)
    np.savez(a.out, placed=placed, rc=rc, left=left, strand=strand, mapq=mapq)
    print(f"[run] {records:,} primary records, {int(placed.sum()):,} placed", file=sys.stderr)


def classes(truth, h0, h1):
    """Each mate's class: its truth class, or for an unlabelled mate why (fp_unlabelled.py's own())."""
    rep0, rep1 = np.isin(h0, REPEAT), np.isin(h1, REPEAT)
    unl = truth == CLS_UNLAB
    c = np.full(truth.shape, OTH, np.int8)
    c[unl & (rep0 | rep1)] = REP1
    c[unl & (h0 == NOT_PLACED) & (h1 == NOT_PLACED)] = NP2
    c[unl & rep0 & rep1] = REP2
    c[unl & np.isin(h0, (UNIQUE, PAIR_UNIQUE)) | unl & np.isin(h1, (UNIQUE, PAIR_UNIQUE))] = UNIQ
    c[truth == CLS_TRUTH] = LAB
    c[truth == CLS_NOLIN] = NOLIN
    c[truth == CLS_EXCL] = EXCL
    return c


def regions(strata, r):
    """Per mate: placed in GIAB's low-map regions outside segdups, and in segdups ([left, left + 150))."""
    lm = np.zeros(r["placed"].shape, bool)
    sd = np.zeros(r["placed"].shape, bool)
    for m in range(2):
        rc = np.where(r["placed"][:, m], r["rc"][:, m].astype(np.int64), -1)
        b = strata.bits(rc, r["left"][:, m].astype(np.int64), SPAN)
        lm[:, m] = ((b >> BIT["lowmap_segdup"]) & 1).astype(bool) & ~((b >> BIT["segdup"]) & 1).astype(bool)
        sd[:, m] = ((b >> BIT["segdup"]) & 1).astype(bool)
    return lm & r["placed"], sd & r["placed"]


def same_locus(x, y):
    return x["placed"] & y["placed"] & (x["rc"] == y["rc"]) & \
        (np.abs(x["left"].astype(np.int64) - y["left"].astype(np.int64)) <= LOCUS)


def cost(path):
    if not path:
        return "n.m.", "n.m."
    with open(path) as f:
        w, u, s, kb = f.readline().split("\t")[:4]
    return f"{float(u) + float(s):,.0f} s", f"{int(kb) / 1048576:.1f} GiB"


def cmd_report(a):
    ref = Ref(a.fai)
    strata = Strata(ref, a.strat, a.bench)
    t = np.load(a.truth)
    truth, tc, tp, ts = (t[k] for k in ("cls", "tc", "tp", "ts"))
    h0, h1 = np.load(a.mat)["state"], np.load(a.pat)["state"]
    cls = classes(truth, h0, h1)
    tied2 = (truth == CLS_UNLAB) & np.isin(h0, (TIED, SR)) & np.isin(h1, (TIED, SR))
    u = np.isin(cls, U)
    runs = {}
    for spec in a.runs:
        k, path = spec.split("=", 1)
        z = np.load(path)
        runs[k] = {f: z[f] for f in ("placed", "rc", "left", "strand", "mapq")}
    times = dict(x.split("=", 1) for x in a.time)
    lab = {}
    for k, _ in RUNS:
        r = runs[k]
        r["lm"], r["sd"] = regions(strata, r)
        r["q5"] = r["placed"] & (r["mapq"] >= FLOOR)
        r["q20"] = r["placed"] & (r["mapq"] >= 20)
        r["cpu"], r["mem"] = cost(times.get(k))
        ok = r["placed"] & (r["rc"].astype(np.int64) == tc.astype(np.int64)) & (r["strand"] == ts) & \
            (np.abs(r["left"].astype(np.int64) + 1 - tp.astype(np.int64)) <= LOCUS)
        lab[k] = (truth == CLS_TRUTH) & r["placed"] & ~ok
    n = int(truth.size)
    print("# The MAPQ each aligner gives the test B mates its labels leave out\n")
    print(f"Test B: {truth.shape[0]:,} pairs, {n:,} mates. U (left out by design): "
          f"{int(u.sum()):,} mates ({100 * u.mean():.2f} %). Region: GIAB's low-map regions outside segdups, "
          f"by each run's own placement ([POS, POS + {SPAN}) overlapping them). Counted: primary records with "
          f"MAPQ >= {FLOOR}.\n")

    print("## The plan's measure\n")
    print("| run | U placed in the region | N: U there at MAPQ >= 5 | N / minibwa's | labelled there at MAPQ >= 5 "
          "| / minibwa's | CPU | memory |")
    print("|---|---:|---:|---:|---:|---:|---:|---:|")
    N = {k: int((u & runs[k]["lm"] & runs[k]["q5"]).sum()) for k, _ in RUNS}
    L = {k: int(((cls == LAB) & runs[k]["lm"] & runs[k]["q5"]).sum()) for k, _ in RUNS}
    for k, name in RUNS:
        r = runs[k]
        print(f"| {name} | {int((u & r['lm']).sum()):,} | **{N[k]:,}** | {N[k] / max(N['minibwa'], 1):.3f} | "
              f"{L[k]:,} | {L[k] / max(L['minibwa'], 1):.3f} | {r['cpu']} | {r['mem']} |")
    ratio = N["t2t"] / max(N["minibwa"], 1)
    if N["minibwa"] < 1000:
        verdict = "too few (N(minibwa) < 1,000): no conclusion"
    elif ratio >= 1.2:
        verdict = (f"N(t2t) / N(minibwa) = {ratio:.3f} >= 1.2: CERTA counts far more of the reads the labels "
                   "leave out. Next: refit the models with those reads in")
    else:
        verdict = (f"N(t2t) / N(minibwa) = {ratio:.3f} < 1.2: test B does not show that the models' MAPQ on those "
                   "reads makes HG002's low-map excess. Next: how the reads at the excess sites are aligned")
    print(f"\n**Rule:** {verdict}.\n")

    print("## By class (reported, not judged)\n")
    print("| class | mates | run | placed | MAPQ >= 5 | >= 5 in the region | >= 5 in segdups | >= 20 in the region "
          "| CPU | memory |")
    print("|---|---:|---|---:|---:|---:|---:|---:|---:|---:|")
    rows = [(CLASS[c], cls == c) for c in (LAB, UNIQ, REP2, REP1, NP2, OTH, NOLIN, EXCL)]
    rows.insert(2, ("U: all three below", u))
    rows.insert(4, ("of which tied (or SR) on both haplotypes", tied2))
    for name, sel in rows:
        for k, rn in RUNS:
            r = runs[k]
            q5 = sel & r["q5"]
            print(f"| {name} | {int(sel.sum()):,} | {rn} | {int((sel & r['placed']).sum()):,} | {int(q5.sum()):,} | "
                  f"{int((q5 & r['lm']).sum()):,} | {int((q5 & r['sd']).sum()):,} | "
                  f"{int((sel & r['q20'] & r['lm']).sum()):,} | {r['cpu']} | {r['mem']} |")

    print("\n## Labelled mates misplaced at MAPQ >= 5 (reported)\n")
    print("Misplaced: another contig or strand, or over 150 bp from the truth.\n")
    print("| run | labelled at MAPQ >= 5 | misplaced | per million | in the region: at MAPQ >= 5 | misplaced "
          "| per million | CPU | memory |")
    print("|---|---:|---:|---:|---:|---:|---:|---:|---:|")
    for k, rn in RUNS:
        r = runs[k]
        q = (cls == LAB) & r["q5"]
        mis, ql, misl = lab[k] & r["q5"], q & r["lm"], lab[k] & r["q5"] & r["lm"]
        print(f"| {rn} | {int(q.sum()):,} | {int(mis.sum()):,} | {1e6 * mis.sum() / max(q.sum(), 1):,.0f} | "
              f"{int(ql.sum()):,} | {int(misl.sum()):,} | {1e6 * misl.sum() / max(ql.sum(), 1):,.0f} | "
              f"{r['cpu']} | {r['mem']} |")

    print("\n## U's mates the `--t2t` refit counts in the region (reported)\n")
    c, mb = runs["t2t"], runs["minibwa"]
    sel = u & c["lm"] & c["q5"]
    same = same_locus(c, mb) & (c["strand"] == mb["strand"])
    states = (("minibwa: the same locus, MAPQ >= 5", same & mb["q5"]),
              ("minibwa: the same locus, MAPQ < 5", same & ~mb["q5"]),
              ("minibwa: elsewhere, MAPQ >= 5", mb["placed"] & ~same & mb["q5"]),
              ("minibwa: elsewhere, MAPQ < 5", mb["placed"] & ~same & ~mb["q5"]),
              ("minibwa: not placed", ~mb["placed"]))
    print("| class | counted by the `--t2t` refit | " + " | ".join(s for s, _ in states) + " |")
    print("|---|---:|" + "---:|" * len(states))
    for name, cs in [(CLASS[x], cls == x) for x in U] + [("U", u)]:
        s = sel & cs
        print(f"| {name} | {int(s.sum()):,} | " + " | ".join(f"{int((s & v).sum()):,}" for _, v in states) + " |")
    f = np.load(a.feat)
    fz = {k: f[k] for k in ("placed", "rc", "left")}
    tier = f["tier"]
    at = same_locus(c, fz)
    tc = Counter()
    for i, m in zip(*np.nonzero(sel)):
        tc[TIERS[tier[i, m]] if at[i, m] and 0 <= tier[i, m] < len(TIERS) else "not the same locus in the feature run"] += 1
    print("\nTheir tier on GRCh38 (the `--feature-tags` run of the same build, where it places them at the same "
          "locus): " + ", ".join(f"{k} {v:,}" for k, v in tc.most_common()) + ".")
    print("\nTheir MAPQ in the `--t2t` refit: " + ", ".join(
        f"{lo}-{hi} {int((sel & (c['mapq'] >= lo) & (c['mapq'] <= hi)).sum()):,}"
        for lo, hi in ((5, 19), (20, 39), (40, 59), (60, 255))) + "; without `--t2t`, below 5: "
        f"{int((sel & ~runs['pair']['q5']).sum()):,}.")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("hap")
    p.add_argument("n", type=int)
    p.add_argument("out")
    p.set_defaults(fn=cmd_hap)
    p = sub.add_parser("run")
    p.add_argument("n", type=int)
    p.add_argument("fai")
    p.add_argument("out")
    p.set_defaults(fn=cmd_run)
    p = sub.add_parser("report")
    for x in ("fai", "strat", "bench", "truth", "mat", "pat", "feat"):
        p.add_argument(x)
    p.add_argument("runs", nargs=3, help="t2t=RUN.npz pair=RUN.npz minibwa=PLACE.npz")
    p.add_argument("--time", action="append", default=[], help="NAME=FILE.time")
    p.set_defaults(fn=cmd_report)
    a = ap.parse_args()
    a.fn(a)


if __name__ == "__main__":
    main()
