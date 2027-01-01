#!/usr/bin/env python3
"""truth_confident.py: test B's labelled mates that CERTA places with MAPQ >= 20 away from their truth while
minibwa is at it, under CERTA's objective and certificates (results/truth_2027-01_confident/PLAN.txt).

  truth_confident.py context TRUTH.npz MINIBWA.npz RUN.npz PAIR_MODEL_H [--time NAME=FILE ...] > context.md
  truth_confident.py select TRUTH.npz MINIBWA.npz RUN.npz REF.fai > NAMES.txt
  truth_confident.py fastq NAMES.txt R1.fq R2.fq OUT_1.fq OUT_2.fq
  truth_confident.py score TRUTH.npz MINIBWA.npz RUN.npz REF.fa SEL.sam SUB.sam PAIR_MODEL_H
      [--workers K] [--tsv RECORDS.tsv] > report.md

RUN.npz is truth_search_miss.py parse's output for CERTA's run. SEL.sam holds the selected pairs' primary
records from that run, and SUB.sam the same pairs mapped again with its options and --feature-tags.
PAIR_MODEL_H is certa/pair_model.h, for kBwaScale.

W is truth_search_miss.py's reverse-set M: labelled mates that CERTA places with MAPQ >= 20 and not at the
locus, that minibwa places at the locus, more than 1 kb from CERTA or on another contig. W' is its lost-set
C, the mirror.

Each W mate and its partner are aligned again over GRCh38, with CERTA's scores (vc/near_above.py's align)
and by unit-cost edits (near_above.py's edits, 'N' never matching):
- the mate at its truth (s_t, e_t) and near its record (s_c, e_c);
- the partner in the truth's pair (s_pt): at its own truth, or its best alignment in the proper-pair window
  of the mate's truth alignment;
- the partner near its record (s_pc).
V is the two mates' scores, minus 17 unless the pair is proper (pair.h: opposite strands, the reverse mate's
first aligned base 0 to 850 bases after the forward mate's). The classes, the far-copy cap and the checks
are PLAN.txt's."""

import argparse
import math
import os
import re
import sys
from collections import Counter

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "vc"))
from near_above import align, cigar_score, edits  # noqa: E402
from truth_lift import STRATA  # noqa: E402
from truth_search_miss import (FAR, LOCUS, MAPQ_MIN, NA, PAD, TIERS, UNPAIRED, Fasta, elsewhere, load,  # noqa: E402
                               pct, ref_span, revcomp, sets, times, unclipped_left)

MAXD = 850        # pair.h's max_dist: the proper-pair distance
MARGIN = 10       # the pair labels' margin: below it, a pair is not certified unique
KMATCH, KMIS = 1, 4
CLASSES = ("a check fails", "search miss", "tie", "close (1-9)", "clear (10+)")
LEVELS = ((20, 29), (30, 39), (40, 49), (50, 54), (55, 59), (60, 60))
DROP = ("XO", "XN", "XM")  # the tags --feature-tags adds
TAG = re.compile(r"^([A-Za-z][A-Za-z0-9]):([AifZHB]):(.*)$")
EVERY = lambda d: np.ones(d.shape, bool)  # noqa: E731


def scale_of(path):
    """kBwaScale of certa/pair_model.h: the model's Phred m on BWA-MEM's scale."""
    s = open(path).read()
    body = s[s.index("kBwaScale[kBwaScaleMax + 1] = {"):]
    return [int(v) for v in re.findall(r"\d+", body[body.index("{") + 1:body.index("}")])]


def mapq_se(score, sub, L):
    """certa/interval.h's mapq_se: BWA-MEM's single-end MAPQ (mapQ_coef_len 50), sub at least 19."""
    sub = max(sub, 19)
    if score <= 0 or sub >= score:
        return 0
    ln = float(L)
    identity = 1.0 - (ln * KMATCH - score) / (KMATCH + KMIS) / ln
    t = 1.0 if ln < 50 else math.log(50.0) / math.log(ln)
    t *= identity * identity
    return min(max(int(6.02 * (score - sub) / KMATCH * t * t + 0.499), 0), 60)


def mapq_margin(d):
    """certa/interval.h's mapq_margin: BWA-MEM's raw_mapq of a pair score margin, in [0, 60]."""
    return min(max(int(6.02 * d / KMATCH + 0.499), 0), 60)


def capped(mapq, xp, cap, scale):
    """pair_model.h's apply_near_cap on BWA-MEM's scale: the MAPQ written after a cap."""
    if cap >= 60:
        return mapq
    if xp is not None and xp >= 0:
        m = 0
        while m < len(scale) - 1 and scale[m + 1] <= cap:
            m += 1
        return scale[m] if xp > m else mapq
    return min(mapq, cap)


def tags_of(fields):
    out = {}
    for f in fields:
        x = TAG.match(f)
        if x:
            out[x.group(1)] = int(x.group(3)) if x.group(2) == "i" else x.group(3)
    return out


def read_sam(path):
    """Primary records by (pair index, mate): the fields and the tags."""
    recs = {}
    with open(path) as f:
        for line in f:
            if line[0] == "@":
                continue
            c = line.rstrip("\n").split("\t")
            flag = int(c[1])
            if flag & 0x900:
                continue
            k = (int(c[0][1:]), 1 if flag & 128 else 0)
            seq = c[9]
            recs[k] = dict(flag=flag, contig=c[2], pos=int(c[3]), mapq=int(c[4]), cigar=c[5], seq=seq,
                           orig=revcomp(seq) if flag & 16 else seq, fields=tuple(c[1:11]), tags=tags_of(c[11:]))
    return recs


def proper_pair(a, b):
    """CERTA's proper pair (pair.h) of two alignments (contig, strand, first aligned base); None: no pair."""
    if a is None or b is None or a[2] is None or b[2] is None or a[0] != b[0] or a[1] == b[1]:
        return False
    f, r = (a[2], b[2]) if a[1] == 0 else (b[2], a[2])
    return 0 <= r - f <= MAXD


# ---------------------------------------------------------------------------------------------- workers
FA = None


def init_worker(path):
    global FA
    FA = Fasta(path)


def at(query, contig, lo, hi):
    """The best alignment of query (on the reference's strand) over contig[lo, hi): (score, first aligned
    base, edits); (NA, None, None) where there is no reference."""
    win, ws = FA.fetch(contig, lo, hi)
    if not win:
        return NA, None, None
    r = align(query, win)
    e = edits(query, win, EVERY)
    return (r[0], ws + r[1], e) if r else (NA, None, e)


def near_record(rec):
    """(contig, strand, score, first aligned base, edits, the record's own CIGAR's score) near a record."""
    left = unclipped_left(rec["pos"], rec["cigar"])
    win, ws = FA.fetch(rec["contig"], left - PAD, rec["pos"] - 1 + ref_span(rec["cigar"]) + len(rec["seq"]) + PAD)
    st = 1 if rec["flag"] & 16 else 0
    if not win:
        return rec["contig"], st, NA, None, None, NA
    r = align(rec["seq"], win)
    e = edits(rec["seq"], win, EVERY)
    own = cigar_score(rec["seq"], win, ws, dict(pos=rec["pos"], cigar=rec["cigar"]))[0]
    return rec["contig"], st, r[0] if r else NA, ws + r[1] if r else None, e, own


def job(task):
    """task: (i, m, mate, partner), each dict(orig, truth=(contig, strand, left) or None, rec or None)."""
    i, m, x, y = task
    out = {}
    c, st, left = x["truth"]
    q = x["orig"] if st == 0 else revcomp(x["orig"])
    out["t"] = (c, st) + at(q, c, left - PAD, left + len(q) + PAD)
    out["c"] = near_record(x["rec"])
    out["pc"] = near_record(y["rec"]) if y["rec"] is not None else None
    po = y["orig"]
    if y["truth"] is not None:
        c2, st2, left2 = y["truth"]
        q2 = po if st2 == 0 else revcomp(po)
        out["pt"] = (c2, st2) + at(q2, c2, left2 - PAD, left2 + len(q2) + PAD) + ("its truth",)
    elif out["t"][3] is not None:
        a, st2 = out["t"][3], 1 - st
        q2 = po if st2 == 0 else revcomp(po)
        lo, hi = (a, a + MAXD + len(q2)) if st == 0 else (a - MAXD, a + len(q2))
        out["pt"] = (c, st2) + at(q2, c, lo, hi) + ("the window",)
    else:
        out["pt"] = None
    return i, m, out


# ---------------------------------------------------------------------------------------------- context
def cmd_context(a):
    t, mb, r = load(a.truth, a.minibwa, a.run)
    s = sets(t, mb, r)
    lab = s["lab"]
    scale = scale_of(a.pair_model)
    tm = times(a.time)
    nl = int(lab.sum())
    w = sys.stdout.write
    w("# Confident errors on test B's labelled mates, CERTA and minibwa\n\n")
    w("Produced by `truth_confident.py context` (bench/truth_confident.py); the plan is PLAN.txt.\n\n")
    w(f"Labelled mates: {nl:,}. Confident: MAPQ >= {MAPQ_MIN}. A confident error: confident and not at the "
      f"locus (the truth's contig and strand, within {LOCUS} bp). Within 1 kb / elsewhere: the other run's "
      f"placement within {FAR:,} bp of this run's on its contig, or not.\n\n")
    cols = ("the other at the locus, elsewhere", "the other at the locus, within 1 kb",
            "the other not at the locus, within 1 kb", "the other not at the locus, elsewhere", "the other unplaced")
    w("| run | confident mates | confident errors | per million labelled | " + " | ".join(cols) +
      " | CPU | memory |\n|---|" + "---:|" * (len(cols) + 5) + "\n")
    rows = []
    for name, x, ax, y, ay, key in (("CERTA", r, s["ar"], mb, s["am"], "certa"),
                                    ("minibwa", mb, s["am"], r, s["ar"], "minibwa")):
        conf = lab & x["placed"] & (x["mapq"] >= MAPQ_MIN)
        err = conf & ~ax
        far = elsewhere(y, x)
        parts = (err & ay & far, err & ay & ~far, err & y["placed"] & ~ay & ~far, err & y["placed"] & ~ay & far,
                 err & ~y["placed"])
        assert sum(int(p.sum()) for p in parts) == int(err.sum())
        both = y["placed"] & (y["mapq"] >= MAPQ_MIN)
        cells = [f"{int(p.sum()):,} ({int((p & both).sum()):,})" for p in parts]
        cpu, mem = tm.get(key, (None, None))
        w(f"| {name} | {int(conf.sum()):,} | {int(err.sum()):,} | {1e6 * int(err.sum()) / nl:.1f} | " +
          " | ".join(cells) + f" | {f'{cpu:,.0f} s' if cpu else '–'} | {f'{mem:.2f} GiB' if mem else '–'} |\n")
        rows.append((name, parts))
    w("\nEach cell: the mates, and in brackets those the other run also places with MAPQ >= 20. CERTA's first "
      "cell is W, minibwa's is W'.\n\n")
    wm, w2 = s["Mr"], s["C"]
    w(f"- W (CERTA's confident errors where minibwa is at the locus, more than 1 kb away): {int(wm.sum()):,}. "
      f"Of them, {int((wm & s['M']).sum()):,} are also in the lost set's M (minibwa MAPQ >= 20 there too).\n")
    w(f"- W' (the mirror): {int(w2.sum()):,}. Of them, {int((w2 & s['Cr']).sum()):,} are also in the reverse "
      f"set's C (CERTA MAPQ >= 20 there too).\n")
    w(f"- So PR 183's 424 (= M at MAPQ >= 20 plus reverse M) and 115 (= lost C plus reverse C at minibwa's MAPQ >= "
      f"20) count these twice: {int((s['M'] & (r['mapq'] >= MAPQ_MIN)).sum()):,} and "
      f"{int((s['Cr'] & (mb['mapq'] >= MAPQ_MIN)).sum()):,}.\n\n")

    # Misplaced share at each MAPQ level.
    inv = {}
    for m, v in enumerate(scale):
        inv.setdefault(v, []).append(m)
    w("Misplaced share at each MAPQ level (labelled mates placed with that MAPQ; misplaced: not at the locus):\n\n")
    w("| MAPQ | CERTA: mates | misplaced | share | the Phred CERTA's levels stand for | its share | minibwa: mates "
      "| misplaced | share |\n|---|---:|---:|---:|---|---|---:|---:|---:|\n")
    for lo, hi in LEVELS:
        cells = []
        for x, ax in ((r, s["ar"]), (mb, s["am"])):
            at_lv = lab & x["placed"] & (x["mapq"] >= lo) & (x["mapq"] <= hi)
            k, bad = int(at_lv.sum()), int((at_lv & ~ax).sum())
            cells.append((k, bad))
        ph = sorted(m for v, ms in inv.items() if lo <= v <= hi for m in ms)
        if ph:
            rng = f"{ph[0]}" if ph[0] == ph[-1] else f"{ph[0]}-{ph[-1]}"
            sh = (f"{100 * 10 ** (-ph[0] / 10):.2g} %" if ph[0] == ph[-1] else
                  f"{100 * 10 ** (-ph[-1] / 10):.2g}-{100 * 10 ** (-ph[0] / 10):.2g} %")
        else:
            rng, sh = "–", "–"
        (kc, bc), (km, bm) = cells
        w(f"| {lo}-{hi} | {kc:,} | {bc:,} | {pct(bc, kc)} | {rng} | {sh} | {km:,} | {bm:,} | {pct(bm, km)} |\n")
    w("\n")


# ---------------------------------------------------------------------------------------------- select, fastq
def cmd_select(a):
    t, mb, r = load(a.truth, a.minibwa, a.run)
    from truth_lift import Ref
    if [str(x) for x in t["ref"]] != Ref(a.fai).names:
        sys.exit("select: the truth's contigs are not the index's")
    s = sets(t, mb, r)
    idx = np.flatnonzero(s["Mr"].any(axis=1))
    sys.stdout.write("".join(f"b{i}\n" for i in idx))
    print(f"[select] W: {int(s['Mr'].sum())} mates in {idx.size} pairs", file=sys.stderr)


def cmd_fastq(a):
    want = {x.strip() for x in open(a.names) if x.strip()}
    for src, dst in ((a.r1, a.o1), (a.r2, a.o2)):
        n = 0
        with open(src) as f, open(dst, "w", newline="\n") as g:
            while True:
                h = f.readline()
                if not h:
                    break
                body = f.readline() + f.readline() + f.readline()
                name = h[1:].split()[0]
                if name[-2:] in ("/1", "/2"):
                    name = name[:-2]
                if name in want:
                    g.write(h + body)
                    n += 1
        print(f"[fastq] {n} reads of {len(want)} pairs from {src}", file=sys.stderr)


# ---------------------------------------------------------------------------------------------- score
def bins(values, edges, labels):
    c = Counter()
    for v in values:
        for e, lab in zip(edges, labels):
            if v <= e:
                c[lab] += 1
                break
    return [c[lab] for lab in labels]


def cmd_score(a):
    t, mb, r = load(a.truth, a.minibwa, a.run)
    s = sets(t, mb, r)
    lab = s["lab"]
    W = s["Mr"]
    scale = scale_of(a.pair_model)
    names = [str(x) for x in t["ref"]]
    sel, sub = read_sam(a.sel), read_sam(a.sub)

    # Check e: the pairs mapped again.
    pairs = sorted({i for i, _ in sel})
    e_fail, e_missing = [], 0
    for k, x in sel.items():
        y = sub.get(k)
        if y is None:
            e_missing += 1
            continue
        yt = {kk: v for kk, v in y["tags"].items() if kk not in DROP}
        if x["fields"] != y["fields"] or x["tags"] != yt:
            e_fail.append(k)
    e_ok = set(sel) - set(e_fail) - {k for k in sel if k not in sub}

    tasks, missing = [], 0
    for i, m in zip(*np.nonzero(W)):
        i, m = int(i), int(m)
        p = 1 - m
        x, y = sel.get((i, m)), sel.get((i, p))
        if x is None or y is None or x["flag"] & 4:
            missing += 1
            continue
        tr = lambda k: (names[t["tc"][i, k]], int(t["ts"][i, k]), int(t["tp"][i, k]) - 1) if lab[i, k] else None  # noqa: E731
        tasks.append((i, m, dict(orig=x["orig"], truth=tr(m), rec=x),
                      dict(orig=y["orig"], truth=tr(p), rec=None if y["flag"] & 4 else y)))
    if a.workers > 1:
        from multiprocessing import Pool
        with Pool(a.workers, init_worker, (a.ref,)) as pool:
            res = pool.map(job, tasks, chunksize=8)
    else:
        init_worker(a.ref)
        res = [job(x) for x in tasks]

    rows, window_fail, dp_fail, fails = [], [], [], []
    dp_checked = window_checked = 0
    flag_agree = flag_n = 0
    done_rec = set()
    for i, m, out in res:
        p = 1 - m
        x, y = sel[(i, m)], sel[(i, p)]
        tg, tp = x["tags"], y["tags"]
        L = len(x["seq"])
        tc, tst, s_t, a_t, e_t = out["t"]
        cc, cst, s_c, a_c, e_c, own = out["c"]
        # Checks a: each realigned record once.
        for k, rec, o in ((m, x, out["c"]), (p, y, out["pc"])):
            if o is None or (i, k) in done_rec:
                continue
            done_rec.add((i, k))
            window_checked += 1
            if o[2] != NA and o[5] != NA and o[2] < o[5]:
                window_fail.append((i, k, o[2], o[5]))
            if rec["tags"].get("XT") in ("S0", "S1") and "XE" in rec["tags"]:
                dp_checked += 1
                if o[4] != rec["tags"]["XE"]:
                    dp_fail.append((i, k, rec["tags"]["XT"], o[4], rec["tags"]["XE"]))
        pc = out["pc"]
        s_pc = pc[2] if pc is not None and pc[2] != NA else 0
        pt = out["pt"]
        s_pt = pt[2] if pt is not None and pt[2] != NA else NA
        prop_t = pt is not None and proper_pair((tc, tst, a_t), (pt[0], pt[1], pt[3]))
        prop_c = pc is not None and proper_pair((cc, cst, a_c), (pc[0], pc[1], pc[3]))
        if pc is not None:
            flag_n += 1
            flag_agree += prop_c == bool(x["flag"] & 2)
        v_t = s_t + (s_pt if s_pt != NA else 0) - (0 if prop_t else UNPAIRED)
        v_c = s_c + s_pc - (0 if prop_c else UNPAIRED)
        d = v_c - v_t

        # Checks b, c, d.
        f = []
        if "XU" in tg and s_t > tg["XU"]:
            f.append(f"XU: s_t {s_t} > XU {tg['XU']}")
        if "XU" in tp and s_pt != NA and s_pt > tp["XU"]:
            f.append(f"XU (partner): s_pt {s_pt} > XU {tp['XU']}")

        def edit_checks(who, tgk, e, dist):
            if tgk.get("XT") not in ("S0", "S1") or "XE" not in tgk or e is None or not dist:
                return
            xe, xd, xb, xr = tgk["XE"], tgk.get("XD", -1), tgk.get("XB", 1), tgk.get("XR", -1)
            if e < xe:
                f.append(f"XE{who}: e {e} < XE {xe}")
            if e == xe and xb < 2:
                f.append(f"XB{who}: e = XE = {xe} at another locus, XB {xb}")
            if xd >= 0 and e < xd:
                f.append(f"XD{who}: e {e} < XD {xd}")
            if xd < 0 and xr >= 0 and e <= xr:
                f.append(f"XD{who}: no second locus within XR {xr}, e {e}")
        distinct = tc != cc or tst != cst or a_t is None or a_c is None or abs(a_t - a_c) >= L
        edit_checks("", tg, e_t, distinct)
        if pt is not None and pc is not None:
            dist_p = pt[0] != pc[0] or pt[1] != pc[1] or pt[3] is None or pc[3] is None or abs(pt[3] - pc[3]) >= L
            edit_checks(" (partner)", tp, pt[4], dist_p)
        if tg.get("XT") == "PR" and "XS" in tg and prop_t and s_pt != NA and s_t + s_pt > tg["XS"]:
            f.append(f"XS: s_t + s_pt = {s_t + s_pt} > XS {tg['XS']}")
        if f:
            fails.append((i, m, tg.get("XT"), f))

        if f:
            cls = CLASSES[0]
        elif ("XL" not in tg or s_t > tg["XL"]) or d < 0:
            cls = CLASSES[1]
        elif d == 0:
            cls = CLASSES[2]
        elif d < MARGIN:
            cls = CLASSES[3]
        else:
            cls = CLASSES[4]
        q_far = mapq_margin(d) if prop_c else mapq_se(s_c, s_t, L)
        xp = tg.get("XP")
        mq_far = capped(x["mapq"], xp, q_far, scale)
        seen = None
        if (i, m) in e_ok and tg.get("XE", -1) >= 0 and e_t is not None:
            xo = sub[(i, m)]["tags"].get("XO", -1)
            second = tg.get("XD", -1) if tg.get("XD", -1) >= 0 else xo
            gap_in = min(max(second - tg["XE"], 0), 10) if second >= 0 else 11
            gap_t = min(max(e_t - tg["XE"], 0), 10)
            seen = gap_in <= gap_t
        rows.append(dict(i=i, m=m, cls=cls, tier=tg.get("XT", "none"), mapq=x["mapq"], xp=xp if xp is not None else -1,
                         mbq=int(mb["mapq"][i, m]), d=d, v_t=v_t, v_c=v_c, s_t=s_t, e_t=e_t, s_c=s_c, e_c=e_c,
                         own=own, xl=tg.get("XL", NA), xu=tg.get("XU", NA), xe=tg.get("XE", NA),
                         xd=tg.get("XD", NA), xo=sub[(i, m)]["tags"].get("XO", NA) if (i, m) in sub else NA,
                         xb=tg.get("XB", NA), xr=tg.get("XR", NA), xs=tg.get("XS", NA), xk=tg.get("XK", NA),
                         asc=tg.get("AS", NA), s_pt=s_pt, pt_at=pt[5] if pt is not None else "none",
                         s_pc=s_pc, ptier=tp.get("XT", "UN"), pmapq=y["mapq"], prop_c=prop_c, prop_t=prop_t,
                         q_far=q_far, mq_far=mq_far, seen=seen, strata=int(t["st"][i, m])))

    n = len(rows)
    cnt = Counter(x["cls"] for x in rows)
    F = [x for x in rows if x["mq_far"] < MAPQ_MIN]
    w = sys.stdout.write
    w("# Test B's mates that CERTA places with MAPQ >= 20 away from their truth while minibwa is at it\n\n")
    w("Produced by `truth_confident.py score` (bench/truth_confident.py); the plan is PLAN.txt.\n\n")
    w("## Checks\n\n")
    w(f"- W: {int(W.sum()):,} mates in {len({i for i, _ in zip(*np.nonzero(W))}):,} pairs; scored {n:,}; "
      f"records missing or unmapped: {missing}.\n")
    w(f"- a. Window (s_c >= the record's own CIGAR's score): {len(window_fail)} of {window_checked:,} records fail.\n")
    for v in window_fail[:10]:
        w(f"  - b{v[0]} mate {v[1] + 1}: s_c {v[2]}, own {v[3]}\n")
    w(f"- a. DP (e_c = XE at S0 and S1 records): {len(dp_fail)} of {dp_checked:,} records fail.\n")
    for v in dp_fail[:10]:
        w(f"  - b{v[0]} mate {v[1] + 1} ({v[2]}): e_c {v[3]}, XE {v[4]}\n")
    judged = len(window_fail) <= 2 and len(dp_fail) <= 2
    if not judged:
        w("- **More than 2 records fail check a: nothing is judged.**\n")
    w(f"- b, c, d (XU, the edit certificate, XS): {len(fails)} W mates fail.\n")
    for v in fails[:30]:
        w(f"  - b{v[0]} mate {v[1] + 1} ({v[2]}): " + "; ".join(v[3]) + "\n")
    w(f"- e. Mapped again: {len(sel):,} records of {len(pairs):,} pairs; {e_missing} missing there, "
      f"{len(e_fail)} differ in a field or tag other than {', '.join(DROP)}.\n")
    for k in e_fail[:10]:
        w(f"  - b{k[0]} mate {k[1] + 1}\n")
    w(f"- CERTA's pairs: the proper-pair rule on the realigned starts agrees with flag 0x2 for {flag_agree:,} of "
      f"{flag_n:,} W mates with a mapped partner.\n\n")

    w("## W\n\n")
    tiers = TIERS + ("none",)
    tc = Counter(x["tier"] for x in rows)
    w("| | " + " | ".join(tiers) + " | all |\n|---|" + "---:|" * (len(tiers) + 1) + "\n")
    w("| W mates by CERTA's tier | " + " | ".join(f"{tc.get(k, 0):,}" for k in tiers) + f" | {n:,} |\n\n")
    qe, ql = (0, 4, 19, 29, 39, 49, 59, 255), ("0", "1-4", "5-19", "20-29", "30-39", "40-49", "50-59", "60")
    w("| MAPQ at W | " + " | ".join(ql) + " |\n|---|" + "---:|" * len(ql) + "\n")
    w("| CERTA's (wrong) | " + " | ".join(f"{v:,}" for v in bins([x["mapq"] for x in rows], qe, ql)) + " |\n")
    w("| minibwa's (at the locus) | " + " | ".join(f"{v:,}" for v in bins([x["mbq"] for x in rows], qe, ql)) + " |\n")
    w("| CERTA's partner | " + " | ".join(f"{v:,}" for v in bins([x["pmapq"] for x in rows], qe, ql)) + " |\n\n")
    w(f"- Partners: CERTA's tier {', '.join(f'{k} {v:,}' for k, v in Counter(x['ptier'] for x in rows).most_common())}"
      f"; in the truth's pair aligned at {', '.join(f'{k} {v:,}' for k, v in Counter(x['pt_at'] for x in rows).most_common())}.\n")
    w(f"- Proper: CERTA's pair {sum(x['prop_c'] for x in rows):,}, the truth's {sum(x['prop_t'] for x in rows):,}.\n\n")

    w("## W under CERTA's objective\n\n")
    w("| class | " + " | ".join(tiers) + " | all | F (capped below 20) | seen | not seen | seen unknown |\n|---|" +
      "---:|" * (len(tiers) + 5) + "\n")
    for c in CLASSES:
        sc = [x for x in rows if x["cls"] == c]
        k = Counter(x["tier"] for x in sc)
        w(f"| {c} | " + " | ".join(f"{k.get(tt, 0):,}" for tt in tiers) + f" | **{len(sc):,}** | "
          f"{sum(x['mq_far'] < MAPQ_MIN for x in sc):,} | {sum(x['seen'] is True for x in sc):,} | "
          f"{sum(x['seen'] is False for x in sc):,} | {sum(x['seen'] is None for x in sc):,} |\n")
    w("| all | " + " | ".join(f"{tc.get(tt, 0):,}" for tt in tiers) + f" | **{n:,}** | {len(F):,} | "
      f"{sum(x['seen'] is True for x in rows):,} | {sum(x['seen'] is False for x in rows):,} | "
      f"{sum(x['seen'] is None for x in rows):,} |\n\n")
    de, dl = (-10, -5, -1, 0, 3, 9, 19, 10 ** 9), ("<= -10", "-9..-5", "-4..-1", "0", "1-3", "4-9", "10-19", "20+")
    w("V_certa - V_truth: " + ", ".join(f"{lab_} {v:,}" for lab_, v in zip(dl, bins([x["d"] for x in rows], de, dl))) +
      ".\n\n")
    sm = [x for x in rows if x["cls"] == CLASSES[1]]
    w(f"- Search misses: single-end (s_t > XL or no XL) {sum(1 for x in sm if x['xl'] == NA or x['s_t'] > x['xl']):,}; "
      f"pair only {sum(1 for x in sm if not (x['xl'] == NA or x['s_t'] > x['xl'])):,}.\n")
    w("- The far-copy cap's MAPQ at W: " +
      ", ".join(f"{lab_} {v:,}" for lab_, v in zip(ql, bins([x["mq_far"] for x in rows], qe, ql))) + ".\n")
    w(f"- XK (--near-copies cap's copy) at W mates: {sum(1 for x in rows if x['xk'] != NA):,}.\n\n")
    w("GIAB strata of W (a mate counts in each stratum it is in):\n\n| class | " +
      " | ".join(nm for nm, _, _ in STRATA) + " |\n|---|" + "---:|" * len(STRATA) + "\n")
    for c in CLASSES + ("all",):
        sc = [x for x in rows if c == "all" or x["cls"] == c]
        w(f"| {c} | " + " | ".join(f"{sum(1 for x in sc if x['strata'] >> b & 1):,}" for b in range(len(STRATA))) +
          " |\n")
    w("\n")

    w2 = s["C"]
    w("## W'\n\n")
    w(f"- W' (minibwa MAPQ >= 20 away from the truth, CERTA at it, more than 1 kb apart): {int(w2.sum()):,}.\n")
    w("- CERTA's MAPQ there (it is at the locus): " +
      ", ".join(f"{lab_} {v:,}" for lab_, v in zip(ql, bins(r["mapq"][w2].tolist(), qe, ql))) + ".\n")
    w("- minibwa's (wrong): " +
      ", ".join(f"{lab_} {v:,}" for lab_, v in zip(ql, bins(mb["mapq"][w2].tolist(), qe, ql))) + ".\n\n")

    w("## The plan's rule\n\n")
    ns, nc = cnt.get(CLASSES[1], 0), cnt.get(CLASSES[4], 0)
    w(f"- n = {n:,} W mates ({1e6 * n / max(int(lab.sum()), 1):.1f} per million labelled mates).\n")
    w(f"- Search misses {ns:,} ({pct(ns, n)}); F {len(F):,} ({pct(len(F), n)}); clear {nc:,} ({pct(nc, n)}); "
      f"the marks are n/2.\n")
    if not judged:
        verdict = "none: check a failed for more than 2 records, so nothing is judged"
    elif 2 * ns >= n:
        k = Counter(x["tier"] for x in sm)
        verdict = f"1: plan a search fix next, aimed at tier {k.most_common(1)[0][0]} (the most search misses)"
    elif 2 * len(F) >= n:
        verdict = "2: plan a far-copy cap next"
    elif 2 * nc >= n:
        verdict = "3: GRCh38 under CERTA's objective prefers CERTA's placement for most; no search or cap fix"
    else:
        verdict = "4: no single fix; the lead closes"
    w(f"- **Outcome {verdict}.**\n")
    if fails:
        w(f"- **{len(fails)} soundness failures** are listed under Checks, to be examined and fixed first.\n")

    if a.tsv:
        keys = ("i", "m", "cls", "tier", "mapq", "xp", "mbq", "d", "v_t", "v_c", "s_t", "e_t", "s_c", "e_c", "own",
                "xl", "xu", "xe", "xd", "xo", "xb", "xr", "xs", "xk", "asc", "s_pt", "pt_at", "s_pc", "ptier", "pmapq",
                "prop_c", "prop_t", "q_far", "mq_far", "seen", "strata")
        with open(a.tsv, "w", newline="\n") as f:
            f.write("\t".join(keys) + "\n")
            for x in sorted(rows, key=lambda v: (v["i"], v["m"])):
                f.write("\t".join(str(x[k]) for k in keys) + "\n")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sp = ap.add_subparsers(dest="cmd", required=True)
    c = sp.add_parser("context")
    for k in ("truth", "minibwa", "run", "pair_model"):
        c.add_argument(k)
    c.add_argument("--time", action="append")
    c = sp.add_parser("select")
    for k in ("truth", "minibwa", "run", "fai"):
        c.add_argument(k)
    c = sp.add_parser("fastq")
    for k in ("names", "r1", "r2", "o1", "o2"):
        c.add_argument(k)
    c = sp.add_parser("score")
    for k in ("truth", "minibwa", "run", "ref", "sel", "sub", "pair_model"):
        c.add_argument(k)
    c.add_argument("--workers", type=int, default=1)
    c.add_argument("--tsv")
    a = ap.parse_args()
    dict(context=cmd_context, select=cmd_select, fastq=cmd_fastq, score=cmd_score)[a.cmd](a)


if __name__ == "__main__":
    main()
