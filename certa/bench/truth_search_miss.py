#!/usr/bin/env python3
"""truth_search_miss.py: test B's mates that minibwa places with MAPQ >= 20 and CERTA elsewhere, judged by
test B's truth (results/truth_2026-12_search_miss/PLAN.txt).

  samtools view -F 0x900 RUN.bam | truth_search_miss.py parse N REF.fai RUN.npz
  truth_search_miss.py select TRUTH.npz MINIBWA.npz RUN.npz REF.fai > NAMES.txt
  samtools view -F 0x900 -N NAMES.txt RUN.bam | truth_search_miss.py score TRUTH.npz MINIBWA.npz RUN.npz REF.fa
      [--workers K] [--tsv RECORDS.tsv] [--time NAME=FILE ...] > report.md

Placement: a primary record's contig, strand and unclipped leftmost base, chrY's PARs moved to chrX
(truth_eval.py). Lost (vc/lost_run.sh's rule): minibwa placed the mate with MAPQ >= 20, and CERTA did not
place it, placed it on another contig, or more than 1,000 bp from minibwa. Reverse: CERTA with MAPQ >= 20,
minibwa elsewhere by the same rule. At the locus: the truth's contig and strand, within 150 bp of its
leftmost base (truth_eval.py's locus window). A labelled lost mate is M (minibwa at the locus), C (CERTA at
the locus) or N (neither).

Each M mate is realigned over GRCh38 with CERTA's scores (vc/near_above.py's DP: +1, -4, a gap of k -(6 + k),
-5 per clipped end) within PAD bp of its truth (s_truth) and of CERTA's record (s_certa), and so is its
partner, and falls in the first class that fits: unplaced; single-end miss (s_truth > XL, or no XL);
partner without a truth; pair miss (the truth's pair value above CERTA's: the mates' scores, an unplaced
mate 0, minus 17 unless they are a proper pair); CERTA's pair scores as well."""

import argparse
import os
import re
import sys
from collections import Counter

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "vc"))
from truth_lift import CLS_TRUTH, STRATA, Ref  # noqa: E402
from near_above import align, cigar_score  # noqa: E402

TIERS = ("S0", "S1", "SR", "S2", "SL", "PR", "R", "IV", "MR", "BM")
TIER = {t: i for i, t in enumerate(TIERS)}
NA = -32768
FAR = 1000        # lost: more than this from minibwa's placement
LOCUS = 150       # at the locus: within this of the truth's leftmost base
MAPQ_MIN = 20
PAD = 100         # realignment window around a placement
UNPAIRED = 17     # BWA-MEM's and CERTA's penalty of a pair that is not proper
PROPER = (-20, 850)  # the reverse mate's leftmost base relative to the forward one's
CLASSES = ("unplaced", "single-end miss", "partner without a truth", "pair miss", "CERTA's pair scores as well")
FIXABLE = ("unplaced", "single-end miss", "pair miss")
PLURAL = {"unplaced": "unplaced mates", "single-end miss": "single-end misses", "pair miss": "pair misses"}
LEAD = re.compile(r"^(\d+)S")
TAGS = re.compile(r"(?:^|\t)(XT:Z|XL:i|XU:i|AS:i):([^\t\n]+)")
COMP = str.maketrans("ACGTN", "TGCAN")


def revcomp(s):
    return s.translate(COMP)[::-1]


def unclipped_left(pos, cigar):
    m = LEAD.match(cigar)
    return pos - 1 - (int(m.group(1)) if m else 0)


# ---------------------------------------------------------------------------------------------- parse
def cmd_parse(a):
    n = a.n
    ref = Ref(a.fai)
    out = dict(placed=np.zeros((n, 2), bool), rc=np.full((n, 2), -1, np.int64), left=np.zeros((n, 2), np.int64),
               strand=np.zeros((n, 2), np.int8), mapq=np.zeros((n, 2), np.uint8),
               tier=np.full((n, 2), -1, np.int8), xl=np.full((n, 2), NA, np.int16),
               xu=np.full((n, 2), NA, np.int16), asc=np.full((n, 2), NA, np.int16), proper=np.zeros((n, 2), bool),
               seen=np.zeros((n, 2), bool))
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
        for k, key in (("xl", "XL:i"), ("xu", "XU:i"), ("asc", "AS:i")):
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
          f"{int(out['placed'].sum())} placed", file=sys.stderr)


# ---------------------------------------------------------------------------------------------- sets
def load(truth, minibwa, run):
    t, mb, r = dict(np.load(truth)), dict(np.load(minibwa)), dict(np.load(run))
    n = t["cls"].shape[0]
    assert mb["placed"].shape[0] == n and r["placed"].shape[0] == n, "pair counts differ"
    return t, mb, r


def elsewhere(a, b):
    """a's placement is not within FAR bp of b's on b's contig (a unplaced counts as elsewhere)."""
    return ~a["placed"] | (a["rc"] != b["rc"]) | (np.abs(a["left"].astype(np.int64) - b["left"]) > FAR)


def at_locus(x, t):
    return (x["placed"] & (t["cls"] == CLS_TRUTH) & (x["rc"] == t["tc"]) & (x["strand"] == t["ts"])
            & (np.abs(x["left"].astype(np.int64) + 1 - t["tp"]) <= LOCUS))


def sets(t, mb, r):
    lab = t["cls"] == CLS_TRUTH
    lost = mb["placed"] & (mb["mapq"] >= MAPQ_MIN) & elsewhere(r, mb)
    rev = r["placed"] & (r["mapq"] >= MAPQ_MIN) & elsewhere(mb, r)
    am, ar = at_locus(mb, t), at_locus(r, t)
    return dict(lab=lab, lost=lost, rev=rev, am=am, ar=ar, M=lost & lab & am, C=lost & lab & ar,
                N=lost & lab & ~am & ~ar, Mr=rev & lab & am, Cr=rev & lab & ar, Nr=rev & lab & ~am & ~ar)


def cmd_select(a):
    t, mb, r = load(a.truth, a.minibwa, a.run)
    ref = Ref(a.fai)
    names = [str(x) for x in t["ref"]]
    if names != ref.names:
        sys.exit("select: the truth's contigs are not the index's")
    s = sets(t, mb, r)
    idx = np.flatnonzero(s["M"].any(axis=1))
    sys.stdout.write("".join(f"b{i}\n" for i in idx))
    print(f"[select] {int(s['lost'].sum())} lost mates, {int(s['M'].sum())} M mates in {idx.size} pairs",
          file=sys.stderr)


# ---------------------------------------------------------------------------------------------- score
class Fasta:
    def __init__(self, path):
        self.f = open(path, "rb")
        self.idx = {}
        with open(path + ".fai") as g:
            for line in g:
                c = line.rstrip("\n").split("\t")
                self.idx[c[0]] = tuple(int(x) for x in c[1:5])

    def fetch(self, name, start, end):
        """0-based [start, end), clamped to the contig; returns (sequence, start)."""
        length, offset, lb, lw = self.idx[name]
        start, end = max(0, start), min(length, end)
        if end <= start:
            return "", start
        a = offset + (start // lb) * lw + start % lb
        b = offset + ((end - 1) // lb) * lw + (end - 1) % lb + 1
        self.f.seek(a)
        return self.f.read(b - a).decode().replace("\n", "").replace("\r", "").upper(), start


FA = None


def init_worker(path):
    global FA
    FA = Fasta(path)


def ref_span(cigar):
    return sum(int(k) for k, o in re.findall(r"(\d+)([MIDNSHP=X])", cigar) if o in "MDN=X")


def best(query, contig, left):
    """The best score of query (the reference's strand) within PAD bp of a placement whose unclipped leftmost
    base is left (0-based)."""
    win, ws = FA.fetch(contig, left - PAD, left + len(query) + PAD)
    if len(win) < 1:
        return NA, None
    r = align(query, win)
    return (r[0], r) if r else (NA, None)


def job(task):
    """task: (i, m, mates) with mates[k] = dict(orig, truth=(contig, strand, left) or None,
    rec=(contig, pos, cigar, seq) or None) for k in (m, 1 - m). Returns per mate (s_truth, s_certa, own)."""
    i, m, mates = task
    out = {}
    for k, x in mates.items():
        s_truth = s_certa = own = NA
        if x["truth"] is not None:
            c, st, left = x["truth"]
            q = x["orig"] if st == 0 else revcomp(x["orig"])
            s_truth = best(q, c, left)[0]
        if x["rec"] is not None:
            c, pos, cig, seq = x["rec"]
            left = unclipped_left(pos, cig)
            win, ws = FA.fetch(c, left - PAD, pos - 1 + ref_span(cig) + len(seq) + PAD)
            r = align(seq, win)
            s_certa = r[0] if r else NA
            own = cigar_score(seq, win, ws, dict(pos=pos, cigar=cig))[0]
        out[k] = (s_truth, s_certa, own)
    return i, m, out


def proper(c1, s1, l1, c2, s2, l2):
    if c1 != c2 or s1 == s2:
        return False
    f, r = (l1, l2) if s1 == 0 else (l2, l1)
    return PROPER[0] <= r - f <= PROPER[1]


def times(specs):
    out = {}
    for spec in specs or []:
        name, path = spec.split("=", 1)
        v = open(path).read().split()
        out[name] = (float(v[1]) + float(v[2]), int(v[3]) / 1048576)
    return out


def pct(k, n):
    return f"{100.0 * k / n:.3f} %" if n else "–"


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
    names = [str(x) for x in t["ref"]]
    recs = {}
    for line in sys.stdin:
        if line[0] == "@":
            continue
        c = line.rstrip("\n").split("\t")
        flag = int(c[1])
        if flag & 0x900:
            continue
        i, m = int(c[0][1:]), 1 if flag & 128 else 0
        seq = c[9]
        recs[(i, m)] = dict(flag=flag, contig=c[2], pos=int(c[3]), cigar=c[5], seq=seq,
                            orig=revcomp(seq) if flag & 16 else seq)
    M = s["M"]
    tasks, missing = [], 0
    for i, m in zip(*np.nonzero(M)):
        i, m = int(i), int(m)
        mates = {}
        for k in (m, 1 - m):
            x = recs.get((i, k))
            if x is None:
                missing += 1
                continue
            tr = (names[t["tc"][i, k]], int(t["ts"][i, k]), int(t["tp"][i, k]) - 1) if s["lab"][i, k] else None
            rec = (x["contig"], x["pos"], x["cigar"], x["seq"]) if not x["flag"] & 4 else None
            mates[k] = dict(orig=x["orig"], truth=tr, rec=rec)
        if m in mates:
            tasks.append((i, m, mates))
    if a.workers > 1:
        from multiprocessing import Pool
        with Pool(a.workers, init_worker, (a.ref,)) as pool:
            res = pool.map(job, tasks, chunksize=64)
    else:
        init_worker(a.ref)
        res = [job(x) for x in tasks]

    rows, window_fail, bound_fail = [], [], []
    for i, m, out in res:
        st, sc, own = out[m]
        p = 1 - m
        sp_t, sp_c, own_p = out.get(p, (NA, NA, NA))
        for k, (_, sck, ownk) in out.items():
            if sck != NA and ownk != NA and sck < ownk:
                window_fail.append((i, k, sck, ownk))
        xl, xu = int(r["xl"][i, m]), int(r["xu"][i, m])
        if xu != NA and st > xu:
            bound_fail.append((i, m, st, xl, xu))
        if not r["placed"][i, m]:
            cls = "unplaced"
        elif xl == NA or st > xl:
            cls = "single-end miss"
        elif not s["lab"][i, p]:
            cls = "partner without a truth"
        else:
            vt = st + sp_t - (0 if proper(t["tc"][i, m], t["ts"][i, m], t["tp"][i, m], t["tc"][i, p], t["ts"][i, p],
                                          t["tp"][i, p]) else UNPAIRED)
            pc = r["placed"][i, p] and proper(r["rc"][i, m], r["strand"][i, m], r["left"][i, m], r["rc"][i, p],
                                              r["strand"][i, p], r["left"][i, p])
            vc = sc + (sp_c if r["placed"][i, p] and sp_c != NA else 0) - (0 if pc else UNPAIRED)
            cls = "pair miss" if vt > vc else "CERTA's pair scores as well"
        vt_vc = None
        if cls in ("pair miss", "CERTA's pair scores as well"):
            vt_vc = vt - vc
        rows.append(dict(i=i, m=m, cls=cls, tier=int(r["tier"][i, m]), mapq=int(r["mapq"][i, m]),
                         mbq=int(mb["mapq"][i, m]), st=st, sc=sc, xl=xl, xu=xu, asc=int(r["asc"][i, m]),
                         stp=sp_t, scp=sp_c, d=vt_vc, strata=int(t["st"][i, m]),
                         partner_at=bool(s["ar"][i, p]), partner_lab=bool(s["lab"][i, p])))

    w = sys.stdout.write
    tm = times(a.time)
    w("# Test B's mates that minibwa places with MAPQ >= 20 and CERTA elsewhere, against the truth\n\n")
    w("Produced by `truth_search_miss.py score` (bench/truth_search_miss.py); the plan is PLAN.txt.\n\n")

    # Checks.
    w("## Checks\n\n")
    w(f"- Pairs: {t['cls'].shape[0]:,}; mates CERTA wrote a primary record for: {int(r['seen'].sum()):,} "
      f"of {2 * t['cls'].shape[0]:,}.\n")
    w(f"- Records of the selected pairs missing from the SAM: {missing}.\n")
    w(f"- Window check (s_certa >= the record's own CIGAR's score): {len(window_fail)} records fail"
      f"{' (nothing is judged)' if len(window_fail) > 2 else ''}.\n")
    for x in window_fail[:10]:
        w(f"  - b{x[0]} mate {x[1] + 1}: s_certa {x[2]}, own {x[3]}\n")
    w(f"- Bound check (s_truth <= XU): {len(bound_fail)} M mates fail.\n")
    for x in bound_fail[:20]:
        w(f"  - b{x[0]} mate {x[1] + 1}: s_truth {x[2]}, XL {x[3]}, XU {x[4]}\n")
    pr = r["placed"][:, 0] & r["placed"][:, 1]
    geo = np.zeros(pr.shape, bool)
    for j in np.flatnonzero(pr)[:200000]:
        geo[j] = proper(r["rc"][j, 0], r["strand"][j, 0], r["left"][j, 0], r["rc"][j, 1], r["strand"][j, 1],
                        r["left"][j, 1])
    first = np.flatnonzero(pr)[:200000]
    agree = int((geo[first] == r["proper"][first, 0]).sum())
    w(f"- The proper-pair rule against CERTA's flag 0x2, on the first {first.size:,} pairs with both mates "
      f"placed: {agree:,} agree ({pct(agree, first.size)}).\n\n")

    # Context: each run on test B.
    lab = s["lab"]
    nl = int(lab.sum())
    w("## Each run on test B's labelled mates\n\n")
    w("| run | at the locus | away from the locus (misplaced or unplaced) | CPU | memory |\n|---|---:|---:|---:|---:|\n")
    for name, x in (("CERTA", s["ar"]), ("minibwa", s["am"])):
        k = int(x.sum())
        cpu, mem = tm.get("certa" if name == "CERTA" else "minibwa", (None, None))
        w(f"| {name} | {k:,} ({pct(k, nl)}) | {nl - k:,} | {f'{cpu:,.0f} s' if cpu else '–'} | "
          f"{f'{mem:.2f} GiB' if mem else '–'} |\n")
    w(f"\nLabelled mates: {nl:,}. At the locus: the truth's contig and strand, within {LOCUS} bp.\n\n")

    # The two sets.
    w("## The lost and the reverse sets\n\n")
    cls_names = ("labelled", "no linear truth", "excluded", "unlabelled")
    w("| set | mates | " + " | ".join(cls_names) + " | labelled: minibwa at the locus | CERTA at the locus | "
      "neither |\n|---|---:|" + "---:|" * 7 + "\n")
    for name, x, a1, a2, a3 in (("lost (minibwa MAPQ >= 20, CERTA elsewhere)", s["lost"], s["M"], s["C"], s["N"]),
                                ("reverse (CERTA MAPQ >= 20, minibwa elsewhere)", s["rev"], s["Mr"], s["Cr"],
                                 s["Nr"])):
        cc = [int((x & (t["cls"] == k)).sum()) for k in range(4)]
        w(f"| {name} | {int(x.sum()):,} | " + " | ".join(f"{v:,}" for v in cc) +
          f" | {int(a1.sum()):,} | {int(a2.sum()):,} | {int(a3.sum()):,} |\n")
    w("\n")

    def by_tier(x):
        c = Counter(int(v) for v in r["tier"][x])
        return " | ".join(f"{c.get(k, 0):,}" for k in range(len(TIERS))) + f" | {c.get(-1, 0):,}"

    w("CERTA's tier at the labelled lost mates:\n\n| | " + " | ".join(TIERS) + " | none |\n|---|" +
      "---:|" * (len(TIERS) + 1) + "\n")
    for name, x in (("M: minibwa at the locus", s["M"]), ("C: CERTA at the locus", s["C"]), ("N: neither", s["N"])):
        w(f"| {name} | {by_tier(x)} |\n")
    w("\n")
    qe, ql = (0, 4, 19, 59, 255), ("0", "1-4", "5-19", "20-59", "60")
    w("MAPQ at the labelled mates of each set:\n\n| set | whose MAPQ | " + " | ".join(ql) + " |\n|---|---|" +
      "---:|" * len(ql) + "\n")
    for name, x, who, q in (("lost, M", s["M"], "CERTA's (wrong)", r["mapq"]),
                            ("lost, C", s["C"], "minibwa's (wrong)", mb["mapq"]),
                            ("lost, N", s["N"], "CERTA's", r["mapq"]),
                            ("reverse, M", s["Mr"], "CERTA's (wrong)", r["mapq"]),
                            ("reverse, C", s["Cr"], "minibwa's (wrong)", mb["mapq"])):
        w(f"| {name} | {who} | " + " | ".join(f"{v:,}" for v in bins(q[x].tolist(), qe, ql)) + " |\n")
    w("\n")

    # M's classes.
    w("## The M mates under CERTA's objective\n\n")
    cnt = Counter(x["cls"] for x in rows)
    w("| class | " + " | ".join(TIERS) + " | none | all |\n|---|" + "---:|" * (len(TIERS) + 2) + "\n")
    for c in CLASSES:
        tc = Counter(x["tier"] for x in rows if x["cls"] == c)
        w(f"| {c} | " + " | ".join(f"{tc.get(k, 0):,}" for k in range(len(TIERS))) +
          f" | {tc.get(-1, 0):,} | **{cnt.get(c, 0):,}** |\n")
    w(f"\nScored M mates: {len(rows):,} (M: {int(M.sum()):,}).\n\n")
    se = [x["st"] - x["xl"] for x in rows if x["cls"] == "single-end miss" and x["xl"] != NA]
    me, ml = (4, 5, 9, 10 ** 9), ("1-4", "5", "6-9", "10+")
    w("- Single-end misses, s_truth - XL: " + ", ".join(f"{lab} {v:,}" for lab, v in zip(ml, bins(se, me, ml))) +
      f"; no XL: {sum(1 for x in rows if x['cls'] == 'single-end miss' and x['xl'] == NA):,}.\n")
    pm = [x["d"] for x in rows if x["cls"] == "pair miss"]
    w("- Pair misses, V_truth - V_certa: " + ", ".join(f"{lab} {v:,}" for lab, v in zip(ml, bins(pm, me, ml))) +
      ".\n")
    pe = [-x["d"] for x in rows if x["cls"] == "CERTA's pair scores as well"]
    pe_e, pe_l = (0, 4, 9, 10 ** 9), ("tie", "1-4", "5-9", "10+")
    w("- CERTA's pair scores as well, V_certa - V_truth: " +
      ", ".join(f"{lab} {v:,}" for lab, v in zip(pe_l, bins(pe, pe_e, pe_l))) + ".\n")
    w(f"- M mates whose partner CERTA places at its locus: {sum(1 for x in rows if x['partner_at']):,}; "
      f"whose partner has no truth: {sum(1 for x in rows if not x['partner_lab']):,}.\n")
    w(f"- s_truth against CERTA's own record's AS: above {sum(1 for x in rows if x['asc'] != NA and x['st'] > x['asc']):,},"
      f" equal {sum(1 for x in rows if x['asc'] != NA and x['st'] == x['asc']):,},"
      f" below {sum(1 for x in rows if x['asc'] != NA and x['st'] < x['asc']):,}.\n\n")

    w("GIAB strata of the M mates (a mate counts in each stratum it is in):\n\n| class | " +
      " | ".join(n for n, _, _ in STRATA) + " |\n|---|" + "---:|" * len(STRATA) + "\n")
    for c in CLASSES + ("all",):
        sel = [x for x in rows if c == "all" or x["cls"] == c]
        w(f"| {c} | " + " | ".join(f"{sum(1 for x in sel if x['strata'] >> b & 1):,}"
                                   for b in range(len(STRATA))) + " |\n")
    w("\n")

    # The rule.
    nlost = int((s["lost"] & lab).sum())
    nm = int(M.sum())
    fix = sum(cnt.get(c, 0) for c in FIXABLE)
    w("## The plan's rule\n\n")
    w(f"- Labelled lost mates: {nlost:,}; M: {nm:,} ({pct(nm, nlost)}; the rule's mark is 2/3).\n")
    w(f"- Fixable (unplaced, single-end and pair misses): {fix:,} ({pct(fix, nm)} of M; the marks are 1,000 and "
      f"1/2 of M).\n")
    if len(window_fail) > 2:
        verdict = "nothing is judged: the window check failed for more than 2 records"
    elif nlost == 0 or 3 * nm < 2 * nlost:
        verdict = "3: by the truth, the lost mates are not mostly CERTA's errors; the lead closes"
    elif fix >= 1000 and 2 * fix >= nm:
        big = max(FIXABLE, key=lambda c: cnt.get(c, 0))
        tc = Counter(x["tier"] for x in rows if x["cls"] == big)
        k = max(tc, key=tc.get) if tc else -1
        verdict = (f"1: plan a search fix next, aimed at the {PLURAL[big]} "
                   f"(the largest fixable class; tier {TIERS[k] if k >= 0 else 'none'} has the most)")
    elif 2 * fix >= nm:
        verdict = "2: no search fix; the fixable mates are fewer than 1,000"
    else:
        verdict = "2: no search fix; CERTA's objective prefers its placement for most of the M mates"
    w(f"- **Outcome {verdict}.**\n")
    if bound_fail:
        w(f"- **{len(bound_fail)} bound failures** (s_truth > XU) are listed under Checks and must be examined.\n")

    if a.tsv:
        with open(a.tsv, "w") as f:
            keys = ("i", "m", "cls", "tier", "mapq", "mbq", "st", "sc", "xl", "xu", "asc", "stp", "scp", "d",
                    "strata", "partner_at", "partner_lab")
            f.write("\t".join(keys) + "\n")
            for x in rows:
                f.write("\t".join(str(TIERS[x[k]] if k == "tier" and x[k] >= 0 else x[k]) for k in keys) + "\n")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("parse")
    p.add_argument("n", type=int)
    p.add_argument("fai")
    p.add_argument("out")
    p = sub.add_parser("select")
    for k in ("truth", "minibwa", "run", "fai"):
        p.add_argument(k)
    p = sub.add_parser("score")
    for k in ("truth", "minibwa", "run", "ref"):
        p.add_argument(k)
    p.add_argument("--workers", type=int, default=1)
    p.add_argument("--tsv")
    p.add_argument("--time", action="append")
    a = ap.parse_args()
    dict(parse=cmd_parse, select=cmd_select, score=cmd_score)[a.cmd](a)


if __name__ == "__main__":
    main()
