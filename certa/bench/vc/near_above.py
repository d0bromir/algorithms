#!/usr/bin/env python3
"""near_above.py: HG002's records whose nearby alignment (XK) scores above their own (AS), realigned over
GRCh38 around them with CERTA's scores (results/truth_2026-12_near_above).

  near_above.py regions DIR > regions.txt     the GRCh38 windows to fetch (samtools faidx -r regions.txt)
  near_above.py score DIR [--tsv OUT.tsv] > near_above.md

DIR holds near_above.sh's files: above.sam (S_near's records with XK > AS), S_near.sam, minibwa.sam and
bwa-mem2.sam (every record of those reads in each run) and, for score, windows.fa.

Scores, CERTA's (certa/core.h): match +1, mismatch -4 (N matches nothing), a gap of k bases -(6 + k), -5 for
each clipped read end, no alignment starting with a gap. Each record's read (SEQ, the reference's strand) is
aligned over GRCh38 from PAD bp before the record to PAD bp after it, free to start and end there, three ways:
on the record's own diagonals (its CIGAR's range widened by near_shift(L) - 1 on each side, the diagonals
near_copy leaves out), off them (no cell on them), and anywhere."""

import argparse
import os
import re
import sys
from collections import Counter, defaultdict

MATCH, MISMATCH, GAP_OPEN, GAP_EXT, CLIP = 1, -4, 6, 1, 5
NEG = -(10 ** 9)
PAD = 1000  # covers +-L and the proper-pair window (850) around the record
CIG = re.compile(r"(\d+)([MIDNSHP=X])")
RUNS = ("S_near", "minibwa", "bwa-mem2")


def near_shift(L):
    return (L + 19) // 20  # certa/interval.h


def sam(path):
    out = []
    with open(path) as f:
        for line in f:
            if line.startswith("@"):
                continue
            c = line.rstrip("\n").split("\t")
            tags = {}
            for t in c[11:]:
                k, typ, v = t.split(":", 2)
                tags[k] = int(v) if typ == "i" else v
            out.append({"qname": c[0], "flag": int(c[1]), "rname": c[2], "pos": int(c[3]), "mapq": int(c[4]),
                        "cigar": c[5], "rnext": c[6], "pnext": int(c[7]), "tlen": int(c[8]), "seq": c[9],
                        "tags": tags})
    return out


def mate(r):
    return 1 if r["flag"] & 0x40 else 2


def ops(cigar):
    return [(int(n), op) for n, op in CIG.findall(cigar)]


def primary(r):
    return not r["flag"] & 0x904


def clips(cigar):
    o = ops(cigar)
    lead = o[0][0] if o and o[0][1] in "SH" else 0
    tail = o[-1][0] if len(o) > 1 and o[-1][1] in "SH" else 0
    return lead, tail


def diag_range(r):
    """near_copy's diag_range: the 0-based diagonals (reference position of the read's first base) the
    record passes through."""
    lead, _ = clips(r["cigar"])
    d = r["pos"] - 1 - lead
    lo = hi = d
    for n, op in ops(r["cigar"]):
        if op in "DN":
            d += n
        elif op == "I":
            d -= n
        else:
            continue
        lo, hi = min(lo, d), max(hi, d)
    return lo, hi


def ref_span(r):
    n = sum(k for k, op in ops(r["cigar"]) if op in "MDN=X")
    return r["pos"] - 1, r["pos"] - 1 + n  # 0-based, end exclusive


def load(d):
    above = sam(os.path.join(d, "above.sam"))
    runs = {x: sam(os.path.join(d, x + ".sam")) for x in RUNS}
    by = {x: defaultdict(list) for x in RUNS}
    for x in RUNS:
        for r in runs[x]:
            by[x][(r["qname"], mate(r))].append(r)
    return above, by


def windows_for(above, by):
    """The 0-based [start, end) windows to fetch: PAD around each CERTA record, and around another run's
    primary record of the same mate when that falls outside it."""
    w = []
    for r in above:
        L = len(r["seq"])
        w.append((r["rname"], max(0, r["pos"] - 1 - PAD), r["pos"] - 1 + L + PAD))
        for x in RUNS[1:]:
            for o in by[x][(r["qname"], mate(r))]:
                if not primary(o):
                    continue
                if o["rname"] == r["rname"] and abs(o["pos"] - r["pos"]) <= PAD - 2 * L:
                    continue
                w.append((o["rname"], max(0, o["pos"] - 1 - 300), o["pos"] - 1 + L + 300))
    return sorted(set(w))


def cmd_regions(a):
    above, by = load(a.dir)
    for c, s, e in windows_for(above, by):
        print(f"{c}:{s + 1}-{e}")


def read_fasta(path):
    seqs, k = {}, None
    with open(path) as f:
        for line in f:
            line = line.strip()
            if line.startswith(">"):
                k = line[1:].split()[0]
                seqs[k] = []
            elif k:
                seqs[k].append(line.upper())
    out = {}
    for k, v in seqs.items():
        c, rng = k.rsplit(":", 1)
        s, e = rng.split("-")
        out[(c, int(s) - 1, int(e))] = "".join(v)
    return out


def window(win, c, s, e):
    """The fetched window holding [s, e) on contig c: (its 0-based start, its sequence)."""
    best = None
    for (wc, ws, we), seq in win.items():
        if wc == c and ws <= s and e <= ws + len(seq) and (best is None or ws > best[0]):
            best = (ws, seq)
    return best


def base(x, y):
    return MATCH if x == y and x != "N" else MISMATCH


def cigar_score(read, ref, ws, r):
    """The record's own CIGAR scored with CERTA's scores, clip penalties included, and its NM."""
    q, t = 0, r["pos"] - 1 - ws
    score, nm = 0, 0
    o = ops(r["cigar"])
    for n, op in o:
        if op in "M=X":
            for i in range(n):
                score += base(read[q + i], ref[t + i])
                nm += read[q + i] != ref[t + i] or read[q + i] == "N"
            q, t = q + n, t + n
        elif op == "I":
            score -= GAP_OPEN + GAP_EXT * n
            q, nm = q + n, nm + n
        elif op in "DN":
            score -= GAP_OPEN + GAP_EXT * n
            t, nm = t + n, nm + n
        elif op == "S":
            q += n
            score -= CLIP
    return score, nm


def segments(m):
    """[a, b) runs of True in the boolean array m."""
    import numpy as np

    if not m.any():
        return []
    x = np.flatnonzero(np.diff(np.concatenate(([0], m.view(np.int8), [0]))))
    return list(zip(x[::2], x[1::2]))


def align(read, ref, dlo=None, dhi=None, inside=True):
    """CERTA's best alignment of read over ref, free start and end in ref. With dlo/dhi (window diagonals
    j - i), only on them (inside) or only off them. Returns (score, start column, CIGAR string, read bases
    clipped before, after) or None."""
    import numpy as np  # score only: a2's regions step has no numpy

    L, W = len(read), len(ref)
    r = np.frombuffer(ref.encode(), np.uint8)
    cols = np.arange(W + 1)

    def allowed(i):
        if dlo is None:
            return np.ones(W + 1, bool)
        d = cols - i
        m = (d >= dlo) & (d <= dhi)
        return m if inside else ~m

    H = np.full((L + 1, W + 1), NEG, np.int64)
    P = np.full((L + 1, W + 1), NEG, np.int64)  # max(diagonal, insertion): H before deletions
    F = np.full((L + 1, W + 1), NEG, np.int64)  # insertion (read base without a reference base)
    E = np.full((L + 1, W + 1), NEG, np.int64)  # deletion (reference base without a read base)
    G = np.full((L + 1, W + 1), NEG, np.int64)  # the diagonal step's value
    S = np.zeros((L + 1, W + 1), bool)  # the diagonal step starts the alignment
    H[0] = np.where(allowed(0), 0, NEG)
    best, bi, bj = NEG, 0, 0
    for i in range(1, L + 1):
        x = ord(read[i - 1])
        s = np.where((r == x) & (x != 78), MATCH, MISMATCH)
        start = 0 if i == 1 else -CLIP
        prev = H[i - 1]
        g = np.full(W + 1, NEG, np.int64)
        g[1:] = np.maximum(prev[:-1], start) + s
        S[i, 1:] = start >= prev[:-1]
        f = np.full(W + 1, NEG, np.int64)
        if i > 1:
            f = np.maximum(prev - GAP_OPEN - GAP_EXT, F[i - 1] - GAP_EXT)
        m = allowed(i)
        g = np.where(m, g, NEG)
        f = np.where(m, f, NEG)
        p = np.maximum(g, f)
        e = np.full(W + 1, NEG, np.int64)
        for a0, b0 in segments(m):  # a deletion stays inside one run of allowed cells
            if b0 - a0 < 2:
                continue
            seg = p[a0:b0 - 1] + cols[a0:b0 - 1]
            e[a0 + 1:b0] = np.maximum.accumulate(seg) - GAP_OPEN - GAP_EXT - (cols[a0 + 1:b0] - 1)
        e = np.maximum(e, NEG)
        h = np.maximum(p, e)
        G[i], F[i], P[i], E[i], H[i] = g, f, p, e, h
        v = int(h.max()) - (CLIP if i < L else 0)
        if v > best:
            best, bi, bj = v, i, int(h.argmax())
    if best <= NEG // 2:
        return None
    # Trace back from (bi, bj).
    i, j, state, cig = bi, bj, "H", []
    while True:
        if state == "H":
            state = "P" if H[i, j] == P[i, j] else "E"
            continue
        if state == "P":
            if P[i, j] == G[i, j]:
                cig.append("M")
                if S[i, j] or i == 1:
                    i0, j0 = i - 1, j - 1
                    break
                i, j, state = i - 1, j - 1, "H"
            else:
                state = "F"
            continue
        if state == "F":
            cig.append("I")
            state = "H" if F[i, j] == H[i - 1, j] - GAP_OPEN - GAP_EXT else "F"
            i -= 1
            continue
        if state == "E":
            cig.append("D")
            state = "P" if E[i, j] == P[i, j - 1] - GAP_OPEN - GAP_EXT else "E"
            j -= 1
            continue
    cig.reverse()
    out, n, last = [], 0, None
    for c in cig:
        if c == last:
            n += 1
        else:
            if last:
                out.append(f"{n}{last}")
            last, n = c, 1
    out.append(f"{n}{last}")
    lead, tail = i0, L - bi
    s = (f"{lead}S" if lead else "") + "".join(out) + (f"{tail}S" if tail else "")
    return best, j0, s, lead, tail


def edits(read, ref, keep):
    """The semi-global unit-cost edit distance of the whole read over ref (N costs 1; THEORY.md section 3),
    free start and end in ref, only on cells whose diagonal j - i is in keep (a function of the diagonals'
    array returning a boolean array)."""
    import numpy as np

    L, W = len(read), len(ref)
    r = np.frombuffer(ref.encode(), np.uint8)
    cols = np.arange(W + 1)
    big = 10 ** 6
    prev = np.where(keep(cols), 0, big)
    for i in range(1, L + 1):
        x = ord(read[i - 1])
        sub = np.where((r == x) & (x != 78), 0, 1)
        p = np.full(W + 1, big)
        p[1:] = prev[:-1] + sub
        p = np.minimum(p, prev + 1)
        m = keep(cols - i)
        p = np.where(m, p, big)
        cur = p.copy()
        for a0, b0 in segments(m):  # deletions stay inside one run of allowed cells
            cur[a0:b0] = np.minimum.accumulate(p[a0:b0] - cols[a0:b0]) + cols[a0:b0]
        prev = np.where(m, np.minimum(cur, big), big)
    v = int(prev.min())
    return v if v < big else None


def shifted_same(ref, s0, s1, d):
    """Fraction of reference bases in [s0, s1) equal to the base d further on (a copy d bp away)."""
    n = same = 0
    for x in range(s0, s1):
        if 0 <= x + d < len(ref):
            n += 1
            same += ref[x] == ref[x + d]
    return same / n if n else 0.0


def cmd_score(a):
    above, by = load(a.dir)
    win = read_fasta(os.path.join(a.dir, "windows.fa"))
    rows = []
    for r in above:
        L = len(r["seq"])
        read = r["seq"]
        c = r["rname"]
        w = window(win, c, r["pos"] - 1 - PAD, r["pos"] - 1 + L + PAD)
        if w is None:
            sys.exit(f"no window for {r['qname']}")
        ws, ref = w
        own, nm = cigar_score(read, ref, ws, r)
        # near_copy compares the copy with the certified alignment: for a record --long-gaps realigned, the
        # one in OP/OC, not the CIGAR written.
        cert = dict(r, pos=r["tags"]["OP"], cigar=r["tags"]["OC"]) if "OC" in r["tags"] else r
        lo, hi = diag_range(cert)
        g = near_shift(L) - 1
        dlo, dhi = lo - g - ws, hi + g - ws
        band = align(read, ref, dlo, dhi, True)
        off = align(read, ref, dlo, dhi, False)
        anyw = align(read, ref)
        row = {"qname": r["qname"], "mate": mate(r), "tier": r["tags"].get("XT", "-"), "flag": r["flag"],
               "pos": f"{c}:{r['pos']}", "cigar": r["cigar"], "AS": r["tags"].get("AS"), "XK": r["tags"].get("XK"),
               "MAPQ": r["mapq"], "XQ": r["tags"].get("XQ"), "OC": "OC" in r["tags"], "own": own, "NM": nm,
               "NMtag": r["tags"].get("NM"), "proper": bool(r["flag"] & 2), "tlen": r["tlen"]}
        row["own_cert"] = cigar_score(read, ref, ws, cert)[0]
        row["band"] = band[0] if band else None
        row["band_cigar"] = band[2] if band else ""
        row["off"] = off[0] if off else None
        row["off_cigar"] = off[2] if off else ""
        row["off_pos"] = ws + off[1] + 1 if off else None
        row["any"] = anyw[0]
        d_own = cert["pos"] - 1 - clips(cert["cigar"])[0]
        in_own = lambda d: (d >= dlo) & (d <= dhi)  # noqa: E731
        row["XE"] = r["tags"].get("XE")
        row["ed_own"] = edits(read, ref, in_own)
        if off:
            d_off = ws + off[1] - off[3]
            row["shift"] = d_off - d_own
            s0, s1 = ref_span(cert)
            row["copy_same"] = shifted_same(ref, s0 - ws, s1 - ws, row["shift"])
            c0 = off[1] - off[3]
            row["ed_copy"] = edits(read, ref, lambda d: (d >= c0 - g) & (d <= c0 + g) & ~in_own(d))
        else:
            row["shift"], row["copy_same"], row["ed_copy"] = None, None, None
        # The mate's CERTA record, and where the other aligners put this mate.
        mt = [o for o in by["S_near"][(r["qname"], 3 - mate(r))] if primary(o)]
        row["mate_tier"] = mt[0]["tags"].get("XT", "-") if mt else "-"
        row["mate_pos"] = f"{mt[0]['rname']}:{mt[0]['pos']}" if mt else "-"
        for x in RUNS[1:]:
            allr = by[x][(r["qname"], mate(r))]
            o = [o for o in allr if primary(o)]
            key = x.replace("-", "")
            if not o:
                # The run's CRAM holds only records in the targets: no record means placed outside them.
                row[key] = "unmapped" if any(z["flag"] & 4 for z in allr) else "absent"
                continue
            o = o[0]
            olo, ohi = diag_range(o)
            strand = (o["flag"] & 16) == (r["flag"] & 16)
            if o["rname"] != c or not strand:
                where = "elsewhere"
            elif olo <= hi + g and ohi >= lo - g:
                where = "own"
            elif off and abs(olo - (ws + off[1] - off[3])) <= g:
                where = "copy"
            else:
                where = f"nearby {olo - d_own:+d}" if abs(olo - d_own) <= 2 * PAD else "elsewhere"
            ow = window(win, o["rname"], o["pos"] - 1 - 1, ref_span(o)[1] + 1)
            osc = None
            if ow and o["seq"] != "*" and "H" not in o["cigar"]:
                osc = cigar_score(o["seq"], ow[1], ow[0], o)[0]
            row[key] = where
            row[key + "_score"] = osc
            row[key + "_cigar"] = o["cigar"]
            row[key + "_mapq"] = o["mapq"]
            row[key + "_pos"] = f"{o['rname']}:{o['pos']}"
            # Its alignment scored with CERTA's scores, against CERTA's own and the best off its diagonals.
            if where in ("own", "copy"):
                row[key + "_class"] = where
            elif osc is None:
                row[key + "_class"] = "unscored"
            elif off and osc >= off[0]:
                row[key + "_class"] = "as good as the copy"
            elif osc > row["own_cert"]:
                row[key + "_class"] = "between"
            else:
                row[key + "_class"] = "not above CERTA's"
        rows.append(row)
    report(rows, a)


def report(rows, a):
    lg = [x for x in rows if x["OC"]]
    rest = [x for x in rows if not x["OC"]]
    print("# HG002's records whose nearby alignment scores above their own (`--near-copies cap`, without "
          "`--t2t`)\n")
    print(f"Records with XK > AS in S_near: {len(rows)}; `--long-gaps` realigned (OC): {len(lg)}; others: "
          f"{len(rest)}.\n")
    chk = Counter()
    for x in rows:
        chk["own CIGAR's score = AS"] += x["own"] == x["AS"]
        chk["NM = NM tag"] += x["NM"] == x["NMtag"]
        chk["off >= XK"] += x["off"] is not None and x["off"] >= x["XK"]
        chk["off = XK"] += x["off"] == x["XK"]
        chk["own diagonals' best >= own CIGAR's score (OP/OC's for OC)"] += (
            x["band"] is not None and x["band"] >= x["own_cert"])
    print("## Checks\n")
    print("For a record `--long-gaps` realigned, near_copy left out the diagonals of its certified alignment "
          "(OP/OC), so those are the record's own diagonals here.\n")
    for k, v in chk.items():
        print(f"- {k}: {v} of {len(rows)}")
    print()
    print("## By tier (records without OC)\n")
    print("| tier | records | own diagonals hold better | best is off them | off − own: 1–4 / 5 / 6–9 / 10+ | "
          "minibwa at own / copy / other | BWA-MEM2 at own / copy / other | copy d bp away, ≥ 90 % same |")
    print("|---|---:|---:|---:|---|---|---|---:|")
    tiers = sorted({x["tier"] for x in rest})
    for t in tiers + ["all"]:
        xs = [x for x in rest if t == "all" or x["tier"] == t]
        better = sum(x["band"] is not None and x["band"] > x["own"] for x in xs)
        offbest = sum(x["off"] is not None and x["off"] >= x["any"] for x in xs)
        gaps = Counter()
        for x in xs:
            dlt = (x["off"] or NEG) - x["own"]
            gaps["1-4" if dlt < 5 else "5" if dlt == 5 else "6-9" if dlt < 10 else "10+"] += 1

        def where(k):
            cc = Counter("own" if x[k] == "own" else "copy" if x[k] == "copy" else "other" for x in xs)
            return f"{cc['own']} / {cc['copy']} / {cc['other']}"
        rep = sum(x["copy_same"] is not None and x["copy_same"] >= 0.9 for x in xs)
        print(f"| {t} | {len(xs)} | {better} | {offbest} | {gaps['1-4']} / {gaps['5']} / {gaps['6-9']} / "
              f"{gaps['10+']} | {where('minibwa')} | {where('bwamem2')} | {rep} |")
    print()
    print("## Tier S1: edits on CERTA's diagonals and on the copy's\n")
    print("Unit-cost edits of the whole read (THEORY.md section 3), on the record's own diagonals and on the "
          "copy's (within 7 of its start diagonal, off the record's).\n")
    print("| read | AS | XK | XE | edits own | edits copy | copy d | ≥ 90 % same | minibwa | BWA-MEM2 |")
    print("|---|---:|---:|---:|---:|---:|---:|---|---|---|")
    fewer = 0
    for x in rest:
        if x["tier"] != "S1":
            continue
        fewer += x["ed_copy"] is not None and x["ed_own"] is not None and x["ed_copy"] < x["ed_own"]
        same = "yes" if x["copy_same"] is not None and x["copy_same"] >= 0.9 else "no"
        print(f"| {x['qname']}/{x['mate']} | {x['AS']} | {x['XK']} | {x['XE']} | {x['ed_own']} | {x['ed_copy']} | "
              f"{x['shift']} | {same} | {x['minibwa']} | {x['bwamem2']} |")
    print(f"\nS1 records whose copy has fewer edits than their own diagonals: {fewer}.\n")
    print("## The other aligners' alignment of the same mate, scored with CERTA's scores\n")
    print("Not in the plan (added after its first table): where minibwa and BWA-MEM2 are neither on the record's "
          "diagonals nor on the copy's, their own alignment scored as CERTA scores, against the best off the "
          "record's diagonals (the copy) and the record's own.\n")
    print("*absent*: no record of the mate in that run's CRAM, which holds only the records in the targets, so "
          "the run placed it outside them.\n")
    classes = ["own", "copy", "as good as the copy", "between", "not above CERTA's", "unscored", "unmapped",
               "absent"]
    print("| tier | aligner | " + " | ".join(classes) + " |")
    print("|---|---|" + "---:|" * len(classes))
    for t in tiers + ["all"]:
        xs = [x for x in rest if t == "all" or x["tier"] == t]
        for k, name in (("minibwa", "minibwa"), ("bwamem2", "BWA-MEM2")):
            cc = Counter(x[k] if x[k] in ("unmapped", "absent") else x.get(k + "_class", "unscored") for x in xs)
            print(f"| {t} | {name} | " + " | ".join(str(cc[c]) for c in classes) + " |")
    either = sum(x["minibwa"] == "copy" or x["bwamem2"] == "copy" for x in rest)
    good = sum(any(x.get(k + "_class") in ("copy", "as good as the copy") for k in ("minibwa", "bwamem2"))
               for x in rest)
    print(f"\nRecords with minibwa or BWA-MEM2 on the copy (the plan's count): {either} of {len(rest)}; on the "
          f"copy or one as good: {good} of {len(rest)}.\n")
    print("## The copies, the pairs and the MAPQs\n")
    print("| tier | records | copy's distance ≤ 50 / 51–150 / > 150 bp (median) | proper pair | the mate's tier "
          "(- none in the targets) | MAPQ written | minibwa's MAPQ on the copy or one as good: 0 / 1–4 / 5–19 / "
          "≥ 20 | BWA-MEM2's |")
    print("|---|---:|---|---:|---|---|---|---|")

    def qbins(xs, k):
        cc = Counter()
        for x in xs:
            if x.get(k + "_class") in ("copy", "as good as the copy"):
                q = x[k + "_mapq"]
                cc["0" if q == 0 else "1-4" if q < 5 else "5-19" if q < 20 else "20+"] += 1
        return f"{cc['0']} / {cc['1-4']} / {cc['5-19']} / {cc['20+']}"
    for t in tiers + ["all"]:
        xs = [x for x in rest if t == "all" or x["tier"] == t]
        ds = sorted(abs(x["shift"]) for x in xs if x["shift"] is not None)
        near = sum(d <= 50 for d in ds)
        mid = sum(50 < d <= 150 for d in ds)
        far = sum(d > 150 for d in ds)
        mt = ", ".join(f"{k} {v}" for k, v in Counter(x["mate_tier"] for x in xs).most_common())
        mq = ", ".join(f"{k}: {v}" for k, v in sorted(Counter(x["MAPQ"] for x in xs).items()))
        print(f"| {t} | {len(xs)} | {near} / {mid} / {far} ({ds[len(ds) // 2]}) | "
              f"{sum(x['proper'] for x in xs)} | {mt} | {mq} | {qbins(xs, 'minibwa')} | {qbins(xs, 'bwamem2')} |")
    print()
    print("## The records `--long-gaps` realigned\n")
    above_cert = sum(x["XK"] > x["own_cert"] for x in lg)
    print(f"{len(lg)} records ({', '.join(f'{k} {v}' for k, v in Counter(x['tier'] for x in lg).most_common())}): "
          f"the copy scores above the certified alignment (OP/OC) for {above_cert}; for the others only the "
          f"written two-piece alignment's AS lies below it.\n")
    if a.tsv:
        keys = list(rows[0].keys()) if rows else []
        for x in rows:
            for k in x:
                if k not in keys:
                    keys.append(k)
        with open(a.tsv, "w") as f:
            f.write("\t".join(keys) + "\n")
            for x in rows:
                f.write("\t".join("" if x.get(k) is None else str(x.get(k)) for k in keys) + "\n")


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("regions")
    r.add_argument("dir")
    s = sub.add_parser("score")
    s.add_argument("dir")
    s.add_argument("--tsv")
    a = p.parse_args()
    {"regions": cmd_regions, "score": cmd_score}[a.cmd](a)


if __name__ == "__main__":
    main()
