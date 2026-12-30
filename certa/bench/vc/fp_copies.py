#!/usr/bin/env python3
"""fp_copies.py: HG002's extra low-map false-allele reads scored at each aligner's copy with one scoring
(results/truth_2026-12_fp_copies, its PLAN.txt).

  fp_copies.py regions DIR > regions.txt      the GRCh38 windows to fetch (samtools faidx -r regions.txt)
  fp_copies.py score DIR WINDOWS.fa --fq R1.fq R2.fq single.fq > copies.md

DIR holds fp_ends.py's inputs (a2's ~/vc/diag/fpreads) and the haplotype SAMs of fp_unlabelled.py. The reads'
sequences come from the FASTQ of S_t2trefit's records of the site reads (a2's ~/vc/diag/fpreads: mates 1, mates
2, and the mates whose partner is outside the targets), checked against CERTA's haplotype SAMs where those hold
the read. The read classes are fp_ends.py's own: it is run in-process and its tables are read.

Scoring, BWA-MEM's defaults: match +1, mismatch -4, a gap of k bases -(6 + k), -5 for each clipped read end,
-1 for a base N on either side. The score of a locus is the larger of the record's own CIGAR there and the
best alignment of the read within --band diagonals of the record's start before clipping, over GRCh38 from
--pad bp before the record (clips included) to --pad bp after it, free to start and end in that window."""
import argparse
import contextlib
import gzip
import io
import os
import re
import runpy
import sys
from collections import Counter

import numpy as np

HAPS = ("mat_Y_EBV_MT", "pat_X_EBV_MT")
RUNS = ("S_t2trefit", "S_refit", "minibwa", "bwa-mem2")
LABEL = {"S_t2trefit": "`S_t2trefit`", "S_refit": "`S_refit`", "minibwa": "minibwa", "bwa-mem2": "BWA-MEM2"}
COST = {"S_t2trefit": ("6,461 s", "42.8 GiB"), "minibwa": ("75,512 s", "9.5 GiB"),
        "bwa-mem2": ("333,333 s", "34.6 GiB")}  # as in results/truth_2026-12_fp_reads
MATCH, MISMATCH, N_SCORE, GAP_OPEN, GAP_EXT, CLIP = 1, -4, -1, 6, 1, 5
NEG = -10 ** 9
COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")
TAG = re.compile(r"\b(NM|AS|XS):i:(-?\d+)")

ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument("step", choices=("regions", "score"))
ap.add_argument("dir")
ap.add_argument("windows", nargs="?")
ap.add_argument("--pad", type=int, default=40)
ap.add_argument("--band", type=int, default=16)
ap.add_argument("--far", type=int, default=21, help="a shifted read counts as another copy from this offset")
ap.add_argument("--fq", nargs=3, metavar=("R1", "R2", "SINGLE"))
a = ap.parse_args()
D = a.dir


def tsv(name):
    with open(f"{D}/{name}") as f:
        return [line.rstrip("\n").split("\t") for line in f if line.strip()]


# fp_ends.py's classes, from its own run.
argv, sys.argv = sys.argv, [os.path.join(os.path.dirname(os.path.abspath(__file__)), "fp_ends.py"), D]
with contextlib.redirect_stdout(io.StringIO()):
    E = runpy.run_path(sys.argv[0], run_name="__main__")
sys.argv = argv
info, groups, ops_of, clips, length = E["info"], E["groups"], E["ops_of"], E["clips"], E["length"]
low = groups["lowmap"]["only"]  # (site, (qname, mate)), the 156

recs = {}  # (run, (qname, mate)) -> record: flag, contig, pos, mapq, cigar, NM, AS, XS
for run in RUNS:
    for r in tsv(f"recs_{run}.tsv"):
        tags = dict(TAG.findall(" ".join(r[8:])))
        recs[(run, (r[1], r[2]))] = dict(flag=int(r[3]), contig=r[4], pos=int(r[5]), mapq=int(r[6]), cigar=r[7],
                                         **{k: int(v) for k, v in tags.items()})


def span(rec):
    """1-based window of a mapped record: --pad bp beyond its ends, clips included."""
    ops = ops_of(rec["cigar"])
    lead, trail = clips(ops)
    ref = sum(n for n, op in ops if op in "MDN=X")
    return max(1, rec["pos"] - lead - a.pad), rec["pos"] + ref - 1 + trail + a.pad


def key(rec):
    s, e = span(rec)
    return f"{rec['contig']}:{s}-{e}"


def mapped(run, q):
    rec = recs.get((run, q))
    return rec if rec is not None and not rec["flag"] & 4 else None


if a.step == "regions":
    out = sorted({key(rec) for _, q in low for run in RUNS if (rec := mapped(run, q)) is not None})
    for k in out:
        print(k)
    print(f"{len(out)} windows for {len({q for _, q in low})} mates", file=sys.stderr)
    sys.exit(0)

# Read sequences as sequenced: the FASTQ of S_t2trefit's records, checked against CERTA's haplotype SAMs.
def fastq(path):
    with open(path) as f:
        while True:
            h = f.readline()
            if not h:
                return
            s = f.readline().strip().upper()
            f.readline()
            f.readline()
            yield h[1:].split()[0], s


seqs = {}
for path, mate in zip(a.fq, ("1", "2", None)):
    for name, s in fastq(path):
        if mate is None:  # a singleton: the mate S_t2trefit has a record of
            ms = [m for m in "12" if ("S_t2trefit", (name, m)) in recs]
            if len(ms) != 1:
                raise SystemExit(f"singleton {name}: records of mates {ms}")
            m = ms[0]
        else:
            m = mate
        if seqs.setdefault((name, m), s) != s:
            raise SystemExit(f"two sequences for {(name, m)}")
names = {b: n for b, n in tsv("names_b.tsv")}
same = Counter()
for h in HAPS:
    with gzip.open(f"{D}/hap_{h}.certa.sam.gz", "rt") as f:
        for line in f:
            t = line.split("\t", 11)
            flag = int(t[1])
            if flag & 0x900 or t[9] == "*":
                continue
            s = t[9].upper()
            if flag & 16:
                s = s.translate(COMP)[::-1]
            k = (names[t[0]], "2" if flag & 128 else "1")
            if k in seqs:
                same[seqs[k] == s] += 1
missing = {q for _, q in low} - set(seqs)
if missing or same[False]:
    raise SystemExit(f"sequences: {len(missing)} of the reads missing, {same[False]} differ from the haplotype SAMs")

win = {}
with open(a.windows) as f:
    k = None
    for line in f:
        line = line.strip()
        if line.startswith(">"):
            k = line[1:].split()[0]
            win[k] = []
        elif k:
            win[k].append(line.upper())
win = {k: "".join(v) for k, v in win.items()}


def oriented(q, rec):
    s = seqs[q]
    return s.translate(COMP)[::-1] if rec["flag"] & 16 else s


def base_score(x, y):
    return N_SCORE if x == "N" or y == "N" else (MATCH if x == y else MISMATCH)


def cigar_score(read, ref, ws, rec):
    """(score without clip penalty, NM, clipped ends, the best contiguous stretch of that score: a gap counted
    whole, no clip penalty, as BWA-MEM's AS) of the record's own CIGAR."""
    r, q, nm, ends = rec["pos"] - ws, 0, 0, 0
    steps = []
    for n, op in ops_of(rec["cigar"]):
        if op in "M=X":
            for i in range(n):
                x, y = read[q + i], ref[r + i]
                steps.append(base_score(x, y))
                nm += x != y or x == "N"
            r, q = r + n, q + n
        elif op == "I":
            steps.append(-GAP_OPEN - GAP_EXT * n)
            nm, q = nm + n, q + n
        elif op in "DN":
            steps.append(-GAP_OPEN - GAP_EXT * n)
            nm, r = nm + n, r + n
        elif op == "S":
            q += n
            ends += 1
    best = cur = NEG
    for x in steps:
        cur = x if cur < 0 else cur + x
        best = max(best, cur)
    return sum(steps), nm, ends, best


def banded(read, ref, c0):
    """Best score of the read against ref, its first base within --band of column c0 (0-based), free start and
    end in ref, -CLIP for each clipped read end."""
    n, w = len(read), len(ref)
    r = np.frombuffer(ref.encode(), dtype=np.uint8)
    cols = np.arange(w + 1)
    prev = np.where(np.abs(cols - c0) <= a.band, 0, NEG).astype(np.int64)  # H[0]: no read base yet, no clip
    f = np.full(w + 1, NEG, dtype=np.int64)
    best = NEG
    for i in range(1, n + 1):
        x = ord(read[i - 1])
        s = np.where((r == ord("N")) | (x == ord("N")), N_SCORE, np.where(r == x, MATCH, MISMATCH))
        start = 0 if i == 1 else -CLIP  # a fresh start at read base i-1 clips the bases before it
        diag = np.full(w + 1, NEG, dtype=np.int64)
        diag[1:] = np.maximum(prev[:-1], start) + s
        f = np.maximum(prev - GAP_OPEN - GAP_EXT, f - GAP_EXT)
        h = np.maximum(diag, f)
        e = np.full(w + 1, NEG, dtype=np.int64)
        e[1:] = np.maximum.accumulate(h[:-1] + cols[:-1]) - GAP_OPEN - GAP_EXT - (cols[1:] - 1)
        h = np.maximum(h, e)
        h[np.abs(cols - i - c0) > a.band] = NEG
        if i < n:
            best = max(best, int(h.max()) - CLIP)
        prev = h
    return max(best, int(prev.max()))


def locus(q, rec):
    """(locus score, own CIGAR score with clip penalties, NM, own score without clip penalty)."""
    ws, _ = span(rec)
    ref = win[key(rec)]
    read = oriented(q, rec)
    own, nm, ends, stretch = cigar_score(read, ref, ws, rec)
    lead = clips(ops_of(rec["cigar"]))[0]
    b = banded(read, ref, rec["pos"] - lead - ws)
    return max(b, own - CLIP * ends), own - CLIP * ends, nm, own, b, stretch


scores, checks = {}, Counter()
for _, q in low:
    for run in RUNS:
        rec = mapped(run, q)
        if rec is None or (run, q) in scores:
            continue
        sc = scores[(run, q)] = locus(q, rec)
        checks[f"{run}: records"] += 1
        checks[f"{run}: NM equal"] += "NM" in rec and sc[2] == rec["NM"]
        checks[f"{run}: NM tagged"] += "NM" in rec
        if "AS" in rec:
            checks[f"{run}: AS tagged"] += 1
            checks[f"{run}: AS equal"] += rec["AS"] == (sc[5] if run == "bwa-mem2" else sc[1])
        checks[f"{run}: band below own CIGAR"] += sc[4] < sc[1]

print("# HG002's extra low-map false-allele reads, scored at each aligner's copy\n")
print("## Checks\n")
print(f"Sequences: all {len({q for _, q in low})} mates found in the FASTQ; where CERTA's haplotype SAMs hold "
      f"the same reads ({same[True]} records of the site reads), none differs.\n")
print("AS is compared with the best contiguous stretch of the record's own CIGAR score for BWA-MEM2 (the plan's "
      "clarified check), and with its CIGAR's score less 5 per clipped end for CERTA (its AS includes the clip "
      "penalty). minibwa's AS uses other scores.\n")
print("| run | records | NM recomputed = NM tag | AS equal | band below own CIGAR |")
print("|---|---:|---:|---:|---:|")
ok = True
for run in RUNS:
    n, nt, ne = checks[f"{run}: records"], checks[f"{run}: NM tagged"], checks[f"{run}: NM equal"]
    at, ae = checks[f"{run}: AS tagged"], checks[f"{run}: AS equal"]
    print(f"| {LABEL[run]} | {n} | {ne} of {nt} | {ae} of {at} | {checks[f'{run}: band below own CIGAR']} |")
    if nt and ne < 0.99 * nt:
        ok = False
    if run == "bwa-mem2" and at and ae < 0.95 * at:
        ok = False
print(f"\nThe plan's checks (NM >= 99 % in every run, BWA-MEM2's AS >= 95 %): {'pass' if ok else 'FAIL'}.")
if not ok:
    sys.exit("checks failed: nothing judged")


def far(run, r):
    o = info[r][run]
    return o[0] == "another locus" or (o[0] == "shifted" and o[1]["offset"] is not None and abs(o[1]["offset"]) >= a.far)


def diff(run, r):
    k, q = r
    return scores[("S_t2trefit", q)][0] - scores[(run, q)][0]


def cls(d):
    return "equal" if abs(d) <= 4 else ("CERTA's better" if d >= 5 else "other's better")


def dbin(d):
    for lim, lab in ((-9, "<= -10"), (-4, "-9 to -5"), (0, "-4 to -1"), (1, "0"), (5, "1 to 4"), (10, "5 to 9")):
        if d < lim:
            return lab
    return ">= 10"


CL = ("equal", "CERTA's better", "other's better")
print("\n## 1. The rule: the reads minibwa puts at another copy\n")
print("| aligner | reads at another copy | equal (abs D <= 4) | CERTA's better (D >= 5) | its own better (D <= -5) "
      "| CPU | memory |")
print("|---|---:|---:|---:|---:|---:|---:|")
res = {}
for run in ("minibwa", "bwa-mem2"):
    rs = [r for r in low if far(run, r) and mapped(run, r[1]) is not None]
    c = Counter(cls(diff(run, r)) for r in rs)
    res[run] = (rs, c)
    cpu, mem = COST[run]
    print(f"| {LABEL[run]} | {len(rs)} | {c['equal']} | {c[CL[1]]} | {c[CL[2]]} | {cpu} | {mem} |")
rs, c = res["minibwa"]
top = max(CL, key=lambda x: c[x])
half = [x for x in CL if 2 * c[x] >= len(rs)]
print(f"\nCERTA's own row: `S_t2trefit` places all of them at its copy ({COST['S_t2trefit'][0]}, "
      f"{COST['S_t2trefit'][1]}).")
VERDICT = {"equal": "the copies tie", "CERTA's better": "CERTA's copy is better",
           "other's better": "minibwa's copy is better"}
if half:
    print(f"**Verdict: {VERDICT[half[0]]}** for {c[half[0]]} of {len(rs)} (at least half).")
else:
    print(f"**Verdict: no class holds half.** The largest: {top} ({c[top]} of {len(rs)}).")

print("\n## 2. D, CERTA's score minus the other aligner's, at the reads it puts at another copy\n")
for run in ("minibwa", "bwa-mem2"):
    rs = res[run][0]
    order = ("<= -10", "-9 to -5", "-4 to -1", "0", "1 to 4", "5 to 9", ">= 10")
    b = Counter(dbin(diff(run, r)) for r in rs)
    print(f"- {LABEL[run]}: " + ", ".join(f"{x}: {b[x]}" for x in order))
for x in ("another locus", "shifted"):
    rs = [r for r in res["minibwa"][0] if info[r]["minibwa"][0] == x]
    print(f"- minibwa, {x} ({len(rs)}): " + ", ".join(f"{k} {v}" for k, v in Counter(cls(diff('minibwa', r))
                                                                                     for r in rs).most_common()))

print("\n## 3. BWA-MEM2's own second copy (AS - XS)\n")


def xs_bin(rec):
    if rec is None:
        return "not in the targets or unmapped"
    if "XS" not in rec:
        return "no XS"
    g = rec["AS"] - rec["XS"]
    return "AS = XS" if g <= 0 else ("1-4" if g <= 4 else ("5-9" if g <= 9 else ">= 10"))


for name, rs in (("minibwa below the floor at the site", [r for r in low if info[r]["minibwa"][0] == "below the floor"]),
                 ("all 156", low)):
    b = Counter(xs_bin(mapped("bwa-mem2", r[1])) for r in rs)
    print(f"- {name} ({len(rs)}): " + ", ".join(f"{k} {v}" for k, v in b.most_common()))

print("\n## 4. The scores\n")
for run in ("minibwa", "bwa-mem2"):
    rs = res[run][0]
    print(f"- {LABEL[run]}: CERTA's locus score median {np.median([scores[('S_t2trefit', q)][0] for _, q in rs]):g}, "
          f"its own {np.median([scores[(run, q)][0] for _, q in rs]):g}")
