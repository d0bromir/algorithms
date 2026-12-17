#!/usr/bin/env python3
"""Upstream ATGs (tools/wes_clinical_report/utr.py) against ClinVar (ROADMAP item 33).

  utr_eval.py CLINVAR.vcf.gz MANE.summary.txt.gz ENSEMBL.gff3.gz REF.fa [--held-out] [--list OUT.tsv]

ClinVar variants with at least one star, Pathogenic/Likely pathogenic or Benign/Likely benign, that lie in the 5'UTR exons of
a MANE Select transcript (as utr.annotate decides). Odd chromosomes are the tuning half; --held-out scores the even ones
(look at them once, after the rule is fixed). Prints, per half, how many are marked, and the likelihood ratio
(marked P/LP share) / (marked B/LB share) with a 95 % interval (log method).
"""
import collections
import gzip
import math
import os
import sys
import time

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "tools", "wes_clinical_report"))
import utr as U  # noqa: E402

PLP = {"Pathogenic", "Likely_pathogenic", "Pathogenic/Likely_pathogenic"}
BLB = {"Benign", "Likely_benign", "Benign/Likely_benign"}


def faidx(path):
    idx = {}
    for line in open(path + ".fai"):
        n, ln, off, lb, bb = line.split("\t")[:5]
        idx[n] = (int(ln), int(off), int(lb), int(bb))
    f = open(path, "rb")

    def fetch(c, a, b):
        ln, off, lb, bb = idx[c]
        a, b = max(1, a), min(ln, b)
        s = off + (a - 1) // lb * bb + (a - 1) % lb
        e = off + (b - 1) // lb * bb + (b - 1) % lb
        f.seek(s)
        return f.read(e - s + 1).replace(b"\n", b"").replace(b"\r", b"").decode().upper()
    return fetch


def lr(mp, np_, mb, nb):
    """Likelihood ratio of a mark and its 95 % interval."""
    if not (mp and mb and np_ and nb):
        return (float("inf") if mp and not mb else float("nan")), None, None
    r = (mp / np_) / (mb / nb)
    se = math.sqrt(1 / mp - 1 / np_ + 1 / mb - 1 / nb)
    return r, r * math.exp(-1.96 * se), r * math.exp(1.96 * se)


def main(a):
    clinvar, mane, gff, ref = a[:4]
    held = "--held-out" in a
    out = a[a.index("--list") + 1] if "--list" in a else None
    t0 = time.time()
    keep = set()
    for line in gzip.open(mane, "rt"):
        t = line.rstrip("\n").split("\t")
        if t[0].startswith("#") or len(t) < 10:
            continue
        if t[9] == "MANE Select":
            keep.add(t[7].split(".")[0])
    txs = U.load_gff(gff, keep)
    by_chrom = collections.defaultdict(list)
    for tx in txs.values():
        lo, hi = min(x for x, _y in tx.exons), max(y for _x, y in tx.exons)
        by_chrom[tx.chrom].append((lo, hi, tx))
    fetch = faidx(ref)
    seqs = {}
    n = collections.Counter()
    rows = []
    for line in gzip.open(clinvar, "rt"):
        if line[0] == "#":
            continue
        t = line.split("\t", 8)
        c = t[0]
        if c not in by_chrom or not c.isdigit():
            continue
        half = "tuning" if int(c) % 2 else "held-out"
        if (half == "held-out") != held:
            continue
        info = t[7]
        if "5_prime_UTR" not in info:
            continue
        d = dict(x.split("=", 1) for x in info.split(";") if "=" in x)
        if any(x in d.get("CLNREVSTAT", "") for x in ("no_assertion", "no_classification", "no_interpretation")):
            continue
        s = d.get("CLNSIG", "")
        cls = "P/LP" if s in PLP else "B/LB" if s in BLB else None
        if not cls or "," in t[4] or t[4] in (".", "*"):
            continue
        pos, r, x = int(t[1]), t[3].upper(), t[4].upper()
        for lo, hi, tx in by_chrom[c]:
            if not (lo <= pos <= hi):
                continue
            if tx.id not in seqs:
                seqs[tx.id] = U.spliced(tx, fetch)
            res = U.annotate(tx, fetch, pos, r, x, seqs[tx.id])
            if res is None:
                continue
            kind = "SNV" if len(r) == len(x) == 1 else "indel"
            n[cls, "all"] += 1
            n[cls, kind] += 1
            if res["marked"]:
                n[cls, "marked"] += 1
                n[cls, "marked " + kind] += 1
            for ch in res["changes"]:
                n[cls, f"{ch[0]} -> {ch[3] if ch[0] != 'uAUG_lost' else ch[2]}"] += 1
            rows.append((c, pos, r, x, tx.gene, cls, res["marked"], U.describe(res)))
            break
    print(f"{'held-out' if held else 'tuning'} half: {len(txs)} MANE transcripts, {time.time() - t0:.0f} s")
    for k in sorted({k for _c, k in n}):
        print(f"  {k:32s} P/LP {n['P/LP', k]:6d}   B/LB {n['B/LB', k]:6d}")
    for what in ("", " SNV", " indel"):
        tot = "all" if not what else what.strip()
        r, lo, hi = lr(n["P/LP", "marked" + what], n["P/LP", tot], n["B/LB", "marked" + what], n["B/LB", tot])
        print(f"  likelihood ratio{what or ' (all)'}: {r:.2f}" + (f" (95 % {lo:.2f}-{hi:.2f})" if lo else ""))
    if out:
        with open(out, "w") as f:
            for row in rows:
                f.write("\t".join(map(str, row)) + "\n")


if __name__ == "__main__":
    main(sys.argv[1:])
