#!/usr/bin/env python3
"""near_records.py OFF.sam CAP.sam: one subset's records mapped without and
with --near-copies cap (CERTA's CRAMs, decoded, same order). Every field but
MAPQ and the XQ, XP and XK tags must match, OFF has no XK, MAPQ may only
fall, and XQ stays at or below MAPQ (exits 1 at the first record that breaks
this). Prints the records with a nearby copy (XK) and those whose MAPQ fell,
by tier; MAPQ before and after; and AS - XK (results/truth_2026-12_near)."""
import re
import sys
from collections import Counter

STRIP = re.compile(r"\t(?:XQ|XP|XK):i:-?\d+")


def tag(line, name):
    m = re.search(r"\t" + name + r":[iZ]:([^\t\n]+)", line)
    return m.group(1) if m else None


n = mapped = xk = low = 0
tier_n, tier_xk, tier_low = Counter(), Counter(), Counter()
before_after, margin = Counter(), Counter()
def records(f):
    return (line for line in f if not line.startswith("@"))


with open(sys.argv[1]) as fa0, open(sys.argv[2]) as fb0:
    fa, fb = records(fa0), records(fb0)
    for la, lb in zip(fa, fb):
        n += 1
        a, b = la.split("\t", 5), lb.split("\t", 5)
        if a[:4] != b[:4] or STRIP.sub("", a[5]) != STRIP.sub("", b[5]) or tag(la, "XK") is not None:
            sys.exit(f"record {n} differs beyond MAPQ, XQ, XP and XK:\n{la}{lb}")
        qa, qb = int(a[4]), int(b[4])
        xq = tag(lb, "XQ")
        if qb > qa or (xq is not None and int(xq) > qb):
            sys.exit(f"record {n}: MAPQ {qa} -> {qb}, XQ {xq}:\n{la}{lb}")
        if int(a[1]) & 4:
            continue
        mapped += 1
        t = tag(la, "XT") or "-"
        tier_n[t] += 1
        k = tag(lb, "XK")
        if k is not None:
            xk += 1
            tier_xk[t] += 1
            margin[int(tag(la, "AS")) - int(k)] += 1
        if qb < qa:
            low += 1
            tier_low[t] += 1
            before_after[(qa // 10 * 10, qb // 10 * 10)] += 1
    if next(fa, None) is not None or next(fb, None) is not None:
        sys.exit(f"record counts differ after {n}")


def pct(x, d):
    return f"{100.0 * x / d:.3f} %" if d else "-"


print(f"records {n:,}, mapped {mapped:,}: a nearby copy (XK) on {xk:,} ({pct(xk, mapped)}), "
      f"MAPQ lowered on {low:,} ({pct(low, mapped)}); nothing else changed")
print("| tier | mapped | XK | MAPQ lowered |\n|---|---:|---:|---:|")
for t in sorted(tier_n):
    print(f"| {t} | {tier_n[t]:,} | {tier_xk[t]:,} | {tier_low[t]:,} |")
print("MAPQ lowered, decade before -> after: "
      + ", ".join(f"{x}->{y}: {c:,}" for (x, y), c in sorted(before_after.items(), reverse=True)))
print("AS - XK: " + ", ".join(f"{d}: {c:,}" for d, c in sorted(margin.items())))
