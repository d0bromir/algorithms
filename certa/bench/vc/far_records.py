#!/usr/bin/env python3
"""far_records.py OFF.sam CAP.sam [--names]: records mapped without and with
--far-copies cap (CERTA's output, or its CRAMs decoded, in the same order).
Every field but MAPQ and the XQ, XP and XJ tags must match, OFF has no XJ,
MAPQ may only fall, a record whose MAPQ fell has XJ, and XQ stays at or
below MAPQ (exits 1 at the first record that breaks this). With --witness,
XH may also go: it is written only with an XQ above 0. Prints the records
with another pair found (XJ) and those whose MAPQ fell, by tier, and MAPQ
before and after (results/truth_2027-01_far).

--names: the reads are simulate.py's pairs, named by their truth, and each
mate follows its partner (CERTA's own output order). Adds the pair margin
S - XJ (S: the two mates' AS) and, in each file, the records more than 150 bp
from their truth at MAPQ >= 20 and >= 1."""
import re
import sys
from collections import Counter

STRIP = re.compile(r"\t(?:XQ|XP|XJ|XH):i:-?\d+")
WINDOW = 150


def tag(line, name):
    m = re.search(r"\t" + name + r":[iZ]:([^\t\n]+)", line)
    return m.group(1) if m else None


def records(f):
    return (line for line in f if not line.startswith("@"))


def at_truth(line):
    t = line.split("\t", 5)
    f = t[0].split("_")  # r<i>_<contig>_<pos1>_<s1>_<pos2>_<s2>_<edits>
    pos = f[-3] if int(t[1]) & 128 else f[-5]
    return t[2] == "_".join(f[1:-5]) and abs(int(t[3]) - int(pos)) <= WINDOW


names = "--names" in sys.argv[3:]
n = mapped = xj = low = 0
tier_n, tier_xj, tier_low = Counter(), Counter(), Counter()
before_after, margin, margin_low = Counter(), Counter(), Counter()
wrong = {k: Counter() for k in ("off", "cap")}
pending = None  # names: the previous record, (qname, AS, XJ, lowered) of OFF/CAP
with open(sys.argv[1]) as fa0, open(sys.argv[2]) as fb0:
    fa, fb = records(fa0), records(fb0)
    for la, lb in zip(fa, fb):
        n += 1
        a, b = la.split("\t", 5), lb.split("\t", 5)
        if a[:4] != b[:4] or STRIP.sub("", a[5]) != STRIP.sub("", b[5]) or tag(la, "XJ") is not None:
            sys.exit(f"record {n} differs beyond MAPQ, XQ, XP and XJ:\n{la}{lb}")
        qa, qb = int(a[4]), int(b[4])
        xq, k = tag(lb, "XQ"), tag(lb, "XJ")
        if qb > qa or (xq is not None and int(xq) > qb) or (qb < qa and k is None):
            sys.exit(f"record {n}: MAPQ {qa} -> {qb}, XQ {xq}, XJ {k}:\n{la}{lb}")
        ha, hb = tag(la, "XH"), tag(lb, "XH")
        if ha != hb and not (hb is None and xq == "0"):
            sys.exit(f"record {n}: XH {ha} -> {hb} with XQ {xq}:\n{la}{lb}")
        flag = int(a[1])
        if names and not flag & 0x900:
            here = (a[0], int(tag(la, "AS") or 0) if not flag & 4 else None, k, qb < qa)
            if pending is not None and pending[0] == a[0]:
                for x, y in ((pending, here), (here, pending)):
                    if x[2] is not None and x[1] is not None and y[1] is not None:
                        d = x[1] + y[1] - int(x[2])
                        margin[d] += 1
                        if x[3]:
                            margin_low[d] += 1
                pending = None
            else:
                pending = here
        if flag & 4:
            continue
        mapped += 1
        t = tag(la, "XT") or "-"
        tier_n[t] += 1
        if k is not None:
            xj += 1
            tier_xj[t] += 1
        if qb < qa:
            low += 1
            tier_low[t] += 1
            before_after[(qa // 10 * 10, qb // 10 * 10)] += 1
        if names and not flag & 0x900 and not at_truth(la):
            for key, q in (("off", qa), ("cap", qb)):
                wrong[key]["MAPQ >= 20"] += q >= 20
                wrong[key]["MAPQ >= 1"] += q >= 1
    if next(fa, None) is not None or next(fb, None) is not None:
        sys.exit(f"record counts differ after {n}")


def pct(x, d):
    return f"{100.0 * x / d:.3f} %" if d else "-"


print(f"records {n:,}, mapped {mapped:,}: another pair found (XJ) on {xj:,} ({pct(xj, mapped)}), "
      f"MAPQ lowered on {low:,} ({pct(low, mapped)}); nothing else changed")
print("| tier | mapped | XJ | MAPQ lowered |\n|---|---:|---:|---:|")
for t in sorted(tier_n):
    print(f"| {t} | {tier_n[t]:,} | {tier_xj[t]:,} | {tier_low[t]:,} |")
print("MAPQ lowered, decade before -> after: "
      + ", ".join(f"{x}->{y}: {c:,}" for (x, y), c in sorted(before_after.items(), reverse=True)))
if names:
    print("S - XJ, mates with XJ: " + ", ".join(f"{d}: {c:,}" for d, c in sorted(margin.items())))
    print("S - XJ, mates whose MAPQ fell: " + ", ".join(f"{d}: {c:,}" for d, c in sorted(margin_low.items())))
    for key in ("off", "cap"):
        print(f"misplaced primary records (> {WINDOW} bp from the truth), {key}: "
              + ", ".join(f"{lv}: {c:,}" for lv, c in sorted(wrong[key].items(), reverse=True)))
