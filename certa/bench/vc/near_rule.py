#!/usr/bin/env python3
"""near_rule.py VC_DIR COSTS.tsv: the rule of results/truth_2026-12_near/PLAN.txt.
VC_DIR holds GENOME/NAME.EVAL.extended.csv (hap.py, call.sh); COSTS.tsv has a line
per mapping: genome, name, CPU seconds (user + system), peak KiB. Errors are FN + FP
of PASS SNVs and indels on the whole targets. For each configuration (S_near against
S_refit, S_t2tnear against S_t2trefit; costs against S_nearoff, S_t2tnearoff):
(1) HG002 v5.0q errors fall; (2) the errors summed over HG005 v4.2.1, HG001 v4.2.1
and HG001 Platinum Pedigree fall, and none of the three rises by more than 1 %;
(3) on each genome, CPU rises by at most 5 % and peak memory by at most 1 %."""
import csv
import sys

d, costs_path = sys.argv[1:3]


def errors(genome, name, ev):
    with open(f"{d}/{genome}/{name}.{ev}.extended.csv") as f:
        n = 0
        for r in csv.DictReader(f):
            if r["Filter"] == "PASS" and r["Subtype"] == "*" and r["Subset"] == "*" and r["Type"] in ("SNP", "INDEL"):
                n += int(r["TRUTH.FN"]) + int(r["QUERY.FP"])
        return n


cost = {}
with open(costs_path) as f:
    for line in f:
        g, n, cpu, kib = line.split()
        cost[(g, n)] = (float(cpu), int(kib))
held = [("HG005", "v421"), ("HG001", "v421"), ("HG001", "pp")]
verdicts = []
for label, base, new, coff, con in (("without --t2t", "S_refit", "S_near", "S_nearoff", "S_near"),
                                     ("with --t2t", "S_t2trefit", "S_t2tnear", "S_t2tnearoff", "S_t2tnear")):
    print(f"\n{label}: {new} against {base}")
    a, b = errors("HG002", base, "v5q"), errors("HG002", new, "v5q")
    r1 = b < a
    print(f"  (1) HG002 v5.0q errors {a:,} -> {b:,} ({b - a:+,}): {'holds' if r1 else 'fails'}")
    sa = sb = 0
    worst = []
    for g, ev in held:
        x, y = errors(g, base, ev), errors(g, new, ev)
        sa, sb = sa + x, sb + y
        worst.append(100.0 * (y - x) / x)
        print(f"      {g} {ev}: {x:,} -> {y:,} ({y - x:+,}, {100.0 * (y - x) / x:+.2f} %)")
    r2 = sb < sa and max(worst) <= 1.0
    print(f"  (2) held out, summed: {sa:,} -> {sb:,} ({sb - sa:+,}); largest rise {max(worst):+.2f} %: "
          f"{'holds' if r2 else 'fails'}")
    r3 = True
    for g in ("HG002", "HG005", "HG001"):
        (c0, m0), (c1, m1) = cost[(g, coff)], cost[(g, con)]
        dc, dm = 100.0 * (c1 - c0) / c0, 100.0 * (m1 - m0) / m0
        ok = dc <= 5.0 and dm <= 1.0
        r3 = r3 and ok
        print(f"      {g}: CPU {c0:,.0f} -> {c1:,.0f} s ({dc:+.2f} %), memory {m0 / 2**20:.2f} -> {m1 / 2**20:.2f} GiB "
              f"({dm:+.2f} %)")
    print(f"  (3) cost: {'holds' if r3 else 'fails'}")
    verdicts.append(r1 and r2 and r3)
    print(f"  all three: {'hold' if verdicts[-1] else 'do not all hold'}")
k = sum(verdicts)
print("\nverdict: " + ("--near-copies cap becomes the default in paired interval mode" if k == 2 else
                       "--near-copies cap stays an option (rule holds for one configuration)" if k == 1 else
                       "--near-copies cap is not adopted"))
