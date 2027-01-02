#!/usr/bin/env python3
"""far_rule.py: the rule of results/truth_2027-01_far/PLAN.txt.

  far_rule.py errors VC_DIR GENOME/NAME ... > ERRORS.tsv   (a2: hap.py's GENOME/NAME.EVAL.extended.csv by call.sh)
  far_rule.py verdict R [--errors ERRORS.tsv]

errors: FN + FP of PASS SNVs and indels on the whole targets (as vc/near_rule.py), for each truth the file has
(v5q, cmrg, v421, pp). verdict reads vc/far_run.sh's files in R: GENOME.TAG.md5 (near_md5.sh: truth_2026-12_near_fast's
CRAM, then this build's off run), GENOME.TAG.far (far_records.py: cap against off), costs.tsv (genome, name, CPU s,
peak KiB, start and end epoch s), busy.tsv (busy_sampler.py) and H.tsv, H_t2t.tsv (truth_far.py score). For each
configuration on its own (without --t2t: S_far against S_faroff, calls against S_near's; with --t2t: S_t2tfar
against S_t2tfaroff, calls against S_t2tnear's):
(1) test H: the misplaced summed over the four N fall, and none of the four rises by more than 1 %;
(2) DeepVariant: HG002's errors against v5.0q do not rise; summed over HG005 v4.2.1, HG001 v4.2.1 and HG001
    Platinum Pedigree they do not rise, and none of the three rises by more than 1 %;
(3) on each genome's subset, CPU rises by at most 5 % and peak memory by at most 1 %.
Nothing is judged unless the off runs hold the same records as main's and the cap changed MAPQ alone. A pair of
runs during either of which the other sessions averaged 2 cores or more is marked to be run again."""
import csv
import math
import os
import sys

GENOMES = ("HG002", "HG005", "HG001")
HELD = (("HG005", "v421"), ("HG001", "v421"), ("HG001", "pp"))
CONFIGS = (("without --t2t", "faroff", "far", "S_near", "H.tsv"),
           ("with --t2t", "t2tfaroff", "t2tfar", "S_t2tnear", "H_t2t.tsv"))


def hap_errors(path):
    n = 0
    with open(path) as f:
        for r in csv.DictReader(f):
            if r["Filter"] == "PASS" and r["Subtype"] == "*" and r["Subset"] == "*" and r["Type"] in ("SNP", "INDEL"):
                n += int(r["TRUTH.FN"]) + int(r["QUERY.FP"])
    return n


def cmd_errors(d, specs):
    print("genome\tname\ttruth\terrors")
    for spec in specs:
        g, name = spec.split("/", 1)
        for ev in ("v5q", "cmrg", "v421", "pp"):
            p = f"{d}/{g}/{name}.{ev}.extended.csv"
            if os.path.exists(p):
                print(f"{g}\t{name}\t{ev}\t{hap_errors(p)}")


def cmd_verdict(R, errors_path):
    same = True
    print("records:")
    for g in GENOMES:
        for old, new in (("fast", "faroff"), ("t2tfast", "t2tfaroff")):
            rows = [line.split() for line in open(f"{R}/{g}.{new}.md5") if line.strip()]
            ok = len(rows) == 2 and "missing" not in (rows[0][0], rows[1][0]) and \
                rows[0][0] == rows[1][0] and rows[0][2] == rows[1][2]
            same &= ok
            print(f"  {g} S_{new} against S_{old}: {'the same' if ok else 'DIFFERENT'}")
        for new in ("far", "t2tfar"):
            first = open(f"{R}/{g}.{new}.far").readline()
            ok = first.startswith("records ") and first.rstrip().endswith("nothing else changed")
            same &= ok
            print(f"  {g} S_{new} against its off run: {'MAPQ alone changed' if ok else 'FAILS: ' + first.strip()}")
    busy = []
    for line in open(f"{R}/busy.tsv"):
        f = line.split("\t")
        if f[0].isdigit():
            busy.append((int(f[0]), float(f[1])))

    def others(t0, t1):  # the samples whose 30 s overlap [t0, t1]
        xs = [c for t, c in busy if t > t0 and t - 30 < t1]
        return sum(xs) / len(xs) if xs else math.nan

    cost = {}
    for line in open(f"{R}/costs.tsv"):
        g, n, cpu, kib, t0, t1 = line.split()
        cost[(g, n)] = (float(cpu), int(kib), others(int(t0), int(t1)))
    err = {}
    if errors_path:
        with open(errors_path) as f:
            for r in csv.DictReader(f, delimiter="\t"):
                err[(r["genome"], r["name"], r["truth"])] = int(r["errors"])
    verdict = []
    for label, off, cap, base, tsv in CONFIGS:
        print(f"\n{label}: S_{cap} against S_{off} (calls against {base}'s)")
        rows = [line.rstrip("\n").split("\t") for line in open(f"{R}/{tsv}")][1:]
        o, c = [float(r[3]) for r in rows], [float(r[4]) for r in rows]
        worst = max((y - x) / x if x else (0.0 if y == x else math.inf) for x, y in zip(o, c))
        r1 = sum(c) < sum(o) and worst <= 0.01
        print("  (1) test H: " + ", ".join(f"{float(r[1]) * 100:.2f} %: {float(r[3]):,.1f} -> {float(r[4]):,.1f}"
                                           for r in rows) +
              f"; summed {sum(o):,.1f} -> {sum(c):,.1f}, largest rise {100 * worst:+.2f} %: "
              f"{'holds' if r1 else 'fails'}")
        if err:
            a, b = err[("HG002", base, "v5q")], err[("HG002", f"S_{cap}", "v5q")]
            sa = sb = 0
            rises = []
            for g, ev in HELD:
                x, y = err[(g, base, ev)], err[(g, f"S_{cap}", ev)]
                sa, sb = sa + x, sb + y
                rises.append(100.0 * (y - x) / x)
                print(f"      {g} {ev}: {x:,} -> {y:,} ({y - x:+,}, {100.0 * (y - x) / x:+.2f} %)")
            r2 = b <= a and sb <= sa and max(rises) <= 1.0
            print(f"  (2) HG002 v5.0q {a:,} -> {b:,} ({b - a:+,}); held out, summed {sa:,} -> {sb:,} ({sb - sa:+,}); "
                  f"largest rise {max(rises):+.2f} %: {'holds' if r2 else 'fails'}")
        else:
            r2 = None
            print("  (2) DeepVariant: not yet (no ERRORS.tsv)")
        r3 = True
        for g in GENOMES:
            (c0, m0, b0), (c1, m1, b1) = cost[(g, f"S_{off}")], cost[(g, f"S_{cap}")]
            dc, dm = 100 * (c1 / c0 - 1), 100 * (m1 / m0 - 1)
            ok = dc <= 5 and dm <= 1
            bb = max(b0, b1)
            note = f"; others {bb:.2f} cores" + (": run the pair again" if not bb < 2 else "")
            print(f"      {g}: CPU {c0:,.0f} -> {c1:,.0f} s ({dc:+.2f} %), memory {m0 / 2**20:.2f} -> "
                  f"{m1 / 2**20:.2f} GiB ({dm:+.2f} %): {'holds' if ok else 'fails'}{note}")
            r3 &= ok
        print(f"  (3) cost: {'holds' if r3 else 'fails'}")
        verdict.append((r1, r2, r3))
    if not same:
        print("\nverdict: nothing is judged (the records check fails)")
    elif any(v[1] is None for v in verdict):
        print("\nverdict: waits for DeepVariant; so far (1) and (3): " +
              ", ".join(f"{c[0]}: {'hold' if v[0] and v[2] else 'do not both hold'}" for c, v in zip(CONFIGS, verdict)))
    else:
        k = sum(all(v) for v in verdict)
        print("\nverdict: " + ("--far-copies cap becomes the default in paired interval mode" if k == 2 else
                               "--far-copies cap stays an option (the rule holds for one configuration)" if k == 1 else
                               "--far-copies cap is not adopted"))


if __name__ == "__main__":
    if sys.argv[1] == "errors":
        cmd_errors(sys.argv[2], sys.argv[3:])
    elif sys.argv[1] == "verdict":
        cmd_verdict(sys.argv[2], sys.argv[4] if len(sys.argv) > 4 and sys.argv[3] == "--errors" else None)
    else:
        sys.exit(__doc__)
