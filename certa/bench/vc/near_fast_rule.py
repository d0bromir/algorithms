#!/usr/bin/env python3
"""near_fast_rule.py R: rule (3) of results/truth_2026-12_near_fast/PLAN.txt from vc/near_fast_run.sh's files in R:
GENOME.TAG.md5 (near_md5.sh on truth_2026-12_near's CRAM, then this build's), costs.tsv (genome, name, CPU seconds =
user + system, peak KiB, start and end epoch seconds) and busy.tsv (busy_sampler.py: epoch second, cores busy
outside the run's session in the 30 s before it). Nothing is judged unless every CRAM holds the same records as its
counterpart. A pair during either run of which the others averaged 2 cores or more is marked to be run again."""
import math
import sys

R = sys.argv[1]
genomes = ["HG002", "HG005", "HG001"]
pairs = [("nearoff", "fastoff"), ("near", "fast"), ("t2tnearoff", "t2tfastoff"), ("t2tnear", "t2tfast")]
same = True
print("records, as decoded and with |TLEN| (samtools 1.24):")
for g in genomes:
    for old, new in pairs:
        rows = [line.split() for line in open(f"{R}/{g}.{new}.md5") if line.strip()]
        ok = len(rows) == 2 and rows[0][0] != "missing" and rows[1][0] != "missing" and \
            rows[0][0] == rows[1][0] and rows[0][2] == rows[1][2]
        same &= ok
        print(f"  {g} S_{new} against S_{old}: {'the same' if ok else 'DIFFERENT'}")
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
verdict = {}
for label, off, cap in [("without --t2t", "S_fastoff", "S_fast"), ("with --t2t", "S_t2tfastoff", "S_t2tfast")]:
    print(f"\n{label}: {cap} against {off}")
    holds = True
    for g in genomes:
        (c0, m0, b0), (c1, m1, b1) = cost[(g, off)], cost[(g, cap)]
        dc, dm = 100 * (c1 / c0 - 1), 100 * (m1 / m0 - 1)
        ok = dc <= 5 and dm <= 1
        b = max(b0, b1)
        note = f"; others {b:.2f} cores" + (": run the pair again" if not b < 2 else "")
        print(f"  {g}: CPU {c0:,.0f} -> {c1:,.0f} s ({dc:+.2f} %), memory {m0 / 2**20:.2f} -> {m1 / 2**20:.2f} GiB "
              f"({dm:+.2f} %): {'holds' if ok else 'fails'}{note}")
        holds &= ok
    verdict[label] = holds
    print(f"  (3) cost: {'holds' if holds else 'fails'}")
if not same:
    print("\nverdict: nothing is judged (the records differ)")
elif all(verdict.values()):
    print("\nverdict: --near-copies cap becomes the default in paired interval mode")
elif verdict["with --t2t"]:
    print("\nverdict: --near-copies cap stays an option (rule (3) holds with --t2t only)")
else:
    print("\nverdict: --near-copies cap stays an option (rule (3) holds in neither configuration)")
