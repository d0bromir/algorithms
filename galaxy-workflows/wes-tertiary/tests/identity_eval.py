#!/usr/bin/env python3
"""Evaluate sample identity and contamination (wes_identity) on GIAB exomes (the workflow's IDT alignments).

Kinship: all pairs of the given exomes against the known pedigrees (HG001 is the child of NA12891 and NA12892:
parent-child, kinship 0.25; HG003-HG004 and HG006-HG007 are spouses: unrelated), and a duplicate (two independent
halves of HG001's reads: the same person, 0.5).
Contamination: in-silico mixtures of two unrelated exomes, the reads at the identity sites (+-150 bp) of a major
sample with a minor sample's at 1, 2, 5, 10 and 20 % of the reads; truth = the realised share of the minor
sample's reads in the mixture. The estimator's settings (minimum reads per site, error rate) are chosen on the
tuning pairs by the mean absolute error over all mixtures (and the pure samples), and reported on the held-out
pairs.

    identity_eval.py --tool tools/wes_identity/wes_identity.py --bams DIR --out DIR
"""
import argparse
import importlib.util
import itertools
import json
import os
import random
import statistics
import subprocess
import time

SAMPLES = ("HG001", "HG003", "HG004", "HG006", "HG007", "NA12891", "NA12892")
PEDIGREE = {frozenset(("HG001", "NA12891")): "first-degree relative", frozenset(("HG001", "NA12892")): "first-degree relative"}
TUNING = (("HG001", "HG006"), ("HG003", "HG007"))
HELD_OUT = (("HG004", "NA12891"), ("NA12892", "HG007"))
FRACTIONS = (0.0, 0.01, 0.02, 0.05, 0.10, 0.20)
GRID = {"min_depth": (10, 15, 20, 30), "error": (0.001, 0.002, 0.005, 0.01)}


def load_tool(path):
    spec = importlib.util.spec_from_file_location("wes_identity", path)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def sh(*cmd):
    return subprocess.run(cmd, check=True, capture_output=True, text=True).stdout


def count(bam):
    return int(sh("samtools", "view", "-c", bam).strip())


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--tool", required=True)
    ap.add_argument("--bams", required=True, help="directory with {sample}.bam (indexed)")
    ap.add_argument("--out", required=True)
    a = ap.parse_args(argv)
    tool = load_tool(a.tool)
    os.makedirs(a.out, exist_ok=True)
    sites = tool.load_sites()
    bed = os.path.join(a.out, "sites150.bed")
    with open(bed, "w") as f:
        for c, p, *_ in sites:
            f.write(f"{c}\t{max(0, p - 151)}\t{p + 150}\n")
    # region BAMs (the reads at the sites) and the fingerprints of the whole exomes
    reg, data, secs = {}, {}, []
    for s in SAMPLES:
        bam = os.path.join(a.bams, s + ".bam")
        r = os.path.join(a.out, s + ".sites.bam")
        if not os.path.exists(r + ".bai"):
            sh("samtools", "view", "-b", "-L", bed, "-o", r, bam)
            sh("samtools", "index", r)
        reg[s] = r
        t0 = time.time()
        data[s] = tool.pileup(bam, sites, 8)
        secs.append(time.time() - t0)
    for half, seed in (("A", 11), ("B", 23)):
        h = os.path.join(a.out, f"HG001_half{half}.bam")
        if not os.path.exists(h + ".bai"):
            sh("samtools", "view", "-b", "-s", f"{seed}.5", "-o", h, reg["HG001"])
            sh("samtools", "index", h)
        data["HG001_half" + half] = tool.pileup(h, sites, 8)
    print(f"pileup of a whole exome: median {statistics.median(secs):.1f} s")
    # kinship
    gts = {s: tool.genotypes(d) for s, d in data.items()}
    print("== kinship (KING-robust) with the default settings")
    ok = tot = 0
    for x, y in itertools.combinations(sorted(gts), 2):
        if {x, y} <= {"HG001_halfA", "HG001_halfB", "HG001"} and "HG001" in (x, y):
            continue
        phi, n = tool.kinship(gts[x], gts[y])
        expect = ("same person (duplicate, sample swap or identical twin)" if {x, y} == {"HG001_halfA", "HG001_halfB"}
                  else PEDIGREE.get(frozenset((x.split("_")[0], y.split("_")[0])), "unrelated"))
        got = tool.relation(phi)
        tot += 1
        ok += got == expect
        if got != expect or expect != "unrelated":
            print(f"  {x} - {y}: kinship {phi:.3f} over {n} sites: {got} (expected {expect})")
    print(f"  {ok}/{tot} pairs classified as expected; unrelated pairs' kinship listed only when misclassified")
    # mixtures
    rng = random.Random(7)
    mixes = []
    for pairs, part in ((TUNING, "tuning"), (HELD_OUT, "held-out")):
        for maj, mnr in pairs:
            n1, n2 = count(reg[maj]), count(reg[mnr])
            for f in FRACTIONS:
                m = os.path.join(a.out, f"{maj}+{mnr}.{f:.2f}.bam")
                if f == 0:
                    mixes.append((part, maj, mnr, f, 0.0, data[maj]))
                    continue
                if not os.path.exists(m + ".bai"):
                    rate = f * n1 / ((1 - f) * n2)
                    sub = os.path.join(a.out, "minor.tmp.bam")
                    seed = rng.randint(1, 999)
                    if rate < 1:
                        sh("samtools", "view", "-b", "-s", f"{seed}.{f'{rate:.6f}'.split('.')[1]}", "-o", sub, reg[mnr])
                    else:  # the minor sample has too few reads: all of them (the realised share is the truth)
                        sh("samtools", "view", "-b", "-o", sub, reg[mnr])
                    sh("samtools", "merge", "-f", "-o", m, reg[maj], sub)
                    sh("samtools", "index", m)
                    os.remove(sub)
                got = count(m) - n1
                mixes.append((part, maj, mnr, f, got / count(m), tool.pileup(m, sites, 8)))
    best = None
    for md, er in itertools.product(*GRID.values()):
        errs = [abs(tool.contamination(d, md, er)[0] - real) for part, _a, _b, _f, real, d in mixes if part == "tuning"]
        key = statistics.fmean(errs)
        if best is None or key < best[0]:
            best = (key, md, er)
    _k, md, er = best
    print(f"== contamination: chosen on the tuning pairs: min_depth {md}, error {er} (tool defaults {tool.MIN_DEPTH}, "
          f"{tool.ERROR})")
    rows = []
    for part, maj, mnr, f, real, d in mixes:
        est = tool.contamination(d, md, er)[0]
        rows.append((part, maj, mnr, f, real, est))
        print(f"  {part:8s} {maj}+{mnr} {100 * f:4.0f} % -> realised {100 * real:5.2f} %, estimated {100 * est:5.2f} %")
    for part in ("tuning", "held-out"):
        rs = [r for r in rows if r[0] == part]
        mae = statistics.fmean(abs(r[5] - r[4]) for r in rs)
        det = [r for r in rs if r[4] >= tool.CONTAMINATED]
        fp = [r for r in rs if r[4] < 0.005]
        print(f"  {part}: mean absolute error {100 * mae:.2f} points; reported contaminated (>= {100 * tool.CONTAMINATED:.0f} %) "
              f"{sum(r[5] >= tool.CONTAMINATED for r in det)}/{len(det)} mixtures with >= 2 %; pure or < 0.5 %: "
              f"{sum(r[5] >= tool.CONTAMINATED for r in fp)}/{len(fp)} reported")
    pure = {s: tool.contamination(data[s], md, er)[0] for s in SAMPLES}
    print("  pure exomes:", ", ".join(f"{s} {100 * v:.1f} %" for s, v in pure.items()))
    json.dump({"min_depth": md, "error": er}, open(os.path.join(a.out, "chosen.json"), "w"))


if __name__ == "__main__":
    main()
