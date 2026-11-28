#!/usr/bin/env python3
"""Evaluate wes_mosaic on read mixtures of two GIAB exomes with known low allele-fraction variants.

Mixtures: the coding-exon reads (canonical CDS +/- 50 bp) of one GIAB parent plus a subsample of the other parent's
reads at 5, 10, 20 and 40 % of the total. The minor sample's SNVs that the major sample lacks (GIAB v4.2.1, inside
both benchmark regions) are the truth: heterozygous ones at about half the fraction (2.5-20 %), homozygous ones at
the fraction. The pure major sample gives the false calls of a sample without mosaicism (everything it calls).
Tuning: HG003 + HG004 (Ashkenazi parents); held out: HG006 + HG007 (Han Chinese parents).

wes_mosaic ran once per BAM with permissive settings (--all --min-alt 2 --min-vaf 0.01 --max-p 1; germline calls =
the major sample's GIAB truth, gnomAD = the workflow's extract), so the thresholds are applied here. The settings
are chosen on the tuning pair: the most heterozygous truth variants found in the --select-fraction mixture (20 %:
allele fraction about 10 %; at the exomes' median depth of about 60 at these variants a 5 % allele has 3 reads, too
few, so the first criterion of the 10 % mixture could not be met) with at most --max-pure-calls calls in the pure
sample. Truth = the minor-only SNVs rare in gnomAD (AF < 0.001), as real mosaic variants are. A panel of normals is
built from the candidates of three exomes unrelated to both pairs (raw/PON.*.tsv: HG001, NA12891, NA12892). Every grid point is reported for the held-out pair too.

    mosaic_eval.py --tool tools/wes_mosaic/wes_mosaic.py --dir ~/mosaic
"""
import argparse
import bisect
import collections
import csv
import importlib.util
import itertools
import os
import statistics

FRACS = ("0.05", "0.10", "0.20", "0.40")
PAIRS = {"tuning": ("HG003", "HG004"), "held-out": ("HG006", "HG007")}


def load_tool(path):
    spec = importlib.util.spec_from_file_location("wes_mosaic", path)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


class Regions:
    def __init__(self, path):
        self.iv = collections.defaultdict(list)
        for line in open(path):
            t = line.split("\t")
            self.iv[t[0]].append((int(t[1]), int(t[2])))
        for c in self.iv:
            self.iv[c].sort()
        self.starts = {c: [s for s, _ in v] for c, v in self.iv.items()}
        self.bp = sum(e - s for v in self.iv.values() for s, e in v)

    def __contains__(self, k):
        c, pos = k
        i = bisect.bisect_right(self.starts.get(c, []), pos - 1) - 1
        return i >= 0 and self.iv[c][i][0] < pos <= self.iv[c][i][1]


def load_cands(path, regions):
    out = []
    for r in csv.DictReader(open(path), delimiter="\t"):
        if (r["chrom"], int(r["pos"])) not in regions:
            continue
        fl = r["flags"]
        out.append({"key": (r["chrom"], r["pos"], r["ref"], r["alt"]), "depth": int(r["depth"]),
                    "alt": int(r["alt_reads"]), "vaf": float(r["vaf"]),
                    "strands": int(r["alt_fwd"]) > 0 and int(r["alt_rev"]) > 0,
                    "hard": any(x in fl for x in ("germline call", "common in gnomAD", "homopolymer")),
                    "cluster": "clustered" in fl, "segdup": "segmental duplication" in fl})
    return out


PON_COUNT = {}  # (chrom, pos) -> number of panel-of-normals exomes with a candidate there


def calls(cands, s, tool, cache):
    min_alt, err, max_p, min_vaf, max_vaf, strands, cluster, segdup, pon = s
    out = set()
    for c in cands:
        if pon and PON_COUNT.get(c["key"][:2], 0) >= pon:
            continue
        if c["hard"] or c["alt"] < min_alt or not min_vaf <= c["vaf"] <= max_vaf or c["depth"] < tool.MIN_DEPTH:
            continue
        if (cluster and c["cluster"]) or (segdup and c["segdup"]):
            continue
        if strands and not c["strands"]:
            continue
        k = (c["alt"], c["depth"], err)
        if k not in cache:
            cache[k] = tool.binom_sf(c["alt"], c["depth"], err)
        if cache[k] <= max_p:
            out.add(c["key"])
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--tool", required=True)
    ap.add_argument("--dir", required=True)
    ap.add_argument("--max-pure-calls", type=int, default=5)
    ap.add_argument("--select-fraction", default="0.20", help="mixture whose heterozygous recall is maximised")
    a = ap.parse_args(argv)
    tool = load_tool(a.tool)
    D = a.dir
    data = {}
    for part, (maj, mnr) in PAIRS.items():
        reg = Regions(os.path.join(D, "truth", f"{maj}+{mnr}.regions.bed"))
        # truth: the minor-only SNVs that are rare in gnomAD (AF < 0.001 or absent), like real mosaic variants
        truth = {(r[0], r[1], r[2], r[3]): r[4] for r in csv.reader(open(os.path.join(D, "truth", f"{maj}+{mnr}.tsv")),
                                                                       delimiter="\t")
                 if len(r) < 6 or r[5] in (".", "") or float(r[5]) < 0.001}
        mixes = {f: load_cands(os.path.join(D, "raw", f"{maj}+{mnr}.{f}.tsv"), reg) for f in FRACS}
        pure = load_cands(os.path.join(D, "raw", f"{maj}.pure.tsv"), reg)
        data[part] = (reg, truth, mixes, pure)
    for fn in os.listdir(os.path.join(D, "raw")):  # panel of normals: exomes unrelated to both pairs
        if fn.startswith("PON.") and fn.endswith(".tsv"):
            seen = {(r["chrom"], r["pos"]) for r in csv.DictReader(open(os.path.join(D, "raw", fn)), delimiter="\t")}
            for k in seen:
                PON_COUNT[k] = PON_COUNT.get(k, 0) + 1
    grid = list(itertools.product((3, 4, 5, 6, 8), (0.002, 0.005, 0.01), (1e-4, 1e-6, 1e-8), (0.01, 0.02),
                                  (0.25, 0.35), (True, False), (True, False), (True, False), (0, 1, 2)))
    cache = {}

    def score(part, s):
        reg, truth, mixes, pure = data[part]
        het = {k for k, g in truth.items() if g in ("0/1", "1/0")}
        hom = {k for k, g in truth.items() if g == "1/1"}
        res = {}
        for f, cands in mixes.items():
            c = calls(cands, s, tool, cache)
            res[f] = (len(c & het), len(het), len(c & hom), len(hom), len(c - set(truth)), len(c))
        pc = calls(pure, s, tool, cache)
        return res, len(pc), reg.bp

    best = None
    for s in grid:
        res, npure, _ = score("tuning", s)
        if npure > a.max_pure_calls:
            continue
        key = (res[a.select_fraction][0], -npure)
        if best is None or key > best[0]:
            best = (key, s)
    s = best[1]
    print(f"chosen on the tuning pair: min_alt {s[0]}, error {s[1]}, max_p {s[2]:g}, min_vaf {s[3]}, max_vaf {s[4]}, "
          f"both strands {s[5]}, drop clusters {s[6]}, drop segmental duplications {s[7]}, panel of normals "
          f">= {s[8]} exomes (0: none) (tool defaults "
          f"{tool.MIN_ALT}, {tool.ERROR}, {tool.MAX_P:g}, {tool.MIN_VAF}, {tool.MAX_VAF})")
    for part in PAIRS:
        res, npure, bp = score(part, s)
        print(f"== {part} ({'+'.join(PAIRS[part])}; {bp / 1e6:.1f} Mb of coding regions in both benchmark sets)")
        print("  minor fraction | het found (VAF ~f/2) | hom found (VAF ~f) | calls not in truth | precision")
        for f in FRACS:
            h, nh, o, no, fp, n = res[f]
            print(f"  {float(f) * 100:4.0f} %         | {h}/{nh} ({100 * h / nh:.1f} %)  | {o}/{no} ({100 * o / no:.1f} %) "
                  f"| {fp} | {100 * (n - fp) / n if n else 0:.1f} %")
        print(f"  pure {PAIRS[part][0]}: {npure} calls ({npure / bp * 1e6:.2f} per Mb)")
    print("time and memory per scan (permissive settings):")
    t = []
    for fn in os.listdir(os.path.join(D, "raw")):
        if fn.endswith(".time"):
            sec, kb = open(os.path.join(D, "raw", fn)).read().split()[-2:]
            t.append((float(sec), int(kb)))
    if t:
        print(f"  median {statistics.median(x[0] for x in t):.0f} s (max {max(x[0] for x in t):.0f} s), peak memory "
              f"median {statistics.median(x[1] for x in t) / 1024:.0f} MB, n={len(t)}")


if __name__ == "__main__":
    main()
