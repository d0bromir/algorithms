#!/usr/bin/env python3
"""ROADMAP item 38: wes_mosaic --indels on read mixtures of two GIAB exomes (as tests/mosaic_eval.py for SNVs).

Mixtures: the coding-exon reads (canonical CDS +/- 50 bp) of one GIAB parent plus a subsample of the other parent's
reads at 5, 10, 20 and 40 % of the total. Tuning: HG003 + HG004; held out: HG006 + HG007. Panel of normals: the
indel candidates of three unrelated exomes (HG001, NA12891, NA12892), as for the SNVs.

Truth (fixed before results, ROADMAP item 38): the minor parent's indels of up to 20 bp (GIAB v4.2.1) inside both
benchmark regions and the coding regions, with no variant of the major parent within 10 bp; heterozygous ones at
about half the mixture fraction. Not restricted by gnomAD (only about 65 per pair are rare), so recall and precision
are counted with the gnomAD filter off; the pure exome's calls with every production filter (gnomAD included).
A call matches a truth indel with the same length change within 5 bp (representations of an indel in a repeat
differ). Precision leaves out calls within 10 bp of a minor-parent variant that is not in the truth (their truth is
unknown). Calls are indels only: the SNV calls do not change with --indels.

The tuning pair chooses the alternate reads, the indel error rate, the p-value, the longest repeat and the strand
rule: most heterozygous truth indels found in the 20 % mixture with at most --max-pure-calls indel calls in the pure
exome. Every input TSV is wes_mosaic --indels --all with permissive settings (thresholds are applied here).

    mosaic_indel_eval.py --tool tools/wes_mosaic/wes_mosaic.py --dir /data/mybook/scratch/ind38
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
            c, s, e = line.split()[:3]
            self.iv[c].append((int(s), int(e)))
        for v in self.iv.values():
            v.sort()
        self.starts = {c: [s for s, _ in v] for c, v in self.iv.items()}
        self.bp = sum(e - s for v in self.iv.values() for s, e in v)

    def __contains__(self, k):
        c, p = k
        i = bisect.bisect_right(self.starts.get(c, []), p - 1) - 1
        return i >= 0 and self.iv[c][i][0] < p <= self.iv[c][i][1]


class Near:
    """Indels by chromosome for matching within a window."""

    def __init__(self, rows):
        self.by = collections.defaultdict(list)
        for k in rows:
            self.by[k[0]].append((int(k[1]), len(k[3]) - len(k[2]), k))
        for v in self.by.values():
            v.sort()

    def find(self, c, p, d=None, w=5):
        v = self.by.get(c, [])
        i = bisect.bisect_left(v, (p - w, -10 ** 9))
        out = []
        while i < len(v) and v[i][0] <= p + w:
            if d is None or v[i][1] == d:
                out.append(v[i][2])
            i += 1
        return out


def load_cands(path, regions):
    out = []
    for r in csv.DictReader(open(path), delimiter="\t"):
        if len(r["ref"]) == len(r["alt"]) or (r["chrom"], int(r["pos"])) not in regions:
            continue
        fl = r["flags"]
        rep = 0
        if "repeat (" in fl:
            rep = int(fl.split("repeat (")[1].split()[0])
        out.append({"key": (r["chrom"], r["pos"], r["ref"], r["alt"]), "depth": int(r["depth"]),
                    "alt": int(r["alt_reads"]), "vaf": float(r["vaf"]), "repeat": rep,
                    "strands": int(r["alt_fwd"]) > 0 and int(r["alt_rev"]) > 0,
                    "germline": "germline call" in fl, "gnomad": "common in gnomAD" in fl,
                    "segdup": "segmental duplication" in fl})
    return out


PON_COUNT = {}


def calls(cands, s, tool, cache, gnomad):
    min_alt, err, max_p, max_rep, strands, pon = s
    out = set()
    for c in cands:
        if c["germline"] or c["segdup"] or (gnomad and c["gnomad"]):
            continue
        if pon and PON_COUNT.get(c["key"][:2], 0) >= pon:
            continue
        if c["alt"] < min_alt or not tool.MIN_VAF <= c["vaf"] <= tool.MAX_VAF or c["depth"] < tool.MIN_DEPTH:
            continue
        if c["repeat"] > max_rep or (strands and not c["strands"]):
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
    ap.add_argument("--select-fraction", default="0.20")
    a = ap.parse_args(argv)
    tool = load_tool(a.tool)
    D = a.dir
    data = {}
    for part, (maj, mnr) in PAIRS.items():
        reg = Regions(os.path.join(D, "truth", f"{maj}+{mnr}.regions.bed"))
        truth = {}
        for r in csv.reader(open(os.path.join(D, "truth", f"{maj}+{mnr}.indels.tsv")), delimiter="\t"):
            truth[(r[0], r[1], r[2], r[3])] = r[4]
        other = [tuple(r[:4]) for r in csv.reader(open(os.path.join(D, "truth", f"{maj}+{mnr}.minor_all.tsv")),
                                                  delimiter="\t") if tuple(r[:4]) not in truth]
        mixes = {f: load_cands(os.path.join(D, "raw", f"{maj}+{mnr}.{f}.tsv"), reg) for f in FRACS}
        pure = load_cands(os.path.join(D, "raw", f"{maj}.pure.tsv"), reg)
        data[part] = (reg, truth, Near(truth), Near(other), mixes, pure)
    for fn in os.listdir(os.path.join(D, "raw")):
        if fn.startswith("PON.") and fn.endswith(".tsv"):
            seen = {(r["chrom"], r["pos"]) for r in csv.DictReader(open(os.path.join(D, "raw", fn)), delimiter="\t")
                    if len(r["ref"]) != len(r["alt"])}
            for k in seen:
                PON_COUNT[k] = PON_COUNT.get(k, 0) + 1
    grid = list(itertools.product((3, 4, 5, 6, 8), (0.002, 0.005, 0.01, 0.02), (1e-4, 1e-6, 1e-8),
                                  (4, 6, 8, 10, 12, 1000), (True, False), (0, 1, 2)))
    cache = {}

    def score(part, s):
        reg, truth, near_t, near_o, mixes, pure = data[part]
        res = {}
        for f, cands in mixes.items():
            c = calls(cands, s, tool, cache, gnomad=False)
            het, hom, fp, amb = set(), set(), 0, 0
            for k in c:
                m = near_t.find(k[0], int(k[1]), len(k[3]) - len(k[2]))
                if m:
                    (het if truth[m[0]] in ("0/1", "1/0", "0|1", "1|0") else hom).update(m[:1])
                elif near_o.find(k[0], int(k[1]), None, 10):
                    amb += 1
                else:
                    fp += 1
            nhet = sum(g in ("0/1", "1/0", "0|1", "1|0") for g in truth.values())
            res[f] = (len(het), nhet, len(hom), len(truth) - nhet, fp, len(c) - amb)
        pc = calls(pure, s, tool, cache, gnomad=True)
        return res, len(pc), reg.bp

    best = None
    for s in grid:
        res, npure, _ = score("tuning", s)
        if npure > a.max_pure_calls:
            continue
        key = (res[a.select_fraction][0], -npure)
        if best is None or key > best[0]:
            best = (key, s)
    if best is None:
        print(f"no setting gives at most {a.max_pure_calls} indel calls in the pure tuning exome")
        return
    s = best[1]
    print(f"chosen on the tuning pair: min_alt_indel {s[0]}, indel_error {s[1]}, max_p_indel {s[2]:g}, max_repeat "
          f"{s[3]}, both strands {s[4]}, panel of normals >= {s[5]} exomes (0: none)")
    for part in PAIRS:
        res, npure, bp = score(part, s)
        print(f"== {part} ({'+'.join(PAIRS[part])}; {bp / 1e6:.1f} Mb)")
        print("  minor fraction | het found (VAF ~f/2) | hom found (VAF ~f) | calls not in truth | precision")
        for f in FRACS:
            h, nh, o, no, fp, n = res[f]
            print(f"  {float(f) * 100:4.0f} %         | {h}/{nh} ({100 * h / max(nh, 1):.1f} %) | {o}/{no} "
                  f"({100 * o / max(no, 1):.1f} %) | {fp} | {100 * (n - fp) / n if n else 0:.1f} %")
        print(f"  pure {PAIRS[part][0]}: {npure} indel calls ({npure / bp * 1e6:.2f} per Mb)")
    print("trade-off on the tuning pair (best het found at 20 % per number of pure-exome calls):")
    curve = {}
    for g in grid:
        res, npure, _ = score("tuning", g)
        if npure <= 30 and res["0.20"][0] > curve.get(npure, (-1,))[0]:
            curve[npure] = (res["0.20"][0], res["0.10"][0], g)
    for k in sorted(curve):
        print(f"  {k} calls: {curve[k][0]} at 20 %, {curve[k][1]} at 10 % ({curve[k][2]})")
    t = []
    for fn in os.listdir(os.path.join(D, "raw")):
        if fn.endswith(".time"):
            sec, kb = open(os.path.join(D, "raw", fn)).read().split()[-2:]
            t.append((float(sec), int(kb)))
    if t:
        print(f"time per scan: median {statistics.median(x[0] for x in t):.0f} s (max {max(x[0] for x in t):.0f} s), "
              f"peak memory median {statistics.median(x[1] for x in t) / 1024:.0f} MB, n={len(t)}")


if __name__ == "__main__":
    main()
