#!/usr/bin/env python3
"""Evaluate CYP2D6 copy number from exomes (wes_cyp2d6) against Cyrius calls on the same people's 30x genomes.

Panel (--panel; tests/cyp2d6_fetch.sh fetched each exome's chr22:40.6-43.6 Mb): 1000 Genomes samples with a passing
Cyrius genotype (Chen et al., Pharmacogenomics J 2021, Table S3 of the preprint's supplement): every sample whose
genotype has a deletion (*5), a duplication (xN) or a hybrid / tandem (*13, *36, *68, '+'), and as many others drawn
at random. Truth = the number of full CYP2D6 copies in the genotype: *5 counts 0, xN counts N, the CYP2D6-CYP2D7
hybrids with only the CYP2D6 5' end (*68) and the CYP2D7-CYP2D6 hybrids (*13 family) count 0; copies with a CYP2D7
3' end (*36, *4.013, *61, *63) count 1 and are also counted as 3'-converted copies.

The 1000 Genomes exomes were captured with several kits, so each exome is calibrated against the K tuning exomes
with the most similar control-exon depth profile (never itself), as a laboratory would build one kit reference
(wes_cyp2d6 --build-reference) from its own exomes. Settings (method, reads per site, K, hybrid threshold) are chosen
on the tuning half (even positions of the sorted panel) by the share of exact copy-number calls; every result is
reported on the held-out half (odd positions).

    cyp2d6_eval.py --tool tools/wes_cyp2d6/wes_cyp2d6.py --panel panel_cyp.tsv --bams DIR [--cache measured.json]
"""
import argparse
import collections
import importlib.util
import itertools
import json
import math
import os
import re
try:
    import resource
except ImportError:  # Windows
    resource = None
import statistics
import time

D7_5PRIME = {"*13", "*79", "*80", "*68"}     # hybrids without the CYP2D6 body
D7_3PRIME = {"*36", "*4.013", "*61", "*63"}  # CYP2D6 copies with a CYP2D7 3' end
GRID = {"method": ("psv", "depth", "mean"), "min_reads": (5, 10, 20), "k": (15, 30, 60, 0), "hyb68": (0.6, 1.0, 1.4)}
CUT_GRID = [round(0.3 + 0.05 * i, 2) for i in range(120)]


def load_tool(path):
    spec = importlib.util.spec_from_file_location("wes_cyp2d6", path)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def truth(genotype):
    """(full CYP2D6 copies, 3'-converted copies, has deletion) from a Cyrius genotype such as '*1/*36+*10'."""
    full = conv = 0
    dele = False
    for hap in genotype.split("/"):
        for unit in hap.split("+"):
            m = re.match(r"(\*[\d.]+)(?:x(\d+))?", unit.strip())
            if not m:
                continue
            allele, k = m.group(1), int(m.group(2) or 1)
            if allele == "*5":
                dele = True
                continue
            if allele in D7_5PRIME:
                continue
            full += k
            conv += k if allele in D7_3PRIME else 0
    return full, conv, dele


def profile(dep):
    ctrl = sorted(k for k in dep if k.startswith("ctrl_"))
    vals = [dep[k] for k in ctrl]
    med = statistics.median([v for v in vals if v > 0] or [1])
    return [math.log((v + 1) / (med + 1)) for v in vals]


def corr(a, b):
    ma, mb = statistics.fmean(a), statistics.fmean(b)
    num = sum((x - ma) * (y - mb) for x, y in zip(a, b))
    den = math.sqrt(sum((x - ma) ** 2 for x in a) * sum((y - mb) ** 2 for y in b))
    return num / den if den else 0.0


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--tool", required=True)
    ap.add_argument("--panel", required=True)
    ap.add_argument("--bams", required=True)
    ap.add_argument("--cache")
    a = ap.parse_args(argv)
    tool = load_tool(a.tool)
    panel = []
    for line in open(a.panel):
        t = line.rstrip("\n").split("\t")
        if os.path.exists(os.path.join(a.bams, t[0] + ".bam.bai")):
            panel.append((t[0], t[1], t[2]))
    panel.sort()
    cache = json.load(open(a.cache)) if a.cache and os.path.exists(a.cache) else {}
    t0 = time.time()
    secs = []
    for s, _p, _g in panel:
        if s in cache:
            continue
        t1 = time.time()
        bam = os.path.join(a.bams, s + ".bam")
        rows, ratios, norm = tool.measure(bam)
        dep = tool.depths(bam, None, tool.exon_regions(tool.prefix_of(bam, None)))
        cache[s] = {"rows": rows, "ratios": ratios, "norm": norm, "profile": profile(dep)}
        secs.append(time.time() - t1)
    if a.cache:
        json.dump(cache, open(a.cache, "w"))
    print(f"{len(panel)} exomes measured ({time.time() - t0:.0f} s"
          + (f"; median {statistics.median(secs):.1f} s per exome" if secs else ", cached") + ")")
    tune = [x for i, x in enumerate(panel) if i % 2 == 0]
    held = [x for i, x in enumerate(panel) if i % 2 == 1]
    for part, xs in (("tuning", tune), ("held-out", held)):
        tc = collections.Counter(truth(g)[0] for _s, _p, g in xs)
        print(f"  {part}: {len(xs)} samples; full CYP2D6 copies in the truth: {dict(sorted(tc.items()))}")
    tune_ids = [s for s, _p, _g in tune]
    sim = {}

    def neighbours(s, k):
        if s not in sim:
            sim[s] = sorted(((corr(cache[s]["profile"], cache[t]["profile"]), t) for t in tune_ids if t != s),
                            reverse=True)
        return [t for _c, t in (sim[s] if not k else sim[s][:k])]

    kits = {}

    def kit_for(s, k):
        key = (s, k)
        if key not in kits:
            ms = [(cache[t]["rows"], cache[t]["ratios"], cache[t]["norm"]) for t in neighbours(s, k)]
            kits[key] = tool.reference_from(ms)
        return kits[key]

    def evaluate(xs, p):
        out = []
        for s, pop, g in xs:
            c = cache[s]
            rows = [dict(r) for r in c["rows"]]
            k = kit_for(s, p["k"])
            res = tool.estimate(rows, c["ratios"], c["norm"], {"site": {int(x): v for x, v in k["site"].items()},
                                                                 "exon": k["exon"]},
                                method=p["method"], min_reads=p["min_reads"], hyb68=p["hyb68"],
                                cuts=p.get("cuts", tool.CUTS))
            out.append((s, pop, g, truth(g), res))
        return out

    def score(out):
        n = len(out)
        called = [o for o in out if o[4].get("copies") is not None]
        exact = sum(1 for o in called if o[4]["copies"] == min(o[3][0], 5))
        return exact, len(called), n

    def fit_cuts(out):
        """Cut-off between each pair of neighbouring copy numbers that classifies most tuning samples of the two."""
        cuts = []
        for k in range(5):
            pair = [(o[4]["copies_estimate"], min(o[3][0], 5)) for o in out
                    if o[4].get("copies") is not None and min(o[3][0], 5) in (k, k + 1)]
            if not pair:
                cuts.append(tool.CUTS[k])
                continue
            best_t = max(CUT_GRID, key=lambda t: (sum(1 for e, tt in pair if (e >= t) == (tt == k + 1)),
                                                 -abs(t - tool.CUTS[k])))
            cuts.append(best_t)
        for i in range(1, 5):
            cuts[i] = max(cuts[i], cuts[i - 1] + 0.05)
        return tuple(cuts)

    best = None
    for vals in itertools.product(*GRID.values()):
        p = dict(zip(GRID, vals))
        p["cuts"] = fit_cuts(evaluate(tune, p))
        ex, nc, n = score(evaluate(tune, p))
        key = (ex, nc)
        if best is None or key > best[0]:
            best = (key, p)
    p = best[1]
    print(f"chosen on the tuning half: {p} (tool defaults method {tool.METHOD}, min reads {tool.MIN_SITE_READS}, "
          f"*68 {tool.HYB68}, cuts {tool.CUTS})")
    for part, xs in (("tuning", tune), ("held-out", held)):
        out = evaluate(xs, p)
        ex, nc, n = score(out)
        h68 = [o for o in out if o[4].get("copies") is not None]
        t68 = sum(1 for o in h68 if "*68" in o[2] and o[4].get("hybrid_68"))
        f68 = sum(1 for o in h68 if "*68" not in o[2] and o[4].get("hybrid_68"))
        n68 = sum(1 for o in h68 if "*68" in o[2])
        print(f"== {part}: {n} samples, called {nc}, exact full-copy number {ex}/{nc} ({100 * ex / max(1, nc):.1f} %)")
        conf = collections.Counter((min(o[3][0], 5), o[4].get("copies")) for o in out)
        print("   truth -> called:", dict(sorted(conf.items(), key=lambda x: (x[0][0], str(x[0][1])))))
        for name, is_t in (("deletion (fewer than 2 full copies)", lambda t: t[0] < 2),
                           ("duplication (more than 2 full copies)", lambda t: t[0] > 2)):
            pos = [o for o in out if o[4].get("copies") is not None and is_t(o[3])]
            neg = [o for o in out if o[4].get("copies") is not None and not is_t(o[3])]
            tp = sum(1 for o in pos if is_t((o[4]["copies"],)))
            fp = sum(1 for o in neg if is_t((o[4]["copies"],)))
            print(f"   {name}: sensitivity {tp}/{len(pos)} ({100 * tp / max(1, len(pos)):.1f} %), "
                  f"false calls {fp}/{len(neg)} ({100 * fp / max(1, len(neg)):.1f} %)")
        hy = [o for o in out if o[4].get("copies") is not None]
        tp = sum(1 for o in hy if o[3][1] > 0 and "3' end" in o[4].get("hybrid", ""))
        fp = sum(1 for o in hy if o[3][1] == 0 and "3' end" in o[4].get("hybrid", ""))
        npos = sum(1 for o in hy if o[3][1] > 0)
        print(f"   *68 hybrid: found {t68}/{n68} ({100 * t68 / max(1, n68):.1f} %), false {f68}/{len(h68) - n68}")
        print(f"   CYP2D7 3' end (*36-like): found {tp}/{npos} ({100 * tp / max(1, npos):.1f} %), "
              f"false {fp}/{len(hy) - npos}")
        pops = collections.defaultdict(list)
        for o in out:
            if o[4].get("copies") is not None:
                pops[o[1]].append(o[4]["copies"] == min(o[3][0], 5))
        worst = sorted(pops.items(), key=lambda x: sum(x[1]) / len(x[1]))[:3]
        print("   lowest populations:", ", ".join(f"{k} {sum(v)}/{len(v)}" for k, v in worst))
    if resource:
        print(f"peak memory {resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024:.0f} MB")


if __name__ == "__main__":
    main()
