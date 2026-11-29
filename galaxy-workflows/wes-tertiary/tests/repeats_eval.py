#!/usr/bin/env python3
"""Evaluate repeat sizing from exomes (ExpansionHunter with the STRchive catalogue) against the same people's genomes.

Panel: the 1000 Genomes people of tests/haplogroup_panel_1kg.tsv; tests/repeats_fetch.sh fetched the reads of the
STRchive loci (+-1.5 kb) from each GRCh38 exome CRAM and 30x genome CRAM. ExpansionHunter 5 runs on both with the
STRchive hg38 catalogue; the genome call is the truth (ExpansionHunter's validated setting).
Per locus, on the tuning half (even panel positions) and reported on the held-out half (odd):
* assessable from an exome: exome call rate >= --min-call-rate and both alleles within one repeat unit of the genome
  call in >= --min-concordance of the samples called in both;
* interpretable with STRchive's ranges: at most --max-above-normal of the genome alleles of these (healthy)
  people above STRchive's NormalMax (otherwise the catalogue counts and the ranges disagree at that locus, e.g. a
  region wider than the tract the ranges refer to).

    repeats_eval.py --eh ExpansionHunter --catalog STRchive.hg38.expansionhunter.json --ranges STRchive.hg38.stranger.json
        --reference GRCh38_full_analysis_set_plus_decoy_hla.fa --panel panel.tsv --bams DIR --out DIR
"""
import argparse
import collections
import concurrent.futures
import json
import os
import statistics
import subprocess
import time


def run_eh(eh, bam, ref, cat, prefix):
    if not os.path.exists(prefix + ".json"):
        t0 = time.time()
        subprocess.run([eh, "--reads", bam, "--reference", ref, "--variant-catalog", cat, "--output-prefix", prefix,
                        "--threads", "2"], capture_output=True, check=False)
        open(prefix + ".time", "w").write(f"{time.time() - t0:.2f}\n")
    if not os.path.exists(prefix + ".json"):
        return {}
    d = json.load(open(prefix + ".json"))
    out = {}
    for loc, v in d.get("LocusResults", {}).items():
        for vid, var in v.get("Variants", {}).items():
            g = var.get("Genotype")
            if g:
                out[vid] = sorted(int(x) for x in g.split("/"))
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    for k in ("eh", "catalog", "ranges", "reference", "panel", "bams", "out"):
        ap.add_argument("--" + k, required=True)
    ap.add_argument("--min-call-rate", type=float, default=0.8)
    ap.add_argument("--min-concordance", type=float, default=0.9)
    ap.add_argument("--max-above-normal", type=float, default=0.02)
    ap.add_argument("--workers", type=int, default=16)
    a = ap.parse_args(argv)
    os.makedirs(a.out, exist_ok=True)
    ranges = {x["LocusId"]: x for x in json.load(open(a.ranges))}
    vids = {}
    for x in json.load(open(a.catalog)):
        ids = x.get("VariantId") or [x["LocusId"]]
        for v in (ids if isinstance(ids, list) else [ids]):
            vids[v] = x["LocusId"]
    panel = [l.split("\t")[0] for l in open(a.panel) if l.strip()]
    jobs = [(s, k) for s in panel for k in ("ex", "wgs") if os.path.exists(os.path.join(a.bams, f"{s}.{k}.bam.bai"))]
    calls = collections.defaultdict(dict)
    with concurrent.futures.ThreadPoolExecutor(a.workers) as ex:
        futs = {ex.submit(run_eh, a.eh, os.path.join(a.bams, f"{s}.{k}.bam"), a.reference, a.catalog,
                          os.path.join(a.out, f"{s}.{k}")): (s, k) for s, k in jobs}
        for f in concurrent.futures.as_completed(futs):
            s, k = futs[f]
            calls[k][s] = f.result()
    both = [s for s in panel if s in calls["ex"] and s in calls["wgs"]]
    secs = [float(open(os.path.join(a.out, f"{s}.ex.time")).read()) for s in both
            if os.path.exists(os.path.join(a.out, f"{s}.ex.time"))]
    print(f"{len(both)} people with exome and genome slices; ExpansionHunter on an exome slice: median "
          f"{statistics.median(secs):.1f} s" if secs else "")
    half = {"tuning": [s for i, s in enumerate(both) if i % 2 == 0], "held-out": [s for i, s in enumerate(both) if i % 2 == 1]}

    def stats(vid, people):
        n = len(people)
        g = [calls["wgs"][s].get(vid) for s in people]
        e = [calls["ex"][s].get(vid) for s in people]
        called = [(x, y) for x, y in zip(e, g) if x and y]
        conc = sum(1 for x, y in called if all(abs(p - q) <= 1 for p, q in zip(x, y)))
        exact = sum(1 for x, y in called if x == y)
        locus = vids.get(vid, vid)
        nmax = (ranges.get(locus) or {}).get("NormalMax")
        alle = [v for x in g if x for v in x]
        above = sum(1 for v in alle if nmax is not None and v > nmax) / len(alle) if alle and nmax is not None else None
        return {"exome_call_rate": sum(1 for x in e if x) / n, "genome_call_rate": sum(1 for x in g if x) / n,
                "within1": conc / len(called) if called else None, "exact": exact / len(called) if called else None,
                "n_both": len(called), "above_normal": above, "normal_max": nmax,
                "pathologic_min": (ranges.get(locus) or {}).get("PathologicMin")}

    sel = {}
    for vid in sorted(vids):
        t = stats(vid, half["tuning"])
        ok = t["exome_call_rate"] >= a.min_call_rate and t["within1"] is not None and t["within1"] >= a.min_concordance \
            and t["n_both"] >= 10
        interp = ok and t["above_normal"] is not None and t["above_normal"] <= a.max_above_normal
        sel[vid] = (ok, interp, t)
    print(f"== chosen on the tuning half: {sum(v[0] for v in sel.values())} of {len(sel)} repeats assessable from "
          f"these exomes, {sum(v[1] for v in sel.values())} of them interpretable with STRchive's ranges")
    print("repeat                         | tuning: exome calls, within 1 unit | held-out: exome calls, within 1, exact"
          " | genome alleles above normal | status")
    rows = []
    for vid, (ok, interp, t) in sorted(sel.items(), key=lambda x: (not x[1][0], x[0])):
        h = stats(vid, half["held-out"])
        status = "interpretable" if interp else ("sizes only (ranges disagree)" if ok else "not assessable")
        rows.append({"variant": vid, "locus": vids[vid], "status": status, "tuning": t, "held_out": h})
        if ok or t["exome_call_rate"] > 0.3:
            f = lambda x: "-" if x is None else f"{100 * x:.0f}%"
            print(f"{vid:30s} | {f(t['exome_call_rate'])}, {f(t['within1'])} | {f(h['exome_call_rate'])}, "
                  f"{f(h['within1'])}, {f(h['exact'])} (n={h['n_both']}) | {f(h['above_normal'])} | {status}")
    for part in ("held-out",):
        oks = [r for r in rows if r["status"] != "not assessable"]
        pooled = [r["held_out"] for r in oks if r["held_out"]["within1"] is not None]
        n = sum(x["n_both"] for x in pooled)
        w = sum(x["within1"] * x["n_both"] for x in pooled)
        print(f"{part}: {len(oks)} assessable repeats; {w:.0f}/{n} calls ({100 * w / max(1, n):.1f} %) within one unit "
              "of the genome")
    json.dump(rows, open(os.path.join(a.out, "repeats_eval.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
