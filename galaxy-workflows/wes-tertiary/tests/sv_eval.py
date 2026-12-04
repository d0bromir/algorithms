#!/usr/bin/env python3
"""Structural-variant calls of an exome against truth near the capture targets (wes_sv validation).

Truth: GIAB HG002 v5.0q stvar (GRCh38; VCF + benchmark BED; tuning) or sv_truth.py JSON from a phased assembly
(held out). Scored region: the capture targets +- PAD bp inside the truth's callable region. A truth SV of at least
50 bp counts when a breakpoint lies in the scored region ("breakpoint near an exon": what split and discordant reads
can see); deletions whose breakpoints are both outside it but that cover a target are reported apart ("deletion over
whole targets": the depth caller's job). A call counts when a breakpoint lies in the scored region.
Match (call to truth): deletion to deletion; insertion or duplication to insertion or duplication; inversion and
translocation breakpoints to a truth SV of any kind with a breakpoint within DIST bp. Positions within DIST bp, sizes
within a factor 2 when both are known; truth down to 30 bp is matched so a 50-bp call of a 45-bp truth deletion is
not a false call.

    sv_eval.py --calls calls.vcf.gz --truth-vcf t.vcf.gz --truth-bed t.bed --targets idt.bed [--json out.json]
    sv_eval.py --calls calls.tsv --truth-json truth.json --targets idt.bed
"""
import argparse
import bisect
import collections
import json
import sys

import pysam

PAD = 150
DIST = 500
BINS = ((50, 100), (100, 300), (300, 1000), (1000, 10000), (10000, None))


def chrom_name(c):
    return c[3:] if c.startswith("chr") else c


def merge(iv):
    iv = sorted(iv)
    out = []
    for s, e in iv:
        if out and s <= out[-1][1]:
            out[-1][1] = max(out[-1][1], e)
        else:
            out.append([s, e])
    return out


def load_bed(path, pad=0):
    by = collections.defaultdict(list)
    for line in open(path):
        if line.startswith(("#", "track", "browser")) or not line.strip():
            continue
        t = line.split("\t")
        by[chrom_name(t[0])].append((max(0, int(t[1]) - pad), int(t[2]) + pad))
    return {c: merge(v) for c, v in by.items()}


def intersect(a, b):
    out = {}
    for c in set(a) & set(b):
        x, y, i, j, r = a[c], b[c], 0, 0, []
        while i < len(x) and j < len(y):
            s, e = max(x[i][0], y[j][0]), min(x[i][1], y[j][1])
            if s < e:
                r.append([s, e])
            if x[i][1] < y[j][1]:
                i += 1
            else:
                j += 1
        if r:
            out[c] = r
    return out


def inside(reg, c, p):
    iv = reg.get(c)
    if not iv:
        return False
    i = bisect.bisect_right(iv, [p, float("inf")]) - 1
    return i >= 0 and iv[i][0] <= p < iv[i][1]


def covers(reg, c, s, e):
    iv = reg.get(c, [])
    i = max(0, bisect.bisect_right(iv, [s, float("inf")]) - 1)
    while i < len(iv) and iv[i][0] < e:
        if iv[i][1] > s and iv[i][0] >= s and iv[i][1] <= e:
            return True
        i += 1
    return False


def kind(t):
    return {"DEL": "DEL", "INS": "INS", "DUP": "INS", "INV": "BP", "BND": "BP", "CNV": "DEL"}.get(t, "BP")


def truth_from_vcf(vcf, bed):
    out = []
    with pysam.VariantFile(vcf) as f:
        for r in f:
            gt = [a for a in (r.samples[0]["GT"] or ()) if a]
            if not gt:
                continue
            for ai in set(gt):
                alt = r.alts[ai - 1]
                if alt.startswith("<") or "[" in alt or "]" in alt:
                    continue
                d = len(alt) - len(r.ref)
                if abs(d) < 30:
                    continue
                c = chrom_name(r.chrom)
                if d < 0:
                    out.append({"chrom": c, "pos": r.pos, "end": r.pos - d, "type": "DEL", "len": -d,
                                "gt": len([a for a in gt if a == ai])})
                else:
                    out.append({"chrom": c, "pos": r.pos, "end": r.pos, "type": "INS", "len": d,
                                "gt": len([a for a in gt if a == ai])})
    return out, load_bed(bed)


def truth_from_json(path):
    j = json.load(open(path))
    ev = []
    for e in j["events"]:
        m = e.get("mate")
        ev.append(dict(e, gt=len(e["haps"]), mate=(m.rsplit(":", 1)[0], int(m.rsplit(":", 1)[1])) if m else None))
    return ev, {c: [list(x) for x in v] for c, v in j["callable"].items()}


def calls_from_vcf(path, sample=0):
    """records -> dicts with chrom, pos, end, type, len, filter, qual, fmt/info values used by filters"""
    out = []
    with pysam.VariantFile(path) as f:
        for r in f:
            info = dict(r.info.items())
            t = info.get("SVTYPE") or "BND"
            c = chrom_name(r.chrom)
            end = info.get("END") or r.pos
            ln = info.get("SVLEN")
            if isinstance(ln, (tuple, list)):
                ln = ln[0]
            if t == "INS" and not ln:
                ln = info.get("INSLEN") or (len(r.alts[0]) - len(r.ref) if r.alts and not r.alts[0].startswith("<") else None)
            if ln is None and t in ("DEL", "DUP", "INV"):
                ln = end - r.pos
            ln = abs(ln) if ln else None
            s = r.samples[sample] if len(r.samples) else {}
            fmt = {k: s.get(k) for k in s.keys() if k != "GT"}
            mate = None
            if t == "BND" and r.alts:
                import re
                m = re.search(r"[\[\]]([^:\[\]]+):(\d+)[\[\]]", r.alts[0])
                if m:
                    mate = (chrom_name(m.group(1)), int(m.group(2)))
                elif info.get("CHR2"):
                    mate = (chrom_name(info["CHR2"]), info.get("POS2") or end)
            elif info.get("CHR2") and chrom_name(info["CHR2"]) != c:
                mate = (chrom_name(info["CHR2"]), info.get("POS2") or end)
            out.append({"chrom": c, "pos": r.pos, "end": end, "type": t, "len": ln, "id": r.id,
                        "filter": ";".join(r.filter.keys()) or "PASS", "qual": r.qual,
                        "gt": s.get("GT"), "fmt": fmt, "info": {k: info.get(k) for k in info.keys()},
                        "mate": mate})
    return out


def breakpoints(x):
    bps = [(x["chrom"], x["pos"])]
    if x.get("mate"):
        bps.append(x["mate"])
    elif x["type"] in ("DEL", "DUP", "INV", "CNV"):
        bps.append((x["chrom"], x["end"]))
    return bps


def size_class(n):
    for lo, hi in BINS:
        if n is not None and n >= lo and (hi is None or n < hi):
            return f"{lo}-{hi - 1}" if hi else f">={lo}"
    return "unknown"


def match(call, truth_idx):
    best = None
    for c, p in breakpoints(call):
        for t in truth_idx.get(c, ()):
            for tc, tp in breakpoints(t):
                if tc != c or abs(tp - p) > DIST:
                    continue
                kc, kt = kind(call["type"]), kind(t["type"])
                if kc != "BP" and kc != kt:
                    continue
                if kc != "BP" and call["len"] and t["len"] and \
                        not (0.5 <= call["len"] / t["len"] <= 2.0):
                    continue
                d = abs(tp - p)
                if best is None or d < best[0]:
                    best = (d, t)
    return best[1] if best else None


def score(calls, truth, callable_, targets, keep=lambda c: True, quiet=False):
    region = intersect({c: [list(x) for x in v] for c, v in targets.items()}, callable_)
    raw = {c: [[s, e] for s, e in v] for c, v in targets.items()}
    truth_idx = collections.defaultdict(list)
    for t in truth:
        truth_idx[t["chrom"]].append(t)
    near, spanning = [], []
    for t in truth:
        if t["len"] is not None and t["len"] < 50:
            continue
        if any(inside(region, c, p) for c, p in breakpoints(t)):
            near.append(t)
        elif t["type"] == "DEL" and all(inside(callable_, t["chrom"], p) for p in (t["pos"], t["end"])) and \
                covers(raw, t["chrom"], t["pos"], t["end"]):
            spanning.append(t)
    found = set()
    tp = fp = 0
    fps, tps = [], []
    for c in calls:
        if not keep(c) or (c["len"] is not None and c["len"] < 50 and c["type"] in ("DEL", "INS", "DUP")):
            continue
        if not any(inside(region, ch, p) for ch, p in breakpoints(c)):
            continue
        m = match(c, truth_idx)
        if m is None:
            fp += 1
            fps.append(c)
        else:
            tp += 1
            tps.append(c)
            found.add(id(m))
    for c in calls:                                  # recall counts any kept call, inside the region or not
        if keep(c):
            m = match(c, truth_idx)
            if m is not None:
                found.add(id(m))
    rec = collections.Counter()
    for t in near:
        k = (kind(t["type"]), size_class(t["len"]))
        rec[k + ("n",)] += 1
        rec[k + ("found",)] += id(t) in found
    span = (sum(id(t) in found for t in spanning), len(spanning))
    out = {"tp": tp, "fp": fp, "precision": tp / max(1, tp + fp),
           "recall": sum(id(t) in found for t in near) / max(1, len(near)),
           "found": sum(id(t) in found for t in near), "truth": len(near), "spanning": span,
           "region_mb": sum(e - s for v in region.values() for s, e in v) / 1e6,
           "by": {f"{k[0]} {k[1]}": [rec[k[:2] + ("found",)], rec[k[:2] + ("n",)]]
                  for k in sorted({x[:2] for x in rec})}}
    out["fps"] = fps
    out["tps"] = tps
    return out


PARENTS = {"HG002": ("HG003", "HG004"), "HG005": ("HG006", "HG007")}
KIT_POOL = ("HG001", "HG002", "HG003", "HG004", "HG005", "HG006", "HG007", "NA12891", "NA12892")
GRID_SUPPORT = (2, 4, 6, 8, 10, 15)
GRID_QUAL = (0, 50, 100, 200, 400)
MIN_PRECISION = 0.80


def load_tool(path):
    import importlib.util
    spec = importlib.util.spec_from_file_location("wes_sv", path)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def tune(argv):
    """tune --tool wes_sv.py --dir ~/sv --targets idt.bed --exons cds.bed --repeats tr.bed.gz:
    settings chosen on HG002 (GIAB v5.0q) by a rule fixed before scoring: precision >= MIN_PRECISION near the
    targets, then the most truth SVs found, then the fewest false calls; HG005 (assembly truth) held out."""
    import os
    import resource
    import time
    ap = argparse.ArgumentParser()
    for k in ("tool", "dir", "targets", "exons", "repeats"):
        ap.add_argument("--" + k, required=True)
    a = ap.parse_args(argv)
    T = load_tool(a.tool)
    D = os.path.expanduser(a.dir)
    targets = load_bed(a.targets, PAD)
    tool_targets = T.load_bed(a.targets, T.PAD)
    exons = T.load_exons(a.exons)
    repeats = T.load_bed(a.repeats)
    gnomad = T.load_gnomad()
    tr_tool = T.load_bed(T.REPEATS)
    sd_tool = T.load_bed(T.SEGDUPS)
    samples = {}
    for s in ("HG002", "HG005"):
        if s == "HG002":
            truth, cal = truth_from_vcf(f"{D}/HG002_GRCh38_v5.0q_stvar.vcf.gz", f"{D}/HG002_GRCh38_v5.0q_stvar.benchmark.bed")
        else:
            truth, cal = truth_from_json(f"{D}/truth_HG005_asm.json")
        calls = T.read_vcf(f"{D}/calls/{s}.manta.vcf.gz")
        cov = intersect(targets, load_bed(f"{D}/cov_{s}.bed"))
        kit_ids = [k for k in KIT_POOL if k != s and k not in PARENTS[s]]
        kit_path = f"{D}/kit_{s}.tsv"
        T.build_reference(kit_path, [f"{D}/calls/{k}.manta.vcf.gz" for k in kit_ids])
        kit, kit_n = T.load_kit(kit_path)
        samples[s] = dict(truth=truth, cal=cal, calls=calls, cov=cov, kit=kit, kit_n=kit_n, kit_ids=kit_ids)

    def run(s, sup, q):
        t0 = time.time()
        rows, retro = T.analyse(samples[s]["calls"], tool_targets, exons, gnomad, tr_tool, sd_tool,
                                samples[s]["kit"], samples[s]["kit_n"], min_support=sup, min_qual=q)
        return [dict(r, filter="PASS" if r["kept"] else "x") for r in rows], retro, time.time() - t0

    def in_tr(x):
        return any(inside(repeats, c, p) for c, p in breakpoints(x))

    def sc(s, calls, region=None, strat=None, conf=None):
        x = samples[s]
        truth = x["truth"] if strat is None else [t for t in x["truth"] if in_tr(t) == strat]
        keep = (lambda c: c["filter"] == "PASS" and (strat is None or in_tr(c) == strat)
                and (conf is None or c["confidence"] == conf))
        return score(calls, truth, x["cal"], region or targets, keep)

    print("grid on HG002: min support, min Manta quality, found/truth near targets, TP, FP, precision")
    best = None
    for sup in GRID_SUPPORT:
        for q in GRID_QUAL:
            calls, _r, _t = run("HG002", sup, q)
            r = sc("HG002", calls)
            key = (r["precision"] >= MIN_PRECISION, r["found"], -r["fp"])
            print(f"  {sup:3d} {q:4d}  {r['found']}/{r['truth']}  TP {r['tp']} FP {r['fp']}  {r['precision']:.3f}")
            if best is None or key > best[0]:
                best = (key, sup, q)
    _k, SUP, Q = best
    print(f"chosen: min support {SUP}, min quality {Q}")
    for s in ("HG002", "HG005"):
        x = samples[s]
        calls, retro, secs = run(s, SUP, Q)
        print(f"\n{s} ({'tuning' if s == 'HG002' else 'held out'}; kit {', '.join(x['kit_ids'])})")
        raw = [dict(c, confidence="high") for c in x["calls"]]
        r0 = sc(s, raw)
        print(f"  Manta PASS alone: found {r0['found']}/{r0['truth']}, TP {r0['tp']} FP {r0['fp']} "
              f"(precision {r0['precision']:.3f})")
        for name, region, strat, conf in (("near targets", None, None, None),
                                          ("near targets, high confidence", None, None, "high"),
                                          ("near targets, >= 20 reads", x["cov"], None, None),
                                          ("outside tandem repeats", None, False, None),
                                          ("in tandem repeats", None, True, None)):
            r = sc(s, calls, region, strat, conf)
            print(f"  {name:30s} found {r['found']}/{r['truth']} ({r['recall']:.3f}); TP {r['tp']} FP {r['fp']} "
                  f"(precision {r['precision']:.3f}); deletions over whole targets {r['spanning'][0]}/{r['spanning'][1]}")
            if name == "near targets":
                for k, (f, n) in r["by"].items():
                    print(f"      {k:16s} {f}/{n}")
                print("      false calls:", dict(collections.Counter((c["type"], c["confidence"]) for c in r["fps"])))
                print("      true calls:", dict(collections.Counter((c["type"], c["confidence"]) for c in r["tps"])))
                cod = [c for c in r["tps"] + r["fps"] if c["effect"] in T.CODING]
                print(f"      calls touching coding exons: {sum(1 for c in r['tps'] if c in cod)}/{len(cod)} true")
                cats = collections.defaultdict(lambda: [0, 0])
                for c in r["tps"]:
                    cats[T.category(c)][0] += 1
                for c in r["fps"]:
                    cats[T.category(c)][1] += 1
                print("      by report category (true, false):", dict(cats))
                for c in r["tps"] + r["fps"]:
                    if T.category(c) == "of interest":
                        print("        ", "TRUE " if c in r["tps"] else "FALSE", T.describe(c), ",".join(c["genes"]))
        print(f"  retrocopies: {sorted(retro)}; filtering time {secs:.2f} s")
    print("max RSS", resource.getrusage(resource.RUSAGE_SELF).ru_maxrss // 1024, "MB")


def main(argv=None):
    if (argv or sys.argv[1:])[:1] == ["tune"]:
        return tune((argv or sys.argv[1:])[1:])
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--calls", required=True)
    ap.add_argument("--truth-vcf")
    ap.add_argument("--truth-bed")
    ap.add_argument("--truth-json")
    ap.add_argument("--targets", required=True)
    ap.add_argument("--pass-only", action="store_true")
    a = ap.parse_args(argv)
    if a.truth_json:
        truth, callable_ = truth_from_json(a.truth_json)
    else:
        truth, callable_ = truth_from_vcf(a.truth_vcf, a.truth_bed)
    targets = load_bed(a.targets, PAD)
    calls = calls_from_vcf(a.calls)
    keep = (lambda c: c["filter"] == "PASS") if a.pass_only else (lambda c: True)
    r = score(calls, truth, callable_, targets, keep)
    print(f"region {r['region_mb']:.1f} Mb; truth near targets {r['truth']}; found {r['found']} "
          f"(recall {r['recall']:.3f}); calls TP {r['tp']} FP {r['fp']} (precision {r['precision']:.3f}); "
          f"deletions over whole targets found {r['spanning'][0]}/{r['spanning'][1]}")
    for k, (f, n) in r["by"].items():
        print(f"  {k:16s} {f}/{n}")
    cnt = collections.Counter((c["type"], c["filter"]) for c in r["fps"])
    print("false calls by type/filter:", dict(cnt.most_common(12)))


if __name__ == "__main__":
    main()
