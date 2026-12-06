#!/usr/bin/env python3
"""Benchmark of wes_mei (mobile-element insertions) against sequence-resolved insertions.

truth: insertions of at least 50 bp of a truth set, inside its benchmark regions and within --pad bp of a capture
    target. Each inserted sequence, its poly(A/T) ends trimmed, is named by the wes_mei classifier (Dfam consensus
    k-mers, share >= 0.5): Alu, L1, SVA, HERVK, or another insertion. Sources: a VCF with the inserted sequences
    (GIAB HG002 v5.0q), or a JSON of assembly insertions (asm_insertions.py).
score: a call matches a truth mobile-element insertion within --win bp (same group, or any group); a call matching
    another truth insertion is counted apart; the rest are false. Only calls inside the benchmark regions and within
    --pad bp of a target count. With --grid, the minimum read support and the minimum alt fraction are varied.

    mei_eval.py truth --vcf v5.0q.vcf.gz --bed benchmark.bed --targets targets.bed --out truth.json
    mei_eval.py truth --asm-json HG005_ins.json --bed callable.bed --targets targets.bed --out truth.json
    mei_eval.py score --calls calls.tsv --truth truth.json [--exons cds.bed] [--grid]
"""
import argparse
import bisect
import collections
import gzip
import importlib.util
import itertools
import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("wes_mei", os.path.join(HERE, "..", "tools", "wes_mei", "wes_mei.py"))
mei = importlib.util.module_from_spec(spec)
spec.loader.exec_module(mei)


def opener(p):
    return gzip.open(p, "rt") if p.endswith(".gz") else open(p)


def trim_tail(s):
    """the inserted sequence without its poly(A) or poly(T) ends (at least 6 of one base)"""
    s = s.upper()
    for b in "AT":
        while len(s) > 6 and s.endswith(b * 6):
            s = s.rstrip(b)
        while len(s) > 6 and s.startswith(b * 6):
            s = s.lstrip(b)
    return s


def name_insertion(seq, idx):
    g, share, _pa = mei.classify(trim_tail(seq), idx)
    return (g if g and share >= 0.5 else "other"), round(share, 3)


def in_bed(m, c, p):
    return mei.near(m, c, p)


def truth(a):
    idx = mei.load_consensus(a.consensus)
    bench = mei.merged(mei.load_bed(a.bed))
    tg = mei.merged(mei.load_bed(a.targets, a.pad))
    out = []
    if a.vcf:
        for line in opener(a.vcf):
            if line.startswith("#"):
                continue
            t = line.split("\t", 10)
            c = t[0][3:] if t[0].startswith("chr") else t[0]
            ref, alt, pos = t[3], t[4], int(t[1])
            if "," in alt or alt.startswith("<") or len(alt) - len(ref) < 50 or not alt.startswith(ref[0]):
                continue
            if not (in_bed(bench, c, pos) and in_bed(tg, c, pos)):
                continue
            seq = alt[len(ref):] if alt.startswith(ref) else alt[1:]
            g, share = name_insertion(seq, idx)
            gt = t[9].split(":")[0] if len(t) > 9 else ""
            out.append({"chrom": c, "pos": pos, "len": len(seq), "group": g, "share": share, "gt": gt})
    else:
        for x in json.load(open(a.asm_json))["insertions"]:
            c = x["chrom"][3:] if x["chrom"].startswith("chr") else x["chrom"]
            if not (in_bed(bench, c, x["pos"]) and in_bed(tg, c, x["pos"])):
                continue
            g, share = name_insertion(x["seq"], idx)
            out.append({"chrom": c, "pos": x["pos"], "len": len(x["seq"]), "group": g, "share": share,
                        "gt": "/".join(map(str, x["haps"]))})
    # one site per element: the two haplotypes' copies of one insertion can differ in length (or be listed apart)
    out.sort(key=lambda x: (x["chrom"], x["pos"]))
    sites = []
    for x in out:
        y = sites[-1] if sites else None
        if y and y["chrom"] == x["chrom"] and y["group"] == x["group"] and x["pos"] - y["pos"] <= 50:
            y["gt"] += "+" + x["gt"]
            continue
        sites.append(x)
    out = sites
    cnt = collections.Counter(x["group"] for x in out)
    json.dump({"source": a.vcf or a.asm_json, "pad": a.pad, "insertions": out, "counts": cnt}, open(a.out, "w"))
    print(f"{len(out)} insertions >= 50 bp within {a.pad} bp of a target in the benchmark regions: {dict(cnt)}")


def read_calls(path):
    out = []
    for line in opener(path):
        if line.startswith(("#", "chrom\t")):
            continue
        t = dict(zip(mei.TSV_COLS, line.rstrip("\n").split("\t")))
        for k in ("pos", "junctions", "element_reads", "mate_reads", "polya_reads", "support", "spanning", "discordant"):
            t[k] = int(t[k]) if t[k] else 0
        out.append(t)
    return out


def match(calls, tr, win):
    """per call: 'same', 'other group', 'other insertion' or 'false'; per truth MEI: found (same group) or not"""
    by = collections.defaultdict(list)
    for i, x in enumerate(tr):
        by[x["chrom"]].append((x["pos"], i))
    for c in by:
        by[c].sort()
    found, res = set(), []
    for x in calls:
        v = by.get(x["chrom"], [])
        j = bisect.bisect_left(v, (x["pos"] - win,))
        hits = []
        while j < len(v) and v[j][0] <= x["pos"] + win:
            hits.append(tr[v[j][1]] | {"i": v[j][1]})
            j += 1
        same = [h for h in hits if h["group"] == x["group"]]
        me = [h for h in hits if h["group"] != "other"]
        if same:
            res.append("same")
            found.update(h["i"] for h in same)
        elif me:
            res.append("other group")
            found.update(h["i"] for h in me)
        elif hits:
            res.append("other insertion")
        else:
            res.append("false")
    return res, found


def summarize(calls, tr, win, label):
    res, found = match(calls, tr, win)
    me = [i for i, x in enumerate(tr) if x["group"] != "other"]
    tp = res.count("same") + res.count("other group")
    fp = res.count("false")
    prec = tp / (tp + fp) if tp + fp else float("nan")
    s = {"label": label, "truth_mei": len(me), "found": len(set(me) & found), "true_calls": tp,
         "same_group": res.count("same"), "other_insertion": res.count("other insertion"), "false": fp,
         "precision": round(prec, 3)}
    return s, res, found


def score(a):
    T = json.load(open(a.truth))
    tr = T["insertions"]
    bench_pad = T["pad"]
    calls = read_calls(a.calls)
    if a.bed:
        bench = mei.merged(mei.load_bed(a.bed))
        tg = mei.merged(mei.load_bed(a.targets, bench_pad))
        calls = [x for x in calls if in_bed(bench, x["chrom"], x["pos"]) and in_bed(tg, x["chrom"], x["pos"])]
    print(f"truth: {dict(collections.Counter(x['group'] for x in tr))}; calls in scope: {len(calls)}")
    s, res, found = summarize(calls, tr, a.win, "as called")
    print(json.dumps(s))
    for x, r in zip(calls, res):
        if a.verbose or r == "false":
            print("  ", r, x["chrom"], x["pos"], x["group"], "junctions", x["junctions"], "support", x["support"],
                  "el", x["element_reads"], "mate", x["mate_reads"], "pA", x["polya_reads"], "span", x["spanning"], x["location"], x["genes"],
                  x["confidence"])
    for i, x in enumerate(tr):
        if x["group"] != "other" and i not in found:
            print("   missed", x["chrom"], x["pos"], x["group"], x["len"], x["gt"])
    if a.grid:
        print("grid: min support, min alt fraction -> found/truth, true, false, precision")
        for sup, af in itertools.product((2, 3, 4, 5, 6, 8), (0.0, 0.05, 0.1, 0.15, 0.2, 0.3)):
            sub = [x for x in calls if x["support"] >= sup and float(x["alt_fraction"] or 0) >= af]
            s, _r, _f = summarize(sub, tr, a.win, f"support>={sup} af>={af}")
            print(f"  {sup:2d} {af:4.2f} {s['found']}/{s['truth_mei']} true {s['true_calls']} false {s['false']} "
                  f"precision {s['precision']}")


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    t = sub.add_parser("truth")
    t.add_argument("--vcf")
    t.add_argument("--asm-json")
    t.add_argument("--bed", required=True)
    t.add_argument("--targets", required=True)
    t.add_argument("--consensus", default=os.path.join(HERE, "..", "tools", "wes_mei", "data", "mei_consensus.fa"))
    t.add_argument("--pad", type=int, default=150)
    t.add_argument("--out", required=True)
    s = sub.add_parser("score")
    s.add_argument("--calls", required=True)
    s.add_argument("--truth", required=True)
    s.add_argument("--bed")
    s.add_argument("--targets")
    s.add_argument("--win", type=int, default=50)
    s.add_argument("--grid", action="store_true")
    s.add_argument("--verbose", action="store_true")
    a = ap.parse_args(argv)
    {"truth": truth, "score": score}[a.cmd](a)


if __name__ == "__main__":
    main()
