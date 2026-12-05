#!/usr/bin/env python3
"""Small (1-2 target) CNVs of wes_cnv: simulated events in real exomes and, for HG002, GIAB truth deletions.

simulate: one sample's per-target depth (mosdepth regions BED) gets N events at random runs of 1 or 2 usable
targets (autosomal, outside segmental duplications, panel median depth >= 30, at least 20 targets apart): a
heterozygous deletion (reads thinned binomially to one half), a homozygous deletion (to 2 %) or a duplication (half
the reads again, Poisson). wes_cnv is run on the unchanged and on the changed sample against the same panel. An
event is found when a call of its type overlaps one of its targets; a call of the changed sample that overlaps no
event and was not made on the unchanged sample is an extra (false) call.

truth: calls of a sample against GIAB deletions (v5.0q VCF and benchmark BED) that remove >= 50 % of at least one
target inside the benchmark regions (or, with --truth-json, assembly deletions inside the region callable on both
haplotypes); precision of the calls by number of targets.

    cnv_small_eval.py simulate --depth-dir D --sample HG002 --panel HG001 HG005 ... --reference ref.fa
        --segdups segdups.bed.gz [--tool wes_cnv.py] [--events 200] [--seed 1] [-- extra wes_cnv args]
    cnv_small_eval.py truth --depth-dir D --sample HG002 --panel ... --truth-vcf v5.vcf.gz --truth-bed bench.bed
"""
import argparse
import bisect
import collections
import gzip
import importlib.util
import json
import os
import random
import sys
import tempfile
import time

HERE = os.path.dirname(os.path.abspath(__file__))
READ_LEN = 150.0


def load_tool(path):
    spec = importlib.util.spec_from_file_location("wes_cnv_eval", path)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def opener(p):
    with open(p, "rb") as f:
        gz = f.read(2) == b"\x1f\x8b"
    return gzip.open(p, "rt") if gz else open(p)


def norm(c):
    return c[3:] if c.startswith("chr") else c


def read_bed_rows(path):
    rows = []
    with opener(path) as f:
        for line in f:
            if line.startswith(("#", "track")) or not line.strip():
                continue
            t = line.rstrip("\n").split("\t")
            rows.append([norm(t[0]), int(t[1]), int(t[2]), float(t[-1])])
    return rows


def intervals(path):
    by = collections.defaultdict(list)
    with opener(path) as f:
        for line in f:
            if line.startswith(("#", "track")) or not line.strip():
                continue
            t = line.split("\t")
            by[norm(t[0])].append((int(t[1]), int(t[2])))
    out = {}
    for c, v in by.items():
        v.sort()
        m = []
        for s, e in v:
            if m and s <= m[-1][1]:
                m[-1][1] = max(m[-1][1], e)
            else:
                m.append([s, e])
        out[c] = m
    return out


def overlap_frac(iv, c, s, e):
    v = iv.get(c, [])
    i = max(0, bisect.bisect_right(v, [s, float("inf")]) - 1)
    cov = 0
    while i < len(v) and v[i][0] < e:
        cov += max(0, min(e, v[i][1]) - max(s, v[i][0]))
        i += 1
    return cov / max(1, e - s)


def write_bed(rows, path):
    with open(path, "w") as f:
        for c, s, e, d in rows:
            f.write(f"{c}\t{s}\t{e}\t{d:.2f}\n")


def run_caller(tool, sample_bed, panel_beds, extra, name="S"):
    with tempfile.TemporaryDirectory() as tmp:
        out = os.path.join(tmp, "calls.tsv")
        t0 = time.time()
        tool.main(["--sample", sample_bed, "--sample-name", name, "--panel", *panel_beds, "--calls", out, *extra])
        sec = time.time() - t0
        calls = []
        cols = None
        for line in open(out):
            if line.startswith("##"):
                continue
            if line.startswith("#"):
                cols = line[1:].rstrip("\n").split("\t")
                continue
            calls.append(dict(zip(cols, line.rstrip("\n").split("\t"))))
    for c in calls:
        c["start"], c["end"], c["targets"] = int(c["start"]), int(c["end"]), int(c["targets"])
    return calls, sec


def hits(call, chrom, s, e):
    return call["chrom"] == chrom and call["start"] < e and call["end"] > s


def simulate(a, extra):
    tool = load_tool(a.tool)
    rng = random.Random(a.seed)
    D = a.depth_dir
    sample = read_bed_rows(os.path.join(D, a.sample + ".bed"))
    panel_beds = [os.path.join(D, p + ".bed") for p in a.panel]
    panel = [read_bed_rows(p) for p in panel_beds]
    sd = intervals(a.segdups) if a.segdups else {}
    T = len(sample)
    pmed = [sorted(r[3] for r in p)[len(p) // 2] for p in panel]
    med = [sorted(p[i][3] / pm for p, pm in zip(panel, pmed))[len(panel) // 2] for i in range(T)]
    smed = sorted(r[3] for r in sample)[T // 2]
    ok = [sample[i][0] in [str(x) for x in range(1, 23)] and med[i] * smed >= 30
          and overlap_frac(sd, sample[i][0], sample[i][1], sample[i][2]) < 0.5 for i in range(T)]
    kinds = ["het", "hom", "dup"]
    events, used = [], set()
    tries = 0
    while len(events) < a.events and tries < 100000:
        tries += 1
        n = rng.choice((1, 2))
        i = rng.randrange(T - n)
        idx = list(range(i, i + n))
        if not all(ok[j] for j in idx) or sample[idx[-1]][0] != sample[i][0]:
            continue
        if any(j in used for j in range(i - 20, i + n + 20)):
            continue
        if n == 2 and sample[i + 1][1] - sample[i][2] > 20000:  # two targets of one event lie close together
            continue
        used.update(idx)
        events.append({"kind": kinds[len(events) % 3], "targets": n, "idx": idx})
    mod = [list(r) for r in sample]
    np_ = None
    for ev in events:
        for j in ev["idx"]:
            c, s, e, d = mod[j]
            reads = max(0, int(round(d * (e - s) / READ_LEN)))
            if ev["kind"] == "het":
                r2 = sum(rng.random() < 0.5 for _ in range(reads))
            elif ev["kind"] == "hom":
                r2 = sum(rng.random() < 0.02 for _ in range(reads))
            else:
                import numpy as np
                np_ = np_ or np.random.default_rng(a.seed)
                r2 = reads + int(np_.poisson(reads * 0.5))
            mod[j][3] = r2 * READ_LEN / (e - s)
    with tempfile.TemporaryDirectory() as tmp:
        sb, mb = os.path.join(tmp, "orig.bed"), os.path.join(tmp, "mod.bed")
        write_bed(sample, sb)
        write_bed(mod, mb)
        base, t_base = run_caller(tool, sb, panel_beds, extra)
        calls, t_mod = run_caller(tool, mb, panel_beds, extra)
    res = collections.defaultdict(lambda: [0, 0])
    res_high = collections.defaultdict(int)
    found_calls = set()
    for ev in events:
        c = sample[ev["idx"][0]][0]
        s, e = sample[ev["idx"][0]][1], sample[ev["idx"][-1]][2]
        want = "DUP" if ev["kind"] == "dup" else "DEL"
        m = [k for k, x in enumerate(calls) if x["type"] == want and hits(x, c, s, e)]
        key = (ev["kind"], ev["targets"])
        res[key][1] += 1
        if m:
            res[key][0] += 1
            found_calls.update(m)
            res_high[key] += any(calls[k]["confidence"] == "high" for k in m)
    ev_iv = [(sample[ev["idx"][0]][0], sample[ev["idx"][0]][1], sample[ev["idx"][-1]][2]) for ev in events]
    extra_calls = [x for k, x in enumerate(calls) if k not in found_calls
                   and not any(hits(x, *iv) for iv in ev_iv)
                   and not any(y["type"] == x["type"] and hits(y, x["chrom"], x["start"], x["end"]) for y in base)]
    out = {"sample": a.sample, "seed": a.seed, "events": len(events),
           "found": {f"{k[0]} {k[1]}": v for k, v in sorted(res.items())},
           "found_high": {f"{k[0]} {k[1]}": res_high[k] for k in sorted(res)},
           "extra_calls": len(extra_calls),
           "extra_high": sum(1 for x in extra_calls if x["confidence"] == "high"),
           "extra": [f"{x['chrom']}:{x['start']}-{x['end']} {x['type']} {x['targets']}t {x['log10_bf']}" for x in extra_calls][:10],
           "baseline_calls": len(base),
           "baseline_small": sum(1 for x in base if x["targets"] <= 2),
           "seconds": round(t_mod, 1)}
    print(json.dumps(out))
    return out


def read_truth_vcf(path):
    dels = []
    with opener(path) as f:
        for line in f:
            if line.startswith("#"):
                continue
            t = line.split("\t", 10)
            ref, alt = t[3], t[4]
            if "," in alt or alt.startswith("<"):
                continue
            if len(ref) - len(alt) < 50:
                continue
            gt = t[9].split(":")[0] if len(t) > 9 else "."
            dels.append((norm(t[0]), int(t[1]), int(t[1]) + len(ref) - 1, gt))
    return dels


def truth(a, extra):
    tool = load_tool(a.tool)
    D = a.depth_dir
    sample = read_bed_rows(os.path.join(D, a.sample + ".bed"))
    if a.truth_json:  # assembly truth (sv_truth.py): events with haplotypes, callable region of both haplotypes
        with open(a.truth_json) as f:
            tj = json.load(f)
        bench = {}
        for c, v in tj["callable"].items():
            m = []
            for s, e in sorted(v):
                if m and s <= m[-1][1]:
                    m[-1][1] = max(m[-1][1], e)
                else:
                    m.append([s, e])
            bench[norm(c)] = m
        dels = [(norm(x["chrom"]), x["pos"], x["end"], "1/1" if len(x.get("haps") or []) == 2 else "0/1")
                for x in tj["events"] if x["type"] == "DEL" and (x["len"] or 0) >= 50]
    else:
        bench = intervals(a.truth_bed)
        dels = read_truth_vcf(a.truth_vcf)
    by = collections.defaultdict(list)
    for d in dels:
        by[d[0]].append(d)
    tdel = []  # truth deletions touching targets: (chrom, start, end, gt, n targets)
    for c, v in by.items():
        v.sort()
        rows = [r for r in sample if r[0] == c]
        st = [r[1] for r in rows]
        for _c, s, e, gt in v:
            if overlap_frac(bench, c, s, e) < 0.99:
                continue
            i = max(0, bisect.bisect_left(st, s) - 1)
            n = 0
            while i < len(rows) and rows[i][1] < e:
                r = rows[i]
                ov = max(0, min(e, r[2]) - max(s, r[1]))
                if ov >= 0.5 * (r[2] - r[1]):
                    n += 1
                i += 1
            if n:
                tdel.append((c, s, e, gt, n))
    calls, sec = run_caller(tool, os.path.join(D, a.sample + ".bed"), [os.path.join(D, p + ".bed") for p in a.panel],
                            extra, a.sample)
    by_n = collections.defaultdict(lambda: [0, 0])
    for c, s, e, gt, n in tdel:
        k = "1-2" if n <= 2 else ("3-5" if n <= 5 else ">=6")
        by_n[k][1] += 1
        if any(x["type"] == "DEL" and hits(x, c, s, e) for x in calls):
            by_n[k][0] += 1
    prec = collections.defaultdict(lambda: [0, 0])
    for x in calls:
        if x["type"] != "DEL" or overlap_frac(bench, x["chrom"], x["start"], x["end"]) < 0.5:
            continue
        k = ("1-2" if x["targets"] <= 2 else "3+") + (" high" if x["confidence"] == "high" else " low")
        prec[k][1] += 1
        if any(hits(x, c, s, e) for c, s, e, _g, _n in tdel):
            prec[k][0] += 1
    out = {"sample": a.sample, "truth_found_by_targets": dict(by_n), "deletion_calls_true_of_all": dict(prec),
           "calls": len(calls), "calls_1_2": sum(1 for x in calls if x["targets"] <= 2), "seconds": round(sec, 1)}
    print(json.dumps(out))
    return out


def main(argv=None):
    argv = list(sys.argv[1:] if argv is None else argv)
    extra = []
    if "--" in argv:
        k = argv.index("--")
        argv, extra = argv[:k], argv[k + 1:]
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("mode", choices=("simulate", "truth"))
    ap.add_argument("--depth-dir", required=True)
    ap.add_argument("--sample", required=True)
    ap.add_argument("--panel", nargs="+", required=True)
    ap.add_argument("--tool", default=os.path.join(HERE, "..", "tools", "wes_cnv", "wes_cnv.py"))
    ap.add_argument("--reference")
    ap.add_argument("--segdups")
    ap.add_argument("--events", type=int, default=200)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--truth-vcf")
    ap.add_argument("--truth-bed")
    ap.add_argument("--truth-json", help="assembly truth of sv_truth.py instead of --truth-vcf/--truth-bed")
    a = ap.parse_args(argv)
    if a.reference:
        extra = ["--reference", a.reference] + extra
    if a.segdups:
        extra = ["--segdups", a.segdups] + extra
    return simulate(a, extra) if a.mode == "simulate" else truth(a, extra)


if __name__ == "__main__":
    main()
