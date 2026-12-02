#!/usr/bin/env python3
"""Evaluate SMN1/SMN2 copy number from exomes (wes_smn) against genome-based and orthogonal copy numbers.

Truth: the 1000 Genomes samples of Chen et al. (Genet Med 2020; medRxiv 19006635 supplement): Table S12 gives
SMNCopyNumberCaller's SMN1 and SMN2 copies from each 30x genome; where Table S2 has an orthogonal result (MLPA or
digital PCR) for the sample, that is used instead. Samples without a call are left out.
Exomes: the 1000 Genomes GRCh38 exome CRAMs (several capture kits, 76-101 bp reads), read remotely over the SMN
exons with 300 bp flanks, the exon 7-8 region and wes_smn's control exons (measure: each slice is measured and
deleted; the cache keeps the measurements and the control-exon depth profile).
Each exome is calibrated against the K tuning exomes with the most similar control-exon depth profile (never
itself), as a laboratory would build one kit reference from its own exomes of one kit. Settings (sites, depth
exons, reads, K) and the cut-offs between copy numbers are chosen on the tuning half (even positions of the sorted
sample list) by exact SMN1 copies, then carriers found; every result is reported on the held-out half.

    smn_eval.py panel --s12 table_S12.tsv --s2 table_S2.tsv --index exome.index --out panel.tsv
    smn_eval.py measure --tool wes_smn.py --panel panel.tsv --reference ref.fa --regions regions.bed --cache c.jsonl
        [--jobs 16]
    smn_eval.py score --tool wes_smn.py --panel panel.tsv --cache c.jsonl
"""
import argparse
import collections
import importlib.util
import itertools
import json
import math
import multiprocessing
import os
import resource
import statistics
import subprocess
import tempfile
import time

GRID = {"site_set": ("c840", "near"), "depth_exons": ("all", "exon7"), "min_reads": (10, 20, 40),
        "k": (15, 30, 60, 0)}
CUT_GRID = [round(0.3 + 0.05 * i, 2) for i in range(80)]


def load_tool(path):
    spec = importlib.util.spec_from_file_location("wes_smn", path)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def cn(x):
    try:
        return int(x)
    except (TypeError, ValueError):
        return None


def panel(a):
    ortho = {}
    for line in open(a.s2):
        t = line.rstrip("\n").split("\t")
        if len(t) >= 8 and cn(t[4]) is not None and cn(t[5]) is not None:
            ortho[t[0]] = (cn(t[4]), cn(t[5]), t[7])
    urls = {}
    for line in open(a.index):
        if line.startswith("#"):
            continue
        u = line.split("\t")[0]
        if u.endswith(".exome.cram"):
            urls[u.split("/")[-3]] = u.replace("ftp:/ftp.", "https://ftp.")
    n = collections.Counter()
    with open(a.out, "w") as f:
        for line in open(a.s12):
            t = line.rstrip("\n").split("\t")
            s = t[0]
            if s not in urls:
                continue
            if s in ortho:
                s1, s2, how = ortho[s]
            else:
                s1, s2, how = cn(t[3]), cn(t[4]), "genome (SMNCopyNumberCaller)"
            if s1 is None or s2 is None:
                n["no call"] += 1
                continue
            f.write(f"{s}\t{t[7]}\t{s1}\t{s2}\t{how}\t{urls[s]}\n")
            n[how] += 1
    print(dict(n))


W = {}


def init(tool, ref, regions):
    W.update(tool=load_tool(tool), ref=ref, regions=regions)


def profile(dep):
    ctrl = sorted(k for k in dep if k.startswith("ctrl_"))
    vals = [dep[k] for k in ctrl]
    med = statistics.median([v for v in vals if v > 0] or [1])
    return [round(math.log((v + 1) / (med + 1)), 3) for v in vals]


def measure_one(x):
    s, url = x
    tool = W["tool"]
    d = tempfile.mkdtemp(dir=os.path.expanduser("~/smn"))
    bam = os.path.join(d, s + ".bam")
    try:
        for _try in range(3):
            t0 = time.time()
            r = subprocess.run(["samtools", "view", "-b", "-M", "-L", W["regions"], "-T", W["ref"], "-o", bam, url],
                               capture_output=True, text=True)
            if r.returncode == 0 and subprocess.run(["samtools", "index", bam]).returncode == 0:
                break
            time.sleep(10)
        else:
            return {"sample": s, "error": r.stderr[-300:]}
        fetch = time.time() - t0
        t1 = time.time()
        rows, ratios, norm = tool.measure(bam)
        dep = tool.depths(bam, None, tool.regions(tool.prefix_of(bam, None)))
        return {"sample": s, "rows": rows, "ratios": ratios, "norm": norm, "profile": profile(dep),
                "fetch_s": round(fetch, 1), "measure_s": round(time.time() - t1, 2),
                "rss_mb": round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024)}
    finally:
        for fn in os.listdir(d):
            os.remove(os.path.join(d, fn))
        os.rmdir(d)


def measure(a):
    done = set()
    if os.path.exists(a.cache):
        for line in open(a.cache):
            j = json.loads(line)
            if "error" not in j:
                done.add(j["sample"])
    todo = [(t[0], t[5]) for t in (l.rstrip("\n").split("\t") for l in open(a.panel)) if t[0] not in done]
    print(f"{len(done)} cached, {len(todo)} to measure", flush=True)
    t0 = time.time()
    with open(a.cache, "a") as out, multiprocessing.Pool(a.jobs, initializer=init,
                                                         initargs=(a.tool, a.reference, a.regions)) as pool:
        for k, r in enumerate(pool.imap_unordered(measure_one, todo), 1):
            out.write(json.dumps(r) + "\n")
            out.flush()
            if k % 100 == 0:
                print(f"  {k}/{len(todo)}, {time.time() - t0:.0f} s", flush=True)


def corr(a, b):
    ma, mb = statistics.fmean(a), statistics.fmean(b)
    num = sum((x - ma) * (y - mb) for x, y in zip(a, b))
    den = math.sqrt(sum((x - ma) ** 2 for x in a) * sum((y - mb) ** 2 for y in b))
    return num / den if den else 0.0


def score(a):
    tool = load_tool(a.tool)
    truth = {t[0]: (t[1], int(t[2]), int(t[3]), t[4]) for t in (l.rstrip("\n").split("\t") for l in open(a.panel))}
    cache = {}
    for line in open(a.cache):
        j = json.loads(line)
        if "error" not in j and j["sample"] in truth:
            cache[j["sample"]] = j
    ids = sorted(cache)
    tune, held = ids[0::2], ids[1::2]
    for part, xs in (("tuning", tune), ("held-out", held)):
        print(f"{part}: {len(xs)} exomes; SMN1 copies {dict(sorted(collections.Counter(truth[s][1] for s in xs).items()))}"
              f"; orthogonal truth {sum(1 for s in xs if 'genome' not in truth[s][3])}")
    sim = {}

    def neighbours(s, k):
        if s not in sim:
            sim[s] = [t for _c, t in sorted(((corr(cache[s]["profile"], cache[t]["profile"]), t)
                                             for t in tune if t != s), reverse=True)]
        return sim[s] if not k else sim[s][:k]

    kits = {}

    def kit_for(s, p):
        key = (s, p["k"], p["site_set"], p["min_reads"])
        if key not in kits:
            kits[key] = tool.reference_from([(cache[t]["rows"], cache[t]["ratios"], cache[t]["norm"])
                                             for t in neighbours(s, p["k"])], p["site_set"], p["min_reads"])
        return kits[key]

    def evaluate(xs, p, cuts=None):
        out = []
        for s in xs:
            c = cache[s]
            res = tool.estimate(c["rows"], c["ratios"], c["norm"], kit_for(s, p), p["site_set"], p["depth_exons"],
                                p["min_reads"], cuts)
            out.append((s, truth[s], res))
        return out

    def fit_cuts(out, key, idx):
        cuts = []
        for k in range(4):
            pair = [(o[2][key], min(o[1][idx], 4)) for o in out
                    if o[2].get(key) is not None and min(o[1][idx], 4) in (k, k + 1)]
            if not pair:
                cuts.append(tool.CUTS[k])
                continue
            cuts.append(max(CUT_GRID, key=lambda t: (sum(1 for e, tt in pair if (e >= t) == (tt == k + 1)),
                                                     -abs(t - tool.CUTS[k]))))
        for i in range(1, 4):
            cuts[i] = max(cuts[i], cuts[i - 1] + 0.05)
        return tuple(cuts)

    def stats(out):
        called = [o for o in out if o[2].get("smn1_copies") is not None]
        ex = sum(1 for o in called if o[2]["smn1_copies"] == min(o[1][1], 4))
        car = [o for o in called if o[1][1] == 1]
        tp = sum(1 for o in car if o[2]["smn1_copies"] == 1)
        fp = sum(1 for o in called if o[1][1] != 1 and o[2]["smn1_copies"] == 1)
        return ex, len(called), tp, len(car), fp

    best = None
    for vals in itertools.product(*GRID.values()):
        p = dict(zip(GRID, vals))
        out = evaluate(tune, p)
        p["cuts"] = fit_cuts(out, "smn1_estimate", 1)
        ex, nc, tp, ncar, fp = stats(evaluate(tune, p, p["cuts"]))
        key = (ex, tp - fp, nc)
        if best is None or key > best[0]:
            best = (key, p)
    p = best[1]
    p["cuts2"] = fit_cuts(evaluate(tune, p, p["cuts"]), "smn2_estimate", 2)
    print(f"chosen on the tuning half: {p} (tool defaults: {tool.SITE_SET}, {tool.DEPTH_EXONS}, {tool.MIN_READS}, "
          f"cuts {tool.CUTS})")
    for part, xs in (("tuning", tune), ("held-out", held)):
        out = evaluate(xs, p, p["cuts"])
        ex, nc, tp, ncar, fp = stats(out)
        print(f"== {part}: {len(xs)} exomes, called {nc}; SMN1 exact {ex}/{nc} ({100 * ex / max(1, nc):.1f} %)")
        print("   SMN1 truth -> called:", dict(sorted(collections.Counter(
            (min(o[1][1], 4), o[2].get("smn1_copies")) for o in out).items(), key=lambda x: (x[0][0], str(x[0][1])))))
        print(f"   carriers (1 SMN1): found {tp}/{ncar} ({100 * tp / max(1, ncar):.1f} %); false carrier calls {fp}/"
              f"{nc - ncar} ({100 * fp / max(1, nc - ncar):.2f} %)")
        s2 = [(min(o[1][2], 4), sum(1 for x in p["cuts2"] if o[2]["smn2_estimate"] >= x)) for o in out
              if o[2].get("smn2_estimate") is not None]
        print(f"   SMN2 exact {sum(1 for t, c in s2 if t == c)}/{len(s2)} "
              f"({100 * sum(1 for t, c in s2 if t == c) / max(1, len(s2)):.1f} %)")
        ort = [o for o in out if "genome" not in o[1][3] and o[2].get("smn1_copies") is not None]
        print(f"   orthogonal truth (MLPA / digital PCR): SMN1 exact {sum(1 for o in ort if o[2]['smn1_copies'] == min(o[1][1], 4))}"
              f"/{len(ort)}")
        pops = collections.defaultdict(list)
        for o in out:
            if o[2].get("smn1_copies") is not None:
                pops[o[1][0]].append(o[2]["smn1_copies"] == min(o[1][1], 4))
        print("   by population:", ", ".join(f"{k} {sum(v)}/{len(v)}" for k, v in sorted(pops.items())))
    if a.calls:
        with open(a.calls, "w") as fo:
            for half, xs in (("tuning", tune), ("held-out", held)):
                for s, t, o in evaluate(xs, p, p["cuts"]):
                    fo.write(json.dumps({"half": half, "sample": s, "pop": t[0], "truth_smn1": t[1],
                                         "smn1": o.get("smn1_copies")}) + "\n")
    f = [cache[s]["fetch_s"] for s in ids]
    m = [cache[s]["measure_s"] for s in ids]
    print(f"remote slice fetch median {statistics.median(f):.0f} s; measurement median {statistics.median(m):.2f} s; "
          f"worker peak memory max {max(cache[s]['rss_mb'] for s in ids)} MB; "
          f"reads at c.840 median {statistics.median(tool.share(cache[s]['rows'], 'c840', 1)[1] for s in ids)}")


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("panel")
    for k in ("s12", "s2", "index", "out"):
        p.add_argument("--" + k, required=True)
    m = sub.add_parser("measure")
    for k in ("tool", "panel", "reference", "regions", "cache"):
        m.add_argument("--" + k, required=True)
    m.add_argument("--jobs", type=int, default=16)
    s = sub.add_parser("score")
    for k in ("tool", "panel", "cache"):
        s.add_argument("--" + k, required=True)
    s.add_argument("--calls", help="write the calls of both halves (half, sample, truth, call JSON) here, for tests/couple_cn_eval.py")
    a = ap.parse_args(argv)
    {"panel": panel, "measure": measure, "score": score}[a.cmd](a)


if __name__ == "__main__":
    main()
