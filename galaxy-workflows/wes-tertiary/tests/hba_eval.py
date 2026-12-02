#!/usr/bin/env python3
"""Evaluate alpha-globin gene copies from exomes (wes_hba) against long-read truth.

Truth: tests/hba_truth.py on the 1KG-ONT-Vienna long reads (Schloissnig et al., Nature 2025): the alpha-globin
alleles of each person from the reads that span HBA2-HBA1 (aa, -a3.7, -a4.2, aaa, --).
Exomes: the 1000 Genomes GRCh38 exome CRAMs of the same people (several capture kits, 76-101 bp reads), read
remotely over the globin exons and wes_hba's control exons with 300 bp flanks (measure: each slice is measured and
deleted; the cache keeps the measurements and the control-exon depth profile).
Each exome is calibrated against the K tuning exomes with the most similar control-exon depth profile (never
itself), as a laboratory builds one kit reference from its own exomes of one kit. Settings (K, reads) and the
cut-offs between gene counts are chosen on the tuning half (even positions of the sorted sample list) by exact
alpha-gene count, then carriers found; every result is reported on the held-out half.

    hba_eval.py panel --truth truth.tsv --index exome.index --out panel.tsv
    hba_eval.py measure --tool wes_hba.py --panel panel.tsv --reference ref.fa --regions regions.bed --cache c.jsonl
        [--jobs 16]
    hba_eval.py score --tool wes_hba.py --panel panel.tsv --cache c.jsonl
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

GRID = {"k": (15, 30, 60), "min_reads": (100, 400, 600, 800, 1000)}
BAND_STEP = [round(0.05 * i, 2) for i in range(13)]
MAX_FALSE = 0.01    # false deletion / triplication calls allowed on the tuning half
CUT_GRID = [round(0.3 + 0.05 * i, 2) for i in range(100)]


def load_tool(path):
    spec = importlib.util.spec_from_file_location("wes_hba", path)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def panel(a):
    urls, pops = {}, {}
    for line in open(a.index):
        if line.startswith("#"):
            continue
        u = line.split("\t")[0]
        if u.endswith(".exome.cram"):
            s = u.split("/")[-3]
            urls[s] = u.replace("ftp:/ftp.", "https://ftp.")
            pops[s] = u.split(".")[-3]
    n = collections.Counter()
    with open(a.out, "w") as f:
        for line in open(a.truth):
            t = line.rstrip("\n").split("\t")
            if t[0] not in urls:
                continue
            if not t[1]:
                n["no truth: " + t[5].split(" (")[0]] += 1
                continue
            f.write(f"{t[0]}\t{pops[t[0]]}\t{t[1]}\t{t[2]}\t{urls[t[0]]}\n")
            n[t[1]] += 1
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
    d = tempfile.mkdtemp(dir=os.path.expanduser("~/hba"))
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
        ratios, norm, reads = tool.measure(bam)
        dep = tool.depths(bam, None, tool.regions(tool.prefix_of(bam, None)))
        return {"sample": s, "ratios": ratios, "norm": norm, "reads": reads, "profile": profile(dep),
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
    todo = [(t[0], t[4]) for t in (l.rstrip("\n").split("\t") for l in open(a.panel)) if t[0] not in done]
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
    truth = {}
    for t in (l.rstrip("\n").split("\t") for l in open(a.panel)):
        alleles = t[2].split("/")
        truth[t[0]] = {"pop": t[1], "gt": t[2], "genes": int(t[3]), "cis": "--" in alleles}
    cache = {}
    for line in open(a.cache):
        j = json.loads(line)
        if "error" not in j and j["sample"] in truth:
            cache[j["sample"]] = j
    ids = sorted(cache)
    tune, held = ids[0::2], ids[1::2]
    for part, xs in (("tuning", tune), ("held-out", held)):
        print(f"{part}: {len(xs)} exomes; truth genotypes "
              f"{dict(collections.Counter(truth[s]['gt'] for s in xs).most_common())}")
    sim = {}

    def neighbours(s, k):
        if s not in sim:
            sim[s] = [t for _c, t in sorted(((corr(cache[s]["profile"], cache[t]["profile"]), t)
                                             for t in tune if t != s), reverse=True)]
        return sim[s] if not k else sim[s][:k]

    kits = {}

    def kit_for(s, k):
        if (s, k) not in kits:
            kits[(s, k)] = tool.reference_from([(cache[t]["ratios"], cache[t]["norm"], cache[t]["reads"])
                                                for t in neighbours(s, k)])
        return kits[(s, k)]

    def evaluate(xs, p, cuts=None, bands=None):
        return [(s, truth[s], tool.estimate(cache[s]["ratios"], cache[s]["norm"], cache[s]["reads"],
                                            kit_for(s, p["k"]), cuts, p["min_reads"], bands or ((0, 0), (0, 0))))
                for s in xs]

    def fit_bands(xs, p):
        """Per boundary (3|4: false deletions, 4|5: false triplications), the narrowest band around the cut that
        keeps false calls among the four-gene people at MAX_FALSE or below, then the most exact calls."""
        est = [(min(truth[s]["genes"], 5), o["alpha_estimate"]) for s, _t, o in evaluate(xs, p, p["cuts"])
               if o.get("alpha_estimate") is not None]
        n4 = sum(1 for g, _e in est if g == 4)
        bands = []
        for i, wrong in ((3, lambda g, e, lo: g == 4 and e < lo), (4, lambda g, e, hi: g == 4 and e >= hi)):
            c, best = p["cuts"][i], None
            for a, b in itertools.product(BAND_STEP, BAND_STEP):
                lo, hi = round(c - a, 2), round(c + b, 2)
                fp = sum(1 for g, e in est if (wrong(g, e, lo) if i == 3 else wrong(g, e, hi)))
                inside = sum(1 for g, e in est if lo <= e < hi)
                key = (fp <= MAX_FALSE * n4, -inside if fp <= MAX_FALSE * n4 else -fp, -(a + b))
                if best is None or key > best[0]:
                    best = (key, (lo, hi))
            bands.append(best[1])
        return tuple(bands)

    def fit_cuts(out):
        cuts = []
        for k in range(5):
            pair = [(o[2]["alpha_estimate"], min(o[1]["genes"], 5)) for o in out
                    if o[2].get("alpha_estimate") is not None and min(o[1]["genes"], 5) in (k, k + 1)]
            # a boundary needs both sides seen in the tuning half; otherwise the default stays
            if len({tt for _e, tt in pair}) < 2:
                cuts.append(tool.CUTS[k])
                continue
            cuts.append(max(CUT_GRID, key=lambda t: (sum(1 for e, tt in pair if (e >= t) == (tt == k + 1)),
                                                     -abs(t - tool.CUTS[k]))))
        for i in range(1, 5):
            cuts[i] = max(cuts[i], cuts[i - 1] + 0.05)
        return tuple(cuts)

    def stats(out):
        called = [o for o in out if o[2].get("alpha_genes") is not None]
        ex = sum(1 for o in called if o[2]["alpha_genes"] == min(o[1]["genes"], 5))
        car = [o for o in called if o[1]["genes"] < 4]
        tp = sum(1 for o in car if o[2]["alpha_genes"] < 4)
        fp = sum(1 for o in called if o[1]["genes"] >= 4 and o[2]["alpha_genes"] < 4)
        return ex, len(called), tp, len(car), fp

    best = None
    for vals in itertools.product(*GRID.values()):
        p = dict(zip(GRID, vals))
        p["cuts"] = fit_cuts(evaluate(tune, p))
        p["bands"] = fit_bands(tune, p)
        ex, nc, tp, ncar, fp = stats(evaluate(tune, p, p["cuts"], p["bands"]))
        n4 = nc - ncar
        key = (fp <= MAX_FALSE * max(1, n4), tp, nc)
        print(f"   tuning {p}: called {nc}, exact {ex}, deletions found {tp}/{ncar}, false {fp}/{n4}")
        if best is None or key > best[0]:
            best = (key, p)
    p = best[1]
    print(f"chosen on the tuning half: {p} (tool defaults: cuts {tool.CUTS}, no-call bands {tool.NO_CALL}, "
          f"min reads {tool.MIN_READS})")
    for part, xs in (("tuning, no bands", tune), ("held-out, no bands", held), ("tuning", tune), ("held-out", held)):
        out = evaluate(xs, p, p["cuts"], None if "no bands" in part else p["bands"])
        ex, nc, tp, ncar, fp = stats(out)
        print(f"== {part}: {len(xs)} exomes, called {nc}; alpha genes exact {ex}/{nc} ({100 * ex / max(1, nc):.1f} %)")
        print("   truth genes -> called:", dict(sorted(collections.Counter(
            (min(o[1]["genes"], 5), o[2].get("alpha_genes")) for o in out).items(),
            key=lambda x: (x[0][0], str(x[0][1])))))
        print(f"   deletion carriers (< 4 genes): found {tp}/{ncar} ({100 * tp / max(1, ncar):.1f} %); "
              f"false deletion calls {fp}/{nc - ncar} ({100 * fp / max(1, nc - ncar):.2f} %)")
        two = [o for o in out if o[2].get("alpha_genes") == 2 and o[1]["genes"] == 2]
        print(f"   two genes, cis (--/aa) vs trans (-a/-a): " + ", ".join(
            f"{'cis' if o[1]['cis'] else 'trans'} truth -> {'cis' if o[2].get('cis') else 'not cis'} "
            f"(HBQ1 {o[2].get('hbq1_estimate')})" for o in two))
        pops = collections.defaultdict(list)
        for o in out:
            if o[2].get("alpha_genes") is not None:
                pops[o[1]["pop"]].append(o[2]["alpha_genes"] == min(o[1]["genes"], 5))
        print("   by population:", ", ".join(f"{k} {sum(v)}/{len(v)}" for k, v in sorted(pops.items())))
        print("   not called by truth genes:", dict(collections.Counter(min(o[1]["genes"], 5) for o in out
                                                                   if o[2].get("alpha_genes") is None)))
        print("   two genes called: cis called", sum(1 for o in out if o[2].get("alpha_genes") == 2 and o[2].get("cis")),
              "of which truly cis", sum(1 for o in out if o[2].get("alpha_genes") == 2 and o[2].get("cis") and o[1]["cis"]),
              "; truly cis among two-gene truth", sum(1 for o in out if o[1]["genes"] == 2 and o[1]["cis"]))
        for o in out:
            if "no bands" not in part and o[2].get("alpha_genes") is not None and o[2]["alpha_genes"] != min(o[1]["genes"], 5):
                print(f"   miss {o[0]} {o[1]['pop']} truth {o[1]['gt']} est {o[2]['alpha_estimate']} "
                      f"reads {o[2]['hba_reads']} HBQ1 {o[2].get('hbq1_estimate')}")
    if a.calls:
        with open(a.calls, "w") as fo:
            for half, xs in (("tuning", tune), ("held-out", held)):
                for s, t, o in evaluate(xs, p, p["cuts"], p["bands"]):
                    fo.write(json.dumps({"half": half, "sample": s, "pop": t["pop"], "truth_gt": t["gt"],
                                         "truth_genes": t["genes"], "truth_cis": t["cis"],
                                         "genes": o.get("alpha_genes"), "cis": bool(o.get("cis"))}) + "\n")
    f = [cache[s]["fetch_s"] for s in ids]
    m = [cache[s]["measure_s"] for s in ids]
    print(f"remote slice fetch median {statistics.median(f):.0f} s; measurement median {statistics.median(m):.2f} s; "
          f"worker peak memory max {max(cache[s]['rss_mb'] for s in ids)} MB; "
          f"HBA reads median {statistics.median(cache[s]['reads'] for s in ids)}")


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("panel")
    for k in ("truth", "index", "out"):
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
