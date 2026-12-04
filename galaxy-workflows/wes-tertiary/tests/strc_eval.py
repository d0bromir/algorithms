#!/usr/bin/env python3
"""STRC and CATSPER2 gene copies from 1000 Genomes exomes against phased-assembly truth (wes_strc validation).

Panel: the 1000 Genomes people with an HPRC release 2 assembly and an exome ("truth"), and further exomes without
truth ("kit") that, with the tuning half, form the pool kit references are drawn from. Each exome is sliced remotely
over STRC, the pseudogene copy and the control exons; the slice is measured once (cached) and deleted after scoring.
Truth: strc_truth.py; a person's intact STRC (CATSPER2) copies are the sum over both haplotypes.
Kit references: the K exomes of the pool with the most similar control-exon depth profile (never itself, never a
held-out exome).
Simulated carriers (count level, in people with two intact copies of both genes): one STRC copy deleted (half of the
gene-base read pairs at STRC's differing sites removed, a quarter of STRC's exon pairs removed); one STRC and CATSPER2
copy deleted (the same over both genes: the common deletion); one STRC copy converted (half of the gene-base pairs at
STRC's differing sites turned into pseudogene-base pairs).
Split: people with truth by position in the sorted list (even: tuning, odd: held out).
Settings chosen on the tuning half by a rule fixed before scoring: among people with two intact STRC copies at most
MAX_FALSE of those assessed called one or none, then the most simulated carriers found (of all simulated), then the
most people assessed.

    strc_eval.py measure --tool wes_strc.py --panel panel.tsv --reference ref.fa --regions regions.bed
        --cache c.jsonl [--jobs 12]
    strc_eval.py score --tool wes_strc.py --panel panel.tsv --truth truth_strc.jsonl --cache c.jsonl
"""
import argparse
import collections
import importlib.util
import itertools
import json
import math
import multiprocessing
import os
import random
import resource
import statistics
import subprocess
import tempfile
import time

SLICES = os.path.expanduser("~/strc/slices")
K = 20
SEED = 13
GRID_METHOD = ("depth", "share", "mean")
GRID_CUT = (1.2, 1.3, 1.4, 1.5, 1.6, 1.7)
GRID_PAIRS = (20, 40, 80, 160)
MAX_FALSE = 0.02
SIMS = ("STRC deleted", "STRC and CATSPER2 deleted", "STRC converted")
W = {}


def load_tool(path):
    spec = importlib.util.spec_from_file_location("wes_strc", path)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


# ---------------------------------------------------------------- measuring

def init(tool, ref, regions):
    W.update(T=load_tool(tool), ref=ref, regions=regions)


def control_profile(T, bam):
    pfx = T.prefix_of(bam, None)
    with tempfile.NamedTemporaryFile("w", suffix=".bed", delete=False) as f:
        for line in open(T.CONTROLS):
            c, s, e = line.split("\t")[:3]
            f.write(f"{pfx}{c}\t{s}\t{e}\n")
        bed = f.name
    res = subprocess.run(["samtools", "bedcov", "-Q", "0", "-G", "1796", "-j", bed, bam],
                         capture_output=True, text=True, check=True)
    os.unlink(bed)
    vals = [int(t[3]) / max(1, int(t[2]) - int(t[1])) for t in (l.split("\t") for l in res.stdout.splitlines())]
    med = statistics.median([v for v in vals if v > 0] or [1])
    return [round(math.log((v + 1) / (med + 1)), 3) for v in vals]


def slice_of(s, url):
    bam = os.path.join(SLICES, s + ".bam")
    if os.path.exists(bam + ".bai"):
        return bam, 0.0
    for _try in range(3):
        t0 = time.time()
        r = subprocess.run(["samtools", "view", "-b", "-M", "-L", W["regions"], "-T", W["ref"], "-o", bam, url],
                           capture_output=True, text=True)
        if r.returncode == 0 and subprocess.run(["samtools", "index", bam]).returncode == 0:
            return bam, time.time() - t0
        time.sleep(10)
    raise RuntimeError(r.stderr[-300:])


def measure_one(x):
    s, kind, url = x
    T = W["T"]
    try:
        bam, fetch = slice_of(s, url)
    except RuntimeError as e:
        return {"sample": s, "error": str(e)}
    t1 = time.time()
    m = T.measure(bam, W["ref"])
    return {"sample": s, "kind": kind, "m": m, "profile": control_profile(T, bam), "fetch_s": round(fetch, 1),
            "measure_s": round(time.time() - t1, 2), "rss_mb": round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
                                                                     / 1024)}


def measure(a):
    os.makedirs(SLICES, exist_ok=True)
    done = set()
    if os.path.exists(a.cache):
        for line in open(a.cache):
            j = json.loads(line)
            if "error" not in j:
                done.add(j["sample"])
    todo = [(t[0], t[2], t[3]) for t in (l.rstrip("\n").split("\t") for l in open(a.panel)) if t[0] not in done]
    if a.limit:
        todo = todo[:a.limit]
    print(f"{len(done)} cached, {len(todo)} to measure", flush=True)
    t0 = time.time()
    with open(a.cache, "a") as out, multiprocessing.Pool(a.jobs, initializer=init,
                                                         initargs=(a.tool, a.reference, a.regions)) as pool:
        for k, r in enumerate(pool.imap_unordered(measure_one, todo), 1):
            out.write(json.dumps(r) + "\n")
            out.flush()
            if k % 20 == 0:
                print(f"  {k}/{len(todo)}, {time.time() - t0:.0f} s", flush=True)


# ---------------------------------------------------------------- scoring

def truth_table(path):
    """sample -> {"STRC": intact copies, "CATSPER2": ..., "copies": block copies}; both haplotypes needed"""
    haps = collections.defaultdict(dict)
    for line in open(path):
        x = json.loads(line)
        if "intact" in x:
            haps[x["sample"]][x["hap"]] = x
    out = {}
    for s, h in haps.items():
        if len(h) == 2:
            out[s] = {g: sum(x["intact"][g] for x in h.values()) for g in ("STRC", "CATSPER2")}
            out[s]["copies"] = sum(len(x["copies"]) for x in h.values())
    return out


def corr(a, b):
    ma, mb = statistics.fmean(a), statistics.fmean(b)
    num = sum((x - ma) * (y - mb) for x, y in zip(a, b))
    den = math.sqrt(sum((x - ma) ** 2 for x in a) * sum((y - mb) ** 2 for y in b))
    return num / den if den else 0.0


def thin(n, p, rng):
    return sum(1 for _ in range(n) if rng.random() < p)


def simulate(T, m, kind, rng, psv):
    """the measurement of a one-copy carrier made from a two-copy person (see the module help)"""
    genes = {"STRC deleted": ("STRC",), "STRC and CATSPER2 deleted": ("STRC", "CATSPER2"),
             "STRC converted": ("STRC",)}[kind]
    gene_of = {f"{p}:{g}:{q}": ge for ge, _e, p, g, q in psv}
    sites = {}
    for k, (g, p, o) in m["sites"].items():
        if gene_of.get(k) in genes:
            lost = g - thin(g, 0.5, rng)
            g -= lost
            if kind == "STRC converted":
                p += lost
        sites[k] = [g, p, o]
    exons = {e: (n - thin(n, 0.25, rng) if e.split()[0] in genes and kind != "STRC converted" else n)
             for e, n in m["exons"].items()}
    return dict(m, sites=sites, exons=exons)


def label(c):
    return {"0": 0, "1": 1, "2": 2, "3+": 3}.get(c)


def score(a):
    T = load_tool(a.tool)
    psv = T.load_psv()
    truth = truth_table(a.truth)
    meas = {}
    for line in open(a.cache):
        j = json.loads(line)
        if "error" not in j:
            meas[j["sample"]] = j
    panel = [l.rstrip("\n").split("\t") for l in open(a.panel)]
    people = sorted(s for s, _p, kind, _u in panel if kind == "truth" and s in truth and s in meas)
    tune, held = people[0::2], people[1::2]
    pool_ids = [s for s in meas if s not in held]
    dist = collections.Counter((truth[s]["STRC"], truth[s]["CATSPER2"]) for s in people)
    print(f"{len(people)} people with truth and an exome: tuning {len(tune)}, held out {len(held)}; "
          f"kit pool {len(pool_ids)}")
    print("truth (STRC, CATSPER2 intact copies):", dict(sorted(dist.items())))

    def neighbours(s):
        p = meas[s]["profile"]
        cand = [(corr(p, meas[o]["profile"]), o) for o in pool_ids if o != s]
        return [o for _c, o in sorted(cand, reverse=True)[:K]]

    kits = {s: T.reference_from([meas[o]["m"] for o in neighbours(s)]) for s in people}
    rng = random.Random(SEED)
    sims = {s: {k: simulate(T, meas[s]["m"], k, rng, psv) for k in SIMS}
            for s in people if truth[s]["STRC"] == 2 and truth[s]["CATSPER2"] == 2}
    est = {s: T.estimates(meas[s]["m"], kits[s], psv) for s in people}
    sim_est = {s: {k: T.estimates(m, kits[s], psv) for k, m in v.items()} for s, v in sims.items()}

    def stats(xs, method, cut, pairs, detail=False):
        r = collections.Counter()
        conf = collections.Counter()
        for s in xs:
            t = truth[s]["STRC"]
            c = T.call(est[s]["STRC"], method, cut, None, None, pairs)
            r["people"] += 1
            if c is None:
                r["not assessed"] += 1
            else:
                r["assessed"] += 1
                conf[(min(t, 3), label(c))] += 1
                r["exact"] += min(t, 3) == label(c)
                if t >= 2:
                    r["normal"] += 1
                    r["false"] += label(c) <= 1
                if t <= 1:
                    r["carriers"] += 1
                    r["carriers found"] += label(c) <= 1
            ct = truth[s]["CATSPER2"]
            cc = T.call(est[s]["CATSPER2"], method, cut, None, None, pairs)
            if cc is not None:
                r["cat assessed"] += 1
                r["cat exact"] += min(ct, 3) == label(cc)
            for k in SIMS:
                if s in sim_est:
                    c2 = T.call(sim_est[s][k]["STRC"], method, cut, None, None, pairs)
                    r[k] += 1
                    r[k + " found"] += c2 is not None and label(c2) <= 1
                    if k == "STRC and CATSPER2 deleted":
                        c3 = T.call(sim_est[s][k]["CATSPER2"], method, cut, None, None, pairs)
                        r[k + " CATSPER2 found"] += c3 is not None and label(c3) <= 1
        return r, conf

    best = None
    print("\ngrid (tuning): method, cut, pairs, assessed, normal falsely called, simulated found, real carriers found")
    for method, cut, pairs in itertools.product(GRID_METHOD, GRID_CUT, GRID_PAIRS):
        r, _ = stats(tune, method, cut, pairs)
        found = sum(r[k + " found"] for k in SIMS)
        tot = sum(r[k] for k in SIMS)
        fr = r["false"] / max(1, r["normal"])
        key = (fr <= MAX_FALSE, found, r["assessed"], -r["false"])
        print(f"  {method:5s} {cut:.1f} {pairs:3d}  {r['assessed']}/{r['people']}  {r['false']}/{r['normal']}  "
              f"{found}/{tot}  {r['carriers found']}/{r['carriers']}")
        if best is None or key > best[0]:
            best = (key, method, cut, pairs)
    _k, M, C, P = best
    print(f"chosen: method {M}, cut {C}, pairs {P}")
    for name, xs in (("tuning", tune), ("held out", held)):
        r, conf = stats(xs, M, C, P, detail=True)
        print(f"\n{name}: {r['people']} people, {r['assessed']} assessed")
        print(f"  STRC copies exact: {r['exact']}/{r['assessed']}; normal falsely called carriers: "
              f"{r['false']}/{r['normal']}; real carriers found: {r['carriers found']}/{r['carriers']}")
        print(f"  CATSPER2 copies exact: {r['cat exact']}/{r['cat assessed']}")
        for k in SIMS:
            print(f"  simulated {k}: {r[k + ' found']}/{r[k]}"
                  + (f" (CATSPER2 found too: {r[k + ' CATSPER2 found']})" if "CATSPER2" in k else ""))
        print("  truth -> call:", dict(sorted(conf.items())))
        for s in xs:
            t = truth[s]["STRC"]
            c = T.call(est[s]["STRC"], M, C, None, None, P)
            if t != 2 or (c is not None and label(c) != 2):
                e = est[s]["STRC"]
                print(f"    {s}: truth {t} (CATSPER2 {truth[s]['CATSPER2']}, block copies {truth[s]['copies']}), "
                      f"call {c}; depth {e['depth']} share {e['share_copies']} total {e['total']} pairs {e['pairs']}")
    ms = list(meas.values())
    print("\ntime: fetch median", statistics.median([x["fetch_s"] for x in ms if x["fetch_s"]] or [0]),
          "s; measure median", statistics.median([x["measure_s"] for x in ms]), "s; max RSS",
          max(x["rss_mb"] for x in ms), "MB")


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    m = sub.add_parser("measure")
    for k in ("tool", "panel", "reference", "regions", "cache"):
        m.add_argument("--" + k, required=True)
    m.add_argument("--jobs", type=int, default=12)
    m.add_argument("--limit", type=int)
    s = sub.add_parser("score")
    for k in ("tool", "panel", "truth", "cache"):
        s.add_argument("--" + k, required=True)
    a = ap.parse_args(argv)
    {"measure": measure, "score": score}[a.cmd](a)


if __name__ == "__main__":
    main()
