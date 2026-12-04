#!/usr/bin/env python3
"""NCF1 copies with the GT at c.75_76 from 1000 Genomes exomes against phased-assembly truth (wes_ncf1 validation).

Panel: the 1000 Genomes people with an HPRC release 2 assembly and an exome ("truth"), and further exomes without
truth ("kit") that, with the tuning half, form the pool kit references are drawn from (the panel of strc_eval.py).
Each exome is sliced remotely over the three copies and the control exons; the slice is measured once (cached) and
deleted after scoring.
Truth: ncf1_truth.py; a person's GT copies are the sum over both haplotypes.
Kit references: the K exomes of the pool with the most similar control-exon depth profile (never itself, never a
held-out exome).
Simulated alleles (count level, in people with two GT copies): a carrier (half of the GT read pairs at the c.75_76
site turned into pseudogene pairs: one NCF1 copy converted, the usual mechanism) and an affected person (all of them
turned).
Split: people with truth by position in the sorted list (even: tuning, odd: held out).
Settings chosen on the tuning half by a rule fixed before scoring: among people with two GT copies at most MAX_FALSE
of those assessed called one or none, then the most simulated carriers and affected people found (of all simulated),
then the most people assessed.

    ncf1_eval.py measure --tool wes_ncf1.py --panel panel.tsv --reference ref.fa --regions regions.bed
        --cache c.jsonl [--jobs 12]
    ncf1_eval.py score --tool wes_ncf1.py --panel panel.tsv --truth truth_ncf1.jsonl --cache c.jsonl
"""
import argparse
import collections
import itertools
import json
import os
import random
import statistics

import strc_eval as SE

SE.SLICES = os.path.expanduser("~/ncf1/slices")
K = 20
SEED = 17
GRID_METHOD = ("depth", "share", "mean")
GRID_CUT = (1.2, 1.3, 1.4, 1.5, 1.6, 1.7)
GRID_PAIRS = (10, 15, 20, 30, 40)
MAX_FALSE = 0.02
SIMS = ("carrier", "affected")


def truth_table(path):
    """sample -> {"gt": GT copies, "copies": NCF1-like copies}; both haplotypes needed"""
    haps = collections.defaultdict(dict)
    for line in open(path):
        x = json.loads(line)
        if "gt" in x:
            haps[x["sample"]][x["hap"]] = x
    return {s: {"gt": sum(x["gt"] for x in h.values()), "copies": sum(x["copies"] for x in h.values())}
            for s, h in haps.items() if len(h) == 2}


def simulate(m, sid, kind, rng):
    g, p, o = m["sites"][sid]
    lost = g - SE.thin(g, 0.5, rng) if kind == "carrier" else g
    return dict(m, sites=dict(m["sites"], **{sid: [g - lost, p + lost, o]}))


def label(c):
    return {"0": 0, "1": 1, "2": 2, "3+": 3}.get(c)


def score(a):
    T = SE.load_tool(a.tool)
    sid = T.disease_site(T.load_sites())["id"]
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
    print(f"{len(people)} people with truth and an exome: tuning {len(tune)}, held out {len(held)}; "
          f"kit pool {len(pool_ids)}")
    print("truth (GT copies, NCF1-like copies):",
          dict(sorted(collections.Counter((truth[s]["gt"], truth[s]["copies"]) for s in people).items())))

    def neighbours(s):
        p = meas[s]["profile"]
        cand = [(SE.corr(p, meas[o]["profile"]), o) for o in pool_ids if o != s]
        return [o for _c, o in sorted(cand, reverse=True)[:K]]

    kits = {s: T.reference_from([meas[o]["m"] for o in neighbours(s)]) for s in people}
    rng = random.Random(SEED)
    est = {s: T.estimates(meas[s]["m"], kits[s]) for s in people}
    sim_est = {s: {k: T.estimates(simulate(meas[s]["m"], sid, k, rng), kits[s]) for k in SIMS}
               for s in people if truth[s]["gt"] == 2}

    def stats(xs, method, cut, pairs):
        r, conf = collections.Counter(), collections.Counter()
        for s in xs:
            t = truth[s]["gt"]
            c = T.call(est[s], method, cut, None, None, pairs)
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
                else:
                    r["carriers"] += 1
                    r["carriers found"] += label(c) <= 1
            if s in sim_est:
                for k in SIMS:
                    c2 = T.call(sim_est[s][k], method, cut, None, None, pairs)
                    r[k] += 1
                    r[k + " found"] += c2 is not None and label(c2) <= 1
                    r[k + " exact"] += c2 is not None and label(c2) == (1 if k == "carrier" else 0)
        return r, conf

    best = None
    print("\ngrid (tuning): method, cut, pairs, assessed, normal falsely called, simulated found, real found")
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
        r, conf = stats(xs, M, C, P)
        print(f"\n{name}: {r['people']} people, {r['assessed']} assessed")
        print(f"  GT copies exact: {r['exact']}/{r['assessed']}; normal falsely called carriers: "
              f"{r['false']}/{r['normal']}; real carriers found: {r['carriers found']}/{r['carriers']}")
        for k in SIMS:
            print(f"  simulated {k}: found {r[k + ' found']}/{r[k]}, exact {r[k + ' exact']}")
        print("  truth -> call:", dict(sorted(conf.items())))
        for s in xs:
            t = truth[s]["gt"]
            c = T.call(est[s], M, C, None, None, P)
            if t != 2 or c is None or label(c) != 2:
                e = est[s]
                print(f"    {s}: truth {t} (NCF1-like copies {truth[s]['copies']}), call {c}; depth {e['depth']} "
                      f"share {e['share_copies']} mean {e['mean']} pairs {e['pairs']}")
    ms = list(meas.values())
    print("\nread pairs at the site: median", statistics.median([est[s]["pairs"] for s in people]))
    print("time: fetch median", statistics.median([x["fetch_s"] for x in ms if x["fetch_s"]] or [0]),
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
    {"measure": SE.measure, "score": score}[a.cmd](a)


if __name__ == "__main__":
    main()
