#!/usr/bin/env python3
"""Does tissue expression (GTEx v10 medians) improve the report's gene ranking? Offline, on the phenopacket benchmark.

The cases and every ranked gene's features come from tests/ranking_eval.py (cases.json, results.json: published
patients of phenopacket-store spiked into GIAB exomes; diseases at even positions are the tuning half). For each patient
the organs of the observed HPO terms (data/build_expression.py: hpo_organs.tsv) are looked up; a gene whose highest
median TPM in those organs (gene_organ_expression.tsv.gz) is below a threshold T gets its ranking score multiplied by
a penalty P (log score + log P). Patients whose terms have no GTEx organ (eye, ear, skeleton, growth ...) are unchanged.
T and P are chosen on the tuning half (disease gene first, then in the first five); P = 1 is the current ranking.
Also reported: how often the disease gene itself is below T in the patient's organs (the cost of the penalty).

    expression_eval.py --report wes_clinical_report.py --dir DIR --expression gene_organ_expression.tsv.gz
        --organs hpo_organs.tsv
"""
import argparse
import collections
import gzip
import importlib.util
import itertools
import json
import math
import os
import time

GRID = {"T": (0.1, 0.3, 1, 3, 10), "P": (1.0, 0.5, 0.3, 0.1, 0.03)}


def load_report(path):
    spec = importlib.util.spec_from_file_location("rep", path)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def load_expression(path):
    with gzip.open(path, "rt") as f:
        f.readline()
        organs = f.readline().rstrip("\n").split("\t")[1:]
        return organs, {t[0]: dict(zip(organs, map(float, t[1:]))) for t in (l.rstrip("\n").split("\t") for l in f)}


def load_organs(path):
    return {t[0]: t[1].split(",") for t in (l.rstrip("\n").split("\t") for l in open(path) if not l.startswith("#"))}


def patient_tpm(gene, organs, expr):
    """highest median TPM of gene in the patient's organs; None without organs or expression data."""
    e = expr.get(gene)
    if not organs or e is None:
        return None
    return max(e[o] for o in organs)


def rank_of(r, rep, organs, expr, T, P):
    f, g = r["features"], r["gene"]
    if g not in f:
        return None
    sc = []
    for x, v in f.items():
        s = rep.rank_score(v)
        tpm = patient_tpm(x, organs, expr)
        if tpm is not None and tpm < T:
            s += math.log(P)
        sc.append((s, x))
    order = [x for _s, x in sorted(sc, key=lambda y: (-y[0], y[1]))]
    return order.index(g) + 1


def summary(rk):
    n = len(rk) or 1
    top = lambda k: sum(1 for x in rk if x is not None and x <= k)
    return {"n": len(rk), "top1": top(1), "top5": top(5), "top10": top(10),
            "txt": f"top 1 {top(1)}/{len(rk)} ({100 * top(1) / n:.1f}%), top 5 {100 * top(5) / n:.1f}%, "
                   f"top 10 {100 * top(10) / n:.1f}%"}


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    for k in ("report", "dir", "expression", "organs"):
        ap.add_argument("--" + k, required=True)
    a = ap.parse_args(argv)
    t0 = time.time()
    rep = load_report(a.report)
    _o, expr = load_expression(a.expression)
    hpo = load_organs(a.organs)
    terms = {c["id"]: c["terms"] for c in json.load(open(os.path.join(a.dir, "cases.json")))}
    res = [r for r in json.load(open(os.path.join(a.dir, "results.json"))) if r["status"] == "ok"]
    org = {r["id"]: sorted({o for t in terms.get(r["id"], []) for o in hpo.get(t, [])}) for r in res}
    for part in ("tuning", "held-out"):
        rs = [r for r in res if r["split"] == part]
        withorg = [r for r in rs if org[r["id"]]]
        print(f"{part}: {len(rs)} patients, {len(withorg)} with a GTEx organ among their terms; organs "
              f"{collections.Counter(o for r in withorg for o in org[r['id']]).most_common(6)}")
        for T in GRID["T"]:
            low = [r for r in withorg if (patient_tpm(r["gene"], org[r["id"]], expr) or 1e9) < T]
            print(f"  disease gene below {T} TPM in the patient's organs: {len(low)}/{len(withorg)}")
    tune = [r for r in res if r["split"] == "tuning"]
    held = [r for r in res if r["split"] == "held-out"]
    grid = {}
    for T, P in itertools.product(GRID["T"], GRID["P"]):
        s = summary([rank_of(r, rep, org[r["id"]], expr, T, P) for r in tune])
        grid[(T, P)] = s
    print("tuning half, top 1 / top 5 by threshold T (rows) and penalty P (columns):")
    print("  T \\ P " + "".join(f"{P:>12}" for P in GRID["P"]))
    for T in GRID["T"]:
        print(f"  {T:>6}" + "".join(f"{grid[(T, P)]['top1']:>6}/{grid[(T, P)]['top5']:<5}" for P in GRID["P"]))
    best = max(grid, key=lambda k: (grid[k]["top1"], grid[k]["top5"], grid[k]["top10"], k[1]))
    print(f"chosen on the tuning half: T {best[0]} TPM, P {best[1]}")
    for part, rs in (("tuning", tune), ("held-out", held)):
        base = summary([rank_of(r, rep, org[r["id"]], expr, 1, 1.0) for r in rs])
        new = summary([rank_of(r, rep, org[r["id"]], expr, *best) for r in rs])
        print(f"== {part} ({len(rs)}): current {base['txt']}\n   {'':{len(part) + 6}}with expression {new['txt']}")
        if best[1] != 1.0:
            ch = collections.Counter()
            for r in rs:
                b, n = rank_of(r, rep, org[r["id"]], expr, 1, 1.0), rank_of(r, rep, org[r["id"]], expr, *best)
                ch["better" if (n or 1e9) < (b or 1e9) else "worse" if (n or 1e9) > (b or 1e9) else "same"] += 1
            print(f"   disease gene rank: {dict(ch)}")
    print(f"{time.time() - t0:.0f} s")


if __name__ == "__main__":
    main()
