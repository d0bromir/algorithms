#!/usr/bin/env python3
"""Couple risks from gene copy numbers (wes_couple 0.2.0): spinal muscular atrophy (SMN1) and alpha-thalassaemia
(HBA1/HBA2), on every pair of the held-out exomes of the wes_smn and wes_hba validations.

Each person's call comes from the tool settings chosen on the tuning half (tests/smn_eval.py and
tests/hba_eval.py `score --calls`); the truth is the same person's genome-based SMN1 copies and long-read alpha-globin
alleles. A couple's predicted risk uses wes_couple's rules on the two calls; the true risk uses the true alleles
(for alpha-globin the alleles themselves, so a cis deletion is known even where the exome cannot tell). The rules have
no setting to tune; pairs are formed within each half and reported per half (the tool settings were chosen on the
tuning half). Pairs share people, so they are not independent.

    couple_cn_eval.py --tool tools/wes_couple/wes_couple.py --smn smn_calls.jsonl --hba hba_calls.jsonl
"""
import argparse
import collections
import importlib.util
import itertools
import json
import resource
import time


def load(path):
    spec = importlib.util.spec_from_file_location("wes_couple", path)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


HAP = {"aa": 2, "-a3.7": 1, "-a4.2": 1, "-a": 1, "--": 0, "aaa": 3, "aaa3.7": 3, "aaa4.2": 3}


def truth_hba(gt):
    return tuple(HAP.get(x, 1 if x.startswith("-a") else 0 if x.startswith("--") else 3 if x.startswith("aaa") else 2)
                 for x in gt.split("/"))


def table(name, rows):
    print(f"\n== {name}")
    for k, v in rows:
        print(f"   {k}: {v}")


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--tool", required=True)
    ap.add_argument("--smn", required=True)
    ap.add_argument("--hba", required=True)
    a = ap.parse_args(argv)
    t0 = time.time()
    C = load(a.tool)
    S = [json.loads(l) for l in open(a.smn)]
    H = [json.loads(l) for l in open(a.hba)]
    for half in ("held-out", "tuning"):
        print(f"\n######## {half} half" + (" (the settings were chosen here: shown only because the held-out half "
                                          "has no counted cis carrier)" if half == "tuning" else ""))
        run(C, [x for x in S if x.get("half", "held-out") == half], [x for x in H if x.get("half", "held-out") == half])
    print(f"\ntime {time.time() - t0:.1f} s; peak memory {resource.getrusage(resource.RUSAGE_SELF).ru_maxrss // 1024} MB")


def run(C, smn, hba):
    pairs = list(itertools.combinations(smn, 2))
    n = collections.Counter()
    for x, y in pairs:
        truth = C.child_risk(C.smn_haplotypes(x["truth_smn1"]), C.smn_haplotypes(y["truth_smn1"]), 0)
        if x["smn1"] is None or y["smn1"] is None:
            n["not screened (a partner not counted)"] += 1
            n["not screened, at risk in truth"] += truth > 0
            continue
        pred = C.child_risk(C.smn_haplotypes(x["smn1"]), C.smn_haplotypes(y["smn1"]), 0)
        n["screened"] += 1
        n["at risk in truth"] += truth > 0
        n["at risk found"] += truth > 0 and pred > 0
        n["at risk found, risk exact"] += truth > 0 and pred == truth
        n["false at-risk couples"] += truth == 0 and pred > 0
        n["not at risk in truth"] += truth == 0
    table(f"SMN1: {len(smn)} exomes, {len(pairs)} pairs "
          f"(SMN1 copies in truth {dict(sorted(collections.Counter(x['truth_smn1'] for x in smn).items()))})",
          [("pairs screened", f"{n['screened']} ({n['not screened (a partner not counted)']} not: a partner not counted, "
                              f"{n['not screened, at risk in truth']} of them at risk)"),
           ("at-risk couples found", f"{n['at risk found']}/{n['at risk in truth']} "
                                     f"(risk exact {n['at risk found, risk exact']})"),
           ("false at-risk couples", f"{n['false at-risk couples']}/{n['not at risk in truth']} "
                                     f"({100 * n['false at-risk couples'] / max(1, n['not at risk in truth']):.2f} %)")])

    pairs = list(itertools.combinations(hba, 2))
    n = collections.Counter()
    for x, y in pairs:
        tx, ty = truth_hba(x["truth_gt"]), truth_hba(y["truth_gt"])
        tb, th = C.child_risk(tx, ty, 0), C.child_risk(tx, ty, 1)
        if x["genes"] is None or y["genes"] is None:
            n["not screened"] += 1
            n["not screened, at risk"] += (tb + th) > 0
            continue
        px, py = C.hba_haplotypes(min(x["genes"], 5), x["cis"]), C.hba_haplotypes(min(y["genes"], 5), y["cis"])
        pb, ph = C.child_risk(px, py, 0), C.child_risk(px, py, 1)
        # the 'to confirm' rule: two genes not shown cis, the partner with a deletion, and a higher risk if cis
        conf = False
        for me, ot, po in ((x, y, py), (y, x, px)):
            if min(me["genes"], 5) == 2 and not me["cis"] and min(ot["genes"], 5) < 4:
                conf |= C.child_risk((0, 2), po, 0) > pb or C.child_risk((0, 2), po, 1) > ph
        n["screened"] += 1
        for lab, t, p in (("Hb Bart's", tb, pb), ("HbH", th, ph)):
            n[lab + " at risk"] += t > 0
            n[lab + " found"] += t > 0 and p > 0
            n[lab + " found or to confirm"] += t > 0 and (p > 0 or conf)
            n[lab + " exact"] += t > 0 and p == t
            n[lab + " false"] += t == 0 and p > 0
            n[lab + " not at risk"] += t == 0
        n["to confirm"] += conf
        n["to confirm, truly at higher risk"] += conf and (tb > pb or th > ph)
    table(f"Alpha-globin: {len(hba)} exomes, {len(pairs)} pairs "
          f"(truth {dict(collections.Counter(x['truth_gt'] for x in hba).most_common())})",
          [("pairs screened", f"{n['screened']} ({n['not screened']} not: a partner not counted, "
                              f"{n['not screened, at risk']} of them at risk)")]
          + [(f"{lab} at-risk couples found", f"{n[lab + ' found']}/{n[lab + ' at risk']} (risk exact "
                                              f"{n[lab + ' exact']}; found or 'to confirm' {n[lab + ' found or to confirm']})")
             for lab in ("Hb Bart's", "HbH")]
          + [(f"{lab} false at-risk couples", f"{n[lab + ' false']}/{n[lab + ' not at risk']} "
                                              f"({100 * n[lab + ' false'] / max(1, n[lab + ' not at risk']):.2f} %)")
             for lab in ("Hb Bart's", "HbH")]
          + [("'to confirm' couples (two genes read as -a/-a, partner with a deletion)",
             f"{n['to confirm']} couples flagged, {n['to confirm, truly at higher risk']} truly at the higher risk")])


if __name__ == "__main__":
    main()
