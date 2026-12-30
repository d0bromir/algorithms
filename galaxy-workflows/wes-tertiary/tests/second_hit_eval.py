#!/usr/bin/env python3
"""Does the report show the second variant of a recessive patient when ClinVar knows only the first?

Published patients (phenopacket-store, ranking_eval.py phenopackets) with an autosomal recessive disease and two
different variants. The first keeps its ClinVar entry (pathogenic or likely pathogenic), the second loses it, as if it
had never been described; a patient whose two variants are both in ClinVar gives two tests. Both are added to the
annotated VCF of a public GIAB exome and the report is built with the patient's HPO terms, or without any (--no-terms).
Recorded: every row of the findings table in the patient's gene, and which rows name the second variant.

    second_hit_eval.py --report wes_clinical_report.py --cases cases.json --spike annotated_spike.vcf
        --background HG003=a.vcf ... --knowledge DIR --out results.json [--split tuning] [--no-terms] [--workers 40]
"""
import argparse
import collections
import json
import multiprocessing
import os
import re
import sys
import tempfile
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ranking_eval as rk  # noqa: E402

PLP = re.compile(r"(?:^|;)CLNSIG=(?:Pathogenic|Likely_pathogenic)(?:[/;|]|$)")
W = {}


def tests_of(cases, spike, split, terms=True):
    """[(case, first variant, second variant)]: autosomal recessive, two different variants, the first P/LP in ClinVar"""
    out, why = [], collections.Counter()
    for c in cases:
        vs = [tuple(v) for v in c["variants"]]
        if c["moi"] != "AR" or c["genotype"] != "comphet" or len(set(vs)) != 2 or split not in ("all", c["split"]):
            continue
        if any(v not in spike for v in vs):
            why["a variant is not kept by the workflow"] += 1
            continue
        n = 0
        for a, b in (vs, vs[::-1]):
            if PLP.search(spike[a][7]):
                out.append((dict(c, terms=c["terms"] if terms else []), a, b))
                n += 1
        why["tests"] += n
        why["patients"] += bool(n)
        why["neither variant P/LP in ClinVar"] += not n
    return out, why


def init(report, spike, bgs, know):
    W.update(rep=rk.load_report(report), spike=spike, bg=bgs, know=know)


def run_one(x):
    c, a, b = x
    male, female = rk.BACKGROUNDS[c["split"]]
    bg = male if int(c["disease"][5:]) % 2 else female
    head, body, keys = W["bg"][bg]
    res = {"id": c["id"], "split": c["split"], "gene": c["gene"], "first": a, "second": b, "background": bg}
    if a in keys or b in keys:
        return dict(res, status="already in the background")
    ncol = len(head[-1].rstrip("\n").split("\t")) - 9
    with tempfile.TemporaryDirectory() as d:
        vcf = os.path.join(d, "case.vcf")
        with open(vcf, "w") as f:
            f.writelines(head)
            f.writelines(body)
            f.write(rk.spike_line(list(W["spike"][a]), "comphet", ncol))
            f.write(rk.spike_line(rk.strip_clinvar("\t".join(W["spike"][b])), "comphet", ncol))
        args = ["--vcf", vcf, "--html", os.path.join(d, "r.html"), "--tsv", os.path.join(d, "r.tsv")]
        if c["terms"]:
            args += ["--hpo-terms", ",".join(c["terms"])]
        for k, fn in W["know"].items():
            args += [k, fn]
        t0 = time.time()
        R, _s = W["rep"].build(rk.rep_args(W["rep"], args))
        res["seconds"] = round(time.time() - t0, 1)
    rows = collections.defaultdict(list)
    for cat, v, n in R.rows:
        if v is None or not hasattr(v, "pos"):
            continue
        k = (v.chrom, v.pos, v.ref, v.alt)
        if k in (a, b):
            rows["first" if k == a else "second"].append(cat)
        if cat == "carrier_second_allele":
            rows["listed"].append([list(k), str(n)[:300]])
    v = next((v for v in [r[1] for r in R.rows] if v is not None and getattr(v, "pos", 0) == b[1]), None)
    t = W["spike"][b][7]
    m = re.search(r"(?:^|;)ANN=[^|]*\|([^|]*)", t)
    return dict(res, rows=rows, effect=m.group(1) if m else "", seen=v is not None, status="ok")


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    for o in ("report", "cases", "spike", "knowledge", "out"):
        ap.add_argument("--" + o, required=True)
    ap.add_argument("--background", action="append", required=True)
    ap.add_argument("--split", default="tuning", choices=("tuning", "held-out", "all"))
    ap.add_argument("--no-terms", action="store_true")
    ap.add_argument("--workers", type=int, default=40)
    a = ap.parse_args(argv)
    spike = {}
    for line in rk.read_vcf(a.spike)[1]:
        t = line.rstrip("\n").split("\t")
        spike[(t[0], int(t[1]), t[3], t[4])] = t
    bgs = {}
    for x in a.background:
        name, path = x.split("=", 1)
        h, b = rk.read_vcf(path)
        bgs[name] = (h, b, {(t[0], int(t[1]), t[3], t[4]) for t in (line.split("\t", 5) for line in b)})
    know = {k: os.path.join(a.knowledge, fn) for k, fn in rk.KNOWLEDGE.items()
            if os.path.exists(os.path.join(a.knowledge, fn))}
    ts, why = tests_of(json.load(open(a.cases)), spike, a.split, not a.no_terms)
    print(dict(why))
    with multiprocessing.Pool(a.workers, initializer=init, initargs=(a.report, spike, bgs, know)) as pool:
        out = list(pool.imap_unordered(run_one, ts))
    json.dump(out, open(a.out, "w"))
    ok = [r for r in out if r["status"] == "ok"]
    print(collections.Counter(r["status"] for r in out), "seconds per report", sorted(r["seconds"] for r in ok)[len(ok) // 2])
    shown = [r for r in ok if r["rows"].get("second")]
    print(f"second variant in the findings table: {len(shown)}/{len(ok)}")
    print("  first:", collections.Counter("+".join(sorted(set(r["rows"].get("first", ["(none)"])))) for r in ok).most_common(8))
    print("  second:", collections.Counter("+".join(sorted(set(r["rows"].get("second", ["(none)"])))) for r in ok).most_common(8))
    print("  effect of those not shown:", collections.Counter(r["effect"] for r in ok if r not in shown).most_common(12))


if __name__ == "__main__":
    main()
