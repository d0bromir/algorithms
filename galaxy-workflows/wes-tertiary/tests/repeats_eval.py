#!/usr/bin/env python3
"""Evaluate repeat sizing from exomes (ExpansionHunter 5 with the gnomAD repeat definitions) and set each status.

Exomes: the GIAB exomes of the workflow's own kit (IDT, 2x151 bp; --giab: ExpansionHunter JSONs with
tools/wes_repeats/data/repeat_catalog.grch38.json). The 1000 Genomes exomes (76-101 bp reads, 2010-2012) are not
used: a repeat longer than the read cannot be spanned, so they do not represent current exomes.
Truth: gnomAD v3.1.3's ExpansionHunter genotypes (--gnomad, CC0) of the PCR-free genomes of NA12891 and NA12892 (HG001's
parents, the GIAB exomes with a gnomAD genome; same repeat definitions), and HG001's Mendelian consistency with them.
A repeat is
* assessable: typed in all but at most one GIAB exome, no parent's exome genotype more than one unit from the
  genome's (at least one compared), and no Mendelian error in HG001 (each allele within one unit of an allele of
  each parent);
* screened: also with STRchive ranges on the same region, at most 0.5 % of gnomAD's alleles in the pathogenic
  range (ranges that fit the counts), and simulated expansions (--simulation, tests/repeats_simulate.py) flagged in
  >= 3 of 4 in the tuning backgrounds HG003 and HG006 (larger allele above the flag threshold, or reads inside the
  repeat); the NA12892 background is held out;
* sizes only: assessable but not screened; not assessable: the rest.

    repeats_eval.py --giab DIR --gnomad gnomAD_STR_genotypes.tsv.gz --loci repeat_loci.tsv --simulation simulate.json
        --out repeats_eval.json
"""
import argparse
import collections
import glob
import gzip
import json
import os
import re

PARENTS = ("NA12891", "NA12892")


def parse_eh(path):
    out = {}
    for _loc, v in json.load(open(path)).get("LocusResults", {}).items():
        for vid, var in v.get("Variants", {}).items():
            g = var.get("Genotype")
            sp = sum(int(b) for _a, b in re.findall(r"\((\d+), (\d+)\)", var.get("CountsOfSpanningReads", "") or ""))
            out[vid] = (sorted(int(x) for x in g.split("/")) if g else None, sp)
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    for k in ("giab", "gnomad", "loci", "simulation", "out"):
        ap.add_argument("--" + k, required=True)
    a = ap.parse_args(argv)
    ex = {os.path.basename(p)[:-5]: parse_eh(p) for p in glob.glob(os.path.join(a.giab, "*.json"))}
    gn = collections.defaultdict(dict)
    with gzip.open(a.gnomad, "rt") as f:
        ix = {h: i for i, h in enumerate(f.readline().rstrip("\n").split("\t"))}
        for line in f:
            t = line.rstrip("\n").split("\t")
            sid = t[ix["PublicSampleId"]] if len(t) > ix["PublicSampleId"] else ""
            if sid in PARENTS and t[ix["Allele1"]].isdigit():
                al = [int(t[ix["Allele1"]])] + ([int(t[ix["Allele2"]])] if t[ix["Allele2"]].isdigit() else [])
                gn[sid][t[ix["Id"]]] = (sorted(al), t[ix["Filter"]])
    loci = {}
    for l in open(a.loci):
        if l.startswith("#"):
            continue
        t = l.rstrip("\n").split("\t")
        loci[t[0]] = {"gene": t[2], "nmax": t[5], "pmin": t[6], "flag": t[7], "validation": t[9]}
    sim = collections.defaultdict(list)
    if os.path.exists(a.simulation):
        for b, vid, _g, _pmin, _size, big, _gt, _ci, irr in json.load(open(a.simulation)):
            fl = loci.get(vid, {}).get("flag")
            hit = (big is not None and fl not in ("", None) and big > int(fl)) or irr > 0
            sim[(vid, b in ("HG003", "HG006"))].append(hit)
    rows = []
    for vid, m in sorted(loci.items()):
        typed = sum(1 for s in ex.values() if (s.get(vid) or (None,))[0])
        par = []
        for p in PARENTS:
            e, g = (ex.get(p, {}).get(vid) or (None,))[0], (gn[p].get(vid) or (None,))[0]
            par.append(None if not e or not g or len(e) != len(g) else all(abs(x - y) <= 1 for x, y in zip(e, g)))
        child = (ex.get("HG001", {}).get(vid) or (None,))[0]
        mom, dad = (ex.get("NA12892", {}).get(vid) or (None,))[0], (ex.get("NA12891", {}).get(vid) or (None,))[0]
        mend = None
        if child and mom and dad and len(child) == 2:
            fits = lambda c, pa: any(abs(c - x) <= 1 for x in pa)
            mend = (fits(child[0], mom) and fits(child[1], dad)) or (fits(child[0], dad) and fits(child[1], mom))
        # few exomes have a genome truth: no observed disagreement, at least one parent confirmed, no Mendelian error
        assess = typed >= len(ex) - 1 and False not in par and True in par and mend is not False
        m_path = re.search(r"([\d.]+) % in the pathogenic range", m["validation"] or "")
        ranges_ok = m["pmin"] not in ("", None) and m_path is not None and float(m_path.group(1)) <= 0.5
        s_t, s_h = sim.get((vid, True), []), sim.get((vid, False), [])
        flagged = len(s_t) >= 2 and sum(s_t) >= 0.75 * len(s_t)
        status = "screened" if assess and ranges_ok and flagged else ("sizes only" if assess else "not assessable")
        rows.append({"variant": vid, "gene": m["gene"], "status": status, "giab_typed": f"{typed}/{len(ex)}",
                     "parents_vs_genome": par, "mendelian": mend, "ranges": ranges_ok,
                     "simulated_tuning": f"{sum(s_t)}/{len(s_t)}", "simulated_held_out": f"{sum(s_h)}/{len(s_h)}",
                     "flag_above": m["flag"], "pathogenic_min": m["pmin"]})
    show = [r for r in rows if r["status"] != "not assessable" or r["giab_typed"].split("/")[0] not in ("0", "1")]
    print("repeat          status          GIAB typed | parents vs genome | HG001 Mendelian | ranges fit | "
          "simulated flagged (tuning; held-out)")
    for r in sorted(show, key=lambda r: ({"screened": 0, "sizes only": 1}.get(r["status"], 2), r["variant"])):
        print(f"{r['variant']:15s} {r['status']:15s} {r['giab_typed']:>5s} | {r['parents_vs_genome']} | {r['mendelian']} "
              f"| {r['ranges']} | {r['simulated_tuning']}; {r['simulated_held_out']}")
    c = collections.Counter(r["status"] for r in rows)
    pv = [x for r in rows if r["status"] != "not assessable" for x in r["parents_vs_genome"] if x is not None]
    allpv = [x for r in rows if r["giab_typed"].split("/")[0] not in ("0", "1") for x in r["parents_vs_genome"] if x is not None]
    print(f"status: {dict(c)}; typed repeats with both a parent's exome and genome genotype: {sum(allpv)}/{len(allpv)} "
          "within one unit")
    scr = [r for r in rows if r["status"] == "screened"]
    h = [tuple(map(int, r["simulated_held_out"].split("/"))) for r in scr]
    print(f"screened repeats, simulated expansions in the held-out background: {sum(x for x, _ in h)}/"
          f"{sum(y for _, y in h)} flagged")
    json.dump(rows, open(a.out, "w"), indent=1)


if __name__ == "__main__":
    main()
