#!/usr/bin/env python3
"""Evaluate the PubTator3 variant literature (data/build_pubtator.py) against ClinVar.

Variants: ClinVar GRCh38 VCF records of at most 50 bp with one gene (GENEINFO) and review status >= 1 star,
pathogenic/likely pathogenic (P/LP) or benign/likely benign (B/LB). Each is looked up as the report does: its rsID
(INFO/RS) and, for missense variants, gene:p. in one-letter form from the protein-level ClinVar table
(clinvar_protein.tsv.gz). Reported: the share of P/LP and of B/LB variants with at least one article; and, for the
P/LP variants ClinVar cites PubMed articles for (var_citations.txt), the share of those cited articles that PubTator3
links to the same variant (recall of ClinVar's citations). Full PubTator3 article sets are used (the report's table
keeps the newest 10 PMIDs per key).

    pubtator_eval.py --clinvar clinvar.GRCh38.vcf.gz --protein clinvar_protein.tsv.gz --citations var_citations.txt
        --mutation mutation2pubtator3.gz --mane MANE.summary.txt.gz --hpo-genes phenotype_to_genes.txt
        --report tools/wes_clinical_report/wes_clinical_report.py --build data/build_pubtator.py
"""
import argparse
import collections
import gzip
import importlib.util
import statistics
import time

STARS = {"practice_guideline": 4, "reviewed_by_expert_panel": 3,
         "criteria_provided,_multiple_submitters,_no_conflicts": 2, "criteria_provided,_single_submitter": 1}
PLP = {"Pathogenic", "Likely_pathogenic", "Pathogenic/Likely_pathogenic"}
BLB = {"Benign", "Likely_benign", "Benign/Likely_benign"}


def opener(p):
    return gzip.open(p, "rt", errors="replace") if p.endswith(".gz") else open(p, errors="replace")


def load(path, name):
    spec = importlib.util.spec_from_file_location(name, path)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    for k in ("clinvar", "protein", "citations", "mutation", "mane", "hpo-genes", "report", "build"):
        ap.add_argument("--" + k, required=True)
    ap.add_argument("--limits", type=int, nargs="*", default=[0, 20, 50, 100, 500])
    a = ap.parse_args(argv)
    t0 = time.time()
    rep, bld = load(a.report, "rep"), load(a.build, "bld")
    prot = {}
    with opener(a.protein) as f:
        f.readline()
        for line in f:
            t = line.rstrip("\n").split("\t")
            if len(t) > 6 and t[2] in rep.AA1 and t[3] in rep.AA1:
                prot[t[6]] = f"{t[0]}:p.{rep.AA1[t[2]]}{t[1]}{rep.AA1[t[3]]}"
    var = {}  # ClinVar variation id -> (class, stars, keys)
    with opener(a.clinvar) as f:
        for line in f:
            if line.startswith("#"):
                continue
            _c, _pos, vid, ref, alt, _q, _f, info = line.rstrip("\n").split("\t")[:8]
            if len(ref) > 50 or len(alt) > 50:
                continue
            kv = dict(x.split("=", 1) for x in info.split(";") if "=" in x)
            sig = kv.get("CLNSIG", "")
            cls = "P/LP" if sig in PLP else "B/LB" if sig in BLB else None
            gi, st = kv.get("GENEINFO", ""), STARS.get(kv.get("CLNREVSTAT", ""), 0)
            if not cls or st < 1 or not gi or "|" in gi:
                continue
            keys = ([f"rs{kv['RS']}"] if kv.get("RS") else []) + ([prot[vid]] if vid in prot else [])
            var[vid] = (cls, st, keys)
    raw, _n = bld.variants(a.mutation, bld.gene_symbols(a.mane, a.hpo_genes))
    cites = collections.defaultdict(set)
    with opener(a.citations) as f:
        f.readline()
        for line in f:
            t = line.rstrip("\n").split("\t")
            if len(t) > 5 and t[4] == "PubMed" and t[1] in var:
                cites[t[1]].add(t[5])
    for limit in a.limits:
        keys, cat = bld.drop_catalogues(raw, limit) if limit else (raw, set())
        print(f"== articles with more than {limit or 'any'} variants dropped: {len(cat):,}; {len(keys):,} keys; "
              f"{time.time() - t0:.0f} s")
        report(var, keys, cites)


def report(var, keys, cites):
    for cls in ("P/LP", "B/LB"):
        for lo, label in ((1, ">= 1 star"), (2, ">= 2 stars")):
            vs = [(vid, ks) for vid, (c, st, ks) in var.items() if c == cls and st >= lo]
            hit = [vid for vid, ks in vs if any(k in keys for k in ks)]
            by_rs = sum(1 for vid, ks in vs if ks and ks[0].startswith("rs") and ks[0] in keys)
            n = [len(set().union(*(keys.get(k, set()) for k in ks))) for vid, ks in vs if any(k in keys for k in ks)]
            print(f"{cls} {label}: {len(hit):,}/{len(vs):,} ({100 * len(hit) / max(1, len(vs)):.1f} %) with an article "
                  f"(by rsID {100 * by_rs / max(1, len(vs)):.1f} %); median articles when found "
                  f"{statistics.median(n) if n else 0}")
    rec, tot, vfound, vcited = 0, 0, 0, 0
    for vid, cs in cites.items():
        cls, _st, ks = var[vid]
        if cls != "P/LP":
            continue
        got = set().union(*(keys.get(k, set()) for k in ks)) if ks else set()
        rec += len(cs & got)
        tot += len(cs)
        vcited += 1
        vfound += bool(cs & got)
    print(f"ClinVar-cited articles of P/LP variants: {rec:,}/{tot:,} ({100 * rec / max(1, tot):.1f} %) linked by "
          f"PubTator3 to the same variant; variants with at least one cited article found: {vfound:,}/{vcited:,} "
          f"({100 * vfound / max(1, vcited):.1f} %)")


if __name__ == "__main__":
    main()
