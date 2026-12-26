#!/usr/bin/env python3
"""Benchmark of the report's combined gene ranking (wes_clinical_report rank_genes) on spike-in patients.

cases: one patient per OMIM disease of phenotype.hpoa that phenotype_to_genes.txt links to exactly one gene, with one
    mode of inheritance in phenotype.hpoa (autosomal dominant, autosomal recessive or X-linked) and ClinVar
    pathogenic/likely pathogenic variants of >= 2 stars in that gene for that disease (CLNDISDB), at most 50 bp. The
    patient gets the disease's genotype (dominant: one heterozygous variant; recessive: two different variants,
    heterozygous, or one homozygous if ClinVar has only one; X-linked: hemizygous in a male background) and --terms
    of the disease's phenotype terms (aspect P, drawn at random) plus --noise terms of another disease. Diseases at
    even positions of the sorted list are the tuning half, at odd positions the held-out half. Writes the variants
    as one VCF (sample SPIKE) to annotate with the VCF workflow, and cases.json.
run: each case's variants, taken from the annotated spike VCF without their ClinVar fields (the report must find
    them from the evidence; PS1 already ignores the variant itself), are added to the annotated VCF of a GIAB exome
    (tuning: HG003 male, HG004 female; held out: HG006 male, HG007 female; X-linked cases in the male) and the report
    is built with the patient's HPO terms. A case whose variants the workflow did not keep (off target) is skipped.
    Saves every ranked gene's features and the genes in the order of the report's tables (the earlier ranking).
score: the weights (RANK: phenotype weight w, eps, genotype misfit) are chosen on the tuning half by the share of
    patients with the disease gene first, then in the first five; every method is reported on the held-out half:
    the combined ranking, variant evidence alone, phenotype alone and the report's earlier table order.

    ranking_eval.py cases --clinvar clinvar.GRCh38.vcf.gz --hpoa phenotype.hpoa --hpo-genes phenotype_to_genes.txt
        --out DIR [--terms 5] [--noise 1] [--max 400] [--seed 3]
    ranking_eval.py run --report wes_clinical_report.py --dir DIR --spike annotated_spike.vcf
        --background HG003=a.vcf ... --knowledge DIR [--workers 100]
    ranking_eval.py score --report wes_clinical_report.py --dir DIR
"""
import argparse
import collections
import gzip
import importlib.util
import itertools
import json
import math
import multiprocessing
import os
import random
import re
import resource
import statistics
import tempfile
import time

STARS = {"practice_guideline": 4, "reviewed_by_expert_panel": 3,
         "criteria_provided,_multiple_submitters,_no_conflicts": 2}
MOI_TERMS = {"HP:0000006": "AD", "HP:0000007": "AR", "HP:0001417": "XL", "HP:0001419": "XL", "HP:0001423": "XL"}
PLP = {"Pathogenic", "Likely_pathogenic", "Pathogenic/Likely_pathogenic"}
BACKGROUNDS = {"tuning": ("HG003", "HG004"), "held-out": ("HG006", "HG007")}  # (male, female)
KNOWLEDGE = {"--gencc": "gencc-submissions.tsv", "--constraint": "gnomad.v4.1.constraint_metrics.tsv",
             "--hpo-genes": "phenotype_to_genes.txt", "--hpo-annotations": "phenotype.hpoa",
             "--clingen-dosage": "ClinGen_gene_curation_list_GRCh38.tsv", "--clinvar-protein": "clinvar_protein.tsv.gz",
             "--gene-disease": "gene_disease.tsv", "--mane": "MANE.GRCh38.v1.5.summary.txt.gz",
             "--vcep-rules": "vcep_rules.tsv", "--mave": "mave_evidence.tsv.gz",
             "--gnomad-coverage": "gnomad_exome_coverage.tsv", "--pext": "gnomad_pext.tsv",
             "--uniprot-features": "uniprot_features.tsv.gz", "--collins-dosage":
             "Collins_rCNV_2022.dosage_sensitivity_scores.tsv.gz", "--utr-models": "utr_models.tsv.gz",
             "--clinvar-truncation": "clinvar_truncation.tsv.gz"}
GRID = {"w": (0.5, 1, 2, 3, 4, 6), "eps": (0.01, 0.03, 0.05, 0.1, 0.2), "misfit": (0.01, 0.03, 0.1, 0.3, 1.0)}


def opener(p):
    return gzip.open(p, "rt") if p.endswith(".gz") else open(p)


def load_report(path):
    spec = importlib.util.spec_from_file_location("wes_clinical_report", path)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


# ------------------------------------------------------------------------------------------------ cases
def cases(a):
    rng = random.Random(a.seed)
    dis_genes, names = collections.defaultdict(set), {}
    with open(a.hpo_genes) as f:
        f.readline()
        for line in f:
            t = line.rstrip("\n").split("\t")
            if len(t) > 4 and t[4].startswith("OMIM:"):
                dis_genes[t[4]].add(t[3])
    terms, moi = collections.defaultdict(set), collections.defaultdict(set)
    with open(a.hpoa) as f:
        for line in f:
            if line.startswith("#") or line.startswith("database_id"):
                continue
            t = line.rstrip("\n").split("\t")
            if not t[0].startswith("OMIM:") or t[2] == "NOT":
                continue
            names[t[0]] = t[1]
            if t[10] == "P":
                terms[t[0]].add(t[3])
            elif t[10] == "I" and t[3] in MOI_TERMS:
                moi[t[0]].add(MOI_TERMS[t[3]])
    ok = {d for d in terms if len(dis_genes.get(d, ())) == 1 and len(moi.get(d, ())) == 1 and len(terms[d]) >= 3}
    by_dis = collections.defaultdict(list)
    with opener(a.clinvar) as f:
        for line in f:
            if line.startswith("#"):
                continue
            c, pos, vid, ref, alt, _q, _f, info = line.rstrip("\n").split("\t")[:8]
            if c not in [str(i) for i in range(1, 23)] + ["X"] or len(ref) > 50 or len(alt) > 50 or alt == ".":
                continue
            kv = dict(x.split("=", 1) for x in info.split(";") if "=" in x)
            if kv.get("CLNSIG") not in PLP or STARS.get(kv.get("CLNREVSTAT", ""), 0) < 2:
                continue
            gi = kv.get("GENEINFO", "")
            if not gi or "|" in gi:
                continue
            gene = gi.split(":")[0]
            for d in set(re.findall(r"OMIM:\d{6}", kv.get("CLNDISDB", ""))):
                if d in ok and gene in dis_genes[d]:
                    by_dis[d].append((c, int(pos), ref, alt))
    out, spike = [], set()
    all_d = sorted(by_dis)
    for k, d in enumerate(all_d):
        vs = sorted(set(by_dis[d]))
        m = next(iter(moi[d]))
        if m == "AR":
            pick = rng.sample(vs, 2) if len(vs) >= 2 else vs[:1]
            gt = "comphet" if len(pick) == 2 else "hom"
        else:
            pick, gt = [rng.choice(vs)], ("hemi" if m == "XL" else "het")
        if m == "XL" and pick[0][0] != "X":
            continue
        tt = sorted(terms[d])
        pt = rng.sample(tt, min(a.terms, len(tt)))
        other = rng.choice([x for x in all_d if x != d])
        pt += rng.sample(sorted(terms[other]), min(a.noise, len(terms[other])))
        out.append({"id": d, "name": names.get(d, ""), "gene": next(iter(dis_genes[d])), "moi": m, "genotype": gt,
                    "variants": [list(v) for v in pick], "terms": pt, "split": "tuning" if k % 2 == 0 else "held-out"})
        spike.update(pick)
    per = collections.defaultdict(list)
    for c in out:
        per[c["split"]].append(c)
    out = [c for s in per for c in (per[s] if len(per[s]) <= a.max else rng.sample(per[s], a.max))]
    keep = {tuple(v) for c in out for v in c["variants"]}
    write_spike(a.out, keep, out)
    n = collections.Counter((c["split"], c["moi"], c["genotype"]) for c in out)
    print(f"{len(ok)} single-gene OMIM diseases with one inheritance mode; {len(by_dis)} with ClinVar >= 2-star P/LP "
          f"variants; {len(out)} cases, {len(keep)} variants")
    for k in sorted(n):
        print("  ", k, n[k])


def write_spike(outdir, keep, out):
    os.makedirs(outdir, exist_ok=True)
    with open(os.path.join(outdir, "spike.vcf"), "w") as f:
        f.write("##fileformat=VCFv4.2\n##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Depth\">\n"
                "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n"
                "##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Depth\">\n"
                "##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"Allelic depths\">\n"
                + "".join(f"##contig=<ID={c}>\n" for c in [str(i) for i in range(1, 23)] + ["X"])
                + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSPIKE\n")
        order = {str(i): i for i in range(1, 23)} | {"X": 23}
        for c, pos, ref, alt in sorted(keep, key=lambda v: (order[v[0]], v[1])):
            f.write(f"{c}\t{pos}\t.\t{ref}\t{alt}\t500\tPASS\tDP=60\tGT:DP:AD\t0/1:60:30,30\n")
    json.dump(out, open(os.path.join(outdir, "cases.json"), "w"), indent=0)


def phenopackets(a):
    """Published patients of phenopacket-store: observed HPO terms, causal variants (GRCh38 VCF records) and their
    allelic state. Diseases (OMIM) at even positions of the sorted list are the tuning half; at most --per-disease
    patients per disease (drawn at random), so that a few large cohorts do not dominate."""
    rng = random.Random(a.seed)
    moi = collections.defaultdict(set)
    with open(a.hpoa) as f:
        for line in f:
            t = line.rstrip("\n").split("\t")
            if len(t) > 10 and t[10] == "I" and t[3] in MOI_TERMS and t[2] != "NOT":
                moi[t[0]].add(MOI_TERMS[t[3]])
    chroms = [str(i) for i in range(1, 23)] + ["X"]
    by_dis, skipped = collections.defaultdict(list), collections.Counter()
    for dp, _d, fs in os.walk(a.phenopackets):
        for fn in sorted(fs):
            if not fn.endswith(".json"):
                continue
            p = json.load(open(os.path.join(dp, fn)))
            terms = sorted({x["type"]["id"] for x in p.get("phenotypicFeatures", []) if not x.get("excluded")})
            its = p.get("interpretations", [])
            gis = [g for it in its for g in it.get("diagnosis", {}).get("genomicInterpretations", [])]
            dis = {it.get("diagnosis", {}).get("disease", {}).get("id", "") for it in its}
            vs, genes = [], set()
            for g in gis:
                vd = g.get("variantInterpretation", {}).get("variationDescriptor", {})
                r = vd.get("vcfRecord")
                if not r:
                    vs = None
                    break
                genes.add(vd.get("geneContext", {}).get("symbol", ""))
                vs.append(([r["chrom"].replace("chr", ""), int(r["pos"]), r["ref"], r["alt"]],
                           vd.get("allelicState", {}).get("label", "")))
            d0 = next(iter(dis)) if len(dis) == 1 else ""
            why = ("no observed terms" if not terms else "not one OMIM disease" if not d0.startswith("OMIM:") else
                   "variant without a VCF record" if not vs else "not one gene" if len(genes) != 1 else
                   "variant over 50 bp" if any(len(v[2]) > 50 or len(v[3]) > 50 for v, _s in vs) else
                   "chromosome" if any(v[0] not in chroms for v, _s in vs) else "")
            if why:
                skipped[why] += 1
                continue
            states = [st for _v, st in vs]
            gt = ("hemi" if "hemizygous" in states else "hom" if states == ["homozygous"] else
                  "comphet" if len(vs) >= 2 else "het")
            m = moi.get(d0, set())
            by_dis[d0].append({"id": p["id"], "disease": d0, "gene": genes.pop(), "genotype": gt,
                               "moi": next(iter(m)) if len(m) == 1 else ("XL" if gt == "hemi" else "other"),
                               "variants": [v for v, _s in vs][:2], "terms": terms})
    out = []
    for k, d in enumerate(sorted(by_dis)):
        ps = by_dis[d]
        for c in (ps if len(ps) <= a.per_disease else rng.sample(ps, a.per_disease)):
            c["split"] = "tuning" if k % 2 == 0 else "held-out"
            out.append(c)
    keep = {tuple(v) for c in out for v in c["variants"]}
    write_spike(a.out, keep, out)
    print(f"{sum(len(v) for v in by_dis.values())} usable phenopackets of {len(by_dis)} OMIM diseases; skipped "
          f"{dict(skipped)}; {len(out)} cases (at most {a.per_disease} per disease), {len(keep)} variants")
    for k, n in sorted(collections.Counter((c["split"], c["moi"], c["genotype"]) for c in out).items()):
        print("  ", k, n)


# ------------------------------------------------------------------------------------------------ run
def read_vcf(path):
    head, body = [], []
    with opener(path) as f:
        for line in f:
            (head if line.startswith("#") else body).append(line)
    return head, body


def strip_clinvar(line):
    t = line.rstrip("\n").split("\t")
    t[7] = ";".join(x for x in t[7].split(";") if not x.startswith(("CLN", "ALLELEID", "RS=")))
    return t


GT = {"het": ("0/1", "30,30"), "hom": ("1/1", "0,60"), "hemi": ("1/1", "0,60"), "comphet": ("0/1", "30,30")}


def spike_line(t, gt, sample_cols):
    """Annotated spike record with the case genotype in the background's FORMAT (GT:DP:AD written; the rest '.')."""
    fmt = t[8].split(":")
    g, ad = GT[gt]
    vals = {"GT": g, "DP": "60", "AD": ad, "RO": ad.split(",")[0], "AO": ad.split(",")[1]}
    return "\t".join(t[:8] + [t[8], ":".join(vals.get(k, ".") for k in fmt)] + ["."] * (sample_cols - 1)) + "\n"


W = {}


def init_worker(report, spike, bgs, know):
    W["rep"] = load_report(report)
    W["spike"] = spike
    W["bg"] = bgs
    W["know"] = know


def run_case(c):
    rep = W["rep"]
    male, female = BACKGROUNDS[c["split"]]
    bg = male if c["genotype"] == "hemi" or c["moi"] == "XL" or int(c.get("disease", c["id"])[5:]) % 2 else female
    head, body, keys = W["bg"][bg]
    recs = [W["spike"].get(tuple(v)) for v in c["variants"]]
    res = {"id": c["id"], "split": c["split"], "gene": c["gene"], "moi": c["moi"], "genotype": c["genotype"],
           "background": bg}
    if any(r is None for r in recs):
        res["status"] = "not kept by the workflow (off target or filtered)"
        return res
    if any((r[0], r[1], r[3], r[4]) in keys for r in recs):
        res["status"] = "already in the background"
        return res
    ncol = len(head[-1].rstrip("\n").split("\t")) - 9
    d = tempfile.mkdtemp()
    vcf = os.path.join(d, "case.vcf")
    with open(vcf, "w") as f:
        f.writelines(head)
        f.writelines(body)
        for r in recs:
            f.write(spike_line(list(r), "het" if c["genotype"] == "comphet" else c["genotype"], ncol))
    args = ["--vcf", vcf, "--hpo-terms", ",".join(c["terms"]), "--html", os.path.join(d, "r.html"),
            "--tsv", os.path.join(d, "r.tsv")]
    for k, fn in W["know"].items():
        args += [k, fn]
    t0 = time.time()
    ap = rep_args(rep, args)
    R, _s = rep.build(ap)
    res["seconds"] = round(time.time() - t0, 1)
    res["max_rss_mb"] = round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024)
    res["features"] = {g: {"entries": f["entries"], "recessive_only": f["recessive_only"],
                           "phenotype": f["phenotype"]} for g, f in R.rank_features.items()}
    seen = []
    for cat, v, n in R.rows:
        if cat in ("diagnostic", "pathogenic_review", "candidate", "candidate_inheritance_not_met", "de_novo",
                   "de_novo_possible", "carrier", "acmg_sf_reportable"):
            g = v.gene if v is not None else n[0]
            if cat.startswith("candidate"):
                g = next((x for x in rep.genes_of(v)[:3] if x in R.rank_features), v.gene)
            if g not in seen:
                seen.append(g)
    res["table_order"] = seen
    res["status"] = "ok"
    for fn in os.listdir(d):
        os.remove(os.path.join(d, fn))
    os.rmdir(d)
    return res


def rep_args(rep, argv):
    """The report's argparse namespace for argv (main() parses and writes files; build() is called directly)."""
    captured = {}
    orig = rep.build

    def grab(ns):
        captured["ns"] = ns
        raise SystemExit(0)
    rep.build = grab
    try:
        rep.main(argv)
    except SystemExit:
        pass
    finally:
        rep.build = orig
    return captured["ns"]


def run(a):
    cs = json.load(open(os.path.join(a.dir, "cases.json")))
    sh, sb = read_vcf(a.spike)
    spike = {}
    for line in sb:
        t = strip_clinvar(line)
        spike[(t[0], int(t[1]), t[3], t[4])] = t
    bgs = {}
    for x in a.background:
        name, path = x.split("=", 1)
        h, b = read_vcf(path)
        bgs[name] = (h, b, {(t[0], int(t[1]), t[3], t[4]) for t in (line.split("\t", 5) for line in b)})
    know = {k: os.path.join(a.knowledge, fn) for k, fn in KNOWLEDGE.items() if os.path.exists(os.path.join(a.knowledge, fn))}
    print(f"{len(cs)} cases; {len(spike)} annotated spike records; backgrounds {sorted(bgs)}; knowledge {len(know)} files")
    t0 = time.time()
    out = []
    with multiprocessing.Pool(a.workers, initializer=init_worker, initargs=(a.report, spike, bgs, know)) as pool:
        for k, r in enumerate(pool.imap_unordered(run_case, cs), 1):
            out.append(r)
            if k % 50 == 0:
                print(f"  {k}/{len(cs)} cases, {time.time() - t0:.0f} s", flush=True)
    json.dump(out, open(os.path.join(a.dir, "results.json"), "w"))
    print(collections.Counter(r["status"] for r in out))


# ------------------------------------------------------------------------------------------------ score
def ranks(res, rep, method, p=None):
    """Rank of the disease gene (1 = first; None = not among the ranked genes) per case."""
    out = []
    for r in res:
        f, g = r["features"], r["gene"]
        if g not in f:
            out.append(None)
            continue
        if method == "combined":
            order = [x for _s, x in rep.rank_genes(f, p)]
        elif method == "variant":
            order = [x for _s, x in sorted(((math.log(rep.rank_parts(v, p)[0]), x) for x, v in f.items()),
                                           key=lambda y: (-y[0], y[1]))]
        elif method == "phenotype":
            order = [x for _k, x in sorted((((v["phenotype"] or 0, rep.rank_parts(v, p)[0]), x) for x, v in f.items()),
                                           key=lambda y: (-y[0][0], -y[0][1], y[1]))]
        else:  # the report's tables in reading order
            order = r["table_order"]
        out.append(order.index(g) + 1 if g in order else None)
    return out


def summary(rk):
    n = len(rk)
    top = lambda k: sum(1 for x in rk if x is not None and x <= k)
    found = [x for x in rk if x is not None]
    return {"n": n, "top1": top(1), "top5": top(5), "top10": top(10), "ranked": len(found),
            "median_rank": statistics.median(found) if found else None}


def fmt(s):
    n = s["n"] or 1
    return (f"top 1 {s['top1']}/{s['n']} ({100 * s['top1'] / n:.1f}%), top 5 {100 * s['top5'] / n:.1f}%, "
            f"top 10 {100 * s['top10'] / n:.1f}%, gene ranked at all {100 * s['ranked'] / n:.1f}%, median rank "
            f"{s['median_rank']}")


def score(a):
    rep = load_report(a.report)
    res = [r for r in json.load(open(os.path.join(a.dir, "results.json"))) if r["status"] == "ok"]
    allr = json.load(open(os.path.join(a.dir, "results.json")))
    print("cases:", collections.Counter((r["split"], r["status"]) for r in allr))
    tune = [r for r in res if r["split"] == "tuning"]
    held = [r for r in res if r["split"] == "held-out"]
    best = None
    for w, eps, mis in itertools.product(GRID["w"], GRID["eps"], GRID["misfit"]):
        p = {"w": w, "eps": eps, "misfit": mis, "lowconf": rep.RANK.get("lowconf", 1.0)}
        s = summary(ranks(tune, rep, "combined", p))
        key = (s["top1"], s["top5"], s["top10"])
        if best is None or key > best[0]:
            best = (key, p)
    p = best[1]
    print(f"chosen on the tuning half: {p} (report default {rep.RANK})")
    for part, rs in (("tuning", tune), ("held-out", held)):  # the figures the report quotes and releases are compared by
        print(f"report's own weights, {part}: {fmt(summary(ranks(rs, rep, 'combined', rep.RANK)))}")
    for part, rs in (("tuning", tune), ("held-out", held)):
        print(f"== {part}: {len(rs)} patients")
        for m in ("combined", "variant", "phenotype", "table"):
            print(f"  {m:10s} {fmt(summary(ranks(rs, rep, m, p)))}")
        for moi in ("AD", "AR", "XL", "other"):
            sub = [r for r in rs if r["moi"] == moi]
            if sub:
                print(f"  combined, {moi} ({len(sub)}): {fmt(summary(ranks(sub, rep, 'combined', p)))}")
    lc = sum(1 for r in res if any(len(e) > 3 and e[3] for e in r["features"].get(r["gene"], {}).get("entries", [])))
    print(f"low-confidence calls (report 0.35): the disease gene's own call low confidence in {lc} cases")
    for part, rs in (("tuning", tune), ("held-out", held)):
        for f in sorted({1.0, rep.RANK.get("lowconf", 1.0), 0.1}, reverse=True):
            print(f"  {part}, low-confidence factor {f:g}: {fmt(summary(ranks(rs, rep, 'combined', dict(p, lowconf=f))))}")
    secs = [r["seconds"] for r in res]
    print(f"report time per case: median {statistics.median(secs):.0f} s (max {max(secs):.0f} s); peak memory per "
          f"worker max {max(r['max_rss_mb'] for r in res)} MB")


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    c = sub.add_parser("cases")
    c.add_argument("--clinvar", required=True)
    c.add_argument("--hpoa", required=True)
    c.add_argument("--hpo-genes", required=True)
    c.add_argument("--out", required=True)
    c.add_argument("--terms", type=int, default=5)
    c.add_argument("--noise", type=int, default=1)
    c.add_argument("--max", type=int, default=400)
    c.add_argument("--seed", type=int, default=3)
    q = sub.add_parser("phenopackets")
    q.add_argument("--phenopackets", required=True)
    q.add_argument("--hpoa", required=True)
    q.add_argument("--out", required=True)
    q.add_argument("--per-disease", type=int, default=5)
    q.add_argument("--seed", type=int, default=3)
    r = sub.add_parser("run")
    r.add_argument("--report", required=True)
    r.add_argument("--dir", required=True)
    r.add_argument("--spike", required=True)
    r.add_argument("--background", action="append", required=True)
    r.add_argument("--knowledge", required=True)
    r.add_argument("--workers", type=int, default=40)
    s = sub.add_parser("score")
    s.add_argument("--report", required=True)
    s.add_argument("--dir", required=True)
    a = ap.parse_args(argv)
    {"cases": cases, "phenopackets": phenopackets, "run": run, "score": score}[a.cmd](a)


if __name__ == "__main__":
    main()
