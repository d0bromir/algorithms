#!/usr/bin/env python3
"""Scores the planted family of ROADMAP item 56 against its rule.

    family_eval.py --state run/state.json --calls DIR --reports DIR [--fingerprints DIR]

--calls: CHILD.vcf, MOTHER.vcf, FATHER.vcf (raw calls); --reports: findings tables of the child: kabuki.tsv (from the
FASTQ workflow), cf.tsv and mcad.tsv (the report job again with those terms), noparents.tsv (without the parents);
--fingerprints: MOTHER.tsv and FATHER.tsv of wes_identity. Conditions 1 to 5 of the rule, one line each."""
import argparse
import csv
import json
import os
import sys

PLANTED = {  # (chrom, pos, ref, alt): gene, genotypes of child, mother, father
    ("12", 49052961, "G", "A"): ("KMT2D", "0/1", "0/0", "0/0"),
    ("7", 117559590, "ATCT", "A"): ("CFTR", "0/1", "0/1", "0/0"),
    ("7", 117642566, "G", "A"): ("CFTR", "0/1", "0/0", "0/1"),
    ("1", 75761161, "A", "G"): ("ACADM", "1/1", "0/1", "0/1"),
}
WHO = ("CHILD", "MOTHER", "FATHER")
INPUTS = [f"{w}: {x}" for w in ("Mother", "Father") for x in ("variant calls (VCF)", "aligned reads (BAM)", "CNV per-target ratios")]
IGL = ("22", 22_000_000, 23_300_000)  # immunoglobulin lambda


def trim(pos, ref, alt):
    """the shortest writing of an allele: bases shared at the end, then at the start, removed (one kept for indels)"""
    while len(ref) > 1 and len(alt) > 1 and ref[-1] == alt[-1]:
        ref, alt = ref[:-1], alt[:-1]
    while len(ref) > 1 and len(alt) > 1 and ref[0] == alt[0]:
        pos, ref, alt = pos + 1, ref[1:], alt[1:]
    return pos, ref, alt


def genotypes(vcf):
    """{planted variant: genotype} of a one-sample VCF (0/0 when not called)"""
    out = dict.fromkeys(PLANTED, "0/0")
    for line in open(vcf):
        if line[0] == "#":
            continue
        t = line.rstrip("\n").split("\t")
        gt = t[9].split(":")[0].replace("|", "/").split("/")
        for i, alt in enumerate(t[4].split(","), 1):
            k = (t[0], *trim(int(t[1]), t[3], alt))
            if k in out and str(i) in gt:
                out[k] = "1/1" if gt.count(str(i)) == 2 else "0/1"
    return out


def rows(p):
    with open(p, encoding="utf-8") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def of(rs, key, cats=None):
    return [r for r in rs if r["pos"] and (r["chrom"], int(r["pos"]), r["ref"], r["alt"]) == key and (not cats or r["category"] in cats)]


def rank(rs, gene):
    r = [x for x in rs if x["category"] == "ranked_gene" and x["gene"] == gene]
    return next((int(w[5:]) for w in r[0].values() if w and w.startswith("rank ") and w[5:].isdigit()), None) if r else None


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    for x in ("state", "calls", "reports"):
        ap.add_argument("--" + x, required=True)
    ap.add_argument("--fingerprints")
    a = ap.parse_args(argv)
    st = {s["name"]: s for s in json.load(open(a.state))["samples"].values()}
    ok = {}
    c = st["CHILD"]["inputs"]
    ok[1] = all(st[w].get("failed_steps") == [] for w in WHO) and all(k in c for k in INPUTS) and c["Affected parents"] == "none" \
        and bool(c.get("Patient phenotype (HPO terms)")) and bool(c.get("Panels to apply"))
    print("1 jobs and inputs:", {w: (st[w].get("failed_steps"), st[w].get("hours")) for w in WHO}, "parental inputs", sum(k in c for k in INPUTS))
    g = {w: genotypes(os.path.join(a.calls, w + ".vcf")) for w in WHO}
    good = 0
    for k, (gene, *want) in PLANTED.items():
        got = [g[w][k] for w in WHO]
        good += sum(x == y for x, y in zip(got, want))
        print("2  ", gene, k, "child/mother/father", got, "expected", list(want))
    ok[2] = good == 12
    R = {n: rows(os.path.join(a.reports, n + ".tsv")) for n in ("kabuki", "cf", "mcad", "noparents")}
    kmt, f508, w1282, mcad = PLANTED
    show = lambda n, k: [(r["category"], r["genotype"], r["acmg_class"], r["acmg_codes"], r["note"][:260]) for r in of(R[n], k)]
    for n, k in (("kabuki", kmt), ("cf", f508), ("cf", w1282), ("mcad", mcad), ("noparents", kmt), ("noparents", f508), ("noparents", w1282), ("noparents", mcad)):
        print("3  ", n, PLANTED[k][0], k[1], *show(n, k), sep="\n        ")
    dn = of(R["kabuki"], kmt, {"de_novo"})
    diag = {k: of(R[n], k, {"diagnostic"}) for n, k in (("cf", f508), ("cf", w1282), ("mcad", mcad))}
    text = lambda k: " ".join(r["note"].lower() for r in diag[k])
    ok[3] = (bool(dn) and any(r["acmg_class"].lower() in ("pathogenic", "likely pathogenic", "p", "lp") for r in of(R["kabuki"], kmt))
             and all(diag.values()) and "mother" in text(f508) and "father" in text(w1282)
             and "trans" in text(f508) and "trans" in text(w1282) and "both parents" in text(mcad) and all(r["genotype"].replace("|", "/") in ("1/1", "hom") for r in diag[mcad]))
    rk = {n: rank(R[n], gene) for n, gene in (("kabuki", "KMT2D"), ("cf", "CFTR"), ("mcad", "ACADM"))}
    print("4 ranks with the disease's terms", rk, "| without the parents (Kabuki terms):", rank(R["noparents"], "KMT2D"))
    ok[4] = all(x and x <= 3 for x in rk.values())
    k = R["kabuki"]
    rel = [r["note"] or r["gene"] for r in k if r["category"] == "sample_relative"]
    upd = [r for r in k if r["category"] == "upd"]
    cnv = [r for r in k if r["category"].startswith("cnv_") and r["category"] != "cnv_low_confidence" and "de novo" in r["note"].lower()
           and not (r["chrom"] == IGL[0] and IGL[1] < int(r["pos"]) < IGL[2])]
    print("5 relatives:", rel, "| UPD rows:", len(upd), "| de novo CNVs outside IGL:", [(r["category"], r["chrom"], r["pos"], r["note"][:120]) for r in cnv])
    unrelated = None
    if a.fingerprints:
        sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "tools", "wes_identity"))
        import wes_identity as wi
        fp = [wi.read_fingerprint(os.path.join(a.fingerprints, w + ".tsv"))[1] for w in ("MOTHER", "FATHER")]
        phi, n = wi.kinship(*fp)
        unrelated = wi.relation(phi) == "unrelated"
        print(f"  mother and father: kinship {phi:.3f} at {n} sites, {wi.relation(phi)}")
    ok[5] = sum("first-degree" in x for x in rel) == 2 and bool(unrelated) and not upd and not cnv
    print("  de novo rows:", [(r["category"], r["gene"], r["pos"], r["genotype"], r["alt_fraction"]) for r in k if r["category"].startswith("de_novo")])
    print("  (parentage: read the report's trio section)")
    print("conditions:", {k: "holds" if v else "FAILS" for k, v in ok.items()})
    return ok


if __name__ == "__main__":
    main()
