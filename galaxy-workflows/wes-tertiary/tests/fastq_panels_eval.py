#!/usr/bin/env python3
"""ROADMAP item 30: laboratory references from FASTQ runs, scored by the rules fixed beforehand.

    fastq_panels_eval.py DRAGEN_RESULTS FASTQ_DRAGEN_REFS FASTQ_FASTQ_REFS [--samples L1,L2,...]

Each directory holds the findings TSVs (<sample>.tsv) of one configuration:
  A  the DRAGEN-based reports (DRAGEN BAMs and calls, references from the DRAGEN BAMs; run_dragen.py),
  B  the FASTQ reports with the DRAGEN-based references (run_fastq.py),
  C  the FASTQ reports with references from the other FASTQ runs (run_dragen.py --from-fastq).
Adopt C if (1) the median number of low-confidence CNVs per exome falls by at least half from B, (2) the
high-confidence CNVs shared with A do not fall in total, (3) no finding of the kinds below that B shares with A is lost
in C, and (4) the candidates not in A do not rise in total.

Findings of rule 3: candidates, diagnostic and pathogenic-review findings, ACMG secondary findings to review, ClinVar
associations classed pathogenic or likely pathogenic (not conflicting), and high-confidence CNVs. Small variants match
on chromosome, position, REF and ALT; CNVs on chromosome and type with a reciprocal overlap of at least 50 %.
"""
import argparse
import csv
import os
import re
import statistics
import sys

csv.field_size_limit(sys.maxsize)
KEY_CATS = ("candidate", "diagnostic", "pathogenic_review", "acmg_sf_review")


def load(path):
    with open(path) as f:
        rows = [r for r in csv.DictReader((x for x in f if not x.startswith("##")), delimiter="\t")]
    return [r for r in rows if r.get("category") and r["category"] != "category"]


def is_cnv_high(r):
    return r["category"].startswith("cnv_") and r["category"] != "cnv_low_confidence"


def is_clinvar_plp(r):
    c = r.get("clinvar", "")
    return r["category"] == "clinvar_association" and "athogenic" in c and "onflicting" not in c


def cnv_of(r):
    m = re.search(r"end (\d+)", r.get("note", ""))
    end = int(m.group(1)) if m else int(r["pos"])
    kind = "DEL" if "DEL" in (r.get("alt", "") + r.get("genotype", "")) else "DUP"
    return r["chrom"], kind, int(r["pos"]), end


def cnv_match(x, ys):
    c, k, s, e = x
    for c2, k2, s2, e2 in ys:
        if c == c2 and k == k2:
            ov = min(e, e2) - max(s, s2)
            if ov > 0 and ov >= 0.5 * (e - s) and ov >= 0.5 * (e2 - s2):
                return True
    return False


def small_key(r):
    return r["category"], r["chrom"], r["pos"], r["ref"], r["alt"]


def key_findings(rows):
    """{label: row} of the findings of rule 3 (CNVs as ('cnv', chrom, type, start, end))"""
    out = {}
    for r in rows:
        if r["category"] in KEY_CATS or is_clinvar_plp(r):
            out[small_key(r)] = r
        elif is_cnv_high(r):
            out[("cnv",) + cnv_of(r)] = r
    return out


def shared(x, y):
    """keys of x also found in y (CNVs by overlap)"""
    ycnv = [k[1:] for k in y if k[0] == "cnv"]
    return {k for k in x if (cnv_match(k[1:], ycnv) if k[0] == "cnv" else k in y)}


def score(sample, dirs):
    A, B, C = (load(os.path.join(d, sample + ".tsv")) for d in dirs)
    res = {"sample": sample}
    for nm, rows in zip("ABC", (A, B, C)):
        res[f"low_{nm}"] = sum(r["category"] == "cnv_low_confidence" for r in rows)
        res[f"high_{nm}"] = sum(is_cnv_high(r) for r in rows)
        res[f"cand_{nm}"] = sum(r["category"] == "candidate" for r in rows)
    ka, kb, kc = key_findings(A), key_findings(B), key_findings(C)
    for nm, k in (("B", kb), ("C", kc)):
        cn = {x for x in k if x[0] == "cnv"}
        res[f"high_shared_{nm}"] = len(shared(cn, ka))
        cand = {x for x in k if x[0] == "candidate"}
        res[f"cand_notA_{nm}"] = len(cand - shared(cand, ka))
    ab = shared(kb, ka)  # what B shares with A
    lost = sorted(ab - shared(ab, kc), key=str)
    res["lost"] = [(x, kb[x].get("gene", ""), kb[x].get("confidence", "")) for x in lost]
    res["shared_AB"] = len(ab)
    return res


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("dirs", nargs=3, metavar="DIR")
    ap.add_argument("--samples", help="comma separated (default: those with a findings TSV in all three)")
    a = ap.parse_args(argv)
    if a.samples:
        samples = a.samples.split(",")
    else:
        have = [{f[:-4] for f in os.listdir(d) if re.fullmatch(r"[^.]+\.tsv", f)} for d in a.dirs]
        samples = sorted(set.intersection(*have), key=lambda s: (len(s), s))
    rs = [score(s, a.dirs) for s in samples]
    cols = ["sample", "low_A", "low_B", "low_C", "high_A", "high_B", "high_C", "high_shared_B", "high_shared_C",
            "cand_A", "cand_B", "cand_C", "cand_notA_B", "cand_notA_C", "shared_AB"]
    print("\t".join(cols + ["lost"]))
    for r in rs:
        print("\t".join(str(r[c]) for c in cols) + "\t" + str(len(r["lost"])))
    tot = {c: sum(r[c] for r in rs) for c in cols[1:]}
    print("\t".join(["total"] + [str(tot[c]) for c in cols[1:]]) + "\t" + str(sum(len(r["lost"]) for r in rs)))
    mb, mc = (statistics.median(r[f"low_{x}"] for r in rs) for x in "BC")
    rules = {
        "1 median low-confidence CNVs halved": (mc <= mb / 2, f"{mb} -> {mc}"),
        "2 high-confidence CNVs shared with A not fewer": (tot["high_shared_C"] >= tot["high_shared_B"],
                                                           f"{tot['high_shared_B']} -> {tot['high_shared_C']}"),
        "3 nothing B shares with A lost": (all(not r["lost"] for r in rs), f"{sum(len(r['lost']) for r in rs)} lost"),
        "4 candidates not in A not more": (tot["cand_notA_C"] <= tot["cand_notA_B"],
                                           f"{tot['cand_notA_B']} -> {tot['cand_notA_C']}"),
    }
    for k, (ok, why) in rules.items():
        print(f"rule {k}: {'met' if ok else 'NOT met'} ({why})")
    print("adopt" if all(ok for ok, _ in rules.values()) else "do not adopt")
    for r in rs:
        for x, gene, conf in r["lost"]:
            print("lost", r["sample"], *x, gene, conf, sep="\t")


if __name__ == "__main__":
    main()
