#!/usr/bin/env python3
"""Data files of tools/wes_repeats: the gnomAD repeat definitions with STRchive's disease ranges.

repeat_catalog.grch38.json: an ExpansionHunter catalogue of the 88 repeats gnomAD v3.1.3 genotyped (gnomAD_STR_genotypes
TSV, CC0: Id, ReferenceRegion, Motif), one locus per repeat, Ensembl chromosome names; these definitions are the ones
whose genotypes gnomAD published for 18,511 genomes.
repeat_loci.tsv: per repeat its gene and disease (STRchive, MIT), STRchive's normal maximum and pathogenic minimum
only where STRchive defines the repeat over the same region (both ends within 6 bp; otherwise the counts and the
ranges may refer to different stretches), the share of gnomAD's genome alleles above that normal maximum, and the status from
tests/repeats_eval.py (--status; without it, "not assessable").

    build_repeat_loci.py --gnomad gnomAD_STR_genotypes.tsv.gz --stranger STRchive-disease-loci.hg38.stranger.json
        --loci STRchive-loci.json --version "STRchive COMMIT, gnomAD STR 2026-07-20" [--status repeats_eval.json] --out DIR
"""
import argparse
import collections
import gzip
import json
import os

SLACK = 6  # bases: coordinate conventions and an interruption (HTT CAACAG) differ; the population check guards the rest


def gnomad_repeats(path):
    """Id -> (gene, region, motif, adjacent) and Id -> [alleles] of the PASS genotypes."""
    defs, alleles = {}, collections.defaultdict(list)
    with gzip.open(path, "rt") as f:
        ix = {h: i for i, h in enumerate(f.readline().rstrip("\n").split("\t"))}
        for line in f:
            t = line.rstrip("\n").split("\t")
            rid = t[ix["Id"]]
            defs.setdefault(rid, (t[ix["LocusId"]], t[ix["ReferenceRegion"]], t[ix["Motif"]], t[ix["IsAdjacentRepeat"]]))
            if t[ix["Filter"]] in ("PASS", "") and t[ix["Allele1"]].isdigit():
                alleles[rid] += [int(t[ix["Allele1"]])] + ([int(t[ix["Allele2"]])] if t[ix["Allele2"]].isdigit() else [])
    return defs, alleles


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    for k in ("gnomad", "stranger", "loci", "out", "version"):
        ap.add_argument("--" + k, required=True)
    ap.add_argument("--status")
    a = ap.parse_args(argv)
    defs, alleles = gnomad_repeats(a.gnomad)
    ranges = collections.defaultdict(list)  # chrom -> [(start, end, STRchive locus)]
    for x in json.load(open(a.stranger)):
        reg = x["ReferenceRegion"] if isinstance(x["ReferenceRegion"], str) else x["ReferenceRegion"][0]
        ch, se = reg.split(":")
        st, en = (int(v) for v in se.split("-"))
        ranges[ch].append((st, en, x))

    def same_region(reg):
        """STRchive's locus whose region matches within SLACK bases at both ends (coordinate conventions differ by
        one base; a longer difference means the two count different stretches)."""
        ch, se = reg.split(":")
        st, en = (int(v) for v in se.split("-"))
        return next((x for s2, e2, x in ranges.get(ch, []) if abs(s2 - st) <= SLACK and abs(e2 - en) <= SLACK), None)
    by_gene = collections.defaultdict(list)
    for x in json.load(open(a.loci)):
        by_gene[x.get("gene")].append(x)
    status = {r["variant"]: r["status"] for r in json.load(open(a.status))} if a.status else {}
    os.makedirs(a.out, exist_ok=True)
    # repeats with alternative motifs (AAAAT/AAACT: intronic FAME expansions) cannot be written as one ExpansionHunter
    # locus; they stay in the table as not assessable
    cat = [{"LocusId": rid, "LocusStructure": f"({mot})*", "ReferenceRegion": reg.replace("chr", ""),
            "VariantType": "Repeat"} for rid, (_g, reg, mot, _adj) in sorted(defs.items()) if "/" not in mot]
    json.dump(cat, open(os.path.join(a.out, "repeat_catalog.grch38.json"), "w"), indent=1)
    with open(os.path.join(a.out, "repeat_loci.tsv"), "w") as f:
        f.write(f"# {a.version}: repeats as gnomAD defines them; ranges from STRchive where its region is the same; "
                "status from tests/repeats_eval.py (README section 7)\n#variant\tlocus\tgene\tdisease\tinheritance\t"
                "normal_max\tpathogenic_min\tflag_above\tstatus\tvalidation\n")
        for rid, (gene, reg, mot, adj) in sorted(defs.items()):
            r = same_region(reg) if adj != "True" else None
            info = by_gene.get(gene, [{}])[0]
            nmax, pmin = (r.get("NormalMax"), r.get("PathologicMin")) if r else (None, None)
            al = sorted(alleles.get(rid, []))
            flag, note = None, ""
            if nmax is not None and al:
                # a possible expansion is flagged above the normal maximum or gnomAD's 99.5th percentile, whichever is
                # higher: at most 0.5 % of healthy people's alleles are flagged
                p995 = al[min(len(al) - 1, int(0.995 * len(al)))]
                flag = max(nmax, p995)
                note = (f"gnomAD {len(al):,} alleles: {100 * sum(1 for v in al if v > nmax) / len(al):.2f} % above the "
                        f"normal maximum, {100 * sum(1 for v in al if v >= pmin) / len(al):.2f} % in the pathogenic "
                        f"range, 99.5th percentile {p995}")
            f.write("\t".join("" if v is None else str(v) for v in (
                rid, rid, gene, (r or {}).get("Disease") or info.get("disease", ""),
                ",".join((r or {}).get("InheritanceMode") or info.get("inheritance") or []), nmax, pmin, flag,
                status.get(rid, "not assessable"), note)) + "\n")
    print(f"{len(defs)} repeats; {sum(1 for _g, reg, _m, adj in defs.values() if adj != 'True' and same_region(reg))} "
          f"with STRchive ranges on the same region (+-{SLACK} bp)")


if __name__ == "__main__":
    main()
