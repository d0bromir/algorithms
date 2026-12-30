#!/usr/bin/env python3
"""Positions of ClinVar's known disease variants, for tools/wes_clinical_report/unread.py (ROADMAP item 62):

    build_clinvar_sites.py variant_summary.txt.gz clinvar_sites.tsv.gz

One row per GRCh38 variant that is pathogenic or likely pathogenic (not conflicting) with at least one star and at most
50 bp: gene, chrom, pos (the first changed base), stars, variation id, name (c. and p. as ClinVar writes them), ref, alt
(as in a VCF; an indel with its anchor base, which lies one before pos).
Standard library only; about a minute."""
import gzip
import re
import sys

from build_clinvar_protein import STARS, klass

SHORT = re.compile(r"^(?:[A-Z]{2}_\d+(?:\.\d+)?(?:\([^)]*\))?:)?(.*)$")


def rows(f):
    ix = {h: i for i, h in enumerate(f.readline().lstrip("#").rstrip("\n").split("\t"))}
    seen = set()
    for line in f:
        t = line.rstrip("\n").split("\t")
        if t[ix["Assembly"]] != "GRCh38" or klass(t[ix["ClinicalSignificance"]]) != "P":
            continue
        ref, alt, pos = t[ix["ReferenceAlleleVCF"]], t[ix["AlternateAlleleVCF"]], t[ix["PositionVCF"]]
        stars, chrom = STARS.get(t[ix["ReviewStatus"]].lower(), 0), t[ix["Chromosome"]]
        if stars < 1 or chrom in ("MT", "na", "Un") or not pos.isdigit() or not re.fullmatch("[ACGTN]+", ref + alt) \
                or max(len(ref), len(alt)) > 50:
            continue
        p = int(pos) + (1 if len(ref) != len(alt) and ref[0] == alt[0] else 0)
        name = SHORT.match(t[ix["Name"]]).group(1)[:80]
        if name == "Single allele":  # ClinVar gives no HGVS name
            name = f"{chrom}:{pos} {ref}>{alt}"
        for g in dict.fromkeys(re.split("[;,]", t[ix["GeneSymbol"]])):
            k = (g, t[ix["VariationID"]])
            if g and g != "-" and k not in seen:
                seen.add(k)
                yield g, chrom, p, stars, k[1], name, ref, alt


def main(src, dst):
    with gzip.open(src, "rt", encoding="utf-8", errors="replace") as f:
        out = sorted(rows(f))
    with gzip.open(dst, "wt", encoding="utf-8") as o:
        o.write("#gene\tchrom\tpos\tstars\tvariation_id\tname\tref\talt\n")
        o.writelines("\t".join(map(str, r)) + "\n" for r in out)
    print(f"{len(out):,} variants in {len({r[0] for r in out}):,} genes")


if __name__ == "__main__":
    main(*sys.argv[1:3])
