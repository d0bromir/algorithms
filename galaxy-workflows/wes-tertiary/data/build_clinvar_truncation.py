#!/usr/bin/env python3
"""ClinVar truncating variants (nonsense, frameshift) where a stop escapes NMD, with their place in the MANE Select
transcript, for tools/wes_clinical_report/truncation.py (ROADMAP item 51):

    build_clinvar_truncation.py clinvar.GRCh38.vcf.gz utr_models.tsv.gz clinvar_truncation.tsv.gz

Kept: >= 1 star, P/LP (class P) or B/LB (class B), not conflicting. Standard library only; under a minute."""
import collections
import gzip
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "tools", "wes_clinical_report"))
import truncation  # noqa: E402
import utr  # noqa: E402

STARS = {"criteria_provided,_single_submitter": 1, "criteria_provided,_multiple_submitters,_no_conflicts": 2,
         "reviewed_by_expert_panel": 3, "practice_guideline": 4}
CLASS = {"Pathogenic": "P", "Likely_pathogenic": "P", "Pathogenic/Likely_pathogenic": "P",
         "Benign": "B", "Likely_benign": "B", "Benign/Likely_benign": "B"}


def rows(clinvar, models):
    """(transcript, gene, position, class, stars, id, chrom, pos, ref, alt), in the order of the VCF."""
    bins = collections.defaultdict(list)
    for tx in utr.load_models(models).values():
        r = truncation.region(tx)
        if r:
            for k in range(min(a for a, _ in tx.exons) // 100000, max(b for _, b in tx.exons) // 100000 + 1):
                bins[(tx.chrom, k)].append((tx, r))
    with gzip.open(clinvar, "rt") as f:
        for line in f:
            if line[0] == "#":
                continue
            c, p, vid, ref, alt, _q, _f, info = line.rstrip("\n").split("\t")[:8]
            if "nonsense" not in info and "frameshift" not in info:
                continue
            d = dict(x.split("=", 1) for x in info.split(";") if "=" in x)
            if not any(x in d.get("MC", "") for x in ("nonsense", "frameshift")) or len(ref) > 51 or len(alt) > 51:
                continue
            cls, st = CLASS.get(d.get("CLNSIG", "").split("|")[0]), STARS.get(d.get("CLNREVSTAT"), 0)
            if not cls or not st:
                continue
            for tx, (first, end) in bins.get((c, int(p) // 100000), ()):
                at = truncation.start(tx, int(p), ref, alt)
                if at is not None and first <= at <= end:
                    yield tx.id.split(".")[0], tx.gene, at, cls, st, vid, c, int(p), ref, alt


def main():
    n = collections.Counter()
    with gzip.open(sys.argv[3], "wt") as f:
        f.write("#transcript\tgene\ttranscript_pos\tclass\tstars\tvariation_id\tchrom\tpos\tref\talt\n")
        for r in rows(sys.argv[1], sys.argv[2]):
            f.write("\t".join(map(str, r)) + "\n")
            n[r[3]] += 1
    print(f"{n['P']} pathogenic and {n['B']} benign truncating variants that escape NMD")


if __name__ == "__main__":
    main()
