#!/usr/bin/env python3
"""The exons, protein start and coding end of every MANE Select transcript, for the upstream-ATG check (ROADMAP item 33) and
the effect of variants without a SnpEff annotation, such as mosaic calls (item 36).

    build_utr_models.py ENSEMBL.gff3.gz MANE.summary.txt.gz OUT.tsv.gz

ENSEMBL.gff3.gz: Ensembl's GFF3 of the SnpEff release (115: ftp.ensembl.org/pub/release-115/gff3/homo_sapiens/
Homo_sapiens.GRCh38.115.gff3.gz, 84 MB). About 19,200 transcripts, under 1 MB.
"""
import gzip
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "tools", "wes_clinical_report"))
import utr  # noqa: E402

if len(sys.argv) != 4:
    sys.exit(__doc__)
gff, mane, out = sys.argv[1:]
keep = set()
for line in gzip.open(mane, "rt"):
    t = line.rstrip("\n").split("\t")
    if len(t) > 9 and t[9] == "MANE Select":
        keep.add(t[7].split(".")[0])
txs = utr.load_gff(gff, keep)
utr.write_models(txs, out)
print(f"{len(txs)} of {len(keep)} MANE Select transcripts", file=sys.stderr)
