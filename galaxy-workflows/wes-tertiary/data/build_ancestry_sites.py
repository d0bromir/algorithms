#!/usr/bin/env python3
"""Build the ancestry reference of wes_ancestry: common coding SNVs with their gnomAD v4.1 frequency per group.

Reads the public gnomAD v4.1 joint sites VCFs (CC0) over plain HTTP, only the indexed blocks over the coding exons
(the canonical CDS BED of the workflow), and keeps biallelic PASS SNVs on the autosomes with an allele frequency of
at least --min-af in at least one of the main genetic ancestry groups. Sites are thinned to one per --spacing bases
(nearby coding variants are in linkage disequilibrium and would count twice). Output (gzipped TSV, Ensembl names):

    chrom  pos  ref  alt  af_afr  af_amr  af_asj  af_eas  af_fin  af_mid  af_nfe  af_sas  an_min

    build_ancestry_sites.py --cds canonical_cds.GRCh38.115.bed --out ancestry_sites.GRCh38.tsv.gz [--jobs 22]

The ami group (Amish, 456 genomes) is left out: a founder population too small for stable frequencies.
"""
import argparse
import gzip
import multiprocessing
import os
import subprocess
import sys
import tempfile

# bcftools in conda environments links OpenBLAS, which starts a thread per core in every process: with 22 readers
# that passes the per-user process limit
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
URL = os.environ.get("GNOMAD_URL", "http://storage.googleapis.com/gcp-public-data--gnomad/release/4.1/vcf/joint/"
                                   "gnomad.joint.v4.1.sites.chr{}.vcf.bgz")
GROUPS = ("afr", "amr", "asj", "eas", "fin", "mid", "nfe", "sas")


def one(x):
    chrom, bed, min_af, d = x
    reg = os.path.join(d, f"{chrom}.bed")
    with open(bed) as f, open(reg, "w") as o:
        for line in f:
            t = line.split("\t")
            c = t[0].replace("chr", "", 1)
            if c == chrom:
                o.write(f"chr{c}\t{t[1]}\t{t[2].rstrip()}\n")
    cond = " || ".join(f"INFO/AF_joint_{g}>={min_af}" for g in GROUPS)
    fmt = "%CHROM\t%POS\t%REF\t%ALT" + "".join(f"\t%INFO/AF_joint_{g}" for g in GROUPS) + \
          "".join(f"\t%INFO/AN_joint_{g}" for g in GROUPS) + "\n"
    for attempt in range(3):
        view = subprocess.Popen(["bcftools", "view", "-R", reg, "-f", "PASS", "-v", "snps", "-m2", "-M2", "-i", cond,
                                 "-Ou", URL.format(chrom)], stdout=subprocess.PIPE, stderr=subprocess.PIPE, cwd=d)
        q = subprocess.run(["bcftools", "query", "-f", fmt], stdin=view.stdout, capture_output=True, text=True)
        view.wait()
        if view.returncode == 0 and q.returncode == 0:
            break
    else:
        return chrom, None, view.stderr.read().decode()[-300:]
    rows, seen = [], set()
    for line in q.stdout.splitlines():
        t = line.split("\t")
        if (t[1], t[3]) in seen:  # a CDS position listed by two overlapping exons
            continue
        seen.add((t[1], t[3]))
        try:
            af = [float(v) for v in t[4:4 + len(GROUPS)]]
            an = [int(v) for v in t[4 + len(GROUPS):]]
        except ValueError:
            continue
        rows.append((chrom, int(t[1]), t[2], t[3], af, min(an)))
    return chrom, sorted(rows, key=lambda r: r[1]), None


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--cds", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--min-af", type=float, default=0.05)
    ap.add_argument("--min-an", type=int, default=1000, help="smallest allele number over the groups")
    ap.add_argument("--spacing", type=int, default=100000)
    ap.add_argument("--jobs", type=int, default=22)
    a = ap.parse_args()
    chroms = [str(c) for c in range(1, 23)]
    with tempfile.TemporaryDirectory() as d, multiprocessing.Pool(a.jobs) as p:
        res = {}
        for chrom, rows, err in p.imap_unordered(one, [(c, os.path.abspath(a.cds), a.min_af, d) for c in chroms]):
            if rows is None:
                sys.exit(f"chr{chrom}: {err}")
            res[chrom] = rows
            print(f"chr{chrom}: {len(rows)} common coding SNVs", file=sys.stderr, flush=True)
    n = kept = 0
    with gzip.open(a.out, "wt") as o:
        o.write("chrom\tpos\tref\talt\t" + "\t".join(f"af_{g}" for g in GROUPS) + "\tan_min\n")
        for chrom in chroms:
            last = -a.spacing
            for c, pos, ref, alt, af, an in res[chrom]:
                n += 1
                if an < a.min_an or pos - last < a.spacing:
                    continue
                last = pos
                kept += 1
                o.write(f"{c}\t{pos}\t{ref}\t{alt}\t" + "\t".join(f"{v:.5g}" for v in af) + f"\t{an}\n")
    print(f"{n} common coding SNVs, {kept} kept one per {a.spacing} bp", file=sys.stderr)


if __name__ == "__main__":
    main()
