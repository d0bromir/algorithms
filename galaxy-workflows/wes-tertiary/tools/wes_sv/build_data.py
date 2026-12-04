#!/usr/bin/env python3
"""Build wes_sv's data files near the canonical coding exons (+- FLANK bp):

  data/gnomad_sv_coding.tsv.gz       gnomAD-SV v4.1 sites (genomes; CC0): chrom, start, end, type, length, AF
  data/tandem_repeats_coding.bed.gz  GIAB genome stratifications v3.6, GRCh38 AllTandemRepeats (public domain)
  data/segdups_coding.bed.gz         GIAB genome stratifications v3.6, GRCh38 segdups (public domain)

The sources are streamed once (1.3 GB, 9 MB, 1 MB); nothing else is kept.

    build_data.py --cds canonical_cds.GRCh38.115.bed
"""
import argparse
import bisect
import collections
import gzip
import io
import os
import urllib.request

GNOMAD_URL = ("https://storage.googleapis.com/gcp-public-data--gnomad/release/4.1/genome_sv/"
              "gnomad.v4.1.sv.sites.bed.gz")
TR_URL = ("https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/genome-stratifications/v3.6/"
          "GRCh38@all/LowComplexity/GRCh38_AllTandemRepeats.bed.gz")
SD_URL = ("https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/genome-stratifications/v3.6/"
          "GRCh38@all/SegmentalDuplications/GRCh38_segdups.bed.gz")
FLANK = 1000
DATA = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")


def chrom_name(c):
    return c[3:] if c.startswith("chr") else c


def load_cds(path):
    by = collections.defaultdict(list)
    for line in open(path):
        if line.startswith(("#", "track", "browser")) or not line.strip():
            continue
        t = line.split("\t")
        by[chrom_name(t[0])].append((max(0, int(t[1]) - FLANK), int(t[2]) + FLANK))
    out = {}
    for c, v in by.items():
        m = []
        for s, e in sorted(v):
            if m and s <= m[-1][1]:
                m[-1][1] = max(m[-1][1], e)
            else:
                m.append([s, e])
        out[c] = m
    return out


def overlaps(reg, c, s, e):
    iv = reg.get(c)
    if not iv:
        return False
    i = max(0, bisect.bisect_right(iv, [s, float("inf")]) - 1)
    while i < len(iv) and iv[i][0] <= e:
        if iv[i][1] >= s:
            return True
        i += 1
    return False


def stream(url):
    return io.TextIOWrapper(gzip.GzipFile(fileobj=urllib.request.urlopen(url, timeout=600)), encoding="utf-8")


def gnomad(cds, out):
    n = kept = 0
    col = None
    with stream(GNOMAD_URL) as f, gzip.open(out, "wt") as w:
        w.write("#chrom\tstart\tend\ttype\tlength\taf\t(gnomAD-SV v4.1 sites near canonical coding exons)\n")
        for line in f:
            t = line.rstrip("\n").split("\t")
            if col is None:
                col = {k: i for i, k in enumerate(t)}
                continue
            n += 1
            c = chrom_name(t[0])
            s, e = int(t[1]), int(t[2])
            typ = t[col["svtype"]]
            if typ in ("INS", "BND", "CTX"):
                e = s + 1
            if not overlaps(cds, c, s, e):
                continue
            af = t[col["AF"]]
            if af in ("", "NA", "nan"):
                continue
            ln = t[col["SVLEN"]]
            w.write(f"{c}\t{s + 1}\t{e}\t{typ}\t{ln}\t{float(af):.3g}\n")
            kept += 1
    print(f"gnomAD-SV: {kept} of {n} sites near coding exons -> {out}")


def regions(cds, url, out, title):
    kept = []
    with stream(url) as f:
        for line in f:
            t = line.split("\t")
            c, s, e = chrom_name(t[0]), int(t[1]), int(t[2])
            if overlaps(cds, c, s, e):
                kept.append((c, s, e))
    with gzip.open(out, "wt") as w:
        w.write(f"#GIAB v3.6 {title} near canonical coding exons\n")
        for c, s, e in kept:
            w.write(f"{c}\t{s}\t{e}\n")
    print(f"{title}: {len(kept)} intervals -> {out}")


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--cds", required=True)
    a = ap.parse_args(argv)
    cds = load_cds(a.cds)
    os.makedirs(DATA, exist_ok=True)
    regions(cds, TR_URL, os.path.join(DATA, "tandem_repeats_coding.bed.gz"), "GRCh38_AllTandemRepeats")
    regions(cds, SD_URL, os.path.join(DATA, "segdups_coding.bed.gz"), "GRCh38_segdups")
    gnomad(cds, os.path.join(DATA, "gnomad_sv_coding.tsv.gz"))


if __name__ == "__main__":
    main()
