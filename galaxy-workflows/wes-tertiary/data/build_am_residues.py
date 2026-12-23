#!/usr/bin/env python3
"""The mean AlphaMissense score of every residue of the MANE Select transcripts (ROADMAP item 41).

    build_am_residues.py alphamissense.hg38.bcf utr_models.tsv.gz OUT.tsv.gz [threads]

Each residue: the mean over the missense SNVs in its codon, one character (tools/wes_clinical_report/inframe.py).
Needs bcftools on the PATH; the chromosomes run in parallel. AlphaMissense: CC BY 4.0."""
import array
import collections
import gzip
import os
import subprocess
import sys
from concurrent.futures import ProcessPoolExecutor

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "tools", "wes_clinical_report"))
import inframe  # noqa: E402


def cds_positions(strand, cds_start, cds_end, exons):
    """Genomic positions of the coding bases, in the order of translation."""
    lo, hi = min(cds_start, cds_end), max(cds_start, cds_end)
    pos = [p for a, b in sorted(exons) for p in range(max(a, lo), min(b, hi) + 1)]
    return pos if strand == "+" else pos[::-1]


def one(job):
    bcf, chrom, txs = job
    top = max(max(t[3], t[4]) for t in txs) + 1
    total, n = array.array("f", bytes(4 * top)), array.array("H", bytes(2 * top))
    p = subprocess.Popen(["bcftools", "query", "-r", chrom, "-f", "%POS\t%INFO/AM_score\n", bcf], stdout=subprocess.PIPE, text=True)
    for line in p.stdout:
        a, b = line.split("\t")
        a = int(a)
        if a < top and b[0] != ".":
            total[a] += float(b)
            n[a] += 1
    if p.wait():
        raise SystemExit(f"bcftools failed on {chrom}")
    out = []
    for tx, gene, strand, start, end, exons in txs:
        pos = cds_positions(strand, start, end, exons)
        s = []
        for i in range(0, len(pos) - 5, 3):  # without the stop codon
            c = pos[i:i + 3]
            k = sum(n[x] for x in c)
            s.append(inframe.encode(sum(total[x] for x in c) / k if k else None))
        out.append((tx, gene, "".join(s)))
    return out


if __name__ == "__main__":
    if len(sys.argv) not in (4, 5):
        sys.exit(__doc__)
    bcf, models, dest = sys.argv[1:4]
    by = collections.defaultdict(list)
    for line in gzip.open(models, "rt"):
        t = line.rstrip("\n").split("\t")
        if line[0] == "#" or len(t) < 7 or not t[6].isdigit():
            continue
        by[t[2]].append((t[0].split(".")[0], t[1], t[3], int(t[4]), int(t[6]),
                         [tuple(map(int, x.split("-"))) for x in t[5].split(",")]))
    have = set(subprocess.run(["bcftools", "index", "-s", bcf], capture_output=True, text=True, check=True).stdout.split())
    jobs = sorted(((bcf, c, t) for c, t in by.items() if c in have), key=lambda j: -len(j[2]))
    with ProcessPoolExecutor(int(sys.argv[4]) if len(sys.argv) > 4 else min(24, os.cpu_count())) as ex:
        rows = sorted(r for part in ex.map(one, jobs) for r in part)
    with open(dest, "wb") as raw, gzip.GzipFile(fileobj=raw, mode="wb", mtime=0) as f:
        f.write(b"#transcript\tgene\tresidues\n")
        for r in rows:
            f.write(("\t".join(r) + "\n").encode())
    n = sum(len(r[2]) for r in rows)
    none = sum(r[2].count(inframe.NONE) for r in rows)
    print(f"{len(rows)} transcripts, {n} residues, {none} without a score", file=sys.stderr)
