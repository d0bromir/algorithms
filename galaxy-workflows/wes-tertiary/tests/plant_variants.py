#!/usr/bin/env python3
"""Paired FASTQ files of an aligned exome with known variants written into the reads (test families, ROADMAP item 56).

    plant_variants.py --bam in.bam --out-prefix DIR/NAME_S1 --plant 7:117559590:ATCT:A:0/1 [--plant ...] [--threads 16]

Each read pair (template) carries a variant or not: all for 1/1, half for 0/1 (by a hash of the read name, so both
mates agree and a rerun gives the same files). A substitution replaces the base, a deletion takes the bases and their
qualities out; reads that already differ from the reference at the site, or end inside it, are left as they are.
Writes PREFIX_R1_001.fastq.gz and PREFIX_R2_001.fastq.gz with every primary read pair of the BAM, and
PREFIX.planted.tsv with the templates seen and changed. Trimmed reads stay trimmed."""
import argparse
import collections
import os
import subprocess
import zlib

COMP = str.maketrans("ACGTN", "TGCAN")


def parse(x):
    c, p, r, a, gt = x.split(":")
    if not (len(r) == len(a) == 1 or (len(a) == 1 and r[0] == a)):
        raise SystemExit(f"{x}: only SNVs and deletions")
    if gt not in ("0/1", "1/1"):
        raise SystemExit(f"{x}: genotype must be 0/1 or 1/1")
    return c, int(p), r, a, gt


def carries(name, v):
    return v[4] == "1/1" or zlib.crc32(f"{name}:{v[0]}:{v[1]}".encode()) % 2 == 0


def edit(seq, qual, pairs, v):
    """(seq, qual) with variant v written in, or None; pairs: reference position (0-based) -> read index"""
    _c, p, r, a, _gt = v
    idx = [pairs.get(p - 1 + i) for i in range(len(r))]
    if None in idx or idx != list(range(idx[0], idx[0] + len(r))) or seq[idx[0]:idx[-1] + 1] != r:
        return None
    if len(r) > 1 and pairs.get(p - 1 + len(r)) != idx[-1] + 1:  # the read ends at the deletion, or has another gap
        return None
    return seq[:idx[0]] + a + seq[idx[-1] + 1:], qual[:idx[0] + 1] + qual[idx[-1] + 1:]


def original(seq, qual, reverse):
    return (seq.translate(COMP)[::-1], qual[::-1]) if reverse else (seq, qual)


def plant(bam, variants):
    """{(read name, mate 1/2): (sequence, qualities)} of the changed reads, as sequenced; and the counts per variant"""
    out, counts = {}, []
    for v in variants:
        n = collections.Counter()
        for r in bam.fetch(v[0], v[1] - 1, v[1] - 1 + len(v[2])):
            if r.is_secondary or r.is_supplementary or not r.is_paired:
                continue
            k = (r.query_name, 1 if r.is_read1 else 2)
            n["reads"] += 1
            if not carries(r.query_name, v):
                continue
            if k in out:
                raise SystemExit("two planted variants in one read are not supported")
            e = edit(r.query_sequence, r.qual, {b: a for a, b in r.get_aligned_pairs(matches_only=True)}, v)
            if e:
                out[k] = original(*e, r.is_reverse)
                n["changed"] += 1
            else:
                n["left"] += 1
        counts.append((v, n))
    return out, counts


def main(argv=None):
    import pysam
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--bam", required=True)
    ap.add_argument("--out-prefix", required=True)
    ap.add_argument("--plant", action="append", required=True)
    ap.add_argument("--threads", type=int, default=16)
    ap.add_argument("--samtools", default="samtools")
    a = ap.parse_args(argv)
    P, S, T = a.out_prefix, a.samtools, str(a.threads)
    changed, counts = plant(pysam.AlignmentFile(a.bam), [parse(x) for x in a.plant])
    names = P + ".names"
    with open(names, "w") as f:
        f.writelines(x + "\n" for x in sorted({k[0] for k in changed}))
    # the pairs with a changed read apart, all others straight to FASTQ
    subprocess.run([S, "view", "-@", T, "-b", "-F", "0x900", "-N", names, "-o", P + ".hit.bam", "-U", P + ".rest.bam", a.bam], check=True)
    r1, r2 = P + "_R1_001.fastq.gz", P + "_R2_001.fastq.gz"
    collate = subprocess.Popen([S, "collate", "-@", T, "-u", "-O", P + ".rest.bam", P + ".collate"], stdout=subprocess.PIPE)
    subprocess.run([S, "fastq", "-@", T, "-n", "-c", "1", "-F", "0x900", "-1", r1, "-2", r2, "-0", os.devnull, "-s", os.devnull, "-"],
                   stdin=collate.stdout, check=True)
    if collate.wait():
        raise SystemExit("samtools collate failed")
    mates = collections.defaultdict(dict)
    with pysam.AlignmentFile(P + ".hit.bam", check_sq=False) as b:
        for r in b.fetch(until_eof=True):
            m = 1 if r.is_read1 else 2
            mates[r.query_name][m] = changed.get((r.query_name, m)) or original(r.query_sequence, r.qual, r.is_reverse)
    # block-gzipped as samtools writes: fastp 1.4.0 silently stops where a block-gzipped file goes on as ordinary gzip
    for m, p in ((1, r1), (2, r2)):
        text = "".join(f"@{n}\n{x[m][0]}\n+\n{x[m][1]}\n" for n, x in sorted(mates.items()) if len(x) == 2)
        with pysam.BGZFile(p + ".add", "wb") as f:
            f.write(text.encode())
        with open(p, "ab") as f, open(p + ".add", "rb") as g:
            f.write(g.read())
        os.remove(p + ".add")
    with open(P + ".planted.tsv", "w") as f:
        f.write("variant\tgenotype\treads\tchanged\tleft\n")
        for v, n in counts:
            f.write(f"{v[0]}:{v[1]}{v[2]}>{v[3]}\t{v[4]}\t{n['reads']}\t{n['changed']}\t{n['left']}\n")
    for x in (names, P + ".hit.bam", P + ".rest.bam"):
        os.remove(x)
    print(open(P + ".planted.tsv").read())


if __name__ == "__main__":
    main()
