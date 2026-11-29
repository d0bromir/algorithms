#!/usr/bin/env python3
"""B6 copy-specific resolution, step 1: extract B5 phantom reads to a FASTA.

Runs the B5 shared-haplotype clustering (b5_hap.py) and writes the phantom reads'
sequences (from the SAM SEQ field) to a FASTA named <pairidx>_<mate>, for mapping
to CHM13 (step 2, b6_map.sh) to identify each read's source copy. A phantom read
whose CHM13 source copy is absent from GRCh38 is a missing-copy read.

  python3 b6_copyresolve.py REF.fa SEGDUPS.bed.gz SAM OUT.fa [--K 3 --N 5]
"""
import argparse
import bisect
import gzip
import re
from collections import defaultdict


def read_fasta(path):
    seqs = {}
    name = None
    chunks = []
    with open(path) as f:
        for line in f:
            if line.startswith(">"):
                if name is not None:
                    seqs[name] = "".join(chunks)
                name = line[1:].split()[0]
                chunks = []
            else:
                chunks.append(line.strip())
    if name is not None:
        seqs[name] = "".join(chunks)
    return seqs


def read_bed(path):
    iv = defaultdict(list)
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "rt") as f:
        for line in f:
            p = line.split()
            if len(p) < 3 or p[0].startswith(("#", "track", "browser")):
                continue
            c = p[0][3:] if p[0].startswith("chr") else p[0]
            iv[c].append((int(p[1]), int(p[2])))
    for c in iv:
        iv[c].sort()
    return iv


def locus_of(iv, c, pos):
    arr = iv.get(c, [])
    starts = [a for a, b in arr]
    j = bisect.bisect_right(starts, pos) - 1
    if j >= 0 and arr[j][0] <= pos < arr[j][1]:
        return (c, arr[j][0], arr[j][1])
    return None


def mismatches(seq, ref, rpos, cigar):
    out = []
    q = 0
    r = rpos
    for op in cigar:
        ln, code = op >> 4, op & 0xF
        if code == 0:
            for k in range(ln):
                if q + k < len(seq) and r + k < len(ref) and seq[q + k] != ref[r + k] and seq[q + k] != "N":
                    out.append(r + k)
            q += ln
            r += ln
        elif code == 1:
            q += ln
        elif code == 2:
            r += ln
        elif code == 4:
            q += ln
    return out


def parse_cigar(s):
    return [(int(n) << 4) | "MIDSH".index(c) for n, c in re.findall(r"(\d+)([MIDSH])", s)]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("ref")
    ap.add_argument("segdups")
    ap.add_argument("sam")
    ap.add_argument("out")
    ap.add_argument("--K", type=int, default=3)
    ap.add_argument("--N", type=int, default=5)
    ap.add_argument("--min-reads", type=int, default=10)
    ap.add_argument("--cap", type=int, default=300)
    a = ap.parse_args()
    print("loading reference + segdups...", flush=True)
    ref = read_fasta(a.ref)
    sd = read_bed(a.segdups)

    loci = defaultdict(list)
    seqs = {}   # (i,m) -> SEQ
    with open(a.sam) as f:
        for line in f:
            if line[0] == "@":
                continue
            p = line.split("\t", 11)
            flag = int(p[1])
            if flag & (256 | 2048 | 4):
                continue
            c = p[2]
            if c not in ref:
                continue
            rpos = int(p[3]) - 1
            loc = locus_of(sd, c, rpos)
            if loc is None:
                continue
            mm = mismatches(p[9], ref[c], rpos, parse_cigar(p[5]))
            i = int(p[0][1:])
            m = 1 if flag & 128 else 0
            loci[loc].append((i, m, frozenset(mm)))
            seqs[(i, m)] = p[9]

    phantom = set()
    for loc, reads in loci.items():
        if len(reads) < a.min_reads:
            continue
        if len(reads) > a.cap:
            reads = reads[:a.cap]
        cand = [(idx, mm) for idx, (i, m, mm) in enumerate(reads) if len(mm) >= a.K]
        assigned = set()
        for idx, mm in cand:
            if idx in assigned:
                continue
            sharing = [j for j, (i2, m2, mm2) in enumerate(reads)
                       if j != idx and len(mm & mm2) >= a.K]
            if len(sharing) + 1 < a.N:
                continue
            members = [idx] + sharing
            ok = all(sum(1 for q in members if q != j and len(reads[j][2] & reads[q][2]) >= a.K) >= a.N - 1
                     for j in members)
            if not ok:
                continue
            for j in members:
                assigned.add(j)
                phantom.add((reads[j][0], reads[j][1]))

    with open(a.out, "w") as f:
        for i, m in sorted(phantom):
            f.write(f">{i}_{m}\n{seqs[(i, m)]}\n")
    print(f"phantom reads written: {len(phantom):,} -> {a.out}")


if __name__ == "__main__":
    main()
