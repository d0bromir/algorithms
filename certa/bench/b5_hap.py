#!/usr/bin/env python3
"""B5 refinement: copy-level assignment by shared mismatch HAPLOTYPE.

B5 v1 (b5_copy_em.py) used per-position mismatch frequency, which confounds
common het SNPs (~50% allele frequency) with paralog divergence. A missing copy
is instead a *linked haplotype*: reads originating from it share a CONSISTENT set
of mismatch positions vs the collapsed reference (the copy's fixed divergence),
whereas het SNPs are isolated population-variant positions whose combination
varies per read. This clusters reads by shared multi-position mismatch pattern:
a phantom copy is a group of >= N reads sharing >= K mismatch positions, where
the shared positions make up most of each read's mismatches. Validates enrichment
for the no-linear-truth (missing-copy) class and misplacements.

  python3 b5_hap.py REF.fa SEGDUPS.bed.gz SAM TRUTH.npz SCORED.npz [--K 3 --N 5]
"""
import argparse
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
    import bisect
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
    ap.add_argument("truth")
    ap.add_argument("scored")
    ap.add_argument("--K", type=int, default=3, help="min shared mismatch positions")
    ap.add_argument("--N", type=int, default=5, help="min reads sharing the haplotype")
    ap.add_argument("--min-reads", type=int, default=10)
    ap.add_argument("--cap", type=int, default=300, help="max reads per locus (sample)")
    a = ap.parse_args()
    import numpy as np
    print("loading reference + segdups...", flush=True)
    ref = read_fasta(a.ref)
    sd = read_bed(a.segdups)
    cls = np.load(a.truth)["cls"]
    sc = np.load(a.scored)
    correct, mapq = sc["correct"], sc["mapq"]

    loci = defaultdict(list)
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
    print(f"segdup loci: {len(loci):,}", flush=True)

    phantom = set()
    n_clusters = 0
    n_loci_used = 0
    for loc, reads in loci.items():
        if len(reads) < a.min_reads:
            continue
        n_loci_used += 1
        if len(reads) > a.cap:
            reads = reads[:a.cap]
        # reads with enough mismatches to carry a copy haplotype
        cand = [(idx, mm) for idx, (i, m, mm) in enumerate(reads) if len(mm) >= a.K]
        assigned = set()
        for idx, mm in cand:
            if idx in assigned:
                continue
            # reads sharing >= K positions with this read
            sharing = [j for j, (i2, m2, mm2) in enumerate(reads)
                       if j != idx and len(mm & mm2) >= a.K]
            if len(sharing) + 1 < a.N:
                continue
            # the shared haplotype must dominate each member's mismatches
            members = [idx] + sharing
            ok = True
            for j in members:
                mmj = reads[j][2]
                shared = sum(1 for q in members if q != j and len(mmj & reads[q][2]) >= a.K)
                if shared < a.N - 1:
                    ok = False
                    break
            if not ok:
                continue
            n_clusters += 1
            for j in members:
                assigned.add(j)
                phantom.add((reads[j][0], reads[j][1]))

    def enrich(rs, label):
        if not rs:
            print(f"{label}: 0 reads")
            return
        n = len(rs)
        nolin = sum(1 for i, m in rs if cls[i, m] == 1)
        mis = sum(1 for i, m in rs if cls[i, m] == 0 and not correct[i, m])
        cmis = sum(1 for i, m in rs if cls[i, m] == 0 and not correct[i, m] and mapq[i, m] >= 40)
        print(f"{label}: {n:,} reads | no-linear-truth {nolin:,} ({100*nolin/n:.2f}%) | "
              f"misplaced {mis:,} ({100*mis/n:.2f}%) | confident-misplaced {cmis:,}")

    print(f"\nloci used: {n_loci_used:,}; copy haplotype clusters (K={a.K}, N={a.N}): {n_clusters:,}")
    enrich(phantom, "phantom-assigned (shared-haplotype missing-copy candidates)")
    allreads = {(i, m) for reads in loci.values() for i, m, mm in reads}
    enrich(allreads - phantom, "reference-assigned (rest)")


if __name__ == "__main__":
    main()
