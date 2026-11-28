#!/usr/bin/env python3
"""B4+B5 cross-reference: anchor haplotype-cluster phantom reads to collapsed loci.

B5 (b5_hap.py) finds reads sharing a consistent alternative mismatch haplotype (a
copy), enriched ~11.5x for the missing-copy class but mostly correctly placed (a
shared haplotype may be a real GRCh38 paralog). B4 (b4_catalog.py) flags GRCh38
loci where >=2 CHM13 copies collapse to one. This intersects them: a phantom read
whose locus is a B4 collapsed locus is a missing-copy candidate *anchored to a real
collapse*. Validates no-linear-truth enrichment for anchored vs unanchored phantom
reads vs reference-assigned reads.

  python3 b4b5_xref.py REF.fa SEGDUPS.bed.gz SAM TRUTH.npz SCORED.npz COLLAPSED.bed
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


def norm(c):
    return c[3:] if c.startswith("chr") else c


def read_bed(path):
    iv = defaultdict(list)
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "rt") as f:
        for line in f:
            p = line.split()
            if len(p) < 3 or p[0].startswith(("#", "track", "browser")):
                continue
            iv[norm(p[0])].append((int(p[1]), int(p[2])))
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


def overlaps(iv, c, s, e):
    arr = iv.get(c, [])
    starts = [a for a, b in arr]
    j = bisect.bisect_right(starts, s) - 1
    if j >= 0 and arr[j][1] > s:
        return True
    j += 1
    return j < len(arr) and arr[j][0] < e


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
    ap.add_argument("collapsed")
    ap.add_argument("--K", type=int, default=3)
    ap.add_argument("--N", type=int, default=5)
    ap.add_argument("--min-reads", type=int, default=10)
    ap.add_argument("--cap", type=int, default=300)
    a = ap.parse_args()
    import numpy as np
    print("loading reference + segdups + collapsed catalog...", flush=True)
    ref = read_fasta(a.ref)
    sd = read_bed(a.segdups)
    collapsed = read_bed(a.collapsed)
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

    phantom = {}   # (i,m) -> locus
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
                phantom[(reads[j][0], reads[j][1])] = loc

    anchored = {rm for rm, loc in phantom.items() if overlaps(collapsed, loc[0], loc[1], loc[2])}
    unanchored = set(phantom) - anchored
    allreads = {(i, m) for reads in loci.values() for i, m, mm in reads}
    reference = allreads - set(phantom)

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

    print(f"\nphantom reads: {len(phantom):,}; anchored to a B4 collapsed locus: {len(anchored):,}")
    enrich(anchored, "anchored phantom (at collapsed locus)")
    enrich(unanchored, "unanchored phantom")
    enrich(reference, "reference-assigned")


if __name__ == "__main__":
    main()
