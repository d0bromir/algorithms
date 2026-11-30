#!/usr/bin/env python3
"""Diagnostic: per FixItFelix gene, count reads mapping WITHIN the gene span
(independent of segdup annotation) and their cls==1 (no-linear-truth) fraction,
plus how many fall in a segdup locus. Checks whether the SEGDUPS bed covers the
collapsed gene regions (b5_fixit.py filters on segdup loci).

  python3 b5_fixit_diag.py REF.fa.fai SEGDUPS.bed.gz SAM TRUTH.npz GENES.bed
"""
import sys
from collections import defaultdict

import b5_em as em


def main():
    fai, segdups, sam, truth, genes_bed = sys.argv[1:6]
    import numpy as np
    cls = np.load(truth)["cls"]
    sd = em.read_bed(segdups)
    genes = []
    with open(genes_bed) as f:
        for line in f:
            p = line.split()
            if len(p) >= 4:
                genes.append((em.norm(p[0]), int(p[1]), int(p[2]), p[3]))
    # chrom lengths from fai to bound rpos
    tot = defaultdict(int)
    nolin = defaultdict(int)
    insd = defaultdict(int)
    nolin_sd = defaultdict(int)
    with open(sam) as f:
        for line in f:
            if line[0] == "@":
                continue
            p = line.split("\t", 11)
            flag = int(p[1])
            if flag & (256 | 2048 | 4):
                continue
            c = p[2]
            rpos = int(p[3]) - 1
            i = int(p[0][1:])
            m = 1 if flag & 128 else 0
            for gc, gs, ge, g in genes:
                if c == gc and gs <= rpos < ge:
                    tot[g] += 1
                    is1 = cls[i, m] == 1
                    if is1:
                        nolin[g] += 1
                    loc = em.locus_of(sd, c, rpos)
                    if loc is not None:
                        insd[g] += 1
                        if is1:
                            nolin_sd[g] += 1
    print(f"{'gene':8s} | {'reads_in_gene':>13s} | {'nolin':>5s} | {'in_segdups':>10s} | {'nolin_in_sd':>11s}")
    for gc, gs, ge, g in genes:
        print(f"{g:8s} | {tot[g]:13,} | {nolin[g]:5,} | {insd[g]:10,} | {nolin_sd[g]:11,}")


if __name__ == "__main__":
    main()
