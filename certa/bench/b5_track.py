#!/usr/bin/env python3
"""B5 EM-calibrated copy-deficit track: emit the phantom loci (aggregate
missing-copy signal) as a BED for CERTA's --bio-phantom-bed.

The production Pillar A track is the BROAD segdup annotation (segdups.bed); the
B5 EM showed the no-linear-truth signal concentrates in a small subset of loci
(the phantom loci: >=N reads sharing >=K GRCh38 mismatches). This emits that
subset as a focused copy-deficit track, so the calibrated phantom prior
(--bio-calibrated) applies only where the aggregate missing-copy signal lives,
instead of at every segdup. Reuses b5_em.py helpers; loads only GRCh38 + segdups
(no hs1/chain), so it is light and RAM-safe.

  python3 b5_track.py REF.fa SEGDUPS.bed SAM OUT.bed [--K 3 --N 5 --pad 150]
"""
import argparse
from collections import defaultdict

import b5_em as em


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("ref")
    ap.add_argument("segdups")
    ap.add_argument("sam")
    ap.add_argument("out")
    ap.add_argument("--K", type=int, default=3)
    ap.add_argument("--N", type=int, default=5)
    ap.add_argument("--max-loci", type=int, default=300)
    ap.add_argument("--pad", type=int, default=150)
    a = ap.parse_args()
    print("loading GRCh38 + segdups...", flush=True)
    hg38 = em.read_fasta(a.ref)
    sd = em.read_bed(a.segdups)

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
            if c not in hg38:
                continue
            rpos = int(p[3]) - 1
            loc = em.locus_of(sd, c, rpos)
            if loc is None:
                continue
            mm = em.mismatches(p[9], hg38[c], rpos, em.parse_cigar(p[5]))
            loci[loc].append(frozenset(mm))
    print(f"segdup loci with reads: {len(loci)}", flush=True)

    phantom = []
    for loc, reads in loci.items():
        if len(reads) < a.N:
            continue
        rr = reads[:300]
        cand = [(idx, mm) for idx, mm in enumerate(rr) if len(mm) >= a.K]
        assigned = set()
        found = False
        for idx, mm in cand:
            if idx in assigned:
                continue
            sharing = [j for j, mm2 in enumerate(rr) if j != idx and len(mm & mm2) >= a.K]
            if len(sharing) + 1 >= a.N:
                found = True
                for j in [idx] + sharing:
                    assigned.add(j)
        if found:
            phantom.append((loc, len(reads)))
    phantom = phantom[:a.max_loci]

    bp = 0
    with open(a.out, "w") as f:
        for (c, ls, le), n in sorted(phantom):
            s = max(0, ls - a.pad)
            e = le + a.pad
            f.write(f"{c}\t{s}\t{e}\tphantom\t{n}\n")
            bp += e - s
    print(f"em copy-deficit track: {len(phantom)} loci, {bp:,} bp (pad {a.pad}) -> {a.out}")


if __name__ == "__main__":
    main()
