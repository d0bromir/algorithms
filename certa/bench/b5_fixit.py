#!/usr/bin/env python3
"""B5 FixItFelix gold-truth validation of the calibrated missing-copy EM.

The genome-wide B5 EM enrichment (~14-30x) is an aggregate signal; absolute
per-read precision is low because most segdup reads are correctly placed. The
FixItFelix genes (KMT2C, KCNJ18, MAP2K3, DUSP22, + FANCD2, GPRIN2, KCNJ12) are
collapsed/false-duplicated loci where the absent copy is *known* (Behera et al.
Genome Biol 2023; Aganezov et al. 2022). Reads whose true origin is the missing
paralog carry cls==1 (no-linear-truth) in the HG002 Q100 truth -- a gold positive.
This restricts the merged b5_em.py copy-level EM to those gene loci and measures
per-gene precision/recall/enrichment of the missing-copy call against that gold
standard, at the calibrated phantom offsets.

RAM-safe: only gene-overlapping loci (reads + catalog copies) are retained, so the
genome-wide 40-60 GB catalog precompute is avoided. Reuses b5_em.py helpers.

  python3 b5_fixit.py REF.fa HS1.fa SEGDUPS.bed.gz CHM13_SD.bed CHAIN.gz SAM TRUTH.npz SCORED.npz GENES.bed
"""
import argparse
from collections import defaultdict

import b5_em as em


def read_genes(path):
    genes = []
    with open(path) as f:
        for line in f:
            p = line.split()
            if len(p) < 4 or p[0].startswith(("#", "track", "browser")):
                continue
            genes.append((em.norm(p[0]), int(p[1]), int(p[2]), p[3]))
    return genes


def gene_overlap(genes, c, s, e):
    return [g for gc, gs, ge, g in genes if gc == c and gs < e and ge > s]


def is_phantom(reads, K, N):
    if len(reads) < N:
        return False
    rr = reads[:300]
    cand = [(idx, mm) for idx, (i, m, mm) in enumerate(rr) if len(mm) >= K]
    assigned = set()
    for idx, mm in cand:
        if idx in assigned:
            continue
        sharing = [j for j, (i2, m2, mm2) in enumerate(rr) if j != idx and len(mm & mm2) >= K]
        if len(sharing) + 1 >= N:
            return True
    return False


def em_locus(reads, profiles, a, offsets):
    import numpy as np
    K = len(profiles)
    coef = 1 + a.pen_miss + a.pen_extra
    lenD = [len(D) for D in profiles]
    mmsets = [mm for i, m, mm in reads]
    out = {}
    for off in offsets:
        weights = np.ones(K + 1) / (K + 1)
        assign = np.zeros((len(reads), K + 1))
        for it in range(a.em_iters):
            for ri, mm in enumerate(mmsets):
                scores = np.zeros(K + 1)
                lmm = len(mm)
                for ci in range(K):
                    inter = len(mm & profiles[ci])
                    scores[ci] = inter * coef - a.pen_miss * lenD[ci] - a.pen_extra * lmm
                scores[K] = a.phantom_scale * lmm + off
                scores = scores - scores.max()
                like = np.exp(scores) * weights
                assign[ri] = like / like.sum()
            weights = assign.sum(axis=0) + 1e-6
            weights = weights / weights.sum()
        missing, ref = set(), set()
        for ri, (i, m, mm) in enumerate(reads):
            best = int(assign[ri].argmax())
            (missing if best > 0 else ref).add((i, m))
        out[off] = (missing, ref)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("ref")
    ap.add_argument("hs1")
    ap.add_argument("segdups")
    ap.add_argument("chm13_sd")
    ap.add_argument("chain")
    ap.add_argument("sam")
    ap.add_argument("truth")
    ap.add_argument("scored")
    ap.add_argument("genes")
    ap.add_argument("--K", type=int, default=3)
    ap.add_argument("--N", type=int, default=5)
    ap.add_argument("--em-iters", type=int, default=8)
    ap.add_argument("--pen-miss", type=float, default=0.5)
    ap.add_argument("--pen-extra", type=float, default=0.5)
    ap.add_argument("--phantom-scale", type=float, default=0.5)
    ap.add_argument("--offsets", type=float, nargs="+", default=[-4.0, -2.0])
    a = ap.parse_args()
    import numpy as np
    print("loading references + catalogs + chain...", flush=True)
    hg38 = em.read_fasta(a.ref)
    hs1 = em.read_fasta(a.hs1)
    sd = em.read_bed(a.segdups)
    chm_sd = em.read_bed(a.chm13_sd)
    by_q = em.parse_chains(a.chain)
    cls = np.load(a.truth)["cls"]
    genes = read_genes(a.genes)
    print("genes: " + ", ".join(f"{g} chr{c}:{s:,}-{e:,}" for c, s, e, g in genes), flush=True)

    # Collect reads only at segdup loci that overlap a FixItFelix gene.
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
            lc, ls, le = loc
            if not gene_overlap(genes, lc, ls, le):
                continue
            mm = em.mismatches(p[9], hg38[c], rpos, em.parse_cigar(p[5]))
            i = int(p[0][1:])
            m = 1 if flag & 128 else 0
            loci[loc].append((i, m, frozenset(mm)))
    print(f"gene-overlapping segdup loci with reads: {len(loci)}", flush=True)

    # Catalog restricted to gene loci: lift CHM13 SDs, keep only copies that
    # overlap a gene-overlapping locus (RAM stays tiny).
    print("lifting CHM13 copies onto gene loci...", flush=True)
    gene_loci = list(loci.keys())
    catalog = defaultdict(list)
    for chrom in chm_sd:
        for ss, ee in chm_sd[chrom]:
            for tname, ts, te, div in em.lift_divergence(by_q, hs1, hg38, chrom, ss, ee):
                if not div:
                    continue
                for lc, ls, le in gene_loci:
                    if tname == lc and ts < le and te > ls:
                        catalog[(lc, ls, le)].append((ts, te, div))
    print(f"gene-locus catalog copies: {sum(len(v) for v in catalog.values()):,}", flush=True)

    offsets = sorted(a.offsets)
    # Per-locus EM, then aggregate per gene and overall (dedup by read).
    gene_calls = {g: {off: (set(), set()) for off in offsets} for _, _, _, g in genes}
    total = {off: (set(), set()) for off in offsets}
    print("\nper-locus detail:")
    print("locus | genes | reads | nolin | copies | phantom(K/N)")
    for loc in sorted(gene_loci):
        lc, ls, le = loc
        reads = loci[loc][:300]
        gl = gene_overlap(genes, lc, ls, le)
        profiles = [frozenset()]
        for ts, te, div in catalog.get(loc, []):
            d = frozenset(p for p in div if ls <= p < le)
            if d:
                profiles.append(d)
        profiles = list(dict.fromkeys(profiles))
        nolin = sum(1 for i, m, mm in reads if cls[i, m] == 1)
        ph = is_phantom(reads, a.K, a.N)
        print(f"chr{lc}:{ls:,}-{le:,} | {','.join(gl)} | {len(reads)} | {nolin} | {len(profiles)} | {ph}")
        res = em_locus(reads, profiles, a, offsets)
        for off in offsets:
            missing, ref = res[off]
            tm, tr = total[off]
            tm |= missing
            tr |= ref
            for g in gl:
                gm, gr = gene_calls[g][off]
                gm |= missing
                gr |= ref

    def line(label, missing, ref, nolin_total):
        nm = len(missing)
        nolin_m = sum(1 for i, m in missing if cls[i, m] == 1)
        prec = 100 * nolin_m / nm if nm else 0.0
        rec = 100 * nolin_m / nolin_total if nolin_total else 0.0
        nolin_r = sum(1 for i, m in ref if cls[i, m] == 1)
        prec_r = 100 * nolin_r / len(ref) if ref else 0.0
        enrich = prec / prec_r if prec_r else float("inf")
        return f"{label:22s} | {nm:6,} | {nolin_m:4,} | {prec:8.2f} | {rec:6.1f} | {enrich:6.1f}x"

    for off in offsets:
        print(f"\n=== phantom-offset {off} ===")
        print(f"{'gene/total':22s} | {'missing':>6s} | {'nolin':>4s} | {'prec%':>8s} | {'rec%':>6s} | enrich")
        for c, s, e, g in genes:
            # nolin total reads at this gene's loci (gold positives available)
            gt = set()
            for loc in gene_loci:
                lc, ls, le = loc
                if g in gene_overlap(genes, lc, ls, le):
                    gt |= {(i, m) for i, m, mm in loci[loc][:300]}
            nolin_total = sum(1 for i, m in gt if cls[i, m] == 1)
            missing, ref = gene_calls[g][off]
            print(line(g, missing, ref, nolin_total))
        allreads = {(i, m) for loc in gene_loci for i, m, mm in loci[loc][:300]}
        nolin_total = sum(1 for i, m in allreads if cls[i, m] == 1)
        missing, ref = total[off]
        print(line("ALL (dedup)", missing, ref, nolin_total))


if __name__ == "__main__":
    main()
