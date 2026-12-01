#!/usr/bin/env python3
"""B8 deployable missing-copy annotation: a truth-free companion to the SAM.

Runs the calibrated B5 copy-level EM at the copy-deficit (phantom) loci and emits
a locus-level abstention / enrichment annotation plus optional per-read
missing-copy posteriors. This is the deployable Pillar B signal: it does NOT
change placements (certificate-safe); it flags loci where reads carry aggregate
evidence of an unseen (missing) copy, so downstream callers can abstain or
down-weight there. Distinct from the broad paralog-ambiguity phantom track (B7).

Truth-free: the annotation is the EM missing-copy fraction / posterior, computed
without any truth. If a truth.npz is supplied, validation stats (precision /
recall / enrichment of the missing-copy call vs cls==1 no-linear-truth) are also
reported.

RAM-safe: the CHM13 catalog lift is restricted to the phantom loci (only their
copies are retained), avoiding the genome-wide 40-60 GB precompute. Reuses
b5_em.py helpers.

  python3 b8_annotate.py REF.fa HS1.fa SEGDUPS.bed.gz CHM13_SD.bed CHAIN.gz SAM OUT_PREFIX \
      [--truth TRUTH.npz] [--per-read] [--phantom-offset -2.0]
"""
import argparse
from collections import defaultdict

import b5_em as em


def em_locus(mmsets, profiles, pen_miss, pen_extra, ph_scale, ph_offset, em_iters):
    """Per-read soft assignment over K copies + phantom (index K). Returns the
    (n_reads x K+1) posterior matrix. Identical scoring to b5_em.py."""
    import numpy as np
    K = len(profiles)
    coef = 1 + pen_miss + pen_extra
    lenD = [len(D) for D in profiles]
    weights = np.ones(K + 1) / (K + 1)
    assign = np.zeros((len(mmsets), K + 1))
    for it in range(em_iters):
        for ri, mm in enumerate(mmsets):
            scores = np.zeros(K + 1)
            lmm = len(mm)
            for ci in range(K):
                inter = len(mm & profiles[ci])
                scores[ci] = inter * coef - pen_miss * lenD[ci] - pen_extra * lmm
            scores[K] = ph_scale * lmm + ph_offset
            scores = scores - scores.max()
            like = np.exp(scores) * weights
            assign[ri] = like / like.sum()
        weights = assign.sum(axis=0) + 1e-6
        weights = weights / weights.sum()
    return assign


def locus_stats(reads, assign):
    """Truth-free locus annotation from the EM posterior."""
    import numpy as np
    n = len(reads)
    best = assign.argmax(axis=1)
    missing_post = 1.0 - assign[:, 0]
    n_missing = int((best > 0).sum())
    return {
        "n_reads": n,
        "n_missing": n_missing,
        "missing_fraction": n_missing / n if n else 0.0,
        "mean_missing_post": float(missing_post.mean()) if n else 0.0,
    }


def detect_phantom(loci, K, N, max_loci):
    phantom = []
    for loc, reads in loci.items():
        if len(reads) < N:
            continue
        rr = reads[:300]
        cand = [(idx, mm) for idx, (i, m, mm) in enumerate(rr) if len(mm) >= K]
        assigned = set()
        found = False
        for idx, mm in cand:
            if idx in assigned:
                continue
            sharing = [j for j, (i2, m2, mm2) in enumerate(rr) if j != idx and len(mm & mm2) >= K]
            if len(sharing) + 1 >= N:
                found = True
                for j in [idx] + sharing:
                    assigned.add(j)
        if found:
            phantom.append(loc)
    return phantom[:max_loci]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("ref")
    ap.add_argument("hs1")
    ap.add_argument("segdups")
    ap.add_argument("chm13_sd")
    ap.add_argument("chain")
    ap.add_argument("sam")
    ap.add_argument("out_prefix")
    ap.add_argument("--truth", default=None)
    ap.add_argument("--per-read", action="store_true")
    ap.add_argument("--K", type=int, default=3)
    ap.add_argument("--N", type=int, default=5)
    ap.add_argument("--max-loci", type=int, default=300)
    ap.add_argument("--em-iters", type=int, default=8)
    ap.add_argument("--pen-miss", type=float, default=0.5)
    ap.add_argument("--pen-extra", type=float, default=0.5)
    ap.add_argument("--phantom-scale", type=float, default=0.5)
    ap.add_argument("--phantom-offset", type=float, default=-2.0)
    a = ap.parse_args()
    import numpy as np
    print("loading references + catalogs + chain...", flush=True)
    hg38 = em.read_fasta(a.ref)
    hs1 = em.read_fasta(a.hs1)
    sd = em.read_bed(a.segdups)
    chm_sd = em.read_bed(a.chm13_sd)
    by_q = em.parse_chains(a.chain)
    cls = np.load(a.truth)["cls"] if a.truth else None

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
            i = int(p[0][1:])
            m = 1 if flag & 128 else 0
            loci[loc].append((i, m, frozenset(mm)))
    phantom = detect_phantom(loci, a.K, a.N, a.max_loci)
    print(f"phantom (copy-deficit) loci: {len(phantom)}", flush=True)

    print("lifting CHM13 copies onto phantom loci (RAM-restricted)...", flush=True)
    catalog = defaultdict(list)
    for chrom in chm_sd:
        for ss, ee in chm_sd[chrom]:
            for tname, ts, te, div in em.lift_divergence(by_q, hs1, hg38, chrom, ss, ee):
                if not div:
                    continue
                for lc, ls, le in phantom:
                    if tname == lc and ts < le and te > ls:
                        catalog[(lc, ls, le)].append((ts, te, div))
    print(f"phantom-locus catalog copies: {sum(len(v) for v in catalog.values()):,}", flush=True)

    bed = open(a.out_prefix + ".loci.bed", "w")
    summ = open(a.out_prefix + ".summary.tsv", "w")
    summ.write("chrom\tstart\tend\tn_reads\tn_missing\tmissing_fraction\tmean_missing_post\tn_copies\n")
    pr = open(a.out_prefix + ".reads.tsv", "w") if a.per_read else None
    if pr:
        pr.write("read\tmate\tchrom\tstart\tend\tmissing_post\tbest_copy\n")

    missing_all, ref_all = set(), set()
    nolin_total = 0
    for idx, loc in enumerate(phantom):
        lc, ls, le = loc
        reads = loci[loc][:300]
        profiles = [frozenset()]
        for ts, te, div in catalog.get(loc, []):
            d = frozenset(p for p in div if ls <= p < le)
            if d:
                profiles.append(d)
        profiles = list(dict.fromkeys(profiles))
        mmsets = [mm for i, m, mm in reads]
        assign = em_locus(mmsets, profiles, a.pen_miss, a.pen_extra,
                          a.phantom_scale, a.phantom_offset, a.em_iters)
        st = locus_stats(reads, assign)
        score = int(round(st["missing_fraction"] * 1000))
        bed.write(f"{lc}\t{ls}\t{le}\tmc_{idx}\t{score}\t.\n")
        summ.write(f"{lc}\t{ls}\t{le}\t{st['n_reads']}\t{st['n_missing']}\t"
                   f"{st['missing_fraction']:.4f}\t{st['mean_missing_post']:.4f}\t{len(profiles)}\n")
        best = assign.argmax(axis=1)
        for ri, (i, m, mm) in enumerate(reads):
            (missing_all if best[ri] > 0 else ref_all).add((i, m))
            if cls is not None and cls[i, m] == 1:
                nolin_total += 1
            if pr:
                pr.write(f"r{i}\t{m}\t{lc}\t{ls}\t{le}\t{1 - assign[ri, 0]:.4f}\t{int(best[ri])}\n")
    bed.close()
    summ.close()
    if pr:
        pr.close()
    print(f"wrote {a.out_prefix}.loci.bed / .summary.tsv" + (" / .reads.tsv" if a.per_read else ""))

    if cls is not None:
        nm = len(missing_all)
        nolin_m = sum(1 for i, m in missing_all if cls[i, m] == 1)
        prec = 100 * nolin_m / nm if nm else 0.0
        rec = 100 * nolin_m / nolin_total if nolin_total else 0.0
        nolin_r = sum(1 for i, m in ref_all if cls[i, m] == 1)
        prec_r = 100 * nolin_r / len(ref_all) if ref_all else 0.0
        enrich = prec / prec_r if prec_r else float("inf")
        print(f"\nvalidation vs truth (offset {a.phantom_offset}): missing {nm:,} | nolin {nolin_m} | "
              f"precision {prec:.2f}% | recall {rec:.1f}% | enrichment {enrich:.1f}x")


if __name__ == "__main__":
    main()
