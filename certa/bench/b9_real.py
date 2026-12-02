#!/usr/bin/env python3
"""B9 real-data validation: population copy-expansion frequencies from HPRC
haplotypes reweight the missing-copy EM.

For each B5 phantom locus (GRCh38), tally how many segdup copies each of N HPRC
haplotypes carries there (lift the haplotype's SEDEF segdup intervals to GRCh38 via
its chain), then set the EM phantom prior to the population copy-expansion frequency
f_extra = fraction of haplotypes above the median copy count. Compare uniform-init EM
vs the frequency-prior EM (b9_freq.em) on HG002 truth.

The HPRC chain is GRCh38(query) -> assembly(target); we lift assembly(target)
intervals back to GRCh38(query). Segdup contigs use PanSN names (HGxxxx#h#CM...);
the chain uses bare CM names. Only main-chromosome (CM*) copies are liftable; copies
on small unplaced contigs are not captured (documented limitation).

  python3 b9_real.py REF.fa HS1.fa SEGDUPS.bed.gz CHM13_SD.bed CHAIN.gz SAM TRUTH.npz HAP_DIR
"""
import argparse
import glob
import gzip
import os
from collections import defaultdict

import b5_em as em
import b9_freq as bf


def parse_chain_by_target(path):
    by_t = defaultdict(list)
    with gzip.open(path, "rt") as f:
        cur = None
        for line in f:
            line = line.strip()
            if not line:
                if cur:
                    by_t[cur["tName"]].append(cur)
                cur = None
                continue
            p = line.split()
            if p[0] == "chain":
                if cur:
                    by_t[cur["tName"]].append(cur)
                cur = {"tName": p[2], "tStart": int(p[5]), "qName": p[7], "qSize": int(p[8]),
                       "qMinus": p[9] == "-", "qStart": int(p[10]), "blocks": []}
            elif cur is not None:
                size = int(p[0])
                dt = int(p[1]) if len(p) > 1 else 0
                dq = int(p[2]) if len(p) > 2 else 0
                cur["blocks"].append((size, dt, dq))
        if cur:
            by_t[cur["tName"]].append(cur)
    return by_t


def build_index(chs):
    """Precompute per-chain block target/query start arrays for bisect-based lifting."""
    import bisect
    idx = []
    for ch in chs:
        t_starts, t_ends, q_starts = [], [], []
        tpos, qpos = ch["tStart"], ch["qStart"]
        for size, dt, dq in ch["blocks"]:
            t_starts.append(tpos)
            t_ends.append(tpos + size)
            q_starts.append(qpos)
            tpos += size + dt
            qpos += size + dq
        idx.append({"t_starts": t_starts, "t_ends": t_ends, "q_starts": q_starts,
                    "qName": em.norm(ch["qName"]), "qSize": ch["qSize"], "qMinus": ch["qMinus"]})
    return idx


def lift_indexed(idx, a, b):
    import bisect
    out = []
    for ch in idx:
        te = ch["t_ends"]
        ts = ch["t_starts"]
        qs_arr = ch["q_starts"]
        i = bisect.bisect_right(te, a)
        n = len(ts)
        while i < n and ts[i] < b:
            ov_s = a if a > ts[i] else ts[i]
            ov_e = b if b < te[i] else te[i]
            qs = qs_arr[i] + (ov_s - ts[i])
            qe = qs_arr[i] + (ov_e - ts[i])
            if ch["qMinus"]:
                qs, qe = ch["qSize"] - qe, ch["qSize"] - qs
            out.append((ch["qName"], qs, qe))
            i += 1
    return out


def pansn(c):
    return c.split("#")[-1]


def hap_copy_counts(hap_dir, phantom):
    """Per phantom locus: list of copy counts, one per haplotype."""
    phantom_chroms = {lc for lc, ls, le in phantom}
    counts = {loc: [] for loc in phantom}
    hap_dirs = sorted(d for d in glob.glob(os.path.join(hap_dir, "*")) if os.path.isdir(d))
    for hd in hap_dirs:
        sd = os.path.join(hd, "sd.bed")
        ch = os.path.join(hd, "ch.chain.gz")
        if not (os.path.exists(sd) and os.path.exists(ch)):
            continue
        by_t = parse_chain_by_target(ch)
        # assembly contig -> GRCh38 chrom (only those hitting a phantom chrom); bisect index
        contig_index = {}
        for tname, chs in by_t.items():
            qc = em.norm(chs[0]["qName"])
            if qc in phantom_chroms:
                contig_index[tname] = build_index(chs)
        lifted = defaultdict(set)
        with open(sd) as f:
            for line in f:
                if line.startswith("#"):
                    continue
                p = line.split("\t")
                if len(p) < 12:
                    continue
                for ci, si, ei in ((0, 1, 2), (9, 10, 11)):
                    ctg = pansn(p[ci])
                    idx = contig_index.get(ctg)
                    if idx is None:
                        continue
                    for c, s, e in lift_indexed(idx, int(p[si]), int(p[ei])):
                        lifted[c].add((s, e))
        for loc in phantom:
            lc, ls, le = loc
            n = sum(1 for s, e in lifted.get(lc, ()) if s < le and e > ls)
            counts[loc].append(n)
    return counts, len(hap_dirs)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("ref")
    ap.add_argument("hs1")
    ap.add_argument("segdups")
    ap.add_argument("chm13_sd")
    ap.add_argument("chain")
    ap.add_argument("sam")
    ap.add_argument("truth")
    ap.add_argument("hap_dir")
    ap.add_argument("--K", type=int, default=3)
    ap.add_argument("--N", type=int, default=5)
    ap.add_argument("--max-loci", type=int, default=300)
    ap.add_argument("--phantom-offset", type=float, default=-2.0)
    a = ap.parse_args()
    import numpy as np
    import pickle
    cls = np.load(a.truth)["cls"]
    cache_path = f"/dev/shm/a2/b9/catalog_cache_{a.max_loci}_{a.K}_{a.N}.pkl"
    if os.path.exists(cache_path):
        with open(cache_path, "rb") as f:
            phantom, catalog, loci = pickle.load(f)
        print(f"loaded cached catalog: {len(phantom)} phantom loci", flush=True)
    else:
        print("loading references + catalogs + chain...", flush=True)
        hg38 = em.read_fasta(a.ref)
        hs1 = em.read_fasta(a.hs1)
        sd = em.read_bed(a.segdups)
        chm_sd = em.read_bed(a.chm13_sd)
        by_q = em.parse_chains(a.chain)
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
        phantom = []
        for loc, reads in loci.items():
            if len(reads) < a.N:
                continue
            rr = reads[:300]
            cand = [(idx, mm) for idx, (i, m, mm) in enumerate(rr) if len(mm) >= a.K]
            assigned = set()
            found = False
            for idx, mm in cand:
                if idx in assigned:
                    continue
                sharing = [j for j, (i2, m2, mm2) in enumerate(rr) if j != idx and len(mm & mm2) >= a.K]
                if len(sharing) + 1 >= a.N:
                    found = True
                    for j in [idx] + sharing:
                        assigned.add(j)
            if found:
                phantom.append(loc)
        phantom = phantom[:a.max_loci]
        print(f"phantom loci: {len(phantom)}", flush=True)
        print("lifting CHM13 catalog onto phantom loci...", flush=True)
        catalog = defaultdict(list)
        for chrom in chm_sd:
            for ss, ee in chm_sd[chrom]:
                for tname, ts, te, div in em.lift_divergence(by_q, hs1, hg38, chrom, ss, ee):
                    if not div:
                        continue
                    for lc, ls, le in phantom:
                        if tname == lc and ts < le and te > ls:
                            catalog[(lc, ls, le)].append((ts, te, div))
        loci = {loc: loci[loc][:300] for loc in phantom}
        with open(cache_path, "wb") as f:
            pickle.dump((phantom, dict(catalog), loci), f)

    print("tallying HPRC haplotype copy counts...", flush=True)
    counts, n_hap = hap_copy_counts(a.hap_dir, phantom)
    print(f"haplotypes: {n_hap}", flush=True)

    f_extra = {}
    print("\nper-locus HPRC copy counts (median / max / f_extra):")
    for loc in phantom:
        cc = counts[loc]
        if not cc:
            f_extra[loc] = 0.0
            continue
        med = float(np.median(cc))
        fe = sum(1 for x in cc if x > med) / len(cc)
        f_extra[loc] = fe
    nz = [loc for loc in phantom if f_extra[loc] > 0]
    print(f"loci with f_extra>0: {len(nz)} / {len(phantom)}; "
          f"mean f_extra (all) = {np.mean([f_extra[l] for l in phantom]):.3f}")
    for loc in nz[:10]:
        cc = counts[loc]
        print(f"  chr{loc[0]}:{loc[1]:,}-{loc[2]:,} median={np.median(cc):.0f} max={max(cc)} f_extra={f_extra[loc]:.2f}")

    def run(use_freq):
        missing, ref = set(), set()
        for loc in phantom:
            lc, ls, le = loc
            reads = loci[loc][:300]
            profiles = [frozenset()]
            for ts, te, div in catalog.get(loc, []):
                d = frozenset(p for p in div if ls <= p < le)
                if d:
                    profiles.append(d)
            profiles = list(dict.fromkeys(profiles))
            mmsets = [mm for i, m, mm in reads]
            K = len(profiles)
            if use_freq:
                fe = f_extra[loc]
                fp = [(1 - fe) / K] * K + [fe]
                assign = bf.em(mmsets, profiles, ph_offset=a.phantom_offset,
                               freq_prior=fp, alpha=float(len(reads)))
            else:
                assign = bf.em(mmsets, profiles, ph_offset=a.phantom_offset,
                               freq_prior=None, alpha=0.0)
            best = assign.argmax(axis=1)
            for ri, (i, m, mm) in enumerate(reads):
                (missing if best[ri] > 0 else ref).add((i, m))
        return missing, ref

    nolin_total = sum(1 for loc in phantom for i, m, mm in loci[loc][:300] if cls[i, m] == 1)

    def stats(missing, ref):
        nm = len(missing)
        nolin_m = sum(1 for i, m in missing if cls[i, m] == 1)
        prec = 100 * nolin_m / nm if nm else 0.0
        rec = 100 * nolin_m / nolin_total if nolin_total else 0.0
        nolin_r = sum(1 for i, m in ref if cls[i, m] == 1)
        prec_r = 100 * nolin_r / len(ref) if ref else 0.0
        enrich = prec / prec_r if prec_r else float("inf")
        return nm, nolin_m, prec, rec, enrich

    print(f"\n=== EM comparison (offset {a.phantom_offset}; nolin in phantom loci = {nolin_total}) ===")
    print(f"{'mode':22s} | {'missing':>7s} | {'nolin':>5s} | {'prec%':>7s} | {'rec%':>6s} | enrich")
    for label, uf in [("uniform (B5)", False), ("HPRC frequency prior", True)]:
        missing, ref = run(uf)
        nm, nolin_m, prec, rec, enrich = stats(missing, ref)
        print(f"{label:22s} | {nm:7,} | {nolin_m:5,} | {prec:7.2f} | {rec:6.1f} | {enrich:6.1f}x")


if __name__ == "__main__":
    main()
