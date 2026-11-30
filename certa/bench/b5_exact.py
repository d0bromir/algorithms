#!/usr/bin/env python3
"""B5 exact-copy EM: base-aware copy identity (breaks the chain-profile precision ceiling).

b5_em.py scored reads by divergence-set overlap (a read mismatch at a position where
the copy differs from GRCh38 was *assumed* to match the copy). That is blunt: both
differing from GRCh38 does not mean equal to each other. This verifies actual base
identity -- a read matches a copy at a position only if read_base == copy_base -- using
the exact CHM13 copy bases (chain base correspondence). Sharper copy identity should
raise precision over the divergence-profile heuristic.

  python3 b5_exact.py REF.fa HS1.fa SEGDUPS.bed.gz CHM13_SD.bed CHAIN.gz SAM TRUTH.npz SCORED.npz [--sweep]
"""
import argparse
import bisect
import gzip
import os
import pickle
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


def parse_chains(path):
    by_q = defaultdict(list)
    with gzip.open(path, "rt") as f:
        cur = None
        for line in f:
            line = line.strip()
            if not line:
                if cur:
                    by_q[cur["qName"]].append(cur)
                cur = None
                continue
            p = line.split()
            if p[0] == "chain":
                if cur:
                    by_q[cur["qName"]].append(cur)
                cur = {"tName": p[2], "tStart": int(p[5]), "qName": p[7],
                       "qSize": int(p[8]), "qMinus": p[9] == "-", "qStart": int(p[10]),
                       "blocks": []}
            elif cur is not None:
                size = int(p[0])
                dt = int(p[1]) if len(p) > 1 else 0
                dq = int(p[2]) if len(p) > 2 else 0
                cur["blocks"].append((size, dt, dq))
        if cur:
            by_q[cur["qName"]].append(cur)
    return by_q


def lift_divergence(by_q, hs1, hg38, chrom, qs, qe):
    """Per GRCh38 target: (contig, ts, te, {grch38_pos: copy_base}) for positions
    where the CHM13 copy base differs from GRCh38 (exact bases, chain correspondence)."""
    out = []
    qchrom = "chr" + chrom if ("chr" + chrom) in hs1 else chrom
    if qchrom not in hs1:
        return out
    qseq = hs1[qchrom]
    comp = {"A": "T", "T": "A", "C": "G", "G": "C"}
    for ch in by_q.get(qchrom, []):
        tname = norm(ch["tName"])
        tseq = hg38.get(tname)
        if tseq is None:
            continue
        a, b = qs, qe
        if ch["qMinus"]:
            a, b = ch["qSize"] - qe, ch["qSize"] - qs
        qpos = ch["qStart"]
        tpos = ch["tStart"]
        div = {}
        tmin = tmax = None
        for size, dt, dq in ch["blocks"]:
            ov_s, ov_e = max(a, qpos), min(b, qpos + size)
            if ov_s < ov_e:
                ts0 = tpos + (ov_s - qpos)
                te0 = tpos + (ov_e - qpos)
                tmin = ts0 if tmin is None else min(tmin, ts0)
                tmax = te0 if tmax is None else max(tmax, te0)
                for k in range(ov_s - qpos, ov_e - qpos):
                    qp = qpos + k
                    tp = tpos + k
                    qb = qseq[qp] if qp < len(qseq) else "N"
                    tb = tseq[tp] if tp < len(tseq) else "N"
                    if ch["qMinus"]:
                        qb = comp.get(qb, "N")
                    if qb != "N" and tb != "N" and qb != tb:
                        div[tp] = qb
            qpos += size + dq
            tpos += size + dt
            if qpos >= b:
                break
        if tmin is not None:
            out.append((tname, tmin, tmax, div))
    return out


def mismatches(seq, ref, rpos, cigar):
    """{grch38_pos: read_base} at mismatch positions."""
    out = {}
    q = 0
    r = rpos
    for op in cigar:
        ln, code = op >> 4, op & 0xF
        if code == 0:
            for k in range(ln):
                if q + k < len(seq) and r + k < len(ref) and seq[q + k] != ref[r + k] and seq[q + k] != "N":
                    out[r + k] = seq[q + k]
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
    ap.add_argument("hs1")
    ap.add_argument("segdups")
    ap.add_argument("chm13_sd")
    ap.add_argument("chain")
    ap.add_argument("sam")
    ap.add_argument("truth")
    ap.add_argument("scored")
    ap.add_argument("--K", type=int, default=3)
    ap.add_argument("--N", type=int, default=5)
    ap.add_argument("--max-loci", type=int, default=300)
    ap.add_argument("--em-iters", type=int, default=8)
    ap.add_argument("--pen-miss", type=float, default=0.5)
    ap.add_argument("--pen-extra", type=float, default=0.5)
    ap.add_argument("--phantom-scale", type=float, default=0.5)
    ap.add_argument("--phantom-offset", type=float, default=-2.0)
    ap.add_argument("--sweep", action="store_true")
    a = ap.parse_args()
    import numpy as np
    print("loading references + catalogs + chain...", flush=True)
    hg38 = read_fasta(a.ref)
    hs1 = read_fasta(a.hs1)
    sd = read_bed(a.segdups)
    chm_sd = read_bed(a.chm13_sd)
    by_q = parse_chains(a.chain)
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
            if c not in hg38:
                continue
            rpos = int(p[3]) - 1
            loc = locus_of(sd, c, rpos)
            if loc is None:
                continue
            mm = mismatches(p[9], hg38[c], rpos, parse_cigar(p[5]))
            i = int(p[0][1:])
            m = 1 if flag & 128 else 0
            loci[loc].append((i, m, mm))

    phantom_loci = []
    for loc, reads in loci.items():
        if len(reads) < a.N:
            continue
        rr = reads[:300]
        cand = [(idx, mm) for idx, (i, m, mm) in enumerate(rr) if len(mm) >= a.K]
        found = False
        assigned = set()
        for idx, mm in cand:
            if idx in assigned:
                continue
            ks = set(mm)
            sharing = [j for j, (i2, m2, mm2) in enumerate(rr) if j != idx and len(ks & set(mm2)) >= a.K]
            if len(sharing) + 1 >= a.N:
                found = True
                for j in [idx] + sharing:
                    assigned.add(j)
        if found:
            phantom_loci.append(loc)
    phantom_loci = phantom_loci[:a.max_loci]
    print(f"phantom loci: {len(phantom_loci)}", flush=True)

    cache_path = f"/dev/shm/a2/b5exact_cache_{a.max_loci}_{a.K}_{a.N}.pkl"
    loci_data = n_copies_total = nolin_total = None
    if os.path.exists(cache_path):
        try:
            with open(cache_path, "rb") as f:
                loci_data, n_copies_total, nolin_total = pickle.load(f)
            print(f"loaded cached loci_data: {len(loci_data)} loci, {n_copies_total} copies", flush=True)
        except Exception:
            loci_data = None
    if loci_data is None:
        print("precomputing exact-copy catalog (lift CHM13 SDs with bases)...", flush=True)
        catalog = defaultdict(list)
        for chrom in chm_sd:
            for ss, ee in chm_sd[chrom]:
                for tname, ts, te, div in lift_divergence(by_q, hs1, hg38, chrom, ss, ee):
                    if div:
                        catalog[tname].append((ts, te, div))
        for tname in catalog:
            catalog[tname].sort()
        print(f"catalog copies: {sum(len(v) for v in catalog.values()):,}", flush=True)
        loci_data = []
        n_copies_total = 0
        for loc in phantom_loci:
            c, ls, le = loc
            reads = loci[loc][:300]
            profiles = [{}]   # c0 = GRCh38 reference (no divergence)
            for ts, te, div in catalog.get(c, []):
                if ts < le and te > ls:
                    d = {p: b for p, b in div.items() if ls <= p < le}
                    if d:
                        profiles.append(d)
            # dedup identical profiles
            seen = set()
            uniq = []
            for d in profiles:
                key = frozenset(d.items())
                if key not in seen:
                    seen.add(key)
                    uniq.append(d)
            profiles = uniq
            n_copies_total += len(profiles)
            loci_data.append((reads, profiles))
        nolin_total = sum(1 for reads, _ in loci_data for i, m, mm in reads if cls[i, m] == 1)
        with open(cache_path, "wb") as f:
            pickle.dump((loci_data, n_copies_total, nolin_total), f)
    print(f"catalog copies (non-redundant) across loci: {n_copies_total}")

    def run(pen_miss, pen_extra, ph_scale, ph_offset):
        missing, ref = set(), set()
        coef = 1 + pen_miss + pen_extra
        for reads, profiles in loci_data:
            K = len(profiles)
            lenD = [len(D) for D in profiles]
            weights = np.ones(K + 1) / (K + 1)
            assign = np.zeros((len(reads), K + 1))
            for it in range(a.em_iters):
                for ri, (i, m, mm) in enumerate(reads):
                    scores = np.zeros(K + 1)
                    lmm = len(mm)
                    for ci in range(K):
                        D = profiles[ci]
                        # exact base identity: read base == copy base at shared positions
                        tm = sum(1 for p, b in mm.items() if D.get(p) == b)
                        scores[ci] = tm * coef - pen_miss * lenD[ci] - pen_extra * lmm
                    scores[K] = ph_scale * lmm + ph_offset
                    scores = scores - scores.max()
                    like = np.exp(scores) * weights
                    assign[ri] = like / like.sum()
                weights = assign.sum(axis=0) + 1e-6
                weights = weights / weights.sum()
            for ri, (i, m, mm) in enumerate(reads):
                best = int(assign[ri].argmax())
                (missing if (best == K or best > 0) else ref).add((i, m))
        return missing, ref

    def stats(missing, ref):
        nm = len(missing)
        nolin_m = sum(1 for i, m in missing if cls[i, m] == 1)
        prec = 100 * nolin_m / nm if nm else 0.0
        rec = 100 * nolin_m / nolin_total if nolin_total else 0.0
        nolin_r = sum(1 for i, m in ref if cls[i, m] == 1)
        prec_r = 100 * nolin_r / len(ref) if ref else 0.0
        enrich = prec / prec_r if prec_r else float("inf")
        return nm, nolin_m, prec, rec, enrich

    if a.sweep:
        print(f"\nexact-copy phantom-offset sweep; nolin in phantom loci = {nolin_total}")
        print("ph_offset | missing | nolin | precision% | recall% | enrichment")
        for off in [-4.0, -3.0, -2.0, -1.5, -1.0, -0.5]:
            missing, ref = run(a.pen_miss, a.pen_extra, a.phantom_scale, off)
            nm, nolin_m, prec, rec, enrich = stats(missing, ref)
            print(f"{off:9.1f} | {nm:7,} | {nolin_m:5,} | {prec:9.2f} | {rec:7.1f} | {enrich:6.1f}x")
    else:
        missing, ref = run(a.pen_miss, a.pen_extra, a.phantom_scale, a.phantom_offset)
        nm, nolin_m, prec, rec, enrich = stats(missing, ref)
        print(f"\nexact-copy EM missing: {nm:,} reads | nolin {nolin_m:,} | precision {prec:.2f}% | "
              f"recall {rec:.1f}% | enrichment {enrich:.1f}x")
        print(f"exact-copy EM reference: {len(ref):,} reads")


if __name__ == "__main__":
    main()
