#!/usr/bin/env python3
"""B6 copy-specific resolution, step 2: compare phantom reads' CHM13 vs GRCh38
placements. Map phantom reads to CHM13 (source copy) and GRCh38; lift the CHM13
placement to GRCh38 via the chain. If the lifted CHM13 locus differs from the
GRCh38 mapping locus, the read's source copy is not where GRCh38 placed it -- a
missing-copy candidate. Validates no-linear-truth enrichment for discordant vs
concordant phantom reads.

  python3 b6_analyze.py CHM13.sam GRCh38.sam CHAIN.gz TRUTH.npz
"""
import argparse
import gzip
from collections import defaultdict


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


def lift_point(by_q, chrom, pos):
    """Lift a query (hs1) point to target (hg38) positions (list)."""
    out = []
    for ch in by_q.get(chrom, []):
        q = pos
        if ch["qMinus"]:
            q = ch["qSize"] - pos - 1
        qpos = ch["qStart"]
        tpos = ch["tStart"]
        for size, dt, dq in ch["blocks"]:
            if qpos <= q < qpos + size:
                out.append((ch["tName"], tpos + (q - qpos)))
                break
            qpos += size + dq
            tpos += size + dt
            if qpos > q:
                break
    return out


def read_placements(sam):
    pl = {}
    with open(sam) as f:
        for line in f:
            if line[0] == "@":
                continue
            p = line.split("\t", 6)
            flag = int(p[1])
            if flag & (256 | 2048 | 4):
                continue
            pl[p[0]] = (p[2], int(p[3]) - 1)
    return pl


def norm(c):
    return c[3:] if c.startswith("chr") else c


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("chm13_sam")
    ap.add_argument("grch38_sam")
    ap.add_argument("chain")
    ap.add_argument("truth")
    a = ap.parse_args()
    import numpy as np
    print("parsing chain + placements...", flush=True)
    by_q = parse_chains(a.chain)
    chm = read_placements(a.chm13_sam)
    gr = read_placements(a.grch38_sam)
    cls = np.load(a.truth)["cls"]

    discordant, concordant, unmapped = [], [], []
    for name, (cc, cp) in chm.items():
        if name not in gr:
            unmapped.append(name)
            continue
        gc, gp = gr[name]
        lifted = lift_point(by_q, cc, cp)
        # concordant if any lifted point is on the GRCh38 mapping contig within 150bp
        conc = any(norm(tc) == norm(gc) and abs(tp - gp) <= 150 for tc, tp in lifted)
        (concordant if conc else discordant).append(name)

    def enrich(names, label):
        if not names:
            print(f"{label}: 0")
            return
        n = len(names)
        nolin = mis = 0
        for nm in names:
            i, m = nm.split("_")
            i, m = int(i), int(m)
            if cls[i, m] == 1:
                nolin += 1
        print(f"{label}: {n:,} reads | no-linear-truth {nolin:,} ({100*nolin/n:.2f}%)")

    print(f"\nphantom reads mapped to CHM13: {len(chm):,}")
    enrich(discordant, "discordant (CHM13 source copy != GRCh38 locus)")
    enrich(concordant, "concordant (CHM13 lifts to GRCh38 locus)")
    enrich(unmapped, "no GRCh38 mapping")


if __name__ == "__main__":
    main()
