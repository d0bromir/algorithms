#!/usr/bin/env python3
"""B4: copy catalog from CHM13 segdups lifted to GRCh38.

The missing-copy class is a paralog *collapsed onto* a GRCh38 locus (B2). This
builds the copy catalog: lift every CHM13 v2.0 SEDEF segdup region to GRCh38 via
the hs1ToHg38 chain, group the lifted intervals by GRCh38 locus, and count how
many distinct CHM13 copies map to each locus. A locus with >= 2 CHM13 copies is a
**collapse** -- GRCh38 represents multiple CHM13 copies as one, so the extra copies
are the missing-copy candidates. This catalog anchors the B5 haplotype clusters
(which copies are absent from GRCh38).

  python3 b4_catalog.py CHAIN.gz CHM13_SD.bed OUT_PREFIX [--min-copies 2]

CHAIN.gz hs1ToHg38.over.chain (target hg38, query hs1); CHM13_SD.bed
chm13v2.0_SD.bed (chrom start end partner ...). Writes OUT_PREFIX.collapsed.bed
(GRCh38 loci with >= min-copies CHM13 copies) and prints summary stats.
"""
import argparse
import gzip
from collections import defaultdict


def parse_chains(path):
    """Index chains by query (hs1) contig: list of (tName, tStart, qStart, qMinus,
    qSize, blocks[(size,dt,dq)])."""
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


def lift(by_q, chrom, s, e):
    """Lift a query (hs1) interval [s,e) to target (hg38) intervals."""
    out = []
    for ch in by_q.get(chrom, []):
        qs, qe = s, e
        if ch["qMinus"]:
            qs, qe = ch["qSize"] - e, ch["qSize"] - s
        qpos = ch["qStart"]
        tpos = ch["tStart"]
        for size, dt, dq in ch["blocks"]:
            a, b = max(qs, qpos), min(qe, qpos + size)
            if a < b:
                out.append((ch["tName"], tpos + (a - qpos), tpos + (b - qpos)))
            qpos += size + dq
            tpos += size + dt
            if qpos >= qe:
                break
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("chain")
    ap.add_argument("sd")
    ap.add_argument("out")
    ap.add_argument("--min-copies", type=int, default=2)
    a = ap.parse_args()
    print("parsing chain...", flush=True)
    by_q = parse_chains(a.chain)
    print(f"chain query contigs: {len(by_q)}", flush=True)
    # lift each CHM13 SD region; collect (target locus interval, source id)
    lifted = []   # (tName, ts, te, src_id)
    n_sd = n_lifted = 0
    with open(a.sd) as f:
        for line in f:
            p = line.split()
            if len(p) < 3:
                continue
            chrom, s, e = p[0], int(p[1]), int(p[2])
            n_sd += 1
            src = f"{chrom}:{s}-{e}"
            for tName, ts, te in lift(by_q, chrom, s, e):
                lifted.append((tName, ts, te, src))
                n_lifted += 1
    print(f"CHM13 SD regions: {n_sd:,}; lifted intervals: {n_lifted:,}", flush=True)
    # group lifted intervals by GRCh38 locus (merge overlaps), count distinct sources
    by_t = defaultdict(list)
    for tName, ts, te, src in lifted:
        by_t[tName].append((ts, te, src))
    collapsed = []
    n_loci = 0
    for tName in sorted(by_t):
        iv = sorted(by_t[tName])
        # merge overlapping intervals, tracking distinct sources
        clusters = []
        for ts, te, src in iv:
            if clusters and ts <= clusters[-1][1]:
                clusters[-1][1] = max(clusters[-1][1], te)
                clusters[-1][2].add(src)
            else:
                clusters.append([ts, te, {src}])
        for ts, te, srcs in clusters:
            n_loci += 1
            if len(srcs) >= a.min_copies:
                collapsed.append((tName, ts, te, len(srcs)))
    with open(a.out + ".collapsed.bed", "w") as f:
        for tName, ts, te, n in collapsed:
            f.write(f"{tName}\t{ts}\t{te}\t{n}\n")
    total_extra = sum(n - 1 for _, _, _, n in collapsed)
    print(f"\nGRCh38 loci (merged lifted SD): {n_loci:,}")
    print(f"Collapsed loci (>= {a.min_copies} CHM13 copies): {len(collapsed):,}")
    print(f"Extra (missing) copies implied: {total_extra:,}")
    print(f"Wrote {a.out}.collapsed.bed")
    print("Top 15 collapsed loci by copy count:")
    for tName, ts, te, n in sorted(collapsed, key=lambda r: -r[3])[:15]:
        print(f"  {tName}:{ts}-{te}  {n} CHM13 copies")


if __name__ == "__main__":
    main()
