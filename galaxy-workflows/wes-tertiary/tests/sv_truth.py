#!/usr/bin/env python3
"""Structural variants near exome targets from a phased assembly aligned to GRCh38 (truth for sv_eval.py).

Used for the held-out GIAB sample (HG005, HPRC release 2 assembly, aligned by the HPRC with winnowmap); checked first
on HG002 (the T2T Q100 v1.1 assembly as GIAB's dipcall aligned it) against GIAB's v5.0q benchmark.

Per haplotype, every alignment of at least MIN_ALN bp with MAPQ >= MIN_MAPQ (primary and supplementary) gives
  * gaps in its CIGAR: deletions and insertions of at least MIN_LEN bp;
  * the joins between consecutive alignments of one contig (in contig order): on the same chromosome and strand a
    reference jump longer than the contig jump is a deletion, a shorter (or backwards) one an insertion or tandem
    duplication; a strand change is an inversion breakpoint; another chromosome a translocation breakpoint.
The haplotype's callable region is the reference covered by exactly one such alignment. The sample's callable
region is callable in both haplotypes; an SV counts with a genotype (1 or 2 haplotypes: events of the same kind
within MERGE bp with sizes within 20 % are one).

    sv_truth.py --hap1 h1.bam --hap2 h2.bam --regions targets.bed --pad 1000 --out truth.json
"""
import argparse
import collections
import json

import pysam

MIN_LEN = 30          # kept down to 30 bp so calls of 50 bp match truth a little shorter
MIN_ALN = 5000
MIN_MAPQ = 5
MERGE = 100


def chrom_name(c):
    return c[3:] if c.startswith("chr") else c


def load_regions(path, pad):
    by = collections.defaultdict(list)
    for line in open(path):
        if line.startswith(("#", "track", "browser")) or not line.strip():
            continue
        t = line.split("\t")
        by[chrom_name(t[0])].append((max(0, int(t[1]) - pad), int(t[2]) + pad))
    out = {}
    for c, iv in by.items():
        iv.sort()
        m = [list(iv[0])]
        for s, e in iv[1:]:
            if s <= m[-1][1]:
                m[-1][1] = max(m[-1][1], e)
            else:
                m.append([s, e])
        out[c] = m
    return out


def in_regions(regions, c, pos):
    import bisect
    iv = regions.get(c)
    if not iv:
        return False
    i = bisect.bisect_right(iv, [pos, float("inf")]) - 1
    return i >= 0 and iv[i][0] <= pos < iv[i][1]


def query_span(a):
    """(start, end) of the aligned part on the contig, in the contig's own orientation"""
    cig = a.cigartuples
    lead = cig[0][1] if cig[0][0] in (4, 5) else 0
    tail = cig[-1][1] if cig[-1][0] in (4, 5) else 0
    qlen = sum(n for op, n in cig if op in (0, 1, 4, 5, 7, 8))
    s, e = lead, qlen - tail
    return (qlen - e, qlen - s) if a.is_reverse else (s, e)


def haplotype(path, regions):
    events, cover = [], collections.defaultdict(list)
    by_contig = collections.defaultdict(list)
    with pysam.AlignmentFile(path) as bam:
        for a in bam.fetch(until_eof=True):
            if a.is_unmapped or a.is_secondary or a.mapping_quality < MIN_MAPQ:
                continue
            if a.reference_end - a.reference_start < MIN_ALN:
                continue
            c = chrom_name(a.reference_name)
            cover[c].append((a.reference_start, a.reference_end))
            pos = a.reference_start
            for op, n in a.cigartuples:
                if op == 2 and n >= MIN_LEN:
                    events.append({"chrom": c, "pos": pos, "end": pos + n, "type": "DEL", "len": n})
                elif op == 1 and n >= MIN_LEN:
                    events.append({"chrom": c, "pos": pos, "end": pos, "type": "INS", "len": n})
                if op in (0, 2, 3, 7, 8):
                    pos += n
            qs, qe = query_span(a)
            by_contig[a.query_name].append((qs, qe, c, a.reference_start, a.reference_end, a.is_reverse))
    for parts in by_contig.values():
        parts.sort()
        for x, y in zip(parts, parts[1:]):
            (qs1, qe1, c1, s1, e1, r1), (qs2, qe2, c2, s2, e2, r2) = x, y
            if c1 != c2:
                a = (c1, s1 if r1 else e1)
                b = (c2, e2 if r2 else s2)
                for c, p in (a, b):
                    events.append({"chrom": c, "pos": p, "end": p, "type": "BND", "len": None,
                                   "mate": f"{b[0]}:{b[1]}" if (c, p) == a else f"{a[0]}:{a[1]}"})
                continue
            if r1 != r2:
                p1 = s1 if r1 else e1
                p2 = e2 if r2 else s2
                lo, hi = sorted((p1, p2))
                events.append({"chrom": c1, "pos": lo, "end": hi, "type": "INV", "len": hi - lo})
                continue
            qgap = qs2 - qe1
            if not r1:
                rgap, at, to = s2 - e1, e1, s2
            else:
                rgap, at, to = s1 - e2, e2, s1
            d = rgap - qgap
            if d >= MIN_LEN:
                events.append({"chrom": c1, "pos": at, "end": at + d, "type": "DEL", "len": d})
            elif -d >= MIN_LEN:
                events.append({"chrom": c1, "pos": min(at, to), "end": min(at, to), "type": "INS", "len": -d,
                               "join": "dup" if rgap < 0 else "ins"})
    once = {}
    for c, iv in cover.items():
        pts = sorted([(s, 1) for s, _e in iv] + [(e, -1) for _s, e in iv])
        depth, prev, out = 0, None, []
        for p, d in pts:
            if depth == 1 and prev is not None and p > prev:
                if out and out[-1][1] == prev:
                    out[-1][1] = p
                else:
                    out.append([prev, p])
            depth += d
            prev = p
        once[c] = out
    near = [e for e in events if in_regions(regions, e["chrom"], e["pos"]) or in_regions(regions, e["chrom"], e["end"])
            or (e["type"] == "DEL" and overlaps(regions, e["chrom"], e["pos"], e["end"]))]
    return near, once


def overlaps(regions, c, s, e):
    import bisect
    iv = regions.get(c, [])
    i = max(0, bisect.bisect_right(iv, [s, float("inf")]) - 1)
    while i < len(iv) and iv[i][0] < e:
        if iv[i][1] > s:
            return True
        i += 1
    return False


def intersect(a, b):
    out = {}
    for c in set(a) & set(b):
        x, y, i, j, r = a[c], b[c], 0, 0, []
        while i < len(x) and j < len(y):
            s, e = max(x[i][0], y[j][0]), min(x[i][1], y[j][1])
            if s < e:
                r.append([s, e])
            if x[i][1] < y[j][1]:
                i += 1
            else:
                j += 1
        out[c] = r
    return out


def clip(callable_, regions):
    return {c: v for c, v in intersect(callable_, regions).items() if v}


def same(a, b):
    if a["chrom"] != b["chrom"] or a["type"] != b["type"] or abs(a["pos"] - b["pos"]) > MERGE:
        return False
    if a["len"] and b["len"]:
        return min(a["len"], b["len"]) / max(a["len"], b["len"]) >= 0.8
    return True


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--hap1", required=True)
    ap.add_argument("--hap2", required=True)
    ap.add_argument("--regions", required=True)
    ap.add_argument("--pad", type=int, default=1000)
    ap.add_argument("--out", required=True)
    a = ap.parse_args(argv)
    regions = load_regions(a.regions, a.pad)
    e1, c1 = haplotype(a.hap1, regions)
    e2, c2 = haplotype(a.hap2, regions)
    merged = []
    for hap, ev in ((1, e1), (2, e2)):
        for e in ev:
            m = next((x for x in merged if hap not in x["haps"] and same(x, e)), None)
            if m:
                m["haps"].append(hap)
            else:
                merged.append(dict(e, haps=[hap]))
    callable_ = clip(intersect(c1, c2), regions)
    json.dump({"events": merged, "callable": callable_,
               "callable_bp": sum(e - s for v in callable_.values() for s, e in v),
               "region_bp": sum(e - s for v in regions.values() for s, e in v)}, open(a.out, "w"))
    cnt = collections.Counter((x["type"], len(x["haps"])) for x in merged if (x["len"] or 50) >= 50)
    print(a.out, dict(sorted(cnt.items())), "callable", round(sum(e - s for v in callable_.values() for s, e in v) / 1e6, 1),
          "of", round(sum(e - s for v in regions.values() for s, e in v) / 1e6, 1), "Mb")


if __name__ == "__main__":
    main()
