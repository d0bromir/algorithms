#!/usr/bin/env python3
"""Sequence-resolved insertions near exome targets from a phased assembly aligned to GRCh38 (truth for mei_eval.py).

The rules of sv_truth.py, for insertions only and with their sequence: per haplotype, every alignment of at least
5 kb with MAPQ >= 5 (primary and supplementary) gives its CIGAR insertions of at least 50 bp; the haplotype is
callable where exactly one such alignment covers the reference. The alignment is read as SAM text from stdin, so a
remote BAM can be streamed without storing it:

    samtools view -q 5 https://.../HG005.hap1.bam | asm_insertions.py hap --regions targets.bed --pad 1000 --out h1.json
    asm_insertions.py merge h1.json h2.json --out HG005_ins.json --bed HG005_callable.bed
"""
import argparse
import bisect
import collections
import json
import re
import sys

MIN_LEN, MIN_ALN, MIN_MAPQ, MERGE = 50, 5000, 5, 100
CIGAR = re.compile(r"(\d+)([MIDNSHP=X])")


def load_regions(path, pad):
    out = collections.defaultdict(list)
    for line in open(path):
        t = line.split("\t")
        if len(t) < 3 or line.startswith(("#", "track")):
            continue
        c = t[0][3:] if t[0].startswith("chr") else t[0]
        out[c].append([max(0, int(t[1]) - pad), int(t[2]) + pad])
    for c, v in out.items():
        v.sort()
        m = []
        for s, e in v:
            if m and s <= m[-1][1]:
                m[-1][1] = max(m[-1][1], e)
            else:
                m.append([s, e])
        out[c] = m
    return out


def inside(regions, c, p):
    v = regions.get(c, [])
    i = bisect.bisect_right(v, [p, float("inf")]) - 1
    return i >= 0 and v[i][0] <= p <= v[i][1]


def hap(a):
    regions = load_regions(a.regions, a.pad)
    ins, cover, n = [], collections.defaultdict(list), 0
    for line in sys.stdin:
        t = line.split("\t", 11)
        flag, mapq = int(t[1]), int(t[4])
        if flag & 0x104 or mapq < MIN_MAPQ:
            continue
        c = t[2][3:] if t[2].startswith("chr") else t[2]
        if c not in regions:
            continue
        ops = CIGAR.findall(t[5])
        pos = int(t[3]) - 1
        span = sum(int(x) for x, o in ops if o in "MDN=X")
        if span < MIN_ALN:
            continue
        n += 1
        cover[c].append((pos, pos + span))
        seq, q = t[9], 0
        for x, o in ops:
            x = int(x)
            if o == "I" and x >= MIN_LEN and inside(regions, c, pos):
                ins.append({"chrom": c, "pos": pos, "seq": seq[q:q + x] if seq != "*" else ""})
            if o in "MDN=X":
                pos += x if o != "I" else 0
            if o in "MIS=X":
                q += x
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
    json.dump({"insertions": ins, "once": once, "alignments": n}, open(a.out, "w"))
    print(f"{a.out}: {n} alignments, {len(ins)} insertions >= {MIN_LEN} bp near the regions", file=sys.stderr)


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


def merge(a):
    h = [json.load(open(p)) for p in a.haps]
    merged = []
    for k, x in enumerate(h, 1):
        for e in x["insertions"]:
            m = next((y for y in merged if k not in y["haps"] and y["chrom"] == e["chrom"]
                      and abs(y["pos"] - e["pos"]) <= MERGE
                      and min(len(y["seq"]), len(e["seq"])) / max(len(y["seq"]), len(e["seq"]), 1) >= 0.8), None)
            if m:
                m["haps"].append(k)
            else:
                merged.append(dict(e, haps=[k]))
    cal = intersect(h[0]["once"], h[1]["once"])
    with open(a.bed, "w") as f:
        for c in sorted(cal):
            for s, e in cal[c]:
                f.write(f"{c}\t{s}\t{e}\n")
    json.dump({"insertions": merged}, open(a.out, "w"))
    bp = sum(e - s for v in cal.values() for s, e in v)
    print(f"{len(merged)} insertions; callable {bp / 1e6:.1f} Mb -> {a.out}, {a.bed}")


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("hap")
    p.add_argument("--regions", required=True)
    p.add_argument("--pad", type=int, default=1000)
    p.add_argument("--out", required=True)
    m = sub.add_parser("merge")
    m.add_argument("haps", nargs=2)
    m.add_argument("--out", required=True)
    m.add_argument("--bed", required=True)
    a = ap.parse_args(argv)
    {"hap": hap, "merge": merge}[a.cmd](a)


if __name__ == "__main__":
    main()
