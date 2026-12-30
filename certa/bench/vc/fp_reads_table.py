#!/usr/bin/env python3
"""fp_reads_table.py DIR [--locus 150]: the reads at false SNV sites against the sample's own genome
(results/truth_2026-12_fp_reads/PLAN.txt). DIR holds sites.tsv (fp_sites.py), reads.tsv (fp_site_reads.py, runs
S_t2trefit, S_refit, minibwa, bwa-mem2), recs_RUN.tsv (every target record of the site reads per run), feat.tsv
(the --t2t --feature-tags run's primary records of the site pairs, genome-wide) and truth.tsv (fp_truth_tsv.py).

Counted reads are those DeepVariant counts: MAPQ >= 5, base quality >= 10 at the site. A record is placed right
if its mate's truth is on the same contig (chrY PARs moved to chrX) with the unclipped leftmost base within LOCUS
bp of the truth's, misplaced if the truth is elsewhere, "no linear" if the mate's origin does not project to
GRCh38, and unknown if the mate has no label. Prints the reading rule's verdict and the reported tables."""
import argparse
import re
from collections import Counter, defaultdict

PAR_Y = ((10000, 2781479, 10000), (56887902, 57217415, 155701382))  # 0-based (y0, y1, x0), truth_lift.py
LEAD = re.compile(r"^(\d+)[SH]")
CLS_NAME = {0: "none on T2T", 1: "T2T: here", 2: "T2T: elsewhere in GRCh38", 3: "T2T: CHM13 only"}

ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument("dir")
ap.add_argument("--locus", type=int, default=150)
a = ap.parse_args()
D = a.dir


def tsv(name):
    with open(f"{D}/{name}") as f:
        return [line.rstrip("\n").split("\t") for line in f if line.strip()]


def par_x(contig, pos1):
    if contig == "Y":
        for y0, y1, x0 in PAR_Y:
            if y0 <= pos1 - 1 < y1:
                return "X", pos1 + x0 - y0
    return contig, pos1


def left(pos, cigar):
    m = LEAD.match(cigar)
    return int(pos) - (int(m.group(1)) if m else 0)


truth = {}
for q, m, cls, contig, tp, ts, hap, src in tsv("truth.tsv"):
    truth[(q, m)] = (int(cls), contig, int(tp), int(ts), int(src))


def judge(q, m, contig, pos, cigar, flag):
    """right / misplaced / nolinear / unknown, and whether the strand disagrees with the truth."""
    t = truth.get((q, m))
    if t is None or t[0] in (2, 3):
        return "unknown", False
    if t[0] == 1:
        return "nolinear", False
    c, p = par_x(contig, left(pos, cigar))
    right = c == t[1] and abs(p - t[2]) <= a.locus
    return ("right" if right else "misplaced"), right and ((int(flag) >> 4) & 1) != t[3]


sites = {}
for s in tsv("sites.tsv"):
    sites[f"{s[1]}:{s[2]}"] = dict(set=s[0], cls=s[3], kind=s[4], tcl=s[5], false=s[10])
reads = defaultdict(list)  # (run, site) -> records
for r in tsv("reads.tsv"):
    reads[(r[4], r[1])].append(dict(q=r[5], m=r[6], flag=r[7], contig=r[8], pos=r[9], mapq=int(r[10]), cigar=r[11],
                                     bq=int(r[13]), false=r[14] == "1", xt=r[15], xb=r[16]))
recs = {}
for run in ("S_t2trefit", "S_refit", "minibwa", "bwa-mem2"):
    d = {}
    for r in tsv(f"recs_{run}.tsv"):
        d[(r[1], r[2])] = dict(flag=int(r[3]), contig=r[4], pos=r[5], mapq=int(r[6]), cigar=r[7])
    recs[run] = d
feat = {}
for r in tsv("feat.tsv"):
    tags = dict(t.split(":", 2)[0::2] for t in (r[7].split(" ") if len(r) > 7 and r[7] else []))
    feat[(r[0], r[1])] = dict(flag=int(r[2]), contig=r[3], pos=r[4], mapq=int(r[5]), cigar=r[6], tags=tags)


def counted(rec):
    return rec["mapq"] >= 5 and rec["bq"] >= 10


def site_reads(run, site):
    """The false-allele reads DeepVariant counts, with their judgement."""
    out = []
    for rec in reads.get((run, site), []):
        if rec["false"] and counted(rec):
            j, flip = judge(rec["q"], rec["m"], rec["contig"], rec["pos"], rec["cigar"], rec["flag"])
            out.append((rec, j, flip))
    return out


def verdict(run, st_set, cls):
    keys = [k for k, v in sites.items() if v["set"] == st_set and v["cls"] == cls]
    n_counted = n_driven = 0
    pooled = Counter()
    flips = 0
    for k in keys:
        rs = site_reads(run, k)
        c = Counter(j for _, j, _ in rs)
        pooled.update(c)
        flips += sum(f for _, _, f in rs)
        lab = c["right"] + c["misplaced"]
        if lab >= 2:
            n_counted += 1
            n_driven += c["misplaced"] * 2 > lab
    return len(keys), n_counted, n_driven, pooled, flips


print(f"# Reads at false SNV sites against the truth (locus {a.locus} bp)\n")
print("| sites | class | run | sites | counted (>= 2 labelled false-allele reads) | misplacement-driven | "
      "false-allele reads: right | misplaced | no linear truth | unknown | right locus, wrong strand |")
print("|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|")
res = {}
for st_set, run in (("A_only", "S_t2trefit"), ("B_only", "minibwa")):
    for cls in ("lowmap", "segdup", "other"):
        n, nc, nd, p, fl = verdict(run, st_set, cls)
        res[(st_set, cls)] = (n, nc, nd)
        print(f"| {'CERTA-only' if st_set == 'A_only' else 'minibwa-only'} | {cls} | {run} | {n} | {nc} | {nd} | "
              f"{p['right']} | {p['misplaced']} | {p['nolinear']} | {p['unknown']} | {fl} |")
n, nc, nd = res[("A_only", "lowmap")]
if nc * 2 < n:
    v = "no conclusion: fewer than half of the CERTA-only low-map sites have 2 labelled false-allele reads"
elif nd * 2 >= nc:
    v = "misplaced reads make the calls"
else:
    v = "reads placed right carry most false alleles"
print(f"\nRule (CERTA-only low-map sites): {n} sites, {nc} counted, {nd} misplacement-driven -> {v}.\n")


def mb_state(q, m, run="minibwa"):
    """What another run does with a read: its record in the targets judged against the truth, with its MAPQ."""
    r = recs[run].get((q, m))
    if r is None:
        return "not in the targets"
    if r["flag"] & 4:
        return "unmapped"
    j, _ = judge(q, m, r["contig"], r["pos"], r["cigar"], r["flag"])
    band = "MAPQ >= 5" if r["mapq"] >= 5 else "MAPQ < 5"
    return f"{j}, {band}" if j in ("right", "misplaced") else f"{j} truth, {band}"


def tdist(q, m, site):
    t = truth.get((q, m))
    c, p = site.split(":")
    if t is None or t[0] != 0:
        return "-"
    if t[1] != c:
        return "other contig"
    d = abs(t[2] - int(p))
    return "within 10 kb" if d <= 10000 else ("within 1 Mb" if d <= 1000000 else "same contig, > 1 Mb")


for cls_set in (("lowmap",), ("segdup",), ("other",)):
    cls = cls_set[0]
    rows = []
    for k, v in sites.items():
        if v["set"] == "A_only" and v["cls"] == cls:
            for rec, j, _ in site_reads("S_t2trefit", k):
                rows.append((k, rec, j))
    if not rows:
        continue
    print(f"\n## CERTA's false-allele reads at the CERTA-only {cls} sites ({len(rows)} reads)\n")
    for j in ("misplaced", "right", "nolinear", "unknown"):
        sub = [(k, rec) for k, rec, jj in rows if jj == j]
        if not sub:
            continue
        print(f"\n### {j}: {len(sub)}\n")
        tabs = {"tier (XT)": Counter(), "XB": Counter(), "MAPQ with --t2t": Counter(), "MAPQ without --t2t": Counter(),
                "T2T class (XC)": Counter(), "minibwa": Counter(), "BWA-MEM2": Counter(), "truth from the site": Counter()}
        for k, rec in sub:
            key = (rec["q"], rec["m"])
            f = feat.get(key)
            tabs["tier (XT)"][f["tags"].get("XT", "-") if f else "no feat record"] += 1
            tabs["XB"][f["tags"].get("XB", "-") if f else "no feat record"] += 1
            q0 = rec["mapq"]
            tabs["MAPQ with --t2t"]["5-19" if q0 < 20 else ("20-49" if q0 < 50 else "50-60")] += 1
            r0 = recs["S_refit"].get(key)
            if r0 is None:
                tabs["MAPQ without --t2t"]["not in the targets"] += 1
            else:
                q1 = r0["mapq"]
                tabs["MAPQ without --t2t"][("< 5" if q1 < 5 else ("5-19" if q1 < 20 else ("20-49" if q1 < 50 else "50-60"))) +
                                           (", lower" if q1 < q0 else (", higher" if q1 > q0 else ", same"))] += 1
            xc = f["tags"].get("XC") if f else None
            tabs["T2T class (XC)"][CLS_NAME.get(int(xc.split(",")[0]), xc) if xc else "no XC"] += 1
            tabs["minibwa"][mb_state(*key)] += 1
            tabs["BWA-MEM2"][mb_state(*key, run="bwa-mem2")] += 1
            tabs["truth from the site"][tdist(rec["q"], rec["m"], k)] += 1
        for name, c in tabs.items():
            if sum(c.values()):
                print(f"- {name}: " + ", ".join(f"{x} {y}" for x, y in c.most_common()))


print("\n## Reads from each site that a run does not count there (CERTA-only sites)\n")
print("Reads of the site pairs whose mate's truth covers the site (leftmost base within 150 bp before it), by what "
      "each run does with them.\n")
for cls in ("lowmap", "segdup", "other"):
    for run in ("S_t2trefit", "minibwa", "bwa-mem2"):
        c = Counter()
        for k, v in sites.items():
            if v["set"] != "A_only" or v["cls"] != cls:
                continue
            chrom, pos = k.split(":")
            pos = int(pos)
            here = {key for key, t in truth.items() if t[0] == 0 and t[1] == chrom and t[2] <= pos <= t[2] + 150}
            at = {(r["q"], r["m"]): r for r in reads.get((run, k), [])}
            for key in here:
                r = at.get(key)
                if r is not None:
                    c["counted there" if counted(r) else "there, below MAPQ 5 or base quality 10"] += 1
                    continue
                if run == "S_t2trefit":
                    f = feat.get(key)
                    if f is None:
                        c["no record"] += 1
                    elif f["flag"] & 4:
                        c["unmapped"] += 1
                    else:
                        j, _ = judge(key[0], key[1], f["contig"], f["pos"], f["cigar"], f["flag"])
                        c[f"not over the site: {j}, MAPQ {'>= 5' if f['mapq'] >= 5 else '< 5'}"] += 1
                else:
                    c[f"not over the site: {mb_state(*key, run=run)}"] += 1
        print(f"- {cls}, {run}: " + ", ".join(f"{x} {y}" for x, y in c.most_common()))
