#!/usr/bin/env python3
"""fp_unlabelled.py DIR: what fp_reads_table.py cannot judge at the CERTA-only false SNV sites
(results/truth_2026-12_fp_reads, looked at after the plan's reading).

1. Each site's counted reads (MAPQ >= 5, base quality >= 10) in S_t2trefit and minibwa: those with the false
   allele and the others.
2. CERTA's counted false-allele reads that minibwa does not count there: what minibwa does with them, their
   truth, their MAPQ without --t2t (S_refit, the same placements) and their tier.
3. Why CERTA's unlabelled false-allele reads have no label, from CERTA's default-mode records on the two
   haplotype genomes: unique on one (and left unlabelled by truth_label.py's other rules), a repeat on both
   (tied, a second locus within one edit, tier SR, or a pair within the pair margin), or not placed by the edit
   certificate on either (sent to the fallback FASTQ).
4. For those not placed on either haplotype: minibwa's best record on them (MAPQ, clipped bases, NM) and CERTA's
   tier and NM on GRCh38.

DIR holds fp_reads_table.py's inputs, names_b.tsv (fp_truth.sh) and hap_{mat_Y_EBV_MT,pat_X_EBV_MT}.{certa,
minibwa}.sam.gz: `samtools view -F 0x900` of fp_truth.sh's haplotype BAMs, gzipped."""
import argparse
import gzip
import re
from collections import Counter, defaultdict

HAPS = ("mat_Y_EBV_MT", "pat_X_EBV_MT")
PAR_Y = ((10000, 2781479, 10000), (56887902, 57217415, 155701382))  # 0-based (y0, y1, x0), truth_lift.py
LEAD = re.compile(r"^(\d+)[SH]")
TAG = re.compile(r"\t(XT:Z|XE:i|XR:i|XD:i|XB:i|AS:i|XS:i|NM:i):([^\t\n]+)")
NO_SUB = -32768
MARGIN, PAIR_MARGIN = 2, 10  # truth_label.py's defaults, as fp_truth.sh runs it
REPEAT = {"tied", "a second locus within 1 edit", "repeat (SR)", "pair tied or within the pair margin"}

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


names = {b: n for b, n in tsv("names_b.tsv")}
truth = {(q, m): (int(cls), c, int(tp)) for q, m, cls, c, tp, ts, hap, src in tsv("truth.tsv")}


def judge(key, contig, pos, cigar):
    t = truth.get(key)
    if t is None or t[0] in (2, 3):
        return "unknown"
    if t[0] == 1:
        return "no linear truth"
    m = LEAD.match(cigar)
    c, p = par_x(contig, int(pos) - (int(m.group(1)) if m else 0))
    return "right" if c == t[1] and abs(p - t[2]) <= a.locus else "misplaced"


sites = {f"{s[1]}:{s[2]}": dict(set=s[0], cls=s[3]) for s in tsv("sites.tsv")}
pile = defaultdict(lambda: defaultdict(dict))  # site -> run -> (qname, mate) -> record
for r in tsv("reads.tsv"):
    pile[r[1]][r[4]][(r[5], r[6])] = dict(counted=int(r[10]) >= 5 and int(r[13]) >= 10, false=r[14] == "1",
                                          mapq=int(r[10]), contig=r[8], pos=r[9], cigar=r[11], xt=r[15],
                                          nm=int(r[20]) if re.fullmatch(r"-?\d+", r[20]) else -1)
mb_recs = {(r[1], r[2]): dict(flag=int(r[3]), contig=r[4], pos=r[5], mapq=int(r[6]), cigar=r[7])
           for r in tsv("recs_minibwa.tsv")}


def certa_hap(h):
    """Per mate: why CERTA's default mode on haplotype h does or does not label it."""
    recs = defaultdict(dict)
    with gzip.open(f"{D}/hap_{h}.certa.sam.gz", "rt") as f:
        for line in f:
            t = line.split("\t", 11)
            flag = int(t[1])
            recs[t[0]]["2" if flag & 128 else "1"] = (flag, dict(TAG.findall("\t" + t[11].rstrip("\n")))
                                                      if len(t) > 11 else {})
    out = {}
    for b, mates in recs.items():
        for m, (flag, tg) in mates.items():
            key = (names[b], m)
            xt, d = tg.get("XT:Z", ""), int(tg.get("XE:i", "-1"))
            if flag & 4:
                out[key] = "not placed (fallback)"
            elif xt in ("S0", "S1") and d >= 0:
                xd, xr = int(tg.get("XD:i", "-1")), int(tg.get("XR:i", "-1"))
                ties = int(tg.get("XB:i", "1"))
                margin = (xd if xd >= 0 else xr + 1) - d
                out[key] = ("unique" if ties == 1 and margin >= MARGIN else
                            ("tied" if ties > 1 else "a second locus within 1 edit"))
            elif xt == "SR":
                out[key] = "repeat (SR)"
            elif xt == "PR":
                mate = mates.get("2" if m == "1" else "1")
                s = int(tg.get("AS:i", "0")) + (int(mate[1].get("AS:i", "0")) if mate else 0)
                xs = int(tg.get("XS:i", str(NO_SUB)))
                out[key] = "pair unique" if xs > NO_SUB and s - xs >= PAIR_MARGIN else "pair tied or within the pair margin"
            else:
                out[key] = f"tier {xt or '-'}"
    return out


def minibwa_hap(h):
    out = {}
    with gzip.open(f"{D}/hap_{h}.minibwa.sam.gz", "rt") as f:
        for line in f:
            t = line.rstrip("\n").split("\t")
            flag = int(t[1])
            if flag & 4:
                continue
            nm = re.search(r"\tNM:i:(\d+)", "\t" + "\t".join(t[6:]))
            out[(names[t[0]], "2" if flag & 128 else "1")] = dict(
                mapq=int(t[4]), clip=sum(int(x) for x in re.findall(r"(\d+)[SH]", t[5])), nm=int(nm.group(1)) if nm else -1)
    return out


CH = [certa_hap(h) for h in HAPS]
MH = [minibwa_hap(h) for h in HAPS]


def own(key):
    s = [h.get(key, "not placed (fallback)") for h in CH]
    if any(x in ("unique", "pair unique") for x in s):
        return "unique on a haplotype (other rules leave it unlabelled)"
    if all(x in REPEAT for x in s):
        return "a repeat on both haplotypes"
    if all(x == "not placed (fallback)" for x in s):
        return "not placed on either haplotype"
    if any(x in REPEAT for x in s):
        return "a repeat on one, not placed on the other"
    return "other: " + " / ".join(s)


def band(q):
    return "< 5" if q < 5 else ("5-19" if q < 20 else ("20-49" if q < 50 else "50-60"))


def line(name, c):
    return f"- {name}: " + ", ".join(f"{x} {y}" for x, y in c.most_common())


CLASSES = ("lowmap", "segdup", "other")
print("# CERTA-only false SNV sites: what the truth labels leave open\n")
print("## 1. Counted reads at each site, S_t2trefit against minibwa\n")
print("| class | sites | sites where CERTA counts more false-allele reads | where minibwa does | as many | "
      "CERTA false-allele reads | minibwa's | in both | CERTA other reads | minibwa's |")
print("|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|")
only = defaultdict(list)  # class -> CERTA's counted false-allele reads minibwa does not count, with their site
shared = defaultdict(list)
for cls in CLASSES:
    n = more = fewer = 0
    t = Counter()
    for k, v in sites.items():
        if v["set"] != "A_only" or v["cls"] != cls:
            continue
        n += 1
        C, M = pile[k]["S_t2trefit"], pile[k]["minibwa"]
        cf = {q for q, x in C.items() if x["counted"] and x["false"]}
        mf = {q for q, x in M.items() if x["counted"] and x["false"]}
        t["cf"] += len(cf)
        t["mf"] += len(mf)
        t["both"] += len(cf & mf)
        t["co"] += sum(1 for x in C.values() if x["counted"] and not x["false"])
        t["mo"] += sum(1 for x in M.values() if x["counted"] and not x["false"])
        more += len(cf) > len(mf)
        fewer += len(cf) < len(mf)
        only[cls] += [(k, q) for q in cf - mf]
        shared[cls] += [(k, q) for q in cf & mf]
    print(f"| {cls} | {n} | {more} | {fewer} | {n - more - fewer} | {t['cf']} | {t['mf']} | {t['both']} | {t['co']} | "
          f"{t['mo']} |")

print("\n## 2. CERTA's counted false-allele reads that minibwa does not count there\n")
for cls in CLASSES:
    tab = defaultdict(Counter)
    for k, q in only[cls]:
        x, y = pile[k]["S_t2trefit"][q], pile[k]["minibwa"].get(q)
        if y is None:
            w = mb_recs.get(q)
            st = ("not over the site: " + ("not in the targets" if w is None else
                  ("unmapped" if w["flag"] & 4 else f"elsewhere, truth {judge(q, w['contig'], w['pos'], w['cigar'])}, "
                   f"MAPQ {'>= 5' if w['mapq'] >= 5 else '< 5'}")))
        elif not y["counted"]:
            st = "at the site, MAPQ < 5 or base quality < 10"
        else:
            st = "at the site with another base"
        tab["minibwa"][st] += 1
        tab["truth"][judge(q, x["contig"], x["pos"], x["cigar"])] += 1
        z = pile[k]["S_refit"].get(q)
        tab["MAPQ without --t2t"]["not over the site" if z is None else band(z["mapq"])] += 1
        tab["tier"][x["xt"]] += 1
    print(f"\n### {cls}: {len(only[cls])} reads\n")
    for name in ("minibwa", "truth", "MAPQ without --t2t", "tier"):
        print(line(name, tab[name]))

print("\n## 3. Why the unlabelled ones have no label (CERTA's default mode on the two haplotypes)\n")
print("| class | CERTA's counted false-allele reads | unlabelled | unique on a haplotype | a repeat on both | "
      "not placed on either | a repeat on one, not placed on the other |")
print("|---|---|---:|---:|---:|---:|---:|")
unplaced = defaultdict(list)
for cls in CLASSES:
    for grp, reads in (("only CERTA counts them", only[cls]), ("minibwa counts them too", shared[cls])):
        c = Counter()
        for k, q in reads:
            if truth.get(q, (3,))[0] != 3:
                continue
            o = own(q)
            c[o] += 1
            if o == "not placed on either haplotype":
                unplaced[(cls, grp)].append((k, q))
        print(f"| {cls} | {grp} | {sum(c.values())} | {c['unique on a haplotype (other rules leave it unlabelled)']} | "
              f"{c['a repeat on both haplotypes']} | {c['not placed on either haplotype']} | "
              f"{c['a repeat on one, not placed on the other']} |")
        rest = {x: y for x, y in c.items() if x.startswith("other: ")}
        if rest:
            print(f"|  | (other: {rest}) | | | | | |")

print("\n## 4. The unlabelled reads not placed on either haplotype\n")
for (cls, grp), reads in unplaced.items():
    tab = defaultdict(Counter)
    for k, q in reads:
        best = max((h[q] for h in MH if q in h), key=lambda r: r["mapq"], default=None)
        if best is None:
            tab["minibwa on the haplotypes"]["unmapped on both"] += 1
        else:
            tab["minibwa's best MAPQ"]["0" if best["mapq"] == 0 else ("1-29" if best["mapq"] < 30 else ">= 30")] += 1
            tab["minibwa's clipped bases"][">= 20" if best["clip"] >= 20 else ("1-19" if best["clip"] else "none")] += 1
            tab["minibwa's NM"]["0-2" if best["nm"] <= 2 else ("3-6" if best["nm"] <= 6 else ">= 7")] += 1
        x = pile[k]["S_t2trefit"][q]
        tab["CERTA's tier on GRCh38"][x["xt"]] += 1
        tab["CERTA's NM on GRCh38"]["0-2" if 0 <= x["nm"] <= 2 else ("3-6" if 3 <= x["nm"] <= 6 else ">= 7")] += 1
    print(f"\n### {cls}, {grp}: {len(reads)}\n")
    for name, c in tab.items():
        print(line(name, c))
