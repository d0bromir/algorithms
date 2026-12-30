#!/usr/bin/env python3
"""fp_ends.py DIR [--locus 150]: where the false allele lies in the reads that S_t2trefit counts at the
CERTA-only false SNV sites, and what minibwa and BWA-MEM2 do with that read base (results/truth_2026-12_fp_ends,
its PLAN.txt).

DIR holds fp_sites.py's sites.tsv and fp_site_reads.py's reads.tsv and recs_RUN.tsv (a2's ~/vc/diag/fpreads).
A read counts at a site as DeepVariant counts it: MAPQ >= 5, base quality >= 10. For each false-allele read that
S_t2trefit counts there, from its record: the read base at the site, by its index in the read as sequenced, and
its distance to the nearer end of CERTA's aligned part (0: the outermost aligned base). Then the other aligner's
record of the same mate, in this order: not in the targets, or unmapped; another locus (another contig, or its
start before clipping more than --locus bp from CERTA's, on either strand); at the locus with that read base
soft-clipped ("clipped"), in an insertion or aligned to another position ("shifted"), or aligned at the site
("below the floor" if its MAPQ is below 5)."""
import argparse
import re
import statistics
from collections import Counter, defaultdict

OP = re.compile(r"(\d+)([MIDNSHP=X])")
CLASSES = ("lowmap", "segdup", "other")
NAME = {"lowmap": "low-map", "segdup": "segdup", "other": "other"}
OUT = ("not in the targets or unmapped", "another locus", "clipped", "shifted", "below the floor",
       "at the site, MAPQ >= 5")
OTHERS = ("minibwa", "bwa-mem2")
LABEL = {"S_t2trefit": "`S_t2trefit`", "minibwa": "minibwa", "bwa-mem2": "BWA-MEM2"}
# CPU (user + system) and peak memory, from results/truth_2026-12_fp_reads: CERTA mapping the HG002 subset,
# minibwa and BWA-MEM2 the 30x pass.
COST = {"S_t2trefit": ("6,461 s", "42.8 GiB"), "minibwa": ("75,512 s", "9.5 GiB"),
        "bwa-mem2": ("333,333 s", "34.6 GiB")}
RULE = 1 / 3  # the plan's threshold on the share minibwa clips

ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument("dir")
ap.add_argument("--locus", type=int, default=150)
a = ap.parse_args()


def tsv(name):
    with open(f"{a.dir}/{name}") as f:
        return [line.rstrip("\n").split("\t") for line in f if line.strip()]


def ops_of(cigar):
    return [(int(n), op) for n, op in OP.findall(cigar)]


def clips(ops):
    """Bases clipped (soft or hard) before and after the aligned part, in SEQ order."""
    lead = trail = 0
    for n, op in ops:
        if op not in "SH":
            break
        lead += n
    for n, op in reversed(ops):
        if op not in "SH":
            break
        trail += n
    return lead, trail


def length(ops):
    return sum(n for n, op in ops if op in "MIS=XH")


def index_at(pos, ops, site):
    """Read index (SEQ order, clipped bases included) of the base aligned at 1-based site, or None."""
    r, q = pos, 0
    for n, op in ops:
        if op in "M=X":
            if r <= site < r + n:
                return q + site - r
            r, q = r + n, q + n
        elif op in "ISH":
            q += n
        elif op in "DN":
            if r <= site < r + n:
                return None
            r += n
    return None


def fate(pos, ops, i):
    """What a record does with read index i (SEQ order): ("clip", "lead" or "trail"), ("ins",), or ("ref", the
    1-based position it is aligned to)."""
    r, q, seen = pos, 0, False
    for n, op in ops:
        if op in "M=X":
            if q <= i < q + n:
                return ("ref", r + i - q)
            r, q, seen = r + n, q + n, True
        elif op in "SH":
            if q <= i < q + n:
                return ("clip", "trail" if seen else "lead")
            q += n
        elif op == "I":
            if q <= i < q + n:
                return ("ins",)
            q, seen = q + n, True
        elif op in "DN":
            r += n
    return None


sites = {f"{s[1]}:{s[2]}": dict(set=s[0], cls=s[3]) for s in tsv("sites.tsv")}
pile = defaultdict(lambda: defaultdict(dict))  # site -> run -> (qname, mate) -> its record over the site
for r in tsv("reads.tsv"):
    pile[r[1]][r[4]][(r[5], r[6])] = dict(
        flag=int(r[7]), contig=r[8], pos=int(r[9]), mapq=int(r[10]), cigar=r[11], bq=int(r[13]), false=r[14] == "1",
        xt=r[15], nm=int(r[20]) if re.fullmatch(r"-?\d+", r[20]) else -1)
recs = {run: {(r[1], r[2]): dict(flag=int(r[3]), contig=r[4], pos=int(r[5]), mapq=int(r[6]), cigar=r[7])
              for r in tsv(f"recs_{run}.tsv")} for run in OTHERS}
checks = Counter()


def counted(x):
    return x["mapq"] >= 5 and x["bq"] >= 10


def describe(site, c):
    """CERTA's record over the site: where the site's read base lies in the read and in the aligned part."""
    ops = ops_of(c["cigar"])
    n, (lead, trail) = length(ops), clips(ops)
    i = index_at(c["pos"], ops, int(site.split(":")[1]))
    to_lead, to_trail = i - lead, n - 1 - trail - i
    rev = bool(c["flag"] & 16)
    return dict(n=n, i=i, j=n - 1 - i if rev else i, lead=lead, trail=trail, aln=min(to_lead, to_trail),
                read=min(i, n - 1 - i), three=(to_lead <= to_trail) == rev, clipped=lead + trail > 0)


def outcome(site, c, d, o, run):
    """What the other aligner's record o does with the read base that CERTA's record c aligns at the site."""
    if o is None or o["flag"] & 4:
        return "not in the targets or unmapped", None
    ops = ops_of(o["cigar"])
    lead, trail = clips(ops)
    if o["contig"] != c["contig"] or abs((o["pos"] - lead) - (c["pos"] - d["lead"])) > a.locus:
        return "another locus", None
    n = length(ops)
    if n != d["n"]:
        checks[f"{run}: read lengths differ"] += 1
    if bool(o["flag"] & 16) != bool(c["flag"] & 16):
        checks[f"{run}: at the locus on the other strand"] += 1
    i = n - 1 - d["j"] if o["flag"] & 16 else d["j"]
    f = fate(o["pos"], ops, i)
    if f[0] == "clip":
        side = f[1]
        width = lead if side == "lead" else trail
        depth = (lead - 1 - i) if side == "lead" else (i - (n - trail))  # 0: next to the aligned part
        return "clipped", dict(width=width, depth=depth, three=(side == "lead") == bool(o["flag"] & 16),
                               mapq=o["mapq"])
    if f[0] == "ins":
        return "shifted", dict(offset=None)
    if f[1] != int(site.split(":")[1]):
        return "shifted", dict(offset=f[1] - int(site.split(":")[1]))
    return ("below the floor" if o["mapq"] < 5 else "at the site, MAPQ >= 5"), None


groups = {}
for cls in CLASSES:
    g = dict(only=[], both=[], rest=[])
    for k, v in sites.items():
        if v["set"] != "A_only" or v["cls"] != cls:
            continue
        C, M = pile[k]["S_t2trefit"], pile[k]["minibwa"]
        for q, x in C.items():
            if not counted(x):
                continue
            if not x["false"]:
                g["rest"].append((k, q))
            elif q in M and counted(M[q]) and M[q]["false"]:
                g["both"].append((k, q))
            else:
                g["only"].append((k, q))
    groups[cls] = g

info = {}  # (site, read) -> dict: CERTA's description and each other aligner's outcome
for cls, g in groups.items():
    for k, q in g["only"] + g["both"] + g["rest"]:
        c = pile[k]["S_t2trefit"][q]
        d = describe(k, c)
        d["cls"], d["xt"], d["nm"] = cls, c["xt"], c["nm"]
        for run in OTHERS:
            d[run] = outcome(k, c, d, recs[run].get(q), run)
        info[(k, q)] = d


def pct(x, n):
    return f"{100 * x / n:.0f} %" if n else "-"


def fates_row(run, reads):
    c = Counter(info[r][run][0] for r in reads)
    cpu, mem = COST[run]
    return (f"| {LABEL[run]} | {len(reads)} | " + " | ".join(f"{c[x]}" for x in OUT) + f" | {cpu} | {mem} |")


def fates_table(reads, head):
    print(f"| aligner | {head} | " + " | ".join(OUT) + " | CPU | memory |")
    print("|---|---:|" + "---:|" * len(OUT) + "---:|---:|")
    for run in OTHERS:
        print(fates_row(run, reads))


def line(name, c):
    return f"- {name}: " + ", ".join(f"{x} {y}" for x, y in sorted(c.items(), key=lambda t: (-t[1], str(t[0]))))


def bins(v, edges, labels):
    for e, lab in zip(edges, labels):
        if v < e:
            return lab
    return labels[-1]


low = groups["lowmap"]
n156 = len(low["only"])
clipped = sum(1 for r in low["only"] if info[r]["minibwa"][0] == "clipped")
print("# CERTA-only false SNV sites: where the false allele lies in the reads, and what the other aligners do with it\n")
print(f"Reads per class (S_t2trefit's counted reads at the CERTA-only sites): "
      + "; ".join(f"{NAME[c]}: {len(g['only'])} false-allele reads only CERTA counts, {len(g['both'])} both count, "
                  f"{len(g['rest'])} other reads" for c, g in groups.items()) + ".\n")
print(f"Distinct mates among the low-map {n156}: {len({q for k, q in low['only']})}.\n")

print("## 1. The rule: the low-map false-allele reads only CERTA counts, by what the other aligner does with that "
      "read base\n")
fates_table(low["only"], "reads")
share = clipped / n156 if n156 else 0
print(f"\nminibwa clips {clipped} of {n156} ({100 * share:.1f} %); the rule's threshold is 1/3 ({RULE * n156:.0f} "
      f"reads).")
if 3 * clipped >= n156:  # at least 1/3, in integers
    print("**Verdict: at least 1/3.** Ends that CERTA aligns and minibwa clips are a main source of the extra "
          "false-allele evidence; next, why CERTA aligns those ends, and a clipping rule for those tiers.")
else:
    other = Counter(info[r]["minibwa"][0] for r in low["only"])
    groups3 = {"another locus or not in the targets": other["another locus"] + other["not in the targets or unmapped"],
               "below the floor": other["below the floor"], "shifted": other["shifted"]}
    top = max(groups3, key=groups3.get)
    print(f"**Verdict: less than 1/3.** Clipping is not a main source, and no clipping rule follows. The largest "
          f"other outcome: {top} ({groups3[top]}; " + ", ".join(f"{x} {y}" for x, y in groups3.items()) + ").")

print("\n## 2. Where the false allele lies in CERTA's record\n")
print("Distance from the read base at the site to the nearer end of CERTA's aligned part (0: the outermost "
      "aligned base). Uniform positions would put about 13 % within 10 bases of an end of a 151-base read.\n")
print("| reads | n | median | 0-4 | 5-9 | 10-19 | >= 20 | of those within 20, nearer the 3' end | CERTA's record "
      "soft-clipped | run | CPU | memory |")
print("|---|---:|---:|---:|---:|---:|---:|---:|---:|---|---:|---:|")
cpu, mem = COST["S_t2trefit"]


def dist_row(name, reads):
    if not reads:
        print(f"| {name} | 0 | | | | | | | | {LABEL['S_t2trefit']} | {cpu} | {mem} |")
        return
    ds = [info[r]["aln"] for r in reads]
    b = Counter(bins(x, (5, 10, 20), ("0-4", "5-9", "10-19", ">= 20")) for x in ds)
    near = [r for r in reads if info[r]["aln"] < 20]
    three = sum(1 for r in near if info[r]["three"])
    cl = sum(1 for r in reads if info[r]["clipped"])
    print(f"| {name} | {len(reads)} | {statistics.median(ds):g} | " +
          " | ".join(pct(b[x], len(reads)) for x in ("0-4", "5-9", "10-19", ">= 20")) +
          f" | {three} of {len(near)} | {cl} | {LABEL['S_t2trefit']} | {cpu} | {mem} |")


dist_row("low-map, only CERTA counts them", low["only"])
for x in OUT:
    sub = [r for r in low["only"] if info[r]["minibwa"][0] == x]
    if sub:
        dist_row(f"&nbsp;&nbsp;minibwa: {x}", sub)
dist_row("low-map, both count them (the control)", low["both"])
dist_row("low-map, CERTA's other counted reads", low["rest"])
for cls in ("segdup", "other"):
    dist_row(f"{NAME[cls]}, only CERTA counts them", groups[cls]["only"])
    dist_row(f"{NAME[cls]}, both count them", groups[cls]["both"])

print("\n## 3. The low-map reads only CERTA counts, by outcome\n")
for x in OUT:
    sub = [r for r in low["only"] if info[r]["minibwa"][0] == x]
    if not sub:
        continue
    print(f"\n### minibwa: {x} ({len(sub)})\n")
    print(line("CERTA's tier", Counter(info[r]["xt"] for r in sub)))
    print(line("CERTA's NM", Counter(bins(info[r]["nm"], (0, 3, 7), ("-", "0-2", "3-6", ">= 7")) for r in sub)))
    print(line("BWA-MEM2", Counter(info[r]["bwa-mem2"][0] for r in sub)))
    if x == "clipped":
        det = [info[r]["minibwa"][1] for r in sub]
        print(line("minibwa's clip there", Counter(bins(t["width"], (10, 20, 50), ("1-9", "10-19", "20-49", ">= 50"))
                                                   for t in det)))
        print(line("the false allele's depth in the clip (0: next to the aligned part)",
                   Counter(bins(t["depth"], (1, 5, 10, 20), ("0", "1-4", "5-9", "10-19", ">= 20")) for t in det)))
        print(line("the clipped end, as sequenced", Counter("3'" if t["three"] else "5'" for t in det)))
        print(line("minibwa's MAPQ", Counter(">= 5" if t["mapq"] >= 5 else "< 5" for t in det)))
    if x == "shifted":
        det = [info[r]["minibwa"][1] for r in sub]
        print(line("where minibwa aligns that read base", Counter(
            "in an insertion" if t["offset"] is None else bins(abs(t["offset"]), (2, 6, 21, 51, 101),
                                                                ("1 bp from the site", "2-5 bp", "6-20 bp", "21-50 bp",
                                                                 "51-100 bp", "> 100 bp"))
            for t in det)))
        print(line("minibwa's MAPQ", Counter(">= 5" if recs["minibwa"][r[1]]["mapq"] >= 5 else "< 5" for r in sub)))
    if x in ("another locus", "not in the targets or unmapped"):
        mb = [recs["minibwa"].get(r[1]) for r in sub]
        print(line("minibwa's record", Counter(
            "not in the targets" if m is None else ("unmapped" if m["flag"] & 4 else
                                                    ("MAPQ >= 5" if m["mapq"] >= 5 else "MAPQ < 5")) for m in mb)))
        if x == "another locus":
            print(line("how far from CERTA's", Counter(
                "another contig" if m["contig"] != pile[k]["S_t2trefit"][q]["contig"] else
                bins(abs(m["pos"] - pile[k]["S_t2trefit"][q]["pos"]), (1000, 10 ** 6),
                     ("same contig, < 1 kb", "same contig, 1 kb - 1 Mb", "same contig, >= 1 Mb"))
                for (k, q), m in zip(sub, mb))))

print("\n## 4. By site (low-map)\n")
per = defaultdict(list)
for r in low["only"]:
    per[r[0]].append(info[r]["minibwa"][0])
n_sites = sum(1 for k, v in sites.items() if v["set"] == "A_only" and v["cls"] == "lowmap")
print(f"- {n_sites} sites; {len(per)} have a false-allele read only CERTA counts; {sum(1 for v in per.values() if len(v) >= 2)}"
      " have 2 or more.")
print(f"- Sites where minibwa clips more than half of them: {sum(1 for v in per.values() if 2 * v.count('clipped') > len(v))}; "
      f"where it clips any: {sum(1 for v in per.values() if 'clipped' in v)}.")
print(line("sites by their most common outcome", Counter(Counter(v).most_common(1)[0][0] for v in per.values())))

print("\n## 5. The segdup and other sites (reported)\n")
for cls in ("segdup", "other"):
    print(f"\n### {NAME[cls]}: false-allele reads only CERTA counts\n")
    fates_table(groups[cls]["only"], "reads")

print("\n## Checks\n")
print(line("records", checks) if checks else "- no read-length or strand differences at the locus")
