#!/usr/bin/env python3
"""A laboratory panel of normals for wes_mosaic, evaluated on the laboratory's own exomes (one capture kit).

Each exome was scanned once with `wes_mosaic.py --all` and no panel (scan/L{i}.tsv), so any panel can be applied
here: a call is a candidate whose flags are empty or only "clustered", at a site not in the panel.

pure: calls per exome with no panel, with the GIAB (IDT) panel of the workflow, with a leave-one-out panel of this kit
    (sites with candidates in at least --min-samples of the other good exomes) and with both. Every call in an
    exome without known mosaicism is counted as a review burden; most are artefacts.
truth: what a panel can cost. For each pair of exomes (minor, major), the minor's heterozygous SNVs that the major
    lacks, PASS, inside the regions and rare in gnomAD (AF < 0.001) are the variants a mixture of the two would carry
    at a low fraction. A panel only removes sites, so the share of them inside the panel (built without both
    exomes) bounds the recall it can lose.
The minimum exome count is chosen on the tuning exomes (L1-L6) by a rule fixed before scoring: the fewest calls per
pure exome (median) with at most 2 % of the truth variants of the tuning pairs inside the panel; the held-out
exomes (L7, L8, L9, L11, L12) are reported with it.
mix: read mixtures of two exomes (chromosomes 1-6, the minor at 20 and 40 % of the reads; tests/mosaic_pon_mix.sh):
    the truth variants found and the other calls with each panel.

    mosaic_pon_eval.py --dir ~/mos --idt-pon idt_pon.vcf --regions cds.bed --gnomad gnomad.bcf \\
        --vcf 1=L1.vcf.gz --vcf 2=L2.vcf.gz ...
"""
import argparse
import collections
import csv
import gzip
import itertools
import json
import os
import statistics
import subprocess

GOOD = [1, 2, 3, 4, 5, 6, 7, 8, 9, 11, 12]  # L10 is a failed 8x exome
TUNE, HELD = [1, 2, 3, 4, 5, 6], [7, 8, 9, 11, 12]
MINS = (2, 3, 4, 5)
CALL_FLAGS = ("", "clustered")


def norm(c):
    return "MT" if c == "chrM" else c[3:] if c.startswith("chr") else c


def load_scan(path):
    cands, calls = set(), set()
    for r in csv.DictReader(open(path), delimiter="\t"):
        k = (norm(r["chrom"]), int(r["pos"]))
        cands.add(k)
        if r["flags"] in CALL_FLAGS:
            calls.add(k)
    return cands, calls


def load_sites(path):
    op = gzip.open if open(path, "rb").read(2) == b"\x1f\x8b" else open
    return {(norm(t[0]), int(t[1])) for t in (ln.split("\t", 2) for ln in op(path, "rt") if ln[0] != "#")}


def panel(cands, members, m):
    n = collections.Counter(k for j in members for k in cands[j])
    return {k for k, c in n.items() if c >= m}


class Regions:
    def __init__(self, path):
        self.iv = collections.defaultdict(list)
        for ln in open(path):
            t = ln.split("\t")
            self.iv[norm(t[0])].append((int(t[1]), int(t[2])))
        for v in self.iv.values():
            v.sort()

    def __contains__(self, k):
        import bisect
        v = self.iv.get(k[0], [])
        i = bisect.bisect_right(v, (k[1], 1 << 40)) - 1
        return i >= 0 and v[i][0] < k[1] <= v[i][1]


def het_snvs(vcf, regions):
    """PASS heterozygous SNVs inside the regions: {(chrom, pos)}"""
    out = set()
    op = gzip.open if open(vcf, "rb").read(2) == b"\x1f\x8b" else open
    for ln in op(vcf, "rt"):
        if ln[0] == "#":
            continue
        t = ln.rstrip("\n").split("\t")
        if t[6] not in ("PASS", ".") or len(t[3]) != 1 or any(len(a) != 1 for a in t[4].split(",")) or "," in t[4]:
            continue
        gt = t[9].split(":")[0].replace("|", "/")
        k = (norm(t[0]), int(t[1]))
        if gt in ("0/1", "1/0") and k in regions:
            out.add(k)
    return out


def all_sites(vcf):
    return load_sites(vcf)


def gnomad_rare(gnomad, sites, work, bcftools):
    """the sites with gnomAD AF < 0.001 (or absent)"""
    path = os.path.join(work, "truth_sites.tsv")
    with open(path, "w") as f:
        for c, p in sorted(sites):
            f.write(f"{c}\t{p}\n")
    q = subprocess.run([bcftools, "query", "-T", path, "-f", "%CHROM\t%POS\t%INFO/gnomAD_AF\n", gnomad],
                       capture_output=True, text=True, check=True).stdout
    common = set()
    for ln in q.splitlines():
        c, p, af = ln.split("\t")
        try:
            if max(float(x) for x in af.split(",") if x not in (".", "")) >= 0.001:
                common.add((norm(c), int(p)))
        except ValueError:
            pass
    return sites - common


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--dir", required=True)
    ap.add_argument("--idt-pon", required=True)
    ap.add_argument("--regions", required=True)
    ap.add_argument("--gnomad", required=True)
    ap.add_argument("--vcf", action="append", default=[], help="i=path of exome i's germline calls")
    ap.add_argument("--bcftools", default="bcftools")
    ap.add_argument("--out", default="pon_eval.json")
    ap.add_argument("--mix", action="append", default=[], help="MAJOR:MINOR of a mixture scanned by mix.sh")
    a = ap.parse_args(argv)
    cands, calls = {}, {}
    for i in GOOD:
        cands[i], calls[i] = load_scan(os.path.join(a.dir, "scan", f"L{i}.tsv"))
    idt = load_sites(a.idt_pon)
    res = {"pure": {}, "truth": {}}
    print("pure exomes: calls with no panel / IDT panel / Twist leave-one-out panel by min exomes / both")
    for i in GOOD:
        others = [j for j in GOOD if j != i]
        row = {"none": len(calls[i]), "idt": len(calls[i] - idt)}
        for m in MINS:
            p = panel(cands, others, m)
            row[f"twist{m}"] = len(calls[i] - p)
            row[f"both{m}"] = len(calls[i] - p - idt)
            row[f"size{m}"] = len(p)
        res["pure"][i] = row
        print(f"  L{i}", row, flush=True)
    regions = Regions(a.regions)
    vcfs = dict(x.split("=", 1) for x in a.vcf)
    het = {int(i): het_snvs(p, regions) for i, p in vcfs.items()}
    every = {int(i): all_sites(p) for i, p in vcfs.items()}
    print("truth: share of the minor exome's private rare heterozygous SNVs inside a panel built without the pair")
    rare = gnomad_rare(a.gnomad, set().union(*het.values()), a.dir, a.bcftools)  # one pass over gnomAD
    for grp, ids in (("tuning", TUNE), ("held-out", HELD)):
        tot = collections.Counter()
        for minor, major in itertools.permutations(ids, 2):
            t = (het[minor] - every[major]) & rare
            members = [j for j in GOOD if j not in (minor, major)]
            tot["truth"] += len(t)
            tot["idt"] += len(t & idt)
            for m in MINS:
                tot[f"twist{m}"] += len(t & panel(cands, members, m))
        res["truth"][grp] = dict(tot)
        print(f"  {grp}:", {k: (v, round(100 * v / tot['truth'], 2)) for k, v in tot.items()}, flush=True)
    # read mixtures (mix.sh: chromosomes 1-6, the minor exome at 20 and 40 % of the reads): variants found and other
    # calls with each panel, the panels built without both exomes
    res["mix"] = {}
    for pair in a.mix:
        major, minor = (int(x) for x in pair.split(":"))
        members = [j for j in GOOD if j not in (major, minor)]
        t = {k for k in (het[minor] - every[major]) & rare if k[0] in {str(c) for c in range(1, 7)}}
        panels = {"none": set(), "idt": idt}
        for m in MINS:
            panels[f"twist{m}"] = panel(cands, members, m)
            panels[f"both{m}"] = panels[f"twist{m}"] | idt
        for f in ("0.20", "0.40"):
            path = os.path.join(a.dir, "mix", f"M{major}_{minor}_{f}.tsv")
            if not os.path.exists(path):
                continue
            _c, cl = load_scan(path)
            row = {"truth": len(t)}
            for name, p in panels.items():
                got = cl - p
                row[name] = {"found": len(got & t), "other": len(got - t)}
            res["mix"][f"L{major}+L{minor} {f}"] = row
            print(f"  mixture L{major}+L{minor} at {f}:", {k: (v["found"], v["other"]) if isinstance(v, dict) else v
                                                         for k, v in row.items()}, flush=True)
    # the rule, on the tuning exomes
    ok = [m for m in MINS if res["truth"]["tuning"][f"twist{m}"] <= 0.02 * res["truth"]["tuning"]["truth"]]
    med = {m: statistics.median(res["pure"][i][f"both{m}"] for i in TUNE) for m in ok}
    best = min(ok, key=lambda m: (med[m], -m)) if ok else None
    res["chosen_min_samples"] = best
    print("rule: allowed", ok, "median tuning calls (both panels)", med, "-> chosen", best)
    if best:
        h = [res["pure"][i] for i in HELD]
        print("held-out exomes, calls none / IDT / Twist / both:",
              [(r["none"], r["idt"], r[f"twist{best}"], r[f"both{best}"]) for r in h])
    json.dump(res, open(os.path.join(a.dir, a.out), "w"), indent=1)


if __name__ == "__main__":
    main()
