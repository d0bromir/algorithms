#!/usr/bin/env python3
"""Pseudogene-derived disease alleles of CYP21A2 (congenital adrenal hyperplasia) and GBA1 (Gaucher disease,
Parkinson risk) from an exome: gene conversions, gene-pseudogene fusions and gene deletions.

CYP21A2 and its pseudogene CYP21A1P, and GBA1 and GBAP1, are near identical. Most disease alleles are pieces of the
pseudogene copied into the gene (a gene conversion, e.g. CYP21A2 c.293-13C>G, p.Ile173Asn, p.Gln319Ter; GBA1
p.Leu483Pro, the old L444P) or the gene's loss by unequal crossing over (the CYP21A2 '30-kb deletion': a
CYP21A1P/CYP21A2 fusion gene). Reads of such alleles look like the pseudogene and are mapped there or given mapping
quality 0, so the variant caller misses them.
Sites (data/paralog_sites.tsv, from build_sites.py): every place where gene and pseudogene differ, with the ClinVar
pathogenic alleles that are the pseudogene's sequence there. At each site the fragments (one per read pair; all
mapping qualities; no duplicate, secondary or failed reads) whose sequence between the site's identical anchor bases
is the gene's (healthy) or the pseudogene's are counted, wherever the aligner put them.
Healthy copies at a site (with a kit reference, --kit-reference, built with --build-reference from >= 20 of the
laboratory's exomes of the same capture kit), the mean of two estimates:
- share: 2 x the site's healthy share (healthy / (healthy + pseudogene)) / the person's own median share over the
  gene's sites / the kit's usual ratio of the two at that site (capture favours one copy at some sites); a conversion
  halves the share, a lost whole gene copy does not move it;
- depth: healthy fragments / the median depth of the control exons (data/control_exons.bed) / the kit's value per
  healthy copy; it also drops when a gene copy is deleted.
Two healthy copies is normal; one at a disease site means a disease allele there on one chromosome (carrier), none
on both. Several neighbouring disease sites down together mean a fusion, a long conversion or a deletion.
Without a kit reference the healthy share at each disease site is compared with the person's own median only, and
a deletion of the whole gene is not seen.
METHOD, CUT and MIN_FRAGMENTS were chosen on the tuning half of 1000 Genomes exomes with phased-assembly truth
(README section 7). Held out, about half of the simulated one-copy CYP21A2 conversions and 70 % of GBA1 ones are
found, a third of deletions and fusions; 4 of 101 people were falsely called. A screen, not a diagnosis.
Not detected: which chromosome carries what when two sites are down (cis or trans needs the parents), a disease
allele on a chromosome with a second, healthy gene copy (benign), and variants that are not pseudogene-derived (these
are in the variant calls).

    wes_paralog.py --bam s.bam [--reference ref.fa] [--kit-reference kit.tsv] --tsv sites.tsv --json summary.json
    wes_paralog.py --build-reference kit.tsv [--reference ref.fa] a.bam b.bam ...
"""
import argparse
import collections
import functools
import json
import os
import re
import statistics
import subprocess
import sys
import tempfile
import time

VERSION = "0.1.0"
HERE = os.path.dirname(os.path.abspath(__file__))
SITES = os.path.join(HERE, "data", "paralog_sites.tsv")
CONTROLS = os.path.join(HERE, "data", "control_exons.bed")
GENES = {"CYP21A2": {"paralog": "CYP21A1P", "disease": "congenital adrenal hyperplasia (21-hydroxylase deficiency)",
                     "inheritance": "AR"},
         "GBA1": {"paralog": "GBAP1", "disease": "Gaucher disease; one copy raises the risk of Parkinson disease",
                  "inheritance": "AR"}}
FLAG_EXCLUDE = 0xF04   # unmapped, secondary, failed, duplicate, supplementary
# chosen on the tuning half of the 1000 Genomes panel (tests/paralog_eval.py, README section 7)
CUT = 1.1              # healthy copies at a disease site below which one copy is called missing
ZERO = 0.5             # below which none is
SHARE_CUT = 0.6        # without a kit reference: healthy share / the person's own median below which
MIN_FRAGMENTS = 40     # fragments (healthy + pseudogene sequence) at a site for a call
METHOD = "combo"       # share, depth, or combo (their mean): how the healthy copies at a site are estimated
CIGAR = re.compile(r"(\d+)([MIDNSHP=X])")


@functools.lru_cache(maxsize=4)
def load_sites(path=SITES):
    out = []
    for line in open(path):
        if line.startswith("#"):
            continue
        t = line.rstrip("\n").split("\t")
        out.append({"gene": t[0], "paralog": t[1], "chrom": t[2], "gl": int(t[3]), "gr": int(t[4]),
                    "gseq": "" if t[5] == "-" else t[5], "pl": int(t[6]), "pr": int(t[7]),
                    "pseq": "" if t[8] == "-" else t[8], "clinvar": t[9], "name": t[10] if len(t) > 10 else "",
                    "id": f"{t[0]}:{t[3]}"})
    return out


def prefix_of(bam, reference):
    out = subprocess.run(["samtools", "view", "-H"] + (["-T", reference] if reference else []) + [bam],
                         capture_output=True, text=True, check=True).stdout
    return "chr" if re.search(r"SN:chr\d", out) else ""


def ref_to_query(pos0, cigar, want):
    """{reference position (0-based): query index} for the wanted positions aligned to a read base"""
    out, r, q = {}, pos0, 0
    want = sorted(want)
    i = 0
    for n, op in CIGAR.findall(cigar):
        n = int(n)
        if op in "M=X":
            while i < len(want) and want[i] < r + n:
                if want[i] >= r:
                    out[want[i]] = q + want[i] - r
                i += 1
            r += n
            q += n
        elif op in "IS":
            q += n
        elif op in "DN":
            while i < len(want) and want[i] < r + n:
                i += 1
            r += n
        if i >= len(want):
            break
    return out


def count_sites(bam, reference, sites, pfx):
    """per site id: fragments with the gene's sequence, the pseudogene's, or other, over both loci"""
    by_locus = collections.defaultdict(list)
    for s in sites:
        by_locus[(s["chrom"], "g")].append(s)
        by_locus[(s["chrom"], "p")].append(s)
    frag = {s["id"]: {"gene": set(), "pseudo": set(), "other": set()} for s in sites}
    for (chrom, side), ss in by_locus.items():
        lo = min(s["gl" if side == "g" else "pl"] for s in ss)
        hi = max(s["gr" if side == "g" else "pr"] for s in ss)
        cmd = ["samtools", "view", "-F", str(FLAG_EXCLUDE)] + (["-T", reference] if reference else []) + \
              [bam, f"{pfx}{chrom}:{lo}-{hi}"]
        res = subprocess.run(cmd, capture_output=True, text=True)
        if res.returncode:
            sys.exit(res.stderr)
        for line in res.stdout.splitlines():
            t = line.split("\t", 11)
            pos0, cig, seq = int(t[3]) - 1, t[5], t[9]
            if cig == "*":
                continue
            span = sum(int(n) for n, op in CIGAR.findall(cig) if op in "MDN=X")
            for s in ss:
                left, right = (s["gl"], s["gr"]) if side == "g" else (s["pl"], s["pr"])
                if left - 1 < pos0 or right - 1 >= pos0 + span:
                    continue
                m = ref_to_query(pos0, cig, (left - 1, right - 1))
                if len(m) < 2:
                    frag[s["id"]]["other"].add(t[0])
                    continue
                between = seq[m[left - 1] + 1:m[right - 1]]
                kind = "gene" if between == s["gseq"] else "pseudo" if between == s["pseq"] else "other"
                frag[s["id"]][kind].add(t[0])
    out = {}
    for k, v in frag.items():
        # a fragment whose two reads disagree counts as other
        both = (v["gene"] & v["pseudo"])
        out[k] = {"gene": len(v["gene"] - both), "pseudo": len(v["pseudo"] - both), "other": len(v["other"] | both)}
    return out


def control_depth(bam, reference, pfx):
    """median depth of each gene's control exons (samtools bedcov, all mapping qualities)"""
    regs = collections.defaultdict(list)
    with tempfile.NamedTemporaryFile("w", suffix=".bed", delete=False) as f:
        for line in open(CONTROLS):
            c, s, e, g, gene = line.rstrip("\n").split("\t")
            f.write(f"{pfx}{c}\t{s}\t{e}\t{gene}\n")
        bed = f.name
    cmd = ["samtools", "bedcov", "-Q", "0", "-G", "1796", "-j"] + (["--reference", reference] if reference else [])
    res = subprocess.run(cmd + [bed, bam], capture_output=True, text=True)
    os.unlink(bed)
    if res.returncode:
        sys.exit(res.stderr)
    for line in res.stdout.splitlines():
        c, s, e, gene, tot = line.split("\t")[:5]
        regs[gene].append(int(tot) / max(1, int(e) - int(s)))
    return {g: statistics.median(v) if v else 0.0 for g, v in regs.items()}


def measure(bam, reference=None):
    pfx = prefix_of(bam, reference)
    sites = load_sites()
    return {"counts": count_sites(bam, reference, sites, pfx), "norm": control_depth(bam, reference, pfx)}


def healthy(c):
    """fragments without the pseudogene's sequence: the gene's, or another (a common variant of the gene, such as
    c.293-13A beside the reference C, is healthy too)"""
    return c["gene"] + c["other"]


def own_share(counts, sites, gene, min_fragments):
    """the person's median healthy share over the gene's sites without a disease allele"""
    v = []
    for s in sites:
        c = counts.get(s["id"])
        if s["gene"] == gene and not s["clinvar"] and c:
            n = healthy(c) + c["pseudo"]
            if n >= min_fragments:
                v.append(healthy(c) / n)
    return statistics.median(v) if v else None


def reference_from(measured, min_fragments=None):
    """kit reference, per site: the median over the exomes of (healthy fragments / control depth) / 2 (depth per
    healthy copy), and of (healthy share / the exome's own median share) (how the site's share usually sits against
    the rest of the gene: capture favours one copy at some sites)"""
    min_fragments = MIN_FRAGMENTS if min_fragments is None else min_fragments
    sites = load_sites()
    gene_of = {s["id"]: s["gene"] for s in sites}
    per, ratio = collections.defaultdict(list), collections.defaultdict(list)
    n = 0
    for m in measured:
        n += 1
        own = {g: own_share(m["counts"], sites, g, min_fragments) for g in GENES}
        for sid, c in m["counts"].items():
            g = gene_of.get(sid)
            if g is None:
                continue
            norm = m["norm"].get(g, 0)
            if norm > 0:
                per[sid].append(healthy(c) / norm / 2)
            tot = healthy(c) + c["pseudo"]
            if own[g] and tot >= min_fragments:
                ratio[sid].append(healthy(c) / tot / own[g])
    return {"site": {k: statistics.median(v) for k, v in per.items() if statistics.median(v) > 0},
            "ratio": {k: statistics.median(v) for k, v in ratio.items() if len(v) >= 3 and statistics.median(v) > 0},
            "n": n}


def estimate(m, kit=None, cut=None, min_fragments=None, share_cut=None, method=None):
    cut = CUT if cut is None else cut
    min_fragments = MIN_FRAGMENTS if min_fragments is None else min_fragments
    share_cut = SHARE_CUT if share_cut is None else share_cut
    method = METHOD if method is None else method
    sites = load_sites()
    out = {}
    for gene in GENES:
        gs = [s for s in sites if s["gene"] == gene]
        own = own_share(m["counts"], sites, gene, min_fragments)
        rows = []
        for s in gs:
            c = m["counts"].get(s["id"], {"gene": 0, "pseudo": 0, "other": 0})
            h = healthy(c)
            n = h + c["pseudo"]
            row = {"site": s["id"], "name": s["name"], "disease": bool(s["clinvar"]), "healthy": h,
                   "pseudogene": c["pseudo"], "other": c["other"],
                   "healthy_share": round(h / n, 3) if n else None, "healthy_copies": None}
            norm = m["norm"].get(gene, 0)
            if kit and n >= min_fragments:
                # share: two healthy copies scaled by the site's healthy share against the person's own median share
                # and against where the kit's exomes usually have it (a conversion on one chromosome halves it;
                # depth and the pseudogene's copy number cancel out)
                r = kit.get("ratio", {}).get(s["id"])
                by_share = 2 * (h / n) / own / r if r and own else None
                # depth: healthy fragments against the control exons and the kit's depth per healthy copy (a
                # deletion or fusion that removes a healthy copy halves it)
                by_depth = h / norm / kit["site"][s["id"]] if s["id"] in kit["site"] and norm > 0 else None
                est = {"share": by_share, "depth": by_depth,
                       "combo": (by_share + by_depth) / 2 if by_share is not None and by_depth is not None
                       else None}[method]
                row["healthy_copies"] = round(est, 2) if est is not None else None
                row["by_share"] = round(by_share, 2) if by_share is not None else None
                row["by_depth"] = round(by_depth, 2) if by_depth is not None else None
            rows.append(row)
        found, assessed = [], []
        for r in rows:
            if not r["disease"] or r["healthy"] + r["pseudogene"] < min_fragments:
                continue
            if kit:
                # with a kit reference a site is assessed only where the kit has a value for it (sites the kit's
                # exomes rarely cover, such as the CYP21A2 promoter, are left out rather than guessed)
                if r["healthy_copies"] is None:
                    continue
                assessed.append(r)
                if r["healthy_copies"] < cut:
                    found.append((r, 0 if r["healthy_copies"] < ZERO else 1))
            elif own and r["healthy_share"] is not None:
                assessed.append(r)
                if r["healthy_share"] / own < share_cut:
                    found.append((r, 1 if r["healthy_share"] / own >= 0.25 else 0))
        disease_sites = [r for r in rows if r["disease"]]
        out[gene] = {"paralog": GENES[gene]["paralog"], "disease": GENES[gene]["disease"],
                     "calibrated": bool(kit), "method": method if kit else "own share", "sites": rows,
                     "own_median_share": round(own, 3) if own else None,
                     "disease_sites": len(disease_sites), "assessed": len(assessed),
                     "found": [{"site": r["site"], "name": r["name"], "healthy_copies": r["healthy_copies"],
                                "healthy_share": r["healthy_share"], "copies_missing": 2 - k} for r, k in found]}
        out[gene]["status"] = status(out[gene])
    return out


def status(g):
    if not g["assessed"]:
        return "not assessed (too few reads at the disease sites)"
    f = g["found"]
    if not f:
        return ("no pseudogene-derived disease allele at the " + str(g["assessed"]) + " sites assessed"
                + ("" if g["method"] in ("depth", "combo") else "; a deletion of the whole gene is not seen"))
    if any(x["copies_missing"] == 2 for x in f):
        return "disease allele on both chromosomes at " + ", ".join(x["name"] for x in f if x["copies_missing"] == 2)
    if len(f) == 1:
        return "one copy of " + f[0]["name"] + " (carrier)"
    return ("one copy missing at " + str(len(f)) + " disease sites (" + "; ".join(x["name"] for x in f) +
            "): a fusion or conversion spanning them on one chromosome (carrier), or alleles on both chromosomes "
            "(affected); the parents or long reads tell which")


def analyse(bam, reference=None, kit=None):
    t0 = time.time()
    m = measure(bam, reference)
    res = estimate(m, kit)
    return {"tool": "wes_paralog", "version": VERSION, "genes": res, "control_depth": m["norm"],
            "kit_reference_exomes": kit["n"] if kit else 0, "runtime_seconds": round(time.time() - t0, 1)}


def build_reference(path, bams, reference):
    kit = reference_from([measure(b, reference) for b in bams])
    write_kit(path, kit)


def write_kit(path, kit):
    with open(path, "w") as f:
        f.write(f"#wes_paralog kit reference {VERSION}\t{kit['n']} exomes\n#site\tdepth_per_copy\tshare_ratio\n")
        for k in sorted(set(kit["site"]) | set(kit.get("ratio", {}))):
            d, r = kit["site"].get(k), kit.get("ratio", {}).get(k)
            f.write(f"{k}\t{'' if d is None else f'{d:.6g}'}\t{'' if r is None else f'{r:.6g}'}\n")


def load_kit(path):
    site, ratio, n = {}, {}, 0
    for line in open(path):
        if line.startswith("#"):
            m = re.search(r"\t(\d+) exomes", line)
            if m:
                n = int(m.group(1))
            continue
        t = line.rstrip("\n").split("\t")
        if len(t) > 1 and t[1]:
            site[t[0]] = float(t[1])
        if len(t) > 2 and t[2]:
            ratio[t[0]] = float(t[2])
    return {"site": site, "ratio": ratio, "n": n}


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--version", action="version", version=f"wes_paralog {VERSION}")
    ap.add_argument("--bam")
    ap.add_argument("--reference")
    ap.add_argument("--kit-reference")
    ap.add_argument("--tsv")
    ap.add_argument("--json")
    ap.add_argument("--build-reference", metavar="KIT_TSV")
    ap.add_argument("bams", nargs="*")
    a = ap.parse_args(argv)
    if a.build_reference:
        build_reference(a.build_reference, a.bams, a.reference)
        return
    if not (a.bam and a.json and a.tsv):
        ap.error("--bam, --tsv and --json are needed")
    kit = load_kit(a.kit_reference) if a.kit_reference else None
    res = analyse(a.bam, a.reference, kit)
    with open(a.json, "w") as f:
        json.dump(res, f, indent=1)
    with open(a.tsv, "w") as f:
        f.write("gene\tsite\tname\tdisease_site\thealthy_fragments\tpseudogene_fragments\tother\thealthy_share"
                "\thealthy_copies\n")
        for gene, g in res["genes"].items():
            for r in g["sites"]:
                f.write("\t".join(str(x) for x in (gene, r["site"], r["name"], "yes" if r["disease"] else "no",
                                                    r["healthy"], r["pseudogene"], r["other"],
                                                    "" if r["healthy_share"] is None else r["healthy_share"],
                                                    "" if r["healthy_copies"] is None else r["healthy_copies"]))
                        + "\n")
    for gene, g in res["genes"].items():
        print(f"{gene}: {g['status']}")


if __name__ == "__main__":
    main()
