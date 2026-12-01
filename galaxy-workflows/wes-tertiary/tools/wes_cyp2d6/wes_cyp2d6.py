#!/usr/bin/env python3
"""CYP2D6 copy number from an exome: gene deletion (*5), duplications and CYP2D7-converted 3' ends.

CYP2D6 and its pseudogene CYP2D7 are about 97 % identical; many exome reads there have mapping quality 0. The tool
counts every read (mapping quality >= 0, no duplicates, secondary or failed reads) at the sites where the two genes
differ (the paralogous sites of Cyrius, Illumina, Apache-2.0: data/cyp2d6_sites.tsv), at both genes' positions, so
that a read counts for the gene it came from wherever the aligner put it. The CYP2D6 share f of those reads gives
the CYP2D6 copies 2 f / (1 - f) when CYP2D7 has its usual two copies (the PSV estimate, no calibration needed).
With a kit reference (--kit-reference, built from the laboratory's exomes of the same capture kit with
--build-reference), the depth of the CYP2D6 and CYP2D7 exons against the coding exons of chr22:40.7-43.5 Mb (outside
segmental duplications; data/control_exons.bed) gives their total copies,
and the CYP2D6 copies are that total times f (the depth estimate). The sites are grouped by region (5': upstream to
intron 2; middle: exons 3-7; 3': exon 9 and downstream): fewer CYP2D6 copies in the 3' group than in the 5' group
marks a CYP2D6 gene with a CYP2D7 3' end (the *36/*4.013-like hybrids, usually with *10 as *36+*10), more marks a
CYP2D7-CYP2D6 hybrid (*13-like).

    wes_cyp2d6.py --bam s.bam [--reference ref.fa] [--kit-reference kit.tsv] --tsv sites.tsv --json summary.json
    wes_cyp2d6.py --build-reference kit.tsv [--reference ref.fa] a.bam b.bam ...
"""
import argparse
import collections
import gzip
import json
import os
import statistics
import subprocess
import sys
import tempfile
import time

VERSION = "0.2.0"
HERE = os.path.dirname(os.path.abspath(__file__))
SITES = os.path.join(HERE, "data", "cyp2d6_sites.tsv")
EXONS = os.path.join(HERE, "data", "cyp2d6_exons.tsv")
CONTROLS = os.path.join(HERE, "data", "control_exons.bed")
MIN_SITE_READS = 20   # reads at a paralogous site (both positions) for it to count
MIN_SITES = 3         # sites with enough reads for a call
GROUPS = {"5'": ("upstream_exon1", "exon1"),
          "middle": ("intron1", "exon2", "intron2", "exon3", "intron3", "exon4", "intron4", "exon5", "intron5",
                     "exon6", "intron6", "exon7", "intron7", "exon8", "intron8"),
          "3'": ("exon9", "downstream_exon9")}
# chosen on the tuning half of the 1000 Genomes panel (tests/cyp2d6_eval.py, README section 7)
METHOD = "mean"      # psv: CYP2D6/CYP2D7 read odds; depth: total copies from exon depth; mean: both
CUTS = (0.35, 1.1, 2.3, 3.45, 5.25)  # estimate -> copies 0, 1, 2, 3, 4, 5+
HYB68 = 0.6          # CYP2D6 copies 5' minus middle that mark a *68 (CYP2D6 exon 1 on a CYP2D7 body)
HYBRID_DIFF = 0.6    # middle minus 3' copies that mark a CYP2D6 copy with a CYP2D7 3' end


def prefix_of(bam, reference):
    out = subprocess.run(["samtools", "view", "-H"] + (["-T", reference] if reference else []) + [bam],
                         capture_output=True, text=True, check=True).stdout
    return "chr" if "SN:chr22" in out else ""


def load_sites():
    out = []
    for line in open(SITES):
        if line.startswith("#"):
            continue
        p6, b6, p7, b7, ann = line.rstrip("\n").split("\t")
        out.append((int(p6), b6.upper(), int(p7), b7.upper(), ann))
    return out


def pileup_counts(bam, reference, chrom, positions):
    """{pos: Counter(base)} from samtools mpileup (all mapping qualities, base quality >= 13)."""
    with tempfile.NamedTemporaryFile("w", suffix=".bed", delete=False) as f:
        for p in sorted(set(positions)):
            f.write(f"{chrom}\t{p - 1}\t{p}\n")
        bed = f.name
    lo, hi = min(positions) - 1, max(positions) + 1
    cmd = ["samtools", "mpileup", "-q", "0", "-Q", "13", "--ff", "1796", "-B", "-d", "100000", "-l", bed,
           "-r", f"{chrom}:{lo}-{hi}"]
    cmd += (["-f", reference] if reference else []) + [bam]
    res = subprocess.run(cmd, capture_output=True, text=True)
    os.unlink(bed)
    if res.returncode:
        sys.exit(res.stderr)
    out = {}
    for line in res.stdout.splitlines():
        t = line.split("\t")
        if len(t) < 5:
            continue
        pos, ref, bases = int(t[1]), t[2].upper(), t[4]
        c, i = collections.Counter(), 0
        while i < len(bases):
            ch = bases[i]
            if ch == "^":
                i += 2
                continue
            if ch in "+-":
                j = i + 1
                while j < len(bases) and bases[j].isdigit():
                    j += 1
                i = j + int(bases[i + 1:j])
                continue
            if ch in ".,":
                c[ref] += 1
            elif ch.upper() in "ACGT":
                c[ch.upper()] += 1
            i += 1
        out[pos] = c
    return out


def exon_regions(pfx):
    """[(name, chrom, start, end)] of the paired CYP2D6/CYP2D7 exons and the control exons."""
    out = []
    for line in open(EXONS):
        if line.startswith("#"):
            continue
        ex, c6, s6, e6, c7, s7, e7 = line.rstrip("\n").split("\t")
        out.append((f"D6_{ex}", pfx + c6, int(s6), int(e6)))
        out.append((f"D7_{ex}", pfx + c7, int(s7), int(e7)))
    for line in open(CONTROLS):
        c, s, e, g = line.rstrip("\n").split("\t")[:4]
        out.append((f"ctrl_{c}_{s}_{g}", pfx + c, int(s), int(e)))
    return out


def depths(bam, reference, regions):
    """{name: mean depth} by samtools bedcov (all mapping qualities, no duplicate/secondary/failed reads)."""
    with tempfile.NamedTemporaryFile("w", suffix=".bed", delete=False) as f:
        for n, c, s, e in regions:
            f.write(f"{c}\t{s}\t{e}\t{n}\n")
        bed = f.name
    cmd = ["samtools", "bedcov", "-Q", "0", "-G", "1796", "-j"] + (["--reference", reference] if reference else [])
    res = subprocess.run(cmd + [bed, bam], capture_output=True, text=True)
    os.unlink(bed)
    if res.returncode:
        sys.exit(res.stderr)
    out = {}
    for line in res.stdout.splitlines():
        c, s, e, n, tot = line.split("\t")[:5]
        out[n] = int(tot) / max(1, int(e) - int(s))
    return out


def exon_ratios(dep):
    """{exon: (D6 + D7 depth) / median control depth}; the control median."""
    ctrl = [v for k, v in dep.items() if k.startswith("ctrl_") and v > 0]
    norm = statistics.median(ctrl) if ctrl else 0.0
    out = {}
    for k in dep:
        if k.startswith("D6_"):
            ex = k[3:]
            out[ex] = (dep[k] + dep.get("D7_" + ex, 0.0)) / norm if norm else 0.0
    return out, norm


def measure(bam, reference=None):
    """Raw data of one exome: per-site CYP2D6/CYP2D7 read counts, exon depth ratios, control depth."""
    pfx = prefix_of(bam, reference)
    sites = load_sites()
    pc = pileup_counts(bam, reference, pfx + "22", [s[0] for s in sites] + [s[2] for s in sites])
    rows = []
    for p6, b6, p7, b7, ann in sites:
        a, b = pc.get(p6, collections.Counter()), pc.get(p7, collections.Counter())
        rows.append({"pos_cyp2d6": p6, "pos_cyp2d7": p7, "annotation": ann, "cyp2d6_reads": a[b6] + b[b6],
                     "cyp2d7_reads": a[b7] + b[b7]})
    ratios, norm = exon_ratios(depths(bam, reference, exon_regions(pfx)))
    return rows, ratios, norm


def odds(r):
    return (r["cyp2d6_reads"] + 0.5) / (r["cyp2d7_reads"] + 0.5)


def estimate(rows, ratios, norm, kit=None, method=None, min_reads=None, hybrid_diff=None, cuts=None, hyb68=None):
    """Copy-number call from measure()'s data. kit: {"site": {pos: reference odds}, "exon": {exon: ratio}}; the
    reference exomes are taken as two CYP2D6 and two CYP2D7 copies. Without a kit reference the odds are not
    corrected for the capture's preference for CYP2D6 (the call is marked uncalibrated).

    At each site, copies = (CYP2D7-like copies) x odds / reference odds. The 5' sites (upstream, exon 1) carry
    CYP2D6 sequence in a *68 hybrid, the middle sites CYP2D7 sequence, so n68 = (c5 - cm) / (1 + cm / 2) *68 copies
    are inferred from the 5' and middle estimates and the middle estimate is rescaled for 2 + n68 CYP2D7-like
    copies. The depth estimate is the total (CYP2D6 + CYP2D7 + hybrids) minus 2 + n68."""
    method, min_reads = method or METHOD, min_reads or MIN_SITE_READS
    hybrid_diff = HYBRID_DIFF if hybrid_diff is None else hybrid_diff
    cuts, hyb68 = cuts or CUTS, HYB68 if hyb68 is None else hyb68
    site_ref = (kit or {}).get("site", {})
    for r in rows:
        n = r["cyp2d6_reads"] + r["cyp2d7_reads"]
        r["cyp2d6_fraction"] = r["cyp2d6_reads"] / n if n else None
        ro = site_ref.get(r["pos_cyp2d6"], 1.0 if not site_ref else None)
        r["used"] = n >= min_reads and ro is not None
        r["copies"] = 2 * odds(r) / ro if r["used"] else None
    used = [r for r in rows if r["used"]]
    total = None
    if kit and kit.get("exon"):
        tot = [4 * ratios[e] / kit["exon"][e] for e in ratios if kit["exon"].get(e)]
        total = statistics.median(tot) if tot else None
    res = {"tool": f"wes_cyp2d6 {VERSION}", "sites": len(rows), "sites_used": len(used),
           "median_site_reads": statistics.median([r["cyp2d6_reads"] + r["cyp2d7_reads"] for r in rows]) if rows else 0,
           "control_depth": round(norm, 1), "total_copies_depth": round(total, 2) if total is not None else None,
           "calibrated": bool(site_ref), "method": method}
    groups = {}
    for g, anns in GROUPS.items():
        cs = [r["copies"] for r in used if r["annotation"] in anns]
        if len(cs) >= 2:
            groups[g] = {"sites": len(cs), "copies": round(statistics.median(cs), 2)}
    res["groups"] = groups
    mid = groups.get("middle")
    if len(used) < MIN_SITES or not mid:
        res.update(call="not determined", copies=None,
                   note=f"only {len(used)} paralogous sites with >= {min_reads} reads (CYP2D6 not captured?)")
        return res
    cm = mid["copies"]
    c5 = groups.get("5'", {}).get("copies")
    n68 = 0
    if c5 is not None and c5 - cm >= hyb68:
        n68 = max(1, round((c5 - cm) / (1 + cm / 2)))
    psv = cm * (2 + n68) / 2
    dep = total - 2 - n68 if total is not None else None
    est = (dep if method == "depth" and dep is not None else
           (psv + dep) / 2 if method == "mean" and dep is not None else psv)
    res.update(copies_psv=round(psv, 2), copies_depth=round(dep, 2) if dep is not None else None,
               cyp2d6_fraction=round(statistics.median(r["cyp2d6_fraction"] for r in used), 3),
               copies_estimate=round(est, 2), hybrid_68=n68)
    cn = sum(1 for c in cuts if est >= c)
    res["copies"] = cn
    res["call"] = ("no CYP2D6 gene (*5/*5): poor metaboliser" if cn == 0 else
                   "one CYP2D6 copy: a gene deletion (*5) on one chromosome" if cn == 1 else
                   "two CYP2D6 copies: no deletion or duplication" if cn == 2 else
                   f"{cn}{'+' if cn == len(cuts) else ''} CYP2D6 copies: a duplication (one allele present more than once)")
    if n68:
        res["call"] += f"; {n68} CYP2D6-CYP2D7 hybrid copy (*68-like, usually *68+*4), not counted"
    if not site_ref:
        res["call"] += " (uncalibrated: no kit reference)"
    g3 = groups.get("3'")
    res["hybrid"] = ("a CYP2D6 copy with a CYP2D7 3' end (*36- or *4.013-like; often *36+*10)"
                     if g3 and cm - g3["copies"] >= hybrid_diff else "")
    return res


def mc_evidence(path, chrom, start, end):
    """Max missing-copy evidence (0-1) over copy-deficit loci overlapping [start, end) on chrom.

    path: a BED with the evidence score in column 5 (0-1000, e.g. CERTA b8_annotate.py *.loci.bed,
    score = missing_fraction x 1000)."""
    chrom = chrom[3:] if chrom.startswith("chr") else chrom
    op = gzip.open if path.endswith(".gz") else open
    best = 0.0
    with op(path, "rt") as f:
        for line in f:
            t = line.split("\t")
            if len(t) < 3 or line.startswith(("#", "track", "browser")):
                continue
            c = t[0][3:] if t[0].startswith("chr") else t[0]
            if c != chrom:
                continue
            s, e = int(t[1]), int(t[2])
            if s < end and e > start:
                sc = float(t[4]) / 1000.0 if len(t) >= 5 and t[4] not in (".", "") else 1.0
                best = max(best, sc)
    return best


def flag_missing_copy(res, mc, threshold=0.5):
    """Add the missing-copy evidence to a call result; at/above the threshold, flag the call for confirmation."""
    res["missing_copy_fraction"] = round(mc, 2)
    if mc >= threshold:
        res["missing_copy_note"] = (f"aggregate missing-copy evidence at the CYP2D6 locus (missing_fraction {mc:.2f}): "
                                    "an unseen CYP2D6/CYP2D7 paralog may contribute reads, so copy numbers are "
                                    "uncertain; confirm by MLPA or qPCR")
        res["call"] = res.get("call", "") + "; missing-copy evidence at this locus — confirm copies"
    else:
        res["missing_copy_note"] = ""
    return res


def analyse(bam, reference=None, kit=None, missing_copy=None, mc_threshold=0.5):
    t0 = time.time()
    rows, ratios, norm = measure(bam, reference)
    res = estimate(rows, ratios, norm, kit)
    if missing_copy:
        pfx = prefix_of(bam, reference)
        pos = [s[0] for s in load_sites()] + [s[2] for s in load_sites()]
        mc = mc_evidence(missing_copy, pfx + "22", min(pos), max(pos) + 1)
        flag_missing_copy(res, mc, mc_threshold)
    res["seconds"] = round(time.time() - t0, 1)
    return res, rows


def reference_from(measured):
    """Kit reference from measure() results of several exomes: per-site median odds, per-exon median ratio."""
    site, exon = collections.defaultdict(list), collections.defaultdict(list)
    for rows, ratios, _n in measured:
        for r in rows:
            if r["cyp2d6_reads"] + r["cyp2d7_reads"] >= MIN_SITE_READS:
                site[r["pos_cyp2d6"]].append(odds(r))
        for e, v in ratios.items():
            exon[e].append(v)
    need = max(1, len(measured) // 2)
    return {"site": {p: statistics.median(v) for p, v in site.items() if len(v) >= need},
            "exon": {e: statistics.median(v) for e, v in exon.items() if v}, "n": len(measured)}


def build_reference(path, bams, reference):
    kit = reference_from([measure(b, reference) for b in bams])
    with open(path, "w") as f:
        f.write(f"# wes_cyp2d6 {VERSION} kit reference from {kit['n']} exomes of one capture kit (taken as two CYP2D6 "
                "and two CYP2D7 copies): site = median CYP2D6/CYP2D7 read odds, exon = median (CYP2D6 + CYP2D7) / "
                "control depth\n")
        for p in sorted(kit["site"]):
            f.write(f"site\t{p}\t{kit['site'][p]:.4f}\n")
        for e in sorted(kit["exon"]):
            f.write(f"exon\t{e}\t{kit['exon'][e]:.4f}\n")


def load_kit(path):
    if not path:
        return None
    kit = {"site": {}, "exon": {}}
    for line in open(path):
        if not line.startswith("#"):
            k, x, v = line.rstrip("\n").split("\t")[:3]
            kit[k][int(x) if k == "site" else x] = float(v)
    return kit


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--bam")
    ap.add_argument("--reference")
    ap.add_argument("--kit-reference")
    ap.add_argument("--missing-copy", help="BED of copy-deficit loci with a missing-copy evidence score in column 5 "
                                           "(0-1000, e.g. CERTA b8_annotate.py *.loci.bed): if the CYP2D6 locus overlaps "
                                           "a locus scored >= --mc-threshold, the call is flagged for confirmation")
    ap.add_argument("--mc-threshold", type=float, default=0.5, help="missing_fraction (0-1) above which the CYP2D6 call "
                                                                   "is flagged with missing-copy evidence")
    ap.add_argument("--tsv")
    ap.add_argument("--json")
    ap.add_argument("--build-reference", metavar="OUT")
    ap.add_argument("bams", nargs="*")
    a = ap.parse_args(argv)
    if a.build_reference:
        build_reference(a.build_reference, a.bams, a.reference)
        return
    res, rows = analyse(a.bam, a.reference, load_kit(a.kit_reference), a.missing_copy, a.mc_threshold)
    if a.tsv:
        with open(a.tsv, "w") as f:
            cols = ["pos_cyp2d6", "pos_cyp2d7", "annotation", "cyp2d6_reads", "cyp2d7_reads", "cyp2d6_fraction", "copies",
                    "used"]
            f.write("\t".join(cols) + "\n")
            for r in rows:
                f.write("\t".join("" if r[c] is None else (f"{r[c]:.3f}" if isinstance(r[c], float) else str(r[c]))
                                  for c in cols) + "\n")
    out = json.dumps(res, indent=1)
    if a.json:
        open(a.json, "w").write(out + "\n")
    else:
        print(out)


if __name__ == "__main__":
    main()
