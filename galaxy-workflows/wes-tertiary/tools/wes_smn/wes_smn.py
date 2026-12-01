#!/usr/bin/env python3
"""SMN1 and SMN2 copy number from an exome: spinal muscular atrophy (no SMN1) and SMA carrier status (one SMN1).

SMN1 and SMN2 differ at a few bases; c.840C>T in exon 7 (SMN1 C, SMN2 T) decides which gene a copy is, and the
other differing sites (SMNCopyNumberCaller, Illumina, Apache-2.0: data/smn_sites.tsv) are used where an exome
covers them. Many reads there have mapping quality 0, so every read is counted (no duplicates, secondary or failed
reads) at both genes' positions: a read counts for the gene its base says, wherever the aligner put it. The SMN1
share f of those reads needs no calibration: f near 0 with enough reads means no SMN1 (SMA, or an SMN1 converted to
SMN2), whatever the depth.
Copies need a kit reference (--kit-reference, built with --build-reference from >= 30 of the laboratory's exomes of
one capture kit; 15 give more false carrier calls) and at least CARRIER_MIN_READS reads at c.840 (fewer cannot tell
one copy from two reliably: the copies are then not called, only the absence of SMN1): the depth of the SMN exons (both genes together) against the coding exons of chr5 outside the SMA
region (data/control_exons.bed) is r per exon; most people have two SMN1 copies, so a reference exome's depth ratio
per copy is r f / 2 and the kit's is its median over the kit's exomes, per exon (capture differs between exons). A
sample has T = median over the exons of r / (the kit's ratio per copy) SMN copies, T f of them SMN1 and T (1 - f) SMN2.
Not detected: an SMN1 duplicated on one chromosome with none on the other (a silent carrier, "2+0", seen as two
copies), and SMN1 point mutations other than the exon 7 base (small variants are in the variant calls).

    wes_smn.py --bam s.bam [--reference ref.fa] [--kit-reference kit.tsv] --tsv sites.tsv --json summary.json
    wes_smn.py --build-reference kit.tsv [--reference ref.fa] a.bam b.bam ...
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
SITES = os.path.join(HERE, "data", "smn_sites.tsv")
EXONS = os.path.join(HERE, "data", "smn_exons.tsv")
CONTROLS = os.path.join(HERE, "data", "control_exons.bed")
C840 = 70951946       # SMN1 c.840 (exon 7)
NEAR_BP = 300         # "near": the differing sites within this distance of c.840 (intron 6 and 7, exome flanks)
# chosen on the tuning half of the 1000 Genomes panel (tests/smn_eval.py, README section 7)
SITE_SET = "c840"     # c840: exon 7 base only; near: also the differing sites within NEAR_BP of it
DEPTH_EXONS = "exon7" # all: median of the 8 exon pairs; exon7: exon 7 alone (an SMN2 lacking exons 7-8 is not counted)
MIN_READS = 40        # reads at the sites for a call
CUTS = (0.5, 1.2, 2.45, 3.45)  # SMN1 estimate -> copies 0, 1, 2, 3, 4+
CUTS_SMN2 = (0.3, 1.1, 2.35, 3.25)  # SMN2 estimate -> copies 0, 1, 2, 3, 4+
ZERO_F = 0.05         # SMN1 share below which no SMN1 is called without a kit reference
CARRIER_MIN_READS = 100  # reads at c.840 for SMN1 copies (carrier or not); below, only no SMN1 is called


def prefix_of(bam, reference):
    out = subprocess.run(["samtools", "view", "-H"] + (["-T", reference] if reference else []) + [bam],
                         capture_output=True, text=True, check=True).stdout
    return "chr" if "SN:chr5" in out else ""


def load_sites():
    out = []
    for line in open(SITES):
        if not line.startswith("#"):
            p1, b1, p2, b2, ann = line.rstrip("\n").split("\t")
            out.append((int(p1), b1.upper(), int(p2), b2.upper(), ann))
    return out


def pileup_counts(bam, reference, chrom, positions):
    """{pos: Counter(base)} from samtools mpileup (all mapping qualities, base quality >= 13)."""
    with tempfile.NamedTemporaryFile("w", suffix=".bed", delete=False) as f:
        for p in sorted(set(positions)):
            f.write(f"{chrom}\t{p - 1}\t{p}\n")
        bed = f.name
    cmd = ["samtools", "mpileup", "-q", "0", "-Q", "13", "--ff", "1796", "-B", "-d", "100000", "-l", bed]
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


def regions(pfx):
    out = []
    for line in open(EXONS):
        if not line.startswith("#"):
            ex, c, s1, e1, s2, e2 = line.rstrip("\n").split("\t")
            out += [(f"SMN1_{ex}", pfx + c, int(s1), int(e1)), (f"SMN2_{ex}", pfx + c, int(s2), int(e2))]
    for line in open(CONTROLS):
        c, s, e, g = line.rstrip("\n").split("\t")[:4]
        out.append((f"ctrl_{s}_{g}", pfx + c, int(s), int(e)))
    return out


def depths(bam, reference, regs):
    """{name: mean depth} by samtools bedcov (all mapping qualities, no duplicate/secondary/failed reads)."""
    with tempfile.NamedTemporaryFile("w", suffix=".bed", delete=False) as f:
        for n, c, s, e in regs:
            f.write(f"{c}\t{s}\t{e}\t{n}\n")
        bed = f.name
    cmd = ["samtools", "bedcov", "-Q", "0", "-G", "1796", "-j"] + (["--reference", reference] if reference else [])
    res = subprocess.run(cmd + [bed, bam], capture_output=True, text=True)
    os.unlink(bed)
    if res.returncode:
        sys.exit(res.stderr)
    return {n: int(tot) / max(1, int(e) - int(s))
            for c, s, e, n, tot in (line.split("\t")[:5] for line in res.stdout.splitlines())}


def measure(bam, reference=None):
    """Raw data of one exome: per-site SMN1/SMN2 read counts, per-exon (SMN1 + SMN2) / control depth ratios."""
    pfx = prefix_of(bam, reference)
    sites = load_sites()
    pc = pileup_counts(bam, reference, pfx + "5", [s[0] for s in sites] + [s[2] for s in sites])
    rows = []
    for p1, b1, p2, b2, ann in sites:
        a, b = pc.get(p1, collections.Counter()), pc.get(p2, collections.Counter())
        rows.append({"pos_smn1": p1, "pos_smn2": p2, "annotation": ann, "smn1_reads": a[b1] + b[b1],
                     "smn2_reads": a[b2] + b[b2]})
    dep = depths(bam, reference, regions(pfx))
    ctrl = [v for k, v in dep.items() if k.startswith("ctrl_") and v > 0]
    norm = statistics.median(ctrl) if ctrl else 0.0
    ratios = {k[5:]: (dep[k] + dep.get("SMN2_" + k[5:], 0.0)) / norm if norm else 0.0
              for k in dep if k.startswith("SMN1_")}
    return rows, ratios, norm


def share(rows, site_set=None, min_reads=None):
    """(SMN1 share, reads) at the chosen sites."""
    site_set, min_reads = site_set or SITE_SET, min_reads or MIN_READS
    use = [r for r in rows if r["pos_smn1"] == C840 or (site_set == "near" and abs(r["pos_smn1"] - C840) <= NEAR_BP)]
    n1, n2 = sum(r["smn1_reads"] for r in use), sum(r["smn2_reads"] for r in use)
    return (n1 / (n1 + n2) if n1 + n2 >= min_reads else None), n1 + n2


def reference_from(measured, site_set=None, min_reads=None):
    """Kit reference: per exon, the depth ratio of one copy = median over the exomes of r_exon f / 2 (most people
    have two SMN1 copies)."""
    per = collections.defaultdict(list)
    n = 0
    for rows, ratios, _n in measured:
        f, _reads = share(rows, site_set, min_reads)
        if f is None or f < ZERO_F:
            continue
        n += 1
        for e, r in ratios.items():
            per[e].append(r * f / 2)
    return {"exon": {e: statistics.median(v) for e, v in per.items() if statistics.median(v) > 0}, "n": n}


def total_copies(ratios, kit, depth_exons=None):
    """SMN1 + SMN2 copies from the exon depth: median over the exons of ratio / the kit's ratio per copy."""
    depth_exons = depth_exons or DEPTH_EXONS
    ex = kit["exon"]
    use = ["exon7"] if depth_exons == "exon7" else [e for e in ratios if e in ex]
    vals = [ratios[e] / ex[e] for e in use if e in ex and e in ratios]
    return statistics.median(vals) if vals else None


def estimate(rows, ratios, norm, kit=None, site_set=None, depth_exons=None, min_reads=None, cuts=None, cuts2=None,
             carrier_min_reads=None):
    cuts = cuts or CUTS
    f, reads = share(rows, site_set, min_reads)
    res = {"tool": f"wes_smn {VERSION}", "site_reads": reads, "c840_reads": share(rows, "c840", 1)[1], "smn1_fraction": round(f, 3) if f is not None else None,
           "control_depth": round(norm, 1), "calibrated": bool(kit and kit.get("exon"))}
    if f is None:
        res.update(call="not determined", smn1_copies=None, smn2_copies=None,
                   note=f"fewer than {min_reads or MIN_READS} reads at SMN exon 7 (not captured?)")
        return res
    if not res["calibrated"]:
        zero = f < ZERO_F
        res.update(smn1_copies=0 if zero else None, smn2_copies=None,
                   call=("no SMN1 exon 7 detected: consistent with spinal muscular atrophy (SMN1 absent on both "
                         "chromosomes); confirm by MLPA or qPCR" if zero else
                         "SMN1 present; copies not determined (uncalibrated: no kit reference), so carrier status "
                         "is not assessed"))
        return res
    t = total_copies(ratios, kit, depth_exons)
    e1, e2 = t * f, t * (1 - f)
    n1 = sum(1 for x in cuts if e1 >= x)
    n2 = sum(1 for x in (cuts2 or CUTS_SMN2) if e2 >= x)
    if f < ZERO_F:
        n1 = 0
    res.update(smn1_estimate=round(e1, 2), smn2_estimate=round(e2, 2), smn1_copies=n1, smn2_copies=n2)
    res["call"] = ("no SMN1: consistent with spinal muscular atrophy; confirm by MLPA or qPCR" if n1 == 0 else
                   "one SMN1 copy: SMA carrier (one chromosome without SMN1); confirm by MLPA or qPCR" if n1 == 1 else
                   f"{n1}{'+' if n1 == len(cuts) else ''} SMN1 copies: not a carrier of an SMN1 deletion (a '2+0' "
                   "silent carrier cannot be excluded)")
    res["smn2_note"] = (f"{n2}{'+' if n2 == len(cuts) else ''} SMN2 copies" +
                        ("; with no SMN1, more SMN2 copies usually mean a milder type" if n1 == 0 else ""))
    c840_reads = share(rows, "c840", 1)[1]
    if n1 and c840_reads < (carrier_min_reads or CARRIER_MIN_READS):
        # too few reads at exon 7 to tell one copy from two reliably: the estimate is kept, the copies are not called
        res.update(smn1_copies=None, smn2_copies=None, smn1_copies_low_depth=n1, smn2_note="",
                   call=f"SMN1 present; copies not called: {c840_reads} reads at c.840 (exon 7), fewer than the "
                        f"{carrier_min_reads or CARRIER_MIN_READS} needed to tell one copy (carrier) from two",
                   note=f"{c840_reads} reads at SMN1/SMN2 c.840 (at least {carrier_min_reads or CARRIER_MIN_READS} needed for "
                        "the carrier status)")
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
        res["missing_copy_note"] = (f"aggregate missing-copy evidence at the SMN locus (missing_fraction {mc:.2f}): "
                                    "an unseen SMN paralog may contribute reads, so copy numbers are uncertain; "
                                    "confirm by MLPA or qPCR")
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
        mc = mc_evidence(missing_copy, pfx + "5", min(pos), max(pos) + 1)
        flag_missing_copy(res, mc, mc_threshold)
    res["seconds"] = round(time.time() - t0, 1)
    return res, rows


def build_reference(path, bams, reference):
    kit = reference_from([measure(b, reference) for b in bams])
    with open(path, "w") as f:
        f.write(f"# wes_smn {VERSION} kit reference from {kit['n']} exomes of one capture kit: per SMN exon, the "
                "depth (SMN1 + SMN2, relative to the chr5 control exons) of one copy, median of r f / 2\n")
        for e in sorted(kit["exon"]):
            f.write(f"exon\t{e}\t{kit['exon'][e]:.5f}\n")


def load_kit(path):
    if not path:
        return None
    kit = {"exon": {}}
    for line in open(path):
        if not line.startswith("#"):
            k, e, v = line.rstrip("\n").split("\t")[:3]
            kit[k][e] = float(v)
    return kit


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--bam")
    ap.add_argument("--reference")
    ap.add_argument("--kit-reference")
    ap.add_argument("--missing-copy", help="BED of copy-deficit loci with a missing-copy evidence score in column 5 "
                                           "(0-1000, e.g. CERTA b8_annotate.py *.loci.bed): if the SMN locus overlaps a "
                                           "locus scored >= --mc-threshold, the call is flagged for confirmation")
    ap.add_argument("--mc-threshold", type=float, default=0.5, help="missing_fraction (0-1) above which the SMN call "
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
            cols = ["pos_smn1", "pos_smn2", "annotation", "smn1_reads", "smn2_reads"]
            f.write("\t".join(cols) + "\n")
            for r in rows:
                f.write("\t".join(str(r[c]) for c in cols) + "\n")
    out = json.dumps(res, indent=1)
    if a.json:
        open(a.json, "w").write(out + "\n")
    else:
        print(out)


if __name__ == "__main__":
    main()
