#!/usr/bin/env python3
"""Alpha-globin gene copies (HBA1 + HBA2) from an exome: alpha-thalassaemia deletions and carrier status.

Most people have four alpha-globin genes (aa/aa: HBA2 and HBA1 on each chromosome 16). The common deletions remove
one gene (-a3.7, -a4.2: silent carrier, 3 genes) or both genes of one chromosome (--SEA, --MED, --FIL ...: 2 genes
in cis); two genes can also be missing one on each chromosome (-a/-a). One gene left is HbH disease, none Hb Bart's
hydrops fetalis. A triplication (aaa/aa, 5 genes) worsens beta-thalassaemia.
HBA2 and HBA1 are near identical, so their reads are counted together (all mapping qualities, no duplicate,
secondary or failed reads): per coding exon pair, the depth of HBA2 + HBA1 against the chr16 control exons (0.2-1.5 Mb)
(data/control_exons.bed) is r. A kit reference (--kit-reference, built with --build-reference from >= 30 of the
laboratory's exomes of one capture kit) holds, per exon, the median over those exomes of r / 4 (most people have four
genes); a sample has (sum of r over the exon pairs) / (sum of the kit's ratios per copy) genes. HBQ1, HBM and HBZ
are measured the same way (two copies expected, median over their exons): one copy of HBQ1 (below HBQ1_CIS) with two
alpha genes points to a cis deletion of both alpha genes (--SEA and --MED remove HBQ1; -a/-a in trans does not).
Without a kit reference, with fewer than MIN_READS reads over the HBA exons (estimates run low there), or with an
estimate inside a NO_CALL band, no copies are stated. CUTS, NO_CALL, MIN_READS and HBQ1_CIS were chosen on the tuning
half of 1000 Genomes exomes with long-read truth (README section 7).
Not detected: point variants (in the variant calls), deletions of the regulatory element HS-40 alone, and which of
the two chromosomes carries what when two genes are missing without HBQ1 (cis or trans needs the parents or MLPA).

    wes_hba.py --bam s.bam [--reference ref.fa] [--kit-reference kit.tsv] --tsv exons.tsv --json summary.json
    wes_hba.py --build-reference kit.tsv [--reference ref.fa] a.bam b.bam ...
"""
import argparse
import collections
import json
import os
import statistics
import subprocess
import sys
import tempfile
import time

VERSION = "0.1.0"
HERE = os.path.dirname(os.path.abspath(__file__))
EXONS = os.path.join(HERE, "data", "globin_exons.tsv")
CONTROLS = os.path.join(HERE, "data", "control_exons.bed")
EXPECTED = {"HBA": 4, "HBZ": 2, "HBM": 2, "HBQ1": 2}
# chosen on the tuning half of the 1000 Genomes panel (tests/hba_eval.py, README section 7)
CUTS = (0.5, 1.5, 2.5, 3.45, 5.25)  # alpha-gene estimate -> 0, 1, 2, 3, 4, 5+ genes
# estimates inside these bands are not called (fitted so that false calls among four-gene people stay <= 1 %)
NO_CALL = ((5.25, 5.45),)
MIN_READS = 600                     # reads over the HBA2 + HBA1 exons for a call: below it the estimates run low
HBQ1_CIS = 1.25                     # HBQ1 estimate below which HBQ1 is called deleted on one chromosome


def prefix_of(bam, reference):
    out = subprocess.run(["samtools", "view", "-H"] + (["-T", reference] if reference else []) + [bam],
                         capture_output=True, text=True, check=True).stdout
    return "chr" if "SN:chr16" in out else ""


def regions(pfx):
    out = []
    for line in open(EXONS):
        if not line.startswith("#"):
            g, ex, c, s, e = line.rstrip("\n").split("\t")
            out.append((f"{g}_{ex}", pfx + c, int(s), int(e)))
    for line in open(CONTROLS):
        c, s, e, g = line.rstrip("\n").split("\t")[:4]
        out.append((f"ctrl_{s}_{g}", pfx + c, int(s), int(e)))
    return out


def bedcov(bam, reference, regs, reads):
    """{name: mean depth} (or read count with reads=True) by samtools bedcov, all mapping qualities, no
    duplicate/secondary/failed reads."""
    with tempfile.NamedTemporaryFile("w", suffix=".bed", delete=False) as f:
        for n, c, s, e in regs:
            f.write(f"{c}\t{s}\t{e}\t{n}\n")
        bed = f.name
    cmd = ["samtools", "bedcov", "-Q", "0", "-G", "1796", "-j"] + (["-c"] if reads else [])
    cmd += (["--reference", reference] if reference else [])
    res = subprocess.run(cmd + [bed, bam], capture_output=True, text=True)
    os.unlink(bed)
    if res.returncode:
        sys.exit(res.stderr)
    out = {}
    for line in res.stdout.splitlines():
        t = line.split("\t")
        c, s, e, n, tot = t[:5]
        out[n] = int(t[5]) if reads else int(tot) / max(1, int(e) - int(s))
    return out


def depths(bam, reference, regs):
    return bedcov(bam, reference, regs, False)


def measure(bam, reference=None):
    """Raw data of one exome: per-exon depth ratios to the control exons (HBA2 + HBA1 paired as HBA), the control
    depth and the reads over the HBA exons."""
    pfx = prefix_of(bam, reference)
    regs = regions(pfx)
    dep = depths(bam, reference, regs)
    ctrl = [v for k, v in dep.items() if k.startswith("ctrl_") and v > 0]
    norm = statistics.median(ctrl) if ctrl else 0.0
    ratios = {}
    for k, v in dep.items():
        if k.startswith("ctrl_") or k.startswith("HBA1_"):
            continue
        if k.startswith("HBA2_"):
            ex = k[5:]
            ratios["HBA_" + ex] = (v + dep.get("HBA1_" + ex, 0.0)) / norm if norm else 0.0
        else:
            ratios[k] = v / norm if norm else 0.0
    hba = [r for r in regs if r[0].startswith(("HBA2_", "HBA1_"))]
    reads = sum(bedcov(bam, reference, hba, True).values())
    return ratios, norm, reads


def reference_from(measured):
    """Kit reference: per exon, the depth ratio of one copy = median over the exomes of r / expected copies."""
    per = collections.defaultdict(list)
    n = 0
    for ratios, _norm, _reads in measured:
        if not ratios:
            continue
        n += 1
        for e, r in ratios.items():
            per[e].append(r / EXPECTED[e.split("_")[0]])
    return {"exon": {e: statistics.median(v) for e, v in per.items() if statistics.median(v) > 0}, "n": n}


def gene_copies(ratios, kit, gene):
    """Copies of a gene: HBA (both alpha genes) pooled over its exons (sum of ratios / sum of the kit's ratios per
    copy, less noisy than the median on the tuning half); the others the median over their exons."""
    ex = kit["exon"]
    use = [e for e in ratios if e.split("_")[0] == gene and e in ex]
    if not use:
        return None
    if gene == "HBA":
        return sum(ratios[e] for e in use) / sum(ex[e] for e in use)
    return statistics.median(ratios[e] / ex[e] for e in use)


CALLS = {
    0: "no alpha-globin gene (--/--): consistent with Hb Bart's hydrops fetalis; confirm by MLPA or gap-PCR",
    1: "one alpha-globin gene (--/-a): consistent with HbH disease; confirm by MLPA or gap-PCR",
    2: "two alpha-globin genes: alpha-thalassaemia trait (two genes missing, either both on one chromosome, --/aa, "
       "or one on each, -a/-a); confirm by MLPA or gap-PCR",
    3: "three alpha-globin genes (-a/aa): silent alpha-thalassaemia carrier (one gene deleted, usually -a3.7 or "
       "-a4.2); confirm by gap-PCR if relevant for couple screening",
    4: "four alpha-globin genes (aa/aa): no alpha-thalassaemia deletion detected",
    5: "five or more alpha-globin genes (e.g. aaa/aa triplication): no alpha-thalassaemia; with a beta-thalassaemia "
       "variant it worsens the beta-thalassaemia phenotype",
}


def estimate(ratios, norm, reads, kit=None, cuts=None, min_reads=None, no_call=None):
    cuts = cuts or CUTS
    min_reads = min_reads or MIN_READS
    no_call = no_call or NO_CALL
    res = {"tool": f"wes_hba {VERSION}", "hba_reads": reads, "control_depth": round(norm, 1),
           "calibrated": bool(kit and kit.get("exon")), "alpha_genes": None}
    if not res["calibrated"]:
        res.update(call="alpha-globin genes not counted (uncalibrated: no kit reference)",
                   note="a kit reference from at least 30 exomes of the same capture kit is needed")
        return res
    if reads < min_reads:
        res.update(call=f"alpha-globin genes not counted: {reads} reads over the HBA1/HBA2 exons, fewer than the "
                        f"{min_reads} needed",
                   note=f"{reads} reads over the HBA1/HBA2 exons (at least {min_reads} needed)")
        return res
    t = gene_copies(ratios, kit, "HBA")
    res["alpha_estimate"] = round(t, 2)
    for lo, hi in no_call:
        if lo <= t < hi:
            res.update(call=f"alpha-globin genes not counted: the estimate {t:.2f} lies between two gene counts "
                            f"({lo}-{hi}), where this kit cannot tell them apart",
                       note=f"estimate {t:.2f} between {lo} and {hi} genes: confirm by gap-PCR or MLPA if needed")
            return res
    n = sum(1 for x in cuts if t >= x)
    res.update(alpha_genes=n, call=CALLS[min(n, 5)])
    for g in ("HBQ1", "HBM", "HBZ"):
        v = gene_copies(ratios, kit, g)
        res[g.lower() + "_estimate"] = round(v, 2) if v is not None else None
    q = res.get("hbq1_estimate")
    if n == 2 and q is not None and q < HBQ1_CIS:
        res["cis"] = True
        res["call"] = ("two alpha-globin genes, and HBQ1 is deleted on one chromosome: consistent with both alpha "
                       "genes deleted on one chromosome (--/aa, e.g. --SEA or --MED): alpha-thalassaemia trait with a "
                       "risk of Hb Bart's hydrops fetalis if the partner also carries a -- deletion; confirm by gap-PCR "
                       "or MLPA")
    elif n in (0, 1, 2):
        res["cis"] = None
    return res


def analyse(bam, reference=None, kit=None):
    t0 = time.time()
    ratios, norm, reads = measure(bam, reference)
    res = estimate(ratios, norm, reads, kit)
    res["seconds"] = round(time.time() - t0, 1)
    return res, ratios


def build_reference(path, bams, reference):
    kit = reference_from([measure(b, reference) for b in bams])
    with open(path, "w") as f:
        f.write(f"# wes_hba {VERSION} kit reference from {kit['n']} exomes of one capture kit: per exon, the depth "
                "(relative to the chr16 control exons at 0.2-1.5 Mb; HBA = HBA2 + HBA1) of one copy, median of r / expected copies\n")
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
    ap.add_argument("--tsv")
    ap.add_argument("--json")
    ap.add_argument("--build-reference", metavar="OUT")
    ap.add_argument("bams", nargs="*")
    a = ap.parse_args(argv)
    if a.build_reference:
        build_reference(a.build_reference, a.bams, a.reference)
        return
    kit = load_kit(a.kit_reference)
    res, ratios = analyse(a.bam, a.reference, kit)
    if a.tsv:
        with open(a.tsv, "w") as f:
            f.write("exon\tdepth_ratio\tkit_ratio_per_copy\tcopies\n")
            for e in sorted(ratios):
                k = (kit or {}).get("exon", {}).get(e)
                f.write(f"{e}\t{ratios[e]:.4f}\t{k if k is not None else ''}\t"
                        f"{round(ratios[e] / k, 2) if k else ''}\n")
    out = json.dumps(res, indent=1)
    if a.json:
        open(a.json, "w").write(out + "\n")
    else:
        print(out)


if __name__ == "__main__":
    main()
