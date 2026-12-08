#!/usr/bin/env python3
"""Repeat expansions in an exome: ExpansionHunter 5 on the disease repeats, with what an exome can assess.

ExpansionHunter (Illumina, Apache-2.0) sizes the 86 disease repeats as gnomAD v3.1.3 defines them (data/
repeat_catalog.grch38.json, CC0; gnomAD published these repeats' genotypes for 18,511 genomes), with the normal and
pathogenic ranges of STRchive (Dashnow lab, MIT) where STRchive defines the repeat over the same region.
data/repeat_loci.tsv says, per repeat, what the validation found (data/build_repeat_loci.py, tests/repeats_eval.py,
README section 7; GIAB exomes of the workflow's kit against genomes, Mendelian checks, simulated expansions):
* screened: sized reliably from an exome, STRchive's ranges fit gnomAD's counts (at most 0.5 % of its alleles in
  the pathogenic range), and simulated expansions were flagged; each genotype is classified normal, possible
  expansion (an allele above the normal maximum or gnomAD's 99.5th percentile, the higher, so that at most 0.5 % of
  healthy alleles are flagged) or in the pathogenic range. Expansions longer than the reads are often underestimated,
  so a possible expansion needs a targeted test (repeat-primed PCR);
* sizes only: sized reliably, but the ranges do not fit the counts or simulated expansions were missed: sizes
  without a classification, and an expansion is not excluded;
* not assessable: an exome rarely covers the repeat (intronic or untranslated repeats, GC-rich promoters): listed,
  so that a negative report is not read as an exclusion (FMR1, C9orf72, FXN, RFC1 among them).
Reads entirely inside a repeat (ExpansionHunter's in-repeat reads) mean an allele longer than the reads; its size
is an estimate with a wide confidence interval.

Kit background (--kit-reference, built by --build-reference from exomes of the same kit and pipeline): at some
repeats a kit's reads carry noise longer than the normal size in every exome (10-21 % of the reads at ARX's second alanine
repeat in 11 of the laboratory's 12 DRAGEN exomes, none in GIAB's IDT exomes), and ExpansionHunter then calls
an allele in the pathogenic range from it in some healthy exomes. Where the kit's median exome has at least 50 per
mille of its reads at a screened repeat above the size flagged (the weakest tenth of simulated true expansions,
README section 7), an expansion cannot be told from that noise: the repeat is reported as "kit background", not
classified.

    wes_repeats.py --bam s.bam --reference ref.fa [--sex auto|female|male] [--kit-reference kit.tsv]
        --tsv repeats.tsv --json summary.json
    wes_repeats.py --build-reference kit.tsv --reference ref.fa BAM|EH.json [...]
"""
import argparse
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
import time

VERSION = "0.2.0"
NOISE_PERMILLE = 50  # kit median at or above: the repeat is kit background (README section 7)
HERE = os.path.dirname(os.path.abspath(__file__))
CATALOG = os.path.join(HERE, "data", "repeat_catalog.grch38.json")
LOCI = os.path.join(HERE, "data", "repeat_loci.tsv")
COLS = ["variant", "gene", "disease", "inheritance", "status", "genotype", "confidence_interval", "normal_max",
        "pathogenic_min", "class", "spanning_reads", "flanking_reads", "inrepeat_reads", "locus_coverage",
        "above_flag_permille", "kit_permille", "note"]


def load_loci(path=LOCI):
    out = {}
    for line in open(path):
        if line.startswith("#"):
            continue
        t = line.rstrip("\n").split("\t")
        r = dict(zip(["variant", "locus", "gene", "disease", "inheritance", "normal_max", "pathogenic_min",
                      "flag_above", "status", "validation"], t))
        for k in ("normal_max", "pathogenic_min", "flag_above"):
            r[k] = int(r[k]) if r[k] not in ("", "None") else None
        out[r["variant"]] = r
    return out


def sex_of(bam):
    """female / male from the reads on X and Y (samtools idxstats)."""
    res = subprocess.run(["samtools", "idxstats", bam], capture_output=True, text=True, check=True).stdout
    n = {t[0].replace("chr", ""): int(t[2]) for t in (l.split("\t") for l in res.splitlines()) if len(t) > 2}
    x, y = n.get("X", 0), n.get("Y", 0)
    return "male" if x and y / x > 0.02 else "female"


def classify(alleles, flag, pmin):
    """normal / possible expansion (above flag: the normal maximum or gnomAD's 99.5th percentile, the higher) /
    pathogenic range (STRchive's pathogenic minimum)."""
    if flag is None or pmin is None:
        return ""
    cls = ["pathogenic range" if a >= pmin else ("possible expansion" if a > flag else "normal") for a in alleles]
    order = {"normal": 0, "possible expansion": 1, "pathogenic range": 2}
    return max(cls, key=lambda c: order[c])


def counts(s):
    return [(int(a), int(b)) for a, b in re.findall(r"\((\d+), (\d+)\)", s or "")]


def total(s):
    return sum(b for _a, b in counts(s))


def above_permille(var, flag):
    """per mille of the reads at a repeat (spanning, flanking, in-repeat) with more units than the size flagged"""
    reads = [x for k in ("CountsOfSpanningReads", "CountsOfFlankingReads", "CountsOfInrepeatReads")
             for x in counts(var.get(k))]
    n = sum(c for _s, c in reads)
    return round(1000 * sum(c for s, c in reads if s > flag) / n, 1) if n else None


def flag_of(meta):
    return meta["flag_above"] if meta["flag_above"] is not None else meta["normal_max"]


def load_kit(path):
    """--build-reference table -> {variant: (exomes, median per mille)}"""
    out = {}
    for line in open(path):
        if line.startswith("#"):
            continue
        t = line.rstrip("\n").split("\t")
        out[t[0]] = (int(t[1]), float(t[2]))
    return out


def run(bam, reference, sex, threads, eh="ExpansionHunter", catalog=CATALOG):
    d = tempfile.mkdtemp()
    try:
        res = subprocess.run([eh, "--reads", bam, "--reference", reference, "--variant-catalog", catalog, "--sex", sex,
                              "--output-prefix", os.path.join(d, "eh"), "--threads", str(threads)],
                             capture_output=True, text=True)
        if res.returncode:
            sys.exit(res.stderr[-2000:])
        return json.load(open(os.path.join(d, "eh.json")))
    finally:
        shutil.rmtree(d, ignore_errors=True)


def rows_from(eh_json, loci, kit=None):
    rows = []
    seen = set()
    for loc, v in eh_json.get("LocusResults", {}).items():
        for vid, var in v.get("Variants", {}).items():
            meta = loci.get(vid)
            if not meta:
                continue
            seen.add(vid)
            g = var.get("Genotype")
            al = [int(x) for x in g.split("/")] if g else []
            irr = total(var.get("CountsOfInrepeatReads"))
            st = meta["status"]
            flag = flag_of(meta)
            cls = classify(al, flag, meta["pathogenic_min"]) if st == "screened" and al else ""
            above = above_permille(var, flag) if flag is not None else None
            note = []
            k = (kit or {}).get(vid)
            if st == "screened" and k and k[1] >= NOISE_PERMILLE:
                cls = "kit background"
                note.append(f"in {k[0]} exomes of this kit a median {k[1]:g} per mille of the reads here are longer than "
                            f"{flag} units (noise of the kit's reads): an expansion cannot be told from it; test by "
                            "repeat-primed PCR if suspected")
            if irr:
                note.append(f"{irr} reads entirely inside the repeat: an allele longer than the reads (size estimated)")
            if st == "not assessable":
                note.append("an exome rarely covers this repeat")
            rows.append({"variant": vid, "gene": meta["gene"], "disease": meta["disease"],
                         "inheritance": meta["inheritance"], "status": st, "genotype": g or "",
                         "confidence_interval": var.get("GenotypeConfidenceInterval", "") or "",
                         "normal_max": meta["normal_max"], "pathogenic_min": meta["pathogenic_min"],
                         "class": cls if g else ("not called" if st != "not assessable" else ""),
                         "spanning_reads": total(var.get("CountsOfSpanningReads")),
                         "flanking_reads": total(var.get("CountsOfFlankingReads")), "inrepeat_reads": irr,
                         "locus_coverage": round(v.get("Coverage", 0) or 0, 1), "above_flag_permille": above,
                         "kit_permille": k[1] if k else None, "note": "; ".join(note)})
    for vid, meta in loci.items():
        if vid not in seen:
            rows.append({"variant": vid, "gene": meta["gene"], "disease": meta["disease"],
                         "inheritance": meta["inheritance"], "status": meta["status"], "genotype": "",
                         "confidence_interval": "", "normal_max": meta["normal_max"],
                         "pathogenic_min": meta["pathogenic_min"],
                         "class": "" if meta["status"] == "not assessable" else "not called", "spanning_reads": 0,
                         "flanking_reads": 0, "inrepeat_reads": 0, "locus_coverage": 0, "above_flag_permille": None,
                         "kit_permille": None, "note": "no reads"})
    order = {"pathogenic range": 0, "possible expansion": 1, "": 2, "kit background": 3, "normal": 4, "not called": 5}
    rows.sort(key=lambda r: (r["status"] == "not assessable", order.get(r["class"], 5), r["gene"]))
    return rows


def build_reference(out, bams, reference, threads, eh, catalog, loci):
    """per screened repeat: the exomes and the median (and maximum) per mille of reads above the size flagged"""
    per = {}
    for bam in bams:  # a BAM, or ExpansionHunter's JSON of one (--eh-json): each exome sized once for many panels
        res = json.load(open(bam)) if bam.endswith(".json") else run(bam, reference, sex_of(bam), threads, eh, catalog)
        for v in res.get("LocusResults", {}).values():
            for vid, var in v.get("Variants", {}).items():
                meta = loci.get(vid)
                if meta and meta["status"] == "screened" and flag_of(meta) is not None:
                    p = above_permille(var, flag_of(meta))
                    if p is not None:
                        per.setdefault(vid, []).append(p)
    with open(out, "w") as f:
        f.write(f"# wes_repeats {VERSION} kit reference: {len(bams)} exomes; per mille of the reads at each screened "
                f"repeat above the size flagged; kit background from a median of {NOISE_PERMILLE}\n")
        f.write("#variant\texomes\tmedian_permille\tmax_permille\tper_exome\n")
        for vid in sorted(per):
            x = sorted(per[vid])
            med = x[len(x) // 2] if len(x) % 2 else (x[len(x) // 2 - 1] + x[len(x) // 2]) / 2
            f.write(f"{vid}\t{len(x)}\t{med:g}\t{x[-1]:g}\t{','.join(f'{p:g}' for p in per[vid])}\n")
    return per


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--bam")
    ap.add_argument("--kit-reference", help="kit background of the screened repeats (--build-reference)")
    ap.add_argument("--build-reference", metavar="OUT", help="write a kit reference from the BAMs given")
    ap.add_argument("bams", nargs="*", help="--build-reference: BAMs of exomes of the same kit and pipeline, or "
                                            "ExpansionHunter JSONs of them (--eh-json)")
    ap.add_argument("--eh-json", help="also keep ExpansionHunter's JSON (for --build-reference)")
    ap.add_argument("--reference", required=True)
    ap.add_argument("--sex", default="auto", choices=("auto", "female", "male"))
    ap.add_argument("--threads", type=int, default=2)
    ap.add_argument("--expansionhunter", default="ExpansionHunter")
    ap.add_argument("--catalog", default=CATALOG, help="ExpansionHunter catalogue (default: the bundled STRchive one)")
    ap.add_argument("--loci", default=LOCI, help="repeat table (default: the bundled data/repeat_loci.tsv)")
    ap.add_argument("--tsv")
    ap.add_argument("--json")
    a = ap.parse_args(argv)
    t0 = time.time()
    loci = load_loci(a.loci)
    if a.build_reference:
        if not a.bams:
            ap.error("--build-reference needs BAMs")
        build_reference(a.build_reference, a.bams, a.reference, a.threads, a.expansionhunter, a.catalog, loci)
        return 0
    if not (a.bam and a.tsv and a.json):
        ap.error("--bam, --tsv and --json are required")
    kit = load_kit(a.kit_reference) if a.kit_reference else None
    sex = sex_of(a.bam) if a.sex == "auto" else a.sex
    eh_json = run(a.bam, a.reference, sex, a.threads, a.expansionhunter, a.catalog)
    if a.eh_json:
        with open(a.eh_json, "w") as f:
            json.dump(eh_json, f)
    rows = rows_from(eh_json, loci, kit)
    with open(a.tsv, "w") as f:
        f.write("\t".join(COLS) + "\n")
        for r in rows:
            f.write("\t".join("" if r[c] is None else str(r[c]) for c in COLS) + "\n")
    assessed = [r for r in rows if r["status"] != "not assessable"]
    ok_genes = {r["gene"] for r in assessed}
    res = {"tool": f"wes_repeats {VERSION}", "expansionhunter": "5.0.0",
           "catalogue": "gnomAD v3.1.3 repeats, STRchive ranges", "sex": sex,
           "repeats": len(rows), "assessable": len(assessed), "called": sum(1 for r in assessed if r["genotype"]),
           "pathogenic_range": [{k: r[k] for k in ("gene", "disease", "genotype", "confidence_interval", "inheritance",
                                                    "pathogenic_min", "note")}
                                for r in rows if r["class"] == "pathogenic range"],
           "possible_expansion": [{k: r[k] for k in ("gene", "disease", "genotype", "confidence_interval", "inheritance",
                                                      "normal_max", "pathogenic_min", "note")}
                                  for r in rows if r["class"] == "possible expansion"],
           "kit_reference": {"exomes": max(k[0] for k in kit.values()) if kit else 0,
                             "noise_permille": NOISE_PERMILLE} if kit is not None else None,
           "kit_background": sorted({r["gene"] for r in rows if r["class"] == "kit background"}),
           "not_called": sorted({r["gene"] for r in assessed if not r["genotype"]}),
           "not_assessable": sorted({r["gene"] for r in rows if r["status"] == "not assessable"} - ok_genes),
           "seconds": round(time.time() - t0, 1)}
    with open(a.json, "w") as f:
        json.dump(res, f, indent=1)
        f.write("\n")


if __name__ == "__main__":
    sys.exit(main())
