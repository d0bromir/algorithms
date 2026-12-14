#!/usr/bin/env python3
"""Biological traits from exome reads: the few where one or a handful of variants decide most of the outcome.

Every trait site is genotyped from the reads (bcftools mpileup) and read with a fixed published rule. Each trait has
an evidence level for the step from genotype to trait:
  high      the genotype settles the trait in almost everyone of the populations studied
  moderate  it is the main cause known, with exceptions
  low       it shifts the odds only
Age: an exome cannot give an age in years (the clocks that do read DNA methylation). What it can show are two changes
that blood gathers with age: loss of chromosome Y in men (chromosome Y depth, wes_cnv) and mosaic variants in the genes
of clonal haematopoiesis (wes_mosaic). Both, when present, make a higher age likelier; their absence says nothing.

    wes_traits.py --bam sample.bam --reference GRCh38.fa --json out.json --tsv out.tsv [--cnv cnv.json] [--mosaic m.tsv]
"""
import argparse
import csv
import json
import os
import subprocess
import sys
import tempfile
import time

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
VERSION = "0.1.0"
MIN_DEPTH = 10
HET = (0.15, 0.85)
Y_LOSS = 0.85  # chromosome Y depth below this share of the panel's men (laboratory men: 0.94-1.03)

# GRCh38, plus strand: rs id -> (chromosome, position, reference, alternative allele, gene, change)
SITES = {
    "rs12913832": ("15", 28120472, "A", "G", "HERC2/OCA2", "intron"),
    "rs1426654": ("15", 48134287, "A", "G", "SLC24A5", "p.Thr111Ala"),
    "rs16891982": ("5", 33951588, "C", "G", "SLC45A2", "p.Leu374Phe"),
    "rs312262906": ("16", 89919342, "C", "CA", "MC1R", "p.Asn29fs"),
    "rs1805006": ("16", 89919510, "C", "A", "MC1R", "p.Asp84Glu"),
    "rs11547464": ("16", 89919683, "G", "A", "MC1R", "p.Arg142His"),
    "rs1805007": ("16", 89919709, "C", "T", "MC1R", "p.Arg151Cys"),
    "rs201326893": ("16", 89919714, "C", "A", "MC1R", "p.Tyr152Ter"),
    "rs1110400": ("16", 89919722, "T", "C", "MC1R", "p.Ile155Thr"),
    "rs1805008": ("16", 89919736, "C", "T", "MC1R", "p.Arg160Trp"),
    "rs1805009": ("16", 89920138, "G", "C", "MC1R", "p.Asp294His"),
    "rs3827760": ("2", 108897145, "A", "G", "EDAR", "p.Val370Ala"),
    "rs17822931": ("16", 48224287, "C", "T", "ABCC11", "p.Gly180Arg"),
    "rs4988235": ("2", 135851076, "G", "A", "MCM6/LCT", "-13910C>T"),
    "rs145946881": ("2", 135851176, "C", "G", "MCM6/LCT", "-14010G>C"),
    "rs41380347": ("2", 135851081, "A", "C", "MCM6/LCT", "-13915T>G"),
    "rs671": ("12", 111803962, "G", "A", "ALDH2", "p.Glu504Lys"),
    "rs1229984": ("4", 99318162, "T", "C", "ADH1B", "p.His48Arg"),
    "rs713598": ("7", 141973545, "C", "G", "TAS2R38", "p.Ala49Pro"),
    "rs6591536": ("11", 59443715, "G", "A", "OR5A1", "p.Asp183Asn"),
    "rs61729907": ("19", 9214576, "G", "A", "OR7D4", "p.Arg88Trp"),
    "rs5020278": ("19", 9214440, "G", "A", "OR7D4", "p.Thr133Met"),
    "rs1815739": ("11", 66560624, "C", "T", "ACTN3", "p.Arg577Ter"),
    "rs601338": ("19", 48703417, "G", "A", "FUT2", "p.Trp154Ter"),
    "rs1047781": ("19", 48703374, "A", "T", "FUT2", "p.Ile140Phe"),
    "rs333": ("3", 46373452, "TACAGTCAGTATCAATTCTGGAAGAATTTCCAG", "T", "CCR5", "32-bp deletion"),
}
MC1R_R = ["rs312262906", "rs1805006", "rs11547464", "rs1805007", "rs201326893", "rs1110400", "rs1805008", "rs1805009"]
# genes recurrently mutated in clonal haematopoiesis (Jaiswal 2014, Genovese 2014 and later series)
CH_GENES = {"DNMT3A", "TET2", "ASXL1", "JAK2", "TP53", "SF3B1", "SRSF2", "PPM1D", "CBL", "GNB1", "GNAS", "IDH1", "IDH2",
            "U2AF1", "KRAS", "NRAS", "MYD88", "BRCC3", "RUNX1", "ZRSR2", "STAG2", "EZH2", "BCOR", "BCORL1", "PHF6"}


def pileup(bam, ref, threads=1):
    """{rs: (reference reads, alternative reads)} at every site"""
    hdr = subprocess.run(["samtools", "view", "-H", bam], capture_output=True, text=True, check=True).stdout
    contigs = {f[3:] for line in hdr.splitlines() if line.startswith("@SQ") for f in line.split("\t") if f.startswith("SN:")}
    pre = "chr" if any(f"chr{v[0]}" in contigs for v in SITES.values()) else ""
    sites = {rs: v for rs, v in SITES.items() if pre + v[0] in contigs}
    if not sites:
        raise SystemExit("wes_traits: no chromosome of a trait site in the BAM header (chr1 or 1 naming expected)")
    with tempfile.TemporaryDirectory() as d:
        bed = os.path.join(d, "s.bed")
        with open(bed, "w") as f:
            for c, p, r, _a, _g, _h in sorted(sites.values(), key=lambda x: (x[0], x[1])):
                f.write(f"{pre}{c}\t{p - 1}\t{p + (1 if len(r) == 1 else 2)}\n")
        bcf = os.path.join(d, "p.bcf")
        mp = subprocess.Popen(["bcftools", "mpileup", "-f", ref, "-R", bed, "-a", "AD", "-q", "20", "-Q", "13", "-d",
                               "5000", "-m", "2", "-F", "0.05", "--threads", str(threads), "-Ou", bam],
                              stdout=subprocess.PIPE, stderr=subprocess.DEVNULL)
        nm = subprocess.run(["bcftools", "norm", "-f", ref, "-m", "-any", "-Ob", "-o", bcf], stdin=mp.stdout,
                            stderr=subprocess.DEVNULL)
        if mp.wait() != 0 or nm.returncode != 0:
            raise RuntimeError("bcftools mpileup failed: is the reference the one the reads were aligned to?")
        q = subprocess.run(["bcftools", "query", "-f", "%CHROM\t%POS\t%REF\t%ALT\t[%AD]\n", bcf], capture_output=True,
                           text=True, check=True).stdout
    refn, altn = {}, {}
    for line in q.splitlines():
        c, p, r, a, ad = line.split("\t")
        c, p, r = c.removeprefix("chr"), int(p), r.upper()
        ad = [0 if x == "." else int(x) for x in ad.split(",")]
        if len(r) == 1 and len(a) <= 3:  # substitution record ("<*>": no other base seen)
            refn[(c, p)] = max(refn.get((c, p), 0), ad[0])
        altn[(c, p, r, a)] = (ad[0], ad[1] if len(ad) > 1 else 0)
    out = {}
    for rs, (c, p, r, a, _g, _h) in SITES.items():
        hit = altn.get((c, p, r, a))
        out[rs] = hit if hit else (refn.get((c, p), 0), 0)
    if "rs333" in sites:
        out["rs333"] = deletion_reads(bam, ref, "rs333", pre)
    return out


def deletion_reads(bam, ref, rs, pre="", arm=12):
    """(reference reads, deletion reads) of a long deletion, by sequence: aligners clip the reads that carry it, so the
    pileup misses most. A read counts for the deletion when it holds the joined flanks, for the reference when it holds
    one of the two breakpoints unbroken (their mean, as the deletion has one junction and the reference two)."""
    c, p, r, _a, _g, _h = SITES[rs]
    fa = subprocess.run(["samtools", "faidx", ref, f"{pre}{c}:{p - 40}-{p + len(r) + 40}"], capture_output=True, text=True,
                        check=True).stdout.split("\n", 1)[1].replace("\n", "").upper()
    i, n = 41, len(r) - 1  # deleted bases: fa[i:i + n]
    joined = fa[i - arm:i] + fa[i + n:i + n + arm]
    left, right = fa[i - arm:i + arm], fa[i + n - arm:i + n + arm]
    q = subprocess.run(["samtools", "view", "-F", "3840", bam, f"{pre}{c}:{p - 200}-{p + len(r) + 200}"], capture_output=True,
                       text=True, check=True).stdout
    seqs = [line.split("\t")[9] for line in q.splitlines()]
    k = [sum(x in q_ for q_ in seqs) for x in (joined, left, right)]
    return round((k[1] + k[2]) / 2), k[0]


def genotypes(counts, min_depth=MIN_DEPTH):
    """{rs: alternative alleles (0, 1, 2) or None when too few reads}"""
    g = {}
    for rs, (r, a) in counts.items():
        n = r + a
        g[rs] = None if n < min_depth else 0 if a / n < HET[0] else 2 if a / n > HET[1] else 1
    return g


def rules(g):
    """the traits of a set of genotypes: [(trait, result, what it means, evidence, sites, source)]"""
    out = []

    def add(trait, sites, f, source):
        if all(g.get(s) is None for s in sites) or (trait not in PARTIAL and any(g.get(s) is None for s in sites)):
            out.append((trait, "not readable", "too few reads at the deciding site(s)", "", sites, source))
            return
        out.append((trait, *f(*[g.get(s) for s in sites]), sites, source))

    def eye(h):
        if h == 2:
            return "blue or other light (grey, green)", "in Europeans only about 1-3 % of people with this genotype have brown eyes", "high"
        if h == 1:
            return ("between brown and light (brown, hazel, green; blue possible)",
                    "one light and one dark version: this genotype predicts poorly", "low")
        return "brown", "about 80 % of Europeans with this genotype have brown eyes, and nearly everyone of other origins", "moderate"
    add("Eye colour", ["rs12913832"], eye, "Sturm 2008; Eiberg 2008")

    def red(*v):
        n, gap = sum(x or 0 for x in v), any(x is None for x in v)
        if n >= 2:
            return ("red hair possible", "two or more strong MC1R variants: most red-haired people have two, but most people with "
                    "two have blond or light-brown hair; fair skin that burns easily, so sun protection matters", "moderate")
        if n == 1:
            return ("red hair unlikely; carrier", "one strong MC1R variant: fair skin, freckles and sunburn are commoner; sun "
                    "protection matters; a child can have red hair if the other parent carries one too", "moderate")
        if gap:
            return "no strong variant found, some sites not read", "", "low"
        return "red hair very unlikely", "no strong MC1R variant", "high"
    add("Red hair and sun sensitivity", MC1R_R, red, "Morgan 2018 (UK Biobank)")

    def skin(a, b):
        light = (2 - a) + b
        if light == 4:
            return "light", "two copies of both main European light-skin variants; the shade within this range is not predicted", "moderate"
        return ("not predicted", f"{light} of 4 European light-skin versions; light skin in East Asia has other causes", "low")
    add("Skin colour", ["rs1426654", "rs16891982"], skin, "Lamason 2005; Graf 2005")
    add("Hair thickness", ["rs3827760"], lambda a: (
        ("thick, straight hair likelier", "carries the East Asian and Native American EDAR version", "moderate") if a else
        ("no thick-hair variant", "the usual version in Europe and Africa", "low")), "Fujimoto 2008")
    add("Earwax and body odour", ["rs17822931"], lambda a: (
        ("dry earwax, little underarm odour", "", "high") if a == 2 else
        ("wet earwax, usual underarm odour", "", "high")), "Yoshiura 2006")

    def milk(*v):
        if any(v):
            return "can digest milk sugar as an adult", "carries a lactase-persistence variant", "high"
        if v[0] is None:
            return "not readable", "too few reads at the main site", ""
        return ("milk sugar probably poorly digested as an adult", "no lactase-persistence variant found; many such people tolerate "
                "small amounts; rarer persistence variants are not tested", "moderate")
    add("Lactose", ["rs4988235", "rs145946881", "rs41380347"], milk, "Enattah 2002; Tishkoff 2007")

    def alcohol(al, ad):
        if al is None:
            return "not readable", "too few reads at the ALDH2 site", ""
        if al:
            return ("flushing and nausea after alcohol", "the inactive ALDH2 version lets acetaldehyde build up; people with it who "
                    "drink have a higher risk of oesophageal cancer", "high")
        if ad is not None and ad < 2:
            return "no ALDH2 flushing; faster alcohol breakdown", "the fast ADH1B version", "moderate"
        return "no ALDH2 flushing", "the usual versions of both enzymes", "high"
    add("Alcohol", ["rs671", "rs1229984"], alcohol, "Brooks 2009; Edenberg 2007")
    add("Bitter taste (PTC, PROP; cabbage family)", ["rs713598"], lambda a: (
        ("tastes it strongly", "two taster versions", "moderate") if a == 2 else
        ("tastes it", "one taster version", "moderate") if a == 1 else
        ("tastes it weakly or not at all", "two non-taster versions", "moderate")), "Kim 2003")
    add("Smell of violets (beta-ionone)", ["rs6591536"], lambda a: (
        ("barely smells it", "about 100 times less sensitive", "high") if a == 2 else
        ("smells it well", "", "high")), "Jaeger 2013")

    def andro(a, b):
        wm = min(a, b)
        return (("strong, often unpleasant", "two sensitive OR7D4 versions", "low") if max(a, b) == 0 else
                ("weak or not unpleasant", "two less sensitive OR7D4 versions", "low") if wm == 2 else
                ("in between", "", "low"))
    add("Smell of androstenone (boar taint in pork)", ["rs61729907", "rs5020278"], andro, "Keller 2007")
    add("Muscle protein alpha-actinin-3", ["rs1815739"], lambda a: (
        ("absent from fast muscle fibres", "common and harmless; the effect on sport is too small to advise anyone", "high") if a == 2 else
        ("present", "the effect on sport is too small to advise anyone", "high")), "North 1999")

    def secretor(w, i):
        if w == 2 or (w == 1 and i == 1) or i == 2:
            kind = "non-secretor" if w == 2 else "weak or non-secretor"
            return (kind, "no or few ABO antigens in saliva and gut; resistant to the commonest norovirus strains (not to all)", "high"
                    if w == 2 else "moderate")
        return "secretor", "ABO antigens in saliva and gut; the usual susceptibility to norovirus", "high"
    add("Secretor status", ["rs601338", "rs1047781"], secretor, "Kelly 1995; Lindesmith 2003")
    add("CCR5 (HIV entry)", ["rs333"], lambda a: (
        ("no working CCR5", "strongly but not fully protected against HIV infection; a severe course of West Nile fever is commoner", "high")
        if a == 2 else ("one working copy", "can be infected with HIV; a slower course on average", "high") if a == 1 else
        ("both copies working", "no CCR5 protection against HIV", "high")), "Samson 1996; Liu 1996")
    return out


PARTIAL = {"Red hair and sun sensitivity", "Lactose", "Alcohol"}  # read with some sites missing


def age(cnv=None, mosaic=None):
    """changes blood gathers with age; never an age in years"""
    r = {"age_in_years": None, "why": "an exome does not measure DNA methylation, which the age clocks read", "findings": []}
    if cnv and cnv.get("y_ratio") is not None:
        if "Y" in (cnv.get("sex_complement") or "") or 0.2 <= cnv["y_ratio"]:
            y = cnv["y_ratio"]
            r["y_ratio"] = y
            r["y_loss"] = y < Y_LOSS
            if r["y_loss"]:
                r["findings"].append(f"loss of chromosome Y in part of the blood cells (about {100 * (1 - y):.0f} %): found in "
                                     "about 2.5 % of men at 40 and 44 % at 70")
        else:
            r["y_loss"] = "not applicable"
    if mosaic is not None:
        r["ch_candidates"] = [m for m in mosaic if m["gene"] in CH_GENES and not m.get("flags")]
        for m in r["ch_candidates"]:
            r["findings"].append(f"mosaic {m['gene']} variant {m['chrom']}:{m['pos']} {m['ref']}>{m['alt']} in "
                                 f"{min(100, 200 * float(m['vaf'])):.0f} % of the blood cells (its effect is not checked here): variants in "
                                 "this gene's group are rare before 40 and found in about 10 % of people over 70")
    r["assessed"] = [x for x, ok in (("chromosome Y", isinstance(r.get("y_loss"), bool)), ("clonal haematopoiesis genes", mosaic is not None)) if ok]
    return r


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--bam", required=True)
    ap.add_argument("--reference", required=True)
    ap.add_argument("--json", required=True)
    ap.add_argument("--tsv", required=True)
    ap.add_argument("--cnv", help="wes_cnv summary (JSON): chromosome Y depth")
    ap.add_argument("--mosaic", help="wes_mosaic calls (TSV)")
    ap.add_argument("--sample", default="sample")
    ap.add_argument("--min-depth", type=int, default=MIN_DEPTH)
    ap.add_argument("--threads", type=int, default=2)
    ap.add_argument("--version", action="version", version=VERSION)
    a = ap.parse_args(argv)
    t0 = time.time()
    n = pileup(a.bam, a.reference, a.threads)
    g = genotypes(n, a.min_depth)
    cnv = json.load(open(a.cnv)) if a.cnv else None
    mos = list(csv.DictReader(open(a.mosaic), delimiter="\t")) if a.mosaic else None

    def gt(rs):
        _c, _p, r, x, gene, change = SITES[rs]
        r, x = ("ref", "del") if rs == "rs333" else (r, x)
        return {"rs": rs, "gene": gene, "change": change, "genotype": None if g[rs] is None else [f"{r}/{r}", f"{r}/{x}", f"{x}/{x}"][g[rs]],
                "reads": list(n[rs])}
    traits = [{"trait": t, "result": res, "meaning": m, "evidence": ev, "sites": [gt(s) for s in sites], "source": src}
              for t, res, m, ev, sites, src in rules(g)]
    out = {"version": VERSION, "sample": a.sample, "sites": len(SITES), "sites_read": sum(v is not None for v in g.values()),
           "traits": traits, "age": age(cnv, mos), "seconds": round(time.time() - t0, 1)}
    with open(a.json, "w") as f:
        json.dump(out, f, indent=1)
    with open(a.tsv, "w") as f:
        f.write("trait\tresult\tmeaning\tevidence\tgenotypes\tsource\n")
        for t in traits:
            gs = "; ".join(f"{s['gene']} {s['rs']} {s['genotype'] or 'not read'} ({s['reads'][0]}+{s['reads'][1]})" for s in t["sites"])
            f.write("\t".join((t["trait"], t["result"], t["meaning"], t["evidence"], gs, t["source"])) + "\n")
    print(f"{out['sites_read']}/{len(SITES)} sites read, {out['seconds']} s", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
