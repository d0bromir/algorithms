#!/usr/bin/env python3
"""Human-readable clinical interpretation report for one germline exome.

Input is the annotated VCF of the "WES tertiary analysis from VCF" workflow (SnpEff ANN/LOF/NMD,
ClinVar CLNSIG/CLNREVSTAT/CLNDN/..., gnomAD v4.1 frequencies INFO/gnomAD_AF, _FAF95, _grpmax_AF, _nhomalt, ...),
plus optional knowledge
bases and QC outputs. Every statement in the report is derived by explicit, versioned rules from those
inputs; nothing is inferred by a statistical or language model. The report is decision support for a
qualified reviewer (clinical geneticist / laboratory scientist), not a diagnosis.

Sections: sample QC and sex check; diagnostic findings (ClinVar P/LP with inheritance-consistent
genotype, compound heterozygotes phased from the reads where possible); candidate variants not classified in
ClinVar (rare predicted loss-of-function, rare missense at pathogenic ClinVar residues, with high AlphaMissense
scores or in phenotype-matched genes, predicted splice-altering) with automated ACMG/AMP evidence codes and the
diseases that best explain the patient's phenotype; ACMG SF v3.3 secondary findings; carrier status;
pharmacogenomics (CPIC genes, single-nucleotide star alleles, PharmCAT); risk alleles and other ClinVar
associations; runs of homozygosity; coverage of clinically relevant genes; limits. Gene cells carry GenCC,
ClinGen dosage sensitivity and HPO disease features (onset, course, inheritance). Given the findings TSV of an
earlier report of the sample, a section lists what is new, changed or no longer reported since.

Optional knowledge (0.11): MANE transcripts (RefSeq and genomic HGVS names), ClinGen/G2P/Orphanet disease context with
genotype fit, ClinGen expert-panel rules and classifications, REVEL, MaveDB functional assays, Collins dosage and
gnomAD exome CNV frequencies for CNVs, UniProt features, mitochondrial calls and mtDNA haplogroup (wes_mito),
Y haplogroup (wes_yhaplo), HLA types (wes_hla), KIR genes (wes_kir), blood groups (wes_bloodgroup), genetic ancestry
group (wes_ancestry), and input
provenance.

Standard library only (Python >= 3.8).
"""
import argparse
import bisect
import collections
import csv
import datetime
import gzip
import hashlib
import html
import json
import math
import os
import re
import statistics
import textwrap
import subprocess
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import codon  # noqa: E402  (variants read together: same codon, frame-restoring indels)
import utr  # noqa: E402  (upstream ATGs in 5'UTRs)
import effect  # noqa: E402  (what an SNV without a SnpEff annotation does: mosaic calls)
import splice_ps1  # noqa: E402  (PS1 for splicing)
import truncation  # noqa: E402  (truncations that escape NMD)
import knowledge  # noqa: E402
import unread  # noqa: E402
import inframe  # noqa: E402  (PM4 strength of in-frame changes)
import conditions  # noqa: E402  (which of ClinVar's condition names a variant is reported with)

VERSION = "0.67.0"

# --------------------------------------------------------------------------------------------- rules
# ACMG secondary findings v3.3 (ACMG policy statement, Genet Med 2025;27:101454): the 81 genes of v3.2 (Miller et al.,
# Genet Med 2023;25:100866) plus ABCD1, CYP27A1 and PLN. Value: reporting rule.
#   "het" = one P/LP variant is reportable; "biallelic" = two P/LP alleles (hom or two het);
#   "xl" = hemizygous or homozygous, or two heterozygous P/LP variants (ABCD1; a single heterozygous variant in a
#   female is not reported); "hfe" = HFE p.Cys282Tyr homozygotes only; "ttn" = truncating variants only (TTN).
ACMG_SF = {g: "het" for g in (
    "APC RET BRCA1 BRCA2 PALB2 SDHD SDHAF2 SDHC SDHB MAX TMEM127 BMPR1A SMAD4 TP53 MLH1 MSH2 MSH6 PMS2 "
    "MEN1 NF2 STK11 PTEN RB1 TSC1 TSC2 VHL WT1 FBN1 TGFBR1 TGFBR2 SMAD3 ACTA2 MYH11 PKP2 DSP DSC2 TMEM43 "
    "DSG2 RYR2 CASQ2 TRDN CALM1 CALM2 CALM3 TNNT2 LMNA FLNC BAG3 DES RBM20 TNNC1 KCNQ1 KCNH2 SCN5A MYBPC3 "
    "MYH7 TNNI3 TPM1 MYL3 ACTC1 PRKAG2 MYL2 GLA COL3A1 LDLR APOB PCSK9 OTC RYR1 CACNA1S HNF1A TTR "
    "ACVRL1 ENG PLN").split()}
ACMG_SF.update({"MUTYH": "biallelic", "ATP7B": "biallelic", "BTD": "biallelic", "GAA": "biallelic",
                "RPE65": "biallelic", "CYP27A1": "biallelic", "ABCD1": "xl", "HFE": "hfe", "TTN": "ttn"})
ACMG_SF_VERSION = "ACMG SF v3.3"
ACMG_SF_CATEGORY = {}
for _cat, _genes in (
        ("Cancer predisposition", "APC RET BRCA1 BRCA2 PALB2 SDHD SDHAF2 SDHC SDHB MAX TMEM127 BMPR1A SMAD4 TP53 "
                                  "MLH1 MSH2 MSH6 PMS2 MEN1 MUTYH NF2 STK11 PTEN RB1 TSC1 TSC2 VHL WT1"),
        ("Cardiovascular", "FBN1 TGFBR1 TGFBR2 SMAD3 ACTA2 MYH11 PKP2 DSP DSC2 TMEM43 DSG2 RYR2 CASQ2 TRDN CALM1 "
                           "CALM2 CALM3 TNNT2 LMNA FLNC TTN BAG3 DES RBM20 TNNC1 KCNQ1 KCNH2 SCN5A MYBPC3 MYH7 "
                           "TNNI3 TPM1 MYL3 ACTC1 PRKAG2 MYL2 GLA COL3A1 LDLR APOB PCSK9 TTR PLN"),
        ("Inborn errors of metabolism", "OTC GAA BTD CYP27A1 ABCD1"),
        ("Miscellaneous", "ACVRL1 ENG ATP7B HFE RPE65 RYR1 CACNA1S HNF1A")):
    for _g in _genes.split():
        ACMG_SF_CATEGORY[_g] = _cat
assert len(ACMG_SF) == 84, len(ACMG_SF)

LOF_EFFECTS = ("stop_gained", "frameshift_variant", "splice_acceptor_variant", "splice_donor_variant",
               "start_lost", "exon_loss_variant", "transcript_ablation")
MISSENSE_EFFECTS = ("missense_variant", "inframe_insertion", "inframe_deletion", "disruptive_inframe_insertion",
                    "disruptive_inframe_deletion", "stop_lost")
REVIEW_STARS = {
    "practice_guideline": 4, "reviewed_by_expert_panel": 3,
    "criteria_provided,_multiple_submitters,_no_conflicts": 2, "criteria_provided,_multiple_submitters": 2,
    "criteria_provided,_conflicting_classifications": 1, "criteria_provided,_conflicting_interpretations": 1,
    "criteria_provided,_single_submitter": 1,
}
GENCC_VALID = ("Definitive", "Strong", "Moderate", "Supportive")
GENCC_RANK = {"Definitive": 4, "Strong": 3, "Moderate": 2, "Supportive": 1}

# Pharmacogenomic positions (GRCh38; forward-strand alleles, checked against ClinVar and the reference).
# allele: (gene, star/name, rsID, chrom, pos, ref, alt, function)
PGX_ALLELES = [
    ("CYP2C19", "*2", "rs4244285", "10", 94781859, "G", "A", "no function"),
    ("CYP2C19", "*3", "rs4986893", "10", 94780653, "G", "A", "no function"),
    ("CYP2C19", "*17", "rs12248560", "10", 94761900, "C", "T", "increased function"),
    ("CYP2C9", "*2", "rs1799853", "10", 94942290, "C", "T", "decreased function"),
    ("CYP2C9", "*3", "rs1057910", "10", 94981296, "A", "C", "no function"),
    ("VKORC1", "c.-1639G>A", "rs9923231", "16", 31096368, "C", "T", "increased warfarin sensitivity"),
    ("CYP4F2", "*3", "rs2108622", "19", 15879621, "C", "T", "decreased function"),
    ("SLCO1B1", "c.521T>C", "rs4149056", "12", 21178615, "T", "C", "decreased function"),
    ("DPYD", "*2A (c.1905+1G>A)", "rs3918290", "1", 97450058, "C", "T", "no function"),
    ("DPYD", "*13 (c.1679T>G)", "rs55886062", "1", 97515787, "A", "C", "no function"),
    ("DPYD", "c.2846A>T", "rs67376798", "1", 97082391, "T", "A", "decreased function"),
    ("DPYD", "HapB3 (c.1236G>A)", "rs56038477", "1", 97573863, "C", "T", "decreased function"),
    ("TPMT", "*2 (c.238G>C)", "rs1800462", "6", 18143724, "C", "G", "no function"),
    ("TPMT", "*3B (c.460G>A)", "rs1800460", "6", 18138997, "C", "T", "no function"),
    ("TPMT", "*3C (c.719A>G)", "rs1142345", "6", 18130687, "T", "C", "no function"),
    ("NUDT15", "*3 (c.415C>T)", "rs116855232", "13", 48045719, "C", "T", "no function"),
    ("CYP3A5", "*3", "rs776746", "7", 99672916, "T", "C", "no function"),
    ("CYP2B6", "c.516G>T (*6/*9)", "rs3745274", "19", 41006936, "G", "T", "decreased function"),
    ("UGT1A1", "*6 (c.211G>A)", "rs4148323", "2", 233760498, "G", "A", "decreased function"),
    ("UGT1A1", "*80 (c.-364C>T, *28 proxy)", "rs887829", "2", 233759924, "C", "T", "decreased function"),
]
RISK_ALLELES = [
    ("F5", "Factor V Leiden (p.Arg534Gln)", "rs6025", "1", 169549811, "C", "T",
     "Venous thromboembolism risk (about 3-8 fold heterozygous, much higher homozygous); relevant for "
     "oestrogen-containing contraception, pregnancy, surgery."),
    ("F2", "Prothrombin c.*97G>A (G20210A)", "rs1799963", "11", 46739505, "G", "A",
     "Venous thromboembolism risk (about 2-3 fold heterozygous)."),
    ("HFE", "p.Cys282Tyr", "rs1800562", "6", 26092913, "G", "A",
     "Hereditary haemochromatosis: homozygotes are at risk of iron overload (incomplete penetrance); "
     "heterozygotes are carriers."),
    ("HFE", "p.His63Asp", "rs1799945", "6", 26090951, "C", "G",
     "Low-penetrance haemochromatosis allele; clinically relevant mainly as compound heterozygote with p.Cys282Tyr."),
    ("APOE", "rs429358 (APOE e4 tag)", "rs429358", "19", 44908684, "T", "C", None),
    ("APOE", "rs7412 (APOE e2 tag)", "rs7412", "19", 44908822, "C", "T", None),
]
PGX_DRUGS = {
    "CYP2C19": "clopidogrel, voriconazole, PPIs (omeprazole, pantoprazole...), SSRIs (citalopram, escitalopram, "
               "sertraline), tricyclic antidepressants",
    "CYP2C9": "warfarin (with VKORC1/CYP4F2), phenytoin/fosphenytoin, NSAIDs (celecoxib, ibuprofen, meloxicam...), "
              "siponimod",
    "VKORC1": "warfarin",
    "CYP4F2": "warfarin",
    "SLCO1B1": "statins (simvastatin, atorvastatin, rosuvastatin...)",
    "DPYD": "fluoropyrimidines (5-fluorouracil, capecitabine, tegafur)",
    "TPMT": "thiopurines (azathioprine, mercaptopurine, thioguanine)",
    "NUDT15": "thiopurines (azathioprine, mercaptopurine, thioguanine)",
    "CYP3A5": "tacrolimus",
    "CYP2B6": "efavirenz",
    "UGT1A1": "atazanavir, irinotecan",
}
NOT_ASSESSED_PGX = ("CYP2D6 (gene conversions/duplications with CYP2D7; codeine, tramadol, tamoxifen, "
                    "ondansetron...), HLA-A/HLA-B alleles (abacavir, carbamazepine, allopurinol...), "
                    "MT-RNR1 (aminoglycosides; mitochondrial genome), UGT1A1*28 TA-repeat (only the *80 proxy), "
                    "G6PD haplotypes beyond single ClinVar variants, IFNL3, NAT2")

PAR_GRCH38 = [(10001, 2781479), (155701383, 156030895)]

# Hypervariable genes, and clinically relevant genes with highly similar paralogs or pseudogenes where short-read
# alignment is unreliable (GIAB CMRG / "dark" medically relevant genes; Wagner et al. 2022, Ebbert et al. 2019).
POLYMORPHIC_GENES = {"MUC4", "MUC16", "MUC3A", "MUC5B", "MUC6", "MUC12", "MUC19", "MUC17", "OR4F5"}
PARALOG_GENES = {"PRSS1", "PRSS2", "PMS2", "SMN1", "SMN2", "CYP21A2", "TNXB", "GBA1", "GBA", "NEB", "STRC", "OTOA",
                 "HBA1", "HBA2", "IKBKG", "CHEK2", "PKD1", "NCF1", "CFC1", "SBDS", "HYDIN", "VWF", "TTN-AS1",
                 "CYP2D6", "CYP2A6", "RHD", "RHCE", "C4A", "C4B", "NPHP1", "FCGR2A", "FCGR3A", "FCGR3B", "LPA",
                 "KCNJ18", "MAP2K3", "OPN1LW", "OPN1MW", "CORO1A", "SPATA31A3", "ACTG1P",
                 "FANCD2"}  # FANCD2: pseudogene FANCD2P2; c.1278+1G>T called in 4 of 6 GIAB parents, false in GIAB truth


# ----------------------------------------------------------------------------------------- helpers
def opener(path):
    with open(path, "rb") as f:
        magic = f.read(2)
    if magic == b"\x1f\x8b":
        return gzip.open(path, "rt", errors="replace")
    return open(path, "rt", errors="replace")


def esc(x):
    return html.escape("" if x is None else str(x))


def norm_chrom(c):
    c = c[3:] if c.lower().startswith("chr") else c
    return "MT" if c == "M" else c


def fnum(x):
    try:
        v = float(x)
        return None if math.isnan(v) else v
    except (TypeError, ValueError):
        return None


def fmt_af(af):
    if af is None:
        return "absent"
    if af == 0:
        return "0"
    return f"{af:.2g}" if af < 0.001 else f"{af:.4f}".rstrip("0")


def freq(v):
    """Population frequency used by the frequency rules: the higher of the overall gnomAD AF and the highest
    filtering allele frequency of a genetic ancestry group (FAF95; Whiffin et al. 2017, the statistic of the ClinGen
    BA1/BS1 recommendations). FAF excludes bottlenecked groups (Ashkenazi, Finnish, Amish, remaining), so the overall
    AF still catches founder variants. None if the variant is absent from gnomAD (or no frequency file was given)."""
    xs = [x for x in (v.af, v.faf) if x is not None]
    return max(xs) if xs else None


def gnomad_caveats(v):
    out = []
    if v.gfilter and v.gfilter not in ("PASS", "."):
        out.append(f"gnomAD site filtered ({v.gfilter})")
    if v.gdisc is not None and v.gdisc < 1e-4:
        out.append("gnomAD exome/genome frequencies discordant")
    return out


def freq_cell(v):
    """HTML: overall AF, then grpmax AF, FAF95 and homozygote count where the v4.1 fields are present."""
    overall = v.af
    s = esc(fmt_af(overall))
    if v.cov is not None and freq(v) is None:
        s += (f"<br><span class='small'>gnomAD exomes here: mean {v.cov[0]}x, {v.cov[1]:.0%} at &ge; 20x"
              + ("; absence uninformative, no PM2" if pm2_uninformative(v) else "") + "</span>")
    det = []
    if v.grpmax_af is not None and v.grpmax:
        det.append(f"max {esc(v.grpmax)} {fmt_af(v.grpmax_af)}")
    if v.faf is not None:
        det.append(f"FAF95 {fmt_af(v.faf)}" + (f" ({esc(v.faf_grp)})" if v.faf_grp else ""))
    if overall is not None and v.an:
        det.append(f"AC {round(overall * v.an):,}/{int(v.an):,}")
    if v.nhomalt:
        det.append(f"{int(v.nhomalt)} hom")
    if det:
        s += "<br><span class='small'>" + " &middot; ".join(det) + "</span>"
    return s


class Variant:
    __slots__ = ("chrom", "pos", "ref", "alt", "qual", "filter", "info", "gt", "dp", "ad", "anns", "lof",
                 "zyg", "gene", "effect", "impact", "hgvs_c", "hgvs_p", "feature", "af", "clnsig", "revstat",
                 "clndn", "stars", "rs", "ab", "flags",
                 "an", "nhomalt", "grpmax", "grpmax_af", "faf", "faf_grp", "gfilter", "gdisc", "artefact",
                 "am", "sai", "sai_gene", "repeat", "mane", "refseq", "hgvs_g", "revel", "cadd", "cov", "pext", "joint", "joint_rank", "utr", "skip", "ps1_splice",
                 "trunc")

    def __init__(self):
        self.repeat = None  # repeat context of an in-frame change (repeat_flag), set when the reference is given
        self.mane, self.refseq, self.hgvs_g = "", "", ""
        self.revel = None
        self.cadd = None
        self.cov, self.pext = None, {}
        self.joint = ""  # what the variant means together with a neighbour on the same chromosome copy (read_together)
        self.trunc = None  # (transcript, P/LP truncations further along, B/LB ones before): truncation.py
        self.ps1_splice = None  # (code, comparison row, motif gene): PS1 for splicing (splice_ps1.py)
        self.skip = None  # (kind, share of the protein lost): exon skip of a canonical splice site (splice_skips)
        self.utr = None  # (transcript, utr.annotate result) for a 5'UTR variant of a MANE transcript (upstream_atgs)
        self.joint_rank = 0  # the missense evidence rank it had alone, before the combined change replaced it

    def key(self):
        return f"{self.chrom}:{self.pos}:{self.ref}>{self.alt}"

    def hgvs(self):
        p = self.hgvs_p if self.hgvs_p else ""
        return f"{self.feature}:{self.hgvs_c}" + (f" ({p})" if p else "")


def parse_info(s):
    out = {}
    if s == ".":
        return out
    for kv in s.split(";"):
        if "=" in kv:
            k, v = kv.split("=", 1)
            out[k] = v
        else:
            out[kv] = True
    return out


# INFO fields that a workflow step takes from a database, by step. `bcftools annotate` gives them to only one of the records
# that hold the same allele.
DATABASE_FIELDS = (re.compile(r"gnomAD_"), re.compile(r"CLN|(ALLELEID|RS)$"), re.compile(r"(AM_score|REVEL|CADD)$"), re.compile(r"SpliceAI$"))


def records_by_position(rows, sample_column):
    """(columns, INFO) of every record, one position at a time. The records of one position come in a fixed order, whatever
    their order in the file, and an allele that is listed more than once has the database fields in each of its records."""
    def finish(group):
        if len(group) == 1:
            return [(group[0], parse_info(group[0][7]))]
        # 1/0 before 0/1, as the normalisation writes the two halves of a split genotype
        group.sort(key=lambda t: (t[3], t[4], [-ord(c) for c in t[sample_column][:3]], -(fnum(t[5]) or 0), t[7], t[sample_column]))
        out, same = [(t, parse_info(t[7])) for t in group], {}
        for t, info in out:
            real = [a for a in t[4].split(",") if a != "*"]
            if len(real) == 1:
                same.setdefault((t[3], real[0]), []).append(info)
        for infos in same.values():
            for fields in DATABASE_FIELDS if len(infos) > 1 else ():
                have = [{k: x for k, x in i.items() if fields.match(k)} for i in infos]
                full = next((h for h in have if h), None)
                for i, h in zip(infos, have):
                    if full and not h:
                        i.update(full)
        return out

    group = []
    for t in rows:
        if group and t[:2] != group[0][:2]:
            yield from finish(group)
            group = []
        group.append(t)
    if group:
        yield from finish(group)


def parse_vcf(path, sample_index=0):
    """Variant objects (one per ALT allele; the workflow already split multi-allelics), sample name,
    contig lengths and the chromosome prefix used by the file ("chr" or "")."""
    sample = None
    contigs = {}
    variants = []
    prefix = None

    def rows(f):
        nonlocal sample, prefix
        for line in f:
            if line.startswith("##contig="):
                m = re.search(r"ID=([^,>]+).*?length=(\d+)", line)
                if m:
                    contigs[norm_chrom(m.group(1))] = int(m.group(2))
                    if prefix is None:
                        prefix = "chr" if m.group(1).lower().startswith("chr") else ""
                continue
            if line.startswith("##"):
                continue
            if line.startswith("#CHROM"):
                cols = line.rstrip("\n").split("\t")
                sample = cols[9 + sample_index] if len(cols) > 9 + sample_index else "sample"
                continue
            t = line.rstrip("\n").split("\t")
            if len(t) < 10:
                continue
            if prefix is None:
                prefix = "chr" if t[0].lower().startswith("chr") else ""
            yield t

    with opener(path) as f:
        for t, info in records_by_position(rows(f), 9 + sample_index):
            fmt = t[8].split(":")
            vals = t[9 + sample_index].split(":")
            sd = dict(zip(fmt, vals))
            gt = sd.get("GT", "./.")
            alleles = [a for a in re.split(r"[/|]", gt)]
            if all(a in (".", "0") for a in alleles):
                continue  # reference or no-call
            for ai, alt in enumerate(t[4].split(","), start=1):
                if alt in ("*", ".", "<*>", "<NON_REF>"):
                    continue
                n_alt = sum(1 for a in alleles if a == str(ai))
                if n_alt == 0:
                    continue
                v = Variant()
                v.chrom, v.pos, v.ref, v.alt = norm_chrom(t[0]), int(t[1]), t[3], alt
                v.qual = fnum(t[5])
                v.filter = t[6]
                v.info = info
                v.gt = gt
                v.zyg = "hom" if n_alt >= 2 or (len(alleles) == 1) else "het"
                v.dp = int(sd["DP"]) if sd.get("DP", ".").isdigit() else None
                ad = [int(x) if x.isdigit() else 0 for x in sd.get("AD", ".").split(",")] if sd.get("AD", ".") != "." else []
                v.ad = ad
                tot = sum(ad)
                v.ab = (ad[ai] / tot) if ad and len(ad) > ai and tot > 0 else None
                anns = []
                for a in info.get("ANN", "").split(","):
                    p = a.split("|")
                    if len(p) >= 11 and p[0] == alt:
                        anns.append(p)
                if not anns:
                    anns = [a.split("|") for a in info.get("ANN", "").split(",") if len(a.split("|")) >= 11]
                v.anns = anns
                first = anns[0] if anns else [""] * 16
                v.effect, v.impact, v.gene, v.feature = first[1], first[2], first[3], first[6]
                v.hgvs_c, v.hgvs_p = first[9], first[10]
                v.lof = info.get("LOF")
                gn = {k: str(x).split(",")[0] for k, x in info.items() if k.startswith("gnomAD_")}
                v.af = fnum(gn.get("gnomAD_AF"))
                v.an = fnum(gn.get("gnomAD_AN"))
                v.nhomalt = fnum(gn.get("gnomAD_nhomalt"))
                v.grpmax, v.grpmax_af = gn.get("gnomAD_grpmax"), fnum(gn.get("gnomAD_grpmax_AF"))
                v.faf, v.faf_grp = fnum(gn.get("gnomAD_FAF95")), gn.get("gnomAD_FAF95_grp")
                v.gfilter, v.gdisc = gn.get("gnomAD_filter"), fnum(gn.get("gnomAD_discordance_p"))
                v.am = fnum(str(info["AM_score"]).split(",")[0]) if info.get("AM_score") not in (None, True) else None
                v.revel = fnum(str(info["REVEL"]).split(",")[0]) if info.get("REVEL") not in (None, True) else None
                v.cadd = fnum(str(info["CADD"]).split(",")[0]) if info.get("CADD") not in (None, True) else None
                v.sai, v.sai_gene = spliceai_max(info.get("SpliceAI"), alt)
                v.clnsig = str(info.get("CLNSIG", "")) if info.get("CLNSIG") not in (None, True, ".") else ""
                v.revstat = str(info.get("CLNREVSTAT", "")) if info.get("CLNREVSTAT") not in (None, True) else ""
                v.clndn = str(info.get("CLNDN", "")).replace("_", " ") if info.get("CLNDN") not in (None, True) else ""
                v.stars = REVIEW_STARS.get(v.revstat.split("|")[0], 0) if v.revstat else None
                rs = info.get("RS")
                v.rs = f"rs{rs}" if rs not in (None, True, ".") and not str(rs).startswith("rs") else rs
                v.flags = []
                variants.append(v)
    return sample, contigs, merge_split_homozygotes(variants), prefix or ""


def merge_split_homozygotes(variants):
    """One allele listed twice, once per chromosome copy (1/0 and 0/1), is homozygous: a site called with two longer alleles
    that both contain the change is split this way by the normalisation."""
    by, out = {}, []
    for v in variants:
        k = v.key()
        w = by.get(k)
        sides = [re.split(r"[/|]", x.gt) for x in (w, v)] if w is not None else []
        if sides and all(len(x) == 2 for x in sides) and {tuple(a == "1" for a in x) for x in sides} == {(True, False), (False, True)}:
            w.zyg, w.gt = "hom", "1/1"
            if w.ab is not None and v.ab is not None:
                w.ab = min(1.0, w.ab + v.ab)
            continue
        by.setdefault(k, v)
        out.append(v)
    return out


def spliceai_max(field, alt):
    """Highest SpliceAI delta score (DS_AG/AL/DG/DL) for this ALT over all its genes, and that gene."""
    best, gene = None, None
    if field in (None, True, "."):
        return best, gene
    for entry in str(field).split(","):
        p = entry.split("|")
        if len(p) < 6 or p[0] != alt:
            continue
        ds = [fnum(x) for x in p[2:6]]
        ds = [x for x in ds if x is not None]
        if ds and (best is None or max(ds) > best):
            best, gene = max(ds), p[1]
    return best, gene


# ClinGen-calibrated strengths (Bergquist et al., Genet Med 2025, Table 1) for AlphaMissense; the (+3)/(-3) points
# intervals are reported at Moderate, as the 2015 combining rules have no level between Moderate and Strong.
AM_PP3 = ((0.990, "PP3_Strong"), (0.906, "PP3_Moderate"), (0.792, "PP3_Supporting"))
AM_BP4 = ((0.099, "BP4_Moderate"), (0.169, "BP4_Supporting"))
CODE_RANK = {"PP3_Supporting": 1, "PP3_Moderate": 2, "PP3_Strong": 3}
# REVEL (Pejaver et al., AJHG 2022, Table 2; ClinGen SVI). BP4 Very strong (<= 0.003) is reported as Strong: the
# SVI caps computational evidence at Strong.
REVEL_PP3 = ((0.932, "PP3_Strong"), (0.773, "PP3_Moderate"), (0.644, "PP3_Supporting"))
REVEL_BP4 = ((0.016, "BP4_Strong"), (0.183, "BP4_Moderate"), (0.290, "BP4_Supporting"))
BP4_RANK = {"BP4_Supporting": 1, "BP4_Moderate": 2, "BP4_Strong": 3}
# CADD PHRED (Pejaver et al., AJHG 2022, Table 2): no PP3 Strong level; BP4 Strong <= 0.15.
CADD_PP3 = ((28.1, "PP3_Moderate"), (25.3, "PP3_Supporting"))
CADD_BP4 = ((0.15, "BP4_Strong"), (17.3, "BP4_Moderate"), (22.7, "BP4_Supporting"))
# How the calibrated missense predictors are combined (one predictor per variant, ClinGen SVI):
#   "alphamissense": AlphaMissense only (report <= 0.10); "revel": REVEL, AlphaMissense where REVEL has no score;
#   "concordant": both must point the same way and the weaker strength is used (one score alone counts as itself);
#   "revel_cadd": as "revel", and CADD where neither REVEL nor AlphaMissense has a score; "cadd": CADD only.
MISSENSE_POLICY = "revel_cadd"  # chosen on the tuning half (README section 7)


def am_code(score):
    if score is None:
        return None
    s = round(score, 3)
    for t, c in AM_PP3:
        if s >= t:
            return c
    for t, c in AM_BP4:
        if s <= t:
            return c
    return None


def revel_code(score):
    if score is None:
        return None
    s = round(score, 3)
    for t, c in REVEL_PP3:
        if s >= t:
            return c
    for t, c in REVEL_BP4:
        if s <= t:
            return c
    return None


def cadd_code(score):
    if score is None:
        return None
    s = round(score, 2)
    for t, c in CADD_PP3:
        if s >= t:
            return c
    for t, c in CADD_BP4:
        if s <= t:
            return c
    return None


def missense_code(v, policy=None, gene=None):
    """The missense PP3/BP4 code from AlphaMissense, REVEL and CADD under MISSENSE_POLICY."""
    policy = policy or MISSENSE_POLICY
    # CADD's calibration covers missense SNVs only; it also scores indels and stop-lost changes, which the report's
    # missense effects include (AlphaMissense and REVEL score missense SNVs only)
    a = (ann_for_gene(v, gene) if gene else (v.anns[0] if getattr(v, "anns", None) else None))
    snv = (len(getattr(v, "ref", "") or "") == 1 and len(getattr(v, "alt", "") or "") == 1
           and (a is None or "missense_variant" in a[1]))
    if policy == "cadd":
        return cadd_code(getattr(v, "cadd", None)) if snv else None
    if policy == "revel_cadd" and getattr(v, "revel", None) is None and v.am is None:
        return cadd_code(getattr(v, "cadd", None)) if snv else None
    if policy == "revel_cadd":
        policy = "revel"
    am, rv = am_code(v.am), revel_code(getattr(v, "revel", None))
    if policy == "alphamissense" or getattr(v, "revel", None) is None:
        return am
    if policy == "revel" or v.am is None:
        return rv
    if not am or not rv or am[:3] != rv[:3]:
        return None  # one is neutral or they disagree
    rank = CODE_RANK if am.startswith("PP3") else BP4_RANK
    return min(am, rv, key=rank.get)


def is_canonical_splice(v, gene):
    a = ann_for_gene(v, gene) if gene else (v.anns[0] if v.anns else None)
    return bool(a) and ("splice_acceptor_variant" in a[1] or "splice_donor_variant" in a[1])


# Kinds of variants ("synonymous", "intronic") that get BP7 on top of BP4 (ROADMAP item 43; Walker et al. 2023). None:
# on held-out ClinVar it called 13 % of the pathogenic silent and 3.7 % of the pathogenic intronic variants benign.
# A silent variant keeps BP7 alone and an intronic one BP4 alone (1 point)
BP7_PAIR = set()
INTRON_OFFSET = re.compile(r"^[cn]\.[-*]?\d+([+-])(\d+)[ACGT]>[ACGT]$")
CONSERVATION = re.compile(r"conserv|phylop|phastcons", re.I)
NO_CONSERVATION = re.compile(r"no conservation|conservation[^.;]{0,60}\bnot\b", re.I)
VCEP_TEXT_LENGTH = 400  # data/build_vcep.py keeps this much of a panel's text: a longer one may ask for more


def pm5_truncating_only(text):
    """Does a panel give PM5_Strong only to truncating variants (SCID, BRCA1/2), not to missense ones?"""
    strong = next((x for x in text.split(" | ") if x.startswith("Strong:")), "").lower()
    return bool(re.search(r"nonsense|termination|truncating", strong)) and "missense" not in strong


def asks_conservation(text):
    """A panel's BP7 text asks for a nucleotide that is not conserved, or is cut off before one could tell."""
    return not NO_CONSERVATION.search(text) and (bool(CONSERVATION.search(text)) or len(text) >= VCEP_TEXT_LENGTH)


def bp7_kind(a):
    """'synonymous' (outside the exon's splice-region bases) or 'intronic' (at or beyond +7/-21) where BP7 applies to
    annotation a if BP4 does, else None."""
    if "synonymous_variant" in a[1]:
        return None if "splice_region_variant" in a[1] else "synonymous"
    m = INTRON_OFFSET.match(a[9]) if "intron_variant" in a[1] else None
    return "intronic" if m and int(m.group(2)) >= (7 if m.group(1) == "+" else 21) else None


def bp7_needs_conservation(gene):
    """The gene's expert panel asks for a nucleotide that is not conserved, which the report cannot check."""
    return any(sp.get("bp7_conservation") for sp in VCEP.get(gene, ()))


def predictor_codes(v, gene):
    """PP3/BP4 from one calibrated missense predictor (AlphaMissense) and SpliceAI (Walker et al. 2023: max delta
    >= 0.2 PP3, <= 0.1 BP4, Supporting, outside the canonical +/-1,2 positions). The two PP3s are never summed: the
    stronger one is used. BP4 for a missense variant needs SpliceAI <= 0.1 (or no splice score)."""
    am = missense_code(v, gene=gene) if is_missense(v, gene) else None
    sp = None
    if v.sai is not None and not is_canonical_splice(v, gene):
        sp = "PP3_Supporting" if v.sai >= 0.2 else ("BP4_Supporting" if v.sai <= 0.1 else None)
    pp3 = [c for c in (am, sp) if c and c.startswith("PP3")]
    if pp3:
        return [max(pp3, key=CODE_RANK.get)]
    if am and am.startswith("BP4") and (v.sai is None or v.sai <= 0.1):
        return [am]
    if sp and not is_missense(v, gene) and not is_lof(v, gene):
        return [sp]  # BP4 from SpliceAI alone for a variant whose only predicted effect would be on splicing
    return []


def splice_candidate(v, gene, phenotype_match):
    """Predicted splice-altering outside the canonical sites: SpliceAI >= 0.5 (the developers' recommended cut-off),
    or >= 0.2 (the ClinGen PP3 cut-off) in a gene matching the patient's phenotype."""
    if v.sai is None or is_lof(v, gene) or (v.sai_gene and v.sai_gene != gene):
        return False
    return v.sai >= (0.2 if phenotype_match else 0.5)


def predictor_text(v):
    parts = []
    if v.am is not None:
        parts.append(f"AlphaMissense {v.am:.3f}")
    if getattr(v, "revel", None) is not None:
        parts.append(f"REVEL {v.revel:.3f}")
    if getattr(v, "cadd", None) is not None:
        parts.append(f"CADD {v.cadd:.1f}")
    if v.sai is not None:
        parts.append(f"SpliceAI {v.sai:.2f}")
    return ", ".join(parts)


def genes_of(v):
    """All genes the variant is annotated in (SnpEff), first = most severe."""
    seen = []
    for a in v.anns:
        if a[3] and a[3] not in seen:
            seen.append(a[3])
    return seen


def ann_for_gene(v, gene):
    for a in v.anns:
        if a[3] == gene:
            return a
    return None


# Use MANE Plus Clinical for a variant that does little on MANE Select and more on Plus Clinical (ROADMAP item 47)
PLUS_CLINICAL = True
IMPACTS = ("MODIFIER", "LOW", "MODERATE", "HIGH")


def plus_clinical_over(select, plus):
    """Is the Plus Clinical annotation the one to classify on? An exon only Plus Clinical has is an intron of Select."""
    x, y = (IMPACTS.index(a[2]) if a[2] in IMPACTS else 0 for a in (select, plus))
    return PLUS_CLINICAL and x < 2 and y > x


def main_ann(v, gene):
    """The gene's annotation on its principal transcript: MANE Select when the MANE table is loaded (MANE Plus Clinical
    where Select is not hit, or is hardly affected and Plus Clinical is: plus_clinical_over), otherwise the longest protein among the transcripts the variant hits (SnpEff field AA.pos/AA.length;
    MANE Select is the longest isoform for most genes). SnpEff lists the most severe consequence first, often on a
    minor isoform; ACMG codes use this one instead. Without protein lengths (intronic and splice-site hits) the most
    severe annotation is kept."""
    if MANE:
        ranked = [(MANE_RANK.get((mane_of(a) or {}).get("status"), 0), -i, a) for i, a in enumerate(v.anns)
                  if a[3] == gene]
        if ranked and max(ranked)[0] > 0:
            best = max(ranked, key=lambda x: x[:2])
            plus = max((x for x in ranked if x[0] == 1), key=lambda x: x[1], default=None)
            return plus[2] if plus and best[0] == 2 and plus_clinical_over(best[2], plus[2]) else best[2]
    best, best_len = None, 0
    for a in v.anns:
        if a[3] != gene:
            continue
        if best is None:
            best = a
        m = re.match(r"\d+/(\d+)", a[13]) if len(a) > 13 else None
        if m and int(m.group(1)) > best_len:
            best, best_len = a, int(m.group(1))
    return best


def is_lof(v, gene=None):
    a = ann_for_gene(v, gene) if gene else (v.anns[0] if v.anns else None)
    return bool(a) and any(e in a[1] for e in LOF_EFFECTS)


def is_missense(v, gene=None):
    a = ann_for_gene(v, gene) if gene else (v.anns[0] if v.anns else None)
    return bool(a) and any(e in a[1] for e in MISSENSE_EFFECTS)


def clin_terms(v):
    return [t.strip().lower() for t in re.split(r"[|/,]", v.clnsig.replace("_", " ")) if t.strip()]


def is_plp(v):
    """ClinVar pathogenic or likely pathogenic (any review status), not a conflicting assertion."""
    s = v.clnsig.lower()
    return "pathogenic" in s and "conflicting" not in s


# ClinVar conflicts that lean pathogenic (ROADMAP item 48): p, u, b = laboratories that say P or LP, uncertain, LB or B
CONFLICT_RULES = {"A": lambda p, u, b: p > u and not b,
                  "B": lambda p, u, b: p >= 2 and 3 * p >= 2 * (p + u) and not b,
                  "C": lambda p, u, b: p >= 3 and 4 * p >= 3 * (p + u) and not b}
CONFLICT_RULE = "A"  # "": not used


def conflict_counts(conf):
    """(P + LP, uncertain, LB + B) submissions of CLNSIGCONF, e.g. Pathogenic(3)|Uncertain_significance(1). Low-penetrance,
    risk and other terms count as uncertain."""
    n = [0, 0, 0]
    for term, k in re.findall(r"([^|()]+?)_?\((\d+)\)", conf or ""):
        t = term.strip("_, ").lower()
        n[0 if t in ("pathogenic", "likely_pathogenic") else 2 if t in ("benign", "likely_benign") else 1] += int(k)
    return tuple(n)


def leans_pathogenic(conf, rule=None):
    rule = CONFLICT_RULE if rule is None else rule
    return bool(rule and conf) and CONFLICT_RULES[rule](*conflict_counts(conf))


def conflict_text(v):
    p, u, b = conflict_counts((v.info or {}).get("CLNSIGCONF"))
    return f"{p} pathogenic or likely pathogenic, {u} uncertain, {b} benign or likely benign"


def is_low_penetrance_only(v):
    terms = clin_terms(v)
    return terms and all(("low penetrance" in t) or ("risk" in t) or (t in ("other", "association")) for t in terms)


def stars_txt(n):
    return "" if n is None else ("&#9733;" * n + "&#9734;" * (4 - n))


# ------------------------------------------------------------------------------- knowledge bases
# ------------------------------------------------------------------ transcripts (MANE) and genomic HGVS
# RefSeq accessions of the GRCh38 chromosomes (HGVS genomic reference sequences)
NC_GRCH38 = {**{str(i): f"NC_0000{i:02d}.{v}" for i, v in zip(range(1, 23), (
    11, 12, 12, 12, 10, 12, 14, 11, 12, 11, 10, 12, 11, 9, 10, 10, 11, 10, 10, 11, 9, 11))},
    "X": "NC_000023.11", "Y": "NC_000024.10", "MT": "NC_012920.1"}
MANE = {}  # Ensembl transcript (no version) -> MANE record; set by build() from --mane
MANE_RANK = {"MANE Select": 2, "MANE Plus Clinical": 1}


def load_mane(path):
    """MANE summary (MANE.GRCh38.v1.x.summary.txt.gz): ENST (unversioned) -> {enst, nm, ensp, np, status, gene}."""
    out = {}
    if not path:
        return out
    with opener(path) as f:
        head = f.readline().lstrip("#").rstrip("\n").split("\t")
        ix = {h: i for i, h in enumerate(head)}
        need = ("symbol", "RefSeq_nuc", "RefSeq_prot", "Ensembl_nuc", "Ensembl_prot", "MANE_status")
        if not all(k in ix for k in need):
            raise SystemExit(f"--mane is not a MANE summary file (needs columns {need})")
        for line in f:
            t = line.rstrip("\n").split("\t")
            if len(t) < len(head):
                continue
            out[t[ix["Ensembl_nuc"]].split(".")[0]] = {
                "enst": t[ix["Ensembl_nuc"]], "nm": t[ix["RefSeq_nuc"]], "ensp": t[ix["Ensembl_prot"]],
                "np": t[ix["RefSeq_prot"]], "status": t[ix["MANE_status"]], "gene": t[ix["symbol"]]}
    return out


def mane_release(path):
    """MANE release from the file name (MANE.GRCh38.v1.5.summary.txt.gz), or the file's SHA-256 prefix when the name
    carries none (Galaxy stores datasets as dataset_N.dat)."""
    m = re.search(r"v\d+\.\d+", os.path.basename(path))
    return m.group(0) if m else "sha256:" + sha256_file(path)[:12]


def mane_of(a):
    """MANE record of a SnpEff annotation's transcript, or None."""
    return MANE.get(a[6].split(".")[0]) if a and len(a) > 6 and a[6] else None


def refseq_names(v, a):
    """'NM_...:c.X (NP_...:p.Y)' for an annotation on a MANE transcript. MANE pairs an Ensembl and a RefSeq transcript
    of identical sequence, so the c./p. numbering carries over, provided SnpEff's transcript version is the paired one
    (otherwise the RefSeq name is given with a note)."""
    m = mane_of(a)
    if not m or not a[9]:
        return ""
    s = f"{m['nm']}:{a[9]}" + (f" ({m['np']}:{a[10]})" if a[10] else "")
    if a[6] != m["enst"]:
        s += f" [MANE pairs {m['enst']}, SnpEff annotated {a[6]}: check the numbering]"
    return s


UNIPROT = {}  # unversioned ENST -> [(start, end, type, note, accession)]; set by build() from --uniprot-features
FEATURE_RANK = {"active site": 0, "binding site": 1, "DNA binding": 2, "zinc finger": 3, "motif": 4, "domain": 5,
                "repeat": 6, "region": 7, "coiled coil": 8}


def load_uniprot(path, transcripts):
    """data/build_uniprot_features.py table, for the given (unversioned) transcripts only."""
    UNIPROT.clear()
    if not path:
        return
    with opener(path) as f:
        for line in f:
            t = line.rstrip("\n").split("\t")
            if len(t) >= 7 and t[0] in transcripts:
                UNIPROT.setdefault(t[0], []).append((int(t[3]), int(t[4]), t[5], t[6], t[2]))


def protein_features(v):
    """UniProt features at the variant's residue on its MANE transcript (canonical isoform positions)."""
    m = re.match(r"p\.[A-Z][a-z]{2}(\d+)", v.hgvs_p or "")
    if not m or not v.feature:
        return []
    pos = int(m.group(1))
    hits = [f for f in UNIPROT.get(v.feature.split(".")[0], ()) if f[0] <= pos <= f[1]]
    return sorted(hits, key=lambda f: (FEATURE_RANK.get(f[2], 9), f[1] - f[0]))


def apply_main_annotation(v):
    """Show each variant on its gene's principal transcript (MANE Select where known), not on SnpEff's first one."""
    if not v.anns:
        return
    if MANE and not any(mane_of(x) for x in v.anns if x[3] == v.gene):
        on_mane = [x for x in v.anns if mane_of(x)]
        if on_mane:  # SnpEff listed an overlapping gene without a MANE transcript (often a new Ensembl lncRNA) first
            v.gene = on_mane[0][3]
    a = main_ann(v, v.gene) or v.anns[0]
    v.effect, v.impact, v.feature, v.hgvs_c, v.hgvs_p = a[1], a[2], a[6], a[9], a[10]
    v.mane = (mane_of(a) or {}).get("status", "")
    v.refseq = refseq_names(v, a)


def plus_clinical_text(v):
    """A flag when the variant is classified on MANE Plus Clinical although MANE Select is hit as well."""
    a = main_ann(v, v.gene) if v.anns else None
    if not a or (mane_of(a) or {}).get("status") != "MANE Plus Clinical":
        return ""
    sel = next((x for x in v.anns if x[3] == v.gene and (mane_of(x) or {}).get("status") == "MANE Select"), None)
    return (f"classified on the gene's second clinical transcript (MANE Plus Clinical, {a[6]}); "
            f"{sel[1].split('&')[0]} on MANE Select {sel[6]}") if sel else ""


def other_transcript_lof(v):
    """A flag when the variant truncates another transcript of the gene but not the principal one (PVS1 then does
    not apply on the principal transcript; the exon may still matter if that isoform is expressed in the tissue)."""
    a = main_ann(v, v.gene) if v.anns else None
    if not a or any(e in a[1] for e in LOF_EFFECTS):
        return ""
    alt = [x for x in v.anns if x[3] == v.gene and x is not a and any(e in x[1] for e in LOF_EFFECTS)]
    if not alt:
        return ""
    return (f"loss of function only on other transcripts ({alt[0][6]} {alt[0][1].split('&')[0]}"
            + (f" +{len(alt) - 1}" if len(alt) > 1 else "") + f"); {a[1].split('&')[0]} on {a[6]}")


def hgvs_g(v, ctx=None):
    """HGVS genomic name on the RefSeq chromosome. Indels are shifted to their 3'-most position (HGVS rule; VCF
    left-aligns them) and insertions of a copy of the adjacent sequence named dup, when the reference sequence around
    the variant (ctx: (seq, offset of POS)) is known; otherwise the VCF position is used and the name says so."""
    acc = NC_GRCH38.get(v.chrom, v.chrom)
    ref, alt, pos = v.ref, v.alt, v.pos
    while ref and alt and ref[0] == alt[0] and (len(ref) > 1 or len(alt) > 1):  # VCF anchor base(s)
        ref, alt, pos = ref[1:], alt[1:], pos + 1
    while len(ref) > 1 and len(alt) > 1 and ref[-1] == alt[-1]:
        ref, alt = ref[:-1], alt[:-1]
    if len(ref) == 1 and len(alt) == 1:
        return f"{acc}:g.{pos}{ref}>{alt}"
    seq, off = ctx if ctx else (None, None)
    if seq is not None:
        seq_pos = lambda i: v.pos - off + i  # genomic position of seq[i]  # noqa: E731
        i = pos - (v.pos - off)  # index of the first changed base in seq
    if not alt:  # deletion of ref
        n = len(ref)
        if seq is not None and seq[i:i + n] == ref:
            while i + n < len(seq) and seq[i + n] == seq[i]:
                i += 1
            pos = seq_pos(i)
        name = f"{pos}del" if n == 1 else f"{pos}_{pos + n - 1}del"
        return f"{acc}:g.{name}" + ("" if seq is not None else " (not 3'-shifted)")
    if not ref:  # insertion of alt after pos - 1
        ins, n = alt, len(alt)
        if seq is not None:
            while i < len(seq) and seq[i] == ins[0]:
                ins, i = ins[1:] + ins[0], i + 1
            if i - n >= 0 and seq[i - n:i] == ins:
                a, b = seq_pos(i - n), seq_pos(i - 1)
                return f"{acc}:g.{a}dup" if n == 1 else f"{acc}:g.{a}_{b}dup"
            return f"{acc}:g.{seq_pos(i - 1)}_{seq_pos(i)}ins{ins}"
        return f"{acc}:g.{pos - 1}_{pos}ins{alt} (not 3'-shifted)"
    end = pos + len(ref) - 1
    return f"{acc}:g.{pos}_{end}delins{alt}" if end > pos else f"{acc}:g.{pos}delins{alt}"


# ------------------------------------------------------------------ curated gene-disease knowledge
CURATED = collections.defaultdict(list)  # gene -> rows of data/build_gene_disease.py; set by build() from --gene-disease
VALIDITY_RANK = {"definitive": 6, "strong": 5, "moderate": 4, "assessed": 3, "limited": 2, "not yet assessed": 1,
                 "supportive": 3, "disputed": -1, "refuted": -2, "no known disease relationship": -2}
VALID_ENOUGH = 4  # moderate or better (ClinGen/G2P); Orphanet 'assessed' disease-causing associations count too
MOI_NAME = {"AD": "autosomal dominant", "AR": "autosomal recessive", "XLD": "X-linked dominant",
            "XLR": "X-linked recessive", "XL": "X-linked", "SD": "semidominant", "MT": "mitochondrial",
            "YL": "Y-linked", "MF": "multifactorial"}
MECH_NAME = {"LoF": "loss of function", "GoF": "gain of function", "DN": "dominant negative",
             "non-LoF": "not loss of function", "undetermined": "undetermined"}


def load_gene_disease(path):
    """data/build_gene_disease.py output -> (gene -> [row dict], {source file: sha256})."""
    out, sources = collections.defaultdict(list), {}
    if not path:
        return out, sources
    with opener(path) as f:
        head = None
        for line in f:
            t = line.rstrip("\r\n").split("\t")
            if line.startswith("# source"):
                sources[t[1]] = t[2] if len(t) > 2 else ""
                continue
            if head is None:
                head = t
                if "gene" not in head or "validity" not in head:
                    raise SystemExit("--gene-disease is not a build_gene_disease.py table")
                continue
            r = dict(zip(head, t + [""] * (len(head) - len(t))))
            r["mois"] = [m for m in r["moi"].split(",") if m]
            out[r["gene"]].append(r)
    return out, sources


def curated_valid(r):
    """Does this curated association establish a germline disease relationship?"""
    if r["source"] == "Orphanet":
        return r["validity"] == "assessed" and r["role"].startswith("Disease-causing germline")
    return VALIDITY_RANK.get(r["validity"], 0) >= VALID_ENOUGH


def curated_moi(gene):
    """Modes of inheritance of the gene's established curated diseases, in gene_moi's terms (AD, AR, XL, MT)."""
    out = set()
    for r in CURATED.get(gene, ()):
        if not curated_valid(r) or (r["source"] == "Orphanet" and len(r["mois"]) > 1):
            continue  # Orphanet gives the inheritance of a disease group, not of this gene, when it lists several
        for m in r["mois"]:
            out.add({"XLD": "XL", "XLR": "XL", "SD": "AD"}.get(m, m) if m in ("AD", "AR", "XLD", "XLR", "XL", "SD", "MT")
                    else "")
    out.discard("")
    return out


def curated_mechanisms(gene):
    """Molecular mechanisms of the gene's established curated diseases: set of LoF, GoF, DN, ..."""
    return {r["mechanism"] for r in CURATED.get(gene, ()) if curated_valid(r) and r["mechanism"]}


def lof_not_mechanism(gene):
    """True when the curated diseases name only gain-of-function or dominant-negative mechanisms: PVS1 does not apply
    (Abou Tayoun et al. 2018, first step: is LoF a known mechanism of the disease?)."""
    m = curated_mechanisms(gene) - {"undetermined"}
    return bool(m) and "LoF" not in m


def genotype_fit(moi, vs, sex, second_note=""):
    """How the patient's genotype at the gene fits one disease's inheritance: (verdict, text). vs: the reported variants
    of the gene; second_note: what is known about a second allele (phase)."""
    het = [v for v in vs if v.zyg == "het"]
    hom = [v for v in vs if v.zyg == "hom"]
    x = any(v.chrom == "X" and not any(a <= v.pos <= b for a, b in PAR_GRCH38) for v in vs)
    if not moi:
        return "unknown", "inheritance not curated"
    out = []
    for m in moi:
        if m in ("AD", "SD", "XLD") or (m == "XL" and not x):
            out.append(("fits", f"{MOI_NAME[m]}: one allele suffices (penetrance may be incomplete)"))
        elif m in ("XLR", "XL"):
            if sex == "male" and x:
                out.append(("fits", f"{MOI_NAME[m]}: hemizygous male"))
            elif hom:
                out.append(("fits", f"{MOI_NAME[m]}: homozygous female"))
            elif sex == "female":
                out.append(("carrier", f"{MOI_NAME[m]}: heterozygous female, usually an unaffected or mildly affected "
                                       "carrier (skewed X-inactivation)"))
            else:
                out.append(("unknown", f"{MOI_NAME[m]}: sex unknown"))
        elif m == "AR":
            if hom:
                out.append(("fits", "autosomal recessive: homozygous"))
            elif len(het) >= 2:
                ok = "cis" not in second_note
                out.append(("fits" if ok else "carrier", "autosomal recessive: two alleles"
                            + (f" ({second_note})" if second_note else " (phase unknown)")))
            else:
                out.append(("carrier", "autosomal recessive: one allele found (carrier unless a second allele was "
                                       "missed: deletion, deep-intronic or uncovered exon)"))
        elif m == "MT":
            out.append(("unknown", "mitochondrial: nuclear variant not applicable"))
        elif m == "MF":
            out.append(("unknown", "multifactorial: a contributing allele at most"))
        else:
            out.append(("unknown", MOI_NAME.get(m, m)))
    rank = {"fits": 2, "carrier": 1, "unknown": 0}
    best = max(out, key=lambda o: rank[o[0]])
    return best[0], "; ".join(dict.fromkeys(t for _v, t in out))


def disease_phenotype(r, pheno):
    """Patient HPO terms matching the curated disease: through the HPO disease annotations of its ORPHA/OMIM id (with
    the ontology propagation of phenotype_to_genes), or G2P's own phenotype list (exact terms)."""
    ids = [r["disease_id"]] + ([r["xref"]] if r.get("xref") else [])
    for d in ids:
        if d in pheno.disease_terms:
            return sorted(pheno.disease_terms[d]), "HPO annotation"
    exact = sorted(set(r["hpo"].split(";")) & pheno.terms) if r.get("hpo") else []
    return exact, ("G2P phenotypes" if exact else "")


def curated_rows_sorted(gene):
    """Gene's curated rows: established ones first, then by validity and source."""
    src = {"ClinGen": 0, "G2P": 1, "Orphanet": 2}
    return sorted(CURATED.get(gene, ()), key=lambda r: (not curated_valid(r), -VALIDITY_RANK.get(r["validity"], 0),
                                                         src.get(r["source"], 3), r["disease"]))


# ------------------------------------------------------------------ gnomAD coverage and pext at the variant
# Tuned on the tuning half of the ClinVar benchmark (README section 7); None disables a rule.
COVERAGE_MIN_OVER20 = 0.5  # PM2 for an allele absent from gnomAD only where >= this share of gnomAD exomes had 20x
PEXT_LOW = None            # shown, not scored: removing PVS1 below 0.05-0.1 lost pathogenic LoF calls on the tuning
                           # half and fixed no benign one; set e.g. 0.1 to drop PVS1 in little-expressed bases ...
PEXT_GENE_MIN = 0.5        # ... in a gene whose best-expressed bases reach this level
PEXT_ACTION = "drop"       # "drop": no PVS1 (ClinGen: not in a biologically relevant transcript); "moderate"
PEXT_MEASURE = "max"       # "mean" over GTEx tissues, or "max": the highest share in any one tissue
PEXT_MAX = {}  # gene -> highest pext of the gene; set by build() from --pext


def load_runs(path, variants, kind):
    """Runs of data/build_gnomad_sites.py that contain a variant position: sets v.cov = (mean, over_20) for coverage,
    v.pext = {gene: value} for pext."""
    if not path:
        return
    by_chrom = collections.defaultdict(list)
    for v in variants:
        by_chrom[v.chrom].append((v.pos, v))
    for c in by_chrom:
        by_chrom[c].sort(key=lambda x: x[0])
    keys = {c: [p for p, _ in xs] for c, xs in by_chrom.items()}
    with opener(path) as f:
        for line in f:
            if line.startswith("#"):
                if kind == "pext" and line.startswith("# gene_max"):
                    t = line.rstrip("\n").split("\t")
                    PEXT_MAX[t[1]] = float(t[2])
                continue
            t = line.rstrip("\n").split("\t")
            c = t[0]
            if c not in keys:
                continue
            a, b = int(t[1]), int(t[2])
            ks = keys[c]
            i = bisect.bisect_left(ks, a)
            while i < len(ks) and ks[i] <= b:
                v = by_chrom[c][i][1]
                if kind == "coverage":
                    v.cov = (int(t[3]), float(t[4]))
                else:
                    v.pext[t[3]] = (float(t[4]), float(t[5]) if len(t) > 5 else float(t[4]))
                i += 1


def pm2_uninformative(v):
    """Absent from gnomAD where gnomAD exomes were poorly covered: absence says little (no PM2)."""
    return (COVERAGE_MIN_OVER20 is not None and freq(v) is None and v.cov is not None
            and v.cov[1] < COVERAGE_MIN_OVER20)


def pext_low(v, gene):
    """The loss-of-function base is in a little-expressed part of a well-expressed gene (GTEx v10 pext)."""
    pe = v.pext.get(gene) if v.pext else None
    x = None if pe is None else (pe[1] if PEXT_MEASURE == "max" else pe[0])
    return (PEXT_LOW is not None and x is not None and x < PEXT_LOW
            and PEXT_MAX.get(gene, 0) >= PEXT_GENE_MIN)


# ------------------------------------------------------------------ functional assays (MaveDB, PS3/BS3)
MAVE = {}  # (variant key, gene) -> [evidence row]; set by build() from --mave
MAVE_SRC = [""]


def mave_keys(v):
    """MaveDB lookup names of a variant: its genomic HGVS (single-nucleotide and adjacent changes need no shifting)
    and its MANE RefSeq protein change (NP_...:p.X, exact and without the version)."""
    keys = []
    g = hgvs_g(v)
    if not g.endswith("shifted)"):
        keys.append(g)
    m = re.search(r"\((NP_\d+)\.(\d+):(p\.[^)]+)\)", v.refseq or "")
    if m and "check the numbering" not in v.refseq:
        keys += [f"{m.group(1)}.{m.group(2)}:{m.group(3)}", f"{m.group(1)}:{m.group(3)}"]
    return keys


def load_mave(path, variants):
    """data/build_mavedb.py evidence for the given variants only (the table has ~600,000 rows)."""
    MAVE.clear()
    if not path:
        return
    want = {}
    for v in variants:
        for k in mave_keys(v):
            want.setdefault(k, []).append(v)
    with opener(path) as f:
        for line in f:
            if line.startswith("# source"):
                MAVE_SRC[0] = " ".join(line.rstrip("\n").split("\t")[1:3])
                continue
            t = line.rstrip("\n").split("\t")
            if len(t) < 8 or t[0] == "key":
                continue
            k = t[0]
            ks = [k] + ([re.sub(r"^(NP_\d+)\.\d+:", r"\1:", k)] if k.startswith("NP_") else [])
            for kk in ks:
                for v in want.get(kk, ()):
                    r = {"key": k, "gene": t[1], "urn": t[2], "score": t[3], "code": t[4], "calibration": t[5],
                         "research": t[6] == "1", "title": t[7], "exact": kk == k}
                    lst = MAVE.setdefault(v.key(), [])
                    if not any(x["urn"] == r["urn"] and x["calibration"] == r["calibration"] for x in lst):
                        lst.append(r)


def mave_code(v):
    """PS3/BS3 from clinically calibrated MaveDB assays (research-use-only calibrations are shown, not scored): the
    strongest code when all calibrated assays agree in direction; none when they disagree."""
    rs = [r for r in MAVE.get(v.key(), ()) if not r["research"]]
    if not rs or len({r["code"][:3] for r in rs}) > 1:
        return None
    order = ["Supporting", "Moderate", "Strong", "VeryStrong"]
    return max((r["code"] for r in rs), key=lambda c: order.index(c.split("_")[1]) if c.split("_")[1] in order else 0)


def mave_text(v):
    rs = MAVE.get(v.key(), ())
    if not rs:
        return ""
    return "<br>" + "<br>".join(
        tag(f"MaveDB {r['code'].replace('_', ' ')}" + (" (research only)" if r["research"] else ""),
            "t-amb" if r["research"] else ("t-red" if r["code"].startswith("PS3") else "t-grn"))
        + f"<span class='small'> {esc(r['title'][:60])}: score {esc(r['score'])}, {esc(r['calibration'][:50])} "
          f"<a href='https://www.mavedb.org/score-sets/{esc(r['urn'])}'>{esc(r['urn'].split(':')[-1])}</a>"
        + ("" if r["exact"] else " (protein version differs)") + "</span>" for r in rs[:3])


# ------------------------------------------------------------------ ClinGen expert panel (VCEP) rules and classifications
VCEP = collections.defaultdict(list)  # gene -> specifications; set by build() from --vcep-rules
EREPO = {}  # genomic HGVS -> [expert classification]; set by build() from --erepo
VCEP_NOTES = {}  # (variant key, gene) -> what the panel's rules changed (filled by acmg_evidence)
# Codes whose strength the panel's caps do not reduce (they are still removed where the panel does not use them at
# all). Chosen on the tuning half of the ClinVar benchmark (README section 7): many specifications predate the ClinGen
# calibration of computational predictors (Pejaver et al. 2022) and allow PP3/BP4 only at Supporting, and define PM1
# by their own domains at Moderate; applying those caps lost 4 points of pathogenic recall for 0.4 of benign.
VCEP_KEEP_STRENGTH = {"PP3", "BP4", "PM1"}  # PM1 here is the report's own ClinVar hotspot
STRENGTH_OF = {"supporting": "Supporting", "moderate": "Moderate", "strong": "Strong", "verystrong": "Very Strong"}
STRENGTH_ORDER = ["Supporting", "Moderate", "Strong", "Very Strong"]
SUFFIX_OF = {"Supporting": "Supporting", "Moderate": "Moderate", "Strong": "Strong", "Very Strong": "VeryStrong"}


def load_vcep_rules(path):
    """data/build_vcep.py rules -> (gene -> [{spec, version, panel, codes: {code: set(strengths)}, freq: {code: x}}],
    source)."""
    out, src = collections.defaultdict(list), ""
    if not path:
        return out, src
    specs = {}
    with opener(path) as f:
        head = None
        for line in f:
            t = line.rstrip("\r\n").split("\t")
            if line.startswith("# source"):
                src = t[1] + (" " + t[2] if len(t) > 2 else "")
                continue
            if head is None:
                head = t
                continue
            r = dict(zip(head, t + [""] * (len(head) - len(t))))
            k = (r["gene"], r["spec"])
            if k not in specs:
                specs[k] = {"spec": r["spec"], "version": r["version"], "panel": r["panel"], "codes": {}, "freq": {}}
                out[r["gene"]].append(specs[k])
            specs[k]["codes"][r["code"]] = {s for s in r["applicable"].split(";") if s}
            if r["code"] == "PM5" and pm5_truncating_only(r.get("text", "")):
                specs[k]["codes"]["PM5"].discard("Strong")
            if r["code"] == "BP1":
                specs[k]["bp1_all_missense"] = bool(r["applicable"]) and "all missense" in r.get("text", "").lower()
            if r["code"] == "BP7":
                specs[k]["bp7_conservation"] = asks_conservation(r.get("text", ""))
            if r["value"]:
                specs[k]["freq"][r["code"]] = float(r["value"])
    return out, src


def load_erepo(path):
    """data/build_vcep.py ERepo table -> genomic HGVS -> [row dict]."""
    out = collections.defaultdict(list)
    if not path:
        return out
    with opener(path) as f:
        head = None
        for line in f:
            if line.startswith("#"):
                continue
            t = line.rstrip("\r\n").split("\t")
            if head is None:
                head = t
                continue
            r = dict(zip(head, t + [""] * (len(head) - len(t))))
            out[r["hgvs_g"]].append(r)
    return out


def code_strength(code):
    """'PM2_supporting' -> ('PM2', 'Supporting'); 'PVS1' -> ('PVS1', 'Very Strong'); 'BA1' -> ('BA1', 'Stand Alone')."""
    base, _, s = code.partition("_")
    if base == "BA1":
        return base, "Stand Alone"
    if not s:
        s = DEFAULT_STRENGTH["PVS" if base.startswith("PVS") else base[:-1]]
    return base, STRENGTH_OF[s.lower().replace("_", "")]


def vcep_frequency(gene):
    """The panel cut-offs for the gene, combined conservatively across its specifications (BA1 and BS1 the highest,
    PM2 the lowest): {code: fraction}."""
    out = {}
    for sp in VCEP.get(gene, ()):
        for c, x in sp["freq"].items():
            out[c] = (min if c == "PM2" else max)(out.get(c, x), x)
    return out


def vcep_adjust(gene, codes, p, ba1_exception=False):
    """Apply the gene's ClinGen VCEP specifications to automated codes: the panel's frequency cut-offs replace the
    default BA1/BS1/PM2 rules, codes the panel does not use for the gene are removed, and codes stronger than the panel
    allows are reduced to the strongest allowed level (never raised). Returns (codes, notes)."""
    specs = VCEP.get(gene)
    if not specs:
        return codes, []
    notes = []
    fq = vcep_frequency(gene)
    out = [c for c in codes if not (c.split("_")[0] in fq and c.split("_")[0] in ("BA1", "BS1", "PM2"))]
    if fq:
        if "BA1" in fq and p is not None and p >= fq["BA1"] and not ba1_exception:
            out.append("BA1")
        elif "BS1" in fq and p is not None and p >= fq["BS1"] and not ba1_exception:
            out.append("BS1")
        if "PM2" in fq and (p is None or p < fq["PM2"]):
            out.append("PM2_supporting")
        if {"BA1", "BS1"} & set(out):  # too common for the disease: not rare as well
            out = [c for c in out if not c.startswith("PM2")]
        before = {c.split("_")[0] for c in codes} & {"BA1", "BS1", "PM2"}
        after = {c.split("_")[0] for c in out} & {"BA1", "BS1", "PM2"}
        if before != after:
            notes.append("frequency cut-offs " + ", ".join(f"{c} {fmt_af(x)}" for c, x in sorted(fq.items()))
                         + f": {','.join(sorted(before)) or 'none'} -> {','.join(sorted(after)) or 'none'}")
    final = []
    for c in out:
        base, st = code_strength(c)
        allowed = [s for sp in specs if base in sp["codes"] for s in sp["codes"][base]]
        if not any(base in sp["codes"] for sp in specs):
            final.append(c)  # code not covered by the specification
        elif not allowed:
            notes.append(f"{c} not used for {gene}")
        elif base == "PM1" and set(allowed) == {"Supporting"} and st != "Supporting":
            final.append("PM1_Supporting")
            notes.append(f"{c} -> PM1_Supporting")
        elif st in allowed or st == "Stand Alone" or base in VCEP_KEEP_STRENGTH:
            final.append(c)
        else:
            lower = [s for s in STRENGTH_ORDER[:STRENGTH_ORDER.index(st)] if s in allowed] if st in STRENGTH_ORDER else []
            if lower:
                nc = "PM5" if (base, lower[-1]) == ("PM5", "Moderate") else f"{base}_{SUFFIX_OF[lower[-1]]}"
                final.append(nc)
                notes.append(f"{c} -> {nc}")
            else:
                notes.append(f"{c} not allowed at this strength for {gene}")
    return final, notes


def vcep_label(gene):
    return "; ".join(f"{sp['panel']} v{sp['version']} ({sp['spec']})" for sp in VCEP.get(gene, ()))


def erepo_cell(v):
    """The ClinGen expert panel's own classification of this exact variant, if any (matched by genomic HGVS)."""
    rs = EREPO.get(v.hgvs_g.split(" ")[0]) if v.hgvs_g else None
    if not rs and len(v.ref) != len(v.alt):  # some records name an indel at its left-aligned (5') position
        rs = EREPO.get(hgvs_g(v).split(" ")[0])
    if not rs:
        return ""
    return "<br>" + "<br>".join(
        tag(f"ClinGen {r['panel']}: {r['assertion']}", "t-red" if "athogenic" in r["assertion"] else
            ("t-grn" if "enign" in r["assertion"] else "t-amb"))
        + f"<span class='small'> {esc(r['disease'])} ({esc(r['approved'])}); met {esc(r['met'].replace(',', ', '))}"
        + (f" <a href='{esc(r['link'])}'>ERepo</a>" if r["link"] else "") + "</span>" for r in rs[:2])


GENCC_LOW = {}  # gene -> set of the classifications below Supportive (Limited, Disputed, ...); set by load_gencc
GENCC_ORPHA = {}  # (gene, disease, mode of inheritance) of an Orphanet submission -> its ORPHA number; set by load_gencc


def load_gencc(path):
    """gene -> list of (disease, moi, classification, submitter)."""
    genes = collections.defaultdict(list)
    GENCC_ORPHA.clear()
    GENCC_LOW.clear()
    if not path:
        return genes
    with opener(path) as f:
        header = f.readline().rstrip("\n").split("\t")
        ix = {h.strip('"'): i for i, h in enumerate(header)}
        need = ("gene_symbol", "disease_title", "classification_title", "moi_title", "submitter_title")
        if not all(k in ix for k in need):
            raise SystemExit(f"GenCC file lacks columns {need}")
        for line in f:
            t = [x.strip('"') for x in line.rstrip("\n").split("\t")]
            if len(t) < len(header) - 3:
                continue
            cls = t[ix["classification_title"]]
            if cls not in GENCC_VALID:
                if cls.startswith(("Limited", "Disputed", "Refuted", "No Known")):
                    GENCC_LOW.setdefault(t[ix["gene_symbol"]], set()).add(cls)
                continue
            genes[t[ix["gene_symbol"]]].append((t[ix["disease_title"]], t[ix["moi_title"]], cls,
                                                t[ix["submitter_title"]]))
            if t[ix["submitter_title"]] == "Orphanet":
                code = next((t[ix[c]] for c in ("submitted_as_disease_id", "disease_original_curie") if c in ix
                             and t[ix[c]].lower().startswith("orpha")), "")
                GENCC_ORPHA[(t[ix["gene_symbol"]], t[ix["disease_title"]], t[ix["moi_title"]])] = code.split(":")[-1]
    return genes


def moi_code(moi):
    m = moi.lower()
    if "x-linked" in m:
        return "XL"
    if "recessive" in m:
        return "AR"
    if "dominant" in m or "semidominant" in m:
        return "AD"
    return "MT" if "mitochondrial" in m else None


def gene_moi(entries):
    """Summarise modes of inheritance: set of 'AD', 'AR', 'XL', 'MT'. A minority mode is dropped: one with no Strong or
    Definitive submission and fewer than two submitters at Moderate or above, when another mode of the gene is Strong
    or Definitive (NARS2: a single Moderate dominant submission against a Definitive recessive consensus; SELENON: an
    Orphanet Supportive one)."""
    best = collections.defaultdict(int)  # mode -> best classification rank
    solid = collections.defaultdict(set)  # mode -> submitters at Moderate or above
    for _d, moi, c, s in entries:
        m = moi_code(moi)
        if m:
            best[m] = max(best[m], GENCC_RANK.get(c, 0))
            if GENCC_RANK.get(c, 0) >= 2:
                solid[m].add(s)
    out = set(best)
    if any(r >= 3 for r in best.values()):
        out = {m for m in out if best[m] >= 3 or len(solid[m]) >= 2}
    return out


def group_modes(gene, entry):
    """The modes Orphanet lists for the disease of a GenCC entry (disease, moi, classification, submitter) when there are
    several, else []. They describe a group of diseases, and GenCC keeps one of them, dominant whenever it is listed: right
    for 48 % of the genes with an established mode, against 94 % when Orphanet lists one (ROADMAP item 67)."""
    code = GENCC_ORPHA.get((gene, entry[0], entry[1])) if entry[3] == "Orphanet" else None
    if not code:
        return []
    ms = next((r["mois"] for r in CURATED.get(gene, ()) if r["source"] == "Orphanet"
               and r["disease_id"].split(":")[-1] == code), [])
    return ms if len(ms) > 1 else []


def gene_modes(gene, entries, chrom=None, omim=()):
    """Modes of inheritance of a gene from its GenCC entries and the curated table (AD, AR, XL, MT). An entry for a group of
    diseases with several modes is no evidence for one of them. A gene that has nothing else takes the modes of its
    ClinGen/G2P entries of limited validity, else those of its OMIM diseases (omim, from HPO), else the group's modes that
    are possible on its chromosome."""
    groups = [group_modes(gene, e) for e in entries]
    out = gene_moi([e for e, g in zip(entries, groups) if not g]) | curated_moi(gene)
    if out or not any(groups):
        return out
    norm = {"XLD": "XL", "XLR": "XL", "SD": "AD"}
    known = {"AD", "AR", "XL", "MT"}
    limited = {norm.get(m, m) for r in CURATED.get(gene, ()) if r["source"] != "Orphanet" and r["validity"] == "limited"
               for m in r["mois"]} & known
    if limited or omim:
        return limited or set(omim)
    listed = {norm.get(m, m) for g in groups for m in g} & known
    here = {"X": {"XL"}, "MT": {"MT"}}.get(chrom, {"AD", "AR"})
    return listed & here or listed


# How well a gene's disease is established, for the strength of PVS1 (Abou Tayoun et al. 2018, Table 1; ROADMAP item 68):
# gene -> "established", "intermediate" or "weak"; set by build(). A gene that is not listed keeps the full strength.
EVIDENCE = {}
EVIDENCE_TEXT = {"intermediate": "the gene's link to a disease is moderate or not classified",
                 "weak": "the gene has no established link to a disease"}
PVS1_LEVELS = ("PVS1", "PVS1_Strong", "PVS1_Moderate", "PVS1_Supporting")
PVS1_INTERMEDIATE = 2  # levels lower: one with two known LoF variants and a mouse model, two with one of these
PVS1_NOTES = {}  # (variant key, gene) -> why PVS1 was lowered or left out


def gene_evidence(gene, entries, dosage, omim):
    """entries: the gene's GenCC entries; omim: whether HPO links an OMIM disease to the gene."""
    hi = dosage.get(gene, (None, None))[0]
    curated = [r["validity"] for r in CURATED.get(gene, ()) if r["source"] != "Orphanet"]
    best = max([GENCC_RANK.get(c, 0) for _d, _m, c, _s in entries]
               + [{6: 4, 5: 3, 4: 2}.get(VALIDITY_RANK.get(x, 0), 0) for x in curated] + [0])
    if best >= 3 or hi == 3 or gene in ACMG_SF or VCEP.get(gene):
        return "established"
    if best == 2 or hi == 2:
        return "intermediate"
    low = gene in GENCC_LOW or any(VALIDITY_RANK.get(x, 0) in (2, -1, -2) for x in curated)
    return "intermediate" if omim and not low else "weak"


def pvs1_by_evidence(codes, v, gene):
    """PVS1 lowered (intermediate evidence) or left out (weak) by how well the gene's disease is established."""
    how = EVIDENCE.get(gene)
    if how not in EVIDENCE_TEXT:
        return codes
    out = []
    for c in codes:
        if c in PVS1_LEVELS:
            i = PVS1_LEVELS.index(c) + PVS1_INTERMEDIATE if how == "intermediate" else len(PVS1_LEVELS)
            new = PVS1_LEVELS[i] if i < len(PVS1_LEVELS) else None
            PVS1_NOTES[(v.key(), gene)] = (f"{c} {'lowered to ' + new if new else 'not given'}: {EVIDENCE_TEXT[how]}")
            c = new
        if c:
            out.append(c)
    return out


def omim_modes(gene, pheno, hpoa):
    """Modes of inheritance of the gene's OMIM diseases in the HPO annotations."""
    return {HPO_MOI[x] for d in pheno.gene_all.get(gene, ()) if d.startswith("OMIM")
            for x in hpoa.get(d, {}).get("inheritance", ()) if x in HPO_MOI}


def gene_diseases(entries, limit=3):
    best = {}
    for d, moi, c, _s in entries:
        if d not in best or GENCC_RANK[c] > GENCC_RANK[best[d][1]]:
            best[d] = (moi, c)
    ranked = sorted(best.items(), key=lambda kv: -GENCC_RANK[kv[1][1]])
    return [(d, m, c) for d, (m, c) in ranked[:limit]], len(ranked)


def load_constraint(path):
    """gene -> (LOEUF, pLI, missense z) from gnomAD constraint (canonical/MANE transcript rows)."""
    out = {}
    if not path:
        return out
    with opener(path) as f:
        header = f.readline().rstrip("\n").split("\t")
        ix = {h: i for i, h in enumerate(header)}
        gcol = "gene" if "gene" in ix else "gene_symbol"
        loeuf = next((c for c in ("lof.oe_ci.upper", "oe_lof_upper", "LOEUF") if c in ix), None)
        pli = next((c for c in ("lof.pLI", "pLI") if c in ix), None)
        misz = next((c for c in ("mis.z_score", "mis_z") if c in ix), None)
        canon = next((c for c in ("mane_select", "canonical") if c in ix), None)
        for line in f:
            t = line.rstrip("\n").split("\t")
            if canon and t[ix[canon]].lower() not in ("true", "1") and not (
                    canon == "mane_select" and "canonical" in ix and t[ix["canonical"]].lower() == "true"):
                continue
            g = t[ix[gcol]]
            rec = (fnum(t[ix[loeuf]]) if loeuf else None, fnum(t[ix[pli]]) if pli else None,
                   fnum(t[ix[misz]]) if misz else None)
            if g not in out or (rec[0] is not None and out[g][0] is None):
                out[g] = rec
    return out


class Artefacts(dict):
    """(chrom, pos, ref, alt) -> (samples with the allele, samples examined), plus .noisy: chrom -> [(start, end,
    samples with a call, distinct alleles, samples examined)], the sites where many samples carry different low-quality
    calls (homopolymers and other unstable repeats: every sample shows a different length, so no allele recurs)."""
    def __init__(self):
        super().__init__()
        self.noisy = collections.defaultdict(list)

    def noisy_site(self, chrom, pos, end):
        return next((r for r in self.noisy.get(chrom, ()) if r[0] <= end and pos <= r[1]), None)


def load_artefacts(path):
    """Recurrent-artefact list (data/build_artefact_list.sh): Artefacts. Alleles called in many of the laboratory's
    own samples but rare or absent in gnomAD, and noisy sites (ALT <NOISY>, INFO END/NOISY_N/NOISY_ALLELES)."""
    out = Artefacts()
    if not path:
        return out
    with opener(path) as f:
        for line in f:
            if line.startswith("#"):
                continue
            t = line.rstrip("\n").split("\t")
            if len(t) < 8:
                continue
            info = parse_info(t[7])
            n, total = info.get("ARTEFACT_N"), info.get("ARTEFACT_TOTAL")
            if t[4] == "<NOISY>":
                out.noisy[norm_chrom(t[0])].append((int(t[1]), int(info.get("END", t[1])), int(info.get("NOISY_N", 0)),
                                                    int(info.get("NOISY_ALLELES", 0)), int(total or 0)))
                continue
            for alt in t[4].split(","):
                if alt not in ("*", "."):
                    out[(norm_chrom(t[0]), int(t[1]), t[3], alt)] = (
                        int(n) if str(n).isdigit() else None, int(total) if str(total).isdigit() else None)
    return out


def load_pharmcat(path):
    """PharmCAT calls-only TSV (-reporterCallsOnlyTsv): a 'PharmCAT <version>' line, a header, one row per gene."""
    out = {"version": "", "calls": []}
    if not path:
        return out
    with opener(path) as f:
        lines = [x.rstrip("\n") for x in f if x.strip()]
    if lines and lines[0].startswith("PharmCAT"):
        out["version"] = lines.pop(0).split(" ", 1)[-1].strip()
    if not lines:
        return out
    header = lines[0].split("\t")
    for line in lines[1:]:
        t = line.split("\t")
        out["calls"].append(dict(zip(header, t + [""] * (len(header) - len(t)))))
    return out


class Phenotype:
    """The patient's HPO terms matched against genes and diseases.

    gene_terms: gene -> matched patient terms; names: term -> name; ic: patient term -> information content
    (-ln of the fraction of annotated diseases that have the term or a descendant); disease_terms: disease ->
    matched patient terms; gene_diseases: gene -> diseases linked to it that match at least one term."""

    def __init__(self):
        self.gene_terms = collections.defaultdict(set)
        self.names = {}
        self.ic = {}
        self.disease_terms = collections.defaultdict(set)
        self.gene_diseases = collections.defaultdict(set)
        self.gene_all = collections.defaultdict(set)  # gene -> every disease linked to it
        self.terms = set()

    def score(self, disease):
        """Fraction of the patient's phenotype information explained by the disease (0-1)."""
        tot = sum(self.ic.get(t, 0.0) for t in self.terms)
        if not tot:
            return 0.0
        return sum(self.ic.get(t, 0.0) for t in self.disease_terms.get(disease, ())) / tot

    def best_diseases(self, gene, limit=2):
        ds = sorted(self.gene_diseases.get(gene, ()), key=lambda d: (-self.score(d), d))
        return [(self.score(d), d, sorted(self.disease_terms[d])) for d in ds[:limit]]


def load_hpo(path, terms):
    """Match the patient's HPO terms with the propagated phenotype_to_genes.txt (a general term matches genes and
    diseases annotated to any of its descendants). Columns: hpo_id, hpo_name, ncbi_gene_id, gene_symbol[, disease_id]."""
    ph = Phenotype()
    ph.terms = set(terms)
    if not path:
        return ph
    term_diseases = collections.defaultdict(set)
    all_diseases = set()
    with opener(path) as f:
        f.readline()
        for line in f:
            t = line.rstrip("\n").split("\t")
            if len(t) < 4:
                continue
            ph.names.setdefault(t[0], t[1])
            d = t[4] if len(t) > 4 and t[4] else None
            if d:
                all_diseases.add(d)
                ph.gene_all[t[3]].add(d)
            if t[0] in terms:
                ph.gene_terms[t[3]].add(t[0])
                if d:
                    term_diseases[t[0]].add(d)
                    ph.disease_terms[d].add(t[0])
                    ph.gene_diseases[t[3]].add(d)
    n = len(all_diseases)
    for term in terms:
        k = len(term_diseases.get(term, ()))
        ph.ic[term] = math.log(n / k) if n and k else 0.0
    return ph


# ---------------------------------------------------------------- gene panels (PanelApp snapshot)
PANEL = {}  # gene -> [(panel label, rating, mode of inheritance)] of the applied panels (set in main)
# how suggested panels are ranked from the patient's HPO terms; chosen on the tuning half of simulated patients
# (tests/panel_eval.py): "max" best green gene, "sum" sum over green genes, "sum_sqrt" sum / sqrt(number of green
# genes), "sum_log" sum / ln(number of green genes + e), "share" fraction of green genes that explain at least half
# of the phenotype, "max_sum" best green gene, ties (common with few, general terms) broken by the sum
PANEL_SUGGEST = "max_sum"
# Superpanels are not suggested (they contain nearly every gene and would always rank first; they can still be
# applied): panels PanelApp types as Super Panel / Superpanel, and untyped exome-wide lists, caught by size (more
# than this many green genes: Mendeliome, DDG2P, the fetal-anomaly and intellectual-disability lists). The diagnostic
# epilepsy panels (632 and 916 green genes) stay below it.
PANEL_SUGGEST_MAX_GENES = 1000
SUPERPANEL_TYPES = {"super panel", "superpanel"}
# lists that are not diagnostic panels (population or carrier screening, research) are not suggested either
NOT_DIAGNOSTIC = re.compile(r"screening|babyscreen|prepair|carrier|research|covid", re.I)


def is_superpanel(p):
    """True for panels that are not suggested: superpanels, exome-wide lists, screening and research lists."""
    green = sum(1 for r, _m in p["genes"].values() if r == "green")
    return (green > PANEL_SUGGEST_MAX_GENES or any(t.lower() in SUPERPANEL_TYPES for t in p.get("types", ()))
            or bool(NOT_DIAGNOSTIC.search(p["panel"])) or any(t.lower() == "research" for t in p.get("types", ())))


def load_panels(path):
    """data/build_panelapp.py snapshot -> ({(source, panel_id): panel dict with genes {gene: (rating, moi)}}, source)."""
    out, src = {}, ""
    if not path:
        return out, src
    with opener(path) as f:
        head = None
        for line in f:
            t = line.rstrip("\r\n").split("\t")
            if line.startswith("#"):
                src = " ".join(t[1:3])
                continue
            if head is None:
                head = t
                continue
            r = dict(zip(head, t + [""] * (len(head) - len(t))))
            k = (r["source"], r["panel_id"])
            p = out.setdefault(k, {"source": r["source"], "id": r["panel_id"], "panel": r["panel"],
                                   "version": r["version"], "signed_off": r["signed_off"],
                                   "disorders": [d for d in r["disorders"].split(";") if d],
                                   "types": [x for x in r.get("types", "").split(";") if x], "genes": {}})
            p["genes"][r["gene"]] = (r["rating"], r["moi"])
    return out, src


def panel_label(p):
    codes = [d for d in p["disorders"] if re.match(r"^R\d+$", d)]
    return (f"{'GE' if p['source'] == 'ge' else 'AU'} {p['id']} {p['panel']} v{p['version']}"
            + (f" ({', '.join(codes)})" if codes else ""))


def select_panels(panels, spec):
    """'R169, ge:486, au:3149, Hereditary ataxia' -> (panel keys, tokens that matched nothing). A test code (R169)
    selects the Genomics England panels that list it; ge:/au: give a panel id; anything else is an exact panel name
    or a disorder name a panel lists (case-insensitive)."""
    keys, missing = [], []
    for tok in [x.strip() for x in re.split(r"[,;]", spec or "") if x.strip()]:
        m = re.match(r"^(ge|au)[:\s]*(\d+)$", tok, re.I)
        if m:
            hit = [k for k in panels if k == (m.group(1).lower(), m.group(2))]
        elif re.match(r"^R\d+$", tok, re.I):
            hit = [k for k, p in panels.items() if tok.upper() in p["disorders"]]
        else:  # a panel name, or a disorder name the panel lists
            hit = [k for k, p in panels.items() if p["panel"].lower() == tok.lower()
                   or tok.lower() in (d.lower() for d in p["disorders"])]
        keys += [k for k in sorted(hit) if k not in keys]
        if not hit:
            missing.append(tok)
    return keys, missing


def gene_phenotype_share(pheno):
    """gene -> fraction of the patient's phenotype information (HPO terms weighted by information content) that the
    gene's annotations explain."""
    tot = sum(pheno.ic.get(t, 0.0) for t in pheno.terms)
    if not tot:
        return {}
    return {g: sum(pheno.ic.get(t, 0.0) for t in ts) / tot for g, ts in pheno.gene_terms.items()}


def suggest_panels(panels, pheno, top=5, method=None):
    """Panels ranked by how well their green genes explain the patient's HPO terms -> [(score, key, genes)]."""
    share = gene_phenotype_share(pheno)
    if not share:
        return []
    method = method or PANEL_SUGGEST
    out = []
    for k, p in panels.items():
        green = [g for g, (r, _m) in p["genes"].items() if r == "green"]
        if not green or is_superpanel(p):
            continue
        s = sorted((share.get(g, 0.0) for g in green), reverse=True)
        if not s[0]:
            continue
        score = {"max": s[0], "max_sum": s[0], "sum": sum(s), "sum_sqrt": sum(s) / math.sqrt(len(green)),
                 "sum_log": sum(s) / math.log(len(green) + math.e),
                 "share": sum(1 for x in s if x >= 0.5) / len(green)}[method]
        genes = sorted((g for g in green if share.get(g, 0) >= 0.25), key=lambda g: -share[g])
        out.append((score, k, genes, sum(s) if method == "max_sum" else 0.0))
    out.sort(key=lambda x: (-x[0], -x[3], len(panels[x[1]]["genes"]), x[1]))
    return [x[:3] for x in out[:top]]


def panel_tag(gene):
    """HTML tag for a gene's rating in the applied panels."""
    hits = PANEL.get(gene)
    if not PANEL and not hits:
        return ""
    if not hits:
        return tag("not in panel", "t-amb")
    best = min(hits, key=lambda x: {"green": 0, "amber": 1, "red": 2}.get(x[1], 3))
    return tag(f"panel: {best[1]}", "t-grn" if best[1] == "green" else "t-amb" if best[1] == "amber" else "")


def panel_section(R, panels, src, keys, missing, suggestions, pheno, gene_cov, diag_review, cands, carrier, hidden,
                  scope):
    """Gene panels: the applied panels with their green-gene coverage and findings, and panels suggested by the
    patient's HPO terms."""
    if not panels:
        return
    R.h("<h2>Gene panels</h2>")
    R.h(f"<p class='small'>PanelApp snapshot: {esc(src)}; {len(panels)} panels. Green = diagnostic-grade gene-disease "
        "evidence, amber = moderate, red = low (PanelApp ratings). Non-commercial use, with acknowledgement of Genomics "
        "England PanelApp and PanelApp Australia.</p>")
    if missing:
        R.h(f"<div class='box warn'>Panels not found in the snapshot: {esc(', '.join(missing))}.</div>")
    if keys:
        rows = []
        for k in keys:
            p = panels[k]
            n = collections.Counter(r for r, _m in p["genes"].values())
            green = [g for g, (r, _m) in p["genes"].items() if r == "green"]
            cov = [(g, gene_cov[g][1] / gene_cov[g][0]) for g in green if g in gene_cov and gene_cov[g][0]]
            low = sorted(g for g, f in cov if f < 0.95)
            rows.append([esc(panel_label(p)) + (f"<br><span class='small'>signed off v{esc(p['signed_off'])}</span>"
                                                if p["signed_off"] else ""),
                         f"{n['green']} / {n['amber']} / {n['red']}",
                         (f"{len(cov) - len(low)} of {len(cov)} green genes &ge; 95% at &ge; 20x"
                          + (f"<br><span class='small'>below: {esc(', '.join(low[:30]))}"
                             + (" ..." if len(low) > 30 else "") + "</span>" if low else ""))
                         if cov else "coverage not given"])
        R.h("<h3>Applied panels</h3>")
        R.table(["Panel", "Genes green / amber / red", "Coverage of the green genes (coding bases)"], rows)
        inp = [(v, "diagnostic or review") for v, _w in diag_review] + [(c[1], "candidate") for c in cands] \
            + [(v, "carrier") for v in carrier]
        rows = [[var_cell(v), esc(kind), esc(panel_text(v.gene))] for v, kind in inp if PANEL.get(v.gene)]
        R.h(f"<p>Findings in panel genes: <b>{len(rows)}</b> of {len(inp)} "
            + ("(primary findings outside the panels are not listed: scope <i>restrict</i>)" if scope == "restrict"
               else "(findings outside the panels stay listed, marked <i>not in panel</i>)") + ".</p>")
        if rows:
            R.table(["Variant", "Finding", "Panels"], rows)
        if scope == "restrict" and any(hidden.values()):
            R.h("<p class='small'>Not listed because outside the panels (genes): " + "; ".join(
                f"{esc(k)}: {esc(', '.join(v[:15]))}" + (" ..." if len(v) > 15 else "")
                for k, v in hidden.items() if v) + ". Secondary findings, carrier status and pharmacogenomics are "
                "reported regardless of the panels.</p>")
        for k in keys:
            R.rows.append(("panel_applied", None, (panels[k]["panel"], panel_label(panels[k]),
                                                    f"{len(panels[k]['genes'])} genes")))
    else:
        R.h("<p class='none'>No panel applied (give panel ids, e.g. a test code such as R169, or ge:ID / au:ID).</p>")
    if suggestions:
        R.h("<h3>Panels suggested by the patient's phenotype</h3><p class='small'>Panels other than superpanels "
            f"(PanelApp type Super Panel, or more than {PANEL_SUGGEST_MAX_GENES} green genes), ranked by the share of the patient's HPO phenotype (terms weighted "
            "by information content) that their best-matching green gene explains, ties broken by the sum over their "
            f"green genes ({esc(PANEL_SUGGEST)}). Genes listed explain at least a quarter of it. In simulated patients "
            "the right panel was first for 89% (five terms) and 56% (two general terms) (README section 7). A "
            "suggestion, not a selection: the panel is chosen by the requesting clinician; broad superpanels are not "
            "suggested but can be applied.</p>")
        R.table(["Panel", "Score", "Green genes matching the phenotype"],
                [[esc(panel_label(panels[k])), f"{sc:.3f}", esc(", ".join(gs[:12]) + (" ..." if len(gs) > 12 else ""))]
                 for sc, k, gs in suggestions])
        for sc, k, _gs in suggestions:
            R.rows.append(("panel_suggested", None, (panels[k]["panel"], panel_label(panels[k]), f"score {sc:.3f}")))


def panel_text(gene):
    hits = PANEL.get(gene)
    if not PANEL:
        return ""
    return "; ".join(f"{r} in {lab}" for lab, r, _m in hits) if hits else "not in the applied panels"


# HPO clinical-course terms (aspect C) and inheritance terms (aspect I) used in phenotype.hpoa.
HPO_ONSET = {"HP:0030674": "antenatal", "HP:0011460": "embryonal", "HP:0011461": "fetal", "HP:0034199": "first trimester",
             "HP:0034198": "second trimester", "HP:0034197": "third trimester", "HP:0003577": "congenital",
             "HP:0003623": "neonatal", "HP:0003593": "infantile", "HP:0011463": "childhood", "HP:0003621": "juvenile",
             "HP:0011462": "young adult", "HP:0025708": "early young adult", "HP:0025709": "intermediate young adult",
             "HP:0025710": "late young adult", "HP:0003581": "adult", "HP:0003596": "middle age", "HP:0003584": "late"}
HPO_COURSE = {"HP:0003676": "progressive", "HP:0003677": "slowly progressive", "HP:0003811": "neonatal death",
              "HP:0001522": "death in infancy", "HP:0003819": "death in childhood", "HP:0003826": "stillbirth"}
HPO_INHERITANCE = {"HP:0000006": "AD", "HP:0000007": "AR", "HP:0001417": "XL", "HP:0001419": "XLR",
                   "HP:0001423": "XLD", "HP:0001427": "mitochondrial", "HP:0001450": "Y-linked",
                   "HP:0001426": "multifactorial", "HP:0010982": "polygenic", "HP:0010984": "digenic",
                   "HP:0001442": "somatic mosaicism", "HP:0003745": "sporadic"}


HPO_MOI = {"AD": "AD", "AR": "AR", "XL": "XL", "XLR": "XL", "XLD": "XL"}  # HPO inheritance -> the report's model


def load_hpoa(path):
    """HPO disease annotations (phenotype.hpoa): disease -> {name, onset, course, inheritance, n_features}."""
    out = {}
    if not path:
        return out
    with opener(path) as f:
        ix = None
        for line in f:
            if line.startswith("#"):
                continue
            t = line.rstrip("\n").split("\t")
            if ix is None:
                ix = {h: i for i, h in enumerate(t)}
                if "database_id" not in ix:
                    raise SystemExit("phenotype.hpoa lacks the database_id column")
                continue
            if len(t) < len(ix) - 1:
                continue
            d = out.setdefault(t[ix["database_id"]], {"name": t[ix["disease_name"]], "onset": [], "course": [],
                                                      "inheritance": [], "n_features": 0})
            hp, aspect = t[ix["hpo_id"]], t[ix["aspect"]]
            if t[ix["qualifier"]] == "NOT":
                continue
            if aspect == "P":
                d["n_features"] += 1
            elif aspect == "C" and hp in HPO_ONSET and HPO_ONSET[hp] not in d["onset"]:
                d["onset"].append(HPO_ONSET[hp])
            elif aspect == "C" and hp in HPO_COURSE and HPO_COURSE[hp] not in d["course"]:
                d["course"].append(HPO_COURSE[hp])
            elif aspect == "I" and hp in HPO_INHERITANCE and HPO_INHERITANCE[hp] not in d["inheritance"]:
                d["inheritance"].append(HPO_INHERITANCE[hp])
    return out


def load_gencc_disputed(path):
    """gene -> [(disease, classification, submitter)] for Disputed/Refuted/No Known Disease Relationship assertions."""
    out = collections.defaultdict(list)
    if not path:
        return out
    with opener(path) as f:
        header = f.readline().rstrip("\n").split("\t")
        ix = {h.strip('"'): i for i, h in enumerate(header)}
        for line in f:
            t = [x.strip('"') for x in line.rstrip("\n").split("\t")]
            if len(t) < len(header) - 3:
                continue
            cls = t[ix["classification_title"]]
            if cls in ("Disputed Evidence", "Refuted Evidence", "No Known Disease Relationship"):
                out[t[ix["gene_symbol"]]].append((t[ix["disease_title"]], cls, t[ix["submitter_title"]]))
    return out


# ClinGen dosage sensitivity scores (Riggs et al. 2020).
DOSAGE_TEXT = {3: "sufficient evidence", 2: "some evidence", 1: "little evidence", 0: "no evidence",
               30: "autosomal recessive gene", 40: "dosage sensitivity unlikely"}


def load_dosage(path):
    """ClinGen gene curation list (ClinGen_gene_curation_list_GRCh38.tsv): gene -> (HI score, TS score)."""
    out = {}
    if not path:
        return out
    with opener(path) as f:
        ix = None
        for line in f:
            t = line.rstrip("\n").split("\t")
            if line.startswith("#Gene Symbol") or (ix is None and t[0] == "Gene Symbol"):
                ix = {h.lstrip("#"): i for i, h in enumerate(t)}
                continue
            if line.startswith("#") or ix is None or len(t) < len(ix) - 5:
                continue
            hi = t[ix["Haploinsufficiency Score"]]
            ts = t[ix["Triplosensitivity Score"]]
            out[t[ix["Gene Symbol"]]] = (int(hi) if hi.lstrip("-").isdigit() else None,
                                         int(ts) if ts.lstrip("-").isdigit() else None)
    return out


def load_clinvar_protein(path):
    """Protein-level ClinVar table (data/build_clinvar_protein.py): (gene, residue) -> [(ref_aa, alt_aa, class, stars,
    variation_id, chrom, pos, ref, alt)], class P (pathogenic/likely pathogenic) or B (benign/likely benign)."""
    out = collections.defaultdict(list)
    if not path:
        return out
    with opener(path) as f:
        for line in f:
            if line.startswith("#"):
                continue
            t = line.rstrip("\n").split("\t")
            if len(t) < 11 or not t[1].isdigit():
                continue
            out[(t[0], int(t[1]))].append((t[2], t[3], t[4], int(t[5]) if t[5].isdigit() else 0, t[6],
                                           norm_chrom(t[7]), int(t[8]) if t[8].isdigit() else 0, t[9], t[10]))
    return out


# PP2: missense variants in a gene where they are a common cause of disease (README, item 42)
GENE_MISSENSE = {}  # gene -> {(chrom, pos, ref, alt): class P or B}, ClinVar missense variants with >= 1 star
PP2_MODE = "share"  # "z": missense Z > PP2_MIN_Z; "share": P/LP share >= PP2_SHARE; "either"; "z_only": Z alone, no ClinVar
PP2_MIN_Z = 3.09
PP2_MIN_PATHOGENIC = 3  # P/LP missense variants the gene needs in every mode but z_only
PP2_SHARE = 0.4


def gene_missense(cvp):
    out = collections.defaultdict(dict)
    for (gene, _res), xs in cvp.items():
        for x in xs:
            if x[3] >= 1:
                out[gene][x[5:9]] = x[2]
    return out


def missense_counts(v, gene):
    """(P/LP, B/LB) ClinVar missense variants of the gene, without the variant itself."""
    cl = [c for k, c in GENE_MISSENSE.get(gene, {}).items() if k != (v.chrom, v.pos, v.ref, v.alt)]
    return cl.count("P"), cl.count("B")


def pp2(v, gene, constraint):
    """ACMG PP2: a missense variant in a gene with little benign missense variation where missense variants are a common
    cause of disease. Without the ClinVar residue table only the gnomAD missense Z is known."""
    z = constraint.get(gene, (None, None, None))[2]
    high_z = z is not None and z > PP2_MIN_Z
    if PP2_MODE == "z_only" or not GENE_MISSENSE:
        return high_z
    p, b = missense_counts(v, gene)
    if p < PP2_MIN_PATHOGENIC:
        return False
    share = p / (p + b) >= PP2_SHARE
    return {"z": high_z, "share": share, "either": high_z or share}[PP2_MODE]


# BP1: missense variants in a gene where loss of function causes the disease and missense variants rarely do (item 46)
# Shown, not scored: on held-out ClinVar B/LB classified LB/B rose by 2.7 points, and the rule fixed beforehand asked for 3
BP1_SCORED = False
BP1_SHARE = 0.1  # highest P/LP share among the gene's classified ClinVar missense variants
BP1_MIN_CLASSIFIED = 10


def bp1(v, gene, codes, lof_gene):
    """ACMG BP1. A gene whose expert panel lists BP1 follows the panel: every missense variant (PALB2) or none."""
    if not GENE_MISSENSE or is_lof(v, gene) or (v.sai is not None and v.sai >= 0.2) \
            or {c.split("_")[0] for c in codes} & {"PS1", "PM5", "PM1"}:
        return False
    listed = [sp for sp in VCEP.get(gene, ()) if "BP1" in sp["codes"]]
    if listed:
        return any(sp.get("bp1_all_missense") for sp in listed)
    p, b = missense_counts(v, gene)
    return lof_gene and p + b >= BP1_MIN_CLASSIFIED and p / (p + b) <= BP1_SHARE


def bp1_text(v, gene, codes, lof_gene):
    """Why BP1 could be used for this missense variant, in words, or None. Shown, not scored."""
    if not is_missense(v, gene) or "PP2" in codes or not bp1(v, gene, codes, lof_gene):
        return None
    end = "ACMG BP1, benign supporting, could be considered (not scored)"
    if any("BP1" in sp["codes"] for sp in VCEP.get(gene, ())):
        return f"the expert panel of {gene} gives BP1 to every missense variant: {end}"
    p, b = missense_counts(v, gene)
    return f"{f'only {p}' if p else 'none'} of {p + b} classified ClinVar missense variants of {gene} are pathogenic: {end}"


PM5_STRONG = "any"  # PM5_Strong with >= 2 other P/LP changes of the residue (item 45): None, "any", or "no_benign" there
PM1_CODE = "PM1"  # Moderate (ROADMAP item 44); "PM1_Supporting" before release 0.58
PM1_MIN_PATHOGENIC = 3  # pathogenic ClinVar missense variants at other residues within the window for PM1
PROTEIN_CHANGE = re.compile(r"^p\.([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2})$")


def protein_evidence(v, gene, cvp, window=5):
    """ACMG PS1 / PM5 from ClinVar missense variants at the same residue, and the ClinVar missense density around it.

    PS1: the same amino-acid change, by a different nucleotide change, is pathogenic/likely pathogenic (>= 1 star) and
    neither variant is predicted to affect splicing (SpliceAI < 0.2 for this one). PM5: a different missense change at
    the same residue is pathogenic/likely pathogenic (>= 1 star). Residues are compared only where the reference amino
    acid matches, i.e. where SnpEff's transcript and ClinVar's RefSeq transcript are numbered alike.
    Returns (codes, notes)."""
    if not cvp or not is_missense(v, gene):
        return [], []
    a = ann_for_gene(v, gene)
    m = PROTEIN_CHANGE.match(a[10]) if a and len(a) > 10 else None
    if not m:
        return [], []
    ref_aa, res, alt_aa = m.group(1), int(m.group(2)), m.group(3)
    here = cvp.get((gene, res), [])
    if here and not any(x[0] == ref_aa for x in here):
        return [], [f"ClinVar residue {res} is {here[0][0]}, not {ref_aa}: transcripts numbered differently"]
    codes, notes = [], []
    same = [x for x in here if x[1] == alt_aa and x[2] == "P" and x[3] >= 1 and (x[5], x[6], x[7], x[8]) != (v.chrom, v.pos, v.ref, v.alt)]
    if same and (v.sai is None or v.sai < 0.2):
        codes.append("PS1")
        notes.append(f"same change p.{ref_aa}{res}{alt_aa} pathogenic in ClinVar (VCV{int(same[0][4]):09d})")
    other = sorted({x[1] for x in here if x[1] != alt_aa and x[2] == "P" and x[3] >= 1})
    if other:
        benign_here = any(x[2] == "B" and x[3] >= 1 for x in here)
        strong = len(other) >= 2 and "PS1" not in codes and (
            PM5_STRONG == "any" or (PM5_STRONG == "no_benign" and not benign_here))
        codes.append("PM5_Strong" if strong else "PM5")
        notes.append(f"other pathogenic missense at residue {res}: " + ", ".join(f"p.{ref_aa}{res}{x}" for x in other))
    benign_same = [x for x in here if x[1] == alt_aa and x[2] == "B" and x[3] >= 1]
    if benign_same:
        notes.append(f"same amino-acid change benign in ClinVar (VCV{int(benign_same[0][4]):09d})")
    n_p = n_b = n_p_near = 0
    for r in range(res - window, res + window + 1):
        for x in cvp.get((gene, r), []):
            if x[3] >= 1:
                n_p += x[2] == "P"
                n_b += x[2] == "B"
                n_p_near += x[2] == "P" and r != res
    if n_p_near >= PM1_MIN_PATHOGENIC and n_b == 0:
        # PM1 (mutational hot spot): pathogenic missense at other residues nearby and no benign one; the
        # variant's own residue is left to PS1/PM5 so that the same ClinVar entries are not counted twice
        codes.append(PM1_CODE)
    if n_p >= 3:
        notes.append(f"ClinVar missense within {window} residues: {n_p} pathogenic, {n_b} benign"
                     + (" (pathogenic cluster)" if n_b == 0 else ""))
    return codes, notes


# ----------------------------------------------------------------------------------- read-backed phase
CIGAR = re.compile(r"(\d+)([MIDNSHP=X])")


def read_alleles(start, cigar, seq, variants):
    """For one aligned read: variant key -> 'alt' / 'ref' / None (not covered or unclear). SNVs are read from the
    aligned base; indels from an insertion/deletion of the right length right after the VCF anchor base."""
    aligned = {}   # ref pos -> read base
    ins = {}       # ref pos of the base before the insertion -> inserted length
    dels = {}      # first deleted ref pos -> deleted length
    rpos, qpos = start, 0
    for n, op in CIGAR.findall(cigar):
        n = int(n)
        if op in "M=X":
            for i in range(n):
                aligned[rpos + i] = seq[qpos + i]
            rpos += n
            qpos += n
        elif op == "I":
            ins[rpos - 1] = n
            qpos += n
        elif op in "DN":
            dels[rpos] = n
            rpos += n
        elif op == "S":
            qpos += n
    out = {}
    for v in variants:
        if len(v.ref) == 1 and len(v.alt) == 1:
            b = aligned.get(v.pos)
            out[v.key()] = None if b is None else ("alt" if b == v.alt else ("ref" if b == v.ref else None))
            continue
        span = range(v.pos, v.pos + max(len(v.ref), 2))
        if not all(p in aligned or p in dels or any(d <= p < d + dels[d] for d in dels) for p in span):
            out[v.key()] = None
            continue
        if len(v.ref) > len(v.alt):
            hit = dels.get(v.pos + 1) == len(v.ref) - len(v.alt)
        else:
            hit = ins.get(v.pos) == len(v.alt) - len(v.ref)
        clean = not any(v.pos <= p <= v.pos + len(v.ref) for p in list(ins) + list(dels))
        out[v.key()] = "alt" if hit else ("ref" if clean else None)
    return out


def fragment_alleles(bam, prefix, vs):
    """[{variant key: 'alt' | 'ref' | 'conflict'}] of the read pairs (MAPQ >= 20, no duplicates) over the variants."""
    lo, hi = min(v.pos for v in vs), max(v.pos for v in vs)
    sam = run_samtools(["view", "-F", "3852", "-q", "20", bam, f"{prefix}{vs[0].chrom}:{lo}-{hi + 1}"])
    per = collections.defaultdict(dict)
    for line in sam.splitlines():
        t = line.split("\t")
        if len(t) < 10 or t[5] == "*":
            continue
        for k, s in read_alleles(int(t[3]), t[5], t[9], vs).items():
            if s is None:
                continue
            per[t[0]][k] = "conflict" if per[t[0]].get(k, s) != s else s
    return list(per.values())


def joint_reads(bam, prefix, vs):
    """Read pairs that carry all the variants."""
    try:
        return sum(all(d.get(v.key()) == "alt" for v in vs) for d in fragment_alleles(bam, prefix, vs))
    except (Exception, SystemExit):
        return 0


def phase_pair(bam, prefix, v1, v2, max_distance=1000):
    """Read-backed phase of two heterozygous variants: ('trans'|'cis'|'unclear'|'too far apart', reads cis, reads trans).
    A read or read pair that covers both positions supports cis (alt-alt or ref-ref) or trans (alt-ref or ref-alt)."""
    if v1.chrom != v2.chrom or abs(v1.pos - v2.pos) > max_distance:
        return "too far apart", 0, 0
    try:
        per = fragment_alleles(bam, prefix, (v1, v2))
    except (Exception, SystemExit):
        return "unclear", 0, 0
    cis = trans = 0
    for d in per:
        a, b = d.get(v1.key()), d.get(v2.key())
        if a in ("alt", "ref") and b in ("alt", "ref"):
            if a == b:
                cis += 1
            else:
                trans += 1
    if cis + trans >= 4 and trans >= 0.9 * (cis + trans):
        return "trans", cis, trans
    if cis + trans >= 4 and cis >= 0.9 * (cis + trans):
        return "cis", cis, trans
    return "unclear", cis, trans


def combined(v, x=None):
    """The combined change of read_together was applied to v (with x: and x is part of it); False when it was only noted."""
    return v.joint.startswith("read ") and (x is None or f"{x.chrom}:{x.pos} {x.ref}>{x.alt}" in v.joint)


JOINT_READS = 4  # read pairs that must carry all the changes; the call's QUAL does not matter then
JOINT_EFFECT = {"stop gained": ("stop_gained", "HIGH"), "stop avoided": ("missense_variant", "MODERATE"),
                "changed": ("missense_variant", "MODERATE"), "unchanged protein": ("synonymous_variant", "LOW"),
                "frame restored": ("protein_altering_variant", "MODERATE")}
IMPACT_RANK = {"HIGH": 0, "MODERATE": 1, "LOW": 2}


def read_together(variants, fasta, prefix, bam, bprefix):
    """Variants that must be read together (codon.py): two changes of one codon, or two indels that restore the frame, on
    the same chromosome copy (homozygous, or shown by the reads). Each gets the combined protein change in its
    annotations, so that every later rule (loss of function, ClinVar protein evidence, candidates) sees the real one;
    its single-variant scores (AlphaMissense, REVEL, CADD) no longer apply and are removed. Not changed, only noted: a
    group that fewer than JOINT_READS read pairs show together (without aligned reads: one with a low-quality call), and a
    homozygous variant whose partner is on one copy only (unless each copy has its own partner).
    Returns (rows [(variants, result, gene, hgvs_p, amino acids alone, changed?)], counts)."""
    members = [m for v in variants for a in v.anns
               for m in [codon.member(v, v.chrom, v.pos, v.ref, v.alt, a)] if m]
    groups = codon.find_groups(members)
    counts = collections.Counter()
    if not fasta or not groups:
        return [], counts
    want = sorted({(g[0].chrom, max(1, g[0].pos - 20), g[-1].pos + len(g[-1].ref) + 20) for _k, g in groups})
    seqs = {}
    for i in range(0, len(want), 200):
        cur = None
        for line in run_samtools(["faidx", fasta] + [f"{prefix}{c}:{a}-{b}" for c, a, b in want[i:i + 200]]).splitlines():
            if line.startswith(">"):
                cur = line[1:].split()[0][len(prefix):]
                seqs[cur] = []
            else:
                seqs[cur].append(line.strip())
    seqs = {k: "".join(x) for k, x in seqs.items()}
    phases = {}

    def pair(a, b):
        k = tuple(sorted((a.v.key(), b.v.key())))
        if k not in phases:
            phases[k] = phase_pair(bam, bprefix, a.v, b.v)[0] if bam else "unclear"
        return phases[k]
    rows, seen, support, half = [], {}, {}, collections.defaultdict(dict)

    def shown(vs):
        k = tuple(v.key() for v in vs)
        if k not in support:
            support[k] = (joint_reads(bam, bprefix, vs) >= JOINT_READS if bam else
                          all((v.qual is None or v.qual >= 30) and (v.dp is None or v.dp >= 10) for v in vs))
        return support[k]
    for kind, g in groups:
        name = f"{g[0].chrom}:{max(1, g[0].pos - 20)}-{g[-1].pos + len(g[-1].ref) + 20}"
        base = int(name.split(":")[1].split("-")[0])

        def fetch(_c, a, b, seq=seqs.get(name, ""), base=base):
            return seq[a - base:b - base + 1]
        sets = codon.cis_sets(g, lambda m: m.v.zyg == "hom", pair)
        if not sets:
            het = [m for m in g if m.v.zyg != "hom"]
            unclear = any(pair(a, b) not in ("cis", "trans") for i, a in enumerate(het) for b in het[i + 1:])
            k = tuple(m.v.key() for m in g)
            if k not in seen:
                seen[k] = None
                counts["phase unclear" if unclear else "on different copies"] += 1
            continue
        for ms, zyg in sets:
            c = codon.combine(kind, ms, fetch)
            k = tuple(m.v.key() for m in ms)
            res = c["result"] if c else "not rebuilt"
            main = any(m.tx == m.v.feature for m in ms)
            if k not in seen or (main and not seen[k]):
                seen[k] = main
                counts[res] += 1
            if not c or res in ("same", "still truncated"):
                continue
            low = not shown([m.v for m in ms])
            effect, impact = JOINT_EFFECT[res]
            for m in ms:
                if low:
                    continue
                if m.v.zyg == "hom" and zyg == "het":
                    # the other copy carries it alone, unless a different allele of the partner's site is there
                    x = half[m.v.key(), m.tx]
                    x.update({(y.pos, y.v.key()): res for y in ms if y.v.zyg != "hom"})
                    if not (len(x) > len({pos for pos, _k in x}) and set(x.values()) <= {"frame restored"}):
                        continue
                if is_missense(m.v, m.gene):
                    m.v.joint_rank = max(m.v.joint_rank, CODE_RANK.get(missense_code(m.v, gene=m.gene), 0))
                for a in m.v.anns:
                    if a[6] == m.tx and a[0] == m.v.alt:
                        a[1], a[2], a[10] = effect, impact, c["hgvs_p"]
                m.v.am = m.v.revel = m.v.cadd = None
            if main or not any(x[0] == [m.v for m in ms] for x in rows):
                rows = [x for x in rows if x[0] != [m.v for m in ms]]
                rows.append(([m.v for m in ms], res, ms[0].gene, c["hgvs_p"], [m.hgvs_p for m in ms], not low))
    for vs, res, _g, p, alone, changed in rows:
        for v in vs:
            other = ", ".join(f"{x.chrom}:{x.pos} {x.ref}>{x.alt}" for x in vs if x is not v)
            v.joint = (f"{'read' if changed else 'possibly to be read'} together with {other} on the same chromosome copy: "
                       + ("the reading frame is restored" if res == "frame restored" else f"{p}, {res}")
                       + f" (alone {alone[vs.index(v)]})" + ("" if changed else "; too few reads show both, so not applied"))
            v.anns.sort(key=lambda a: IMPACT_RANK.get(a[2], 3))
            apply_main_annotation(v)
    return rows, counts


def skip_text(v):
    """The predicted exon skip of a canonical splice-site variant in words, or None. Shown, not scored."""
    if not v.skip or not any(e in (v.effect or "") for e in ("splice_acceptor", "splice_donor")):
        return None
    kind, lost = v.skip
    what = {"nmd": "reading frame lost, NMD predicted",
            "frameshift": f"reading frame lost near the end, NMD not predicted, {100 * (lost or 0):.0f} % of the protein changed or lost",
            "inframe": f"reading frame kept or NMD not predicted, {100 * (lost or 0):.0f} % of the protein lost",
            "start": "the exon with the start codon"}.get(kind)
    return f"if the exon next to the site is skipped: {what} (prediction, not scored)" if what else None


# PS1 for splicing (splice_ps1.py). False: the known variant is shown, not scored: on held-out ClinVar P/LP recall rose by
# 4.4 percentage points against the 5 required beforehand (ROADMAP item 40, README 7)
PS1_SPLICE = False


def splice_known_text(v):
    """The known pathogenic variant of the same splice site with the same predicted event in words, or None."""
    if not v.ps1_splice:
        return None
    code, c, gene = v.ps1_splice
    cls = {"P": "pathogenic", "LP": "likely pathogenic"}[c["cls"]]
    where = "at the same base" if c["pos"] == v.pos else f"at the same splice site of {gene}"
    return (f"known {cls} variant {where} with the same predicted effect ({c['type']}): {c['chrom']}-{c['pos']}-{c['ref']}-"
            f"{c['alt']} (ClinVar {c['vid']}, {c['stars']} star{'s' if c['stars'] != 1 else ''}); "
            f"ClinGen allows {code} for this" + ("" if PS1_SPLICE else " (not scored)"))


def splice_ps1_evidence(variants, table, models_path):
    """Sets v.ps1_splice for SNVs in a splice motif outside +-1,2 with a ClinVar P/LP comparison variant of the same
    predicted event (splice_ps1.py; ROADMAP item 40). Exonic variants only when synonymous. Returns counts per code."""
    counts = collections.Counter()
    if not table or not models_path:
        return counts
    todo = [v for v in variants if len(v.ref) == 1 == len(v.alt) and (v.sai or 0) >= splice_ps1.MIN_DELTA]
    mot = splice_ps1.motifs(utr.load_models(models_path).values(), {(v.chrom, v.pos) for v in todo})
    for v in todo:
        here = mot.get((v.chrom, v.pos))
        if not here:
            continue
        for gene in {m[0].split(":")[0] for m in here}:
            mine = [m for m in here if m[0].split(":")[0] == gene]
            a = ann_for_gene(v, gene)
            eff = a[1] if a else ""
            if any(m[2] for m in mine) and ("synonymous_variant" not in eff or "missense" in eff):
                continue
            code, row = splice_ps1.ps1(v.chrom, v.pos, v.ref, v.alt,
                                       splice_ps1.event(v.info.get("SpliceAI"), v.alt, v.pos), mine, table)
            if code and (not v.ps1_splice or splice_ps1.RANK[code] > splice_ps1.RANK[v.ps1_splice[0]]):
                v.ps1_splice = (code, row, gene)
        if v.ps1_splice:
            counts[v.ps1_splice[0]] += 1
    return counts


def splice_skips(variants, models_path, fasta, prefix):
    """Sets v.skip = (kind, share of the protein lost) for canonical splice-site variants of MANE Select transcripts
    (effect.exon_skip; ROADMAP item 39). Returns counts per kind."""
    counts = collections.Counter()
    if not models_path or not fasta:
        return counts
    models = utr.load_models(models_path)
    by_gene = {tx.gene: tx for tx in models.values()}
    todo = []
    for v in variants:
        if len(v.ref) != 1 or len(v.alt) != 1:
            continue
        for a in v.anns:
            if a[0] == v.alt and ("splice_acceptor" in a[1] or "splice_donor" in a[1]):
                tx = models.get(a[6].split(".")[0]) or by_gene.get(a[3])
                if tx is not None:
                    todo.append((v, tx))
                break
    regions = sorted({(tx.chrom, a, b) for _v, tx in todo for a, b in tx.exons})
    seqs = {}
    for i in range(0, len(regions), 300):
        cur = None
        for line in run_samtools(["faidx", fasta] + [f"{prefix}{c}:{a}-{b}" for c, a, b in regions[i:i + 300]]).splitlines():
            if line.startswith(">"):
                cur = line[1:].split()[0][len(prefix):]
                seqs[cur] = []
            else:
                seqs[cur].append(line.strip().upper())
    seqs = {k: "".join(x) for k, x in seqs.items()}
    coding = {}
    for v, tx in todo:
        try:
            c = coding.get(tx.id) or coding.setdefault(tx.id, effect.Coding(tx, lambda ch, a, b: seqs.get(f"{ch}:{a}-{b}", "")))
            sk = effect.exon_skip(c, v.pos)
        except (IndexError, KeyError, TypeError):
            continue
        if sk:
            v.skip = sk
            counts[sk[0]] += 1
    return counts


UTR_LR = "likelihood ratio 9.9 in ClinVar tuning, 11.1 held out (README 7)"


def upstream_atgs(variants, models_path, fasta, prefix):
    """5'UTR variants of MANE Select transcripts: what they do to upstream ATGs (utr.py). Sets v.utr and, when marked
    (an ATG reading out of frame into the protein's start gained, or lost), a flag in build(). Returns counts."""
    counts = collections.Counter()
    if not models_path or not fasta:
        return counts
    models = utr.load_models(models_path)
    todo = []
    for v in variants:
        for a in v.anns:
            if "5_prime_UTR" in a[1] and a[0] == v.alt and a[6].split(".")[0] in models:
                todo.append((v, models[a[6].split(".")[0]]))
                break
    regions = sorted({(tx.chrom, a, b) for _v, tx in todo for a, b in tx.exons})
    seqs = {}
    for i in range(0, len(regions), 300):
        cur = None
        for line in run_samtools(["faidx", fasta] + [f"{prefix}{c}:{a}-{b}" for c, a, b in regions[i:i + 300]]).splitlines():
            if line.startswith(">"):
                cur = line[1:].split()[0][len(prefix):]
                seqs[cur] = []
            else:
                seqs[cur].append(line.strip().upper())
    seqs = {k: "".join(x) for k, x in seqs.items()}

    def fetch(c, a, b):
        return seqs.get(f"{c}:{a}-{b}", "")
    for v, tx in todo:
        try:
            res = utr.annotate(tx, fetch, v.pos, v.ref, v.alt)
        except (IndexError, KeyError):
            res = None
        if res is None:
            counts["outside the 5′UTR exons"] += 1
            continue
        v.utr = (tx.id, res)
        counts["checked"] += 1
        if res["changes"]:
            counts["upstream ATG changed"] += 1
        if res["marked"]:
            counts["marked"] += 1
    return counts


# The other copy of a gene with one pathogenic recessive allele (ROADMAP item 61): what may lie on it
OTHER_COPY_RULE = "A"  # "A": every rare protein, splice-region or start change; "B": without missense that scores BP4 >= Moderate
OTHER_COPY_EFFECTS = LOF_EFFECTS + ("missense_variant", "inframe_insertion", "inframe_deletion", "protein_altering_variant",
                                    "initiator_codon_variant", "start_lost", "stop_lost", "splice_region_variant",
                                    "5_prime_UTR_premature_start_codon_gain_variant")
OTHER_COPY_COVERED = 0.95  # below this share of the coding bases at 20x the summary names the unread part


def may_hit_other_copy(v, gene, max_af):
    """A rare variant of the gene that could be a second disease allele; benign in ClinVar is out, uncertain stays."""
    a = ann_for_gene(v, gene)
    if a is None or (freq(v) is not None and freq(v) >= max_af):
        return False
    c = (v.clnsig or "").lower()
    if "benign" in c and "conflicting" not in c:
        return False
    if not (any(e in a[1] for e in OTHER_COPY_EFFECTS) or utr_candidate(v)
            or (v.sai is not None and v.sai >= 0.2 and (not v.sai_gene or v.sai_gene == gene))):
        return False
    if OTHER_COPY_RULE == "B" and "missense_variant" in a[1] and "splice" not in a[1] \
            and BP4_RANK.get(missense_code(v, gene=gene), 0) >= 2 and not (v.sai is not None and v.sai >= 0.2):
        return False
    return True


def utr_candidate(v):
    return bool(v.utr and v.utr[1]["marked"])


def phase_text(ph):
    state, cis, trans = ph
    if state == "trans":
        return f"in trans (read-backed: {trans} of {cis + trans} read pairs)"
    if state == "cis":
        return f"in cis on the same allele (read-backed: {cis} of {cis + trans} read pairs)"
    if state == "too far apart":
        return "phase unknown (too far apart for read-backed phasing; test the parents)"
    return f"phase unknown (read-backed phasing unclear: {cis} cis, {trans} trans read pairs; test the parents)"


def load_roh(path):
    segs = []
    if not path:
        return segs
    with opener(path) as f:
        for line in f:
            t = line.rstrip("\n").split("\t")
            if t and t[0] == "RG" and len(t) >= 8:
                segs.append((norm_chrom(t[2]), int(t[3]), int(t[4]), int(t[5]), int(t[6]), fnum(t[7])))
    return segs


def load_thresholds(path):
    """mosdepth thresholds BED -> list of (chrom, start, end, name, {threshold: bases})."""
    rows = []
    if not path:
        return rows
    with opener(path) as f:
        header = None
        for line in f:
            t = line.rstrip("\n").split("\t")
            if line.startswith("#"):
                header = t
                continue
            if len(t) < 5:
                continue
            cols = header[4:] if header else [f"{i}X" for i in range(len(t) - 4)]
            rows.append((norm_chrom(t[0]), int(t[1]), int(t[2]), t[3],
                         {c.upper(): int(x) for c, x in zip(cols, t[4:])}))
    return rows


def load_mosdepth_summary(path):
    out = {}
    if not path:
        return out
    with opener(path) as f:
        header = f.readline().rstrip("\n").split("\t")
        for line in f:
            t = line.rstrip("\n").split("\t")
            if len(t) >= 4:
                rec = dict(zip(header, t))
                out[rec.get("chrom", t[0])] = rec
    return out


def run_samtools(args):
    r = subprocess.run(["samtools"] + args, capture_output=True, text=True)
    if r.returncode != 0:
        raise SystemExit(f"samtools {' '.join(args[:2])} failed: {r.stderr.strip()[:500]}")
    return r.stdout


def bam_prefix(bam, default):
    """'chr' or '' as the BAM header names chromosome 1; the VCF's own prefix when the header says neither (a DRAGEN
    BAM uses chr1 although the VCF was renamed to Ensembl names)."""
    if not bam:
        return default
    for line in run_samtools(["view", "-H", bam]).splitlines():
        if line.startswith("@SQ"):
            sn = next((f[3:] for f in line.split("\t") if f.startswith("SN:")), "")
            if sn in ("chr1", "1"):
                return "chr" if sn == "chr1" else ""
    return default


def site_depths(bam, sites, prefix):
    """Read depth (MAPQ >= 20, base quality >= 20, duplicates excluded) at single positions."""
    out = {}
    for chrom, pos in sites:
        d = 0
        for line in run_samtools(["depth", "-a", "-Q", "20", "-q", "20", "-r", f"{prefix}{chrom}:{pos}-{pos}",
                                  bam]).splitlines():
            t = line.split("\t")
            if len(t) >= 3 and int(t[1]) == pos:
                d = int(t[2])
        out[(chrom, pos)] = d
    return out


def reference_contexts(fasta, prefix, variants, flank=20):
    """Reference sequence around each variant: {key: (seq, offset of POS in seq)}."""
    regions, keys = [], []
    for v in variants:
        start = max(1, v.pos - flank)
        regions.append(f"{prefix}{v.chrom}:{start}-{v.pos + len(v.ref) + flank}")
        keys.append((v.key(), v.pos - start))
    out = {}
    for i in range(0, len(regions), 200):
        seqs, cur = [], None
        for line in run_samtools(["faidx", fasta] + regions[i:i + 200]).splitlines():
            if line.startswith(">"):
                if cur is not None:
                    seqs.append("".join(cur).upper())
                cur = []
            else:
                cur.append(line.strip())
        if cur is not None:
            seqs.append("".join(cur).upper())
        for (k, off), s in zip(keys[i:i + 200], seqs):
            out[k] = (s, off)
    return out


def repeat_flag(seq, off, ref_len):
    """Homopolymer (>= 6) or short tandem repeat (unit 2-4, >= 4 copies) at or next to the variant."""
    best_h, base = 0, ""
    for i in range(max(0, off - 1), min(len(seq), off + max(ref_len, 1) + 1)):
        j, k = i, i
        while j > 0 and seq[j - 1] == seq[i]:
            j -= 1
        while k + 1 < len(seq) and seq[k + 1] == seq[i]:
            k += 1
        if k - j + 1 > best_h:
            best_h, base = k - j + 1, seq[i]
    if best_h >= 6:
        return f"homopolymer ({base} x{best_h})"
    for u in (2, 3, 4):
        for s in range(max(0, off - 3 * u), off + 1):
            unit = seq[s:s + u]
            if len(unit) < u or len(set(unit)) == 1:
                continue
            n = 1
            while seq[s + n * u:s + (n + 1) * u] == unit:
                n += 1
            if n >= 4 and s <= off <= s + n * u:
                return f"tandem repeat (({unit}) x{n})"
    return None


# ------------------------------------------------------------------------------------- analyses
def sample_qc(variants, contigs, msum, target_cov):
    snv = [v for v in variants if len(v.ref) == 1 and len(v.alt) == 1]
    indel = [v for v in variants if not (len(v.ref) == 1 and len(v.alt) == 1)]
    ts = sum(1 for v in snv if {v.ref, v.alt} in ({"A", "G"}, {"C", "T"}))
    tv = len(snv) - ts
    auto = [v for v in snv if v.chrom not in ("X", "Y", "MT")]
    het = sum(1 for v in auto if v.zyg == "het")
    hom = len(auto) - het
    abs_ = sorted(v.ab for v in auto if v.zyg == "het" and v.ab is not None and (v.dp or 0) >= 20)
    qc = {
        "variants": len(variants), "snv": len(snv), "indel": len(indel),
        "tstv": ts / tv if tv else None, "het_hom": het / hom if hom else None,
        "het_ab_median": abs_[len(abs_) // 2] if abs_ else None,
        "het_ab_low": (sum(1 for a in abs_ if a < 0.3) / len(abs_)) if abs_ else None,
    }
    # sex: chrX non-PAR heterozygosity and (if available) X/Y coverage relative to autosomes
    xs = [v for v in snv if v.chrom == "X" and not any(a <= v.pos <= b for a, b in PAR_GRCH38)
          and (v.qual or 0) >= 30 and (v.dp or 0) >= 15]
    xhet = sum(1 for v in xs if v.zyg == "het")
    qc["x_snvs"] = len(xs)
    qc["x_het_frac"] = xhet / len(xs) if xs else None
    auto_cov = x_cov = y_cov = None
    if msum:
        def mean_of(keys):
            for k in keys:
                if k in msum:
                    return fnum(msum[k].get("mean"))
            return None
        auto_cov = mean_of(["total_region", "total"])
        x_cov = mean_of(["X_region", "chrX_region"])
        y_cov = mean_of(["Y_region", "chrY_region"])
        qc["mean_target_cov"] = auto_cov
    qc["x_ratio"] = (x_cov / auto_cov) if (x_cov and auto_cov) else None
    qc["y_ratio"] = (y_cov / auto_cov) if (y_cov is not None and auto_cov) else None
    votes = []
    if qc["x_het_frac"] is not None and len(xs) >= 20:
        # GIAB IDT exomes (QC-passed calls): males 0.13-0.16, females >= 0.6 (off-target X calls make males > 0.1)
        votes.append("male" if qc["x_het_frac"] < 0.25 else ("female" if qc["x_het_frac"] > 0.4 else "?"))
    if qc["y_ratio"] is not None:
        votes.append("male" if qc["y_ratio"] > 0.1 else ("female" if qc["y_ratio"] < 0.02 else "?"))
    if votes and all(x == votes[0] for x in votes) and votes[0] != "?":
        qc["sex"] = votes[0]
    elif votes:
        qc["sex"] = "inconclusive (" + ", ".join(votes) + ")"
    else:
        qc["sex"] = "not determined"
    if target_cov:
        tot = sum(r[2] - r[1] for r in target_cov)
        for thr in ("10X", "20X", "30X"):
            if thr in target_cov[0][4]:
                qc[f"pct_{thr}"] = 100.0 * sum(r[4][thr] for r in target_cov) / tot if tot else None
    return qc


def variant_flags(v):
    f = []
    if v.dp is not None and v.dp < 20:
        f.append(f"low depth ({v.dp}x)")
    if v.zyg == "het" and v.ab is not None and (v.ab < 0.25 or v.ab > 0.75):
        f.append(f"allele balance {v.ab:.2f}")
    if v.zyg == "hom" and v.ab is not None and v.ab < 0.85:
        f.append(f"hom call with alt fraction {v.ab:.2f}")
    if v.qual is not None and v.qual < 50:
        f.append(f"QUAL {v.qual:.0f}")
    if len(v.ref) != len(v.alt):
        f.append("indel")
    g = v.gene or ""
    if g.startswith("HLA-") or g.startswith("KIR") or g in POLYMORPHIC_GENES:
        f.append("difficult/polymorphic region")
    elif g in PARALOG_GENES:
        f.append("segmental duplication / pseudogene: short-read calls unreliable")
    return f + gnomad_caveats(v)


def lof_mechanism(gene, moi, constraint, dosage):
    """Is loss of function a known disease mechanism? Recessive or X-linked inheritance, ClinGen haploinsufficiency
    score 3 or 2, or a LoF-intolerant gene (LOEUF < 0.6) unless ClinGen scores haploinsufficiency as unlikely (40)."""
    hi = dosage.get(gene, (None, None))[0]
    if hi != 3 and lof_not_mechanism(gene):
        return False  # curated diseases are gain-of-function / dominant-negative only (G2P, Orphanet)
    if "AR" in moi or "XL" in moi or hi in (2, 3):
        return True
    loeuf = constraint.get(gene, (None, None, None))[0]
    return hi != 40 and loeuf is not None and loeuf < 0.6


def nmd_predicted(v, gene):
    """SnpEff's NMD prediction (INFO/NMD lists the genes whose transcripts are predicted to undergo NMD)."""
    nmd = v.info.get("NMD")
    if nmd in (None, True):
        return nmd is True
    return any(e.strip("()").split("|")[0] == gene for e in str(nmd).split(","))


def nmd_by_exon(a):
    """NMD expected from the exon of the stop (SnpEff field Rank/Total): a premature stop before the penultimate exon
    is > 50 nt upstream of the last exon junction. Stops in the last two exons and single-exon genes are left to the
    protein-fraction rule (the 3' end of the penultimate exon escapes NMD, and the exon boundaries are not in the VCF)."""
    m = re.match(r"(\d+)/(\d+)", a[8]) if len(a) > 8 else None
    return bool(m) and int(m.group(1)) < int(m.group(2)) - 1


def protein_fraction_lost(a):
    """Share of the protein after a truncating variant, from SnpEff's AA.pos / AA.length, or None."""
    m = re.match(r"(\d+)/(\d+)", a[13]) if len(a) > 13 else None
    if not m or int(m.group(2)) == 0:
        return None
    return 1 - int(m.group(1)) / int(m.group(2))


# Canonical splice sites by the predicted exon skip. False: always Very strong, and the skip is shown, not scored: on
# held-out ClinVar the tree cut P/LP recall from 98.9 % to 56.7 % (ROADMAP item 39, README 7)
PVS1_SPLICE_TREE = False


# Truncations that escape NMD, by ClinVar's truncations of the same protein end (truncation.py, ROADMAP item 51).
# "A": Moderate -> Strong with a P/LP one further along and no B/LB one before; "B": and PM5_Supporting where Strong by
# size; "C": and PM5_Supporting where Moderate by size with two P/LP ones further along; None: shown, not scored
TRUNC_MODE = "C"
TRUNC_BENIGN = True  # no PVS1 where a B/LB truncation removes more of the protein


def truncation_evidence(variants, table, models_path):
    """Sets v.trunc for truncating variants in the escape region of a MANE Select transcript that ClinVar's table covers."""
    if not table or not models_path:
        return
    todo = [v for v in variants if any(e in a[1] for a in v.anns for e in ("stop_gained", "frameshift", "start_lost"))]
    names = {a[6].split(".")[0] for v in todo for a in v.anns if len(a) > 6} & set(table)
    models = {i.split(".")[0]: tx for i, tx in utr.load_models(models_path).items() if i.split(".")[0] in names}
    for v in todo:
        a = main_ann(v, v.gene) or v.anns[0]
        tx = models.get(a[6].split(".")[0])
        if tx:
            further, before = (truncation.same_start if "start_lost" in a[1] else truncation.compare)(tx, v.pos, v.ref, v.alt, table)
            v.trunc = (a[6].split(".")[0], further, before) if further or before else None


# Start losses by ClinVar's other changes of the same start codon (ROADMAP item 53). START_MODE: with a P/LP one PVS1_Strong
# and PM5_Supporting; False: shown, not scored: the likelihood ratio's lower limit was 3.5 against the 4.3 required beforehand
START_MODE = False
START_BENIGN = True  # a B/LB one: no PVS1


def start_codes(v, gene, code):
    """The codes of a start loss (code: PVS1_Moderate), with ClinVar's other changes of the start codon."""
    a = main_ann(v, gene) or v.anns[0]
    if not v.trunc or v.trunc[0] != a[6].split(".")[0]:
        return [code]
    _tx, known, benign = v.trunc
    if benign:
        return [] if START_BENIGN else [code]
    if not known or not START_MODE:
        return [code]
    return ["PVS1_Strong"] + ([] if VCEP.get(gene) else ["PM5_Supporting"])


def start_loss(a):
    return "start_lost" in a[1] and not any(e in a[1] for e in ("stop_gained", "frameshift", "splice_"))


def truncation_codes(v, gene, code):
    """The codes of a truncation that escapes NMD (code: its PVS1 strength by size), with ClinVar's further truncations."""
    a = main_ann(v, gene) or v.anns[0]
    if start_loss(a):
        return start_codes(v, gene, code)
    if code not in ("PVS1_Strong", "PVS1_Moderate") or "start_lost" in a[1] or not v.trunc \
            or v.trunc[0] != a[6].split(".")[0]:
        return [code]
    _tx, further, before = v.trunc
    if before:
        return [] if TRUNC_BENIGN else [code]
    if not further or not TRUNC_MODE:
        return [code]
    by_size = code == "PVS1_Strong"
    pm5 = not VCEP.get(gene) and (TRUNC_MODE in ("B", "C") if by_size else TRUNC_MODE == "C" and len(further) >= 2)
    return ["PVS1_Strong"] + (["PM5_Supporting"] if pm5 else [])


def truncation_text(v):
    """What ClinVar knows of the protein end that a truncation escaping NMD removes, in words, or None."""
    if not v.trunc or not v.anns:
        return None
    a = main_ann(v, v.gene) or v.anns[0]
    if start_loss(a) and v.trunc[0] == a[6].split(".")[0]:
        _tx, known, benign = v.trunc
        r = max(benign or known, key=lambda r: r["stars"])
        return (f"another change of the start codon is {'benign' if benign else 'pathogenic'}: {r['chrom']}-{r['pos']}-{r['ref']}-{r['alt']} "
                f"(ClinVar {r['vid']}, {r['stars']} star{'s' if r['stars'] != 1 else ''})"
                + ("" if (START_BENIGN if benign else START_MODE) else " (not scored)")
                + (": PVS1 not given" if benign and START_BENIGN else ""))
    if v.trunc[0] != a[6].split(".")[0] or pvs1_code(v, v.gene) not in ("PVS1_Strong", "PVS1_Moderate") or "start_lost" in a[1]:
        return None
    _tx, further, before = v.trunc
    name = lambda r: f"{r['chrom']}-{r['pos']}-{r['ref']}-{r['alt']} (ClinVar {r['vid']}, {r['stars']} star{'s' if r['stars'] != 1 else ''})"
    one = lambda rs: name(max(rs, key=lambda r: (r["stars"], -abs(r["pos"] - v.pos))))
    if before:
        return (f"NMD not predicted, and a truncation that removes more of the protein is benign: {one(before)}"
                + (f"; but {len(further)} further along {'is' if len(further) == 1 else 'are'} pathogenic" if further else "")
                + (": PVS1 not given" if TRUNC_BENIGN else " (not scored)"))
    return (f"NMD not predicted, but the protein end it removes matters: {len(further)} truncating variant"
            f"{'s' if len(further) != 1 else ''} further along {'are' if len(further) != 1 else 'is'} pathogenic, e.g. {one(further)}"
            + ("" if TRUNC_MODE else " (not scored)"))


def pvs1_code(v, gene):
    """PVS1 strength after the ClinGen SVI decision tree (Abou Tayoun et al., Hum Mutat 2018), the parts that a VCF
    supports: nonsense/frameshift predicted to undergo NMD, exon or transcript loss: Very strong;
    nonsense/frameshift escaping NMD (last exon, end of the penultimate exon) that removes > 10 % of the protein:
    Strong, otherwise Moderate; start loss: Moderate (another in-frame start codon may be used). A canonical splice
    site (+-1,2): Very strong. With PVS1_SPLICE_TREE (tested, not adopted) by the skip of its exon on the MANE Select
    transcript (v.skip, set by splice_skips): NMD predicted: Very strong; the frame kept or NMD escaped: Strong if
    > 10 % of the protein is lost, otherwise Moderate."""
    a = main_ann(v, gene) or v.anns[0]
    eff = a[1]
    skip = getattr(v, "skip", None)
    if PVS1_SPLICE_TREE and skip and ("splice_acceptor" in eff or "splice_donor" in eff) \
            and not any(e in eff for e in ("stop_gained", "frameshift", "start_lost")):
        kind, lost = skip
        if kind in ("frameshift", "inframe"):
            return "PVS1_Strong" if lost > 0.10 else "PVS1_Moderate"
    if start_loss(a):
        return "PVS1_Moderate"
    if ("stop_gained" in eff or "frameshift" in eff) and "splice_" not in eff and not nmd_predicted(v, gene) \
            and not nmd_by_exon(a):
        lost = protein_fraction_lost(a)
        return "PVS1_Strong" if lost is None or lost > 0.10 else "PVS1_Moderate"
    return "PVS1"


# Variants excluded from BA1 by the ClinGen SVI (Ghosh et al., Hum Mutat 2018): common, but pathogenic
BA1_EXCEPTIONS = {("ACAD9", "c.-44_-41dupTAAG"), ("BTD", "c.1330G>C"), ("GJB2", "c.-23+1G>A"), ("GJB2", "c.109G>A"),
                  ("HFE", "c.187C>G"), ("HFE", "c.845G>A"), ("MEFV", "c.1105C>T"), ("MEFV", "c.1223G>A"),
                  ("PIBF1", "c.1214G>A")}
INFRAME_EFFECTS = ("inframe_insertion", "inframe_deletion", "disruptive_inframe_insertion",
                   "disruptive_inframe_deletion", "stop_lost")
BS1_DOMINANT = 1e-3  # BS1 cut-off for genes with only dominant disorders (the report's 'too common for dominant')


AM_RESIDUES = {}  # transcript -> mean AlphaMissense score of each residue (inframe.py)
# (lower, upper) mean score of the affected residues: PM4_Supporting from the lower, PM4 from the upper. A Supporting level
# (0.3-0.4) failed on held-out ClinVar variants (likelihood ratio 1.1), so one cut, tested on further variants (item 41)
PM4_CUTS = (0.4, 0.4)


def pm4_code(a):
    """PM4 of an in-frame change or stop loss (annotation a), at the strength the affected residues support (ROADMAP
    item 41): None where they tolerate change; Moderate where there is no score, and for a stop loss."""
    if not PM4_CUTS or not AM_RESIDUES or "stop_lost" in a[1]:
        return "PM4"
    x = inframe.score(AM_RESIDUES, a[6], a[10])
    if x is None or x >= PM4_CUTS[1]:
        return "PM4"
    return "PM4_Supporting" if x >= PM4_CUTS[0] else None


def inframe_text(v):
    """How well the residues of an in-frame change tolerate change, in words, or None."""
    a = main_ann(v, v.gene) if v.anns else None
    if not a or not PM4_CUTS or "stop_lost" in a[1] or not any(e in a[1] for e in INFRAME_EFFECTS) \
            or is_lof(v, v.gene):  # e.g. a deletion that also removes a splice site: PVS1, not PM4
        return None
    x = inframe.score(AM_RESIDUES, a[6], a[10])
    if x is None:
        return None
    ok = x < PM4_CUTS[0]
    return (f"in-frame change where the protein {'tolerates' if ok else 'does not tolerate'} change well (mean AlphaMissense "
            f"{x:.2f} of the affected and neighbouring residues{': PM4 not given' if ok else ''})")


BS_EXCEPTION = False  # no BS1/BS2 for established recessive variants: tested, not adopted (ROADMAP item 59)


def established_recessive(v, moi):
    """A variant of a recessive gene that ClinVar calls P/LP with two stars or more and without conflict: common carriers
    and homozygotes in gnomAD are expected for it (CFTR F508del), as for the ClinGen exceptions from BA1."""
    return "AR" in moi and is_plp(v) and (v.stars or 0) >= 2


def acmg_evidence(v, gene, moi, constraint, hpo_hit, max_af, dosage=None, protein_codes=()):
    """Automated ACMG/AMP 2015 evidence codes with the ClinGen SVI strength modifications, the subset a single VCF
    with population, predictor and ClinVar-residue data supports (no functional, segregation or case-count evidence).
    v.repeat (set by the caller from the reference sequence) separates PM4 from BP3 for in-frame changes."""
    codes = []
    a = main_ann(v, gene) or (v.anns[0] if v.anns else [""] * 16)
    utr_splice = "splice_" in a[1] and a[9].startswith(("c.-", "c.*"))  # splice site of an intron in a UTR
    if any(e in a[1] for e in LOF_EFFECTS) and not utr_splice and lof_mechanism(gene, moi, constraint, dosage or {}):
        if not pext_low(v, gene):
            codes += pvs1_by_evidence(truncation_codes(v, gene, pvs1_code(v, gene)), v, gene)
        elif PEXT_ACTION == "moderate":
            codes.append("PVS1_Moderate")
    p = freq(v)
    dominant_only = bool(moi) and not ({"AR", "XL"} & moi)
    if (p is None or p < (1e-4 if dominant_only else 1e-3)) and not pm2_uninformative(v):
        codes.append("PM2_supporting")
    if p is not None and p > 0.05 and (gene, a[9]) not in BA1_EXCEPTIONS:
        codes.append("BA1")
    elif p is not None and (p > max_af or (dominant_only and p > BS1_DOMINANT)) and (gene, a[9]) not in BA1_EXCEPTIONS:
        codes.append("BS1")
    if v.nhomalt and v.nhomalt >= 2 and moi == {"AR"} and v.chrom != "X":
        codes.append("BS2_Supporting")  # homozygotes in gnomAD for a recessive disorder (penetrance unknown)
    codes += list(protein_codes)
    if any(e in a[1] for e in INFRAME_EFFECTS) and not is_lof(v, gene):
        c = "BP3" if getattr(v, "repeat", None) and "stop_lost" not in a[1] else pm4_code(a)
        codes += [c] if c else []
    if is_missense(v, gene) and pp2(v, gene, constraint):
        codes.append("PP2")
    elif BP1_SCORED and is_missense(v, gene) and bp1(v, gene, codes, lof_mechanism(gene, moi, constraint, dosage or {})):
        codes.append("BP1")
    if not any(c.startswith("PVS1") for c in codes):  # PP3 is not combined with PVS1
        pc = predictor_codes(v, gene)
        if pc == ["BP4_Supporting"]:
            kind = bp7_kind(a)
            if kind in BP7_PAIR:
                pc = ["BP4_Supporting"] + ([] if bp7_needs_conservation(gene) else ["BP7"])
            elif "synonymous_variant" in a[1] and "synonymous" not in BP7_PAIR:
                pc = ["BP7"]
        codes += pc
        if PS1_SPLICE and v.ps1_splice and v.ps1_splice[2] == gene and any(c.startswith("PP3") for c in pc) \
                and not any(c.startswith("PS1") for c in codes):
            codes.append(v.ps1_splice[0])
    if hpo_hit:
        codes.append("PP4")
    mc = mave_code(v) if MAVE else None
    if mc:
        codes.append(mc)
    if VCEP.get(gene):
        codes, notes = vcep_adjust(gene, codes, p, (gene, a[9]) in BA1_EXCEPTIONS)
        VCEP_NOTES[(v.key(), gene)] = notes
    if BS_EXCEPTION and established_recessive(v, moi):
        codes = [c for c in codes if not c.startswith(("BS1", "BS2"))]
    if "PM5_Strong" in codes:  # the known variants of one stretch of protein are not counted twice
        codes = [c for c in codes if not c.startswith("PM1")]
    return codes


# Points of the ACMG/AMP criteria (Tavtigian et al., Genet Med 2018; Hum Mutat 2020): Supporting 1, Moderate 2,
# Strong 4, Very strong 8, benign criteria negative; BA1 is stand-alone benign
STRENGTH_POINTS = {"supporting": 1, "moderate": 2, "strong": 4, "verystrong": 8}
DEFAULT_STRENGTH = {"PVS": "verystrong", "PS": "strong", "PM": "moderate", "PP": "supporting", "BS": "strong",
                    "BP": "supporting"}
ACMG_CLASSES = [(10, "pathogenic"), (6, "likely pathogenic"), (0, "uncertain significance"), (-6, "likely benign")]


def code_points(code):
    """Points of one evidence code such as PVS1, PM2_supporting or PP3_Strong (None for BA1)."""
    base, _, strength = code.partition("_")
    if base == "BA1":
        return None
    pts = STRENGTH_POINTS[strength.lower().replace("_", "") or DEFAULT_STRENGTH[base[:-1] if base[:3] != "PVS" else "PVS"]]
    return -pts if base.startswith("B") else pts


def acmg_classify(codes):
    """(class, points) from evidence codes by the point system. PM1 and PP3 together count at most 4 points (Strong;
    Pejaver et al. 2022). BA1 alone makes a variant benign; a variant with BA1 and pathogenic codes is not benign."""
    codes = list(dict.fromkeys(codes))
    pts = {c: code_points(c) for c in codes if c != "BA1"}
    pm1 = sum(p for c, p in pts.items() if c.startswith("PM1"))
    pp3 = sum(p for c, p in pts.items() if c.startswith("PP3"))
    total = sum(pts.values()) - max(0, pm1 + pp3 - 4) if pm1 and pp3 else sum(pts.values())
    if "BA1" in codes:
        return ("benign", total) if total <= 0 or not any(p > 0 for p in pts.values()) else ("conflicting (BA1)", total)
    for t, name in ACMG_CLASSES:
        if total >= t:
            return name, total
    return "benign", total


ACMG_ABBR = {"pathogenic": "P", "likely pathogenic": "LP", "uncertain significance": "VUS", "likely benign": "LB",
             "benign": "B", "conflicting (BA1)": "VUS"}


def acmg_tag(cls, pts):
    kind = "t-red" if cls in ("pathogenic", "likely pathogenic") else ("t-grn" if "benign" in cls and "BA1" not in cls else "t-amb")
    return tag(f"{cls[0].upper() + cls[1:]} ({pts:+d})", kind)


# --------------------------------------------------------------------------------------- report
class Report:
    def __init__(self):
        self.parts = []
        self.rows = []  # machine-readable findings
        self.two_hit = {}  # carrier key -> (second allele, its automated class, phase, low-confidence reasons)
        self.leaning_fit = set()  # ClinVar conflicts that lean pathogenic and whose genotype fits the inheritance

    def h(self, s):
        self.parts.append(s)

    def table(self, header, rows, cls=""):
        if not rows:
            self.h('<p class="none">None.</p>')
            return
        self.h(f'<table class="{cls}"><thead><tr>' + "".join(f"<th>{esc(x)}</th>" for x in header)
               + "</tr></thead><tbody>")
        for r in rows:
            self.h("<tr>" + "".join(f"<td>{x}</td>" for x in r) + "</tr>")
        self.h("</tbody></table>")


CSS = """
body{font-family:-apple-system,Segoe UI,Roboto,Helvetica,Arial,sans-serif;margin:24px auto;max-width:1180px;
color:#1d2430;line-height:1.45;padding:0 16px}
h1{font-size:1.6em;margin-bottom:0}h2{font-size:1.25em;border-bottom:2px solid #d8dee8;padding-bottom:4px;
margin-top:2em}h3{font-size:1.05em;margin-bottom:.3em}
.sub{color:#5b6576;margin-top:2px}.box{border:1px solid #d8dee8;border-radius:8px;padding:12px 16px;
background:#f7f9fc;margin:12px 0}.warn{border-color:#e7b85c;background:#fff8e8}.alert{border-color:#d9534f;
background:#fdf1f0}.ok{border-color:#6fb26f;background:#f1f9f1}
table{border-collapse:collapse;width:100%;font-size:.86em;margin:8px 0 14px}th,td{border:1px solid #d8dee8;
padding:4px 6px;vertical-align:top;text-align:left}th{background:#eef2f7}tr:nth-child(even) td{background:#fbfcfe}
.tag{display:inline-block;padding:0 6px;border-radius:9px;font-size:.8em;background:#e6ebf2;margin:1px}
.t-red{background:#f6d3d1}.t-amb{background:#fbe7bf}.t-grn{background:#d7eed7}.t-blu{background:#d6e6f7}
.none{color:#5b6576;font-style:italic}.small{font-size:.84em;color:#5b6576}code{font-size:.92em}
ul.kv{list-style:none;padding:0;columns:2}ul.kv li{margin:2px 0}
@page{size:A4;margin:14mm 12mm 16mm;@bottom-right{content:"page " counter(page) " of " counter(pages);
font-size:8pt;color:#5b6576}}
@media print{body{max-width:none;margin:0;padding:0;font-size:9pt}h2{break-after:avoid;margin-top:1.2em}
h3{break-after:avoid}table{font-size:8pt}tr,.box{break-inside:avoid}thead{display:table-header-group}
a{color:inherit;text-decoration:none}.tag,th,tr:nth-child(even) td,.box{-webkit-print-color-adjust:exact;
print-color-adjust:exact}}
"""


def tag(text, kind=""):
    return f'<span class="tag {kind}">{esc(text)}</span>'


# ----------------------------------------------------------------------------------- literature (PubTator3)
LIT_V = {}  # variant key -> (articles, [newest PMIDs]); filled by build() for the reported variants
LIT_G = {}  # gene symbol -> (articles, [(MeSH, disease name, articles)])
AA1 = {"Ala": "A", "Arg": "R", "Asn": "N", "Asp": "D", "Cys": "C", "Gln": "Q", "Glu": "E", "Gly": "G", "His": "H",
       "Ile": "I", "Leu": "L", "Lys": "K", "Met": "M", "Phe": "F", "Pro": "P", "Ser": "S", "Thr": "T", "Trp": "W",
       "Tyr": "Y", "Val": "V", "Ter": "X", "Sec": "U"}


def lit_keys(v, gene=None):
    """PubTator3 keys of a variant: its rsID, gene:p. in tmVar's one-letter form (p.V600E, p.Q435X, p.Q414VfsX25)
    and gene:c. (as SnpEff names it on the main transcript)."""
    g = gene or v.gene
    out = [v.rs] if v.rs and str(v.rs).startswith("rs") else []
    if v.hgvs_p:
        p1 = re.sub("|".join(AA1), lambda m: AA1[m.group(0)], v.hgvs_p).replace("*", "X")
        out.append(f"{g}:{p1 if p1.startswith('p.') else 'p.' + p1}")
    if v.hgvs_c:
        out.append(f"{g}:{v.hgvs_c}")
    return out


def load_literature(path, keys):
    """Rows of pubtator_variants.tsv.gz for the given keys only (the file has millions)."""
    out = {}
    if not path or not keys:
        return out
    with opener(path) as f:
        for line in f:
            k, _sep, rest = line.partition("\t")
            if k in keys:
                n, pm = rest.rstrip("\n").split("\t")[:2]
                out[k] = (int(n), [x for x in pm.split(",") if x])
    return out


def load_lit_genes(path, genes):
    out = {}
    if not path:
        return out
    with opener(path) as f:
        for line in f:
            t = line.rstrip("\n").split("\t")
            if t[0] in genes and len(t) >= 3:
                ds = [tuple(x.split("|")) for x in (t[3].split(";") if len(t) > 3 and t[3] else [])]
                out[t[0]] = (int(t[2]), [(d[0], d[1], int(d[2])) for d in ds if len(d) == 3])
    return out


def lit_text(v):
    n, pm = variant_literature(v)
    return f"{n} article{'s' if n != 1 else ''}; PMID {','.join(pm)}" if n else ""


def gene_lit_html(g):
    if g not in LIT_G:
        return ""
    n, ds = LIT_G[g]
    return (f"{n:,} articles" + ("".join(f"<br><span class='small'>{esc(name or mesh)} ({k})</span>" for mesh, name, k in ds[:3])))


# ============================================================================ tissue expression (GTEx v10)
# Shown next to the ranked genes only: as a ranking penalty (a gene little expressed in the organs of the patient's
# phenotype ranked lower) it did not help in the phenopacket benchmark (tests/expression_eval.py, README section 7):
# the disease gene itself was below 1 TPM in its patient's organs in 2-3 % of patients, and no threshold and penalty
# raised the tuning half's top 1.
EXPR = {}  # gene -> {organ: median TPM, the highest of the organ's GTEx v10 tissues}
EXPR_LOW = 1.0  # TPM: "little expressed" (GTEx adult tissues; developmental expression is not captured)


def load_expression(path, genes):
    out = {}
    if not path:
        return out
    with opener(path) as f:
        organs = None
        for line in f:
            if line.startswith("#gene"):
                organs = line.rstrip("\n").split("\t")[1:]
            elif not line.startswith("#") and organs:
                t = line.rstrip("\n").split("\t")
                if t[0] in genes:
                    out[t[0]] = dict(zip(organs, map(float, t[1:])))
    return out


def load_hpo_organs(path, terms):
    """organs of the patient's HPO terms (data/build_expression.py hpo_organs.tsv)."""
    if not path or not terms:
        return []
    org = set()
    for line in opener(path):
        t = line.rstrip("\n").split("\t")
        if t[0] in terms and len(t) > 1:
            org |= set(t[1].split(","))
    return sorted(org)


def gene_expression(g, organs):
    """(highest TPM in the patient's organs or None, that organ, highest organ overall, its TPM); None without data."""
    e = EXPR.get(g)
    if not e:
        return None
    top = max(e, key=e.get)
    if organs:
        o = max(organs, key=lambda x: e.get(x, 0))
        return e.get(o, 0), o, top, e[top]
    return None, "", top, e[top]


def expression_html(g, organs):
    x = gene_expression(g, organs)
    if not x:
        return ""
    tpm, o, top, ttop = x
    if tpm is None:
        return f"highest: {esc(top)} {ttop:.1f} TPM"
    s = f"{esc(o)} {tpm:.1f} TPM"
    if tpm < EXPR_LOW:
        s = f"<b>low</b> in the patient's organs ({s})"
    return s + (f"<br><span class='small'>highest: {esc(top)} {ttop:.1f}</span>" if top != o else "")


def expression_text(g, organs):
    x = gene_expression(g, organs)
    if not x:
        return ""
    tpm, o, top, ttop = x
    if tpm is None:
        return f"GTEx highest {top} {ttop:.1f} TPM"
    return f"GTEx {o} {tpm:.1f} TPM" + (" (low)" if tpm < EXPR_LOW else "") + (f", highest {top} {ttop:.1f}"
                                                                              if top != o else "")


def variant_literature(v, gene=None):
    """(articles, newest PMIDs) over the variant's keys (rsID and HGVS mentions counted apart, PMIDs merged)."""
    pm = {}
    n = 0
    for k in lit_keys(v, gene):
        if k in LIT_V:
            n = max(n, LIT_V[k][0])
            for x in LIT_V[k][1]:
                pm[x] = 1
    return n, sorted(pm, key=int, reverse=True)[:5]


def lit_html(v, gene=None):
    n, pm = variant_literature(v, gene)
    if not n:
        return ""
    return (f"<br>Literature (PubTator3): {n} article{'s' if n != 1 else ''}: "
            + ", ".join(f"<a href='https://pubmed.ncbi.nlm.nih.gov/{x}/'>PMID {x}</a>" for x in pm[:3]))


def var_cell(v):
    s = f"<b>{esc(v.gene)}</b>" + (" " + panel_tag(v.gene) if PANEL else "") + f"<br><code>{esc(v.hgvs_c)}</code>"
    if v.hgvs_p:
        s += f"<br><code>{esc(v.hgvs_p)}</code>"
    s += f'<br><span class="small">{esc(v.chrom)}:{v.pos} {esc(v.ref)}&gt;{esc(v.alt)}'
    if v.rs:
        s += f" {esc(v.rs)}"
    s += f"<br>{esc(v.feature)}" + (f" ({esc(v.mane)})" if v.mane else "")
    if v.refseq:
        s += f"<br>{esc(v.refseq)}"
    if v.hgvs_g:
        s += f"<br>{esc(v.hgvs_g)}"
    pe = v.pext.get(v.gene) if v.pext else None
    if pe is not None and any(e in (v.effect or "") for e in LOF_EFFECTS):
        s += (f"<br>pext {pe[0]:.2f} (highest tissue {pe[1]:.2f}; gene max {PEXT_MAX.get(v.gene, 0):.2f})"
              + (": little-expressed exon, PVS1 not applied" if pext_low(v, v.gene) else
                 (": little-expressed exon in GTEx" if pe[1] < 0.1 and PEXT_MAX.get(v.gene, 0) >= PEXT_GENE_MIN else "")))
    pf = protein_features(v) if UNIPROT else []
    if pf:
        s += "<br>UniProt " + esc(pf[0][4]) + ": " + "; ".join(
            esc(f"{ty} {note} ({a}-{b})" if a != b else f"{ty} {note}".strip()) for a, b, ty, note, _acc in pf[:3])
    s += lit_html(v)
    s += "</span>"
    return s


def seen_uncalled_section(R, path, bam, bprefix, called, moi_of, fasta=None, fprefix=""):
    """ClinVar's known disease alleles that the reads show but the call list lacks. called: [(chrom, pos, ref, alt)]."""
    if not path or not bam:
        return
    known = unread.load_alleles(path)
    if not known:
        return
    found, one_strand = unread.uncalled(known, called, bam, bprefix)
    found.sort(key=lambda x: (-known[x[0]][1], x[0]))
    R.h("<h3>Known disease variants in the reads that were not called</h3>"
        f"<p class='small'>At {len(known):,} known variants (ClinVar pathogenic or likely pathogenic, at least one star, up to 50 bp, all "
        f"genes) the reads were searched for exactly the known change. Listed: at least {unread.SEEN_READS} reads and "
        f"{100 * unread.SEEN_SHARE:.0f}% of the reads carry it, and the call list has no variant at these bases, because there are too few "
        "reads, the call was of low quality or the position lies outside the targets. <b>These are hints, not calls: confirm "
        "before use.</b> They have no ACMG class and count in no other section. Left out: "
        f"{one_strand} seen in reads of one strand only while at least {unread.AGAINST} reads of the other strand do not show it, "
        "the mark of an artefact of the assay.</p>")
    if not found:
        R.h("<p class='none'>None.</p>")
        return
    seq = {}
    if fasta:
        for (c, p, r, _a), _n, _d in found:
            t = "".join(run_samtools(["faidx", fasta, f"{fprefix}{c}:{max(1, p - 20)}-{p + len(r) + 20}"]).split("\n")[1:]).upper()
            seq[(c, p, r)] = repeat_flag(t, p - max(1, p - 20), len(r))
    rows = []
    for (c, p, r, a), n, d in found:
        genes, stars, vid, name = known[(c, p, r, a)]
        g = ",".join(genes)
        moi = "/".join(sorted(set().union(*(moi_of(x) for x in genes))))
        note = "; ".join(x for x in (
            f"inheritance {moi}" if moi else "",
            f"{seq[(c, p, r)]}: read errors are frequent here" if seq.get((c, p, r)) else "",
            "the gene has a near-identical copy: the reads may come from it" if set(genes) & PARALOG_GENES else "") if x)
        rows.append([f"<b>{esc(g)}</b>", f"{esc(c)}:{p} {esc(r)}&gt;{esc(a)}<br>{esc(name)}", f"{'&#9733;' * stars}, ClinVar {esc(vid)}",
                     f"{n} of {d}", esc(note)])
        R.rows.append(("known_variant_in_reads", None, (g, f"{c}:{p} {r}>{a}, {n} of {d} reads", "; ".join(x for x in (
            name, f"ClinVar pathogenic or likely pathogenic ({stars} star{'s' if stars > 1 else ''}, {vid})", "not in the call list", note,
            "confirm") if x))))
    R.table(["Gene", "Variant", "ClinVar", "Reads with it", "Notes"], rows)


def unread_section(R, groups, path, bam, bprefix):
    """Known disease variants at positions with fewer than unread.MIN_READS reads. groups: {gene: why it matters}."""
    if not path:
        return
    R.h("<h3>Known disease variants this exome could not read</h3>")
    if not bam:
        R.h("<p class='none'>Not assessed: the aligned reads were not given.</p>")
        return
    sites = unread.load(path, groups)
    rows = unread.summary(sites, unread.depths(bam, {(s.chrom, s.pos) for ss in sites.values() for s in ss}, bprefix))
    known = sum(len(ss) for ss in sites.values())
    miss = sum(r[2] for r in rows)
    R.unread = (known, miss, rows)
    R.h(f"<p class='small'>ClinVar pathogenic and likely pathogenic variants (at least one star, up to 50 bp) in the clinically "
        f"relevant genes, at positions with fewer than {unread.MIN_READS} usable reads: <b>{miss:,} of {known:,}</b>. A variant "
        "there would not have been found (none of the truth variants of the GIAB exomes was), so <b>a negative result does not cover "
        f"them</b>. Those more than {unread.FAR} bases from an exon lie outside what an exome is built to read. If a condition of one "
        "of these genes is suspected, the gene needs a separate test.</p>")
    R.table(["Gene", "Why listed", "Unread / known", "of these far from an exon", "Best established unread variants"],
            [[f"<b>{esc(g)}</b>", esc(groups[g]), f"{n:,} / {k:,}", f"{far:,}",
              "<br>".join(f"{esc(s.name)} <span class='small'>({'&#9733;' * s.stars}, ClinVar {esc(s.vid)})</span>" for s in ss[:3])]
             for g, k, n, far, ss in rows[:40]])
    if len(rows) > 40:
        R.h(f"<p class='small'>{len(rows) - 40} more genes in the TSV output.</p>")
    for g, k, n, far, ss in rows:
        R.rows.append(("unread_known_variants", None, (g, f"{n} of {k} known disease variants not read", f"{far} far from an exon; "
                       + "; ".join(s.name for s in ss[:3]))))


def other_copy_section(R, other_copy, var_cell, gt_cell, auto_cell, freq_cell, with_cov):
    """The rare variants and unread bases of a gene with one pathogenic recessive allele, one table row per allele."""
    if not other_copy:
        return
    R.h("<h3>The other copy of these genes</h3><p class='small'>A recessive condition needs both copies of the gene. For "
        "each gene with one pathogenic allele (also those under review in section 1) this lists what else could affect "
        "the other copy: rare variants that change the protein, a splice region or the start, not benign in ClinVar and "
        "not on the same copy as the first; and the share of the coding bases read fewer than 20 times. Most such variants are "
        "harmless: they matter if the person has signs of the condition. An exome also misses deletions of one or two "
        "exons and changes deep in introns.</p>")
    rows = []
    for v, found, cov in other_copy:
        rows.append([f"<b>{esc(v.gene)}</b> {esc(v.hgvs_p or v.hgvs_c)}",
                     "<br>".join(f"{esc(x.hgvs_c)}" + (f" {esc(x.hgvs_p)}" if x.hgvs_p else "")
                                 + f" <span class='small'>({esc(ph)}; gnomAD {esc(fmt_af(freq(x)))}"
                                 + (f"; {esc(predictor_text(x))}" if predictor_text(x) else "")
                                 + (f"; ClinVar {esc(x.clnsig.replace('_', ' '))}" if x.clnsig else "")
                                 + ("; also listed as a finding above" if listed else "")
                                 + ("; low confidence" if low_confidence(x) else "") + ")</span>"
                                 for x, ph, listed in found) or "none found"]
                    + ([f"{100 * (1 - cov[1] / cov[0]):.1f} % ({cov[0] - cov[1]:,} of {cov[0]:,} bases)" if cov else "&mdash;"]
                       if with_cov else []))
        for x, ph, listed in found:
            if not listed:
                R.rows.append(("carrier_second_allele", x, f"{v.gene}: with {v.key()} {v.hgvs_p or v.hgvs_c} (pathogenic, "
                                                           f"recessive); {ph}; effect not established"))
    R.table(["Pathogenic allele", "Other rare variants in the gene"] + (["Coding bases read &lt; 20 times"] if with_cov else []), rows)


def low_confidence(v):
    """Reasons the call itself is unreliable (validated on GIAB HG001/HG002/HG005: every false-positive finding had
    one of these, no confirmed finding did): het alt fraction < 0.25, QUAL < 30, an indel in a homopolymer or
    tandem repeat of >= 8, or a paralogous/hypervariable gene); and an allele on the laboratory's recurrent-artefact
    list."""
    why = []
    if v.zyg == "het" and v.ab is not None and v.ab < 0.25:
        why.append("alt fraction < 0.25")
    if v.qual is not None and v.qual < 30:
        why.append("QUAL < 30")
    if len(v.ref) != len(v.alt):
        for f in v.flags:
            m = re.search(r"x(\d+)\)", f)
            if (f.startswith("homopolymer") or f.startswith("tandem")) and m and int(m.group(1)) >= 8 - (
                    3 if f.startswith("tandem") else 0):
                why.append("indel in a repeat")
    if any(f.startswith(("segmental duplication", "difficult/polymorphic", "REF does not match")) for f in v.flags):
        why.append("paralogous / hypervariable region")
    if any(f.startswith("recurrent artefact") for f in v.flags):
        why.append("recurrent assay artefact")
    return why


def conf_sorted(vs, key=lambda x: x):
    """Confident calls first, keeping the original order within each group."""
    return sorted(vs, key=lambda x: bool(low_confidence(key(x))))


def call_cell(v, sex):
    z = v.zyg
    if v.chrom == "X" and sex == "male" and z == "hom" and not any(a <= v.pos <= b for a, b in PAR_GRCH38):
        z = "hemizygous"
    ad = ",".join(map(str, v.ad)) if v.ad else "."
    s = f"{z}<br><span class='small'>GT {esc(v.gt)} DP {v.dp if v.dp is not None else '.'} AD {ad}"
    if v.ab is not None:
        s += f" (alt {v.ab:.2f})"
    s += "</span>"
    lc = low_confidence(v)
    if lc:
        s += "<br>" + tag("LOW CONFIDENCE: " + ", ".join(lc), "t-red")
    if v.flags:
        s += "<br>" + "".join(tag(f, "t-amb") for f in v.flags)
    return s


def clinvar_cell(v):
    if not v.clnsig:
        return '<span class="small">not in ClinVar</span>' + erepo_cell(v)
    s = esc(v.clnsig.replace("_", " ").replace("|", "; "))
    if "conflicting" in v.clnsig.lower() and (v.info or {}).get("CLNSIGCONF"):
        s += f"<br><span class='small'>submissions: {esc(conflict_text(v))}</span>"
    if v.revstat:
        s += f"<br><span class='small'>{stars_txt(v.stars)} {esc(v.revstat.replace('_', ' ').replace('|', ', '))}</span>"
    s += erepo_cell(v)
    if v.clndn:
        dn = condition_names(v)
        if dn:
            s += f"<br><span class='small'>{esc('; '.join(dn[:4]))}{' ...' if len(dn) > 4 else ''}</span>"
    return s


# Collins et al., Cell 2022: genes with pHaplo >= 0.86 or pTriplo >= 0.94 are as dosage sensitive as the ClinGen
# curated ones (their recommended cut-offs; CC BY 4.0, https://zenodo.org/records/6347673)
COLLINS_HAPLO, COLLINS_TRIPLO = 0.86, 0.94


GNOMAD_CNV_GROUPS = ("afr", "amr", "asj", "eas", "fin", "mid", "nfe", "sas")


def load_gnomad_cnv(path):
    """gnomAD v4.1 exome CNVs (gnomad.v4.1.cnv.all.vcf.gz; rare CNVs of 464,297 exomes) ->
    {(chrom, DEL|DUP): sorted [(start, end, carriers, samples, max group frequency, group)]}."""
    out = collections.defaultdict(list)
    if not path:
        return out
    with opener(path) as f:
        for line in f:
            if line[0] == "#":
                continue
            t = line.split("\t", 8)
            info = dict(kv.split("=", 1) for kv in t[7].split(";") if "=" in kv)
            ty = info.get("SVTYPE")
            if ty not in ("DEL", "DUP") or t[6] not in ("PASS", "."):
                continue
            sc, sn = fnum(info.get("SC")) or 0, fnum(info.get("SN")) or 0
            best, grp = 0.0, ""
            for g in GNOMAD_CNV_GROUPS:
                gs, gn = fnum(info.get(f"SC_{g}")) or 0, fnum(info.get(f"SN_{g}")) or 0
                if gn >= 1000 and gs / gn > best:
                    best, grp = gs / gn, g
            out[(norm_chrom(t[0]), ty)].append((int(t[1]), int(info["END"]), sc, sn, best, grp))
    for k in out:
        out[k].sort()
    return out


def gnomad_cnv_match(c, db, min_overlap=0.5):
    """The gnomAD exome CNV of the same type with the largest carrier count among those overlapping the call
    reciprocally by >= min_overlap, or None."""
    best = None
    for s, e, sc, sn, mx, grp in db.get((c["chrom"], c["type"]), ()):
        if s > c["end"]:
            break
        ov = min(e, c["end"]) - max(s, c["start"])
        if ov <= 0 or ov / (e - s) < min_overlap or ov / max(c["end"] - c["start"], 1) < min_overlap:
            continue
        if best is None or sc > best[2]:
            best = (s, e, sc, sn, mx, grp)
    return best


def load_collins(path):
    """Collins_rCNV_2022.dosage_sensitivity_scores.tsv.gz -> gene -> (pHaplo, pTriplo)."""
    out = {}
    if not path:
        return out
    with opener(path) as f:
        for line in f:
            t = line.rstrip("\n").split("\t")
            if line.startswith("#") or len(t) < 3:
                continue
            out[t[0]] = (fnum(t[1]) or 0.0, fnum(t[2]) or 0.0)
    return out


class Knowledge:
    """Gene- and disease-level knowledge bases given to the report."""

    def __init__(self, gencc=None, disputed=None, pheno=None, hpoa=None, dosage=None, collins=None, gnomad_cnv=None):
        self.gencc = gencc or {}
        self.disputed = disputed or {}
        self.pheno = pheno or Phenotype()
        self.hpoa = hpoa or {}
        self.dosage = dosage or {}
        self.collins = collins or {}
        self.gnomad_cnv = gnomad_cnv or {}


def disease_features(d, info):
    bits = []
    if info.get("onset"):
        order = list(HPO_ONSET.values())
        bits.append("onset " + "/".join(sorted(info["onset"], key=order.index)[:3]))
    if info.get("inheritance"):
        bits.append(", ".join(info["inheritance"]))
    if info.get("course"):
        bits.append(", ".join(info["course"][:2]))
    return "; ".join(bits)


def disease_cell(gene, K, phenotype=True):
    entries = K.gencc.get(gene, [])
    s = ""
    if entries:
        ds, n = gene_diseases(entries)
        several = {(e[0], e[1]): group_modes(gene, e) for e in entries}
        s = "<br>".join(f"{esc(d)} <span class='small'>("
                        + (esc("a group of diseases, " + " or ".join(MOI_NAME.get(x, x) for x in several[(d, m)]))
                           if several.get((d, m)) else esc(m)) + f"; {esc(c)})</span>" for d, m, c in ds)
        if n > len(ds):
            s += f"<br><span class='small'>+{n - len(ds)} more</span>"
    else:
        s = '<span class="small">no established gene-disease association in GenCC</span>' if K.gencc else ""
    for d, cls, sub in K.disputed.get(gene, [])[:2]:
        s += "<br>" + tag(f"{cls.replace(' Evidence', '').lower()}: {d} ({sub})", "t-amb")
    hi, ts = K.dosage.get(gene, (None, None))
    dz = []
    if hi in (1, 2, 3, 30, 40):
        dz.append(f"haploinsufficiency: {DOSAGE_TEXT[hi]}")
    if ts in (2, 3):
        dz.append(f"triplosensitivity: {DOSAGE_TEXT[ts]}")
    if dz:
        s += f"<br><span class='small'>ClinGen {esc('; '.join(dz))}</span>"
    P = K.pheno
    if phenotype and P.gene_terms.get(gene):
        s += "<br>" + "".join(tag(f"phenotype match: {P.names.get(t, t)}", "t-blu") for t in sorted(P.gene_terms[gene]))
        for sc, d, terms in P.best_diseases(gene, 1):
            info = K.hpoa.get(d, {})
            s += (f"<br><span class='small'>best match: <b>{esc(info.get('name', d))}</b> ({esc(d)}): "
                  f"{len(terms)} of {len(P.terms)} terms, {sc:.0%} of the phenotype information"
                  + (f"; {esc(disease_features(d, info))}" if disease_features(d, info) else "") + "</span>")
    elif K.hpoa and P.gene_all.get(gene):
        feats = []
        for d in sorted(P.gene_all[gene], key=lambda d: -K.hpoa.get(d, {}).get("n_features", 0))[:2]:
            info = K.hpoa.get(d)
            if info and disease_features(d, info):
                feats.append(f"{info['name']}: {disease_features(d, info)}")
        if feats:
            s += "<br><span class='small'>HPO: " + esc(" | ".join(feats)) + "</span>"
    return s


def pgx_pheno(gene, alle):
    """CPIC-style genotype and phenotype from allele copy numbers: alle = [(name, rs, function, copies, ...)]."""
    cnt = {a[0]: a[3] for a in alle}
    if any(c is None for c in cnt.values()):
        unk = [k for k, c in cnt.items() if c is None]
        return "indeterminate", "not assessable: " + ", ".join(unk) + " (off-target or low coverage)"
    if gene == "CYP2C19":
        nf = cnt["*2"] + cnt["*3"]
        inc = cnt["*17"]
        dip = "/".join((["*2"] * cnt["*2"] + ["*3"] * cnt["*3"] + ["*17"] * inc + ["*1"] * 2)[:2])
        if nf >= 2:
            return dip, "Poor metabolizer"
        if nf == 1:
            return dip, "Intermediate metabolizer"
        return dip, {0: "Normal metabolizer", 1: "Rapid metabolizer"}.get(inc, "Ultrarapid metabolizer")
    if gene == "CYP2C9":
        score = 2 - 0.5 * cnt["*2"] - 1.0 * cnt["*3"]
        dip = "/".join((["*2"] * cnt["*2"] + ["*3"] * cnt["*3"] + ["*1"] * 2)[:2])
        ph = "Normal metabolizer" if score >= 2 else ("Intermediate metabolizer" if score >= 1 else "Poor metabolizer")
        return dip, f"{ph} (activity score {score:g})"
    if gene == "DPYD":
        losses = sorted([0.0] * (cnt["*2A (c.1905+1G>A)"] + cnt["*13 (c.1679T>G)"]) +
                        [0.5] * (cnt["c.2846A>T"] + cnt["HapB3 (c.1236G>A)"]))
        alleles = [1.0, 1.0]
        for i, val in enumerate(losses[:2]):
            alleles[i] = val
        score = sum(alleles)
        ph = "Normal metabolizer" if score >= 2 else ("Intermediate metabolizer" if score >= 1 else "Poor metabolizer")
        note = " (two variants assumed in trans)" if len(losses) >= 2 else ""
        return f"activity score {score:g}", ph + note
    if gene == "TPMT":
        b, c, two = cnt["*3B (c.460G>A)"], cnt["*3C (c.719A>G)"], cnt["*2 (c.238G>C)"]
        a3 = min(b, c)
        nf = two + a3 + (b - a3) + (c - a3)
        dip = "/".join(((["*3A"] * a3) + ["*2"] * two + ["*3B"] * (b - a3) + ["*3C"] * (c - a3) + ["*1"] * 2)[:2])
        return dip, {0: "Normal metabolizer", 1: "Intermediate metabolizer"}.get(nf, "Possible/Poor metabolizer")
    if gene == "NUDT15":
        n = cnt["*3 (c.415C>T)"]
        return "/".join((["*3"] * n + ["*1"] * 2)[:2]), {0: "Normal metabolizer", 1: "Intermediate metabolizer"}.get(n, "Poor metabolizer")
    if gene == "CYP3A5":
        n = cnt["*3"]
        return "/".join((["*3"] * n + ["*1"] * 2)[:2]), {2: "Poor metabolizer (CYP3A5 non-expresser; the usual genotype outside African ancestry)",
                                                         1: "Intermediate metabolizer", 0: "Normal metabolizer (CYP3A5 expresser)"}[n]
    if gene == "SLCO1B1":
        n = cnt["c.521T>C"]
        return {0: "c.521TT", 1: "c.521TC", 2: "c.521CC"}[n], {0: "Normal function", 1: "Decreased function",
                                                              2: "Poor function"}[n]
    if gene == "VKORC1":
        n = cnt["c.-1639G>A"]
        return {0: "-1639GG", 1: "-1639GA", 2: "-1639AA"}[n], {0: "typical warfarin dose requirement",
                                                              1: "increased warfarin sensitivity",
                                                              2: "high warfarin sensitivity"}[n]
    if gene == "CYP4F2":
        n = cnt["*3"]
        return "/".join((["*3"] * n + ["*1"] * 2)[:2]), "decreased function (slightly higher warfarin dose)" if n else "normal"
    if gene == "CYP2B6":
        n = cnt["c.516G>T (*6/*9)"]
        return {0: "516GG", 1: "516GT", 2: "516TT"}[n], {0: "Normal metabolizer (for this allele)",
                                                        1: "Intermediate metabolizer (likely)",
                                                        2: "Poor metabolizer (likely)"}[n]
    if gene == "UGT1A1":
        n6, n80 = cnt["*6 (c.211G>A)"], cnt["*80 (c.-364C>T, *28 proxy)"]
        dec = n6 + n80
        return f"*6 x{n6}, *80 x{n80}", {0: "Normal metabolizer (likely)", 1: "Intermediate metabolizer (likely)"}.get(dec, "Poor metabolizer (likely; Gilbert genotype)")
    return "", ""


# ----------------------------------------------------------------------------------------------- trio
def decompose(pos, ref, alt):
    """Minimal representation(s) of one ALT, matching the workflow's bcftools norm --atomize where no reference is
    needed: common suffix and prefix trimmed (keeping one anchor base for indels), MNPs split into SNVs."""
    while len(ref) > 1 and len(alt) > 1 and ref[-1] == alt[-1]:
        ref, alt = ref[:-1], alt[:-1]
    while len(ref) > 1 and len(alt) > 1 and ref[0] == alt[0]:
        ref, alt, pos = ref[1:], alt[1:], pos + 1
    if len(ref) == len(alt):
        return [(pos + i, r, a) for i, (r, a) in enumerate(zip(ref, alt)) if r != a]
    return [(pos, ref, alt)]


def load_parent_vcf(path):
    """A parent's calls (any single-sample VCF, raw or filtered): (chrom, pos, ref, alt) -> (zygosity, depth, alt
    fraction, QUAL). Multi-allelic and complex records are split and trimmed like the workflow's normalisation."""
    out = {}
    if not path:
        return out
    with opener(path) as f:
        for line in f:
            if line[0] == "#":
                continue
            t = line.rstrip("\n").split("\t")
            if len(t) < 10:
                continue
            sd = dict(zip(t[8].split(":"), t[9].split(":")))
            gt = re.split(r"[/|]", sd.get("GT", "./."))
            ad = [int(x) if x.isdigit() else 0 for x in sd.get("AD", "").split(",")] if sd.get("AD", ".") not in (".", "") else []
            dp = int(sd["DP"]) if sd.get("DP", ".").isdigit() else (sum(ad) if ad else None)
            for ai, alt in enumerate(t[4].split(","), start=1):
                n = sum(1 for a in gt if a == str(ai))
                if n == 0 or alt in ("*", ".", "<*>", "<NON_REF>"):
                    continue
                zyg = "hom" if n >= 2 or len(gt) == 1 else "het"
                ab = ad[ai] / sum(ad) if ad and len(ad) > ai and sum(ad) else None
                for p, r, a in decompose(int(t[1]), t[3], alt):
                    k = (norm_chrom(t[0]), p, r, a)
                    if k not in out or out[k][0] == "het":
                        out[k] = (zyg, dp, ab, fnum(t[5]))
    return out


def allele_counts(bam, prefix, v):
    """Reads (MAPQ >= 20, duplicates excluded) carrying the ALT and the REF allele of a variant."""
    try:
        sam = run_samtools(["view", "-F", "3844", "-q", "20", bam,
                            f"{prefix}{v.chrom}:{v.pos}-{v.pos + max(len(v.ref), 2)}"])
    except (Exception, SystemExit):
        return None
    alt = ref = 0
    for line in sam.splitlines():
        t = line.split("\t")
        if len(t) < 10 or t[5] == "*":
            continue
        s = read_alleles(int(t[3]), t[5], t[9], (v,))[v.key()]
        alt += s == "alt"
        ref += s == "ref"
    return alt, ref


class Trio:
    """Parental genotypes for the proband's variants (one or both parents; VCF and optionally BAM)."""

    MIN_READS = 15

    def __init__(self, mother_vcf=None, father_vcf=None, mother_bam=None, father_bam=None, prefix="",
                 affected="unknown"):
        self.vcf = {"mother": load_parent_vcf(mother_vcf) if mother_vcf else None,
                    "father": load_parent_vcf(father_vcf) if father_vcf else None}
        self.bam = {"mother": mother_bam, "father": father_bam}
        self.prefix = prefix
        self.affected = affected
        self._counts = {}
        self.qc = {}
        self.parentage_ok = True
        self.parentage_checked = False

    def has(self, who):
        return self.vcf[who] is not None or bool(self.bam[who])

    def present(self):
        return [w for w in ("mother", "father") if self.has(w)]

    def counts(self, who, v):
        k = (who, v.key())
        if k not in self._counts:
            self._counts[k] = allele_counts(self.bam[who], self.prefix, v) if self.bam[who] else None
        return self._counts[k]

    def status(self, who, v, use_reads=True):
        """(state, text): state het | hom | present (reads carry it, not called) | ref (reads) | low (too few reads) |
        absent (not called, coverage unknown) | None (no data for this parent)."""
        if not self.has(who):
            return None, ""
        call = self.vcf[who].get((v.chrom, v.pos, v.ref, v.alt)) if self.vcf[who] is not None else None
        if call:
            zyg, dp, ab, _q = call
            return zyg, f"{zyg}" + (f" (DP {dp}" + (f", alt {ab:.2f}" if ab is not None else "") + ")" if dp else "")
        c = self.counts(who, v) if use_reads else None
        if c:
            alt, ref = c
            n = alt + ref
            if alt >= 2 and alt >= 0.1 * n:
                return "present", f"not called, but {alt} of {n} reads carry it"
            if n < self.MIN_READS:
                return "low", f"not called, only {n} reads"
            return "ref", f"reference, {n} reads" + (f" ({alt} alt read)" if alt else "")
        return "absent", "not called (coverage unknown)"

    def origin(self, v, sex, use_reads=True):
        """(label, text) for a proband variant. Labels: maternal, paternal, both, de novo, possible de novo,
        one parent only, unknown."""
        st = {w: self.status(w, v, use_reads) for w in ("mother", "father")}
        carry = {w for w, (s, _t) in st.items() if s in ("het", "hom", "present")}
        txt = "; ".join(f"{w}: {t}" for w, (s, t) in st.items() if s)
        chrx = v.chrom == "X" and not any(a <= v.pos <= b for a, b in PAR_GRCH38)
        if chrx and sex == "male":  # hemizygous: from the mother
            s = st["mother"][0]
            if "mother" in carry:
                return "maternal", txt
            if s == "ref":
                return "de novo", txt
            return ("possible de novo" if s == "absent" else "unknown"), txt
        if v.zyg == "hom":
            if carry == {"mother", "father"}:
                return "both", txt
            refs = {w for w, (s, _t) in st.items() if s == "ref"}
            if carry and refs:
                return "one parent only", txt
            return "unknown", txt  # a homozygote needs both parents' alleles: one carrier alone says nothing
        if carry == {"mother", "father"}:
            return "both", txt
        if carry == {"mother"}:
            return "maternal", txt
        if carry == {"father"}:
            return "paternal", txt
        states = {s for s, _t in st.values()}
        if len(self.present()) == 2 and states == {"ref"}:
            return "de novo", txt
        if len(self.present()) == 2 and states <= {"ref", "absent", "low"}:
            return "possible de novo", txt
        return "unknown", txt

    def check(self, variants):
        """Parentage / sample-identity check on common autosomal SNVs (gnomAD AF >= 5 %, QUAL >= 30, DP >= 20): the
        share of the proband's homozygous sites where each parent carries the allele, and of heterozygous sites where
        at least one parent does. Calls only (no reads), so missed parental calls lower the rates slightly."""
        hom = {"mother": [0, 0], "father": [0, 0]}
        het = [0, 0]
        for v in variants:
            if v.chrom in ("X", "Y", "MT") or len(v.ref) != 1 or len(v.alt) != 1:
                continue
            if (v.af or 0) < 0.05 or (v.qual or 0) < 30 or (v.dp or 0) < 20:
                continue
            k = (v.chrom, v.pos, v.ref, v.alt)
            has = {w: self.vcf[w] is not None and k in self.vcf[w] for w in ("mother", "father")}
            if v.zyg == "hom":
                for w in ("mother", "father"):
                    if self.vcf[w] is not None:
                        hom[w][0] += has[w]
                        hom[w][1] += 1
            elif all(self.vcf[w] is not None for w in ("mother", "father")):
                het[0] += has["mother"] or has["father"]
                het[1] += 1
        self.qc = {w: (hom[w][0] / hom[w][1] if hom[w][1] else None, hom[w][1]) for w in ("mother", "father")}
        self.qc["het"] = (het[0] / het[1] if het[1] else None, het[1])
        rates = [r for r, n in self.qc.values() if r is not None and n >= 100]
        self.parentage_checked = bool(rates)
        self.parentage_ok = not rates or min(rates) >= 0.9
        return self.qc


def trio_phase(trio, a, b, sex):
    """Phase of two heterozygous proband variants from the parents: 'trans', 'cis' or None."""
    if trio is None or a.zyg != "het" or b.zyg != "het":
        return None
    oa, ob = trio.origin(a, sex)[0], trio.origin(b, sex)[0]
    if {oa, ob} == {"maternal", "paternal"}:
        return "trans"
    if oa == ob and oa in ("maternal", "paternal"):
        return "cis"
    return None


def de_novo_codes(o, pheno_match, pheno_given, parentage_ok=True):
    """ClinGen SVI de novo points for one proband: confirmed de novo with a phenotype consistent with the gene = 1 point
    (PS2_Moderate); assumed de novo = 0.5 (PM6_Supporting). Without phenotype terms the strength cannot be judged."""
    if not pheno_given or not pheno_match or not parentage_ok:
        return []
    return ["PS2_Moderate"] if o == "de novo" else (["PM6_Supporting"] if o == "possible de novo" else [])


# ---------------------------------------------------------------- uniparental disomy and parental origin (trio)
# (chromosome, parent who gave both copies) -> imprinting disorder (Eggermann et al., Clin Epigenetics 2015; Nakka et
# al., Am J Hum Genet 2019)
IMPRINTING_UPD = {
    ("6", "father"): "transient neonatal diabetes mellitus (6q24)",
    ("7", "mother"): "Silver-Russell syndrome",
    ("11", "father"): "Beckwith-Wiedemann syndrome (11p15)",
    ("11", "mother"): "Silver-Russell syndrome (11p15, rare)",
    ("14", "mother"): "Temple syndrome (14q32)",
    ("14", "father"): "Kagami-Ogata syndrome (14q32)",
    ("15", "mother"): "Prader-Willi syndrome",
    ("15", "father"): "Angelman syndrome",
    ("16", "mother"): "growth restriction (often with confined placental trisomy 16)",
    ("20", "father"): "pseudohypoparathyroidism type 1B (20q13)",
    ("20", "mother"): "Mulchandani-Bhoj-Conlin syndrome",
}
UPD_P = (0.3, 0.1)  # exclusion rates of a parent's alleles inside an isodisomy and a heterodisomy (common SNVs)
UPD_MIN_LOD = 10.0  # log10 likelihood ratio of the segment against the genome-wide error rate
UPD_MIN_EXCL = 5   # excluding sites in the segment
UPD_MIN_SPAN = 2_000_000  # UPD spans many genes; shorter runs are inherited deletions or paralogous loci
UPD_CLUSTER_BP = 100_000  # excluding sites within this distance of the previous one count once (HLA, IGH, deletions)
OTHER = {"mother": "father", "father": "mother"}


class Covered:
    """Targets with >= 80 % of bases at >= 20x in the proband (mosdepth thresholds): where a missing call means the
    proband carries no ALT allele."""

    def __init__(self, rows):
        by = collections.defaultdict(list)
        for c, s, e, _n, th in rows:
            if th.get("20X", 0) >= 0.8 * (e - s):
                by[c].append((s, e))
        self.iv = {c: sorted(v) for c, v in by.items()}
        self.starts = {c: [s for s, _e in v] for c, v in self.iv.items()}

    def __contains__(self, cp):
        c, p = cp
        st = self.starts.get(c)
        if not st:
            return False
        i = bisect.bisect_right(st, p - 1) - 1  # 0-based start < p (1-based position)
        return i >= 0 and self.iv[c][i][1] >= p

    def __bool__(self):
        return bool(self.iv)


def upd_chromosomes(sex):
    return [str(i) for i in range(1, 23)] + (["X"] if sex == "female" else [])


def upd_sites(variants, trio, sex, covered=None):
    """Informative common SNVs for parent-of-origin, per chromosome and parent: [(pos, excluded)] where excluded means
    the proband did not get that parent's allele (further excluding sites within UPD_CLUSTER_BP count once): (a) the proband is homozygous for an ALT allele (gnomAD AF >= 1 %)
    that the parent's calls lack; (b) the parent is homozygous for an ALT allele that the proband, covered at >= 20x
    there, does not carry. Calls with QUAL >= 30 and depth >= 20 only; X only for a female proband (outside PAR)."""
    chroms = set(upd_chromosomes(sex))
    sites = collections.defaultdict(list)
    child = {}
    for v in variants:
        if v.chrom in chroms and len(v.ref) == 1 and len(v.alt) == 1:
            child[(v.chrom, v.pos, v.ref, v.alt)] = v
    par = [(10001, 2781479), (155701383, 156030895)]
    for who in ("mother", "father"):
        calls = trio.vcf.get(who)
        if calls is None:
            continue
        for k, v in child.items():  # (a)
            if v.zyg == "hom" and (v.af or 0) >= 0.01 and (v.qual or 0) >= 30 and (v.dp or 0) >= 20:
                if k[0] == "X" and any(a <= k[1] <= b for a, b in par):
                    continue
                sites[(k[0], who)].append((k[1], k not in calls))
        if covered:
            for k, (zyg, dp, _ab, q) in calls.items():  # (b)
                if zyg != "hom" or k[0] not in chroms or len(k[2]) != 1 or len(k[3]) != 1:
                    continue
                if (q or 0) < 30 or (dp or 0) < 20 or (k[0], k[1]) not in covered:
                    continue
                if k[0] == "X" and any(a <= k[1] <= b for a, b in par):
                    continue
                sites[(k[0], who)].append((k[1], k not in child))
    for key, s in sites.items():
        s.sort()
        kept, last = [], -UPD_CLUSTER_BP
        for p, x in s:
            if x and p - last < UPD_CLUSTER_BP:
                continue  # one locus with several Mendelian errors (a deletion, a paralog) counts once
            if x:
                last = p
            kept.append((p, x))
        sites[key] = kept
    return sites


def best_segment(xs, p0, p1s=UPD_P):
    """Maximum-scoring run (Kadane) of a 0/1 exclusion series: (log10 LR, i, j) for xs[i..j], the best over the
    isodisomy and heterodisomy exclusion rates."""
    return max(_kadane(xs, p0, p1) for p1 in p1s)


def _kadane(xs, p0, p1):
    hit, miss = math.log10(p1 / p0), math.log10((1 - p1) / (1 - p0))
    best, cur, start, bi, bj = 0.0, 0.0, 0, 0, -1
    for k, x in enumerate(xs):
        s = hit if x else miss
        if cur <= 0:
            cur, start = s, k
        else:
            cur += s
        if cur > best:
            best, bi, bj = cur, start, k
    return best, bi, bj


def upd_scan(variants, trio, sex, covered=None, cnv_calls=(), roh=()):
    """Uniparental disomy from a trio: per chromosome and parent, the run of informative sites where the proband
    lacks that parent's alleles most often, against that parent's genome-wide (median per-chromosome) rate of such
    Mendelian errors. Returns (segments, rates); each segment is a dict with chrom, start, end, from (the parent who
    gave both copies), missing (the other parent), excluded, sites, lod, het (proband heterozygosity in the segment
    relative to the rest of the genome), kind (isodisomy / heterodisomy / mixed), deletion (a CNV loss call
    covering it), roh_mb."""
    if trio is None or any(trio.vcf.get(w) is None for w in ("mother", "father")):
        return [], {}
    sites = upd_sites(variants, trio, sex, covered)
    rates = {}
    for who in ("mother", "father"):
        per = [sum(x for _p, x in s) / len(s) for (c, w), s in sites.items() if w == who and len(s) >= 50]
        rates[who] = max(statistics.median(per) if per else 0.01, 0.002)
    common = collections.defaultdict(lambda: [0, 0])  # chrom -> [het, all] common SNV calls of the proband
    het_pos = collections.defaultdict(list)
    for v in variants:
        if len(v.ref) == 1 and len(v.alt) == 1 and (v.af or 0) >= 0.01 and (v.qual or 0) >= 30 and (v.dp or 0) >= 20:
            het_pos[v.chrom].append((v.pos, v.zyg == "het"))
    for c in het_pos:
        het_pos[c].sort()
    allhet = [x for c in upd_chromosomes(sex) for _p, x in het_pos.get(c, [])]
    base_het = sum(allhet) / len(allhet) if allhet else None
    segs = []
    for (c, who), s in sites.items():
        lod, i, j = best_segment([x for _p, x in s], rates[who])
        n_ex = sum(x for _p, x in s[i:j + 1]) if j >= i else 0
        start, end = (s[i][0], s[j][0]) if j >= i else (0, 0)
        if lod < UPD_MIN_LOD or n_ex < UPD_MIN_EXCL or end - start < UPD_MIN_SPAN:
            continue
        inside = [x for p, x in het_pos.get(c, []) if start <= p <= end]
        het = (sum(inside) / len(inside) / base_het) if inside and base_het else None
        roh_bp = sum(max(0, min(e, end) - max(b, start)) for rc, b, e, *_ in roh if rc == c)
        iso = roh_bp / max(end - start, 1)
        kind = ("isodisomy" if (het is not None and het < 0.15) or iso > 0.8 else
                "heterodisomy" if (het is None or het > 0.6) and iso < 0.2 else "mixed iso- and heterodisomy")
        dele = [x for x in cnv_calls if x["chrom"] == c and x["type"] == "DEL" and x["confidence"] == "high"
                and min(x["end"], end) - max(x["start"], start) > 0.5 * (end - start)]
        segs.append({"chrom": c, "start": start, "end": end, "from": OTHER[who], "missing": who, "excluded": n_ex,
                     "sites": j - i + 1, "lod": lod, "het": het, "kind": kind, "deletion": dele,
                     "roh_mb": roh_bp / 1e6, "rate": rates[who],
                     "disorder": IMPRINTING_UPD.get((c, OTHER[who]), "")})
    order = {c: n for n, c in enumerate(upd_chromosomes(sex))}
    segs.sort(key=lambda d: (order.get(d["chrom"], 99), d["start"]))
    return segs, rates


def upd_label(d):
    """'maternal isodisomy of chromosome 15 (Prader-Willi syndrome)', with the region for a segment"""
    seg = f" {d['start'] / 1e6:.1f}-{d['end'] / 1e6:.1f} Mb"
    return (f"{'maternal' if d['from'] == 'mother' else 'paternal'} {d['kind']} of chromosome {d['chrom']}{seg}"
            + (f" ({d['disorder']})" if d["disorder"] else "")
            + (" or a deletion of the " + d["missing"] + "'s copy" if d["deletion"] else ""))


def in_segments(v, segs):
    return next((d for d in segs if d["chrom"] == v.chrom and d["start"] <= v.pos <= d["end"]), None)


def gain_origin(variants, trio, chrom):
    """Parent of origin of an extra copy of a chromosome: at SNVs where one parent is homozygous ALT and the other's
    calls lack the ALT, the share of the proband's reads from the mother's allele is ~0.5 with two copies, ~0.67 with
    an extra maternal copy and ~0.33 with an extra paternal one. Returns (median maternal share, sites) or None."""
    if trio is None or any(trio.vcf.get(w) is None for w in ("mother", "father")):
        return None
    fm = []
    for v in variants:
        if v.chrom != chrom or v.zyg != "het" or v.ab is None or (v.dp or 0) < 20 or len(v.ref) != 1 or len(v.alt) != 1:
            continue
        k = (v.chrom, v.pos, v.ref, v.alt)
        m, f = trio.vcf["mother"].get(k), trio.vcf["father"].get(k)
        if m and m[0] == "hom" and not f:
            fm.append(v.ab)
        elif f and f[0] == "hom" and not m:
            fm.append(1 - v.ab)
    return (statistics.median(fm), len(fm)) if len(fm) >= 10 else None


def gain_origin_text(o):
    if o is None:
        return "parent of origin not determined (fewer than 10 informative sites)"
    share, n = o
    who = "maternal" if share >= 0.6 else ("paternal" if share <= 0.4 else "unclear (allele balance near 0.5: "
                                                                            "mosaic, or not a whole-copy gain)")
    return f"extra copy {who} (proband reads from the mother's allele {share:.2f}, {n} sites)"


def x_parents(variants, trio, covered=None):
    """Which parents' X chromosomes the proband carries (outside PAR), from sites where only one parent has the ALT
    and is homozygous (hemizygous in the father): share of such sites where the proband carries it, per parent.
    A typical female carries both (~1, ~1); a male, 45,X or maternal XXY only the mother's; paternal XXY both."""
    if trio is None or any(trio.vcf.get(w) is None for w in ("mother", "father")):
        return {}
    child = {(v.chrom, v.pos, v.ref, v.alt) for v in variants if v.chrom == "X"}
    par = [(10001, 2781479), (155701383, 156030895)]
    out = {}
    for who in ("mother", "father"):
        got = n = 0
        for k, (zyg, dp, _ab, q) in trio.vcf[who].items():
            if k[0] != "X" or zyg != "hom" or len(k[2]) != 1 or len(k[3]) != 1 or (q or 0) < 30 or (dp or 0) < 10:
                continue
            if any(a <= k[1] <= b for a, b in par) or k in trio.vcf[OTHER[who]]:
                continue
            if k in child:
                got += 1
            elif covered and ("X", k[1]) in covered:
                pass
            else:
                continue
            n += 1
        out[who] = (got / n if n else None, n)
    return out


def x_parents_text(xp):
    parts = []
    for who in ("mother", "father"):
        r, n = xp.get(who, (None, 0))
        if r is not None and n >= 10:
            parts.append(f"{'an X from the ' + who if r >= 0.5 else 'no X from the ' + who} ({r:.0%} of {n} sites)")
    return "; ".join(parts) if parts else "not determined (too few informative X sites)"


CLUSTER_TEXT = "3 or more parent-absent changes within 10 bp, typical of reads from a paralogous copy"
NOREF_TEXT = ("no reference reads in a heterozygous call: the other allele is another variant at this locus (a "
              "repeat or complex site the parents' calls may write differently)")


def mosaic_p(v):
    """One-sided binomial P(alt reads <= observed | heterozygous, 50 %) for a heterozygous call, or None."""
    if v.zyg != "het" or v.ab is None or not v.dp:
        return None
    n, k = int(v.dp), int(round(v.ab * v.dp))
    return sum(math.comb(n, i) for i in range(k + 1)) / 2 ** n


def denovo_clusters(screened, span=10, n=3):
    """Variants of the de novo screen (position-sorted) with >= n distinct positions within +/- span bp."""
    out = []
    for i, v in enumerate(screened):
        near = {w.pos for w in screened[max(0, i - 2 * n):i + 2 * n + 1] if w.chrom == v.chrom and abs(w.pos - v.pos) <= span}
        if len(near) >= n:
            out.append(v)
    return out


ORIGIN_TEXT = {"maternal": "inherited from the mother", "paternal": "inherited from the father",
               "both": "both parents carry it", "de novo": "de novo (absent from both parents' reads)",
               "possible de novo": "possibly de novo (not called in either parent; reads missing, too few or not conclusive)",
               "one parent only": "only one parent carries it: deletion of the other allele or uniparental disomy",
               "unknown": "parental origin unknown"}


# ---- copy-number variants (wes_cnv calls from exome read depth)
# immunoglobulin and T-cell receptor loci (GRCh38): somatic V(D)J rearrangement in lymphocytes deletes parts of them,
# so blood- or cell-line-derived DNA can show deletions there that are not germline
SOMATIC_REARRANGING = [("14", 105_586_437, 106_879_844, "IGH"), ("2", 88_857_361, 90_235_368, "IGK"),
                       ("22", 22_026_076, 22_922_913, "IGL"), ("14", 21_621_904, 22_552_132, "TRA/TRD"),
                       ("7", 142_299_011, 142_813_287, "TRB"), ("7", 38_240_024, 38_368_055, "TRG")]
ANEUPLOIDY_NAMES = {"21": "Down syndrome", "18": "Edwards syndrome", "13": "Patau syndrome", "XXY": "Klinefelter syndrome",
                    "X": "Turner syndrome (45,X) or a mosaic", "XXX": "triple X syndrome", "XYY": "47,XYY",
                    "XXYY": "48,XXYY"}
CNV_CLASSES = [(0.99, "pathogenic"), (0.90, "likely pathogenic"), (-0.89, "uncertain significance"),
               (-0.98, "likely benign"), (-99, "benign")]


def load_cnv(path):
    """wes_cnv calls TSV -> (calls, status). status is None when analysed, else the reason it was not."""
    if not path:
        return [], None
    calls, status, cols = [], None, None
    with opener(path) as f:
        for line in f:
            if line.startswith("##"):
                if "not analysed" in line:
                    status = line.split("; ", 1)[1].strip()
                continue
            t = line.rstrip("\n").split("\t")
            if line.startswith("#"):
                cols = [x.lstrip("#") for x in t]
                continue
            if not cols or len(t) < len(cols) - 1:
                continue
            c = dict(zip(cols, t + [""] * (len(cols) - len(t))))
            for k in ("start", "end", "length_bp", "copy_number", "normal_copies", "targets", "panel_carriers"):
                c[k] = int(c[k])
            for k in ("mean_ratio", "log10_bf", "segdup_fraction"):
                c[k] = float(c[k])
            c["chrom"] = norm_chrom(c["chrom"])
            c["gene_exons"] = []
            for g in filter(None, c.get("genes", "").split(",")):
                name, _, frac = g.rpartition(":")
                k, _, n = frac.partition("/")
                if name and k.isdigit() and n.isdigit():
                    c["gene_exons"].append((name, int(k), int(n)))
                else:
                    c["gene_exons"].append((g, 0, 0))
            calls.append(c)
    return calls, status


def load_mito(tsv, js):
    """wes_mito outputs -> (rows as dicts, summary dict)."""
    rows, summ = [], {}
    if tsv:
        with opener(tsv) as f:
            head = f.readline().rstrip("\n").split("\t")
            for line in f:
                t = line.rstrip("\n").split("\t")
                rows.append(dict(zip(head, t + [""] * (len(head) - len(t)))))
    if js:
        with opener(js) as f:
            summ = json.load(f)
    return rows, summ


ANCESTRY_NAMES = {"afr": "African / African American", "amr": "Admixed American", "asj": "Ashkenazi Jewish",
                  "eas": "East Asian", "fin": "Finnish", "mid": "Middle Eastern", "nfe": "non-Finnish European",
                  "sas": "South Asian"}


def ancestry_item(anc):
    """Section 1 line for the genetic ancestry group (wes_ancestry) -> (HTML <li> or "", findings rows)."""
    if not anc:
        return "", []
    props = anc.get("proportions") or {}
    se = anc.get("standard_errors") or {}
    top = sorted(props.items(), key=lambda kv: -kv[1])
    shares = ", ".join(f"{ANCESTRY_NAMES.get(g, g)} {100 * p:.0f}%"
                       + (f" &plusmn; {100 * se[g]:.0f}" if se.get(g) is not None else "")
                       for g, p in top if p >= 0.05)
    g = anc.get("group", "")
    if g == "not assessed":
        return (f"<li>Genetic ancestry group: not assessed <span class='small'>({anc.get('sites_with_reads', 0):,} "
                "ancestry sites with reads; too few)</span></li>"), []
    call = "admixed (no gnomAD group reaches " + f"{100 * anc.get('min_share', 0.5):.0f}%)" if g == "admixed" \
        else ANCESTRY_NAMES.get(g, g)
    if anc.get("named_by") == "related groups":  # no single one of the four reaches the share: do not state one as fact
        call = f"European, Finnish, Ashkenazi or Middle Eastern (closely related groups; closest: {call})"
    li = (f"<li>Genetic ancestry group (closest gnomAD group): <b>{esc(call)}</b> <span class='small'>(wes_ancestry "
          f"{esc(anc.get('version', ''))}; shares {shares}; {anc.get('sites_with_reads', 0):,} common coding SNVs, "
          "gnomAD v4.1 group frequencies. Genetic similarity to reference groups, not ethnicity or nationality; used to "
          "read variant frequencies against the closest group.)</span></li>")
    text = call + "; " + ", ".join(f"{ANCESTRY_NAMES.get(k, k)} {100 * p:.0f}%" for k, p in top if p >= 0.05)
    related = {"asj", "fin", "mid", "nfe"}
    joint = sum(props.get(x, 0) for x in (related if g in related else {g}))
    sure = joint >= 0.9 and anc.get("named_by") != "related groups"  # a person with two origins can still reach the share
    return li, [("ancestry", None, ("gnomAD group", text, "group" if sure else "uncertain"))]


def lineage_items(mito_sum, yh, sex):
    """Section 1 lines for the mtDNA and Y haplogroups (wes_mito --haplogroup, wes_yhaplo) and sex-consistency warnings
    -> (list of HTML <li>, list of warnings, findings rows)."""
    items, warn, rows = [], [], []
    mh = (mito_sum or {}).get("haplogroup") or {}
    if mh.get("status") == "ok":
        items.append(f"<li>mtDNA haplogroup (maternal lineage): <b>{esc(mh['haplogroup'])}</b> "
                     f"<span class='small'>(HaploGrep3, PhyloTree 17 FU 1.2; quality {mh.get('quality', 0):.2f}, "
                     f"{esc(mh.get('confidence', ''))} confidence, {100 * mh.get('covered_fraction', 0):.0f}% of the "
                     "mtDNA covered)</span></li>")
        rows.append(("haplogroup", None, ("mtDNA", mh["haplogroup"], mh.get("confidence", ""))))
    elif mh:
        items.append(f"<li>mtDNA haplogroup: {esc(mh.get('status', ''))}</li>")
    if yh:
        if yh.get("status") == "ok":
            isogg = f"ISOGG {esc(yh['isogg'])}; " if yh.get("isogg") else ""
            items.append(f"<li>Y haplogroup (paternal lineage): <b>{esc(yh['haplogroup'])}</b> "
                         f"<span class='small'>(Yleaf, YFull tree; {isogg}{yh.get('valid_markers', 0):,} informative "
                         f"markers, QC {yh.get('qc_score', 0):.2f}, {esc(yh.get('confidence', ''))} confidence"
                         + (f"; {esc(yh['note'])}" if yh.get("note") else "") + ")</span></li>")
            rows.append(("haplogroup", None, ("Y", yh["haplogroup"], yh.get("confidence", ""))))
            if sex == "female":
                warn.append(f"A Y haplogroup was called ({yh['haplogroup']}, Y/X read ratio {yh.get('y_x_ratio')}) but "
                            "the genetic sex is female: check for a sample mix-up, contamination with male DNA or a "
                            "disorder of sex development.")
        else:
            items.append(f"<li>Y haplogroup: {esc(yh.get('status', ''))}"
                         + (f" <span class='small'>({esc(yh['note'])})</span>" if yh.get("note") else "") + "</li>")
            if sex == "male" and yh.get("status") == "not typed":
                warn.append(f"Genetic sex is male but few reads map to Y (Y/X read ratio {yh.get('y_x_ratio')}): check "
                            "for loss of Y, a 46,XX male (SRY translocation) or a sample problem.")
    if items:
        items.append("<li class='small'>Haplogroups trace one maternal (mtDNA) and one paternal (Y) line only; they do "
                     "not describe a person's ancestry or ethnicity, and are not used in the variant interpretation. In "
                     "a trio the child carries the mother's mtDNA and (a son) the father's Y haplogroup.</li>")
    return items, warn, rows


def kir_section(R, kir):
    """KIR gene content, A/B genotype, B-content group and KIR-HLA ligand pairs (wes_kir), in section 8."""
    R.h("<h3>KIR genes</h3>")
    if not kir:
        R.h("<p class='none'>Not typed: no KIR summary given (wes_kir on the aligned reads).</p>")
        return
    hap = kir.get("haplotypes", {})
    R.h(f"<p class='small'>{esc(kir.get('tool', 'wes_kir'))}, IPD-KIR {esc(kir.get('database', ''))}. Gene content "
        "(present/absent) of the killer-cell immunoglobulin-like receptor genes from the exome reads; alleles at three "
        "digits (protein) are less reliable than the gene content, and copy number is not determined. KIR genotypes "
        "inform haematopoietic cell transplant donor selection and research on infection, pregnancy and autoimmunity; "
        "they are not a diagnosis.</p>")
    if hap.get("genotype") == "not typed":
        R.h("<p class='none'>Not typed: no reads in the KIR region, or no KIR allele database given.</p>")
        return
    present = [g for g in kir.get("genes", []) if g["present"]]
    absent = [g["gene"] for g in kir.get("genes", []) if not g["present"]]
    R.h("<ul class='kv'>"
        f"<li>Genes present ({len(present)}): <b>{esc(', '.join(g['gene'] for g in present))}</b></li>"
        f"<li>Absent: {esc(', '.join(absent) or 'none')}</li>"
        f"<li>Genotype: <b>{esc(hap.get('genotype', ''))}</b> <span class='small'>(AA: only A-haplotype genes; Bx: at "
        "least one B-haplotype gene)</span></li>"
        f"<li>Centromeric / telomeric motifs: {esc(hap.get('centromeric', ''))} / {esc(hap.get('telomeric', ''))}; "
        f"B-content group: <b>{esc(hap.get('b_content_group', ''))}</b>"
        + (f" (score {hap['b_content_score']})" if hap.get("b_content_score") is not None else "")
        + " <span class='small'>(Cooley et al., Blood 2010: Best = Cen-B/B, Better = two or more B motifs, Neutral "
        "otherwise; for unrelated donors of patients with acute myeloid leukaemia)</span></li></ul>")
    if hap.get("note"):
        R.h(f"<div class='box warn'>KIR: {esc(hap['note'])}.</div>")
    R.table(["Gene", "Alleles (three digits)", "T1K quality"],
            [[f"<b>{esc(g['gene'])}</b>", esc(g["alleles"] or "-"), esc(g["quality"])] for g in present])
    lig = kir.get("ligands", [])
    if lig:
        rows = []
        for x in lig:
            st = x["status"]
            rows.append([esc(x["kir"]) + f" <span class='small'>({esc(x['kind'])})</span>", esc(x["ligand"]),
                         tag(st, "t-grn" if st == "pair present" else "") + (
                             f"<br><span class='small'>{esc(', '.join(x['ligand_alleles']))}</span>"
                             if x["ligand_alleles"] else "")])
        R.h("<p class='small'>KIR-HLA ligand pairs (HLA ligand groups from the HLA typing: C1/C2 for HLA-C, Bw4 for "
            "HLA-A/B; only high-confidence HLA alleles). An inhibitory KIR with its ligand licenses NK cells.</p>")
        R.table(["KIR", "HLA ligand", "Status"], rows)
    R.rows.append(("kir_genotype", None, ("KIR", f"{hap.get('genotype', '')}; Cen {hap.get('centromeric', '')}, Tel "
                                                 f"{hap.get('telomeric', '')}; B content {hap.get('b_content_group', '')}",
                                          ", ".join(g["gene"] for g in present))))


BLOODGROUP_AMBIGUOUS = "More than one explanation fits the DNA for"
BLOODGROUP_UNREAD = "A rarer type that differs only at DNA sites without reads cannot be excluded for"
BLOODGROUP_MAIN = (("ABO", "ABO"), ("RHD", "RhD"), ("RHCE", "Rh C/c, E/e"), ("KEL", "Kell"), ("FY", "Duffy"),
                   ("JK", "Kidd"), ("GYPB", "MNS (S/s)"), ("GYPA", "MNS (M/N)"))


def ancestry_groups(anc):
    """gnomAD groups whose frequencies fit this person: the one named when the call is sure, else every group with a
    share of 5 % or more; [] when not assessed."""
    _, rows = ancestry_item(anc)
    if not rows:
        return []
    if rows[0][2][2] == "group":
        return [anc["group"]]
    return [g for g, p in sorted(anc["proportions"].items(), key=lambda kv: -kv[1]) if p >= 0.05]


def load_carrier_genes(path):
    """data/build_carrier_genes.py table -> {gene: row}"""
    if not path:
        return {}
    with opener(path) as f:
        return {r["gene"]: r for r in csv.DictReader(f, delimiter="\t")}


def one_in(p):
    return f"1 in {max(1, round(1 / p)):,}"


def partner_chance(row, groups):
    """How likely an untested partner carries a variant in the gene -> (short text, sentence) or ("", "").
    Known disease-causing alleles only (ClinVar P/LP in gnomAD), so it is a lower bound of the true chance."""
    if row and row.get("undercounted"):
        return (f"not given: usual carrier alleles not in the frequency data ({row['undercounted']})",
                "How likely a partner is to carry cannot be given for this gene, because its usual carrier alleles are not in the "
                "frequency data; the partner can be tested directly")
    cf, cfm = (fnum(row.get(k)) for k in ("carrier_freq", "carrier_freq_max_group")) if row else (None, None)
    if not cf or not cfm:
        return "", ""
    top = f"{one_in(cfm)} in the most affected group ({ANCESTRY_NAMES.get(row.get('max_group'), row.get('max_group', ''))})"
    t = dict(x.split(":", 1) for x in (row.get("group_carrier_freq") or "").split(";") if ":" in x)
    own = [(float(t[g]), g) for g in groups if g in t and not t[g].startswith("<")]  # "<": too few carriers seen for a figure
    if not own:
        return f"{one_in(cf)} overall, {top}", (f"Of people overall about {one_in(cf)} carry a known disease-causing variant in this "
                                               f"gene, {top}")
    q, g = max(own)
    if g == row.get("max_group"):
        top = "the most affected group"
    return (f"{one_in(q)} in the {ANCESTRY_NAMES[g]} group, {top}",
            (f"In this person's closest reference group ({ANCESTRY_NAMES[g]}) " if len(groups) == 1 else
             f"Among the reference groups this person's DNA resembles, the share is highest in the {ANCESTRY_NAMES[g]} one: ")
            + f"about {one_in(q)} people carry a known disease-causing "
            f"variant in this gene; {top}")


JOINT_TEXT = {"stop gained": "a stop codon that neither change makes alone",
              "stop avoided": "no stop codon, although one change alone would make one",
              "changed": "another amino acid than either change alone", "unchanged protein": "the protein is not changed",
              "frame restored": "the second indel restores the reading frame"}


def joint_section(R, rows, counts, ref, bam, max_af, moi_of):
    """Variants read together (read_together), after the candidates."""
    R.h("<h3>Changes read together</h3>")
    if not ref:
        R.h("<p class='none'>Not checked: no reference sequence given.</p>")
        return
    total = sum(counts.values())
    R.h(f"<p class='small'>Annotation looks at one variant at a time. Two changes of the same codon, or two small indels of which the "
        f"second restores the reading frame, change the protein differently when they are on the same chromosome copy. Here: {total} such "
        "pairs or groups; " + esc(", ".join(f"{k}: {n}" for k, n in counts.most_common())) + ". The combined change is used "
        "throughout this report" + ("" if bam else " (no aligned reads given: only homozygous pairs could be decided)")
        + ". The table lists those with a rare variant or a ClinVar pathogenic one in a gene with a known disease.</p>")
    shown = [x for x in rows if moi_of(x[2]) and any(is_plp(v) or freq(v) is None or freq(v) < max_af for v in x[0])]
    order = {"stop gained": 0, "stop avoided": 1, "frame restored": 2, "changed": 3, "unchanged protein": 4}
    shown.sort(key=lambda x: (order[x[1]], x[2]))
    body = []
    for vs, res, g, p, alone, changed in shown:
        body.append([f"<b>{esc(g)}</b>", "<br>".join(f"{esc(v.key())} ({v.zyg}): {esc(a)}" for v, a in zip(vs, alone)),
                     f"<code>{esc(p)}</code><br>" * bool(p) + esc(JOINT_TEXT[res]) + ("" if changed else "<br>" + tag("too few reads show both: not applied", "t-amb")),
                     "<br>".join(fmt_af(freq(v)) for v in vs), "<br>".join(clinvar_cell(v) for v in vs)])
        if res in ("stop gained", "stop avoided", "frame restored"):
            R.rows.append(("read_together", vs[0], f"{g}: {' + '.join(v.key() for v in vs)} on the same chromosome copy: "
                           + (f"{p}, " if p else "") + JOINT_TEXT[res] + ("" if changed else "; too few reads show both, not applied")))
    R.table(["Gene", "Changes and their effect alone", "Together", "gnomAD frequency", "ClinVar"], body)


def traits_section(R, tr):
    """Biological traits and age-related changes of the blood (wes_traits), in section 8."""
    R.h("<h3>Biological traits</h3>")
    if not tr:
        R.h("<p class='none'>Not analysed: no trait summary given (wes_traits on the aligned reads).</p>")
        return
    R.h(f"<p class='small'>wes_traits {esc(tr.get('version', ''))}: {tr['sites_read']} of {tr['sites']} variants read. Only "
        "traits that one or a few variants largely decide; normal variation, not a medical finding. The evidence is for the step from "
        "genotype to trait, mostly studied in people of European or East Asian origin.</p>"
        "<table><thead><tr><th>Trait</th><th>Result</th><th>What it means</th><th>Evidence</th><th>Genotypes</th><th>Source</th></tr></thead><tbody>")
    for t in tr["traits"]:
        seen = [s for s in t["sites"] if s["genotype"]]
        shown = [s for s in seen if len(t["sites"]) <= 3 or s["genotype"].split("/")[0] != s["genotype"].split("/")[1]
                 or s["reads"][1] > s["reads"][0]]
        gt = "; ".join(f"{s['gene']} {s['change']} ({s['rs']}) {s['genotype']}" for s in shown) or f"{len(seen)} sites without a variant"
        if len(seen) < len(t["sites"]):
            gt += f"; {len(t['sites']) - len(seen)} not read"
        R.h("<tr>" + "".join(f"<td>{esc(x)}</td>" for x in (t["trait"], t["result"], t["meaning"], t["evidence"], gt, t["source"])) + "</tr>")
        if t["evidence"] and t["result"] not in ("not readable", "not predicted"):
            R.rows.append(("trait", None, (t["trait"], t["result"], f"{t['evidence']}: {t['meaning']}".rstrip(": "))))
    R.h("</tbody></table>")
    age = tr.get("age") or {}
    R.h(f"<p><b>Age:</b> {esc(AGE_TEXT)}</p><ul>")
    for f in age.get("findings", []):
        R.h(f"<li>{esc(f)}</li>")
        R.rows.append(("age_change", None, ("chromosome Y" if "chromosome Y" in f else "clonal haematopoiesis", f, "")))
    R.h(f"<li>{esc(age_negative(age))}</li></ul>" if not age.get("findings") else "</ul>")


AGE_TEXT = ("cannot be determined from an exome. The tests that estimate age in years read DNA methylation, which this test does not "
            "measure. Two changes that blood gathers with age are checked instead.")


def age_negative(age):
    y, seen = age.get("y_loss"), age.get("assessed") or []
    parts = []
    if y is False:
        parts.append(f"no loss of chromosome Y (depth {100 * age['y_ratio']:.0f}% of the laboratory's other men; a loss in 20% of the "
                     "cells or more is seen)")
    if "clonal haematopoiesis genes" in seen:
        parts.append("no acquired single-base variant in the genes of age-related clonal haematopoiesis (small clones, insertions "
                     "and deletions, and most of them at low read depth, are not seen)")
    return ("Result: " + " and ".join(parts) + ". Many older people show no such change, so this does not mean a young age.") if parts else \
        "Neither could be checked in this run."


def bloodgroup_section(R, bg):
    """Red-cell blood groups predicted from the reads (wes_bloodgroup), in section 8. True when typed."""
    R.h("<h3>Blood groups</h3>")
    if not bg:
        R.h("<p class='none'>Not typed: no blood group summary given (wes_bloodgroup on the aligned reads).</p>")
        return False
    by = {r["system"]: r for r in bg.get("systems", [])}
    R.h(f"<p class='small'>wes_bloodgroup {esc(bg.get('version', ''))}, ISBT allele tables (bloodAGENT). Alleles are "
        "predicted from the variants at their defining sites; the RHD gene deletion (the usual cause of RhD negative) "
        "from the read depth of RHD against RHCE (RHD copies: "
        + esc("not measured" if bg.get("rhd_copies") is None else str(bg["rhd_copies"]))
        + "). A genotype prediction, not a serological typing: transfusion and pregnancy decisions need a blood bank "
        "typing.</p>")
    for x in bg.get("clinical", [])[1:]:
        R.h(f"<div class='box warn'>{esc(x)}</div>")
    rows = []
    for sy, label in BLOODGROUP_MAIN:
        r = by.get(sy)
        if r:
            rows.append([f"<b>{esc(label)}</b>", f"<b>{esc(r['phenotype'])}</b>", esc(r["alleles"]),
                         esc(r["note"]) + (" " + tag("ambiguous", "") if r["ambiguous"] else "")])
    R.table(["System", "Predicted phenotype", "Alleles", "Note"], rows)
    other = [r for r in bg.get("systems", []) if r["system"] not in dict(BLOODGROUP_MAIN)
             and re.search(r"\*[0-9A-Z.]*[NW]\.", r["alleles"] or "")]
    if other:
        R.h("<p class='small'>Other blood group systems with a null or weak allele (the rest have common alleles or "
            "were not typed; all are in the wes_bloodgroup table):</p>")
        R.table(["System", "Alleles", "Note"], [[esc(r["system"]), esc(r["alleles"]), esc(r["note"])] for r in other])
    main = bg.get("summary", {})
    if all(main.get(s, "not typed") in ("not typed", "not assessable from an exome") for s, _ in BLOODGROUP_MAIN):
        return False
    text = ", ".join(main[s] if s == "RHD" else f"{label} {main[s]}" for s, label in BLOODGROUP_MAIN
                     if main.get(s) not in (None, "not typed", "not assessable from an exome"))
    amb = [s for s, _ in BLOODGROUP_MAIN if s in by and by[s]["ambiguous"]]
    # "also fits if the sites without reads carry its variants" (wes_bloodgroup): only unread sites separate them
    unread = [s for s in amb if "also fits if the sites without reads" in by[s]["note"]]
    seen = [dict(BLOODGROUP_MAIN)[s] for s in amb if s not in unread]
    unread = [dict(BLOODGROUP_MAIN)[s] for s in unread]
    R.rows.append(("blood_group", None, ("ABO/RHD", text, " ".join(
        bg.get("clinical", [])[1:] + ([f"{BLOODGROUP_AMBIGUOUS} {', '.join(seen)}."] if seen else [])
        + ([f"{BLOODGROUP_UNREAD} {', '.join(unread)}."] if unread else [])))))
    return True


def repeats_section(R, tsv, js):
    """Repeat expansions (wes_repeats: ExpansionHunter on the STRchive loci an exome can assess). Returns the genes
    an exome cannot assess and those too noisy in the kit's exomes (kit background), for the limits; (None, [])
    without the tool's output."""
    R.h("<h3>Repeat expansions</h3>")
    if not tsv:
        R.h("<p class='none'>Not analysed: no repeat sizing given (wes_repeats on the aligned reads). Repeat "
            "expansions (Huntington disease, spinocerebellar ataxias, myotonic dystrophy, fragile X ...) are not "
            "visible to the variant caller.</p>")
        return None, []
    rows = list(csv.DictReader(opener(tsv), delimiter="\t"))
    summ = json.load(opener(js)) if js else {}
    shown = [r for r in rows if r["status"] != "not assessable"]
    hits = [r for r in shown if r["class"] in ("pathogenic range", "possible expansion")]
    na = sorted({r["gene"] for r in rows if r["status"] == "not assessable"} - {r["gene"] for r in shown})
    R.h(f"<p class='small'>{esc(summ.get('tool', 'wes_repeats'))} (ExpansionHunter 5, STRchive loci; sex "
        f"{esc(summ.get('sex', '?'))}): {len(shown)} repeats an exome can size; repeats marked <i>screened</i> are "
        "classified against STRchive's ranges. Validated on 1000 Genomes exomes against the same people's genomes and "
        "on simulated expansions (README section 7): expansions longer than the reads (about 50 units of a "
        "triplet) are often underestimated, so a normal result does not exclude a long expansion and a possible "
        "expansion needs a targeted test (repeat-primed PCR). Not assessable from an exome: "
        + esc(", ".join(na)) + ".</p>")
    kb = [r for r in shown if r["class"] == "kit background"]
    kit = summ.get("kit_reference") or {}
    if kit:
        R.h(f"<p class='small'>Kit reference: {esc(kit.get('exomes'))} exomes of the same kit and pipeline. "
            + ("Kit background at " + esc(", ".join(f"{r['gene']} (a median {r['kit_permille']} per mille of the "
                                                    "reads longer than the normal size)" for r in kb))
               + ": in this kit's exomes the reads there carry noise beyond the normal size, so an expansion cannot be "
               "told from it and the repeat is not classified; test by repeat-primed PCR if one is suspected."
               if kb else "No screened repeat is noisy in this kit's exomes.") + "</p>")
    if hits:
        R.h("<div class='box alert'><b>Possible repeat expansion</b>: " + "; ".join(
            esc(f"{r['gene']} {r['genotype']} (normal up to {r['normal_max']}, pathogenic from {r['pathogenic_min']}; "
                f"{r['disease']}, {r['inheritance']})") for r in hits)
            + ". Confirm by repeat-primed PCR or a validated repeat assay before any clinical conclusion.</div>")
    R.table(["Gene", "Repeat", "Genotype (repeat units)", "Normal up to / pathogenic from", "Result", "Reads (spanning, "
             "flanking, in repeat)"],
            [[f"<b>{esc(r['gene'])}</b><br><span class='small'>{esc(r['disease'])} ({esc(r['inheritance'])})</span>",
              esc(r["variant"]), esc(r["genotype"] or "-") + (f"<br><span class='small'>CI {esc(r['confidence_interval'])}"
                                                              "</span>" if r["confidence_interval"] else ""),
              esc(f"{r['normal_max']} / {r['pathogenic_min']}") if r["normal_max"] else "-",
              tag(r["class"] or ("sizes only" if r["status"] == "sizes only" else "-"),
                  "t-red" if r["class"] == "pathogenic range" else ("t-amb" if r["class"] in ("possible expansion",
                                                                                            "not called",
                                                                                            "kit background") else
                                                                    "t-grn" if r["class"] == "normal" else ""))
              + (f"<br><span class='small'>{esc(r['note'])}</span>" if r["note"] else ""),
              f"{esc(r['spanning_reads'])}, {esc(r['flanking_reads'])}, {esc(r['inrepeat_reads'])}"] for r in shown])
    for r in hits:
        R.rows.append(("repeat_expansion" if r["class"] == "pathogenic range" else "repeat_possible", None,
                       (r["gene"], r["genotype"], f"{r['disease']} ({r['inheritance']}); normal up to {r['normal_max']}, "
                                                  f"pathogenic from {r['pathogenic_min']}")))
    return na, sorted({r["gene"] for r in kb})


def mosaic_effects(rows, models_path, fasta, prefix):
    """Effect of each mosaic call on the MANE Select transcript of its gene (effect.py; ROADMAP item 36): sets
    r['_terms'], r['_effect'], r['_hgvs_c'], r['_hgvs_p'], r['_tx'] where a model is found. Returns the number annotated."""
    if not models_path or not fasta or not rows:
        return 0
    models = utr.load_models(models_path)
    by_gene = {tx.gene: tx for tx in models.values()}
    by_chrom = collections.defaultdict(list)
    for tx in models.values():
        by_chrom[tx.chrom].append(tx)

    def tx_of(r):
        tx = by_gene.get(r.get("gene") or "")
        if tx and tx.chrom == r["chrom"] and min(a for a, _ in tx.exons) - 10 <= int(r["pos"]) <= max(b for _, b in tx.exons) + 10:
            return tx
        return next((t for t in by_chrom.get(r["chrom"], []) if min(a for a, _ in t.exons) <= int(r["pos"])
                     <= max(b for _, b in t.exons)), None)
    todo = [(r, tx_of(r)) for r in rows]
    todo = [(r, tx) for r, tx in todo if tx is not None]
    regions = {(tx.chrom, a, b) for _r, tx in todo for a, b in tx.exons}
    # the genome around each indel: its effect is judged after moving it 3' in transcript direction (item 38)
    win = {id(r): (r["chrom"], max(1, int(r["pos"]) - 80), int(r["pos"]) + 100) for r, _tx in todo
           if len(r["ref"]) != len(r["alt"])}
    regions = sorted(regions | set(win.values()))
    seqs = {}
    for i in range(0, len(regions), 300):
        cur = None
        for line in run_samtools(["faidx", fasta] + [f"{prefix}{c}:{a}-{b}" for c, a, b in regions[i:i + 300]]).splitlines():
            if line.startswith(">"):
                cur = line[1:].split()[0][len(prefix):]
                seqs[cur] = []
            else:
                seqs[cur].append(line.strip().upper())
    seqs = {k: "".join(x) for k, x in seqs.items()}
    coding = {}
    n = 0
    for r, tx in todo:
        try:
            c = coding.get(tx.id) or coding.setdefault(tx.id, effect.Coding(tx, lambda ch, a, b: seqs.get(f"{ch}:{a}-{b}", "")))
            w = win.get(id(r))
            terms, prim, hc, hp = effect.variant_effect(c, int(r["pos"]), r["ref"], r["alt"],
                                                        (w[1], seqs.get(f"{w[0]}:{w[1]}-{w[2]}", "")) if w else None)
        except (IndexError, KeyError, TypeError):
            continue
        r.update(_terms=terms, _effect=prim, _hgvs_c=hc, _hgvs_p=hp, _tx=tx.id.split(".")[0])
        n += 1
    return n


def mosaic_pathogenic(r):
    sig = (r.get("clinvar") or "").lower()
    return ("pathogenic" in sig and "conflicting" not in sig and "benign" not in sig) or "likely pathogenic" in sig


def mosaic_effect_text(r):
    """'missense p.Arg12Trp (c.34C>T); ClinVar Pathogenic (2 stars); AlphaMissense 0.98' for a mosaic call."""
    out = []
    if r.get("_effect"):
        out.append(effect.WORDS.get(r["_effect"], r["_effect"]) + (f" {r['_hgvs_p']}" if r.get("_hgvs_p")
                                                                     and r["_effect"] != "synonymous_variant" else "")
                   + (f" ({r['_hgvs_c']})" if r.get("_hgvs_c") else ""))
    if r.get("clinvar"):
        out.append(f"ClinVar {r['clinvar']}" + (f" ({REVIEW_STARS.get(r['clinvar_review'].replace(' ', '_'), 0)} stars)"
                                                 if r.get("clinvar_review") else ""))
    if r.get("am_score"):
        out.append(f"AlphaMissense {float(r['am_score']):.2f}")
    return "; ".join(out)


def mosaic_tier(r, dis):
    """Order of the mosaic table: ClinVar pathogenic, loss of function, other protein changes, the rest; disease
    genes before others; clustered calls last."""
    clustered = "clustered" in (r.get("flags") or "")
    eff = r.get("_effect")
    t = 0 if mosaic_pathogenic(r) else 1 if eff in effect.LOF else 2 if eff in effect.PROTEIN else 3
    return (clustered, r not in dis, t)


def mosaic_alleles(tsv):
    if not tsv:
        return []
    with opener(tsv) as f:
        return [(norm_chrom(r["chrom"]), int(r["pos"]), r["ref"], r["alt"]) for r in csv.DictReader(f, delimiter="\t")]


def mosaic_section(R, tsv, js, gencc, models_path=None, fasta=None, prefix=""):
    """Possible mosaic SNVs (wes_mosaic): what each does (item 36), ClinVar pathogenic and loss of function first,
    disease genes first; every call needs orthogonal confirmation."""
    R.h("<h3>Possible mosaic variants</h3>")
    if not tsv:
        R.h("<p class='none'>Not analysed: no mosaic scan given (wes_mosaic on the aligned reads). The germline "
            "caller misses variants carried by a fraction of the cells.</p>")
        return
    rows = list(csv.DictReader(opener(tsv), delimiter="\t"))
    summ = json.load(opener(js)) if js else {}
    calls = [r for r in rows if not [f for f in (r.get("flags") or "").split("; ") if f and f != "clustered"]]
    dis = [r for r in calls if gencc.get(r.get("gene", ""))]
    n_eff = mosaic_effects(calls, models_path, fasta, prefix)
    lim = summ.get("detection_limit_at_median_depth")
    R.h(f"<p class='small'>{esc(summ.get('tool', 'wes_mosaic'))}: SNVs at 1-25% allele fraction in the coding exons "
        f"({len(calls)} calls, {len(dis)} in genes with a GenCC disease association"
        + (f"; at the median depth an allele needs about {100 * lim:.0f}% to be called" if lim else "")
        + "). Validated on read mixtures of GIAB exomes: about 73% of variants at 20% and 41% at 10% allele fraction "
        "found, 96-98% precision, 12-20 calls in an exome without mosaicism (README section 7). "
        + (f"The effect on the MANE Select transcript is worked out here ({n_eff} of {len(calls)} calls; it agreed with "
           "SnpEff on 99.98% of held-out germline SNVs, README section 7); ClinVar pathogenic and loss-of-function calls "
           "come first. " if n_eff else "Consequences are not annotated (no transcript models or reference given). ")
        + "Every call needs confirmation by deep amplicon sequencing or another tissue. Calls marked "
        "<i>clustered</i> (other candidates within a few bases) are listed last: in highly polymorphic genes (HLA, "
        "mucins) they are mapping artefacts or unresolved alleles more often than mosaicism.</p>")
    show = sorted(calls, key=lambda r: mosaic_tier(r, dis))
    R.table(["Gene", "Variant", "Effect, ClinVar, AlphaMissense", "Allele fraction", "Reads (alt fwd/rev of depth)",
             "Notes"],
            [[f"<b>{esc(r['gene'] or '-')}</b>" + (" " + panel_tag(r["gene"]) if PANEL and r["gene"] else "")
              + ("" if r in dis else "<br><span class='small'>no GenCC disease</span>"),
              f"{esc(r['chrom'])}:{esc(r['pos'])} {esc(r['ref'])}&gt;{esc(r['alt'])}",
              ("<b>" if mosaic_pathogenic(r) or r.get("_effect") in effect.LOF else "")
              + (esc(mosaic_effect_text(r)) or "-")
              + ("</b>" if mosaic_pathogenic(r) or r.get("_effect") in effect.LOF else ""),
              f"{100 * float(r['vaf']):.1f}%", f"{esc(r['alt_reads'])} ({esc(r['alt_fwd'])}/{esc(r['alt_rev'])}) of "
              f"{esc(r['depth'])}", esc(r.get("flags", ""))] for r in show[:60]])
    # findings: calls in disease genes that change the protein or a splice site, or are pathogenic in ClinVar (with
    # no transcript models, every disease-gene call as before); clustered calls are not findings
    for r in sorted((r for r in dis if "clustered" not in (r.get("flags") or "")), key=lambda r: mosaic_tier(r, dis)):
        if n_eff and not (r.get("_effect") in effect.PROTEIN or mosaic_pathogenic(r)):
            continue
        txt = mosaic_effect_text(r)
        R.rows.append(("mosaic_candidate", None, (r["gene"], f"{r['chrom']}:{r['pos']} {r['ref']}>{r['alt']} "
                                                  f"VAF {float(r['vaf']):.3f}",
                                                  "possible mosaic; " + (txt + "; " if txt else "") + "confirm")))
    return len(calls), len(dis)


def load_hla(path):
    """wes_hla summary (JSON) -> dict with genotypes and associations, or {}."""
    if not path:
        return {}
    with opener(path) as f:
        return json.load(f)


IDENTITY_CONTAMINATED = 0.02  # contamination reported as a quality warning (wes_identity CONTAMINATED)
CYP2D6_DRUGS = ("codeine, tramadol, tamoxifen, ondansetron, tricyclic antidepressants, atomoxetine, "
                "vortioxetine and others (CPIC)")


def cyp2d6_section(R, s):
    """CYP2D6 copy number (wes_cyp2d6 summary) inside the pharmacogenomics section; True when a calibrated call was
    given. Star alleles defined by small variants are not determined, so the metaboliser status follows from the
    copy number only for no copy (poor) and is otherwise stated as what the copy number allows."""
    R.h("<h3>CYP2D6 copy number</h3>")
    if not s:
        R.h("<p class='none'>Not analysed: no CYP2D6 copy number given (wes_cyp2d6 on the aligned reads).</p>")
        return False
    if not s.get("calibrated") or s.get("copies") is None:
        R.h(f"<p class='none'>{esc(s.get('tool', 'wes_cyp2d6'))}: copy number not reported ("
            + esc(s.get("note") or "no kit reference: the capture's preference for CYP2D6 over CYP2D7 is not corrected")
            + ").</p>")
        return False
    cn = s["copies"]
    imp = {0: "poor metaboliser (no CYP2D6 gene, *5/*5)",
           1: "one gene copy (*5 deletion on one chromosome): intermediate or poor metaboliser, depending on the "
              "remaining allele"}.get(cn, "no deletion or duplication (two copies): the metaboliser status depends "
                                          "on the star alleles, not determined here" if cn == 2 else
                                    f"duplication ({cn} copies): ultrarapid metaboliser if the duplicated allele is "
                                    "functional, otherwise normal or intermediate")
    R.h(f"<p class='small'>{esc(s.get('tool', ''))}: CYP2D6 and CYP2D7 reads at {s.get('sites_used', 0)} paralogous "
        "sites against the laboratory's kit reference. Validated on 720 1000 Genomes exomes held out from tuning "
        "(Cyrius on the same people's genomes): exact copy number 86 %, deletions found 90 % (0.6 % false), "
        "duplications 80 % (3.3 % false); CYP2D7 3' conversions (*36) are not seen in an exome (README section 7). "
        "Confirm by a CYP2D6 genotyping assay before prescribing.</p>")
    R.table(["Gene", "Copies", "Estimate", "What it means", "Affected drugs"],
            [["<b>CYP2D6</b>", tag(str(cn), "t-grn" if cn == 2 else "t-amb"), f"{s.get('copies_estimate', '')}",
              esc(imp) + (f"<br><span class='small'>{esc('possible *68 hybrid (CYP2D6 exon 1 on a CYP2D7 body), usually *68+*4: not counted; low confidence')}</span>"
                          if s.get("hybrid_68") else ""), esc(CYP2D6_DRUGS)]])
    R.rows.append(("pgx", None, ("CYP2D6", f"{cn} gene copies (wes_cyp2d6)", imp)))
    return True


STRC_VALIDATION = ("validated on 52 1000 Genomes exomes held out from tuning, against the same people's phased "
                   "assemblies: STRC copies exact in 52 of 52, the one deletion carrier found, no normal person called "
                   "a carrier; simulated deletions and conversions of one copy found 150 of 150; README section 7")
STRC_CONF = "moderate"
STRC_CONFIRM = "MLPA or quantitative PCR of STRC (and CATSPER2)"


def strc_section(R, s):
    """STRC and CATSPER2 gene copies (wes_strc summary) inside the carrier section: none (DFNB16 hearing loss; with
    CATSPER2, deafness-infertility syndrome), one (carrier) or two or more. True when STRC was assessed."""
    R.h("<h3>STRC copy number (hearing loss DFNB16), read together with STRCP1</h3>")
    if not s:
        R.h("<p class='none'>Not analysed: no wes_strc summary given (wes_strc on the aligned reads). Deletions of "
            "STRC, after GJB2 the commonest genetic cause of mild-to-moderate hearing loss, are invisible to the "
            "variant caller and to read-depth CNV calling, because STRC's pseudogene STRCP1 is near-identical.</p>")
        return False
    genes = s.get("genes", {})
    st = genes.get("STRC", {})
    if not st.get("assessed"):
        R.h(f"<p class='none'>{esc(s.get('tool', 'wes_strc'))}: STRC copies {esc(st.get('status', 'not assessed'))}."
            "</p>")
        return False
    R.h(f"<p class='small'>{esc(s.get('tool', ''))} {esc(s.get('version', ''))}: every read of STRC/CATSPER2 and of "
        "their pseudogene copy (all mapping qualities) is realigned to the genes alone; at each place where the "
        "pseudogene differs, the read pairs with the gene's base are counted against control exons and the "
        f"laboratory's kit reference ({s.get('kit_exomes', 0)} exomes) ({esc(STRC_VALIDATION)}). Two copies is "
        "normal. A deletion and a conversion to the pseudogene's sequence both lower the count; point variants of "
        f"STRC are in the variant results. Confirm by {esc(STRC_CONFIRM)}.</p>")
    m = s.get("settings", {}).get("method", "mean")
    mk = {"share": "share_copies"}.get(m, m)
    rows = []
    for g in ("STRC", "CATSPER2"):
        x = genes.get(g, {})
        c = x.get("copies")
        rows.append([f"<b>{g}</b>" if g == "STRC" else g,
                     tag(c or "not assessed", "t-red" if c == "0" else "t-amb" if c == "1" else "t-grn" if c else "t-amb"),
                     f"{x.get(mk) or ''}"
                     + (f" ({x.get('pairs', 0)} read pairs)" if x.get("pairs") else ""),
                     esc(x.get("status", ""))])
    R.table(["Gene", "Copies", "Estimate", "What it means"], rows)
    n, cat2 = st.get("copies"), genes.get("CATSPER2", {}).get("copies")
    if n == "0":
        R.h("<div class='box alert'><b>No intact STRC copy detected</b>: consistent with STRC-related hearing loss "
            "(DFNB16, usually mild to moderate, from childhood)"
            + ("; CATSPER2 is absent too, which in a male also causes infertility (deafness-infertility syndrome)"
               if cat2 == "0" else "") + f". Confirm by {esc(STRC_CONFIRM)} before any clinical conclusion.</div>")
    cat = "strc_absent" if n == "0" else "strc_carrier" if n == "1" else "strc_copy_number"
    note = f"STRC {n} copies" + (f"; CATSPER2 {cat2} copies" if cat2 else "")
    R.rows.append((cat, None, ("STRC", note, st.get("status", ""))))
    return True


NCF1_VALIDATION = ("validated on 36 1000 Genomes exomes held out from tuning, against the same people's phased "
                   "assemblies: the 28 with enough read pairs to call all exact (2 with a third GT copy), none called "
                   "a carrier; simulated carriers and affected people found in all 26 and 26 called; no real carrier "
                   "was in the panel; README section 7")
NCF1_CONF = "moderate"
NCF1_CONFIRM = "a gene-specific test of NCF1 c.75_76delGT (GeneScan of the GT ratio, or sequencing of NCF1 alone)"


def ncf1_section(R, s):
    """NCF1 copies with the GT at c.75_76 (wes_ncf1 summary) inside the carrier section: none (consistent with
    autosomal recessive chronic granulomatous disease), one (carrier), two or more. True when assessed."""
    R.h("<h3>NCF1 c.75_76delGT (chronic granulomatous disease), read together with NCF1B and NCF1C</h3>")
    if not s:
        R.h("<p class='none'>Not analysed: no wes_ncf1 summary given (wes_ncf1 on the aligned reads). NCF1 "
            "c.75_76delGT, the commonest cause of autosomal recessive chronic granulomatous disease, is invisible to "
            "the variant caller, because the two NCF1 pseudogenes carry the same deletion.</p>")
        return False
    g = s.get("gt_copies", {})
    if not g.get("assessed"):
        R.h(f"<p class='none'>{esc(s.get('tool', 'wes_ncf1'))}: {esc(s.get('status', 'not assessed'))}.</p>")
        return False
    R.h(f"<p class='small'>{esc(s.get('tool', ''))} {esc(s.get('version', ''))}: every read of NCF1, NCF1B and NCF1C "
        "(all mapping qualities) is realigned to NCF1 alone; the read pairs with NCF1's GTGT at c.75_76 are counted "
        f"against control exons, the pairs with the pseudogenes' GT, and the laboratory's kit reference "
        f"({s.get('kit_exomes', 0)} exomes) ({esc(NCF1_VALIDATION)}). Two copies with the GT is normal. A pseudogene "
        "that carries the GT counts as a GT copy, so a person with the deletion on both NCF1 copies can look like a "
        f"carrier. Other NCF1 variants are in the variant results. Confirm by {esc(NCF1_CONFIRM)}.</p>")
    m = s.get("settings", {}).get("method", "mean")
    c = g.get("copies")
    R.table(["Gene", "Copies with the GT", "Estimate", "What it means"],
            [["<b>NCF1</b>", tag(c, "t-red" if c == "0" else "t-amb" if c == "1" else "t-grn"),
              f"{g.get({'share': 'share_copies'}.get(m, m)) or ''} ({g.get('pairs', 0)} read pairs, "
              f"{g.get('gt_pairs', 0)} with the GT)", esc(s.get("status", ""))]])
    if c == "0":
        R.h("<div class='box alert'><b>No NCF1 copy with the GT detected</b>: consistent with NCF1 c.75_76delGT on "
            "both chromosomes, the commonest cause of autosomal recessive chronic granulomatous disease (recurrent "
            f"bacterial and fungal infections). Confirm by {esc(NCF1_CONFIRM)} before any clinical conclusion.</div>")
    cat = "ncf1_affected" if c == "0" else "ncf1_carrier" if c == "1" else "ncf1_screen"
    R.rows.append((cat, None, ("NCF1", f"{c} of the usual 2 NCF1 copies with the GT", s.get("status", ""))))
    return True


SV_VALIDATION = ("GIAB HG002 for tuning and HG005 held out (its phased-assembly truth): of the structural variants "
                 "with a breakpoint within 150 bp of a target, 13 % and 14 % found; 75 % and 71 % of kept calls true "
                 "(high-confidence calls 79 % and 81 %); README section 7")
SV_CONFIRM = "PCR across the breakpoints with sizing or sequencing, long reads, MLPA or a microarray"
SV_REVIEW = {"tandem repeat": "breakpoint in a tandem repeat (often a repeat length change)",
             "common": "common in gnomAD-SV (allele frequency at least 1 %)",
             "recurrent in the kit": "called in 2 or more of the laboratory's other exomes of this kit (most likely an "
                                     "artefact)",
             "low confidence": "low confidence (segmental duplication, imprecise breakpoints or over 1 Mb)"}


def sv_section(R, s, K):
    """structural variants from split and discordant reads (wes_sv summary) inside the CNV section: calls of interest,
    other coding calls for review, retrocopies"""
    R.h("<h3>Structural variants from split and discordant reads</h3>")
    if not s:
        R.h("<p class='none'>Not analysed: no wes_sv summary given (wes_manta and wes_sv on the aligned reads). "
            "Deletions, insertions, inversions and translocations with breakpoints near the exons are not assessed "
            "beyond what the variant caller (up to about 50 bp) and the read-depth CNV calls show.</p>")
        return False
    if s.get("status") != "analysed":
        R.h(f"<p class='none'>{esc(s.get('tool', 'wes_sv'))}: {esc(s.get('status', 'not assessed'))}.</p>")
        return False
    kit = (f"{s.get('kit_exomes', 0)} other exomes of the kit" if s.get("kit_used") else
           "no kit reference (calls recurrent in the laboratory's exomes are not flagged)")
    R.h(f"<p class='small'>{esc(s.get('caller', 'Manta'))} with {esc(s.get('tool', ''))} {esc(s.get('version', ''))}: "
        f"{s.get('kept', 0)} of {s.get('near_targets', 0)} calls with a breakpoint within 150 bp of a target kept "
        "(Manta PASS, quality &ge; 50, &ge; 2 supporting reads); genes and coding exons from the canonical "
        f"transcripts, frequency from gnomAD-SV v4.1, {esc(kit)}. A call is <b>of interest</b> if it touches a coding "
        "exon, is rare (gnomAD-SV &lt; 1 %), not recurrent in the kit, outside tandem repeats and of high confidence. "
        f"Validation: {esc(SV_VALIDATION)}. Most structural variants near exons are tandem-repeat length changes and "
        "insertions, which short reads rarely resolve: a negative result does not exclude one. Deletions of whole "
        "exons with breakpoints far from the targets are found by read depth (the CNV tables above). Confirm by "
        f"{esc(SV_CONFIRM)} before clinical use.</p>")

    def row(x, extra=""):
        sup = f"{x.get('support', 0)} reads"
        af = x.get("gnomad_sv_af")
        freq = ("not in gnomAD-SV" if not af else f"{af:.2g}") + (
            f"<br><span class='small'>kit: {x['kit_exomes_with_call']} exomes</span>"
            if x.get("kit_exomes_with_call") is not None else "")
        dz = "<br>".join(f"<b>{esc(g)}</b>: {disease_cell(g, K)}" for g in x.get("genes", [])[:3])
        return [tag(x.get("type", ""), "t-red" if x.get("type") == "DEL" else "t-blu") + "<br>"
                + esc(x.get("description", "")) + (f"<br>{tag(extra, 't-amb')}" if extra else ""),
                esc("; ".join(x.get("coding_exons", [])) or x.get("effect", "")),
                esc(x.get("zygosity", "")), sup, freq, dz]
    hdr = ["Structural variant", "Coding exons", "Zygosity", "Support", "gnomAD-SV frequency", "Gene-disease"]
    oi = s.get("of_interest", [])
    R.h(f"<h4>Of interest ({len(oi)})</h4>")
    if oi:
        R.table(hdr, [row(x) for x in oi])
    for x in oi:
        R.rows.append(("sv_of_interest", None, (",".join(x.get("genes", [])), x.get("description", ""),
                                                 f"{x.get('zygosity', '')}; {'; '.join(x.get('coding_exons', []))}; "
                                                 f"{x.get('support', 0)} supporting reads")))
    other = s.get("coding_other", [])
    R.h(f"<h4>Other calls touching coding exons ({len(other)})</h4><p class='small'>Listed for review, not as "
        "findings.</p>")
    if other:
        R.table(hdr, [row(x, SV_REVIEW.get(x.get("category"), x.get("category", ""))) for x in other])
    for x in other:
        R.rows.append(("sv_review", None, (",".join(x.get("genes", [])), x.get("description", ""),
                                            SV_REVIEW.get(x.get("category"), x.get("category", "")))))
    rc = s.get("retrocopies", [])
    if rc:
        R.h("<p><b>Retrocopies</b> (a processed copy of the gene's mRNA inserted elsewhere in the genome; its reads "
            "align across the gene's introns, which looks like intron deletions): "
            + ", ".join(f"<b>{esc(r['gene'])}</b> <span class='small'>({r['introns_spliced']} introns, "
                        f"{r['support']} reads)</span>" for r in rc)
            + ". Common polymorphisms, usually without effect; the gene itself is intact.</p>")
        for r in rc:
            R.rows.append(("sv_retrocopy", None, (r["gene"], f"retrocopy of {r['gene']}",
                                                   f"{r['introns_spliced']} introns spliced out")))
    return True


MEI_VALIDATION = ("GIAB HG002 for tuning (v5.0q) and HG005 held out (its phased-assembly truth): of the mobile-element "
                  "insertions within 150 bp of a target, 9 of 21 and 10 of 22 found (Alu about 1 in 2; SVA, L1 and "
                  "HERV-K rarely); 82 % and 91 % of calls true; README section 7")
MEI_CONFIRM = "PCR across the insertion (which also gives its length) or long reads"
MEI_GROUP = {"Alu": "Alu", "L1": "LINE-1 (L1)", "SVA": "SVA", "HERVK": "HERV-K"}
MEI_REVIEW = {"common": "common in gnomAD-SV (allele frequency at least 1 %)",
              "recurrent in the kit": "called in 2 or more of the laboratory's other exomes of this kit (most likely "
                                      "an artefact or a common insertion)",
              "low confidence": "low confidence (one junction and fewer than 5 reads naming the element)"}


def mei_desc(x):
    return (f"{MEI_GROUP.get(x.get('group'), x.get('group', ''))} insertion at {x.get('chrom', '')}:"
            f"{x.get('pos', 0):,}")


def mei_section(R, s, K):
    """mobile-element insertions (wes_mei summary) inside the CNV section: calls of interest, other coding calls for
    review"""
    R.h("<h3>Mobile-element insertions</h3>")
    if not s:
        R.h("<p class='none'>Not analysed: no wes_mei summary given (wes_mei on the aligned reads). New Alu, LINE-1, "
            "SVA or HERV-K copies inserted in or next to exons are not assessed.</p>")
        return False
    kit = (f"{s.get('kit_exomes', 0)} other exomes of the kit" if s.get("kit_exomes") else
           "no kit reference (calls recurrent in the laboratory's exomes are not flagged)")
    cnt = s.get("counts", {})
    R.h(f"<p class='small'>{esc(s.get('tool', 'wes_mei'))} {esc(s.get('version', ''))}: {cnt.get('calls', 0)} "
        f"insertions near the targets, {cnt.get('coding', 0)} in or within 50 bp of a coding exon. Clipped reads "
        "and their mates are named by the Dfam consensus sequences of the active human elements; frequency from "
        f"gnomAD-SV v4.1 (mobile-element insertions of the same family within 100 bp), {esc(kit)}. A call is <b>of "
        "interest</b> if it lies in or within 50 bp of a coding exon, is of high confidence (both junctions, or at "
        "least 5 reads naming the element), rare (gnomAD-SV &lt; 1 %) and not recurrent in the kit. "
        f"Validation: {esc(MEI_VALIDATION)}. Inserted alleles are under-represented in exome capture: a negative "
        f"result does not exclude an insertion. Confirm by {esc(MEI_CONFIRM)} before clinical use.</p>")

    def row(x, extra=""):
        af = x.get("gnomad_af")
        freq = ("not in gnomAD-SV" if not af else f"{af:.2g}") + (
            f"<br><span class='small'>kit: {x['kit_exomes']} exomes</span>" if x.get("kit_exomes") is not None else "")
        dz = "<br>".join(f"<b>{esc(g)}</b>: {disease_cell(g, K)}" for g in x.get("genes", [])[:3])
        jn = "both junctions" + (f", {x['tsd']} bp target-site duplication" if x.get("tsd") else "") \
            if x.get("junctions") == 2 else "one junction"
        return [tag(MEI_GROUP.get(x.get("group"), x.get("group", "")), "t-blu") + "<br>" + esc(mei_desc(x))
                + (f"<br>{tag(extra, 't-amb')}" if extra else ""),
                esc(x.get("location", "")), esc(x.get("genotype", "")),
                f"{x.get('support', 0)} reads ({x.get('element_reads', 0)} clipped, {x.get('mate_reads', 0)} mates, "
                f"{x.get('polya_reads', 0)} poly(A)); {esc(jn)}; alt fraction {x.get('alt_fraction') or 0:.2f}",
                freq, dz]
    hdr = ["Insertion", "Location", "Zygosity", "Support", "gnomAD-SV frequency", "Gene-disease"]
    oi = s.get("of_interest", [])
    R.h(f"<h4>Of interest ({len(oi)})</h4>")
    if oi:
        R.table(hdr, [row(x) for x in oi])
    for x in oi:
        R.rows.append(("mei_of_interest", None, (",".join(x.get("genes", [])), mei_desc(x),
                                                  f"{x.get('genotype', '')}; {x.get('location', '')}; "
                                                  f"{x.get('support', 0)} supporting reads")))
    other = [x for x in s.get("coding_calls", []) if x.get("category") != "of interest"]
    R.h(f"<h4>Other insertions in or next to coding exons ({len(other)})</h4><p class='small'>Listed for review, not "
        "as findings.</p>")
    if other:
        R.table(hdr, [row(x, MEI_REVIEW.get(x.get("category"), x.get("category", ""))) for x in other])
    for x in other:
        R.rows.append(("mei_review", None, (",".join(x.get("genes", [])), mei_desc(x),
                                             MEI_REVIEW.get(x.get("category"), x.get("category", "")))))
    return True


SMN_VALIDATION = ("validated on 1,245 1000 Genomes exomes held out from tuning, against MLPA or the same people's "
                  "genomes: with at least 100 reads at exon 7 (81 % of them) SMN1 copies exact in 95 %, carriers found 13 of "
                  "15, false carrier calls 0.2 %; README section 7")


def smn_section(R, s):
    """SMN1/SMN2 copy number (wes_smn summary) inside the carrier section: no SMN1 (spinal muscular atrophy), one
    (carrier), two or more. True when SMN1 was assessed (a calibrated call, or no SMN1 seen at exon 7)."""
    R.h("<h3>SMN1 copy number (spinal muscular atrophy)</h3>")
    if not s:
        R.h("<p class='none'>Not analysed: no SMN1/SMN2 copy number given (wes_smn on the aligned reads). The variant "
            "caller cannot see the SMN1 deletion that causes most spinal muscular atrophy.</p>")
        return False
    n1, n2 = s.get("smn1_copies"), s.get("smn2_copies")
    if n1 is None:
        R.h(f"<p class='none'>{esc(s.get('tool', 'wes_smn'))}: SMN1 copy number not reported ("
            + esc(s.get("note") or "SMN1 present at exon 7; no kit reference, so one copy (carrier) and two copies "
                                   "cannot be told apart") + ").</p>")
        return False
    R.h(f"<p class='small'>{esc(s.get('tool', ''))}: reads of SMN1 and SMN2 at the exon 7 base that tells them apart "
        f"(c.840C&gt;T; {s.get('c840_reads', 0)} reads, SMN1 share {s.get('smn1_fraction')}) and the depth of the SMN "
        f"exons against the laboratory's kit reference ({esc(SMN_VALIDATION)}). An SMN1 duplicated on one chromosome "
        "with none on the other ('2+0', a silent carrier) looks like two copies, and SMN1 point mutations other than "
        "exon 7 are in the variant calls. Confirm by MLPA or qPCR.</p>")
    if n1 == 0:
        R.h("<div class='box alert'><b>No SMN1 copy detected</b>: consistent with spinal muscular atrophy (SMN1 "
            "absent on both chromosomes)" + (f"; {n2} SMN2 copies (more SMN2 copies usually mean a milder type)"
                                             if n2 is not None else "")
            + ". Confirm by MLPA or qPCR before any clinical conclusion.</div>")
    what = ("no SMN1: consistent with spinal muscular atrophy" if n1 == 0 else
            "one SMN1 copy: SMA carrier (one chromosome without SMN1)" if n1 == 1 else
            f"{n1}{'+' if n1 >= 4 else ''} SMN1 copies: not a carrier of an SMN1 deletion")
    R.table(["Gene", "Copies", "Estimate", "What it means"],
            [["<b>SMN1</b>", tag(str(n1), "t-red" if n1 == 0 else "t-amb" if n1 == 1 else "t-grn"),
              f"{s.get('smn1_estimate', '')}", esc(what)]]
            + ([["SMN2", str(n2), f"{s.get('smn2_estimate', '')}", "modifier: with no SMN1, more SMN2 copies usually "
                 "mean a milder type"]] if n2 is not None else []))
    R.rows.append(("smn_absent" if n1 == 0 else "smn_carrier" if n1 == 1 else "smn_copy_number", None,
                   ("SMN1", f"{n1} copies" + (f"; SMN2 {n2} copies" if n2 is not None else ""), what)))
    return True


HBA_VALIDATION = ("validated on 341 1000 Genomes exomes held out from tuning, against the same people's long reads: with at "
                  "least 600 reads over the HBA exons (83 % of them) the gene count exact in 95 %, deletion carriers found "
                  "41 of 47, false deletion calls 0.8 %; README section 7")
HBA_MEANING = {
    0: "no alpha-globin gene (--/--): consistent with Hb Bart's hydrops fetalis",
    1: "one alpha-globin gene (--/-a): consistent with HbH disease",
    2: "two alpha-globin genes: alpha-thalassaemia trait (--/aa in cis or -a/-a in trans)",
    3: "three alpha-globin genes (-a/aa): silent alpha-thalassaemia carrier",
    4: "four alpha-globin genes (aa/aa): no alpha-thalassaemia deletion",
    5: "five or more alpha-globin genes (triplication, e.g. aaa/aa)",
}


def hba_section(R, s):
    """Alpha-globin gene copies (wes_hba summary) inside the carrier section. True when the genes were counted."""
    R.h("<h3>Alpha-globin genes (alpha-thalassaemia)</h3>")
    if not s:
        R.h("<p class='none'>Not analysed: no alpha-globin gene count given (wes_hba on the aligned reads). The "
            "variant caller cannot see the HBA1/HBA2 deletions that cause most alpha-thalassaemia.</p>")
        return False
    n = s.get("alpha_genes")
    if n is None:
        R.h(f"<p class='none'>{esc(s.get('tool', 'wes_hba'))}: alpha-globin genes not counted ("
            + esc(s.get("note") or s.get("call", "")) + ").</p>")
        return False
    n = min(n, 5)
    cis = s.get("cis")
    what = HBA_MEANING[n] + ("; HBQ1 deleted on one chromosome, so most likely both genes on one chromosome (--/aa, "
                             "e.g. --SEA or --MED)" if n == 2 and cis else "")
    R.h(f"<p class='small'>{esc(s.get('tool', ''))}: the depth of the HBA2 and HBA1 exons together "
        f"({s.get('hba_reads', 0)} reads) against chromosome 16 control exons and the laboratory's kit reference "
        f"({esc(HBA_VALIDATION)}). Most people have four genes, two on each chromosome 16. Point variants (e.g. Hb "
        "Constant Spring) are in the variant calls; deletions of the HS-40 enhancer alone are not seen. Confirm by "
        "gap-PCR or MLPA.</p>")
    if n <= 1:
        R.h(f"<div class='box alert'><b>{esc(HBA_MEANING[n].capitalize())}</b>. Confirm by gap-PCR or MLPA before "
            "any clinical conclusion.</div>")
    R.table(["Genes", "Count", "Estimate", "What it means"],
            [["<b>HBA1 + HBA2</b>", tag(str(n) + ("+" if n == 5 else ""),
                                       "t-red" if n <= 1 else "t-amb" if n in (2, 3) else "t-grn"),
              f"{s.get('alpha_estimate', '')}", esc(what)]]
            + ([["HBQ1", "", f"{s.get('hbq1_estimate')}", "two copies expected; one copy with two alpha genes points "
                 "to a deletion of both alpha genes on one chromosome"]] if n == 2 and s.get("hbq1_estimate") is not None
               else []))
    cat = ("hba_disease" if n <= 1 else "hba_trait" if n == 2 else "hba_carrier" if n == 3 else "hba_copy_number")
    R.rows.append((cat, None, ("HBA1/HBA2", f"{n}{'+' if n == 5 else ''} alpha-globin genes"
                               + ("; HBQ1 deleted on one chromosome (cis)" if n == 2 and cis else ""), what)))
    return True


PARALOG_VALIDATION = ("validated on 52 1000 Genomes exomes held out from tuning, against the same people's phased assemblies: "
                      "the one real carrier with a missing copy found, 4 of 101 gene results falsely called carriers; "
                      "simulated one-copy conversions found 56 % (CYP21A2) and 72 % (GBA1), deletions and fusions "
                      "16-37 %; README section 7")
PARALOG_CONF = "low"
PARALOG_SENSITIVITY = "half to three quarters"   # one-copy conversions found held out, simulated (README section 7)
PARALOG_OF = {"CYP21A2": "CYP21A1P", "GBA1": "GBAP1"}
PARALOG_CONFIRM = {"CYP21A2": "long-range PCR of CYP21A2 with sequencing, and MLPA for deletions and fusions",
                   "GBA1": "long-range PCR of GBA1 with sequencing"}


def paralog_section(R, s):
    """Pseudogene-derived disease alleles of CYP21A2 and GBA1 (wes_paralog summary) inside the carrier section.
    Returns the genes that were assessed."""
    R.h("<h3>CYP21A2 and GBA1: disease alleles copied from their pseudogenes</h3>")
    if not s:
        R.h("<p class='none'>Not analysed: no wes_paralog summary given (wes_paralog on the aligned reads). The variant "
            "caller misses the CYP21A2 and GBA1 disease alleles that come from their pseudogenes (gene conversions, "
            "the CYP21A2 30-kb deletion).</p>")
        return set()
    genes = s.get("genes", {})
    calibrated = any(g.get("calibrated") for g in genes.values())
    R.h(f"<p class='small'>{esc(s.get('tool', 'wes_paralog'))} {esc(s.get('version', ''))}: at each site where the "
        "gene and its pseudogene differ, the read pairs with the gene's (healthy) sequence are counted from both loci "
        "and all mapping qualities"
        + (f", against control exons and the laboratory's kit reference ({s.get('kit_reference_exomes', 0)} exomes)"
           if calibrated else "; without a kit reference only gene conversions are looked for, not deletions of "
           "the gene") + f" ({esc(PARALOG_VALIDATION)}). Two healthy copies at a disease site is normal, one a carrier. "
        "A disease allele on a chromosome that also has a healthy copy of the gene (a duplication) is harmless and "
        "can look like a carrier here; which chromosome carries what needs the parents. Other variants of these genes "
        "are in the variant results.</p>")
    rows, done = [], set()
    for gene, g in genes.items():
        found = g.get("found", [])
        if not g.get("assessed"):
            rows.append([f"<b>{esc(gene)}</b>", tag("not assessed", "t-amb"), esc(g.get("status", "")), "", ""])
            continue
        done.add(gene)
        both = any(x.get("copies_missing") == 2 for x in found)
        kind = "t-red" if both else "t-amb" if found else "t-grn"
        label = "both chromosomes" if both else "one chromosome" if len(found) == 1 else \
            f"{len(found)} sites" if found else "none found"
        est = "; ".join(f"{esc(x['name'])}: {x['healthy_copies'] if x.get('healthy_copies') is not None else x.get('healthy_share')}"
                        for x in found)
        rows.append([f"<b>{esc(gene)}</b>", tag(label, kind), esc(g.get("status", "")), est,
                     esc(g.get("disease", ""))])
        cat = "paralog_affected" if both else "paralog_carrier" if found else "paralog_screen"
        R.rows.append((cat, None, (gene, g.get("status", ""), g.get("disease", ""))))
        if both:
            R.h(f"<div class='box alert'><b>{esc(gene)}: {esc(g.get('status', ''))}</b>, consistent with "
                f"{esc(g.get('disease', ''))}. Confirm by {esc(PARALOG_CONFIRM.get(gene, 'a targeted test'))} before "
                "any clinical conclusion.</div>")
    R.table(["Gene", "Disease alleles", "Result", "Healthy copies at the site (2 expected)", "Condition"], rows)
    return done


PMS2_VALIDATION = ("validated on 41 1000 Genomes exomes held out from tuning, against the same people's phased "
                   "assemblies: 113 of 113 real variants carried by a PMS2 copy found, with no false call (the workflow's "
                   "variant caller: 81, with 40 false calls); simulated one-copy ClinVar SNVs found 1,639 of 1,640; "
                   "simulated exon losses found 68 % (exon 15 alone) to 98 % (exons 11-15), no person falsely called; "
                   "README section 7")
PMS2_SENSITIVITY = ("nearly all simulated single-letter variants (small insertions and deletions were not tested) and "
                    "two thirds of simulated losses of exon 15 alone")   # held out, README section 7
PMS2_CONF = "low"
PMS2_CONFIRM = "a PMS2-specific test (long-range PCR of PMS2 with sequencing; MLPA for exon deletions)"


def pms2_section(R, s):
    """PMS2 exons 11-15 read together with PMS2CL (wes_pms2 summary), inside the secondary-findings section.
    Returns True when the exons were assessed."""
    R.h("<h3>PMS2 exons 11-15 (Lynch syndrome), read together with PMS2CL</h3>")
    if not s:
        R.h("<p class='none'>Not analysed: no wes_pms2 summary given (wes_pms2 on the aligned reads). Most reads of "
            "PMS2 exons 12-15 cannot be placed on PMS2 or its copy PMS2CL, so the variant caller does not see "
            "them.</p>")
        return False
    calls = s.get("variants", [])
    rare = [c for c in calls if not c.get("common_in_kit")]
    path = [c for c in rare if "athogenic" in c.get("clinvar", "") and "onflicting" not in c.get("clinvar", "")]
    losses = s.get("exon_losses", [])
    R.h(f"<p class='small'>{esc(s.get('tool', 'wes_pms2'))} {esc(s.get('version', ''))}: every read of PMS2's last "
        "20 kb and of its copy PMS2CL (all mapping qualities) is realigned to PMS2 alone, so the four copies (PMS2 "
        "and PMS2CL, both chromosomes) are read together; a variant of one copy is seen in about a quarter of the "
        "read pairs. Whether a variant lies in PMS2 or in PMS2CL cannot be told from an exome (the share of its "
        "reads the aligner had placed on PMS2 is a hint only)"
        + (f"; exon copies against control exons and the laboratory's kit reference ({s.get('kit_exomes', 0)} "
           "exomes), 4 expected; a loss is called when a run of neighbouring exons is below "
           f"{s.get('settings', {}).get('del_cut', '')} copies and {s.get('settings', {}).get('del_z', '')} of the "
           "kit's standard deviations below 4" if s.get("calibrated") else "; exon copies not assessed (no kit reference)")
        + (f" ({esc(s['kit_warning'])})" if s.get("kit_warning") else "")
        + f" ({esc(PMS2_VALIDATION)}). Variants seen in at least 5 % of the kit's exomes are common (usually PMS2CL "
        "polymorphisms) and not reported as findings.</p>")
    rows = []
    for c in calls:
        cv = c.get("clinvar") or "not in ClinVar"
        kind = "t-red" if c in path else "t-amb" if c in rare else "t-grn"
        rows.append([f"7:{c['pos']} {esc(c['ref'])}&gt;{esc(c['alt'])}", esc(c.get("exon", "")),
                     f"{c['alt_pairs']}/{c['depth']} ({c['af']:.2f}), about {c.get('copies_with_it', '')} of 4 copies",
                     "" if c.get("placed_on_pms2") is None else f"{100 * c['placed_on_pms2']:.0f} %",
                     tag(cv, kind) + (f"<br>{esc(c.get('clinvar_condition', ''))}" if c.get("clinvar_condition") else ""),
                     esc(c.get("in_kit", "")) + (" (common)" if c.get("common_in_kit") else "")])
    if rows:
        R.table(["Variant (GRCh38, PMS2 coordinates)", "Exon", "Read pairs with it", "Reads placed on PMS2", "ClinVar",
                 "Kit exomes with it"], rows)
    copies = s.get("exon_copies", {})
    if copies:
        R.h("<p class='small'>Exon copies (PMS2 + PMS2CL, 4 expected): "
            + ", ".join(f"{esc(e)} {v}" for e, v in sorted(copies.items(), key=lambda x: -int(x[0].split()[-1])))
            + "</p>")
    for c in path:
        note = (f"7:{c['pos']} {c['ref']}>{c['alt']} ({c.get('exon', '')}), ClinVar {c.get('clinvar', '')}"
                + (f" ({c.get('clinvar_condition', '')})" if c.get("clinvar_condition") else ""))
        R.rows.append(("pms2_variant", None, ("PMS2", note, "Lynch syndrome (if in PMS2)")))
        R.h(f"<div class='box alert'><b>PMS2 or PMS2CL: {esc(note)}</b>, in about a quarter of the reads of the "
            f"four copies. If it lies in PMS2 it is a Lynch syndrome finding. Confirm by {esc(PMS2_CONFIRM)} "
            "before any clinical conclusion; report only if the person opted in to secondary findings.</div>")
    for d in losses:
        note = f"{', '.join(d['exons'])}: {d['copies']} of 4 copies"
        R.rows.append(("pms2_exon_loss", None, ("PMS2", note, "Lynch syndrome (if in PMS2)")))
        R.h(f"<div class='box warn'><b>PMS2 or PMS2CL {esc(note)}</b>: an exon lost on one chromosome of PMS2 "
            f"(Lynch syndrome) or of PMS2CL (harmless). Confirm by {esc(PMS2_CONFIRM)}.</div>")
    if not path and not losses:
        R.rows.append(("pms2_screen", None, ("PMS2", s.get("status", ""), "Lynch syndrome")))
    return True


def hla_section(R, hla):
    """HLA types and HLA pharmacogenomic / disease-association alleles (wes_hla), inside the pharmacogenomics section."""
    R.h("<h3>HLA alleles</h3>")
    if not hla:
        R.h("<p class='none'>Not typed: no HLA types given (wes_hla on the aligned reads).</p>")
        return
    R.h(f"<p class='small'>{esc(hla.get('tool', 'wes_hla'))}, IPD-IMGT/HLA {esc(hla.get('database', ''))}. "
        "Two-field (protein-level) alleles from the exome reads; <b>low</b> confidence: T1K quality below "
        f"{esc(hla.get('min_quality', 20))} or candidates that differ in the antigen-recognition exons. Exome typing "
        "resolves these exons only (G groups); drug decisions on an HLA allele are usually confirmed by a clinical HLA test."
        "</p>")
    rows = []
    for g in hla.get("genotypes", []):
        if g["confidence"] == "none":
            gt, kind = esc(g["note"]), "t-amb"
        else:
            gt, kind = f"{esc(g['allele1'])} / {esc(g['allele2'])}", ("t-grn" if g["confidence"] == "high" else "t-amb")
        rows.append([f"<b>{esc(g['gene'])}</b>", gt, tag(g["confidence"], kind),
                     f"{esc(g['quality1'])} / {esc(g['quality2'])}" if g["confidence"] != "none" else "",
                     esc(g["note"]) if g["confidence"] != "none" else ""])
        if g["confidence"] != "none":
            R.rows.append(("hla_type", None, (g["gene"], f"{g['allele1']}/{g['allele2']}", g["confidence"])))
    R.table(["Gene", "Alleles", "Confidence", "Quality (0-60)", "Notes"], rows)
    rows = []
    for a in hla.get("associations", []):
        st = a["status"]
        kind = "t-red" if st == "present" and a["kind"] == "pharmacogenomic" else (
            "t-amb" if st.startswith("present") or "determined" in st else "t-grn")
        rows.append([esc(a["kind"]), f"<b>{esc(a['allele'])}</b>", esc(a["condition"]), tag(st, kind),
                     f"<span class='small'>{esc(a['source'])}</span>"])
        if st.startswith("present"):
            R.rows.append(("pgx" if a["kind"] == "pharmacogenomic" else "hla_association", None,
                           ("HLA-" + a["allele"].split("*")[0] if "*" in a["allele"] else "HLA-DQ",
                            a["allele"], f"{a['condition']} ({st})")))
    R.h("<p class='small'>Pharmacogenomic alleles of CPIC guidelines (the recommendations are in the PharmCAT report "
        "when its outside calls are given) and HLA disease associations. An associated allele raises the risk; it "
        "does not diagnose the disease.</p>")
    R.table(["Kind", "Allele", "Drug or condition", "Status", "Note"], rows)


def load_cnv_summary(path):
    if not path:
        return {}
    try:
        return json.load(opener(path))
    except (OSError, ValueError):
        return {}


def load_clingen_regions(path):
    """ClinGen region curation list (ClinGen_region_curation_list_GRCh38.tsv): recurrent CNV regions with their
    haploinsufficiency and triplosensitivity scores, including population regions scored 40 (dosage sensitivity
    unlikely)."""
    out = []
    if not path:
        return out
    with opener(path) as f:
        ix = None
        for line in f:
            t = line.rstrip("\n").split("\t")
            if line.startswith("#ISCA ID") or (ix is None and t[0] == "ISCA ID"):
                ix = {h.lstrip("#"): i for i, h in enumerate(t)}
                continue
            if line.startswith("#") or ix is None or len(t) < 5:
                continue
            m = re.match(r"(?:chr)?(\w+):(\d+)-(\d+)", t[ix["Genomic Location"]].replace(",", "").strip())
            if not m:
                continue

            def score(col):
                x = t[ix[col]].strip() if col in ix and ix[col] < len(t) else ""
                return int(x) if x.lstrip("-").isdigit() else None
            out.append({"id": t[ix["ISCA ID"]], "name": t[ix["ISCA Region Name"]], "cyto": t[ix.get("cytoBand", 2)],
                        "chrom": norm_chrom(m.group(1)), "start": int(m.group(2)), "end": int(m.group(3)),
                        "hi": score("Haploinsufficiency Score"), "ts": score("Triplosensitivity Score")})
    return out


def cnv_class(total):
    for thr, name in CNV_CLASSES:
        if total >= thr:
            return name
    return "benign"


def cnv_loc(c):
    size = c["length_bp"]
    sz = f"{size / 1e6:.2f} Mb" if size >= 1e6 else (f"{size / 1e3:.1f} kb" if size >= 1e3 else f"{size} bp")
    return f"{c['chrom']}:{c['start'] + 1:,}-{c['end']:,} ({sz})"


def load_cnv_targets(path):
    """wes_cnv per-target TSV -> {chrom: [(start, end, ratio, call_copy), ...]} for the targets used."""
    out = collections.defaultdict(list)
    if not path:
        return None
    with opener(path) as f:
        head = f.readline().rstrip("\n").split("\t")
        ix = {h: i for i, h in enumerate(head)}
        if "ratio" not in ix:
            return None
        for line in f:
            t = line.rstrip("\n").split("\t")
            if t[ix["used"]] != "1" or t[ix["ratio"]] == "NA":
                continue
            cc = t[ix["call_copy"]]
            out[norm_chrom(t[0])].append((int(t[1]), int(t[2]), float(t[ix["ratio"]]),
                                          int(cc) if cc.lstrip("-").isdigit() else None))
    for c in out:
        out[c].sort()
    return out if out else None


def cnv_parent_depth(c, targets):
    """A parent's read depth over the targets of the child's CNV: 'present', 'absent' or 'unclear', with the mean
    ratio. Present: the parent's own call covers half of the targets, the mean ratio moves the same way by >= 0.25,
    or >= 2 consecutive targets each move the same way by >= 0.2 (a parent's CNV can be shorter than the child's
    call); absent: >= 3 targets, no such run and the mean ratio within 0.15 of normal."""
    rows = [t for t in targets.get(c["chrom"], ()) if t[0] < c["end"] and c["start"] < t[1]]
    if not rows:
        return "unclear", None
    r = sum(x[2] for x in rows) / len(rows)
    loss = c["type"] == "DEL"
    same = sum(1 for x in rows if x[3] is not None and ((x[3] < 2) if loss else (x[3] > 2)))
    if c["chrom"] == "X":  # copy numbers differ between the sexes on X; the ratios are on one scale: use them only
        same = 0
    run = best = 0
    for x in rows:
        run = run + 1 if ((x[2] <= 0.8) if loss else (x[2] >= 1.2)) else 0
        best = max(best, run)
    shift = (r <= 0.75) if loss else (r >= 1.25)
    if same >= 0.5 * len(rows) or shift or best >= 2:
        return "present", r
    if len(rows) >= 3 and abs(r - 1) < 0.15:
        return "absent", r
    return "unclear", r


def cnv_parent_status(c, parents):
    """parents: {'mother': per-target ratios or None, ...} -> {parent: (status, ratio)} for the parents given."""
    return {w: cnv_parent_depth(c, t) for w, t in parents.items() if t is not None}


def cnv_evidence(c, K, constraint, regions, origin):
    """ACMG/ClinGen CNV points (Riggs et al., Genet Med 2020), the subset that exome read depth can support.
    origin: 'de novo', 'inherited (unaffected)', 'inherited (affected)', other or None. Returns (codes, notes):
    codes = [(code, points, text)]."""
    loss = c["type"] == "DEL"
    codes, notes = [], []
    key = "hi" if loss else "ts"
    for r in regions:
        if r["chrom"] != c["chrom"] or r["end"] <= c["start"] or c["end"] <= r["start"]:
            continue
        ov = (min(r["end"], c["end"]) - max(r["start"], c["start"])) / max(r["end"] - r["start"], 1)
        sc = r[key]
        if sc == 3 and ov >= 0.8:
            codes.append(("2A", 1.0, f"covers the established {'haploinsufficient' if loss else 'triplosensitive'} "
                                     f"region {r['name']} ({r['cyto']})"))
        elif sc in (3, 2) and ov > 0:
            notes.append(f"overlaps {max(ov, 0.01):.0%} of the ClinGen region {r['name']} ({r['cyto']}; "
                         f"{'HI' if loss else 'TS'} score {sc}): breakpoints decide, review")
        elif sc == 40 and r["start"] <= c["start"] and c["end"] <= r["end"]:
            codes.append(("2F", -1.0, f"inside the ClinGen benign population region {r['name']} "
                                      "(dosage sensitivity unlikely)"))
    names = [g for g, _, _ in c["gene_exons"]]
    if not any(code == "2A" for code, _, _ in codes):
        for g, k, n in c["gene_exons"]:
            hi, ts = K.dosage.get(g, (None, None))
            sc = hi if loss else ts
            whole = n and k >= n
            if sc == 3 and whole:
                codes.append(("2A", 1.0, f"all {n} coding exons of {g}, established "
                                         f"{'haploinsufficient' if loss else 'triplosensitive'} gene (ClinGen 3)"))
                break
            if loss and sc == 3 and k:
                codes.append(("2E", 0.45, f"{k} of {n} coding exons of {g} (ClinGen haploinsufficient): an intragenic "
                                          "deletion; strength 0.45 applied, the exons and reading frame decide (PVS1)"))
                break
            if not loss and k and not whole and hi == 3:
                codes.append(("2I", 0.45, f"intragenic duplication of {k} of {n} exons of {g} (ClinGen haploinsufficient):"
                                          " a tandem duplication can disrupt the gene; position and orientation unknown"))
                break
        else:
            if loss and any((constraint.get(g, (None,))[0] or 9) < 0.35 for g in names):
                g = min(names, key=lambda g: constraint.get(g, (9,))[0] or 9)
                codes.append(("2H", 0.15, f"{g} is loss-of-function intolerant (gnomAD LOEUF "
                                          f"{constraint[g][0]:.2f})"))
            elif loss and any(K.collins.get(g, (0, 0))[0] >= COLLINS_HAPLO for g in names):
                g = max(names, key=lambda g: K.collins.get(g, (0, 0))[0])
                codes.append(("2H", 0.15, f"{g} is predicted haploinsufficient (Collins et al. 2022 pHaplo "
                                          f"{K.collins[g][0]:.2f})"))
    if K.gnomad_cnv:
        m = gnomad_cnv_match(c, K.gnomad_cnv)
        if m and m[4] >= 0.01:
            codes.append(("4O", -1.0, f"{c['type']} of the same extent in {m[4]:.1%} of gnomAD exomes of the "
                                      f"{m[5].upper()} group ({int(m[2])} of {int(m[3])} in all): common in the population"))
        elif m:
            notes.append(f"gnomAD v4.1 exome CNVs: {int(m[2])} of {int(m[3]):,} carriers of a {c['type']} of the "
                         f"same extent (highest group {m[5].upper()} {m[4]:.3%})")
        else:
            notes.append("not among the rare gnomAD v4.1 exome CNVs (464,297 exomes)")
    sens = sorted(((K.collins[g][0 if loss else 1], g) for g in names if g in K.collins), reverse=True)
    top = [f"{g} {x:.2f}" for x, g in sens if x >= (COLLINS_HAPLO if loss else COLLINS_TRIPLO)]
    if top:
        notes.append(f"predicted {'haploinsufficient' if loss else 'triplosensitive'} genes (Collins et al. 2022 "
                     f"{'pHaplo' if loss else 'pTriplo'}): " + ", ".join(top[:6]) + (" ..." if len(top) > 6 else ""))
    n_genes = len(names)
    lim = (25, 35) if loss else (35, 50)
    if n_genes >= lim[1]:
        codes.append(("3C", 0.9, f"{n_genes} protein-coding genes"))
    elif n_genes >= lim[0]:
        codes.append(("3B", 0.45, f"{n_genes} protein-coding genes"))
    if origin == "de novo":
        codes.append(("5A", 0.45 if any(K.pheno.gene_terms.get(g) for g in names) else 0.15,
                      "de novo (absent from both parents' read depth); points depend on the phenotype match"))
    elif origin == "inherited (unaffected)":
        codes.append(("5B", -0.3, "inherited from a parent reported unaffected"))
    elif origin == "inherited (affected)":
        notes.append("inherited from an affected parent: segregates with the condition (5D needs more family members)")
    return codes, notes


# ------------------------------------------------------------------ reanalysis: changes since a previous report
TSV_COLS = ["sample", "category", "gene", "chrom", "pos", "ref", "alt", "genotype", "depth", "alt_fraction", "hgvs_c",
            "hgvs_p", "effect", "gnomad_af", "gnomad_grpmax_af", "gnomad_faf95", "gnomad_nhomalt", "alphamissense",
            "spliceai", "clinvar", "clinvar_review", "clinvar_condition", "qc_flags", "confidence", "note",
            "acmg_class", "acmg_points", "acmg_codes", "transcript", "hgvs_refseq", "hgvs_g", "panel", "literature"]
# how much a finding matters when it appears, changes or disappears: 3 reported result, 2 needs review, 1 listed,
# 0 not compared (low-confidence CNVs are mostly artefacts and change with every panel)
CHANGE_TIER = {"diagnostic": 3, "acmg_sf_reportable": 3, "de_novo": 3, "upd": 3, "cnv_pathogenic": 3,
               "cnv_likely_pathogenic": 3, "pathogenic_review": 2, "clinvar_leans_pathogenic": 2, "acmg_sf_review": 2, "acmg_sf_not": 2,
               "de_novo_possible": 2, "candidate": 2, "carrier": 2, "pgx": 2, "pgx_pharmcat": 2, "apoe": 2,
               "cnv_uncertain_significance": 2, "cnv_low_confidence": 0, "ranked_gene": 0, "unread_known_variants": 0,
               "known_variant_in_reads": 2,
               "sv_of_interest": 2, "mei_of_interest": 2,
               "mito_pathogenic": 3, "repeat_expansion": 3, "smn_absent": 3, "hba_disease": 3, "strc_absent": 3,
               "ncf1_affected": 3, "paralog_affected": 3, "pms2_exon_loss": 3, "pms2_variant": 2, "mito_candidate": 2,
               "mosaic_candidate": 2, "smn_carrier": 2, "hba_carrier": 2, "strc_carrier": 2, "ncf1_carrier": 2,
               "paralog_carrier": 2}
CHANGE_LABEL = {"known_variant_in_reads": "known disease variant in the reads, not called", "diagnostic": "diagnostic finding", "clinvar_leans_pathogenic": "ClinVar conflict, mostly pathogenic",
                "pathogenic_review": "pathogenic, inheritance fit unclear",
                "acmg_sf_reportable": "secondary finding", "acmg_sf_review": "secondary-finding gene, review",
                "acmg_sf_not": "secondary-finding gene, not reportable", "de_novo": "de novo",
                "de_novo_possible": "possibly de novo", "candidate": "candidate",
                "candidate_inheritance_not_met": "candidate, inheritance not met", "carrier": "carrier",
                "carrier_second_allele": "rare variant beside a recessive allele",
                "low_penetrance": "low-penetrance allele", "pgx": "pharmacogenomic genotype",
                "pgx_pharmcat": "PharmCAT diplotype", "clinvar_drug_response": "ClinVar drug response",
                "risk_allele": "risk allele", "apoe": "APOE genotype", "clinvar_association": "ClinVar association",
                "phenotype_match": "phenotype-matched gene", "upd": "uniparental disomy",
                "cnv_high_confidence": "high-confidence CNV, not of clinical interest",
                "sv_of_interest": "structural variant of interest", "sv_review": "structural variant, review",
                "sv_retrocopy": "retrocopy", "mei_of_interest": "mobile-element insertion of interest",
                "mei_review": "mobile-element insertion, review"}
CNV_MIN_OVERLAP = 0.5  # reciprocal overlap for a CNV or UPD segment to be the same event in both reports
# share of the previous report's listed variants called with the same genotype now: GIAB exomes 0.72-1.00 for the
# same person (re-called, another sequencing run), at most 0.58 for a parent or child and 0.40 for unrelated people
SAME_SAMPLE_MIN = 0.65
SAME_SAMPLE_SITES = 20


def change_tier(cat):
    return CHANGE_TIER.get(cat, 1)


def change_label(cat):
    if cat in CHANGE_LABEL:
        return CHANGE_LABEL[cat]
    if cat.startswith("cnv_"):
        return "CNV, " + cat[4:].replace("_", " ")
    return cat.replace("_", " ")


def knowledge_releases(args, vcf_path):
    """Release markers of the inputs, written to the TSV header so a later report can say what changed."""
    rel = {}
    try:
        with opener(vcf_path) as f:
            for line in f:
                if not line.startswith("##"):
                    break
                if line.startswith("##SnpEffVersion="):
                    rel["snpeff"] = line.split("=", 1)[1].strip().strip('"').split(" (")[0]
                elif line.startswith("##SnpEffCmd=") and "snpeff" in rel:
                    m = re.search(r"\s(GRCh\S+)\s", line)
                    if m:
                        rel["snpeff"] += " " + m.group(1)
    except OSError:
        pass
    for key, path in (("hpo", args.hpo_annotations), ("hpo", args.hpo_genes)):
        if path and key not in rel:
            with opener(path) as f:
                for line in f:
                    if not line.startswith("#"):
                        break
                    m = re.match(r"#(?:version|date):\s*(\S+)", line)
                    if m:
                        rel[key] = m.group(1)
    for key, path in (("clingen_dosage", args.clingen_dosage), ("clingen_regions", args.clingen_regions)):
        if path:
            with opener(path) as f:
                for line in f:
                    if not line.startswith("#"):
                        break
                    m = re.match(r"#(\d{1,2} \w+, ?\d{4})\s*$", line)
                    if m:
                        rel[key] = m.group(1)
    if getattr(args, "mane", None):
        m = re.search(r"v\d+\.\d+", os.path.basename(args.mane))
        rel["mane"] = m.group(0) if m else mane_release(args.mane)
    if getattr(args, "vcep_rules", None):
        rel["vcep_rules"] = load_vcep_rules(args.vcep_rules)[1][:80]
    if getattr(args, "erepo", None):
        with opener(args.erepo) as f:
            first = f.readline().rstrip("\n").split("\t")
        rel["erepo"] = " ".join(first[1:3])[:80] if first[0] == "# source" else os.path.basename(args.erepo)
    if getattr(args, "mave", None):
        with opener(args.mave) as f:
            first = f.readline().rstrip("\n").split("\t")
        rel["mave"] = " ".join(first[1:3])[:80] if first[0] == "# source" else os.path.basename(args.mave)
    if getattr(args, "gene_disease", None):
        _gd, src = load_gene_disease(args.gene_disease)
        rel["gene_disease"] = "; ".join(f"{k} {v.replace('sha256:', '')[:12]}" for k, v in src.items())
    if args.gencc:
        with opener(args.gencc) as f:
            header = [h.strip('"') for h in f.readline().rstrip("\n").split("\t")]
            if "submitted_run_date" in header:
                i, best = header.index("submitted_run_date"), ""
                for line in f:
                    t = line.split("\t")
                    if len(t) > i and re.match(r'"?\d{4}-\d{2}-\d{2}', t[i]):
                        best = max(best, t[i].strip('"')[:10])
                if best:
                    rel["gencc"] = best
    return rel


def load_previous(path):
    """An earlier report's TSV -> (meta, rows). Reports before 0.10.0 have no report_meta rows."""
    meta, rows, header = {}, [], None
    with opener(path) as f:
        for line in f:
            line = line.rstrip("\r\n")
            if header is None:
                header = line.split("\t")
                if "category" not in header or "gene" not in header:
                    raise SystemExit("--previous-tsv is not a wes_clinical_report TSV (no category/gene columns)")
            elif line:
                t = line.split("\t")
                r = dict(zip(header, t + [""] * (len(header) - len(t))))
                if r["category"] == "report_meta":
                    meta[r["gene"]] = r.get("note", "")
                elif not r["category"].startswith("change_"):
                    rows.append(r)
    return meta, rows


def finding_key(r):
    """(kind, identity): a variant, a region (CNV/UPD; matched by overlap later) or a gene-level result."""
    cat = r["category"]
    if cat == "upd" or cat.startswith("cnv_"):
        m = re.search(r"; end (\d+)$", r.get("note", ""))
        end = int(m.group(1)) if m else int(r["pos"] or 0)
        typ = (r.get("genotype") or r.get("alt", "")).split()[0].strip("<>")
        return ("region", ("upd" if cat == "upd" else "cnv", norm_chrom(r["chrom"]), int(r["pos"] or 0), end, typ))
    if r.get("pos"):
        return ("var", (norm_chrom(r["chrom"]), int(r["pos"]), r["ref"], r["alt"]))
    return ("gene", (cat, r["gene"]))


def group_findings(rows):
    """key -> {"cats": set, "row": highest-tier row}; rows of tier 0 are not compared."""
    out = {}
    for r in rows:
        t = change_tier(r["category"])
        if t == 0:
            continue
        k = finding_key(r)
        e = out.setdefault(k, {"cats": set(), "row": r, "tier": t})
        e["cats"].add(r["category"])
        if t > e["tier"]:
            e["row"], e["tier"] = r, t
    return out


def overlap_frac(a, b):
    """Reciprocal overlap of two (start, end) intervals."""
    ov = min(a[1], b[1]) - max(a[0], b[0])
    if ov <= 0:
        return 0.0
    return min(ov / max(1, a[1] - a[0]), ov / max(1, b[1] - b[0]))


def match_regions(prev, cur):
    """Pairs previous to current region findings of the same kind and type by reciprocal overlap."""
    pairs, used = {}, set()
    for pk in [k for k in prev if k[0] == "region"]:
        fam, c, s, e, typ = pk[1]
        best, bo = None, CNV_MIN_OVERLAP
        for ck in cur:
            if ck[0] != "region" or ck in used:
                continue
            f2, c2, s2, e2, t2 = ck[1]
            if (f2, c2, t2) == (fam, c, typ):
                o = overlap_frac((s, e), (s2, e2))
                if o >= bo:
                    best, bo = ck, o
        if best:
            pairs[pk] = best
            used.add(best)
    return pairs


def finding_name(k, r):
    kind, ident = k
    if kind == "var":
        what = r.get("hgvs_p") or r.get("hgvs_c") or ""
        return f"{r.get('gene', '')} {what} ({ident[0]}:{ident[1]} {ident[2]}>{ident[3]})".replace("  ", " ")
    if kind == "region":
        fam, c, s, e, typ = ident
        genes = r.get("gene", "")
        genes = genes if len(genes) <= 40 else genes[:40].rsplit(",", 1)[0] + ",..."
        return f"{r.get('genotype', typ)} {c}:{s:,}-{e:,}" + (f" ({genes})" if genes else "")
    return f"{r.get('gene', '')} ({change_label(r['category'])})"


def finding_state(e):
    """Short text of what a report said about a finding."""
    if e is None:
        return "not listed"
    r = e["row"]
    parts = [", ".join(change_label(c) for c in sorted(e["cats"], key=lambda c: -change_tier(c)))]
    if r.get("pos") and r["category"] != "upd" and not r["category"].startswith("cnv_"):
        parts.append(f"ClinVar {(r.get('clinvar') or 'not listed').replace('_', ' ')}"
                     + (f" ({r['clinvar_review'].replace('_', ' ')})" if r.get("clinvar_review") else ""))
        if r.get("acmg_class"):
            parts.append(f"ACMG {r['acmg_class']} ({r.get('acmg_points', '')} points)")
        if r.get("genotype"):
            parts.append(r["genotype"])
    elif r.get("genotype"):
        g = r["genotype"] if len(r["genotype"]) <= 120 else r["genotype"][:120].rsplit(" OR ", 1)[0] + " OR ..."
        parts.append(g + (f": {r['note']}" if r.get("note") and not r.get("pos") else ""))
    return "; ".join(p for p in parts if p)


def same_af(a, b):
    try:
        fa, fb = float(a or 0), float(b or 0)
    except ValueError:
        return a == b
    return abs(fa - fb) <= max(1e-6, 0.1 * max(fa, fb))


def change_reasons(pe, ce, v=None):
    """Why a finding differs between the reports, from the fields the TSVs share (and the current call v)."""
    p = pe["row"] if pe else None
    c = ce["row"] if ce else None
    out = []
    if p is not None and c is None and p.get("pos") and finding_key(p)[0] == "var":
        if v is None:
            return ["no longer in the variant calls (not called, or removed by the QC filters)"]
        c = {"clinvar": v.clnsig, "clinvar_review": v.revstat, "genotype": v.gt, "gnomad_af": fmt_af(v.af),
             "qc_flags": ";".join(v.flags)}
    if p is None or c is None:
        return out
    if pe and ce and pe["cats"] != ce["cats"]:
        add, drop = ce["cats"] - pe["cats"], pe["cats"] - ce["cats"]
        out.append("; ".join(([f"now {', '.join(change_label(x) for x in sorted(add))}"] if add else [])
                             + ([f"no longer {', '.join(change_label(x) for x in sorted(drop))}"] if drop else [])))
    if (p.get("clinvar") or "") != (c.get("clinvar") or ""):
        out.append(f"ClinVar {(c.get('clinvar') or 'not listed').replace('_', ' ')} "
                   f"(was {(p.get('clinvar') or 'not listed').replace('_', ' ')})")
    elif (p.get("clinvar_review") or "") != (c.get("clinvar_review") or "") and p.get("clinvar"):
        out.append(f"ClinVar review {c.get('clinvar_review', '').replace('_', ' ')} "
                   f"(was {p.get('clinvar_review', '').replace('_', ' ')})")
    if "acmg_class" in c and (p.get("acmg_class") or "") != (c.get("acmg_class") or "") \
            and (p.get("acmg_class") or c.get("acmg_class")):
        out.append(f"ACMG class {c.get('acmg_class') or 'none'} (was {p.get('acmg_class') or 'none'})")
    if (p.get("genotype") or "") != (c.get("genotype") or "") and p.get("genotype") and c.get("genotype"):
        out.append(f"genotype {c['genotype']} (was {p['genotype']})")
    if p.get("pos") and not same_af(p.get("gnomad_af"), c.get("gnomad_af")):
        out.append(f"gnomAD frequency {c.get('gnomad_af') or 'absent'} (was {p.get('gnomad_af') or 'absent'})")
    if (p.get("qc_flags") or "") != (c.get("qc_flags") or ""):
        out.append(f"QC flags {c.get('qc_flags') or 'none'} (was {p.get('qc_flags') or 'none'})")
    if not p.get("pos") and (p.get("note") or "") != (c.get("note") or "") and c.get("note") is not None:
        out.append("interpretation text changed")
    return out


def reanalysis(prev_meta, prev_rows, cur_rows, variants, cur_meta):
    """Compares an earlier report's findings with this one's -> (changes, check), changes sorted most important
    first: dicts with kind (new/changed/removed), tier, name, before, now, why, row (for the TSV)."""
    prev, cur = group_findings(prev_rows), group_findings(cur_rows)
    by_key = {(norm_chrom(v.chrom), v.pos, v.ref, v.alt): v for v in variants}
    gts = {k: e["row"].get("genotype", "").replace("|", "/") for k, e in prev.items() if k[0] == "var"}
    pairs = match_regions(prev, cur)
    for pk, ck in pairs.items():  # matched regions share the current key
        prev[ck] = prev.pop(pk)
    changes = []
    for k in sorted(set(prev) | set(cur), key=str):
        pe, ce = prev.get(k), cur.get(k)
        v = by_key.get(k[1]) if k[0] == "var" else None
        if pe and ce:
            cat_change = pe["cats"] != ce["cats"]
            why = change_reasons(pe, ce)
            if not cat_change and not [w for w in why if not w.startswith(("QC flags", "gnomAD frequency",
                                                                            "ClinVar review"))]:
                continue
            kind = "changed"
        else:
            kind = "new" if ce else "removed"
            why = change_reasons(pe, ce, v) if pe else []
        if kind == "removed" and not why:
            why = ["the evidence in both reports is the same: the report's rules or a knowledge file changed "
                   "(gene-disease validity, phenotype, dosage)"]
        if kind == "new" and k[0] == "var" and v is not None and not why:
            why = ["not in the previous report"]
        tier = max(pe["tier"] if pe else 0, ce["tier"] if ce else 0)
        e = ce or pe
        changes.append({"kind": kind, "tier": tier, "key": k, "name": finding_name(k, e["row"]),
                        "before": finding_state(pe), "now": finding_state(ce), "why": "; ".join(why),
                        "row": e["row"]})
    order = {"new": 0, "changed": 1, "removed": 2}
    changes.sort(key=lambda x: (-x["tier"], order[x["kind"]], x["name"]))
    # same person? The previous report's variants should nearly all be called now, with the same genotype
    found = sum(1 for k, g in gts.items() if k[1] in by_key and by_key[k[1]].gt.replace("|", "/") == g)
    check = {"sites": len(gts), "found": found,
             "same_sample": None if len(gts) < SAME_SAMPLE_SITES else found / len(gts) >= SAME_SAMPLE_MIN}
    return changes, check


def reanalysis_html(changes, check, prev_meta, cur_meta, prev_name):
    """(summary bullet, section) for the report."""
    n = collections.Counter(c["kind"] for c in changes if c["tier"] >= 2)
    n_all = collections.Counter(c["kind"] for c in changes)
    when = prev_meta.get("date", "")
    pv = prev_meta.get("wes_clinical_report", "")
    ident = f"version {pv}, {when}" if pv else "a version before 0.10.0, date not recorded"
    top = [c for c in changes if c["tier"] == 3]
    bullet = (f"<li><b>Reanalysis</b> (previous report {esc(ident)}): <b>{n['new']}</b> new, <b>{n['changed']}</b> "
              f"changed and <b>{n['removed']}</b> no longer reported results or findings to review"
              + (": " + ", ".join(f"{esc(c['kind'])} {esc(c['name'])}" for c in top[:6]) if top else "")
              + f"; {sum(n_all.values()) - sum(n.values())} lower-tier changes"
              + ("; <b>the previous report may be of another sample</b>" if check["same_sample"] is False else "")
              + "</li>")
    s = ["<h2>Changes since the previous report</h2>"]
    s.append(f"<p class='small'>Compared with {esc(prev_name or 'the previous report')} ({esc(ident)}). Findings are "
             "matched by variant, by gene for gene-level results, and by at least 50% reciprocal overlap for CNVs and "
             "uniparental disomy. A change lists what each report said and the evidence that differs; when the "
             "evidence is the same, the report's rules or the gene-level knowledge changed. Low-confidence CNVs are "
             "not compared.</p>")
    if check["same_sample"] is False:
        s.append(f"<div class='box alert'>Only {check['found']} of the previous report's {check['sites']} listed "
                 f"variants ({check['found'] / check['sites']:.0%}) have the same genotype in the current calls: the "
                 "previous report is probably of another sample (a relative shares at most about 60%, the same person "
                 "re-sequenced more than 70%). The changes below are not a reanalysis.</div>")
    elif check["same_sample"] is None:
        s.append(f"<p class='small'>The previous report lists {check['sites']} variants, too few to check that it is "
                 "of the same person.</p>")
    else:
        s.append(f"<p class='small'>Same person: {check['found']} of the previous report's {check['sites']} listed "
                 f"variants ({check['found'] / check['sites']:.0%}) have the same genotype in the current calls.</p>")
    keys = ["wes_clinical_report", "date", "clinvar", "snpeff", "hpo", "gencc", "clingen_dosage", "clingen_regions"]
    names = {"wes_clinical_report": "Report version", "date": "Date", "clinvar": "ClinVar",
             "snpeff": "SnpEff database", "hpo": "HPO",
             "gencc": "GenCC (latest submission)", "clingen_dosage": "ClinGen dosage list",
             "clingen_regions": "ClinGen region list"}
    vrows = [[esc(names[k]), esc(prev_meta.get(k, "not recorded")), esc(cur_meta.get(k, "not given"))
              + ("" if prev_meta.get(k) == cur_meta.get(k) or not prev_meta.get(k) else " <b>(changed)</b>")]
             for k in keys if prev_meta.get(k) or cur_meta.get(k)]
    s.append("<table class='small'><thead><tr><th>Input</th><th>Previous</th><th>Now</th></tr></thead><tbody>"
             + "".join("<tr>" + "".join(f"<td>{x}</td>" for x in r) + "</tr>" for r in vrows) + "</tbody></table>"
             "<p class='small'>" + ("" if prev_meta.get("clinvar") and cur_meta.get("clinvar") else
                                    "The ClinVar release is known only from the release's MANIFEST.tsv. ")
             + "ClinVar changes show per variant below.</p>")
    kind_tag = {"new": "t-red", "changed": "t-amb", "removed": "t-blu"}

    def table(rows):
        if not rows:
            return "<p class='none'>None.</p>"
        return ("<table><thead><tr><th>Change</th><th>Finding</th><th>Previous report</th><th>This report</th>"
                "<th>What differs</th></tr></thead><tbody>"
                + "".join(f"<tr><td>{tag(c['kind'], kind_tag[c['kind']])}</td><td><b>{esc(c['name'])}</b></td>"
                          f"<td>{esc(c['before'])}</td><td>{esc(c['now'])}</td><td>{esc(c['why'])}</td></tr>"
                          for c in rows) + "</tbody></table>")
    main = [c for c in changes if c["tier"] >= 2]
    s.append(f"<h3>Results and findings to review ({len(main)})</h3>")
    s.append(table(main))
    low = [c for c in changes if c["tier"] == 1]
    s.append(f"<h3>Other listed variants and associations ({len(low)})</h3>")
    s.append(table(low[:40]))
    if len(low) > 40:
        s.append(f"<p class='small'>{len(low) - 40} more in the TSV output (category change_*).</p>")
    return bullet, "\n".join(s)


# ============================================================================ combined gene ranking
# One ranked list of candidate genes from the variant evidence and the phenotype (ROADMAP item 3). Each variant gets a
# probability of pathogenicity from its ACMG points by the Bayesian framework the point system rests on (Tavtigian et
# al., Genet Med 2018 and 2020: odds of pathogenicity 350^(points / 8), prior 0.1), or from its ClinVar class where
# that is higher (pathogenic 0.99, likely pathogenic 0.90). A gene's variant score is its best variant (for a recessive
# gene with two heterozygous variants, the geometric mean of the two best), multiplied by RANK["misfit"] when the
# genotype does not fit the gene's inheritance. The gene's score is
#     log(variant score) + RANK["w"] * log(phenotype match + RANK["eps"])
# where the phenotype match is the best disease's share of the patient's phenotype information (section 3). The
# weights were chosen on spike-in patients of the tuning diseases (tests/ranking_eval.py, README section 7).
RANK = {"w": 4, "eps": 0.05, "misfit": 0.3, "lowconf": 0.3}  # lowconf: set from the lab exomes, README 7
RANK_PRIOR = 0.1
TWO_HIT = "autosomal recessive: possibly two disease-causing alleles:"  # note of a carrier with an automated P/LP second allele
RANK_TOP = 10  # genes shown in the ranked table (all ranked genes are in the TSV)
RANK_CONFIDENCE = ("moderate: in 1,434 published patients held out from tuning, the disease gene was first in 92% "
                   "and among the first five in 96%")  # of the ranking statement in the plain-language summary


def points_post(points, prior=RANK_PRIOR):
    """Posterior probability of pathogenicity from ACMG points (Tavtigian et al. 2020)."""
    op = 350 ** (points / 8)
    return op * prior / ((op - 1) * prior + 1)


def clinvar_post(v):
    if not is_plp(v) or (v.stars or 0) < 1:
        return 0.0
    t = clin_terms(v)
    return 0.99 if "pathogenic" in t else 0.90


def rank_parts(feat, p=None):
    """(variant score, phenotype match or None) of one gene from its features: entries [(posterior, fits,
    zygosity[, low confidence])], recessive_only, phenotype. A low-confidence call (low_confidence: in GIAB every
    false-positive finding was one) counts its posterior times lowconf."""
    p = p or RANK
    best = 0.0
    entries = [(e[0] * (p.get("lowconf", 1.0) if len(e) > 3 and e[3] else 1.0),) + tuple(e[1:3])
               for e in feat["entries"]]
    fit = [e for e in entries if e[1]]
    if fit:
        if feat["recessive_only"]:
            hom = [e[0] for e in fit if e[2] != "het"]
            het = sorted((e[0] for e in fit if e[2] == "het"), reverse=True)
            cand = hom + ([math.sqrt(het[0] * het[1])] if len(het) >= 2 else het[:1])
            best = max(cand)
        else:
            best = max(e[0] for e in fit)
    mis = max((e[0] for e in entries if not e[1]), default=0.0) * p["misfit"]
    return max(best, mis, 1e-9), feat["phenotype"]


def rank_score(feat, p=None):
    p = p or RANK
    v, ph = rank_parts(feat, p)
    return math.log(v) + (p["w"] * math.log(ph + p["eps"]) if ph is not None else 0.0)


def rank_genes(features, p=None):
    """[(score, gene)] best first; ties by gene name."""
    return sorted(((rank_score(f, p), g) for g, f in features.items()), key=lambda x: (-x[0], x[1]))


# ============================================================================ plain-language summary
# Every finding row of the report (R.rows) that has a clinical or biological meaning becomes a statement here, with
# its confidence and whether it needs confirmation; a statement without a row behind it is context (what was tested,
# sample quality, what could not be seen). tests/test_clinical_report.py checks both directions.
PLAIN_ROWS = ("diagnostic", "pathogenic_review", "clinvar_leans_pathogenic", "low_penetrance", "candidate", "candidate_inheritance_not_met",
              "de_novo", "de_novo_possible", "phenotype_match", "cnv_pathogenic", "cnv_likely_pathogenic",
              "cnv_uncertain_significance", "cnv_likely_benign", "cnv_benign", "upd", "mosaic_candidate", "mito_pathogenic", "mito_candidate",
              "acmg_sf_reportable", "acmg_sf_review", "acmg_sf_not", "carrier", "carrier_second_allele", "pgx", "pgx_pharmcat",
              "clinvar_drug_response", "risk_allele", "apoe", "clinvar_association", "hla_association", "hla_type",
              "kir_genotype", "blood_group", "haplogroup", "ancestry", "trait", "age_change", "panel_applied", "panel_suggested", "ranked_gene", "sample_contamination",
              "sample_relative", "repeat_expansion", "repeat_possible", "smn_absent", "smn_carrier",
              "smn_copy_number", "hba_disease", "hba_trait", "hba_carrier", "hba_copy_number", "paralog_affected",
              "paralog_carrier", "paralog_screen", "pms2_variant", "pms2_exon_loss", "pms2_screen",
              "strc_absent", "strc_carrier", "strc_copy_number", "ncf1_affected", "ncf1_carrier", "ncf1_screen",
              "sv_of_interest", "sv_review", "sv_retrocopy", "mei_of_interest", "mei_review", "read_together", "unread_known_variants",
              "known_variant_in_reads")
# finding rows the summary leaves out on purpose: CNVs that are not of clinical interest (the report lists them for
# review). Every other category must be in PLAIN_ROWS: a new analysis without a statement fails plain_check.
PLAIN_SKIP = ("cnv_high_confidence", "cnv_low_confidence")
PLAIN_TOP = 5  # candidates and other long lists: the first few by the report's order, the rest counted
# total runs of homozygosity >= 1 Mb (bcftools roh on the exome) of the GIAB exomes HG001-HG007, all children of
# unrelated parents (report 0.20.0 on Galaxy, README section 7): the totals split into 6-26 and 161-187 Mb, so a
# total in this range says nothing about parental relatedness
GIAB_ROH_MB = (6, 187)


class Stmt:
    __slots__ = ("text", "confidence", "confirm", "rows")

    def __init__(self, text, confidence="", confirm="", rows=()):
        self.text, self.confidence, self.confirm, self.rows = text, confidence, confirm, list(rows)


def _plain_variant(v, sex):
    """'GENE c.123A>G (p.Lys41Arg), one copy' in words."""
    name = v.hgvs_p or v.hgvs_c or f"{v.chrom}:{v.pos} {v.ref}>{v.alt}"
    if v.hgvs_p and v.hgvs_c:
        name = f"{v.hgvs_c} ({v.hgvs_p})"
    hemi = v.chrom in ("X", "Y") and sex == "male" and v.zyg != "het"
    copies = ("one copy (hemizygous, the only X/Y copy)" if hemi else
              "two copies (homozygous)" if v.zyg == "hom" else "one copy (heterozygous)")
    n, _pm = variant_literature(v)
    return f"{v.gene} {name}, {copies}" + (f", described in {n} article{'s' if n != 1 else ''} (PubTator3)" if n else "")


GENE_CONDITIONS = {}  # gene -> {MONDO number: (validity, submitters, ClinGen)}; set by build() from --gencc


def condition_names(v):
    """ClinVar's condition names of a variant without placeholders, best first (conditions.py)."""
    ids = (v.info or {}).get("CLNDISDB")
    return [n for n, _i in conditions.choose(conditions.parse(v.clndn, ids if isinstance(ids, str) else ""),
                                             GENE_CONDITIONS.get(v.gene))]


def _plain_condition(v):
    """The ClinVar condition of a variant, readable, or ''."""
    names = condition_names(v)
    return names[0] + (f" (and {len(names) - 1} more)" if len(names) > 1 else "") if names else ""


def _plain_conf(v, base="high"):
    """Confidence of a variant statement: the call's own reliability lowers it."""
    lc = low_confidence(v)
    if lc:
        return "low (" + ", ".join(lc) + ")"
    if base == "high" and (v.stars or 0) < 1 and v.clnsig:
        return "moderate (ClinVar assertion without review criteria)"
    return base


def _n(k, one, many=None):
    return f"{k} {one if k == 1 else (many or one + 's')}"


def _pct(text):
    """'m.3243A>G heteroplasmic 0.25' / '1:100 C>T VAF 0.183' -> the trailing fraction as a percentage."""
    m = re.match(r"(.*?)\s*(?:VAF\s*)?(\d*\.\d+)$", text)
    return f"{m.group(1)} ({100 * float(m.group(2)):.0f}%)" if m else text


PLAIN_CHANGES = 25  # findings to review named in the summary; changed results are always named


def plain_changes(changes, check, prev_meta):
    """Statements on the reanalysis: every changed result by name, then the findings to review, then a count."""
    when = f" of {prev_meta['date']}" if prev_meta.get("date") else ""
    if check["same_sample"] is False:
        return [Stmt(f"The previous report{when} is probably of another person: only {check['found']} of its "
                     f"{check['sites']} variants are in this sample. The two reports are not compared here.", "",
                     "check against the sample records")]
    if not changes:
        return [Stmt(f"Nothing changed since the previous report{when}: no finding is new, different or gone.")]
    def words(state):
        """genotypes in words"""
        return "; ".join({"0/1": "one copy", "1/0": "one copy", "0|1": "one copy", "1|0": "one copy", "1/1": "two copies",
                          "1|1": "two copies"}.get(x, x) for x in state.split("; "))

    s = []
    for tier, what in ((3, "result"), (2, "finding to review")):
        sel = [c for c in changes if c["tier"] == tier]
        for c in sel if tier == 3 else sel[:PLAIN_CHANGES]:
            if c["kind"] == "new":
                t = f"New {what}: {c['name']}: {words(c['now'])}"
            elif c["kind"] == "removed":
                t = f"No longer reported ({what}): {c['name']}. Before: {words(c['before'])}"
            else:
                t = f"Changed {what}: {c['name']}. Before: {words(c['before'])}. Now: {words(c['now'])}"
            s.append(Stmt(t + (f". Why: {c['why']}" if c["why"] and c["kind"] != "new" else "") + "."))
        if tier == 2 and len(sel) > PLAIN_CHANGES:
            s.append(Stmt(f"{len(sel) - PLAIN_CHANGES} more findings to review changed; the report lists them."))
    if not s:
        s.append(Stmt(f"No result and no finding to review changed since the previous report{when}."))
    n = sum(c["tier"] < 2 for c in changes)
    if n:
        s.append(Stmt(f"{n} other listed variant{'s' if n > 1 else ''} changed (associations, drug responses, candidates "
                      "that do not fit the inheritance); the report lists them."))
    return s


def plain_sections(R, F):
    """[(heading, [Stmt])] from the report's finding rows and the facts F collected while building the report."""
    rows = list(enumerate(R.rows))
    by = collections.defaultdict(list)
    for i, (cat, v, note) in rows:
        by[cat].append((i, v, note))
    sex = F.get("sex", "unknown")
    out = []
    seen = {}  # variant -> its statement: a variant found by several analyses is described once

    def once(stmts, v, i, make, extra):
        """Append make() for variant v (row i), or add extra to the statement that already describes it."""
        k = v.key()
        if k in seen:
            if extra:
                seen[k].text += " " + extra
            seen[k].rows.append(i)
            return
        st = make()
        seen[k] = st
        stmts.append(st)

    # -------------------------------------------------------------- the test
    s = []
    qc = F.get("qc", {})
    q = []
    if qc.get("mean_target_cov") is not None:
        q.append(f"the targeted exons were read {qc['mean_target_cov']:.0f} times on average")
    if qc.get("pct_20X") is not None:
        q.append(f"{qc['pct_20X']:.0f}% of them at least 20 times (the usual clinical requirement is 90-95%)")
    s.append(Stmt(f"Sample {F.get('sample', '')}: exome sequencing, genetic sex {sex}"
                  + (f" (sex chromosomes from read depth: {F['cnv_sex']})" if F.get("cnv_sex") else "") + ". "
                  + ("; ".join(q).capitalize() + "." if q else "Coverage was not given, so a negative result cannot be "
                                                              "told apart from missing data.")))
    for w in F.get("warnings", []):
        s.append(Stmt("Quality warning: " + w, "", "check before relying on the results"))
    for i, _v, note in by["sample_contamination"]:
        s.append(Stmt(f"About {note[1]} of the DNA comes from another person (contamination).", "moderate",
                      "repeat the sample if a result depends on it", [i]))
    rel = by["sample_relative"]
    if rel:
        s.append(Stmt("The genotypes relate this sample to other samples of the laboratory: "
                      + "; ".join(f"{n[1]} ({n[2]})" for _i, _v, n in rel) + ". A duplicate means a sample mix-up or "
                      "the same person tested twice; a relative is expected only for family members tested together.",
                      "high", "check against the sample records", [i for i, _v, _n in rel]))
    if F.get("hpo"):
        s.append(Stmt("The search was guided by the patient's features: " + ", ".join(F["hpo"]) + "."))
    else:
        s.append(Stmt("No clinical features (HPO terms) were given, so variants were not ranked by how well they "
                      "fit the patient's condition."))
    for i, _v, note in by["panel_applied"]:
        s.append(Stmt(f"Gene panel applied: {note[1]}.", rows=[i]))
    sug = by["panel_suggested"]
    if sug:
        s.append(Stmt("Gene panels that fit the features best: " + "; ".join(n[1] for _i, _v, n in sug[:3]) + ".",
                      rows=[i for i, _v, _n in sug]))
    if F.get("trio"):
        s.append(Stmt(F["trio"]))
    out.append(("About this test", s))
    if getattr(R, "reanalysis", None):
        out.append(("What changed since the previous report", plain_changes(*R.reanalysis)))

    # -------------------------------------------------------------- explanation of the condition
    s = []
    rk = by["ranked_gene"]
    if rk:
        top = [n for _i, _v, n in rk[:3]]
        s.append(Stmt("Genes ranked most likely to explain the condition (variant evidence"
                      + (" and the patient's features" if F.get("hpo") else ", no features given") + "): "
                      + "; ".join(f"{k + 1}. {n[0]}" + (f" ({R.rank_features[n[0]]['disease']})"
                                                       if R.rank_features[n[0]].get("disease") else "")
                                  for k, n in enumerate(top))
                      + (f"; {len(rk) - 3} more genes ranked in the report" if len(rk) > 3 else "") + "."
                      + ("".join(f" {n[0]} is little expressed in adult {', '.join(R.expr_organs)} tissue (GTEx), "
                                 "which does not exclude it." for _i, _v, n in rk[:3]
                                 if R.rank_features[n[0]].get("expression_low"))),
                      RANK_CONFIDENCE, "the ranking guides review; it is not a diagnosis", [i for i, _v, _n in rk]))
    for i, v, note in by["diagnostic"]:
        cond = _plain_condition(v)
        once(s, v, i, lambda: Stmt(
            f"A known disease-causing variant (ClinVar pathogenic or likely pathogenic): {_plain_variant(v, sex)}"
            + (f", linked to {cond}" if cond else "") + f". The genotype fits how the condition is inherited: "
            f"{note}. Whether it explains the patient's condition depends on the clinical picture.", _plain_conf(v),
            "yes, by an independent method (e.g. Sanger sequencing) and clinical review", [i]), "")
    for i, v, note in by["pathogenic_review"]:
        if v.key() in R.two_hit:
            cond = _plain_condition(v)
            cv, cls, ph, low = R.two_hit[v.key()]
            once(s, v, i, lambda: Stmt(
                f"Possibly two disease-causing variants in {v.gene}, a gene of a recessive condition"
                + (f" ({cond})" if cond else "") + f": {_plain_variant(v, sex)}, classified disease-causing in "
                f"ClinVar, and {cv.hgvs_c}" + (f" ({cv.hgvs_p})" if cv.hgvs_p else "") + ", not in ClinVar, which "
                f"the automated rules rate {cls}" + (f" (a low-confidence call: {', '.join(low)})" if low else "")
                + f"; {ph}. If both are disease-causing and lie on different chromosomes, the person may be "
                "affected rather than a carrier: worth checking clinically, and testing the parents for the phase.",
                _plain_conf(v, "moderate"), "yes: expert classification of the second variant, independent "
                "confirmation of both, and the parents (phase)", [i]), "")
            continue
        once(s, v, i, lambda: Stmt(f"A variant classified as disease-causing whose relevance is unclear: "
                                   f"{_plain_variant(v, sex)} ({note}).", _plain_conf(v, "moderate"),
                                   "specialist review", [i]), "")
    for i, v, note in by["clinvar_leans_pathogenic"]:
        p, u, _b = conflict_counts((v.info or {}).get("CLNSIGCONF"))
        fits = v.key() in R.leaning_fit
        once(s, v, i, lambda: Stmt(
            f"A variant on which laboratories disagree, but most call it disease-causing ({p} of {p + u} in ClinVar, none "
            f"calls it harmless): {_plain_variant(v, sex)}. " + (
                "The person's copies fit how the gene's condition is inherited." if fits else
                "One copy in a gene whose conditions need two would make the person a carrier." if "carrier at most" in note
                else "Whether this one copy matters depends on the condition."),
            _plain_conf(v, "moderate"), "yes: expert review of the ClinVar submissions, and independent confirmation "
            "before use", [i]), f"In ClinVar, {p} of {p + u} laboratories call it disease-causing and none harmless.")
    for cat, what in (("de_novo", "new in the child (absent from both parents)"),
                      ("de_novo_possible", "possibly new in the child (the parents' data were not conclusive)")):
        lst = by[cat]
        for i, v, note in lst[:PLAIN_TOP]:
            once(s, v, i, lambda: Stmt(f"A rare protein-changing variant {what}: {_plain_variant(v, sex)}.",
                                       _plain_conf(v, "moderate" if cat == "de_novo" else "low"),
                                       "yes, in the child and both parents", [i]), "")
        if len(lst) > PLAIN_TOP:
            s.append(Stmt(f"{len(lst) - PLAIN_TOP} further {what.split(' (')[0]} variants are listed in the report.",
                          "low", "review", [i for i, _v, _n in lst[PLAIN_TOP:]]))
    cand = by["candidate"]
    strong = [x for x in cand if (R.acmg.get(id(x[1])) or ("",))[0] in ("pathogenic", "likely pathogenic")]
    rest = [x for x in cand if x not in strong]
    for i, v, _note in strong[:PLAIN_TOP]:
        cls = R.acmg[id(v)][0]
        once(s, v, i, lambda: Stmt(f"A variant not yet classified in ClinVar that the automated rules rate {cls}: "
                                   f"{_plain_variant(v, sex)}. This is a draft classification for the analyst.",
                                   _plain_conf(v, "moderate"), "yes: expert classification and independent "
                                   "confirmation", [i]),
             f"It is not classified in ClinVar; the automated rules rate it {cls} (a draft for the analyst).")
    shown = rest[:max(0, PLAIN_TOP - len(strong[:PLAIN_TOP]))]
    for i, v, _note in shown:
        cls = (R.acmg.get(id(v)) or ("uncertain significance",))[0]
        once(s, v, i, lambda: Stmt(f"A rare variant worth reviewing (automated class: {cls}): "
                                   f"{_plain_variant(v, sex)}.", _plain_conf(v, "low"), "review", [i]),
             f"Automated class: {cls}.")
    more = strong[PLAIN_TOP:] + rest[len(shown):]
    if more:
        s.append(Stmt(f"{_n(len(more), 'further candidate variant')} that fit the inheritance of their gene are listed in "
                      "the report, ranked; most rare variants turn out to be harmless.", "low", "review",
                      [i for i, _v, _n in more]))
    nm = by["candidate_inheritance_not_met"]
    if nm:
        s.append(Stmt(f"{_n(len(nm), 'rare variant')} in disease genes do not fit how those diseases are inherited (for "
                      "example one copy in a gene that needs two); they are unlikely to explain the condition.",
                      "moderate", "", [i for i, _v, _n in nm]))
    pm = by["phenotype_match"]
    if pm:
        best = sorted(pm, key=lambda x: -float(x[2][2].split()[0]))[:3]
        s.append(Stmt("Diseases of the genes with findings that best match the patient's features: "
                      + "; ".join(f"{' '.join(n[2].split()[1:]) or n[1]} ({n[0]}, {float(n[2].split()[0]):.0%} of "
                                  "the features)" for _i, _v, n in best) + ".", "moderate",
                      "clinical correlation", [i for i, _v, _n in pm]))
    for cat in ("cnv_pathogenic", "cnv_likely_pathogenic"):
        for i, _v, note in by[cat]:
            genes, gt, txt, (ch, st, en) = note
            kind = "deletion (a missing piece)" if "DEL" in gt else "duplication (an extra copy)"
            s.append(Stmt(f"A {kind} of chromosome {ch} ({st:,}-{en:,}) covering {genes or 'no coding genes'}, "
                          f"rated {cat[4:].replace('_', ' ')} by the copy-number scoring.", "moderate",
                          "yes, by MLPA, qPCR or chromosomal microarray", [i]))
    unc = by["cnv_uncertain_significance"] + by["cnv_likely_benign"] + by["cnv_benign"]
    if unc:
        s.append(Stmt(f"{_n(len(unc), 'copy-number change')} in disease genes, not rated pathogenic (the report "
                      "gives each one's fit with the gene, e.g. a carrier deletion): "
                      + "; ".join(f"{'a deletion' if 'DEL' in n[1] else 'a duplication'} of "
                                  f"{n[0].split(',')[0] or 'a non-coding region'} on chromosome {n[3][0]}"
                                  for _i, _v, n in unc[:PLAIN_TOP]) + ".",
                      "low", "review", [i for i, _v, _n in unc]))
    for i, _v, note in by["sv_of_interest"]:
        s.append(Stmt(f"A structural variant from split and discordant reads: {note[1]} ({note[2]}), touching "
                      f"{note[0] or 'no named gene'}. It is rare in gnomAD-SV, outside repeats and segmental "
                      "duplications; about 3 in 4 such calls were true in validation.", "moderate",
                      f"yes, by {SV_CONFIRM}", [i]))
    rv = by["sv_review"]
    if rv:
        s.append(Stmt(f"{_n(len(rv), 'other structural-variant call')} touching coding exons, not of interest "
                      "(common, recurrent in the laboratory's exomes, in a tandem repeat or of low confidence): "
                      + "; ".join(f"{n[1]} ({n[0] or 'no named gene'})" for _i, _v, n in rv[:PLAIN_TOP]) + ".",
                      "low", "review", [i for i, _v, _n in rv]))
    for i, _v, note in by["mei_of_interest"]:
        s.append(Stmt(f"A mobile-element insertion (a new copy of a repetitive DNA element): {note[1]} ({note[2]}), "
                      f"in or next to a coding exon of {note[0] or 'no named gene'}. It is rare in gnomAD-SV and not "
                      "seen in the laboratory's other exomes; about 9 in 10 such calls were true in validation, but its "
                      "exact length and effect are not known from an exome.", "moderate", f"yes, by {MEI_CONFIRM}", [i]))
    rv = by["mei_review"]
    if rv:
        s.append(Stmt(f"{_n(len(rv), 'other mobile-element insertion')} in or next to coding exons, not of interest "
                      "(common, recurrent in the laboratory's exomes or of low confidence): "
                      + "; ".join(f"{n[1]} ({n[0] or 'no named gene'})" for _i, _v, n in rv[:PLAIN_TOP]) + ".",
                      "low", "review", [i for i, _v, _n in rv]))
    rt = by["read_together"]
    for i, _v, note in rt[:PLAIN_TOP]:
        s.append(Stmt(f"Two neighbouring changes that must be read together: {note}. Each alone would be described wrongly.",
                      "low" if "too few reads" in note else "moderate",
                      "yes, by Sanger sequencing, if the gene fits the condition" if "a stop codon that" in note else "", [i]))
    if len(rt) > PLAIN_TOP:
        s.append(Stmt(f"{len(rt) - PLAIN_TOP} more such pairs of neighbouring changes are in section 3 of the report.", "moderate", "",
                      [i for i, _v, _n in rt[PLAIN_TOP:]]))
    rc = by["sv_retrocopy"]
    if rc:
        s.append(Stmt("Retrocopies (an extra, processed copy of a gene's message inserted elsewhere in the genome; a "
                      "common polymorphism, the gene itself intact): " + ", ".join(n[0] for _i, _v, n in rc) + ".",
                      "moderate", "", [i for i, _v, _n in rc]))
    for a in F.get("aneuploidy", []):
        s.append(Stmt(f"{'Chromosome arm' if a.startswith('arm ') else 'Chromosome number'}: {a}.", "moderate", "yes, by karyotype or chromosomal microarray"))
    for i, _v, note in by["upd"]:
        s.append(Stmt(f"Uniparental disomy: {note[1]} on chromosome {note[3][0]}, {note[2]}.", "moderate",
                      "yes, by methylation or microsatellite analysis", [i]))
    for i, _v, note in by["mito_pathogenic"]:
        s.append(Stmt(f"A disease-causing mitochondrial DNA variant (ClinVar): {note[0]} {_pct(note[1])}. Its effect "
                      "depends on the share of affected mitochondria in each tissue.", "moderate",
                      "yes, ideally in another tissue (urine, muscle)", [i]))
    for i, _v, note in by["mito_candidate"]:
        s.append(Stmt(f"A rare mitochondrial tRNA variant predicted harmful: {note[0]} {_pct(note[1])}.", "low",
                      "review", [i]))
    for i, _v, note in by["hba_disease"]:
        s.append(Stmt(f"Alpha-thalassaemia: {note[1]} (most people have four): {note[2]}.", "moderate",
                      "yes, by gap-PCR or MLPA, with a blood count and haemoglobin analysis", [i]))
    for i, _v, note in by["paralog_affected"]:
        s.append(Stmt(f"{note[0]}: {note[1]} (disease alleles copied from the pseudogene {PARALOG_OF.get(note[0], '')}), consistent "
                      f"with {note[2]}.", PARALOG_CONF,
                      "yes, by " + PARALOG_CONFIRM.get(note[0], "a targeted test") + ", with the parents' samples "
                      "to tell the two chromosomes apart", [i]))
    for i, _v, note in by["strc_absent"]:
        s.append(Stmt(f"No intact copy of the STRC gene was detected ({note[1]}): consistent with STRC-related "
                      "hearing loss (DFNB16, usually mild to moderate)"
                      + ("; CATSPER2 is missing too, which in a male also causes infertility" if "CATSPER2 0" in note[1]
                         else "") + ".", STRC_CONF, f"yes, by {STRC_CONFIRM} before any clinical conclusion", [i]))
    for i, _v, note in by["ncf1_affected"]:
        s.append(Stmt(f"No copy of NCF1 with the GT at c.75_76 was detected ({note[1]}): consistent with NCF1 "
                      "c.75_76delGT on both chromosomes, the commonest cause of autosomal recessive chronic "
                      "granulomatous disease (an immune deficiency with recurrent bacterial and fungal infections).",
                      NCF1_CONF, f"yes, by {NCF1_CONFIRM} and a neutrophil function test (DHR) before any clinical "
                      "conclusion", [i]))
    for i, _v, note in by["smn_absent"]:
        s.append(Stmt(f"No copy of the SMN1 gene was detected ({note[1]}): consistent with spinal muscular atrophy. "
                      "More SMN2 copies usually mean a milder type.", "moderate",
                      "yes, by MLPA or qPCR before any clinical conclusion", [i]))
    for cat, what in (("repeat_expansion", "in the pathogenic range"), ("repeat_possible", "above the normal range")):
        for i, _v, note in by[cat]:
            s.append(Stmt(f"A repeat in {note[0]} is {what} ({note[1]} repeat units; {note[2]}).",
                          "moderate" if cat == "repeat_expansion" else "low",
                          "yes, by repeat-primed PCR or a validated repeat assay", [i]))
    mos = by["mosaic_candidate"]
    for i, _v, note in mos[:PLAIN_TOP]:
        what = note[2][len("possible mosaic; "):-len("confirm")].rstrip("; ") if note[2].startswith("possible mosaic; ") else ""
        s.append(Stmt(f"A possible mosaic variant (carried by only some of the cells) in the disease gene {note[0]}: "
                      f"{_pct(note[1]).replace(' (', ' (in ')[:-1]} of the reads)" + (f"; {what}." if what else "."),
                      "low",
                      "yes, by deep sequencing or in another tissue", [i]))
    if len(mos) > PLAIN_TOP:
        s.append(Stmt(f"{_n(len(mos) - PLAIN_TOP, 'further possible mosaic variant')} in disease genes are listed.", "low",
                      "yes", [i for i, _v, _n in mos[PLAIN_TOP:]]))
    hints = by["known_variant_in_reads"]
    for i, _v, note in hints[:PLAIN_TOP]:
        moi = re.search(r"; inheritance ([A-Z/]+)", note[2])
        s.append(Stmt(f"A few reads show a known disease-causing variant that is not among the reliable calls: {note[0]} "
                      f"{note[2].split('; ')[0]}, {note[1].split(', ')[1]}. It may be real or an error"
                      + ("; it lies in a repeat, where read errors are frequent" if "read errors are frequent" in note[2] else "")
                      + ("; the gene has a near-identical copy, from which the reads may come" if "near-identical" in note[2] else "")
                      + ("; the condition is recessive: one copy alone usually only makes a carrier" if moi and moi.group(1) == "AR" else "") + ".",
                      "low", "yes, by a separate test such as Sanger sequencing", [i]))
    if len(hints) > PLAIN_TOP:
        s.append(Stmt(f"{_n(len(hints) - PLAIN_TOP, 'further known disease-causing variant')} seen in a few reads are listed.", "low", "yes",
                      [i for i, _v, _n in hints[PLAIN_TOP:]]))
    for i, v, _note in by["low_penetrance"]:
        s.append(Stmt(f"A variant that raises risk only slightly (low penetrance): {_plain_variant(v, sex)}.",
                      _plain_conf(v), "", [i]))
    key = (by["diagnostic"] + by["pathogenic_review"]
           + [x for x in by["clinvar_leans_pathogenic"] if x[1].key() in R.leaning_fit] + by["de_novo"] + strong + by["cnv_pathogenic"]
           + by["cnv_likely_pathogenic"] + by["upd"] + by["mito_pathogenic"])
    if not key and not F.get("aneuploidy"):
        s.insert(0, Stmt("No known disease-causing change and no strong new candidate was found"
                         + (" (the variants below need review, but most rare variants are harmless)" if s else "")
                         + ". This does not rule out a genetic cause: some kinds of change are not visible in an "
                         "exome (see the last part).", "", ""))
    out.append(("Possible explanation of the condition", s))

    # -------------------------------------------------------------- secondary findings
    s = []
    for i, v, note in by["acmg_sf_reportable"]:
        cond = _plain_condition(v)
        if v.key() in seen:
            s.append(Stmt(f"{v.gene} {v.hgvs_p or v.hgvs_c} (described above) is also on the ACMG list of medically "
                          "actionable genes: screening or prevention may be offered; relatives may want testing.",
                          _plain_conf(v), "report only if the person opted in to secondary findings", [i]))
            continue
        s.append(Stmt(f"A medically actionable finding unrelated to the reason for testing (ACMG list): "
                      f"{_plain_variant(v, sex)}" + (f", linked to {cond}" if cond else "") + ". Screening or "
                      "prevention may be offered; relatives may want testing.", _plain_conf(v),
                      "yes, by an independent method; report only if the person opted in", [i]))
    for i, v, note in by["acmg_sf_review"]:
        if getattr(v, "artefact", None):   # a reportable finding held back at a recurrent-artefact site
            txt = (f"{v.gene} {v.hgvs_p or v.hgvs_c} would be a medically actionable finding (ACMG list), but it lies "
                   "where many of the laboratory's samples carry calls that are assay errors; it is not reported "
                   "unless an independent method (e.g. Sanger sequencing) confirms it.")
            if v.key() not in seen:
                txt = f"{_plain_variant(v, sex)}: " + txt
            s.append(Stmt(txt, _plain_conf(v, "low"), "yes, by an independent method, before it is reported", [i]))
            continue
        if v.key() in seen:
            s.append(Stmt(f"{v.gene} {v.hgvs_p or v.hgvs_c} (described above) is in a gene on the ACMG list of "
                          "medically actionable genes; it is not classified in ClinVar.", _plain_conf(v, "low"),
                          "specialist review", [i]))
            continue
        s.append(Stmt(f"An actionable-list gene with a rare, possibly damaging variant not classified in ClinVar: "
                      f"{_plain_variant(v, sex)}.", _plain_conf(v, "low"), "specialist review", [i]))
    for i, v, note in by["acmg_sf_not"]:
        if v.key() in seen:
            seen[v.key()].text += " Its gene is on the ACMG actionable list, but one copy is not reportable there."
            seen[v.key()].rows.append(i)
            continue
        s.append(Stmt(f"One disease-causing copy in a gene on the actionable list where only two copies matter "
                      f"(carrier): {_plain_variant(v, sex)}.", _plain_conf(v), "", [i]))
    p = []
    for i, _v, note in by["pms2_variant"]:
        p.append(Stmt(f"PMS2 (Lynch syndrome, a raised risk of bowel and womb cancer): {note[1]}, found in PMS2 "
                      "exons 11-15 or in their near-identical copy PMS2CL, which an exome cannot tell apart. If it is "
                      "in PMS2, it is a medically actionable finding: screening may be offered; relatives may want "
                      "testing.", PMS2_CONF,
                      f"yes, by {PMS2_CONFIRM}; report only if the person opted in", [i]))
    for i, _v, note in by["pms2_exon_loss"]:
        p.append(Stmt(f"PMS2 (Lynch syndrome): fewer copies than expected of {note[1]} in PMS2 or its copy PMS2CL; "
                      "a loss in PMS2 would be a medically actionable finding, a loss in PMS2CL is harmless.",
                      PMS2_CONF, f"yes, by {PMS2_CONFIRM}; report only if the person opted in", [i]))
    for i, _v, note in by["pms2_screen"]:
        rare = re.search(r"(\d+) rare variant", note[1])
        p.append(Stmt("PMS2 exons 11-15 (Lynch syndrome), which the usual variant calling cannot read reliably, were "
                      "read together with their copy PMS2CL: no ClinVar disease-causing variant"
                      + (", and no exon missing" if "exon copies normal" in note[1] else " (exon deletions not assessed)")
                      + (f"; {rare.group(1)} rare variant(s) not classified as disease-causing are listed in the report"
                         if rare else "")
                      + f". In testing this screen found {PMS2_SENSITIVITY}, so it does not rule them out.",
                      PMS2_CONF, "", [i]))
    if not s and not by["pms2_variant"] and not by["pms2_exon_loss"]:
        s.append(Stmt(f"No medically actionable finding in the {F.get('sf_genes', 81)} genes of the ACMG list"
                      + (f" (genes covered less well: {', '.join(F['sf_low'])})" if F.get("sf_low") else "") + ".",
                      "high" if not F.get("sf_low") else "moderate"))
    s += p
    out.append(("Findings unrelated to the reason for testing", s))

    # -------------------------------------------------------------- carrier status
    s = []
    car = by["carrier"]
    for i, v, note in car:
        cond = _plain_condition(v)
        s.append(Stmt(f"Carrier of {cond or 'a recessive condition'}: {_plain_variant(v, sex)}. Carriers are "
                      "usually healthy; a child is at risk (1 in 4) only if the partner carries a disease-causing "
                      "variant in the same gene." + (f" {pc}." if (pc := getattr(R, "partner", {}).get(v.key(), ("", ""))[1]) else "")
                      + (f" ({note})" if note else ""), _plain_conf(v),
                      "before family-planning decisions", [i]))
    idx = {x.key(): i for i, x, _n in by["carrier_second_allele"]}
    for v, found, cov in getattr(R, "other_copy", []):
        low = cov and cov[1] / cov[0] < OTHER_COPY_COVERED
        found = [y for y in found if not (y[2] and low_confidence(y[0]))]  # a doubtful call has its statement elsewhere
        if not found and not low:
            continue
        txt = [f"{v.gene}, the other copy: besides {v.hgvs_p or v.hgvs_c}"]
        if found:
            txt.append(f" the exome found {'another rare variant' if len(found) == 1 else str(len(found)) + ' other rare variants'} "
                       "in this gene (" + "; ".join((x.hgvs_p or x.hgvs_c) + (", a low-confidence call" if low_confidence(x) else "") for x, _p, _l in found[:3])
                       + (f"; {len(found) - 3} more in the report" if len(found) > 3 else "") + "), whose effect is not established")
        if low:
            txt.append((" and" if found else "") + f" {100 * (1 - cov[1] / cov[0]):.0f} % of the gene was not read well enough "
                       "to see a variant there")
        s.append(Stmt("".join(txt) + ". Usually this means nothing and the person is a healthy carrier. If the person has "
                      f"signs of the recessive condition{' (' + c + ')' if (c := _plain_condition(v)) else ''}, both copies may be affected.",
                      "low", "only if the person has signs of the condition: " + (
                          "the parents' DNA (are the variants on different copies?)" if found else "sequencing of the unread part")
                      + " and a test for small deletions of the gene",
                      sorted({idx[x.key()] for x, _p, listed in found if not listed and x.key() in idx})))
    for i, _v, note in by["strc_carrier"]:
        s.append(Stmt(f"Carrier of STRC-related hearing loss (DFNB16): one intact copy of the STRC gene ({note[1]}; "
                      "most people have two). Carriers hear normally; a child is at risk (1 in 4) only if the partner "
                      "is also a carrier.", STRC_CONF,
                      f"yes, by {STRC_CONFIRM}, and testing of the partner", [i]))
    for i, _v, note in by["ncf1_carrier"]:
        s.append(Stmt(f"Probably a carrier of chronic granulomatous disease (NCF1 c.75_76delGT): {note[1]}. Carriers "
                      "are healthy; a child is at risk (1 in 4) only if the partner is also a carrier. A pseudogene "
                      "carrying the GT can make an affected person look like a carrier.", NCF1_CONF,
                      f"yes, by {NCF1_CONFIRM}, and testing of the partner", [i]))
    for i, _v, note in by["smn_carrier"]:
        s.append(Stmt(f"Carrier of spinal muscular atrophy: one copy of the SMN1 gene ({note[1]}; most people have "
                      "two). Carriers are healthy; a child is at risk (1 in 4) only if the partner is also a carrier.",
                      "moderate", "yes, by MLPA or qPCR, and testing of the partner", [i]))
    for i, _v, note in by["hba_trait"]:
        s.append(Stmt(f"Alpha-thalassaemia trait: {note[1]} (most people have four). This usually causes at most a "
                      "mild anaemia with small red cells. If both alpha genes are missing on one chromosome (cis), a "
                      "child of a partner with the same kind of deletion can have Hb Bart's hydrops fetalis, so the "
                      "partner should be tested.", "moderate",
                      "yes, by gap-PCR or MLPA (which also tells cis from trans), and testing of the partner", [i]))
    for i, _v, note in by["hba_carrier"]:
        s.append(Stmt(f"Silent carrier of alpha-thalassaemia: {note[1]} (one of the four genes missing). Usually "
                      "no symptoms; it matters for children only together with a partner who carries a deletion of "
                      "both alpha genes on one chromosome.", "moderate",
                      "before family-planning decisions, by gap-PCR; testing of the partner", [i]))
    for i, _v, note in by["hba_copy_number"]:
        s.append(Stmt(f"Alpha-thalassaemia carrier screening: {note[1]}, so no alpha-globin gene deletion"
                      + (" (an extra gene: with a beta-thalassaemia variant it makes the beta-thalassaemia more "
                         "severe)" if note[1].startswith("5") else "")
                      + "; point variants in HBA1/HBA2 are in the variant results.", "moderate", "", [i]))
    for i, _v, note in by["strc_copy_number"]:
        s.append(Stmt(f"Hearing-loss carrier screening of STRC: {note[1]}, so no STRC deletion found (a point variant "
                      "of STRC would be in the variant results).", STRC_CONF, "", [i]))
    for i, _v, note in by["ncf1_screen"]:
        s.append(Stmt(f"Chronic granulomatous disease carrier screening of NCF1 c.75_76delGT: {note[1]}, so not a "
                      "carrier of that deletion (other NCF1 variants would be in the variant results).", NCF1_CONF,
                      "", [i]))
    for i, _v, note in by["smn_copy_number"]:
        s.append(Stmt(f"Spinal muscular atrophy carrier screening: SMN1 {note[1]}, so not a carrier of an SMN1 "
                      "deletion (an SMN1 duplicated on one chromosome with none on the other cannot be excluded).",
                      "moderate", "", [i]))
    for i, _v, note in by["paralog_carrier"]:
        gba = note[0] == "GBA1"
        s.append(Stmt(f"{note[0]}: {note[1]}, a disease allele copied from the pseudogene "
                      f"{PARALOG_OF.get(note[0], '')} ({note[2]}). "
                      + ("Carriers do not have Gaucher disease, but one copy raises the risk of Parkinson disease "
                         "several-fold; a child is at risk of Gaucher disease only if the partner is also a carrier."
                         if gba else "Carriers are healthy; a child is at risk (1 in 4) only if the partner is also "
                         "a carrier."), PARALOG_CONF,
                      "yes, by " + PARALOG_CONFIRM.get(note[0], "a targeted test") + ", and testing of the partner",
                      [i]))
    for i, _v, note in by["paralog_screen"]:
        s.append(Stmt(f"{note[0]} ({note[2]}): {note[1]} (alleles copied from the pseudogene "
                      f"{PARALOG_OF.get(note[0], '')}); other {note[0]} variants are in the variant results. "
                      f"This screen finds only {PARALOG_SENSITIVITY} of the carriers of these alleles, so it does not "
                      "rule them out.",
                      PARALOG_CONF, "", [i]))
    if not car:
        s.append(Stmt("No carrier status for a recessive condition was found among the variants classified in "
                      "ClinVar.", "moderate"))
    out.append(("Carrier status (relevant for children)", s))

    # -------------------------------------------------------------- medicines
    s = []
    normal = re.compile(r"^(Normal|normal|typical|n/a|Uncertain Susceptibility$)")

    def diplo(d):
        """PharmCAT's ambiguous calls ('*1/*2 OR *1/*35 OR ...'): the first two and a count."""
        alts = d.split(" OR ")
        return d if len(alts) <= 2 else f"{alts[0]} or {alts[1]} (or {len(alts) - 2} other possible diplotypes)"

    def pheno_set(p):
        ps = [x.strip() for x in p.split(" / ") if x.strip()]
        return " or ".join(dict.fromkeys(ps))
    plain_pgx = [(i, n) for i, _v, n in by["pgx"]]
    act = [(i, n) for i, n in plain_pgx if not normal.match(n[2] or "") and not n[2].startswith("not assessable")]
    for i, n in act:
        drugs = PGX_DRUGS.get(n[0], "")
        conf = ("a clinical HLA test before prescribing" if n[0].startswith("HLA") else
                "the current CPIC guideline" if n[0] == "MT-RNR1" else "dosing follows the current CPIC/DPWG guideline")
        s.append(Stmt(f"{n[0]} {n[1]}: {n[2]}" + (f". Medicines affected: {drugs}" if drugs else "") + ".",
                      "moderate", conf, [i]))
    norm = [n[0] for i, n in plain_pgx if (i, n) not in act and not n[2].startswith("not assessable")]
    na = [n[0] for i, n in plain_pgx if n[2].startswith("not assessable")]
    if norm:
        s.append(Stmt("Usual response expected for " + ", ".join(dict.fromkeys(norm)) + " (for the alleles tested).",
                      "moderate", "", [i for i, n in plain_pgx if n[0] in norm and (i, n) not in act]))
    if na:
        s.append(Stmt("Could not be read (too few reads): " + ", ".join(dict.fromkeys(na)) + ".", "", "",
                      [i for i, n in plain_pgx if n[0] in na]))
    pc = by["pgx_pharmcat"]
    pc_act = [(i, n) for i, _v, n in pc if n[2] and not normal.match(n[2])]
    if pc_act:
        s.append(Stmt("PharmCAT (full star-allele matching) gives a non-standard response for: "
                      + "; ".join(f"{n[0]} {diplo(n[1])}: {pheno_set(n[2])}" for _i, n in pc_act)
                      + ". Where several diplotypes are possible, the defining positions were not all sequenced.",
                      "moderate",
                      "dosing follows the current CPIC/DPWG guideline", [i for i, _n in pc_act]))
    if pc and len(pc_act) < len(pc):
        s.append(Stmt(f"PharmCAT: {_n(len(pc) - len(pc_act), 'further gene')} typed with a usual or undetermined "
                      "response.", "", "", [i for i, _v, n in pc if (i, n) not in pc_act]))
    cd = by["clinvar_drug_response"]
    if cd:
        s.append(Stmt(f"{_n(len(cd), 'variant')} listed in ClinVar as affecting a drug response; most are common and "
                      "already covered by the genotypes above.", "low", "", [i for i, _v, _n in cd]))
    s.append(Stmt("Not assessed for medicines: " + F.get("pgx_not_assessed", "") + ".", "", ""))
    out.append(("Medicines (pharmacogenomics)", s))

    # -------------------------------------------------------------- risk and associations
    s = []
    for i, v, note in by["risk_allele"]:
        s.append(Stmt(f"Risk allele: {note}.", _plain_conf(v, "moderate") if v else "moderate", "", [i]))
    for i, _v, note in by["apoe"]:
        s.append(Stmt("The APOE genotype (Alzheimer disease risk) was determined but is not stated here: it should be "
                      "disclosed only after genetic counselling and with the person's explicit consent (report "
                      "section 8).", "", "consent before disclosure", [i]))
    ha = by["hla_association"]
    for i, _v, note in ha:
        s.append(Stmt(f"HLA allele {note[1]} is associated with {note[2]}. An association raises risk; it is not a "
                      "diagnosis.", "moderate", "a clinical HLA test before a decision", [i]))
    ca = by["clinvar_association"]
    if ca:
        s.append(Stmt(f"{_n(len(ca), 'variant')} listed in ClinVar as risk factors or associations; most are common "
                      "variants with small effects and are listed in the report only.", "low", "",
                      [i for i, _v, _n in ca]))
    if F.get("roh_mb") is not None:
        mb, (lo, hi) = F["roh_mb"], GIAB_ROH_MB
        s.append(Stmt(f"Long stretches where both chromosome copies are identical (runs of homozygosity) total "
                      f"{mb:.0f} Mb in this exome estimate. In the seven GIAB exomes, all children of unrelated "
                      f"parents, the estimate ranged {lo}-{hi} Mb, so "
                      + (f"a total above {hi} Mb may point to related parents, which raises the chance of "
                         "recessive conditions." if mb > hi else
                         "this total does not show whether the parents are related."),
                      "moderate" if mb > hi else "low", "family history; a trio or genome data" if mb > hi else ""))
    if not s:
        s.append(Stmt("No tested risk allele was carried.", "moderate"))
    out.append(("Risk alleles and associations", s))

    # -------------------------------------------------------------- immune genes and lineages
    s = []
    hl = by["hla_type"]
    if hl:
        s.append(Stmt("HLA types (tissue type): " + "; ".join(f"{n[0]} {n[1]}" for _i, _v, n in hl)
                      + ". Used for transplant matching and drug-hypersensitivity checks.",
                      "high" if all(n[2] == "high" for _i, _v, n in hl) else "moderate (some genes low confidence)",
                      "a clinical HLA test before transplant or drug decisions", [i for i, _v, _n in hl]))
    for i, _v, note in by["kir_genotype"]:
        s.append(Stmt(f"KIR immune-receptor genes: {note[1]}. Relevant for choosing stem-cell donors; not a "
                      "diagnosis.", "moderate", "", [i]))
    for i, _v, note in by["blood_group"]:
        s.append(Stmt(f"Blood group, predicted from the DNA: {note[1]}." + (f" {note[2]}" if note[2] else ""),
                      "moderate (a prediction from the DNA; some groups have more than one fitting explanation)"
                      if BLOODGROUP_AMBIGUOUS in note[2]
                      or (BLOODGROUP_UNREAD in note[2] and f"{BLOODGROUP_UNREAD} RhD." not in note[2])
                      else "high for ABO and RhD in the validation, but a prediction from the DNA",
                      "a blood bank typing before a transfusion or in pregnancy", [i]))
    for i, _v, note in by["ancestry"]:
        s.append(Stmt(f"Genetic ancestry: the DNA is most similar to the gnomAD reference group(s) {note[1]}. This is "
                      "genetic similarity to reference populations, not ethnicity or nationality; it tells which "
                      "population frequencies best fit this person's variants.",
                      "high in the validation" if note[2] == "group" else "moderate", "", [i]))
    for i, _v, note in by["haplogroup"]:
        line = "maternal (mitochondrial DNA)" if note[0] == "mtDNA" else "paternal (Y chromosome)"
        s.append(Stmt(f"The {line} line belongs to haplogroup {note[1]}. This traces one ancestral line only and "
                      "says nothing about health or ethnicity.", note[2] or "", "", [i]))
    if s:
        out.append(("Immune genes and ancestral lines", s))

    # -------------------------------------------------------------- traits and age
    if F.get("traits"):
        s = []
        for i, _v, note in by["trait"]:
            ev, _, meaning = note[2].partition(": ")
            s.append(Stmt(f"{note[0]}: {note[1]}" + (f". {meaning[0].upper()}{meaning[1:]}" if meaning else "") + ".", ev, "", [i]))
        unread = [t["trait"] for t in F["traits"]["traits"] if t["result"] == "not readable"]
        if unread:
            s.append(Stmt("Not readable, too few reads: " + "; ".join(unread) + "."))
        age = F["traits"].get("age") or {}
        s.append(Stmt(f"Age: {AGE_TEXT}" + ("" if by["age_change"] else " " + age_negative(age))))
        for i, _v, note in by["age_change"]:
            s.append(Stmt(f"Age-related change in the blood: {note[1]}. This makes a higher age likelier but does not prove it.",
                          "low", "a blood test for clonal haematopoiesis, if it matters" if "clonal" in note[0] else "", [i]))
        out.append(("Biological traits and age", s))

    # -------------------------------------------------------------- what was not seen
    s = []
    if F.get("not_given"):
        s.append(Stmt("Not analysed in this run (inputs not given): " + "; ".join(F["not_given"]) + "."))
    s.append(Stmt("Not visible in this exome: " + F.get("not_detected", "") + "."))
    if F.get("low_genes"):
        s.append(Stmt("Clinically relevant genes with less than 95% of their coding sequence read well enough: "
                      + ", ".join(F["low_genes"][:20]) + ("" if len(F["low_genes"]) <= 20 else ", ...")
                      + ". A negative result there is less reliable."))
    known, miss, urows = getattr(R, "unread", (0, 0, []))
    if urows:
        near = [r for r in urows if r[2] > r[3]]
        far = sum(r[3] for r in urows)
        s.append(Stmt(f"Known disease-causing variants at positions this exome did not read well enough: {miss:,} of {known:,} in the "
                      "clinically relevant genes" + (f" ({far:,} of them lie deep between the exons, where no exome reads)" if far else "")
                      + (". In or next to the exons most are in " + ", ".join(f"{r[0]} ({r[2] - r[3]:,})" for r in
                         sorted(near, key=lambda r: r[3] - r[2])[:5]) if near else "")
                      + ". A negative result does not cover them.", "", "a separate test of the gene, if its condition is suspected",
                      [i for i, _v, _n in by["unread_known_variants"]]))
    s.append(Stmt("All results are decision support. Every finding that may be acted on must be reviewed by a "
                  "qualified clinical scientist and confirmed in an accredited laboratory."))
    out.append(("What this test could not see", s))
    return out


PLAIN_FACTS = ("Chromosome number", "Chromosome arm", "Long stretches", "No medically actionable", "No carrier", "No tested risk",
               "No known disease-causing")  # statements from the facts (CNV summary, ROH) or an absence of findings


def plain_check(R, sections):
    """(finding rows covered, finding rows in all, categories not covered, statements without a finding): every
    finding row with a clinical or biological meaning must appear, and every finding statement must rest on a row
    or on one of the PLAIN_FACTS."""
    covered = {i for _h, sts in sections for st in sts for i in st.rows}
    need = [i for i, (cat, _v, _n) in enumerate(R.rows) if cat in PLAIN_ROWS]
    missing = sorted({R.rows[i][0] for i in need if i not in covered}
                     | {cat for cat, _v, _n in R.rows if cat not in PLAIN_ROWS and cat not in PLAIN_SKIP})
    unsupported = [st.text[:60] for _h, sts in sections for st in sts
                   if st.confidence and not st.rows and not st.text.startswith(PLAIN_FACTS)]
    return len([i for i in need if i in covered]), len(need), missing, unsupported


def plain_text(sections, sample, version, today):
    lines = [f"WHAT THIS EXOME SHOWS - plain-language summary", f"Sample {sample}; wes_clinical_report {version}; "
             f"{today}", ""]
    for head, stmts in sections:
        lines += [head.upper(), ""]
        for st in stmts:
            tail = "; ".join(x for x in (f"confidence: {st.confidence}" if st.confidence else "",
                                         f"confirm: {st.confirm}" if st.confirm else "") if x)
            lines.append("- " + st.text + (f" [{tail}]" if tail else ""))
        lines.append("")
    return "\n".join(textwrap.fill(x, 110, subsequent_indent="  ") if x.startswith("- ") else x for x in lines)


def plain_html(sections):
    h = ["<h2>14. What this exome shows, in plain language</h2><p class='small'>Every result above with a clinical "
         "or biological meaning, in words, with its confidence and whether it needs confirmation. Also written as a "
         "separate text file.</p>"]
    for head, stmts in sections:
        h.append(f"<h3>{esc(head)}</h3><ul>")
        for st in stmts:
            tail = " ".join(x for x in (tag("confidence: " + st.confidence, "t-grn" if st.confidence == "high" else
                                            "t-amb") if st.confidence else "",
                                        tag("confirm: " + st.confirm, "t-blu") if st.confirm else "") if x)
            h.append(f"<li>{esc(st.text)} {tail}</li>")
        h.append("</ul>")
    return "".join(h)


def build(args):
    sample, contigs, variants, prefix = parse_vcf(args.vcf)
    bprefix = bam_prefix(args.bam, prefix)  # the BAM may name chromosomes differently from the VCF
    # the VCF's own sample column first: in the workflow the dataset label is the renamed step output
    # ("Annotated variants (VCF)"), not the patient
    sample = args.sample_name or sample or args.dataset_name or "sample"
    grch38 = contigs.get("1") == 248956422 if contigs else None
    gencc = load_gencc(args.gencc)
    constraint = load_constraint(args.constraint)
    hpo_terms = {t.strip().upper() for t in re.split(r"[,;\s]+", args.hpo_terms or "") if t.strip()}
    hpo_terms = {t if t.startswith("HP:") else "HP:" + t for t in hpo_terms if re.match(r"(HP:)?\d{7}$", t)}
    pheno = load_hpo(args.hpo_genes, hpo_terms)
    hpo_match, hpo_names = pheno.gene_terms, pheno.names
    panels, panels_src = load_panels(args.panels)
    panel_keys, panel_missing = select_panels(panels, args.panel_ids)
    PANEL.clear()
    for k in panel_keys:
        for g, (rating, moi) in panels[k]["genes"].items():
            PANEL.setdefault(g, []).append((panel_label(panels[k]), rating, moi))
    panel_suggestions = suggest_panels(panels, pheno) if panels and hpo_terms else []
    hpoa = load_hpoa(args.hpo_annotations)
    dosage = load_dosage(args.clingen_dosage)
    cvp = load_clinvar_protein(args.clinvar_protein)
    GENE_MISSENSE.clear()
    GENE_MISSENSE.update(gene_missense(cvp))
    K = Knowledge(gencc, load_gencc_disputed(args.gencc), pheno, hpoa, dosage, load_collins(args.collins_dosage),
                  load_gnomad_cnv(args.gnomad_cnv))
    MANE.clear()
    MANE.update(load_mane(args.mane))
    mito_rows, mito_sum = load_mito(args.mito_tsv, args.mito_json)
    hla = load_hla(args.hla)
    yhaplo = load_hla(args.yhaplo)  # any JSON summary
    kir = load_hla(args.kir)
    bloodgroup = load_hla(args.bloodgroup)
    ancestry = load_hla(args.ancestry)
    traits = load_hla(args.traits)
    AM_RESIDUES.clear()
    if args.am_residues:
        AM_RESIDUES.update(inframe.load(args.am_residues, {a[6].split(".")[0] for v in variants for a in v.anns if len(a) > 6
                                                           and any(e in a[1] for e in INFRAME_EFFECTS)}))
    load_runs(args.gnomad_coverage, variants, "coverage")
    PEXT_MAX.clear()
    load_runs(args.pext, variants, "pext")
    load_uniprot(args.uniprot_features, {a[6].split(".")[0] for v in variants for a in v.anns if len(a) > 6})
    gd, gd_sources = load_gene_disease(args.gene_disease)
    CURATED.clear()
    CURATED.update(gd)
    EVIDENCE.clear()
    PVS1_NOTES.clear()
    GENE_CONDITIONS.clear()
    GENE_CONDITIONS.update(conditions.load_gencc(args.gencc) if conditions.MODE else {})
    for v in variants:
        apply_main_annotation(v)
    joint_rows, joint_counts = read_together(variants, args.reference, prefix, args.bam, bprefix)
    utr_counts = upstream_atgs(variants, args.utr_models, args.reference, prefix)
    splice_skips(variants, args.utr_models, args.reference, prefix)
    splice_ps1_evidence(variants, splice_ps1.load(args.clinvar_splice), args.utr_models)
    truncation_evidence(variants, truncation.load(args.clinvar_truncation), args.utr_models)
    vr, vcep_src = load_vcep_rules(args.vcep_rules)
    VCEP.clear()
    VCEP.update(vr)
    VCEP_NOTES.clear()
    EREPO.clear()
    EREPO.update(load_erepo(args.erepo))
    load_mave(args.mave, [v for v in variants if (v.impact in ("HIGH", "MODERATE", "LOW") or v.clnsig) and not combined(v)])
    roh = load_roh(args.roh)
    target_cov = load_thresholds(args.target_coverage)
    gene_cov_rows = load_thresholds(args.gene_coverage)
    msum = load_mosdepth_summary(args.coverage_summary)
    qc = sample_qc(variants, contigs, msum, target_cov)
    sex = qc["sex"]
    trio = None
    if args.mother_vcf or args.father_vcf or args.mother_bam or args.father_bam:
        trio = Trio(args.mother_vcf, args.father_vcf, args.mother_bam, args.father_bam,
                    bam_prefix(args.mother_bam or args.father_bam, prefix), args.affected_parents)
        if trio.vcf["mother"] is not None or trio.vcf["father"] is not None:
            trio.check(variants)

    doubt = {}  # id -> why a parent-absent variant is not taken as de novo (filled after the artefact flags)

    def origin(v):
        if not trio:
            return None, ""
        o, txt = trio.origin(v, sex)
        if id(v) in doubt and o in ("de novo", "possible de novo"):
            return "possible de novo", doubt[id(v)] + "; " + txt
        return o, txt

    def dn_codes(v, o, g):
        if not trio or id(v) in doubt:
            return []
        return de_novo_codes(o, bool(hpo_match.get(g)), bool(hpo_terms), trio.parentage_ok)

    def unaffected(who):
        return args.affected_parents == "none" or (args.affected_parents in ("mother", "father")
                                                   and args.affected_parents != who)

    def affected(who):
        return args.affected_parents in (who, "both")

    def origin_note(v, dominant):
        """Text on the parental origin of a finding, judged against the parents' affection status."""
        o, _t = origin(v)
        if not o:
            return ""
        who = {"maternal": "mother", "paternal": "father"}.get(o)
        txt = ORIGIN_TEXT[o]
        if who and dominant and unaffected(who):
            txt += (f" (reported unaffected): reduced penetrance or variable expressivity, a milder phenotype in the "
                    f"{who}, or not the cause")
        elif who and affected(who):
            txt += " (affected): segregates with the condition in this meiosis"
        return txt

    def gt_cell(v):
        s = call_cell(v, sex)
        if trio:
            o, txt = origin(v)
            kind = "t-red" if o == "de novo" else ("t-amb" if o in ("possible de novo", "one parent only") else "t-blu")
            s += "<br>" + tag(ORIGIN_TEXT[o], kind) + (f"<br><span class='small'>{esc(txt)}</span>" if txt else "")
        return s

    def with_origin(v, note, dominant=False):
        t = origin_note(v, dominant)
        return f"{note}; {t}" if t and note else (t or note)
    artefacts = load_artefacts(args.artefacts)
    n_artefact = n_noisy = 0
    for v in variants:
        v.flags = (variant_flags(v) + ([v.joint] if v.joint else [])
                   + ([f"upstream start: {utr.describe(v.utr[1])} ({UTR_LR})"] if utr_candidate(v) else [])
                   + [t for t in (skip_text(v), splice_known_text(v), inframe_text(v), truncation_text(v)) if t])
        if MANE:
            v.flags += [t for t in (plus_clinical_text(v), other_transcript_lof(v)) if t]
        v.artefact = artefacts.get((v.chrom, v.pos, v.ref, v.alt))
        if v.artefact:
            n_artefact += 1
            n, total = v.artefact
            seen = f"{n}/{total}" if n and total else "several"
            v.flags.append(f"recurrent artefact: called in {seen} of the laboratory's samples, rare or absent in gnomAD")
        elif freq(v) is None or freq(v) < 1e-3:
            site = artefacts.noisy_site(v.chrom, v.pos, v.pos + max(len(v.ref) - 1, 0))
            if site:
                v.artefact = site[2], site[4]
                n_noisy += 1
                v.flags.append(f"recurrent artefact: noisy site, {site[2]}/{site[4]} of the laboratory's samples have "
                               f"low-quality calls here ({site[3]} different alleles)")
    by_pos = {(v.chrom, v.pos, v.alt): v for v in variants}

    # de novo screen (trio): good-quality rare variants absent from both parents' calls; >= 3 of them within 10 bp are
    # reads of a paralogous copy (or a CNV) mapped here, not a de novo event (de novo multinucleotide variants are
    # almost always 1-2 bp), so they lose the de novo label
    screened = []
    if trio and len(trio.present()) == 2:
        for v in variants:
            hemi = v.chrom == "X" and sex == "male" and not any(a <= v.pos <= b for a, b in PAR_GRCH38)
            if v.chrom in ("Y", "MT") or (v.zyg != "het" and not hemi):
                continue
            if (freq(v) is not None and freq(v) >= 1e-4) or (v.qual or 0) < 30 or (v.dp or 0) < 20 or v.artefact:
                continue
            if v.zyg == "het" and v.ab is not None and v.ab < 0.25:
                continue
            if trio.origin(v, sex, use_reads=False)[0] == "possible de novo":
                screened.append(v)
    doubt.update((id(v), CLUSTER_TEXT) for v in denovo_clusters(screened))
    doubt.update((id(v), NOREF_TEXT) for v in screened if v.zyg == "het" and v.ab is not None and v.ab >= 0.9
                 and id(v) not in doubt)

    v_chrom_of_gene = {v.gene: v.chrom for v in variants}
    if gencc:
        EVIDENCE.update((g, gene_evidence(g, gencc.get(g, ()), dosage,
                                          any(d.startswith("OMIM") for d in pheno.gene_all.get(g, ()))))
                        for g in set(gencc) | set(CURATED) | set(constraint) | set(pheno.gene_all) | set(v_chrom_of_gene))

    phase_cache = {}

    def phase(a, b):
        """Read-backed phase of two heterozygous variants, or None without aligned reads."""
        if not args.bam or a.zyg != "het" or b.zyg != "het":
            return None
        k = tuple(sorted((a.key(), b.key())))
        if k not in phase_cache:
            phase_cache[k] = phase_pair(args.bam, bprefix, a, b)
        return phase_cache[k]

    def second_allele(v, others):
        """(may a second allele be in trans?, text). others: the other qualifying variants in the gene."""
        others = [x for x in others if x is not v]
        if not others:
            return False, ""
        if v.zyg == "hom" or any(x.zyg == "hom" for x in others):
            return True, ""
        tp = [(x, trio_phase(trio, v, x, sex)) for x in others]
        if any(p == "trans" for _x, p in tp):
            x = next(x for x, p in tp if p == "trans")
            return True, f"with {x.hgvs_p or x.hgvs_c} in trans (one inherited from each parent)"
        if all(p == "cis" for _x, p in tp):
            x = tp[0][0]
            return False, f"with {x.hgvs_p or x.hgvs_c} in cis (both inherited from the same parent): one allele only"
        phases = [(x, phase(v, x)) for x in others]
        trans = [(x, p) for x, p in phases if p and p[0] == "trans"]
        if trans:
            x, p = trans[0]
            return True, f"with {x.hgvs_p or x.hgvs_c} {phase_text(p)}"
        if all(p and p[0] == "cis" for _x, p in phases):
            x, p = phases[0]
            return False, f"with {x.hgvs_p or x.hgvs_c} {phase_text(p)}: one allele only"
        p = next((p for _x, p in phases if p), None)
        return True, phase_text(p) if p else "phase unknown"

    def moi_of(g):
        m = gene_modes(g, gencc.get(g, []), v_chrom_of_gene.get(g), omim_modes(g, pheno, hpoa))
        if not m:  # genes newer than GenCC and the curated table: the inheritance of their HPO diseases
            m = {HPO_MOI[x] for d in pheno.gene_all.get(g, ()) for x in hpoa.get(d, {}).get("inheritance", ())
                 if x in HPO_MOI}
        if not m and g in ACMG_SF:
            m = {"AR"} if ACMG_SF[g] in ("biallelic", "hfe") else ({"XL"} if ACMG_SF[g] == "xl" else {"AD"})
        if not m and v_chrom_of_gene.get(g) == "X":
            m = {"XL"}
        return m

    def in_roh(v):
        return any(c == v.chrom and s <= v.pos <= e for c, s, e, *_ in roh)

    R = Report()
    today = datetime.date.today().isoformat()

    # ---------------------------------------------------------------- diagnostic (ClinVar P/LP)
    plp = [v for v in variants if is_plp(v)]
    diag, carrier, lowpen, review = [], [], [], []
    carrier_note = {}
    by_gene_plp = collections.defaultdict(list)
    for v in plp:
        by_gene_plp[v.gene].append(v)
    for v in plp:
        g = v.gene
        moi = moi_of(g)
        nonpar_x = v.chrom == "X" and not any(a <= v.pos <= b for a, b in PAR_GRCH38)
        second, phase_note = second_allele(v, by_gene_plp[g])
        biallelic = v.zyg == "hom" or second
        two = ("homozygous" if v.zyg == "hom" else
               "two P/LP alleles in this gene (possible compound heterozygote" + (f", {phase_note}" if phase_note else "")
               + ")")
        if v.zyg == "hom" and v.nhomalt and v.nhomalt >= 2:
            two += (f" ({int(v.nhomalt)} homozygotes in gnomAD, whose participants are not screened for every disease: the "
                    "condition may be mild, begin late, not affect everyone or show only under stress, such as fasting or "
                    "infection; this does not make it harmless)")
        dominant_only = bool(moi) and not ({"AR", "XL"} & moi)  # X-linked genes take the recessive cut-off
        if is_low_penetrance_only(v):
            lowpen.append(v)
        elif freq(v) is not None and (freq(v) > 0.05 or (dominant_only and freq(v) > 0.001)):
            review.append((v, f"ClinVar P/LP, but gnomAD frequency {fmt_af(freq(v))} is too common for a highly penetrant "
                              + ("dominant disorder" if dominant_only else "disorder")
                              + ": a low-penetrance/risk allele, an outdated assertion or a mapping artefact"))
        elif not moi:
            review.append((v, "no established gene-disease association or mode of inheritance (GenCC)"))
        elif "AR" in moi and not ({"AD", "XL"} & moi):
            if biallelic:
                diag.append((v, "autosomal recessive: " + two))
            else:
                carrier.append(v)
                if phase_note:
                    carrier_note[v.key()] = phase_note
        elif "XL" in moi and nonpar_x:
            if sex == "male" or v.zyg == "hom":
                diag.append((v, "X-linked: " + ("hemizygous" if sex == "male" else "homozygous")))
            else:
                review.append((v, "X-linked gene, heterozygous female: usually a carrier of an X-linked recessive "
                                  "condition; affected if the condition is X-linked dominant or with skewed X-inactivation"
                                  + ("; G6PD activity in heterozygous women ranges from normal to deficient: measure it "
                                     "before oxidant drugs (primaquine, tafenoquine, rasburicase, dapsone; CPIC)"
                                     if g == "G6PD" else "")))
        elif "AR" not in moi:
            diag.append((v, "autosomal dominant: one allele is sufficient (penetrance may be incomplete)"))
        elif biallelic:
            diag.append((v, "gene with dominant and recessive disorders: " + two))
        else:
            review.append((v, "gene with both dominant and recessive disorders: a heterozygote is affected only by "
                              "the dominant one; check which condition the ClinVar assertion refers to"))

    # ClinVar conflicts that lean pathogenic: listed for review with the genotype's fit, never as a diagnostic finding
    leaning, leaning_fit = [], set()
    by_gene_lean = collections.defaultdict(list)
    for v in variants:
        if "conflicting" in (v.clnsig or "").lower() and (freq(v) is None or freq(v) < args.max_af) \
                and leans_pathogenic((v.info or {}).get("CLNSIGCONF")):
            by_gene_lean[v.gene].append(v)
    for g, vs in by_gene_lean.items():
        moi = moi_of(g)
        for v in vs:
            second, phase_note = second_allele(v, by_gene_plp.get(g, []) + vs)
            two = v.zyg == "hom" or (second and bool({"AR", "XL"} & set(moi)))
            male_x = "XL" in moi and v.chrom == "X" and sex == "male"
            if not moi:
                fit = "no established mode of inheritance (GenCC)"
            elif two:
                fit = "homozygous" if v.zyg == "hom" else ("two alleles of this gene that are pathogenic or lean that way"
                                                           + (f" ({phase_note})" if phase_note else ""))
            elif male_x:
                fit = "X-linked: hemizygous"
            elif "AD" in moi:
                fit = "one allele in a gene with dominant disorders" + (" (and recessive ones)" if "AR" in moi else "")
            elif "AR" in moi:
                fit = "one allele in a gene of recessive disorders: a carrier at most"
            else:
                fit = "one allele; check the gene's inheritance"
            if two or male_x or (moi and "AR" not in moi and "XL" not in moi):
                leaning_fit.add(v.key())
            leaning.append((v, f"{conflict_text(v)} (ClinVar submissions); {fit}"))
    leaning.sort(key=lambda x: (x[0].key() not in leaning_fit, x[0].gene, x[0].pos))
    R.leaning_fit = leaning_fit

    # ---------------------------------------------------------------- automated ACMG classification
    # repeat context of the rare in-frame changes (PM4 outside repeats, BP3 inside)
    inframe_rare = [v for v in variants if (freq(v) is None or freq(v) <= 0.05)
               and any(e in (v.anns[0][1] if v.anns else "") for e in INFRAME_EFFECTS)]
    if args.reference and inframe_rare:
        ictx = reference_contexts(args.reference, prefix, inframe_rare)
        for v in inframe_rare:
            if v.key() in ictx:
                v.repeat = repeat_flag(ictx[v.key()][0], ictx[v.key()][1], len(v.ref))

    def pm3_codes(v, g, moi):
        """ClinGen SVI PM3 points (v1.0) for a recessive gene in a patient whose phenotype matches it: in trans with a
        ClinVar pathogenic variant 1.0 (likely pathogenic 0.5), phase unknown 0.5 (0.25), homozygous 0.5; 1 point is
        PM3 (Moderate), 0.5 PM3_Supporting."""
        if "AR" not in moi or not hpo_match.get(g):
            return []
        best = 0.5 if v.zyg == "hom" and not (v.nhomalt or 0) >= 2 else 0.0
        for x in by_gene_plp.get(g, []):
            if x is v or x.key() == v.key() or x.zyg == "hom":
                continue
            full = "pathogenic" in clin_terms(x)
            ph = trio_phase(trio, v, x, sex)
            if ph is None and phase(v, x):
                ph = phase(v, x)[0]
            pts = (1.0 if full else 0.5) if ph == "trans" else (0.0 if ph == "cis" else (0.5 if full else 0.25))
            best = max(best, pts)
        return ["PM3"] if best >= 1 else (["PM3_Supporting"] if best >= 0.5 else [])

    R.acmg = {}

    def classify(v, g, extra=()):
        """Evidence codes and class of variant v in gene g; kept for the findings table."""
        moi = moi_of(g)
        pc, pn = protein_evidence(v, g, cvp)
        ev = acmg_evidence(v, g, moi, constraint, bool(hpo_match.get(g)), args.max_af, dosage,
                           pc + list(extra) + pm3_codes(v, g, moi))
        if "PP2" in ev and GENE_MISSENSE:
            n_p, n_b = missense_counts(v, g)
            pn = pn + [f"PP2: {n_p} of {n_p + n_b} classified ClinVar missense variants of {g} are pathogenic"]
        bt = bp1_text(v, g, ev, lof_mechanism(g, moi, constraint, dosage))
        pn = pn + ([bt] if bt else [])
        if (v.key(), g) in PVS1_NOTES:
            pn = pn + [PVS1_NOTES[(v.key(), g)]]
        cls, pts = acmg_classify(ev)
        R.acmg[id(v)] = (cls, pts, ev)
        return ev, pn, cls, pts

    def auto_cell(v):
        """ClinVar cell with the automated classification under it (a cross-check of the ClinVar assertion)."""
        g = v.gene
        o = origin(v)[0] if trio else None
        ev, _pn, cls, pts = classify(v, g, dn_codes(v, o, g))
        s = clinvar_cell(v) + "<br><span class='small'>automated: </span>" + acmg_tag(cls, pts) + mave_text(v)
        if (v.key(), g) in PVS1_NOTES:
            s += "<br><span class='small'>" + esc(PVS1_NOTES[(v.key(), g)]) + "</span>"
        if VCEP.get(g):
            nt = VCEP_NOTES.get((v.key(), g), [])
            s += (f"<br><span class='small'>ClinGen VCEP rules: {esc(vcep_label(g))}"
                  + (": " + esc("; ".join(nt)) if nt else ": no change to the default codes") + "</span>")
        if "benign" in cls and "BA1" not in cls:
            s += "<br><span class='small'>disagrees with ClinVar: " + esc(",".join(ev)) + "</span>"
        return s

    # ---------------------------------------------------------------- candidates not in ClinVar
    cands = []
    rare_by_gene = collections.defaultdict(list)
    for v in variants:
        if v.clnsig and not any(t in v.clnsig.lower() for t in ("uncertain", "not_provided", "conflicting")) and (
                not combined(v) or is_plp(v)):
            continue  # classified in ClinVar (handled elsewhere); a benign class says nothing about the variant together
            # with its neighbour
        if freq(v) is not None and freq(v) >= args.max_af:
            continue
        for g in genes_of(v)[:3]:
            # disease genes: GenCC, ACMG SF, the curated table, or an OMIM/Orphanet disease in the HPO annotations
            # (genes described after GenCC's last curation; 73 of the 773 phenopacket-store diseases, README 7)
            if g in gencc or g in ACMG_SF or g in CURATED or any(d in hpoa for d in pheno.gene_all.get(g, ())):
                if (is_lof(v, g) or (is_missense(v, g) and hpo_match.get(g))
                        or (is_missense(v, g) and CODE_RANK.get(missense_code(v, gene=g), 0) >= 2)
                        or (v.joint_rank >= 2 and is_missense(v, g))  # no score exists for the combined change
                        or splice_candidate(v, g, bool(hpo_match.get(g)))
                        or (utr_candidate(v) and lof_mechanism(g, moi_of(g), constraint, dosage))  # less protein
                        or {"PS1", "PM5", "PM5_Strong"} & set(protein_evidence(v, g, cvp)[0])):
                    rare_by_gene[g].append(v)
                break
    for g, vs in rare_by_gene.items():
        moi = moi_of(g)
        loeuf = constraint.get(g, (None, None, None))[0]
        for v in vs:
            lof = is_lof(v, g)
            reasons, consistent = [], False
            if "AR" in moi:  # recessive model: two alleles needed
                others = [x for x in vs + by_gene_plp.get(g, []) if x is not v and not combined(v, x)]  # one change together
                ok, ph_note = second_allele(v, others)
                ok = v.zyg == "hom" or ok
                hom_pop = v.zyg == "hom" and (v.nhomalt or 0) >= 2
                consistent |= ok and not hom_pop
                reasons.append("recessive: " + (f"homozygous, but {int(v.nhomalt)} homozygotes in gnomAD" if hom_pop else
                                                "homozygous" if v.zyg == "hom" else
                                                f"second rare allele in the gene ({ph_note})" if ok else
                                                f"second rare allele {ph_note}" if others else
                                                "single heterozygous allele (carrier at most)"))
                if trio and v.zyg == "hom":
                    o = origin(v)[0]
                    if o == "both":
                        reasons[-1] += ", both parents heterozygous carriers"
                    elif o == "one parent only":
                        reasons[-1] += f", but {ORIGIN_TEXT[o]}"
            if not moi or {"AD", "XL", "MT"} & moi:  # dominant / X-linked model: one rare allele
                strict = freq(v) is None or freq(v) < 1e-4
                hi = dosage.get(g, (None, None))[0]
                tolerant = lof and "XL" not in moi and hi not in (2, 3) and (
                    hi == 40 or (loeuf is not None and loeuf >= 0.6))
                o = origin(v)[0] if trio else None
                who = {"maternal": "mother", "paternal": "father"}.get(o)
                from_unaffected = bool(who) and unaffected(who) and not (v.chrom == "X" and sex == "male")
                consistent |= strict and not tolerant and not from_unaffected
                r = ("dominant/X-linked" if moi else "inheritance unknown")
                if not strict:
                    r += ": too frequent for a dominant disorder"
                elif tolerant:
                    r += (": ClinGen: haploinsufficiency unlikely" if dosage.get(g, (None,))[0] == 40
                          else f": LoF-tolerant gene (LOEUF {loeuf:.2f})")
                elif from_unaffected:
                    r += f": inherited from the unaffected {who}"
                elif o in ("de novo", "possible de novo"):
                    r += f": {o}"
                elif who and affected(who):
                    r += f": inherited from the affected {who}"
                reasons.append(r)
            why = "; ".join(reasons)
            o = origin(v)[0] if trio else None
            ev, pnotes, cls, pts = classify(v, g, dn_codes(v, o, g))
            if id(v) in doubt:
                o = None  # no de novo score
            best = pheno.best_diseases(g, 1)
            score = (2 if hpo_match.get(g) else 0) + (1 if best and best[0][0] >= 0.5 else 0) + \
                (2 if consistent else 0) + (1 if lof else 0) + \
                (1 if "PVS1" in ev else 0) + (1 if CODE_RANK.get(next((c for c in ev if c.startswith("PP3")), ""), 0) >= 2 else 0) + \
                (2 if "PS1" in ev else (1 if {"PM5", "PM5_Strong"} & set(ev) else 0)) + \
                (3 if o == "de novo" and (not moi or {"AD", "XL"} & moi) else (1 if o == "possible de novo" else 0)) - \
                (1 if v.flags and any("depth" in f or "balance" in f for f in v.flags) else 0)
            cands.append((score, v, g, consistent, why, ev, pnotes, cls, pts))
    cands.sort(key=lambda x: (-x[0], -x[8], x[2], x[1].pos))

    # ---------------------------------------------------------------- de novo variants (trio)
    denovo, n_denovo_any, n_denovo_cluster = [], len(screened), 0
    for v in screened:
        if not (v.impact in ("HIGH", "MODERATE") or (v.sai or 0) >= 0.2):
            continue
        o, txt = origin(v)
        if o not in ("de novo", "possible de novo"):
            continue
        clustered = id(v) in doubt
        mp = mosaic_p(v)
        if not clustered and mp is not None and mp < 1e-3:
            txt = (f"alt fraction {v.ab:.2f} of {v.dp} reads, below a heterozygote's 0.5 (p = {mp:.0e}): possibly "
                   "post-zygotic (mosaic), or acquired in blood or cell culture; " + txt)
        n_denovo_cluster += clustered
        g = next((x for x in genes_of(v)[:3] if x in gencc), v.gene)
        moi = moi_of(g)
        ev, pn, cls, pts = classify(v, g, dn_codes(v, o, g))
        rank = -10 if clustered else (2 if o == "de novo" else 0) + (
            2 if g in gencc and (not moi or {"AD", "XL"} & moi) else (1 if g in gencc else 0)) +             (2 if hpo_match.get(g) else 0) + (1 if v.impact == "HIGH" else 0)
        denovo.append((rank, v, g, o, txt, ev, pn, cls, pts))
    denovo.sort(key=lambda x: (-x[0], x[2], x[1].pos))

    # ---------------------------------------------------------------- ACMG SF
    sf = []
    for v in variants:
        for g in genes_of(v)[:2]:
            if g not in ACMG_SF:
                continue
            rule = ACMG_SF[g]
            plp_v = is_plp(v) and not is_low_penetrance_only(v)
            if rule == "hfe":
                if v.pos == 26092913 and v.alt == "A" and v.zyg == "hom" and grch38:
                    sf.append((v, g, "reportable", "HFE p.Cys282Tyr homozygous"))
                continue
            if rule == "ttn" and plp_v and not is_lof(v, g):
                continue
            if plp_v:
                if rule in ("biallelic", "xl"):
                    hemi = rule == "xl" and sex == "male"
                    n = sum(2 if (x.zyg == "hom" or hemi) else 1 for x in variants if is_plp(x) and g in genes_of(x)[:2])
                    sf.append((v, g, "reportable" if n >= 2 else "not reportable (single allele: carrier)",
                               "hemizygous, homozygous or two heterozygous P/LP variants only" if rule == "xl"
                               else "biallelic only"))
                else:
                    sf.append((v, g, "reportable", "P/LP in ClinVar"))
            elif (not v.clnsig or "uncertain" in v.clnsig.lower()) and is_lof(v, g) and (freq(v) is None or freq(v) < 1e-4):
                sf.append((v, g, "review", "rare predicted loss-of-function, not classified in ClinVar"))
            break
    # a call on the laboratory's artefact list (the allele, or a noisy site) is not reported unconfirmed
    sf = [(v, g, "review", note + "; on the laboratory's recurrent-artefact list: confirm (e.g. Sanger) before "
                                  "reporting") if st == "reportable" and v is not None and v.artefact
          else (v, g, st, note) for v, g, st, note in sf]

    # ---------------------------------------------------------------- pharmacogenomics
    tc_index = collections.defaultdict(list)
    for r in target_cov:
        tc_index[r[0]].append(r)

    def target_fraction_20x(chrom, pos):
        for c, s, e, _n, th in tc_index.get(chrom, []):
            if s < pos <= e:
                return th.get("20X", 0) / (e - s) if e > s else 0.0
        return None  # off-target

    fixed_sites = [(a[3], a[4]) for a in PGX_ALLELES] + [(a[3], a[4]) for a in RISK_ALLELES]
    depth_at = site_depths(args.bam, fixed_sites, bprefix) if (args.bam and grch38) else {}

    def lookup(chrom, pos, ref, alt):
        """(alt allele copies or None if not assessable, variant, evidence text)."""
        v = by_pos.get((chrom, pos, alt))
        if depth_at:
            dp = depth_at.get((chrom, pos), 0)
            if v:
                return (2 if v.zyg == "hom" else 1), v, f"called, {dp}x"
            if dp >= args.min_ref_depth:
                return 0, None, f"reference, {dp}x"
            return None, None, f"only {dp}x"
        if target_cov:
            frac = target_fraction_20x(chrom, pos)
            txt = "off-target" if frac is None else f"target {frac:.0%} at 20x"
            if v:
                return (2 if v.zyg == "hom" else 1), v, f"called, DP {v.dp}"
            return (0 if frac is not None and frac >= 0.9 else None), None, txt
        if v:
            return (2 if v.zyg == "hom" else 1), v, f"called, DP {v.dp}"
        return 0, None, "no call; coverage unknown (assumed reference)"

    pgx = collections.OrderedDict()
    for gene, name, rs, chrom, pos, ref, alt, func in PGX_ALLELES:
        n, v, cov = lookup(chrom, pos, ref, alt) if grch38 is not False else (None, None, None)
        pgx.setdefault(gene, []).append((name, rs, func, n, v, cov))
    risk = []
    for gene, name, rs, chrom, pos, ref, alt, text in RISK_ALLELES:
        n, v, cov = lookup(chrom, pos, ref, alt) if grch38 is not False else (None, None, None)
        risk.append((gene, name, rs, n, v, cov, text))

    clinvar_drug = [v for v in variants if "drug_response" in v.clnsig.lower()]
    other_assoc = [v for v in variants if v.clnsig and not is_plp(v) and any(
        t in v.clnsig.lower() for t in ("risk_factor", "association", "protective", "affects", "risk_allele"))
        and "drug_response" not in v.clnsig.lower()]

    # ---------------------------------------------------------------- sequence context of reported variants
    if args.reference:
        shown = {v.key(): v for v in [x[0] for x in diag] + [x[0] for x in review] + carrier + lowpen
                 + [c[1] for c in cands] + [x[0] for x in sf] + [d[1] for d in denovo]}
        ctx = reference_contexts(args.reference, prefix, list(shown.values()))
        for k, v in shown.items():
            if k in ctx:
                seq, off = ctx[k]
                if seq[off:off + len(v.ref)] != v.ref.upper():
                    v.flags.append("REF does not match reference")
                f = repeat_flag(seq, off, len(v.ref))
                if f and f not in v.flags:
                    v.flags.append(f)

    # a ClinVar P/LP allele in a recessive gene with a second allele that only the automated rules rate P/LP is not a
    # plain carrier: possibly two disease-causing alleles (a diagnosis needs that second classification confirmed)
    for v in list(carrier):
        two = [c for c in cands if c[2] == v.gene and c[1] is not v and c[3] and c[1].zyg == "het"
               and c[7] in ("pathogenic", "likely pathogenic")]
        if not two:
            continue
        cv, cls = two[0][1], two[0][7]
        ok, ph = second_allele(v, [cv])
        if not ok:
            continue
        low = low_confidence(cv)
        R.two_hit[v.key()] = (cv, cls, ph or "phase unknown", low)
        carrier.remove(v)
        carrier_note.pop(v.key(), None)
        review.append((v, TWO_HIT + " a second allele, "
                          f"{cv.hgvs_p or cv.hgvs_c}, is not classified in ClinVar but the automated rules rate it "
                          f"{cls} (compound heterozygote if in trans, {ph or 'phase unknown'}"
                          + (f"; the second call is low confidence: {', '.join(low)}" if low else "")
                          + "); affected only if that classification and the phase are confirmed, otherwise a carrier"))

    # confident calls first in every table (low-confidence calls stay listed, marked)
    diag, review = conf_sorted(diag, key=lambda x: x[0]), conf_sorted(review, key=lambda x: x[0])
    carrier, lowpen = conf_sorted(carrier), conf_sorted(lowpen)
    sf = conf_sorted(sf, key=lambda x: x[0])
    cands = conf_sorted(cands, key=lambda x: x[1])
    denovo = conf_sorted(denovo, key=lambda x: x[1])
    panel_hidden = {}
    if PANEL and args.panel_scope == "restrict":  # primary findings in panel genes only (green or amber)
        def in_panel(g):
            return any(r in ("green", "amber") for _l, r, _m in PANEL.get(g, ()))
        for name, lst, gene_of in (("diagnostic", diag, lambda x: x[0].gene), ("review", review, lambda x: x[0].gene),
                                   ("candidate", cands, lambda x: x[2]), ("de novo", denovo, lambda x: x[2])):
            keep = [x for x in lst if in_panel(gene_of(x))]
            panel_hidden[name] = sorted({gene_of(x) for x in lst if not in_panel(gene_of(x))})
            lst[:] = keep

    def short(v, gene=True):
        txt = f"{v.gene} {v.hgvs_p or v.hgvs_c}" if gene else v.gene
        return esc(txt) + (" <i>(low confidence)</i>" if low_confidence(v) else "")

    # ---------------------------------------------------------------- copy-number variants
    cnv_calls, cnv_status = load_cnv(args.cnv_calls)
    cnv_summ = load_cnv_summary(args.cnv_summary)
    cnv_regions = load_clingen_regions(args.clingen_regions)
    cnv_parents = {"mother": load_cnv_targets(args.mother_cnv), "father": load_cnv_targets(args.father_cnv)}
    small_by_gene = collections.defaultdict(list)  # P/LP and candidate small variants per gene (compound het)
    for v, _w in diag + review:
        small_by_gene[v.gene].append(v)
    for v in carrier:
        small_by_gene[v.gene].append(v)
    for _s, v, g, *_r in cands:
        small_by_gene[g].append(v)
    cnv_rows = []  # (rank, call, codes, notes, total, class, fit, origin)
    for c in cnv_calls:
        loss, cn, normal = c["type"] == "DEL", c["copy_number"], c["normal_copies"]
        par = cnv_parent_status(c, cnv_parents)
        c["parents"] = par
        origin_c = None
        if par:
            present = [w for w, (st, _r) in par.items() if st == "present"]
            if present:
                origin_c = ("inherited (unaffected)" if all(unaffected(w) for w in present) else
                            ("inherited (affected)" if any(affected(w) for w in present) else "inherited"))
            elif len(par) == 2 and all(st == "absent" for st, _r in par.values()):
                # de novo CNVs are rare: a weak call absent from both parents is more often noise than a new event
                if c["log10_bf"] < 10 or c["targets"] < 5:
                    origin_c = "absent from both parents (weak call: review)"
                elif trio and not trio.parentage_ok:
                    origin_c = "absent from both parents (parentage failed)"
                else:
                    origin_c = "de novo"
            elif any(st == "unclear" for st, _r in par.values()):
                origin_c = "unclear in a parent"
            else:
                origin_c = "absent from the parent given"
        codes, notes = cnv_evidence(c, K, constraint, cnv_regions, origin_c)
        for ch, s_, e_, locus in SOMATIC_REARRANGING:
            if c["chrom"] == ch and c["start"] < e_ and s_ < c["end"]:
                notes.append(f"{locus} locus: deletions here arise somatically by V(D)J rearrangement in lymphocytes "
                             "and cell lines; not evidence of a germline CNV")
                c["confidence"] = (c["confidence"] + ", " if c["confidence"] != "high" else "low: ") + f"{locus} locus"
        total = round(sum(p for _, p, _ in codes), 2)
        fit = []  # clinical fit with the genes' inheritance
        for g, k, n in c["gene_exons"]:
            moi = gene_modes(g, K.gencc.get(g, []), c["chrom"], omim_modes(g, K.pheno, K.hpoa or {}))
            if not moi:
                continue
            hemi_x = c["chrom"] == "X" and normal == 1
            if loss and cn == 0 and ("AR" in moi or (hemi_x and "XL" in moi)):
                fit.append(f"{g}: {'hemizygous' if hemi_x else 'homozygous'} loss of {k}/{n} exons in a "
                           f"{'recessive' if 'AR' in moi else 'X-linked'} gene")
            elif loss and cn == 1 and "AD" in moi and lof_mechanism(g, moi, constraint, K.dosage):
                fit.append(f"{g}: heterozygous loss in a dominant gene where loss of function causes disease")
            elif loss and cn == 1 and "AR" in moi:
                other = list({id(v): v for v in small_by_gene.get(g, [])}.values())
                inside_hom = [v for v in other if v.chrom == c["chrom"] and c["start"] < v.pos <= c["end"] and v.zyg == "hom"]
                if inside_hom:
                    fit.append(f"{g}: {', '.join(short(v) for v in inside_hom)} appears homozygous inside the "
                               "heterozygous deletion, so it is hemizygous: in trans with the deletion (compound "
                               "heterozygous)")
                elif other:
                    fit.append(f"{g}: heterozygous deletion plus {', '.join(short(v) for v in other[:3])}: possible "
                               "compound heterozygote (phase unknown; parents' testing decides)")
                else:
                    fit.append(f"{g}: heterozygous deletion in a recessive gene: carrier")
            elif not loss and "AD" in moi and K.dosage.get(g, (None, None))[1] in (2, 3):
                fit.append(f"{g}: duplication of a triplosensitive dominant gene")
        cls = cnv_class(total)
        rank = (c["confidence"] != "high", -total, -len(fit), -c["log10_bf"])
        cnv_rows.append((rank, c, codes, notes, total, cls, fit, origin_c))
    cnv_rows.sort(key=lambda x: x[0])
    cnv_high = [x for x in cnv_rows if x[1]["confidence"] == "high"]
    cnv_report = [x for x in cnv_high if x[5] in ("pathogenic", "likely pathogenic") or x[6]]
    cnv_sex = cnv_summ.get("sex_complement")
    cnv_aneu = cnv_summ.get("aneuploidy", [])
    covered = Covered(target_cov) if target_cov else None
    both_parents = bool(trio) and all(trio.vcf.get(w) is not None for w in ("mother", "father"))
    upd_segs, upd_rates = upd_scan(variants, trio, sex, covered, cnv_calls, roh) if both_parents else ([], {})

    def aneu_origin(text):
        """parent of origin of a reported chromosome gain or sex-chromosome aneuploidy (trio)"""
        if not both_parents:
            return ""
        m = re.match(r"chromosome (\w+): (gain|partial gain)", text)
        if m:
            return gain_origin_text(gain_origin(variants, trio, m.group(1)))
        if text.startswith("sex chromosomes") or re.match(r"chromosome X: ", text):
            return "X chromosomes: " + x_parents_text(x_parents(variants, trio, covered))
        return ""

    def aneu_name(text):
        m = re.match(r"chromosome (\w+): gain of a whole copy", text)
        if m and m.group(1) in ANEUPLOIDY_NAMES:
            return ANEUPLOIDY_NAMES[m.group(1)]
        m = re.match(r"sex chromosomes (\w+)", text)
        return ANEUPLOIDY_NAMES.get(m.group(1), "") if m else ""

    # ---------------------------------------------------------------- coverage of clinically relevant genes
    gene_cov = collections.defaultdict(lambda: [0, 0, 0])
    for c, s, e, name, th in gene_cov_rows:
        g = gene_cov[name]
        g[0] += e - s
        g[1] += th.get("20X", 0)
        g[2] += th.get("10X", 0)

    # genomic HGVS names of the variants a table may show (indels 3'-shifted on the reference)
    shown_g = [v for v in variants if v.clnsig or freq(v) is None or freq(v) <= 0.05]
    gctx = reference_contexts(args.reference, prefix, [v for v in shown_g if len(v.ref) != 1 or len(v.alt) != 1],
                              flank=100) if args.reference else {}
    for v in shown_g:
        v.hgvs_g = hgvs_g(v, gctx.get(v.key()))

    # ---------------------------------------------------------------- literature of the reported variants and genes
    LIT_V.clear()
    LIT_G.clear()
    lit_vs = ([(x[0], None) for x in diag + review] + [(v, None) for v in carrier + lowpen]
              + [(c[1], c[2]) for c in cands] + [(x[0], x[1]) for x in sf] + [(d[1], d[2]) for d in denovo])
    LIT_V.update(load_literature(args.literature_variants, {k for v, g in lit_vs for k in lit_keys(v, g)}))
    LIT_G.update(load_lit_genes(args.literature_genes, {g or v.gene for v, g in lit_vs}))

    # ================================================================ HTML
    R.h(f"<!doctype html><html><head><meta charset='utf-8'><title>Exome report: {esc(sample)}</title>"
        f"<style>{CSS}</style></head><body>")
    R.h(f"<h1>Exome interpretation report</h1><p class='sub'>Sample <b>{esc(sample)}</b> &middot; generated {today} "
        f"by wes_clinical_report {VERSION} &middot; reference {'GRCh38' if grch38 else ('unknown build' if grch38 is None else 'non-GRCh38')}</p>")
    R.h("<div class='box warn'><b>Research use / decision support only.</b> Findings come from automated rules applied "
        "to ClinVar, GenCC, gnomAD and HPO data. Every finding that may be acted on must be reviewed by a qualified "
        "clinical scientist and confirmed by an orthogonal method (e.g. Sanger sequencing) in an accredited "
        "laboratory before it is reported to a patient or used for treatment decisions.</div>")

    # summary
    sf_rep = [x for x in sf if x[2] == "reportable"]
    n_pgx_act = 0
    pgx_summary = []
    for gene, alle in pgx.items():
        dip, ph = pgx_pheno(gene, alle)
        pgx_summary.append((gene, dip, ph))
        if not re.match(r"^(Normal|normal|typical|indeterminate)", ph) and dip != "indeterminate":
            n_pgx_act += 1
    R.h("<h2>Summary</h2><div class='box'><ul>")
    R.h(f"<li><b>Diagnostic findings</b> (ClinVar pathogenic/likely pathogenic, genotype consistent with inheritance): "
        f"<b>{len(diag)}</b>" + (": " + ", ".join(short(v) for v, _ in diag) if diag else "") + "</li>")
    R.h(f"<li><b>Pathogenic variants with unclear inheritance fit</b> (review): <b>{len(review)}</b>"
        + (": " + ", ".join(short(v) for v, _ in review) if review else "") + "</li>")
    n_lp = [c for c in cands if c[7] in ("pathogenic", "likely pathogenic")]
    R.h(f"<li><b>Candidate variants needing review</b> (not classified in ClinVar): <b>{sum(1 for c in cands if c[3])}</b> "
        f"inheritance-consistent of {len(cands)}; automated ACMG class pathogenic or likely pathogenic: <b>{len(n_lp)}</b>"
        + (" (" + ", ".join(short(c[1]) for c in n_lp[:6]) + ")" if n_lp else "") + "</li>")
    R.h(f"<li><b>Secondary findings ({ACMG_SF_VERSION})</b>: <b>{len(sf_rep)}</b> reportable"
        + (": " + ", ".join(short(v) for v, *_ in sf_rep) if sf_rep else "") + "</li>")
    R.h(f"<li><b>Carrier status</b> (one P/LP allele in a recessive gene): <b>{len(carrier)}</b>"
        + (": " + ", ".join(short(v, gene=False) for v in carrier) if carrier else "") + "</li>")
    R.h(f"<li><b>Pharmacogenomics</b>: {n_pgx_act} of {len(pgx_summary)} genes with a non-normal phenotype; "
        f"{len(clinvar_drug)} ClinVar drug-response variants</li>")
    R.h(f"<li><b>Risk alleles / associations</b>: {sum(1 for r in risk if r[3])} of {len(risk)} tested alleles carried; "
        f"{len(other_assoc)} other ClinVar risk/association variants</li>")
    if roh:
        big = [s for s in roh if s[3] >= 1_000_000]
        R.h(f"<li><b>Runs of homozygosity</b>: {len(big)} segments &ge; 1 Mb, total {sum(s[3] for s in big) / 1e6:.1f} Mb</li>")
    R.h(f"<li><b>Sex (genetic)</b>: {esc(sex)}" + (f"; sex chromosomes from read depth: {esc(cnv_sex)}" if cnv_sex else "")
        + "</li>")
    if args.cnv_calls:
        if cnv_status:
            R.h(f"<li><b>Copy-number variants</b>: {esc(cnv_status)}</li>")
        else:
            pl = [x for x in cnv_report if x[5] in ("pathogenic", "likely pathogenic")]
            R.h(f"<li><b>Copy-number variants</b> (exome read depth): <b>{len(cnv_report)}</b> of clinical interest "
                f"({len(pl)} pathogenic/likely pathogenic by CNV points)"
                + (": " + ", ".join(f"{x[1]['type']} {esc(','.join(g for g, _, _ in x[1]['gene_exons'][:3]))}"
                                    for x in cnv_report[:5]) if cnv_report else "")
                + f"; {len(cnv_high)} high-confidence and {len(cnv_calls) - len(cnv_high)} low-confidence calls in all</li>")
        if cnv_aneu:
            R.h("<li><b>Chromosome dosage</b>: <b>" + "; ".join(esc(a + (f" ({aneu_name(a)})" if aneu_name(a) else "")
                                                                    + (f"; {aneu_origin(a)}" if aneu_origin(a) else ""))
                                                      for a in cnv_aneu) + "</b></li>")
    if trio:
        conf = sum(1 for d in denovo if d[3] == "de novo")
        R.h(f"<li><b>Trio</b> ({' and '.join(trio.present())} given; affected parents: {esc(args.affected_parents)}): "
            + (f"<b>{conf}</b> de novo and {len(denovo) - conf} possibly de novo protein-altering variants"
               + (": " + ", ".join(short(d[1]) for d in denovo[:6]) if denovo else "")
               if len(trio.present()) == 2 else "one parent only, no de novo analysis")
            + ("" if trio.parentage_ok or not trio.qc else "; <b>parentage check failed</b>") + "</li>")
        if both_parents:
            R.h("<li><b>Uniparental disomy</b> (trio, section 9): "
                + ("<b>" + "; ".join(esc(upd_label(d)) for d in upd_segs) + "</b>" if upd_segs else "none found")
                + "</li>")
    if hpo_terms:
        R.h(f"<li><b>Phenotype</b>: {', '.join(esc(t + ' ' + hpo_names.get(t, '(unknown term)')) for t in sorted(hpo_terms))}; "
            f"{len(hpo_match)} genes associated</li>")
    else:
        R.h("<li><b>Phenotype</b>: no HPO terms given; candidates are not phenotype-ranked</li>")
    R.h("<li><b>In plain language</b>: everything this exome shows, with confidence and the confirmation each "
        "result needs, is in section 14 (also a separate text file)</li>")
    mark_summary = len(R.parts)
    R.h("</ul></div>")
    mark_section = len(R.parts)

    # sample QC
    R.h("<h2>1. Sample and data quality</h2><ul class='kv'>")
    for k, label, f in (("variants", "QC-passed on-target variants", "{:,}"), ("snv", "SNVs", "{:,}"),
                        ("indel", "Indels / other", "{:,}"), ("tstv", "Ts/Tv (SNVs; ~2.4-3.3 for exomes, lower with UTR/flanking sites)", "{:.2f}"),
                        ("het_hom", "Het/hom ratio (autosomal SNVs; expectation 1.3-2.0)", "{:.2f}"),
                        ("het_ab_median", "Median alt allele fraction of het SNVs (expect ~0.5)", "{:.2f}"),
                        ("het_ab_low", "Het SNVs with alt fraction < 0.3 (contamination hint if high)", "{:.1%}"),
                        ("x_het_frac", "chrX non-PAR SNV heterozygosity", "{:.2f}"),
                        ("y_ratio", "chrY / autosomal target coverage", "{:.3f}"),
                        ("mean_target_cov", "Mean target coverage", "{:.1f}x"),
                        ("pct_10X", "Target bases >= 10x", "{:.1f}%"), ("pct_20X", "Target bases >= 20x", "{:.1f}%"),
                        ("pct_30X", "Target bases >= 30x", "{:.1f}%")):
        if qc.get(k) is not None:
            R.h(f"<li>{esc(label)}: <b>{f.format(qc[k])}</b></li>")
    lin_items, lin_warn, lin_rows = lineage_items(mito_sum, yhaplo, sex)
    anc_li, anc_rows = ancestry_item(ancestry)
    R.h(f"<li>Genetic sex: <b>{esc(sex)}</b></li>" + anc_li + "".join(lin_items) + "</ul>")
    R.rows.extend(anc_rows + lin_rows)
    if trio and trio.qc:
        parts = []
        for w in ("mother", "father"):
            r, n = trio.qc[w]
            if r is not None:
                parts.append(f"{w} carries the allele at {r:.1%} of {n:,} common homozygous sites")
        r, n = trio.qc["het"]
        if r is not None:
            parts.append(f"a parent carries it at {r:.1%} of {n:,} common heterozygous sites")
        R.h("<p>Trio check (common SNVs, parents' calls): " + esc("; ".join(parts)) + "."
            + ("" if trio.parentage_checked else " Too few common sites (&lt; 100) to check parentage.") + "</p>")
        if not trio.parentage_ok:
            R.h("<div class='box alert'>The parents' genotypes do not fit the proband's (expected &ge; 90%, usually "
                "&ge; 97%): sample mix-up, non-paternity/non-maternity or a parental sample of poor quality. De novo "
                "status is not used as evidence (no PS2).</div>")
    warn = list(lin_warn)
    if qc.get("tstv") is not None and not (2.3 <= qc["tstv"] <= 3.5):
        warn.append("Ts/Tv outside the usual exome range: check for false positives or off-target calls.")
    if qc.get("het_ab_low") is not None and qc["het_ab_low"] > 0.15:
        warn.append("Many heterozygous calls with low alt fraction: possible sample contamination or mosaicism.")
    if qc.get("pct_20X") is not None and qc["pct_20X"] < 90:
        warn.append(f"Only {qc['pct_20X']:.0f}% of target bases reach 20x (clinical exomes usually require >= 90-95%): "
                    "absence of findings is not reliable in poorly covered genes (see section 12).")
    idt = load_hla(args.identity)  # wes_identity summary (JSON)
    if idt:
        con = idt.get("contamination")
        R.h(f"<p>DNA contamination ({esc(idt.get('tool', 'wes_identity'))}, {idt.get('sites_used', 0):,} common SNVs): "
            f"<b>{100 * con:.1f}%</b> of the reads from another person" if con is not None else
            "<p>DNA contamination: not estimated (too few reads at the identity sites)")
        R.h(f"; sample identity checked against {idt.get('compared', 0)} other samples' fingerprints"
            + (": " + "; ".join(esc(f"{r['sample']}: {r['relation']} (kinship {r['kinship']:.2f})")
                                for r in idt.get("related", [])) if idt.get("related") else
               (": no duplicate and no relative" if idt.get("compared") else "") ) + ".</p>")
        if con is not None and con >= IDENTITY_CONTAMINATED:
            warn.append(f"DNA contamination of about {100 * con:.0f}%: allele fractions, heterozygous calls and mosaic "
                        "variants are unreliable; repeat the extraction or the library if the result matters.")
            R.rows.append(("sample_contamination", None, ("", f"{100 * con:.1f}%", "another person's DNA in the sample")))
        for r in idt.get("related", []):
            R.rows.append(("sample_relative", None, ("", r["sample"], f"{r['relation']} (kinship {r['kinship']:.2f})")))
            if r["relation"].startswith("same person"):
                warn.append(f"The genotypes match sample {r['sample']}: the same person (duplicate, sample swap or "
                            "identical twin). Check the sample identities.")
    kn_date, kn_rows, kn_warn = (knowledge.check(knowledge.load(args.manifest), vars(args), datetime.date.today())
                                 if args.manifest else (None, [], []))
    warn += kn_warn
    if warn:
        R.h("<div class='box warn'>" + "<br>".join(esc(w) for w in warn) + "</div>")

    # diagnostic
    panel_section(R, panels, panels_src, panel_keys, panel_missing, panel_suggestions, pheno, gene_cov,
                  diag + review, cands, carrier, panel_hidden, args.panel_scope)
    R.h("<h2>2. Diagnostic findings</h2><p class='small'>ClinVar pathogenic or likely pathogenic variants (not "
        "conflicting) whose genotype fits the gene's mode of inheritance (GenCC): one allele in dominant or X-linked "
        "genes, two alleles in recessive genes. Whether a finding explains the patient's condition depends on the "
        "clinical picture.</p>")
    R.table(["Variant", "Genotype", "ClinVar", "gnomAD frequency", "Gene-disease (GenCC)", "Interpretation"],
            [[var_cell(v), gt_cell(v), auto_cell(v), freq_cell(v),
              disease_cell(v.gene, K), esc(with_origin(v, why, "autosomal dominant" in why or "X-linked" in why))]
             for v, why in diag])
    for v, why in diag:
        R.rows.append(("diagnostic", v, with_origin(v, why, "autosomal dominant" in why or "X-linked" in why)))
    R.h("<h3>Pathogenic variants whose relevance depends on the condition (review)</h3><p class='small'>Genes with "
        "both dominant and recessive disorders, X-linked genes in heterozygous females, and genes without an "
        "established disease association in GenCC.</p>")
    R.table(["Variant", "Genotype", "ClinVar", "gnomAD frequency", "Gene-disease (GenCC)", "Why review"],
            [[var_cell(v), gt_cell(v), auto_cell(v), freq_cell(v),
              disease_cell(v.gene, K), esc(with_origin(v, why))] for v, why in review])
    for v, why in review:
        R.rows.append(("pathogenic_review", v, with_origin(v, why)))
    if leaning:
        R.h("<h3>ClinVar laboratories disagree, most say pathogenic (review)</h3><p class='small'>ClinVar lists these as "
            "conflicting, but more laboratories call them pathogenic or likely pathogenic than uncertain, and none calls "
            "them benign. Of such variants of January 2025 whose conflict was resolved by November 2026, 473 of 479 "
            "(98.7 %) became pathogenic or likely pathogenic; 1,217 others are still in conflict. Not a "
            "diagnostic finding: read the submissions in ClinVar. The counts add nothing to the automated class.</p>")
        R.table(["Variant", "Genotype", "ClinVar", "gnomAD frequency", "Gene-disease (GenCC)", "Why review"],
                [[var_cell(v), gt_cell(v), auto_cell(v), freq_cell(v), disease_cell(v.gene, K), esc(with_origin(v, why))]
                 for v, why in leaning])
        for v, why in leaning:
            R.rows.append(("clinvar_leans_pathogenic", v, with_origin(v, why)))
    if lowpen:
        R.h("<h3>Low-penetrance pathogenic alleles</h3>")
        R.table(["Variant", "Genotype", "ClinVar", "gnomAD frequency"],
                [[var_cell(v), gt_cell(v), clinvar_cell(v), freq_cell(v)] for v in lowpen])
        for v in lowpen:
            R.rows.append(("low_penetrance", v, ""))

    # candidates
    R.h("<h2>3. Candidate variants not classified in ClinVar</h2><p class='small'>Rare (gnomAD frequency &lt; "
        f"{args.max_af:g}) predicted loss-of-function variants in genes with an established disease association "
        "(GenCC definitive/strong/moderate/supportive)" + (", rare missense/in-frame variants in genes matching "
                                                          "the patient's phenotype" if hpo_terms else "")
        + ", rare missense variants with AlphaMissense at PP3_Moderate or stronger (>= 0.906) and rare variants "
        "predicted to alter splicing outside the canonical sites (SpliceAI >= 0.5; >= 0.2 in phenotype-matched genes)"
        + (" and rare missense variants at a residue where ClinVar has a pathogenic missense variant (PS1/PM5)" if cvp else "")
        + ". Each variant gets an automated ACMG/AMP class from the evidence codes a VCF supports, combined by the "
        "point system (pathogenic &ge; 10 points, likely pathogenic 6-9, uncertain 0-5, likely benign -1 to -6, benign "
        "&le; -7; methods in section 13). It is a draft for the analyst: segregation, functional, case-count and "
        "literature evidence are missing, and PM3/PP4/PS2 depend on the phenotype terms given. Rows are ranked by "
        "phenotype match, inheritance fit and variant consequence, then by points.</p>")
    rows = []
    for score, v, g, consistent, why, ev, pnotes, cls, pts in cands[:args.max_candidates]:
        a = ann_for_gene(v, g) or v.anns[0]
        loeuf = constraint.get(g, (None, None, None))[0]
        rows.append([var_cell(v).replace(f"<b>{esc(v.gene)}</b>", f"<b>{esc(g)}</b>"), gt_cell(v),
                     esc(a[1].replace("&", " & ")) + (f"<br><span class='small'>LOEUF {loeuf:.2f}</span>" if loeuf is not None else ""),
                     freq_cell(v), disease_cell(g, K),
                     ("" if consistent else tag("inheritance not met", "t-grn") + "<br>") + esc(why),
                     acmg_tag(cls, pts) + "<br>"
                     + " ".join(tag(c, "t-red" if c.startswith(("PVS", "PS")) else ("t-grn" if c.startswith("B") else "")) for c in ev)
                     + (f"<br><span class='small'>{esc(predictor_text(v))}</span>" if predictor_text(v) else "")
                     + "".join(f"<br><span class='small'>{esc(n)}</span>" for n in pnotes)])
        R.rows.append(("candidate" if consistent else "candidate_inheritance_not_met", v,
                       with_origin(v, "; ".join([why, ",".join(ev)] + pnotes))))
    R.table(["Variant", "Genotype", "Consequence", "gnomAD frequency", "Gene-disease (GenCC)", "Inheritance fit",
             "ACMG class (automated) and evidence"], rows)
    if len(cands) > args.max_candidates:
        R.h(f"<p class='small'>{len(cands) - args.max_candidates} more candidates in the TSV output.</p>")
        for score, v, g, consistent, why, ev, pnotes, cls, pts in cands[args.max_candidates:]:
            R.rows.append(("candidate" if consistent else "candidate_inheritance_not_met", v,
                           with_origin(v, "; ".join([why, ",".join(ev)] + pnotes))))

    # phenotype match by disease
    if hpo_terms and pheno.disease_terms:
        R.h("<h3>Diseases matching the phenotype in genes with a finding</h3><p class='small'>For every gene with a "
            "diagnostic, review or candidate variant: the linked disease (HPO annotations) that explains the largest share "
            "of the patient's phenotype, weighting each term by its information content (rare features count more than "
            "common ones). Terms the disease does not explain argue against it, or for a second diagnosis.</p>")
        fgenes = collections.OrderedDict()
        for v, _w in diag + review:
            fgenes.setdefault(v.gene, []).append(v)
        for c in cands:
            fgenes.setdefault(c[2], []).append(c[1])
        rows = []
        for g, vs in fgenes.items():
            for sc, d, terms in pheno.best_diseases(g, 1):
                if sc <= 0:
                    continue
                info = hpoa.get(d, {})
                miss = sorted(pheno.terms - set(terms))
                rows.append((sc, [f"<b>{esc(info.get('name', d))}</b><br><span class='small'>{esc(d)}"
                                  + (f"; {esc(disease_features(d, info))}" if disease_features(d, info) else "") + "</span>",
                                  f"<b>{esc(g)}</b><br><span class='small'>"
                                  + esc(", ".join(dict.fromkeys(x.hgvs_p or x.hgvs_c for x in vs))) + "</span>",
                                  f"{sc:.0%}", esc(", ".join(f"{t} {hpo_names.get(t, '')}" for t in terms)),
                                  esc(", ".join(f"{t} {hpo_names.get(t, '')}" for t in miss)) or "none"]))
                R.rows.append(("phenotype_match", None, (g, d, f"{sc:.2f} {info.get('name', '')}")))
        rows.sort(key=lambda r: -r[0])
        R.table(["Disease", "Gene and variants", "Phenotype explained", "Patient terms explained", "Not explained"],
                [r[1] for r in rows[:30]])

    # de novo variants
    if trio:
        R.h("<h3>De novo variants (trio)</h3>")
        if not trio.parentage_ok:
            R.h("<div class='box alert'><b>Parentage check failed</b> (section 1): the parents' genotypes do not fit "
                "the proband's, so most variants below are inherited from the biological parents, not de novo. Confirm "
                "the sample identities before using this table; no de novo evidence (PS2/PM6) is applied.</div>")
        if len(trio.present()) < 2:
            R.h("<p class='none'>Only one parent given: de novo variants cannot be identified.</p>")
        else:
            R.h("<p class='small'>Rare (gnomAD &lt; 0.01 %), protein-altering or predicted splice-altering variants of "
                "good quality (QUAL &ge; 30, depth &ge; 20, alt fraction &ge; 0.25) that neither parent's calls contain"
                + (", checked in the parents' reads: <b>de novo</b> when both parents have &ge; 15 reads and at most one "
                   "alt read, <b>possibly de novo</b> when a parent's reads are missing or too few"
                   if trio.bam["mother"] and trio.bam["father"] else
                   "; without the parents' reads, absence from their calls may be missing coverage (<b>possibly de "
                   "novo</b>)")
                + f". {n_denovo_any} variants of any consequence passed the quality and frequency filters and are absent "
                "from both parents' calls (an exome usually has 1-3 true coding de novo variants; many more point to "
                "missed parental calls or a sample problem). PS2 (confirmed de novo) is applied at Moderate strength "
                "when the gene matches the phenotype (ClinGen SVI de novo points), PM6_Supporting for a possible de "
                "novo variant in a phenotype-matched gene."
                + (f" {n_denovo_cluster} listed variants lie in a cluster of 3 or more parent-absent changes within "
                   "10 bp (the pattern of reads from a paralogous copy) or have no reference reads in a heterozygous "
                   "call (a repeat or complex locus the parents' calls may write differently): they are listed last, "
                   "as possibly de novo, without de novo points." if n_denovo_cluster else "") + "</p>")
            rows = []
            for rank, v, g, o, txt, ev, pn, cls, pts in denovo:
                a = ann_for_gene(v, g) or (v.anns[0] if v.anns else [""] * 11)
                rows.append([var_cell(v).replace(f"<b>{esc(v.gene)}</b>", f"<b>{esc(g)}</b>"), call_cell(v, sex),
                             esc(a[1].replace("&", " & ")), freq_cell(v), disease_cell(g, K),
                             tag(ORIGIN_TEXT[o], "t-red" if o == "de novo" else "t-amb") + f"<br><span class='small'>{esc(txt)}</span>",
                             acmg_tag(cls, pts) + "<br>"
                             + " ".join(tag(c, "t-red" if c.startswith(("PVS", "PS")) else ("t-grn" if c.startswith("B") else ""))
                                        for c in ev) + "".join(f"<br><span class='small'>{esc(n)}</span>" for n in pn)])
                R.rows.append(("de_novo" if o == "de novo" else "de_novo_possible", v,
                               "; ".join([ORIGIN_TEXT[o], txt, ",".join(ev)] + pn)))
            R.table(["Variant", "Genotype", "Consequence", "gnomAD frequency", "Gene-disease (GenCC)", "Parents",
                     "ACMG class (automated) and evidence"], rows)

    joint_section(R, joint_rows, joint_counts, bool(args.reference), bool(args.bam), args.max_af, moi_of)
    if args.utr_models:
        R.h("<p class='small'><b>Start signals before the protein.</b> 5′UTR variants of MANE Select transcripts checked for "
            "upstream ATGs: " + esc(", ".join(f"{k}: {utr_counts[k]}" for k in ("checked", "upstream ATG changed", "marked",
                                                                     "outside the 5′UTR exons") if k in utr_counts) or "none") + ". A variant that "
            "creates an upstream ATG reading out of frame into the protein's start (or removes such a stop or ATG) is marked; "
            "a rare one in a gene where loss of function causes disease is a candidate (no ACMG code; " + UTR_LR + ").</p>")

    # copy-number variants and chromosome dosage
    mosaic_section(R, args.mosaic_tsv, args.mosaic_json, K.gencc, args.utr_models, args.reference, prefix)
    repeat_na, repeat_kb = repeats_section(R, args.repeats_tsv, args.repeats_json)
    R.h("<h2>4. Copy-number variants and chromosome dosage</h2>")
    if not args.cnv_calls:
        R.h("<p class='none'>Not analysed: no copy-number calls given (the FASTQ workflow calls them from the "
            "targets' read depth against a panel of at least 3 other samples of the same kit).</p>")
    elif cnv_status:
        R.h(f"<p class='none'>{esc(cnv_status[:1].upper() + cnv_status[1:])}.</p>")
    else:
        sm = cnv_summ
        R.h("<p class='small'>Deletions and duplications called from the read depth of the capture targets against a "
            f"panel of {len(sm.get('panel', []))} samples of the same kit"
            + (f" ({esc(', '.join(sm.get('panel', [])))})" if sm.get("panel") else "")
            + f"; {sm.get('targets_used', '?'):,} targets used, ratio noise (robust SD) {sm.get('ratio_sd_autosomes', 0):.3f}. "
            "A call is <b>high confidence</b> with at least 3 targets, mostly outside segmental duplications, not seen "
            "in the panel and log10 Bayes factor &ge; 5. In validation at 50x mean target depth with a 6-sample panel, "
            "heterozygous deletions of 5 or more targets were found 83 % of the time (10 targets: all), of 3 targets "
            "28 %. Deletions of one or two exons are not detected: at 100x, none of the 24 GIAB HG002 deletions of 1-2 "
            "targets were found and 3-5 % of simulated heterozygous single-target deletions; a scan for them was "
            "tested and not adopted (10-25 % of its calls true). A negative result does not exclude a CNV. "
            "CNV points: the ACMG/ClinGen CNV scoring (Riggs et al., Genet Med 2020) for the evidence read depth and "
            "ClinGen dosage can give (sections 2, 3 and 5); &ge; 0.99 pathogenic, 0.90-0.98 likely pathogenic. "
            "Confirm by an orthogonal method (MLPA, qPCR, chromosomal microarray) before clinical use.</p>")
        dos = sm.get("chromosome_dosage", {})
        if cnv_aneu:
            R.h("<div class='box alert'><b>Chromosome dosage</b>: " + "<br>".join(
                esc(a) + (f" &rarr; <b>{esc(aneu_name(a))}</b>" if aneu_name(a) else "")
                + (f"; {esc(aneu_origin(a))}" if aneu_origin(a) else "") for a in cnv_aneu)
                + "<br><span class='small'>From exome read depth: confirm by karyotype or chromosomal microarray. A "
                  "partial change can be mosaicism or a large CNV.</span></div>")
        elif dos:
            lo, hi = min(dos.values()), max(dos.values())
            db = sm.get("dosage_bounds") or {}
            seen = ("this exome's depth is noisier than that of the exomes the bounds were set on, so the bounds were "
                    f"raised to {db.get('chromosome')} (chromosome) and {db.get('arm')} (arm) and only larger changes are "
                    "seen" if db.get("raised") else "a change in 20 % of the cells or more is found, README section 7")
            R.h(f"<p>Chromosome dosage: no gain or loss of a chromosome or a chromosome arm (median ratio per chromosome "
                f"{lo:.2f}-{hi:.2f}; {esc(seen)}); "
                f"sex chromosomes {esc(cnv_sex or '?')}.</p>")
        if cnv_sex and sex in ("male", "female") and cnv_sex in ("XX", "XY") and \
                (cnv_sex == "XY") != (sex == "male"):
            R.h(f"<div class='box warn'>Read depth gives {esc(cnv_sex)} but chrX heterozygosity gives {esc(sex)}: "
                "check for a sample swap or contamination.</div>")

        def cnv_row(x):
            _r, c, codes, notes, total, cls, fit, origin_c = x
            genes = c["gene_exons"]
            gtxt = ", ".join(f"<b>{esc(g)}</b> <span class='small'>{k}/{n}</span>" for g, k, n in genes[:12])
            if len(genes) > 12:
                gtxt += f" <span class='small'>+{len(genes) - 12} more</span>"
            dz = [g for g, _, _ in genes if K.gencc.get(g) or K.dosage.get(g, (None, None)) != (None, None)]
            know = "<br>".join(f"<b>{esc(g)}</b>: {disease_cell(g, K)}" for g in dz[:3])
            if len(dz) > 3:
                know += f"<br><span class='small'>+{len(dz) - 3} more genes with disease or dosage data</span>"
            kind = "t-red" if c["type"] == "DEL" else "t-blu"
            cell = (tag(f"{c['type']} copy number {c['copy_number']}", kind) + f"<br>{esc(cnv_loc(c))}<br>"
                    f"<span class='small'>{c['targets']} targets, ratio {c['mean_ratio']:.2f}, log10 BF "
                    f"{c['log10_bf']:.0f}</span>")
            if c["confidence"] != "high":
                cell += "<br>" + tag(c["confidence"], "t-amb")
            ev = " ".join(tag(f"{code} {p:+.2f}", "t-red" if p > 0 else "t-grn") for code, p, _ in codes)
            ev += "".join(f"<br><span class='small'>{code}: {esc(t)}</span>" for code, _, t in codes)
            ev += "".join(f"<br><span class='small'>{esc(n)}</span>" for n in notes)
            klass = tag(f"{cls} ({total:+.2f})", "t-red" if total >= 0.9 else ("t-grn" if total <= -0.9 else ""))
            par = (tag(origin_c, "t-red" if origin_c == "de novo" else "t-blu") if origin_c else
                   "<span class='small'>parents not given</span>")
            for w, (st, r) in (c.get("parents") or {}).items():
                par += f"<br><span class='small'>{w}: {st}" + (f" (ratio {r:.2f})" if r is not None else "") + "</span>"
            return [cell, gtxt or "<span class='small'>no coding exons</span>", know, "<br>".join(fit) or "",
                    par, klass + "<br>" + ev]
        hdr = ["CNV", "Genes (coding exons in the CNV / of the gene)", "Gene-disease, dosage", "Clinical fit",
               "Parents", "CNV points"]
        R.h(f"<h3>CNVs of clinical interest ({len(cnv_report)})</h3><p class='small'>High-confidence calls that are "
            "pathogenic/likely pathogenic by CNV points or fit the inheritance of a disease gene.</p>")
        R.table(hdr, [cnv_row(x) for x in cnv_report])
        other_high = [x for x in cnv_high if x not in cnv_report]
        R.h(f"<h3>Other high-confidence CNVs ({len(other_high)})</h3>")
        R.table(hdr, [cnv_row(x) for x in other_high[:40]])
        low_dz = [x for x in cnv_rows if x[1]["confidence"] != "high"
                  and any(K.gencc.get(g) for g, _, _ in x[1]["gene_exons"])]
        R.h(f"<h3>Low-confidence calls in disease genes ({len(low_dz)} of {len(cnv_rows) - len(cnv_high)} "
            "low-confidence calls)</h3><p class='small'>Segmental duplications, polymorphic regions seen in the panel, "
            "1-2 targets or weak evidence: often artefacts or common CNVs. Listed for review, not as findings.</p>")
        R.table(hdr, [cnv_row(x) for x in low_dz[:30]])
        for x in cnv_rows:
            _r, c, codes, notes, total, cls, fit, origin_c = x
            cat = ("cnv_" + cls.replace(" ", "_") if x in cnv_report else
                   ("cnv_high_confidence" if c["confidence"] == "high" else "cnv_low_confidence"))
            note = "; ".join([cnv_loc(c), f"{cls} ({total:+.2f}): " + ",".join(f"{k} {p:+.2f}" for k, p, _ in codes),
                              c["confidence"]] + [re.sub("<[^>]+>", "", f) for f in fit] + notes
                             + ([origin_c] if origin_c else []))
            R.rows.append((cat, None, (",".join(g for g, _, _ in c["gene_exons"][:20]),
                                         f"{c['type']} CN{c['copy_number']}", note,
                                         (c["chrom"], c["start"] + 1, c["end"]))))
    sv_done = sv_section(R, load_hla(args.sv), K)
    mei_done = mei_section(R, load_hla(args.mei), K)

    # ACMG SF
    R.h(f"<h2>5. Secondary findings: {ACMG_SF_VERSION} ({len(ACMG_SF)} genes)</h2><p class='small'>Medically "
        "actionable genes that the ACMG recommends reporting regardless of the indication for testing, if the patient "
        "has opted in. Gene-specific rules applied: biallelic only for MUTYH, ATP7B, BTD, GAA, RPE65, CYP27A1; ABCD1 "
        "hemizygous, homozygous or two heterozygous variants (not a single heterozygous variant in a female); HFE "
        "p.Cys282Tyr homozygotes only; TTN truncating variants only.</p>")
    if sf:
        R.table(["Variant", "Genotype", "ClinVar", "gnomAD frequency", "Category", "Status"],
                [[var_cell(v), gt_cell(v), auto_cell(v), freq_cell(v), esc(ACMG_SF_CATEGORY.get(g, "")),
                  tag(st, "t-red" if st == "reportable" else "t-amb") + "<br>" + esc(note)] for v, g, st, note in sf])
        for v, g, st, note in sf:
            R.rows.append(("acmg_sf_" + st.split()[0], v, with_origin(v, note)))
    else:
        R.h("<div class='box ok'>No reportable secondary findings: no ClinVar pathogenic/likely pathogenic variants "
            f"and no rare predicted loss-of-function variants in the {len(ACMG_SF)} {ACMG_SF_VERSION} genes.</div>")
    if gene_cov:
        low = sorted((g for g in ACMG_SF if g in gene_cov and gene_cov[g][0] and gene_cov[g][1] / gene_cov[g][0] < 0.95),
                     key=lambda g: gene_cov[g][1] / gene_cov[g][0])
        if low:
            R.h("<div class='box warn'><b>ACMG SF genes with &lt; 95% of coding bases at &ge; 20x</b> (a negative result is "
                "less reliable here): " + ", ".join(f"{esc(g)} {100 * gene_cov[g][1] / gene_cov[g][0]:.0f}%" for g in low)
                + "</div>")
    pms2_done = pms2_section(R, load_hla(args.pms2))

    # what may lie on the other copy of a gene with one pathogenic recessive allele
    other_copy = []  # (first allele, [(variant, phase, listed elsewhere?)], [coding bases, read >= 20 times] or None)
    elsewhere = {x.key() for x in [c[1] for c in cands] + [x[0] for x in leaning] + [d[1] for d in denovo] + plp}
    for v in [x[0] for x in review] + carrier + [x[0] for x in diag]:
        g = v.gene
        if v.zyg != "het" or v.chrom in ("X", "Y", "MT") or "AR" not in moi_of(g) or v.key() in R.two_hit \
                or second_allele(v, by_gene_plp[g])[0]:
            continue
        found = []
        for x in variants:
            if x is v or is_plp(x) or not may_hit_other_copy(x, g, args.max_af) or combined(v, x) or combined(x, v):
                continue
            trans, ph = second_allele(v, [x])
            if trans:
                found.append((x, "homozygous: on both copies" if x.zyg == "hom" else ph or "phase unknown",
                              x.key() in elsewhere))
        found.sort(key=lambda y: (bool(low_confidence(y[0])), not y[2], y[0].pos))
        other_copy.append((v, found, gene_cov[g][:2] if g in gene_cov and gene_cov[g][0] else None))
    R.other_copy = other_copy

    # carriers
    R.h("<h2>6. Carrier status for recessive conditions</h2><p class='small'>One pathogenic/likely pathogenic "
        "allele in a gene associated with autosomal recessive disease. Carriers are usually unaffected; the result "
        "matters for reproductive risk if a partner carries a pathogenic variant in the same gene.</p>")
    cgenes, agroups = load_carrier_genes(args.carrier_genes), ancestry_groups(ancestry)
    R.partner = {v.key(): partner_chance(cgenes.get(v.gene), agroups) for v in carrier}
    if cgenes and carrier:
        R.h("<p class='small'>Chance that a partner carries: share of people with a ClinVar pathogenic or likely pathogenic variant "
            "in the gene (gnomAD v4.1), for a partner of " + ("this person's own closest ancestry group" if len(agroups) == 1 else
            "the highest of the reference groups that this person's DNA resembles" if agroups else "any ancestry") + " and for the most affected group. "
            "Use the partner's own ancestry. Unknown variants are not counted, so the true chance is somewhat higher; a child's risk is "
            "that chance &times; 1/4.</p>")
    R.table(["Variant", "Genotype", "ClinVar", "gnomAD frequency", "Condition (GenCC)"] + (["Chance that a partner carries"] if cgenes else []),
            [[var_cell(v), gt_cell(v) + (f"<br>{tag(carrier_note[v.key()], 't-blu')}" if v.key() in carrier_note else ""),
              auto_cell(v), freq_cell(v), disease_cell(v.gene, K, phenotype=False)]
             + ([esc(R.partner[v.key()][0]) or "&mdash;"] if cgenes else [])
             for v in carrier])
    for v in carrier:
        R.rows.append(("carrier", v, with_origin(v, carrier_note.get(v.key(), ""))))
    other_copy_section(R, other_copy, var_cell, gt_cell, auto_cell, freq_cell, bool(gene_cov))
    smn_done = smn_section(R, load_hla(args.smn))
    hba_done = hba_section(R, load_hla(args.hba))
    paralog_done = paralog_section(R, load_hla(args.paralog))
    strc_done = strc_section(R, load_hla(args.strc))
    ncf1_done = ncf1_section(R, load_hla(args.ncf1))
    # genes with near-identical copies that this report has not assessed (named in the limitations)
    nd_genes = ([] if smn_done else ["SMN1/SMN2"]) + ([] if hba_done else ["HBA1/HBA2"]) \
        + [g for g in ("CYP21A2",) if g not in paralog_done] + ([] if pms2_done else ["PMS2 exons 11-15"]) \
        + [g for g in ("GBA1",) if g not in paralog_done] + ([] if strc_done else ["STRC"])         + ([] if ncf1_done else ["NCF1"])

    # PGx
    R.h("<h2>7. Pharmacogenomics</h2><p class='small'>Single-nucleotide star alleles of CPIC genes, read at fixed "
        "GRCh38 positions. "
        + (f"Absence of a variant is read as the reference (*1) allele only where the aligned reads cover the position "
           f"with &ge; {args.min_ref_depth} reads (MAPQ &ge; 20, base quality &ge; 20)" if depth_at else
           "Absence of a variant is read as the reference (*1) allele only where the position lies in a target with "
           "&ge; 90% of bases at 20x" if target_cov else
           "<b>No alignment or coverage data given: absence of a variant is assumed to be the reference allele, which "
           "is wrong where the position was not sequenced</b>")
        + ". Phases are unknown; two variants are assumed to be on different alleles. Phenotypes follow the CPIC "
        "allele-function and phenotype tables; dosing must follow the current CPIC/DPWG guideline.</p>")
    rows = []
    for (gene, dip, ph), (_g, alle) in zip(pgx_summary, pgx.items()):
        det = []
        for name, rs, func, n, v, cov in alle:
            s = "not assessable" if n is None else {0: "not carried", 1: "heterozygous", 2: "homozygous"}[n]
            det.append(f"{esc(name)} <span class='small'>{esc(rs)}, {esc(func)}</span>: {esc(s)} "
                       f"<span class='small'>({esc(cov)})</span>")
        kind = "t-grn" if re.match(r"^(Normal|normal|typical)", ph) else ("" if dip == "indeterminate" else "t-amb")
        rows.append([f"<b>{esc(gene)}</b>", "<br>".join(det), esc(dip), tag(ph, kind), esc(PGX_DRUGS.get(gene, ""))])
        R.rows.append(("pgx", None, (gene, dip, ph)))
    R.table(["Gene", "Alleles tested", "Genotype", "Predicted phenotype", "Affected drugs"], rows)
    na_pgx = NOT_ASSESSED_PGX.replace("MT-RNR1 (aminoglycosides; mitochondrial genome), ", "") if mito_sum         else NOT_ASSESSED_PGX
    if hla:
        na_pgx = na_pgx.replace("HLA-A/HLA-B alleles (abacavir, carbamazepine, allopurinol...), ", "")
    cyp2d6_done = cyp2d6_section(R, load_hla(args.cyp2d6))
    if cyp2d6_done:
        na_pgx = na_pgx.replace("CYP2D6 (gene conversions/duplications with CYP2D7; codeine, tramadol, tamoxifen, "
                                "ondansetron...), ", "CYP2D6 star alleles defined by small variants and CYP2D7 3' "
                                "conversions (*36), ")
    R.h(f"<p class='small'><b>Not assessed by this exome pipeline:</b> {esc(na_pgx)}"
        + (" (MT-RNR1: section 10)" if mito_sum else "") + ".</p>")
    hla_section(R, hla)
    pharmcat = load_pharmcat(args.pharmcat)
    if args.pharmcat:
        R.h(f"<h3>PharmCAT {esc(pharmcat['version'])}</h3><p class='small'>Diplotypes from PharmCAT's named-allele "
            "matcher (all defining positions of each star allele, including multi-variant haplotypes), with its "
            "CPIC/DPWG phenotypes; recommendations are in the PharmCAT report. <b>Missing positions</b> were not in the "
            "VCF (often off-target in an exome): an allele defined there cannot be excluded. Where PharmCAT and the "
            "table above disagree, the PharmCAT call uses more positions but assumes nothing about missing ones.</p>")
        rows = []
        for r in pharmcat["calls"]:
            ph = r.get("Phenotype", "")
            kind = "t-grn" if re.match(r"^(Normal|normal)", ph) else ("" if not ph or "no call" in r.get("Source Diplotype", "") else "t-amb")
            miss = r.get("Missing positions", "")
            rows.append([f"<b>{esc(r.get('Gene', ''))}</b>", esc(r.get("Source Diplotype", "")),
                         tag(ph, kind) if ph else "", esc(r.get("Activity Score", "")),
                         f"<span class='small'>{esc(miss)}</span>" if miss else "none"])
            R.rows.append(("pgx_pharmcat", None, (r.get("Gene", ""), r.get("Source Diplotype", ""), ph)))
        R.table(["Gene", "Diplotype (PharmCAT)", "Phenotype", "Activity score", "Missing positions"], rows)
    if clinvar_drug:
        shown = sorted([v for v in clinvar_drug if (v.stars or 0) >= 1], key=lambda v: (-(v.stars or 0), v.gene))
        R.h(f"<h3>ClinVar drug-response variants</h3><p class='small'>{len(shown)} with review status &ge; 1 star shown "
            f"(most reliable first); {len(clinvar_drug) - len(shown)} without assertion criteria are listed in the TSV only.</p>")
        R.table(["Variant", "Genotype", "ClinVar"], [[var_cell(v), call_cell(v, sex), clinvar_cell(v)] for v in shown])
        for v in clinvar_drug:
            R.rows.append(("clinvar_drug_response", v, ""))

    # risk alleles
    R.h("<h2>8. Risk alleles and other associations</h2>")
    rows = []
    e4 = e2 = None
    for gene, name, rs, n, v, cov, text in risk:
        if gene == "APOE":
            if "e4" in name:
                e4 = n
            else:
                e2 = n
            continue
        s = "not assessable" if n is None else {0: "not carried", 1: "heterozygous", 2: "homozygous"}[n]
        rows.append([f"<b>{esc(gene)}</b>", f"{esc(name)} <span class='small'>{esc(rs)}</span>",
                     tag(s, "t-amb" if n else ("t-grn" if n == 0 else "")) + f"<br><span class='small'>{esc(cov)}</span>",
                     esc(text)])
        if n:
            R.rows.append(("risk_allele", v, f"{gene} {name}: {s}"))
    if e4 is None or e2 is None:
        rows.append(["<b>APOE</b>", "rs429358 / rs7412", tag("not assessable"), ""])
    else:
        apoe = "/".join((["e4"] * e4 + ["e2"] * e2 + ["e3"] * 2)[:2])
        txt = ("APOE genotype is associated with late-onset Alzheimer disease risk (e4) and lipid levels. It is not "
               "predictive, is not a standard return-of-results finding, and should only be disclosed after genetic "
               "counselling and with the person's explicit consent.")
        rows.append(["<b>APOE</b>", "rs429358 / rs7412 <span class='small'>(e4 / e2 tags)</span>",
                     tag(apoe, "t-amb" if e4 else "t-grn"), esc(txt)])
        R.rows.append(("apoe", None, ("APOE", apoe, "")))
    R.table(["Gene", "Allele", "Genotype", "Meaning"], rows)
    if other_assoc:
        shown = sorted([v for v in other_assoc if (v.stars or 0) >= 1], key=lambda v: (-(v.stars or 0), v.gene))
        R.h(f"<h3>Other ClinVar risk factor / association / protective variants</h3><p class='small'>{len(shown)} with "
            f"review status &ge; 1 star shown; {len(other_assoc) - len(shown)} without assertion criteria (mostly common "
            "polymorphisms from early association studies) are listed in the TSV only.</p>")
        R.table(["Variant", "Genotype", "ClinVar", "gnomAD frequency"],
                [[var_cell(v), call_cell(v, sex), clinvar_cell(v), freq_cell(v)] for v in shown[:100]])
        for v in other_assoc:
            R.rows.append(("clinvar_association", v, ""))
    kir_section(R, kir)
    bloodgroup_section(R, bloodgroup)
    traits_section(R, traits)

    # ROH
    R.h("<h2>9. Runs of homozygosity and uniparental disomy</h2>")
    if roh:
        big = sorted([s for s in roh if s[3] >= 1_000_000], key=lambda s: -s[3])
        total = sum(s[3] for s in big)
        per_chrom = collections.Counter()
        for s in big:
            per_chrom[s[0]] += s[3]
        R.h(f"<p>{len(big)} segments &ge; 1 Mb, total <b>{total / 1e6:.1f} Mb</b> "
            f"(about {100 * total / 2.875e9:.1f}% of the autosomal genome; estimated from exome variant sites with "
            "bcftools roh).</p><p class='small'>Interpretation guide: a total above ~70-100 Mb suggests parental "
            "relatedness (first cousins: ~6%, 180 Mb), increasing the prior for recessive disease; a single very long "
            "run confined to one chromosome can indicate uniparental isodisomy. Exome-based estimates are approximate: in "
            f"the seven GIAB exomes, all children of unrelated parents, the totals were {GIAB_ROH_MB[0]}-"
            f"{GIAB_ROH_MB[1]} Mb, so from an exome only a total well above that suggests related parents.</p>")
        if big and big[0][3] > 20_000_000 and per_chrom.most_common(1)[0][1] > 0.8 * total and total > 25_000_000:
            R.h("<div class='box warn'>Homozygosity is concentrated on chromosome "
                f"{esc(per_chrom.most_common(1)[0][0])}: consider uniparental disomy if clinically relevant.</div>")
        R.table(["Chromosome", "Start", "End", "Length (Mb)", "Sites", "Quality"],
                [[esc(c), f"{s:,}", f"{e:,}", f"{ln / 1e6:.2f}", str(n), f"{q:.0f}" if q is not None else ""]
                 for c, s, e, ln, n, q in big[:40]])
        rhom = [v for v in variants if v.zyg == "hom" and in_roh(v) and (is_plp(v) or any(c[1] is v for c in cands))]
        if rhom:
            R.h("<p>Diagnostic or candidate homozygous variants inside a run of homozygosity: "
                + ", ".join(esc(f"{v.gene} {v.hgvs_p or v.hgvs_c}") for v in rhom) + "</p>")
    else:
        R.h("<p class='none'>Not computed (no bcftools roh output given).</p>")
    R.h("<h3>Uniparental disomy (trio)</h3>")
    if not both_parents:
        R.h("<p class='none'>Needs both parents' calls.</p>")
    else:
        R.h("<p class='small'>Common SNVs (gnomAD &ge; 1 %, QUAL &ge; 30, depth &ge; 20) where the proband lacks a "
            "parent's allele: homozygous for an allele that parent lacks, or (in targets the proband covers at "
            "&ge; 20x) without an allele the parent is homozygous for. Each chromosome is scanned for the run where "
            "such sites are most frequent, against the trio's genome-wide rate (mother "
            f"{upd_rates.get('mother', 0):.2%}, father {upd_rates.get('father', 0):.2%}); a run of &ge; 2 Mb with "
            f"&ge; {UPD_MIN_EXCL} such sites and log10 likelihood ratio &ge; {UPD_MIN_LOD:.0f} is reported. "
            "Isodisomy (two copies of one parental homologue) leaves the run homozygous; heterodisomy (both "
            "homologues of one parent) does not. In validation with simulated UPD in three GIAB trios, whole-chromosome "
            "iso- and heterodisomy and isodisomic segments of 8-30 Mb were all found; heterodisomic segments under ~30 Mb "
            "mostly were not. A deletion of one parent's copy looks like isodisomy: copy number tells them apart. "
            "Confirm by methylation or microsatellite analysis.</p>")
        if not upd_segs:
            R.h("<p class='none'>No uniparental disomy found.</p>")
        else:
            rows = []
            for d in upd_segs:
                notes = []
                if d["deletion"]:
                    notes.append("a high-confidence CNV deletion covers it: more likely a deletion of the "
                                 f"{d['missing']}'s copy than UPD")
                elif not args.cnv_calls:
                    notes.append("no copy-number data: a deletion of the " + d["missing"] + "'s copy would look "
                                 "the same")
                if d["roh_mb"]:
                    notes.append(f"{d['roh_mb']:.1f} Mb in runs of homozygosity")
                inside = [v for v in variants if v.zyg == "hom" and in_segments(v, [d]) and
                          (is_plp(v) or any(c[1] is v for c in cands))]
                if inside:
                    notes.append("homozygous diagnostic or candidate variants here (only the " + d["from"]
                                 + " carries them, low recurrence risk): " + ", ".join(
                                     f"{v.gene} {v.hgvs_p or v.hgvs_c}" for v in inside[:6]))
                rows.append([f"<b>{esc(d['chrom'])}</b>", f"{d['start']:,}-{d['end']:,} "
                             f"({(d['end'] - d['start']) / 1e6:.1f} Mb)", f"<b>{esc(d['from'])}</b>", esc(d["kind"]),
                             f"{d['excluded']} of {d['sites']} sites lack the {esc(d['missing'])}'s allele; "
                             f"log10 LR {d['lod']:.0f}"
                             + (f"; heterozygosity {d['het']:.0%} of the genome's" if d["het"] is not None else ""),
                             f"<b>{esc(d['disorder'])}</b>" if d["disorder"] else "no imprinting disorder known",
                             esc("; ".join(notes))])
                R.rows.append(("upd", None, ("",
                                             f"UPD({'mat' if d['from'] == 'mother' else 'pat'}) {d['kind']}",
                                             f"both copies from the {d['from']}, {d['excluded']}/{d['sites']} sites, "
                                             f"log10 LR {d['lod']:.0f}"
                                             + (f", {d['disorder']}" if d["disorder"] else "")
                                             + (", " + ", ".join(notes) if notes else ""),
                                             (d["chrom"], d["start"], d["end"]))))
            R.table(["Chromosome", "Region", "Both copies from", "Type", "Evidence", "Imprinting disorder", "Notes"],
                    rows)

    # ---------------------------------------------------------------- mitochondrial DNA
    R.h("<h2>10. Mitochondrial DNA</h2>")
    if not mito_rows and not mito_sum:
        R.h("<p class='none'>Not analysed: no mitochondrial calls given (wes_mito on the aligned reads). Exomes carry "
            "enough off-target mtDNA reads for homoplasmic variants in most samples.</p>")
    else:
        ms = mito_sum
        R.h("<p>" + (f"Reads on chrM: mean {ms.get('mean_depth', '?')}x, median {ms.get('median_depth', '?')}x; "
                     f"{100 * ms.get('fraction_ge_5x', 0):.0f}% of the 16,569 bp at &ge; 5x, "
                     f"{100 * ms.get('fraction_ge_20x', 0):.0f}% at &ge; 20x. "
                     f"Homoplasmic variants: {ms.get('homoplasmic', 0)}; heteroplasmic (&ge; "
                     f"{100 * ms.get('min_hl', 0.1):.0f}%, &ge; 20x): {ms.get('heteroplasmic', 0)}. "
                     f"Heteroplasmy below about {100 * ms.get('detection_limit_at_median', 0.25):.0f}% is not detectable "
                     "at the median depth." if ms else "") + "</p>")
        if ms.get("mixture"):
            R.h(f"<div class='box warn'><b>mtDNA quality:</b> {esc(ms['mixture'])}. Low heteroplasmy in this sample "
                "is unreliable (NUMT reads captured with the exome, or contamination); confirm any heteroplasmic "
                "finding in another tissue or by a dedicated mtDNA assay.</div>")

        def mt_rare(r):
            f = (fnum(r.get("gnomad_af_hom")) or 0) + (fnum(r.get("gnomad_af_het")) or 0)
            return f < 0.002

        plp_mt = [r for r in mito_rows if "athogenic" in r["clinvar"] and "onflicting" not in r["clinvar"]]
        trna = [r for r in mito_rows if r not in plp_mt and mt_rare(r)
                and re.search(r"(MitoTIP (likely )?pathogenic|PON-mt-tRNA (likely )?pathogenic)", r["trna_prediction"], re.I)]
        rare_other = [r for r in mito_rows if r not in plp_mt and r not in trna and mt_rare(r)
                      and not r.get("haplogroup_defining")]

        def mt_row(r):
            hl = float(r["heteroplasmy"])
            return [f"m.{esc(r['pos'])}{esc(r['ref'])}&gt;{esc(r['alt'])}<br><span class='small'>{esc(r['gene'])}</span>",
                    f"{esc(r['call'])} {100 * hl:.0f}%<br><span class='small'>{esc(r['alt_reads'])}/{esc(r['depth'])} "
                    f"reads (+{esc(r['alt_fwd'])}/-{esc(r['alt_rev'])})</span>",
                    esc(r["clinvar"].replace("_", " ") or "not in ClinVar")
                    + (f"<br><span class='small'>{esc(r['clinvar_condition'][:120])}</span>" if r["clinvar_condition"] else ""),
                    (f"homoplasmic {fmt_af(fnum(r['gnomad_af_hom']))}, heteroplasmic {fmt_af(fnum(r['gnomad_af_het']))}"
                     if r["gnomad_af_hom"] != "" else "absent")
                    + (f"<br><span class='small'>max heteroplasmy seen {esc(r['gnomad_max_hl'])}</span>"
                       if r["gnomad_max_hl"] else ""),
                    esc(r["trna_prediction"]) + ("<br>" + "".join(tag(x, "t-amb") for x in r["flags"].split("; ") if x)
                                                 if r["flags"] else "")]
        R.h("<h3>Pathogenic or likely pathogenic in ClinVar</h3><p class='small'>Clinical relevance depends on the "
            "heteroplasmy level in the affected tissue: blood levels of some variants (e.g. m.3243A&gt;G) fall with age, "
            "so a low level in blood does not exclude disease.</p>")
        R.table(["Variant", "Level", "ClinVar", "gnomAD (56,434 genomes)", "Predictions, flags"],
                [mt_row(r) for r in plp_mt])
        for r in plp_mt:
            R.rows.append(("mito_pathogenic", None, (r["gene"], f"m.{r['pos']}{r['ref']}>{r['alt']} "
                                                     f"{r['call']} {float(r['heteroplasmy']):.2f}", r["clinvar"])))
        R.h("<h3>Rare tRNA variants predicted pathogenic</h3>")
        R.table(["Variant", "Level", "ClinVar", "gnomAD (56,434 genomes)", "Predictions, flags"], [mt_row(r) for r in trna])
        for r in trna:
            R.rows.append(("mito_candidate", None, (r["gene"], f"m.{r['pos']}{r['ref']}>{r['alt']} "
                                                    f"{r['call']} {float(r['heteroplasmy']):.2f}", r["trna_prediction"])))
        if rare_other:
            R.h("<p class='small'>Other rare variants (gnomAD &lt; 0.2%, not haplogroup-defining): "
                + ", ".join(esc(f"m.{r['pos']}{r['ref']}>{r['alt']} ({r['gene']}, {float(r['heteroplasmy']):.0%})")
                            for r in rare_other[:20]) + ("" if len(rare_other) <= 20 else " ...") + "</p>")
        R.h("<h3>MT-RNR1 and aminoglycosides (CPIC)</h3>")
        mt_pgx = []
        for pos, (ref, alt) in ((1555, ("A", "G")), (1494, ("C", "T")), (1095, ("T", "C"))):
            hit = next((r for r in mito_rows if r["pos"] == str(pos) and r["ref"] == ref and r["alt"] == alt), None)
            d = (ms.get("pgx_depth") or {}).get(str(pos))
            if hit:
                st = tag(f"carried, {float(hit['heteroplasmy']):.0%}", "t-red") + " increased risk of aminoglycoside-"                      "induced hearing loss: avoid aminoglycosides unless the infection is severe and no alternative exists"
            elif d is not None and d >= 5:
                st = f"not carried ({d} reads)"
            else:
                st = tag(f"not assessable ({d or 0} reads)", "t-amb")
            mt_pgx.append([f"m.{pos}{ref}&gt;{alt}", st])
            if hit:
                R.rows.append(("pgx", None, ("MT-RNR1", f"m.{pos}{ref}>{alt} {hit['call']}",
                                             "aminoglycoside-induced hearing loss risk (CPIC)")))
        R.table(["Variant", "Status"], mt_pgx)
        mh = ms.get("haplogroup") or {}
        if mh.get("status") == "ok":
            R.h("<h3>Haplogroup</h3>")
            alts = ", ".join(f"{esc(x['haplogroup'])} ({x['quality']:.2f})" for x in mh.get("alternatives", []))
            R.h(f"<p><b>{esc(mh['haplogroup'])}</b>: HaploGrep3 quality {mh.get('quality', 0):.2f}, "
                f"{esc(mh.get('confidence', ''))} confidence; {mh.get('covered_positions', 0):,} of 16,569 positions "
                "covered (&ge; 5 reads)." + (f" Next best: {alts}." if alts else "")
                + (f" <b>{esc(mh['note'])}.</b>" if mh.get("note") else "") + "</p>")
            nf, extra = mh.get("expected_not_found", []), mh.get("extra_variants", [])
            R.h("<p class='small'>Expected variants of the haplogroup not found: "
                + (esc(", ".join(nf)) if nf else "none")
                + ". Variants beyond the haplogroup (private variants; hotspots are common sequencing or alignment "
                "artefacts): " + (esc(", ".join(extra)) if extra else "none") + ". The variants that define the "
                "haplogroup are lineage markers shared by everyone of the haplogroup, not disease candidates; a "
                "pathogenic mtDNA variant is usually private (the tables above).</p>")
        elif mh:
            R.h(f"<p class='small'>Haplogroup: {esc(mh.get('status', ''))}.</p>")
        nhap = sum(1 for r in mito_rows if r.get("haplogroup_defining"))
        R.h(f"<p class='small'>{nhap} of the variants define haplogroups (PhyloTree 17), as expected for any person. "
            "Not assessed: large mtDNA deletions, nuclear genes of mitochondrial disease are in the sections above.</p>")

    # ---------------------------------------------------------------- disease context of the reported genes
    R.h("<h2>11. Disease context of the reported genes</h2>")
    ctx_cats = ("diagnostic", "pathogenic_review", "clinvar_leans_pathogenic", "candidate", "candidate_inheritance_not_met", "de_novo",
                "de_novo_possible", "carrier")
    ctx_genes = collections.OrderedDict()
    for cat, v, _n in R.rows:
        if v is not None and (cat in ctx_cats or cat.startswith("acmg_sf_")) and v.gene:
            ctx_genes.setdefault(v.gene, collections.OrderedDict())[v.key()] = v
    if not CURATED:
        R.h("<p class='none'>No curated gene-disease table given (ClinGen gene-disease validity, Gene2Phenotype, "
            "Orphanet; data/build_gene_disease.py): the gene cells above show GenCC only.</p>")
    elif not ctx_genes:
        R.h("<p class='none'>No reported genes.</p>")
    else:
        R.h("<p class='small'>Every disease that ClinGen, Gene2Phenotype (G2P) or Orphanet links to a gene with a finding, "
            "with the curators' validity, inheritance and disease mechanism, and how this patient's genotype fits each "
            "disease's inheritance (zygosity, sex, second allele and its phase). The ClinVar condition of a variant and "
            "these gene-level diseases are different statements: a variant is pathogenic for the condition its "
            "submitters name, which may be only one of the gene's diseases. Patient phenotype: the patient's HPO terms "
            "annotated to the disease (directly or through a more specific term). Established: ClinGen/G2P moderate or "
            "stronger, Orphanet assessed disease-causing.</p>")
        fit_tag = {"fits": "t-red", "carrier": "t-blu", "unknown": "t-amb"}
        for g, vd in ctx_genes.items():
            vs = list(vd.values())
            note2 = ""
            if len([v for v in vs if v.zyg == "het"]) >= 2:
                note2 = second_allele(vs[0], vs)[1]
            rows_g = curated_rows_sorted(g)
            est = [r for r in rows_g if curated_valid(r)]
            mech = curated_mechanisms(g) - {"undetermined"}
            mois = {m for r in est for m in r["mois"] if not (r["source"] == "Orphanet" and len(r["mois"]) > 1)}
            head = (f"<h3>{esc(g)}</h3><p class='small'>"
                    + "; ".join(esc(f"{v.hgvs_p or v.hgvs_c} ({v.zyg})") for v in vs)
                    + (f" &middot; disease mechanism: {esc(', '.join(MECH_NAME.get(m, m) for m in sorted(mech)))}"
                       if mech else "")
                    + (" &middot; " + tag("loss of function is not a curated mechanism: PVS1 not applied", "t-amb")
                       if lof_not_mechanism(g) and any(is_lof(v, g) for v in vs) else "")
                    + (" &middot; " + tag("curators disagree on inheritance: " + ", ".join(sorted(mois)), "t-amb")
                       if len({"AR"} & mois) and len({"AD", "XLD", "SD"} & mois) else "")
                    + "</p>")
            R.h(head)
            if not rows_g:
                R.h("<p class='none'>No ClinGen, G2P or Orphanet association.</p>")
                continue
            shown, rows = rows_g[:10], []
            for r in shown:
                fit, txt = genotype_fit(r["mois"], vs, sex, note2)
                terms, how = disease_phenotype(r, pheno) if hpo_terms else ([], "")
                did = r["disease_id"]
                url = (f"https://monarchinitiative.org/{did}" if did.startswith("MONDO:") else
                       f"https://www.orpha.net/en/disease/detail/{did[6:]}" if did.startswith("ORPHA:") else "")
                src_url = (r["ref"] if r["ref"].startswith("http") else
                           f"https://www.ebi.ac.uk/gene2phenotype/lgd/{r['ref']}" if r["ref"].startswith("G2P") else url)
                rows.append([
                    f"<b>{esc(r['disease'])}</b><br><span class='small'>"
                    + (f"<a href='{esc(url)}'>{esc(did)}</a>" if url else esc(did))
                    + (f"; onset {esc(r['onset'])}" if r.get("onset") else "") + "</span>",
                    (f"<a href='{esc(src_url)}'>{esc(r['source'])}</a>" if src_url else esc(r["source"]))
                    + f"<br>{tag(r['validity'] or 'n/a', 't-grn' if curated_valid(r) else 't-amb')}",
                    esc(", ".join(MOI_NAME.get(m, m) for m in r["mois"]) or "not given"),
                    esc(MECH_NAME.get(r["mechanism"], r["mechanism"]) or "")
                    + (f"<br><span class='small'>{esc(r['role'])}</span>" if r.get("role") else ""),
                    tag(fit, fit_tag[fit]) + f"<br><span class='small'>{esc(txt)}</span>",
                    (", ".join(esc(f"{t} {pheno.names.get(t, '')}".strip()) for t in terms)
                     + f"<br><span class='small'>{esc(how)}</span>") if terms else
                    ("<span class='small'>none of the patient's terms</span>" if hpo_terms else
                     "<span class='small'>no HPO terms given</span>")])
            R.table(["Disease", "Source, validity", "Inheritance", "Mechanism / role", "Genotype fit",
                     "Patient phenotype"], rows)
            if len(rows_g) > len(shown):
                R.h(f"<p class='small'>{len(rows_g) - len(shown)} further associations "
                    f"({sum(not curated_valid(r) for r in rows_g[len(shown):])} not established) are in the source "
                    "table.</p>")

    # coverage
    R.h("<h2>12. Coverage of clinically relevant genes</h2>")
    if gene_cov:
        rel = set(ACMG_SF) | set(pgx) | set(g for g in hpo_match) | {v.gene for v, _ in diag}
        rows = []
        for g in sorted(rel):
            if g in gene_cov and gene_cov[g][0]:
                tot, b20, b10 = gene_cov[g]
                if b20 / tot < 0.95 or g in hpo_match:
                    rows.append([esc(g), f"{tot:,}", f"{100 * b10 / tot:.1f}%", f"{100 * b20 / tot:.1f}%",
                                 esc(ACMG_SF_CATEGORY.get(g, "pharmacogene" if g in pgx else ("phenotype gene" if g in hpo_match else "")))])
        allg = [(g, x) for g, x in gene_cov.items() if x[0]]
        well = sum(1 for g, x in allg if x[1] / x[0] >= 0.95)
        R.h(f"<p>{well:,} of {len(allg):,} protein-coding genes have &ge; 95% of their coding bases at &ge; 20x. "
            "Clinically relevant genes (ACMG SF, pharmacogenes, phenotype genes, genes with findings) below 95%:</p>")
        R.table(["Gene", "Coding bases", ">= 10x", ">= 20x", "Group"], rows)
    else:
        R.h("<p class='none'>Per-gene coverage not given (VCF-only mode, or no coding-region BED). A negative result "
            "cannot be distinguished from missing coverage.</p>")

    groups = {}
    for why, gs in (("ACMG secondary findings", ACMG_SF), ("single recessive allele", [x[0].gene for x in other_copy]),
                    ("finding", [x[0].gene for x in diag + review]), ("phenotype", hpo_match),
                    ("panel", [g for k in panel_keys for g, (r, _m) in panels[k]["genes"].items() if r in ("green", "amber")])):
        for g in gs:
            groups[g] = f"{groups[g]}, {why}" if g in groups and why not in groups[g] else groups.get(g, why)
    if grch38:
        seen_uncalled_section(R, args.clinvar_sites, args.bam, bprefix,
                              [(v.chrom, v.pos, v.ref, v.alt) for v in variants] + mosaic_alleles(args.mosaic_tsv), moi_of,
                              args.reference, prefix)
    unread_section(R, groups, args.clinvar_sites, args.bam if grch38 else None, bprefix)

    # methods & limits
    R.h("<h2>13. Methods, data sources and limitations</h2><ul>")
    R.h("<li>Variant annotation: SnpEff (consequence, HGVS), ClinVar (clinical significance and review status), "
        "gnomAD (population allele frequency) as provided to the workflow.</li>")
    if kn_rows:
        R.h("<li>Knowledge files of this report and their dates, from the reference release's list (the day the file was "
            "fetched or made; for ClinVar, ClinVar's own date):<table class='small'><tr><th>File</th><th>Date</th>"
            "<th>Source</th></tr>" + "".join(
                f"<tr><td>{esc(n)}{' <b>(another file was used)</b>' if same is False else ''}</td><td>{d or 'not known'}"
                f"</td><td>{esc(src)}</td></tr>" for n, d, src, same in kn_rows) + "</table></li>")
    else:
        R.h("<li>The dates of ClinVar and the other knowledge files are not known: the reference release's MANIFEST.tsv "
            "was not given.</li>")
    R.h("<li>Frequency rules use the higher of the overall gnomAD allele frequency and the highest filtering allele "
        "frequency (FAF95) of a genetic ancestry group, where the frequency file provides it (gnomAD v4.1 joint "
        "exome + genome extract): BA1 above 5%, BS1 above the rare-variant cut-off, PM2_supporting below 0.01% "
        "(dominant) or 0.1% (recessive). Frequencies from gnomAD sites that failed gnomAD's own filters or whose exome "
        "and genome frequencies disagree are flagged. A variant absent from gnomAD is not proof of rarity where gnomAD "
        "coverage is low.</li>")
    R.h(f"<li>Gene-disease validity and inheritance: GenCC ({'loaded, ' + str(len(gencc)) + ' genes' if gencc else 'not provided'}"
        f"{'; disputed, refuted and no-known-relationship assertions are shown next to the gene' if K.disputed else ''}); "
        f"gene constraint: gnomAD LOEUF ({'loaded, ' + str(len(constraint)) + ' genes' if constraint else 'not provided'}); "
        f"dosage sensitivity: ClinGen ({'loaded, ' + str(len(dosage)) + ' genes' if dosage else 'not provided'}); "
        f"phenotype: HPO phenotype_to_genes ({'loaded' if args.hpo_genes else 'not provided'}) and disease annotations "
        f"({'loaded, ' + str(len(hpoa)) + ' diseases' if hpoa else 'not provided'}).</li>")
    if MANE:
        R.h(f"<li>Transcripts: variants are named and classified on the MANE Select transcript of the gene (MANE Plus "
            f"Clinical where Select is not hit, or where the variant does little on Select and more on Plus Clinical, for "
            f"example in an exon only Plus Clinical has; such a variant is flagged; {len(MANE):,} MANE transcripts, release "
            f"{esc(mane_release(args.mane))}); the RefSeq NM_/NP_ name is the MANE pair, "
            "identical in sequence, so c./p. numbering is the same. Genomic names are on the RefSeq chromosome, indels "
            "3'-shifted (HGVS). Variants that truncate only a non-MANE isoform are flagged and do not get PVS1.</li>")
    else:
        R.h("<li>Transcripts: no MANE table given; the principal transcript is approximated as the longest protein "
            "among those hit, and only Ensembl names are shown.</li>")
    if CURATED:
        R.h(f"<li>Curated gene-disease associations ({len(CURATED):,} genes; "
            + esc("; ".join(f"{k}" for k in gd_sources)) + "): ClinGen gene-disease validity, Gene2Phenotype (G2P) and "
            "Orphanet. Their inheritance (moderate or stronger; Orphanet only where one mode is given for the disease) "
            "adds to GenCC's, and loss of function is not taken as a mechanism (no PVS1) where the curated diseases "
            "name only gain-of-function or dominant-negative mechanisms and ClinGen does not score haploinsufficiency "
            "3. Section 11 lists each disease of a reported gene with the patient's genotype fit.</li>")
    if VCEP:
        R.h(f"<li>ClinGen expert-panel (VCEP) specifications for {len(VCEP)} genes ({esc(vcep_src)}): the panel's "
            "allele-frequency cut-offs replace the default BA1/BS1/PM2 rules (taken from the panel's text by "
            "data/build_vcep.py; several specifications of a gene are combined conservatively), codes the panel does "
            "not use for the gene are removed (e.g. PVS1 for gain-of-function genes, PP2, PM1 outside defined "
            "domains), and codes stronger than the panel allows are reduced. Panel rules that need data a VCF lacks "
            "(functional domains, case counts, segregation) are not applied; the automated class says which rules "
            "changed it.</li>")
    if args.mave:
        R.h(f"<li>Functional assays: MaveDB score sets with ACMG score calibrations ({esc(MAVE_SRC[0])}); a variant "
            "matched by its genomic name or its MANE RefSeq protein change gets PS3 or BS3 at the calibrated strength "
            "when all clinically calibrated assays agree; calibrations MaveDB marks research-use-only (e.g. ExCALIBR) "
            f"are shown and not scored. {len(MAVE)} variants of this sample have assay data.</li>")
    if EREPO:
        R.h(f"<li>ClinGen Evidence Repository: {sum(len(x) for x in EREPO.values()):,} expert-panel classifications "
            "matched by genomic HGVS name and shown with their met criteria next to ClinVar.</li>")
    R.h("<li>Loss of function counts as a disease mechanism (PVS1, and a LoF candidate in a dominant gene) for recessive "
        "or X-linked genes, ClinGen haploinsufficiency score 3 or 2, or LOEUF &lt; 0.6 unless ClinGen scores "
        "haploinsufficiency as unlikely (Abou Tayoun et al. 2018; Riggs et al. 2020)."
        + (" PVS1 has its full strength only where the gene's link to a disease is established (Strong or Definitive in GenCC, "
           "ClinGen or Gene2Phenotype, haploinsufficiency score 3, ACMG SF or a ClinGen expert panel). It is "
           f"{PVS1_INTERMEDIATE} levels lower where the link is moderate, or where the gene has an OMIM disease that nobody has "
           "classified, and it is not given for other genes." if EVIDENCE else "") + "</li>")
    if cvp:
        R.h(f"<li>Protein-level ClinVar evidence ({len(cvp):,} residues with pathogenic or benign missense variants, "
            "&ge; 1 star): PS1 when the same amino-acid change by a different nucleotide change is pathogenic and "
            "SpliceAI is below 0.2; PM5 when another missense change at the residue is pathogenic (Strong when at least two "
            "are). Residues are compared only where the reference amino acid agrees between SnpEff's and ClinVar's "
            "transcripts. The numbers of pathogenic and benign missense variants within 5 residues are shown.</li>")
    if args.bam:
        R.h("<li>Two heterozygous variants in a recessive gene are phased from the reads where a read or read pair "
            "covers both (within 1 kb; MAPQ &ge; 20; &ge; 4 informative reads, &ge; 90% agreeing). Variants in cis "
            "are one allele: the patient is then a carrier, not affected. Otherwise the phase stays unknown and parental "
            "testing decides.</li>")
    if hpo_terms and pheno.disease_terms:
        R.h("<li>Disease-level phenotype match: for each gene, the linked HPO-annotated disease that explains the largest "
            "share of the patient's terms, each weighted by its information content (-ln of the fraction of diseases "
            "annotated with the term or a descendant). A match of &ge; 50% adds one rank point to a candidate.</li>")
    if args.artefacts:
        n_sites = sum(len(x) for x in artefacts.noisy.values())
        R.h(f"<li>Recurrent-artefact list: {len(artefacts)} alleles called in many of the laboratory's own samples but "
            f"rare or absent in gnomAD (systematic errors of the assay); {n_artefact} calls of this sample match it and "
            "are marked low confidence, not removed."
            + (f" Also {n_sites} noisy sites, where many samples carry different low-quality calls (unstable "
               f"homopolymers and repeats); {n_noisy} rare calls of this sample lie in one and are marked the same way."
               if n_sites else "") + "</li>")
    else:
        R.h("<li>No recurrent-artefact list was provided: recurrent false calls of the assay (e.g. in GC-rich targets) "
            "are not recognised.</li>")
    R.h("<li>Rules: ACMG SF v3.3 gene list and reporting rules (Genet Med 2025;27:101454); automated ACMG/AMP 2015 "
        "classification (Richards et al. 2015) with the ClinGen SVI modifications, combined by points (Tavtigian et "
        "al. 2018, 2020): PVS1 by the Abou Tayoun et al. 2018 decision tree as far as SnpEff supports it, on the principal "
        "transcript (longest protein among those hit; NMD when the stop is before the penultimate exon or SnpEff "
        "predicts it): nonsense/frameshift with NMD, canonical splice sites outside UTR introns and exon loss Very "
        "strong; NMD-escaping truncation Strong if it removes &gt; 10 % of the protein or a truncation further along is known to be pathogenic, else Moderate, none if one that removes more is known to be benign; start loss "
        "Moderate, none if another change of the start codon is known to be benign; for a canonical splice site the effect of skipping the neighbouring exon of the MANE Select transcript "
        "is predicted and shown, not scored; cryptic splice sites are not modelled); PM2_Supporting (gnomAD &lt; 0.01 % for "
        "dominant-only genes, &lt; 0.1 % otherwise); BA1 &gt; 5 % (ClinGen exception list excepted), BS1 above the "
        "rare-variant cut-off (0.1 % for dominant-only genes); BS2_Supporting for &ge; 2 gnomAD homozygotes in a "
        "recessive-only autosomal gene; PS1, PM5 (Moderate; Strong when at least two other changes of the residue are "
        "pathogenic, then without PM1; Moderate beside PS1) and PM1 (Moderate; &ge; 3 pathogenic and no benign ClinVar missense "
        "variants at other residues within 5 residues; with PP3 at most 4 points) from the ClinVar residue table; PM4 "
        "for in-frame changes and stop loss outside repeats (with the AlphaMissense residue table: an in-frame change only "
        "where the affected residues and two on each side have a mean score &ge; 0.4), BP3 inside repeats; PP2 (missense in a gene with "
        "&ge; 3 pathogenic ClinVar missense variants that make up &ge; 40 % of its classified ones; without the ClinVar "
        "residue table missense Z &gt; 3.09); BP1 is shown, not scored (missense in a gene where loss of function causes the "
        "disease and &le; 10 % of at least 10 classified ClinVar missense variants are pathogenic); PP3/BP4 "
        "and BP7 (synonymous, SpliceAI &le; 0.1) from the calibrated predictors; PM3 (ClinGen SVI points; in trans, "
        "phase unknown or homozygous with a ClinVar pathogenic variant), PS2/PM6 and PP4 only when phenotype terms "
        "match the gene; CPIC allele-function and "
        "phenotype assignments for single-nucleotide alleles.</li>")
    n_am = sum(1 for v in variants if v.am is not None)
    n_sai = sum(1 for v in variants if v.sai is not None)
    n_rv = sum(1 for v in variants if getattr(v, "revel", None) is not None)
    n_cadd = sum(1 for v in variants if getattr(v, "cadd", None) is not None)
    R.h("<li>In-silico predictors (one calibrated tool per variant and mechanism, ClinGen SVI): missense PP3/BP4 from "
        "REVEL at the calibration of Pejaver et al. 2022 (PP3 Supporting &ge; 0.644, Moderate &ge; 0.773, Strong "
        "&ge; 0.932; BP4 Supporting &le; 0.290, Moderate &le; 0.183, Strong &le; 0.016); where REVEL has no score, "
        "AlphaMissense (Cheng et al. 2023; Bergquist et al. 2025: PP3 Supporting &ge; 0.792, Moderate &ge; 0.906, "
        "Strong &ge; 0.990; BP4 Supporting &le; 0.169, Moderate &le; 0.099); where neither has one, CADD v1.7 for "
        "missense SNVs (Pejaver et al. 2022: PP3 Supporting &ge; 25.3, Moderate &ge; 28.1; BP4 Supporting &le; 22.7, "
        "Moderate &le; 17.3, Strong &le; 0.15). CADD is shown for all variants but scored only for missense SNVs. "
        "Splicing PP3 (max delta &ge; 0.2) and BP4 (&le; 0.1) at Supporting strength from SpliceAI outside the "
        "canonical &plusmn;1,2 positions (Walker et al. 2023). The two PP3s are not summed, PP3 is not combined with "
        "PVS1, and missense BP4 needs SpliceAI &le; 0.1. "
        f"Scores present for this sample: REVEL {n_rv}, AlphaMissense {n_am}, CADD {n_cadd}, SpliceAI {n_sai} variants"
        + ("" if n_am and n_sai else " (a missing predictor gives no PP3/BP4)") + ".</li>")
    if trio:
        R.h("<li>Trio: parental genotypes from the parents' calls (multi-allelic and complex records split and trimmed "
            "to match the proband's normalised alleles)" + (" and, where a parent has no call, from the parent's reads "
                                                             "(MAPQ &ge; 20, duplicates excluded)"
                                                             if trio.bam["mother"] or trio.bam["father"] else "")
            + ". Compound heterozygotes are phased by parental origin first, then from the reads. A dominant finding "
            "inherited from a parent reported unaffected is kept but marked (reduced penetrance or not causal); such "
            "a candidate does not count as fitting the inheritance. De novo evidence follows the ClinGen SVI "
            "recommendation (confirmed de novo, phenotype consistent with the gene: PS2_Moderate; assumed: "
            "PM6_Supporting) and is withheld when the parentage check fails."
            + (" Uniparental disomy (section 9): for each chromosome and parent, the maximum-scoring run (log10 "
               "likelihood ratio, exclusion rate 30 % for isodisomy or 10 % for heterodisomy against the trio's "
               "genome-wide Mendelian-error rate) of common SNVs where the proband lacks that parent's allele; errors "
               "within 100 kb of each other count once. Parent of origin of a chromosome gain: the proband's read "
               "fraction of the mother's allele where one parent is homozygous ALT and the other lacks it (0.5 two "
               "copies, ~0.67 extra maternal, ~0.33 extra paternal copy); of the X chromosomes: whether the proband "
               "carries alleles only the mother or only the father has." if both_parents else "") + "</li>")
    if args.cnv_calls and not cnv_status:
        R.h("<li>Copy-number variants (section 4): wes_cnv read-depth calls (GC- and length-corrected target depth "
            "against a same-kit panel, one principal component of the panel removed, Student-t hidden Markov model). "
            f"ClinGen dosage regions: {'loaded, ' + str(len(cnv_regions)) + ' regions' if cnv_regions else 'not provided'}."
            " CNVs of one or two exons (none of 24 GIAB deletions found at 100x), balanced rearrangements, CNVs in segmental "
            "duplications and the breakpoints of any CNV are beyond exome read depth.</li>")
    R.h("<li><b>Not detected by this pipeline:</b> "
        + ("single- and two-exon copy-number changes (CNVs of several exons: section 4), "
           if args.cnv_calls and not cnv_status else "copy-number variants and exon deletions/duplications, ")
        + ("most structural variants (section 4 finds about 1 in 7 of those with a breakpoint near the exons), "
           if sv_done else "structural variants, ")
        + ("most mobile-element insertions (section 4 finds about 2 in 5 of those near the exons), "
           if mei_done else "mobile-element insertions (Alu, LINE-1, SVA), ") + "repeat expansions (e.g. FMR1, HTT, C9orf72), mitochondrial DNA variants, deep intronic and most "
        "regulatory variants, low-level mosaicism, methylation/imprinting defects, variants in segmental duplications "
        "and pseudogene regions (" + "; ".join(
            x for x in (
                "e.g. " + ", ".join(nd_genes) if nd_genes else "",
                " and ".join(x for x, d in (("SMN1 copy number", smn_done), ("alpha-globin genes", hba_done),
                                            ("STRC copy number", strc_done),
                                            ("NCF1 c.75_76delGT", ncf1_done),
                                            ("the pseudogene-derived alleles of " + " and ".join(sorted(paralog_done)),
                                             paralog_done)) if d) + ": section 6"
                if smn_done or hba_done or paralog_done or strc_done or ncf1_done else "",
                "PMS2 exons 11-15, read together with PMS2CL: section 5" if pms2_done else "") if x)
        + "), and genes or exons with low coverage. A negative report does not exclude a genetic diagnosis.</li>")
    R.h("<li>The automated ACMG/AMP class uses only the evidence a VCF and the knowledge files support. Functional "
        "studies (PS3/BS3)" + (" other than calibrated MaveDB assays" if args.mave else "") + ", case counts (PS4), segregation (PP1/BS4), an alternative cause (BP5)"
        + (", the parts of ClinGen VCEP rules that need such data" if VCEP else ", gene-specific ClinGen VCEP rules")
        + " and the literature are not used, so a variant can move by several points on manual "
        "review; a likely pathogenic or pathogenic class needs that review before it is reported.</li>")
    if args.literature_variants:
        R.h("<li>Literature: articles that mention a variant (by its rsID or its HGVS name and gene) or a gene, found by "
            "PubTator3's text mining of PubMed abstracts and open-access full texts (NCBI). An article is context for the "
            "analyst, not evidence of pathogenicity: in ClinVar, 58 % of pathogenic and 12 % of benign variants "
            "(2 stars or more) have one; catalogues that list more than 500 variants are not counted. PubTator3 "
            "finds 29 % of the articles ClinVar cites for pathogenic variants (README section 7). The gene's "
            "literature diseases come from automatically extracted gene-disease relations, not curation.</li>")
    R.h("<li>ClinVar classifications change: findings should be re-evaluated against the current ClinVar release "
        "before reporting, and the data periodically reanalysed.</li>")
    if args.previous_tsv:
        R.h("<li>The comparison with a previous report sees only what that report listed: a variant that was "
            "called but not listed before shows as new without its earlier state.</li>")
    R.h("</ul>")
    prov, fingerprint = provenance(args)
    R.h("<h3>Input provenance</h3><p class='small'>SHA-256 of every input file (reads and reference: size only). "
        "The fingerprint hashes this script and all inputs: two reports with the same fingerprint were made from the "
        f"same data by the same rules. Fingerprint <code>{fingerprint}</code>.</p>")
    R.table(["Input", "File", "Size", "SHA-256"],
            [[esc(k), esc(name), f"{size:,}", f"<code>{esc(h[:16])}</code>" if h else "not hashed"]
             for k, name, size, h in prov])
    R.meta = {"wes_clinical_report": VERSION, "date": today, "sample": sample, "fingerprint": fingerprint, "sex": sex}
    R.meta.update(knowledge_releases(args, args.vcf))
    if kn_date:
        R.meta["clinvar"] = kn_date
    if ancestry_groups(ancestry):
        R.meta["ancestry_groups"] = ",".join(ancestry_groups(ancestry))  # read by wes_couple
    if args.previous_tsv:
        prev_meta, prev_rows = load_previous(args.previous_tsv)
        changes, check = reanalysis(prev_meta, prev_rows, [dict(zip(TSV_COLS, rec)) for rec in tsv_records(R, sample)],
                                    variants, R.meta)
        bullet, section = reanalysis_html(changes, check, prev_meta, R.meta, args.previous_name)
        R.parts.insert(mark_section, section)
        R.parts.insert(mark_summary, bullet)
        R.change_rows = change_records(changes, sample)
        R.reanalysis = (changes, check, prev_meta)
    # ---------------------------------------------------------------- combined gene ranking
    feats = {}

    def rank_add(v, g, fits):
        if not g:
            return
        a = R.acmg.get(id(v))
        post = max(points_post(a[1]) if a else RANK_PRIOR, clinvar_post(v))
        moi = moi_of(g)
        f = feats.setdefault(g, {"entries": {}, "recessive_only": "AR" in moi and not ({"AD", "XL"} & moi),
                                 "phenotype": None, "variants": {}})
        old = f["entries"].get(v.key())
        f["entries"][v.key()] = (max(post, old[0]) if old else post, fits or bool(old and old[1]), v.zyg,
                                 bool(low_confidence(v)))
        f["variants"][v.key()] = v
    for v, _w in diag:
        rank_add(v, v.gene, True)
    for v, _w in review:
        rank_add(v, v.gene, False)
    for v in carrier:
        rank_add(v, v.gene, False)
    for _s, v, g, consistent, *_r in cands:
        rank_add(v, g, consistent)
    for _r, v, g, o, *_x in denovo:
        m_ = moi_of(g)
        rank_add(v, g, not m_ or bool({"AD", "XL"} & m_))
    for v, g, st, _n in sf:
        if st == "reportable":
            rank_add(v, g, True)
    for g, f in feats.items():
        f["entries"] = list(f["entries"].values())
        if hpo_terms:
            b = pheno.best_diseases(g, 1)
            f["phenotype"] = b[0][0] if b else 0.0
            f["disease"] = hpoa.get(b[0][1], {}).get("name", b[0][1]) if b and b[0][0] > 0 else ""
    R.rank_features = feats
    R.ranked = rank_genes(feats)
    EXPR.clear()
    EXPR.update(load_expression(args.expression, set(feats)))
    R.expr_organs = load_hpo_organs(args.hpo_organs, hpo_terms)
    for g, f in feats.items():
        x = gene_expression(g, R.expr_organs)
        f["expression_low"] = bool(x and x[0] is not None and x[0] < EXPR_LOW)
    rh = ["<h2>Most likely diagnoses: candidate genes ranked</h2><p class='small'>Every gene with a diagnostic, "
          "review, candidate, de novo, carrier or secondary-finding variant, ranked by its variant evidence and"
          + (" the patient's phenotype" if hpo_terms else " (no HPO terms given) its variant evidence only")
          + ". Variant probability: the probability of pathogenicity from the variant's ACMG points (Bayesian "
          "framework of the point system, prior 0.1) or its ClinVar class, the best variant of the gene (two variants "
          "in a recessive gene), reduced when the genotype does not fit the inheritance. Phenotype: the share of the "
          "patient's phenotype that the gene's best-matching disease explains. A guide for the analyst, not a "
          "diagnosis (validation: README section 7)."
          + (" Expression: the gene's GTEx v10 median TPM in the organs of the patient's phenotype ("
             + esc(", ".join(R.expr_organs)) + "), the highest of each organ's tissues; <b>low</b> below "
             f"{EXPR_LOW:g} TPM. Adult tissues only: a gene active only during development can still cause the "
             "condition, so expression is context and does not change the rank." if EXPR and R.expr_organs else
             " Expression: the gene's highest GTEx v10 median TPM (no organ among the patient's terms)." if EXPR
             else "") + "</p>"]
    rows = []
    for k, (sc, g) in enumerate(R.ranked[:RANK_TOP], 1):
        f = feats[g]
        vprob, ph = rank_parts(f)
        vs = list(f["variants"].values())
        rows.append([str(k), f"<b>{esc(g)}</b>" + (" " + panel_tag(g) if PANEL else ""),
                     (esc(f.get("disease", "")) or "<span class='small'>no matching disease</span>")
                     + (f"<br><span class='small'>{100 * ph:.0f}% of the phenotype</span>" if ph is not None else ""),
                     "<br>".join(esc(f"{v.hgvs_p or v.hgvs_c} ({v.zyg})") for v in vs[:3]),
                     f"{vprob:.2f}" + ("" if any(e[1] for e in f["entries"]) else
                                       "<br><span class='small'>genotype does not fit the inheritance</span>")
                     + ("<br><span class='small'>low-confidence call counted at "
                        f"{RANK['lowconf']:g}&times;</span>" if any(len(e) > 3 and e[3] for e in f["entries"]) else ""),
                     f"{sc:.2f}", gene_lit_html(g)] + ([expression_html(g, R.expr_organs)] if EXPR else []))
    for k, (sc, g) in enumerate(R.ranked, 1):
        f = feats[g]
        vprob, ph = rank_parts(f)
        R.rows.append(("ranked_gene", None, (g, f"rank {k}", f"score {sc:.2f}; variant probability {vprob:.2f}"
                                             + (f"; phenotype {ph:.2f} {f.get('disease', '')}" if ph is not None else "")
                                             + ("" if any(e[1] for e in f["entries"]) else "; genotype does not fit")
                                             + ("; low-confidence call counted at " f"{RANK['lowconf']:g}x"
                                                if any(len(e) > 3 and e[3] for e in f["entries"]) else "")
                                             + (f"; {expression_text(g, R.expr_organs)}" if g in EXPR else ""))))
    R.parts.insert(mark_section, "".join(rh) + (
        "<table><thead><tr>" + "".join(f"<th>{x}</th>" for x in ("Rank", "Gene", "Best-matching disease",
                                                                  "Variants", "Variant probability", "Score",
                                                                  "Literature (PubTator3)")
                                                         + (("Expression (GTEx v10, median TPM)",) if EXPR else ()))
        + "</tr></thead><tbody>" + "".join("<tr>" + "".join(f"<td>{c}</td>" for c in r) + "</tr>" for r in rows)
        + "</tbody></table>" if rows else "<p class='none'>No candidate genes.</p>"))
    low_rel = []
    if gene_cov:
        rel = set(ACMG_SF) | set(pgx) | set(hpo_match) | {v.gene for v, _ in diag}
        low_rel = sorted(g for g in rel if g in gene_cov and gene_cov[g][0] and gene_cov[g][1] / gene_cov[g][0] < 0.95)
    not_given = [what for given, what in (
        (args.cnv_calls, "copy-number changes"), (mito_rows or mito_sum, "mitochondrial DNA"), (hla, "HLA types"),
        (kir, "KIR genes"), (bloodgroup, "blood groups"), (ancestry, "genetic ancestry group"), (traits, "biological traits"),
        (args.mosaic_tsv, "mosaic variants"), (args.roh, "runs of homozygosity"),
        (trio, "parents' samples (inheritance and new variants)"), (args.pharmcat, "PharmCAT star alleles")) if not given]
    trio_txt = ""
    if trio:
        trio_txt = (f"Parents' data given: {' and '.join(trio.present())}"
                    + ("; the parents' genotypes do NOT fit the child's (sample mix-up or non-parentage), so "
                       "inheritance statements are unreliable" if not trio.parentage_ok else "") + ".")
    F = {"sample": sample, "traits": traits, "sex": sex, "cnv_sex": cnv_sex if args.cnv_calls else "", "qc": qc, "warnings": warn,
         "hpo": [f"{t} {hpo_names.get(t, '')}".strip() for t in sorted(hpo_terms)], "trio": trio_txt,
         "aneuploidy": [a + (f" ({aneu_name(a)})" if aneu_name(a) else "") for a in cnv_aneu] if args.cnv_calls else [],
         "sf_genes": len(ACMG_SF), "sf_low": [g for g in low_rel if g in ACMG_SF],
         "pgx_not_assessed": na_pgx, "roh_mb": (sum(s_[3] for s_ in roh if s_[3] >= 1_000_000) / 1e6) if roh else None,
         "not_given": not_given, "low_genes": low_rel,
         "not_detected": ("balanced rearrangements and most structural variants (split and discordant reads find "
                          "about 1 in 7 of those near the exons), " if sv_done else "structural rearrangements, ")
                         + ("most insertions of mobile DNA elements (about 2 in 5 of those near the exons are found), "
                            if mei_done else "insertions of mobile DNA elements (Alu, LINE-1, SVA), ")
                         + (f"repeat expansions at {', '.join(repeat_na)} (an exome does not cover them)"
                            + (f", at {', '.join(repeat_kb)} (too noisy in this kit's exomes)," if repeat_kb else "")
                            + " and long expansions elsewhere" if repeat_na
                            else "repeat expansions (e.g. FMR1, HTT, C9orf72)")
                         + ", most changes outside "
                         "the exons (deep intronic and regulatory), methylation and imprinting defects, genes with "
                         "near-identical copies"
                         + (" (e.g. " + ", ".join(("alpha-globin genes HBA1/HBA2" if g == "HBA1/HBA2" else g)
                                                  for g in nd_genes) + ")" if nd_genes else
                            " other than those screened in this report")
                         + ("" if cyp2d6_done else ", CYP2D6 copy number")
                         + ("" if args.cnv_calls and not cnv_status else ", copy-number changes")
                         + ("" if args.mosaic_tsv else ", low-level mosaicism")
                         + ", and deletions or duplications of one or two exons (in validation at 100x, none of 24 "
                           "known ones were found)"}
    R.plain = plain_sections(R, F)
    R.plain_text = plain_text(R.plain, sample, VERSION, today)
    ok, need, missing, unsupported = plain_check(R, R.plain)
    R.meta["plain_summary"] = (f"{ok}/{need} finding rows stated" + (f"; not stated: {','.join(missing)}" if missing else "")
                               + (f"; {len(unsupported)} statements without a finding" if unsupported else ""))
    R.h(plain_html(R.plain))
    R.h("</body></html>")
    return R, sample


def tsv_records(R, sample):
    """R.rows -> TSV records (lists of TSV_COLS strings)."""
    out = []
    acmg = getattr(R, "acmg", {})
    for cat, v, note in R.rows:
        if v is None and len(note) == 4:  # CNV: (genes, type and copy number, note, (chrom, start, end))
            genes, genotype, txt, (chrom, start, end) = note
            out.append([sample, cat, genes, chrom, str(start), "", f"<{genotype.split()[0]}>", genotype]
                       + [""] * 15 + [txt.split("; ")[2] if txt.count("; ") >= 2 else "",
                                      txt.replace("\t", " ") + f"; end {end}", "", "", "", "", "", "",
                                      panel_text(genes.split(",")[0]) if genes else "", ""])
            continue
        if v is None:  # gene-level result: (gene, genotype, phenotype)
            gene, genotype, pheno = note
            out.append([sample, cat, gene, "", "", "", "", genotype] + [""] * 16 + [pheno, "", "", "", "", "", "",
                                                                                   panel_text(gene), ""])
            continue
        lc = low_confidence(v)
        out.append([str(x) for x in (
            sample, cat, v.gene, v.chrom, v.pos, v.ref, v.alt, v.gt, v.dp if v.dp is not None else "",
            f"{v.ab:.3f}" if v.ab is not None else "", v.hgvs_c, v.hgvs_p, v.effect, fmt_af(v.af),
            fmt_af(v.grpmax_af) if v.grpmax_af is not None else "", fmt_af(v.faf) if v.faf is not None else "",
            int(v.nhomalt) if v.nhomalt is not None else "",
            f"{v.am:.3f}" if v.am is not None else "", f"{v.sai:.2f}" if v.sai is not None else "", v.clnsig,
            v.revstat, v.clndn, ";".join(v.flags), "low: " + ", ".join(lc) if lc else "high",
            note.replace("\t", " "))]
            + ([acmg[id(v)][0], str(acmg[id(v)][1]), ",".join(acmg[id(v)][2])] if id(v) in acmg else ["", "", ""])
            + [v.feature, v.refseq, v.hgvs_g, panel_text(v.gene), lit_text(v)])
    return out


def change_records(changes, sample):
    """Reanalysis changes as TSV records (category change_new / change_changed / change_removed)."""
    out = []
    for c in changes:
        r = c["row"]
        rec = [sample, "change_" + c["kind"]] + [r.get(k, "") for k in TSV_COLS[2:24]] \
            + [f"tier {c['tier']}; previous: {c['before']}; now: {c['now']}; {c['why']}".replace("\t", " "),
               "", "", "", r.get("transcript", ""), r.get("hgvs_refseq", ""), r.get("hgvs_g", ""), r.get("panel", ""),
               r.get("literature", "")]
        out.append(rec)
    return out


NOT_HASHED = ("bam", "mother_bam", "father_bam", "reference")  # large; recorded by size


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def provenance(args):
    """[(argument, file name, size, sha256)] of the input files, and a fingerprint of the script and all inputs."""
    rows, fp = [], hashlib.sha256()
    fp.update(open(os.path.abspath(__file__), "rb").read())
    for k, v in sorted(vars(args).items()):
        if k in ("html", "tsv") or not isinstance(v, str) or not os.path.isfile(v):
            continue
        size = os.path.getsize(v)
        h = "" if k in NOT_HASHED else sha256_file(v)
        rows.append((k.replace("_", "-"), os.path.basename(v), size, h))
        fp.update(f"{k}\t{size}\t{h}\n".encode())
    for k, v in sorted(vars(args).items()):
        if isinstance(v, (int, float)) and not isinstance(v, bool) or (isinstance(v, str) and not os.path.isfile(v)):
            fp.update(f"{k}={v}\n".encode())  # parameters (HPO terms, cut-offs) are part of the result
    return rows, fp.hexdigest()[:24]


def write_tsv(R, path, sample):
    with open(path, "w") as f:
        f.write("\t".join(TSV_COLS) + "\n")
        meta = [[sample, "report_meta", k] + [""] * 21 + [str(val), "", "", "", "", "", "", "", ""] for k, val in getattr(R, "meta", {}).items()]
        for rec in meta + tsv_records(R, sample) + getattr(R, "change_rows", []):
            f.write("\t".join(rec) + "\n")


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--vcf", required=True, help="annotated VCF (SnpEff ANN, ClinVar CLN*, INFO/gnomAD_AF and the other gnomAD_* fields)")
    ap.add_argument("--sample-name")
    ap.add_argument("--dataset-name", help="name to use when neither --sample-name nor the VCF gives one")
    ap.add_argument("--gencc", help="GenCC submissions TSV")
    ap.add_argument("--constraint", help="gnomAD gene constraint TSV")
    ap.add_argument("--hpo-genes", help="HPO phenotype_to_genes.txt")
    ap.add_argument("--hpo-terms", help="patient HPO terms, comma/space separated (HP:0001250 ...)")
    ap.add_argument("--hpo-annotations", help="HPO disease annotations (phenotype.hpoa): disease names, onset, course")
    ap.add_argument("--clingen-dosage", help="ClinGen gene curation list (ClinGen_gene_curation_list_GRCh38.tsv)")
    ap.add_argument("--clinvar-protein", help="protein-level ClinVar table (data/build_clinvar_protein.py): PS1/PM5")
    ap.add_argument("--mother-vcf", help="the mother's variant calls (any single-sample VCF of the same build)")
    ap.add_argument("--father-vcf", help="the father's variant calls")
    ap.add_argument("--mother-bam", help="the mother's indexed BAM: reads at variants absent from her calls")
    ap.add_argument("--father-bam", help="the father's indexed BAM")
    ap.add_argument("--affected-parents", choices=("unknown", "none", "mother", "father", "both"), default="unknown",
                    help="which parents have the proband's condition")
    ap.add_argument("--cnv-calls", help="copy-number calls of the sample (wes_cnv calls TSV)")
    ap.add_argument("--cnv-summary", help="wes_cnv summary JSON: panel, noise, chromosome dosage, sex chromosomes")
    ap.add_argument("--clingen-regions", help="ClinGen region curation list (ClinGen_region_curation_list_GRCh38.tsv)")
    ap.add_argument("--mother-cnv", help="the mother's wes_cnv per-target ratios (--targets output): her read depth "
                                         "at the proband's CNVs, inherited or de novo")
    ap.add_argument("--father-cnv", help="the father's wes_cnv per-target ratios")
    ap.add_argument("--roh", help="bcftools roh output (RG lines)")
    ap.add_argument("--artefacts", help="recurrent-artefact VCF of the laboratory (data/build_artefact_list.sh)")
    ap.add_argument("--pharmcat", help="PharmCAT calls-only TSV (pharmcat_pipeline -reporterCallsOnlyTsv)")
    ap.add_argument("--target-coverage", help="mosdepth thresholds BED over the exome targets")
    ap.add_argument("--gene-coverage", help="mosdepth thresholds BED over coding exons named by gene")
    ap.add_argument("--coverage-summary", help="mosdepth summary")
    ap.add_argument("--bam", help="indexed BAM: read depth at pharmacogenomic/risk positions (needs samtools)")
    ap.add_argument("--reference", help="indexed reference FASTA: repeat context of reported variants (needs samtools)")
    ap.add_argument("--min-ref-depth", type=int, default=15,
                    help="reads needed to read an uncalled pharmacogenomic/risk position as reference")
    ap.add_argument("--mane", help="MANE summary (MANE.GRCh38.v1.x.summary.txt.gz): variants named on MANE Select "
                    "transcripts, with the paired RefSeq NM_/NP_ names")
    ap.add_argument("--gene-disease", help="curated gene-disease table (data/build_gene_disease.py: ClinGen validity, "
                    "Gene2Phenotype, Orphanet): inheritance, mechanism and the disease-context section")
    ap.add_argument("--vcep-rules", help="ClinGen expert-panel criteria per gene (data/build_vcep.py from the CSpec "
                    "registry): gene-specific frequency cut-offs, codes and strengths")
    ap.add_argument("--erepo", help="ClinGen expert-panel classifications (data/build_vcep.py from the Evidence "
                    "Repository), shown next to ClinVar")
    ap.add_argument("--gnomad-coverage", help="gnomAD exome coverage runs (data/build_gnomad_sites.py coverage): no "
                    "PM2 for an allele absent from gnomAD where gnomAD exomes were poorly covered")
    ap.add_argument("--utr-models", help="exons and protein start of the MANE Select transcripts (data/build_utr_models.py): "
                    "5'UTR variants that create or remove an upstream ATG reading into the protein's start")
    ap.add_argument("--am-residues", help="mean AlphaMissense score of every residue of the MANE Select transcripts "
                    "(data/build_am_residues.py): PM4 for in-frame changes only where the protein does not tolerate change")
    ap.add_argument("--clinvar-splice", help="ClinVar P/LP variants of the splice sites with their SpliceAI event "
                    "(data/build_clinvar_splice.py; needs --utr-models): a known variant with the same predicted effect "
                    "at the same splice site is shown")
    ap.add_argument("--manifest", help="MANIFEST.tsv of the reference release the inputs come from: source and date of "
                    "each knowledge file, with a warning when ClinVar is old or its files are of different dates")
    ap.add_argument("--clinvar-sites", help="positions of ClinVar's known disease variants (data/build_clinvar_sites.py): "
                                            "which of them the reads do not cover, and which the reads show although they were not called (needs --bam)")
    ap.add_argument("--clinvar-truncation", help="ClinVar truncating variants that escape NMD "
                    "(data/build_clinvar_truncation.py; needs --utr-models): what is known of a protein end that a "
                    "variant removes")
    ap.add_argument("--pext", help="gnomAD pext runs (data/build_gnomad_sites.py pext, GTEx v10): no PVS1 for a "
                    "loss of function in a little-expressed part of a gene")
    ap.add_argument("--uniprot-features", help="protein features by Ensembl transcript (data/build_uniprot_features.py): "
                    "the UniProt domain, region or site at each variant's residue")
    ap.add_argument("--gnomad-cnv", help="gnomAD v4.1 exome CNVs (gnomad.v4.1.cnv.all.vcf.gz): population frequency "
                    "of each CNV call; 4O when common")
    ap.add_argument("--collins-dosage", help="Collins et al. 2022 dosage sensitivity scores "
                    "(Collins_rCNV_2022.dosage_sensitivity_scores.tsv.gz): predicted haploinsufficient and "
                    "triplosensitive genes in a CNV")
    ap.add_argument("--mave", help="calibrated functional-assay evidence (data/build_mavedb.py from the MaveDB dump): "
                    "PS3/BS3 at the calibrated strength")
    ap.add_argument("--mito-tsv", help="mitochondrial calls of wes_mito (TSV)")
    ap.add_argument("--hla", help="wes_hla summary (JSON): HLA types, pharmacogenomic HLA alleles, disease associations")
    ap.add_argument("--yhaplo", help="wes_yhaplo summary (JSON): Y-chromosome haplogroup")
    ap.add_argument("--kir", help="wes_kir summary (JSON): KIR gene content, genotype, B content, HLA ligands")
    ap.add_argument("--bloodgroup", help="wes_bloodgroup summary (JSON): ABO, RhD and the other blood groups")
    ap.add_argument("--carrier-genes", help="data/build_carrier_genes.py table: carrier frequency of each recessive gene, per "
                    "gnomAD group; gives the chance that a partner carries")
    ap.add_argument("--traits", help="wes_traits summary (JSON): biological traits and age-related blood changes")
    ap.add_argument("--ancestry", help="wes_ancestry summary (JSON): closest gnomAD genetic ancestry group and shares")
    ap.add_argument("--literature-variants", help="PubTator3 variant table (data/build_pubtator.py): articles per "
                                                  "variant (rsID, gene:HGVS)")
    ap.add_argument("--literature-genes", help="PubTator3 gene table (data/build_pubtator.py): articles per gene and "
                                               "the diseases the literature relates to it")
    ap.add_argument("--expression", help="GTEx v10 median TPM per gene and organ (data/build_expression.py "
                    "gene_organ_expression.tsv.gz): shown next to the ranked genes")
    ap.add_argument("--hpo-organs", help="HPO term -> organs (data/build_expression.py hpo_organs.tsv): the organs "
                    "of the patient's phenotype for --expression")
    ap.add_argument("--repeats-tsv", help="wes_repeats repeat sizes (TSV)")
    ap.add_argument("--repeats-json", help="wes_repeats summary (JSON)")
    ap.add_argument("--identity", help="wes_identity summary (JSON): DNA contamination, kinship with other samples")
    ap.add_argument("--smn", help="wes_smn summary (JSON): SMN1/SMN2 copy number (spinal muscular atrophy, carrier)")
    ap.add_argument("--hba", help="wes_hba summary (JSON): alpha-globin gene copies (alpha-thalassaemia, carrier)")
    ap.add_argument("--strc", help="wes_strc summary (JSON): STRC and CATSPER2 gene copies (hearing loss DFNB16, carrier)")
    ap.add_argument("--sv", help="wes_sv summary (JSON): structural variants near the exons from Manta's split and "
                    "discordant reads")
    ap.add_argument("--mei", help="wes_mei summary (JSON): Alu, L1, SVA and HERV-K insertions near the exons")
    ap.add_argument("--ncf1", help="wes_ncf1 summary (JSON): NCF1 copies with the GT at c.75_76 (chronic granulomatous "
                    "disease, carrier)")
    ap.add_argument("--paralog", help="wes_paralog summary (JSON): CYP21A2 and GBA1 disease alleles from their "
                    "pseudogenes (gene conversions, fusions)")
    ap.add_argument("--pms2", help="wes_pms2 summary (JSON): PMS2 exons 11-15 read together with PMS2CL (variants, "
                    "exon copies)")
    ap.add_argument("--cyp2d6", help="wes_cyp2d6 summary (JSON): CYP2D6 copy number (deletion, duplication)")
    ap.add_argument("--panels", help="PanelApp snapshot (data/build_panelapp.py): gene panels of Genomics England and "
                                     "PanelApp Australia")
    ap.add_argument("--panel-ids", help="panels to apply, comma separated: test codes (R169), ge:ID, au:ID or names")
    ap.add_argument("--mosaic-tsv", help="wes_mosaic calls (TSV): possible mosaic SNVs")
    ap.add_argument("--mosaic-json", help="wes_mosaic summary (JSON)")
    ap.add_argument("--panel-scope", choices=("flag", "restrict"), default="flag",
                    help="flag: mark every finding as in or outside the panels (default); restrict: list diagnostic, "
                         "candidate and de novo findings only in panel genes (green or amber)")
    ap.add_argument("--mito-json", help="wes_mito summary (JSON): chrM coverage, detection limit, mixture check")
    ap.add_argument("--previous-tsv", help="TSV output of an earlier report of the same sample: lists what changed")
    ap.add_argument("--previous-name", help="name of the earlier report shown in the comparison")
    ap.add_argument("--max-af", type=float, default=0.01, help="rare-variant cut-off, applied to the higher of gnomAD AF and grpmax FAF95")
    ap.add_argument("--max-candidates", type=int, default=60)
    ap.add_argument("--html", required=True)
    ap.add_argument("--tsv", required=True)
    ap.add_argument("--summary-txt", help="plain-language summary (text): every finding in words, with confidence "
                                          "and whether it needs confirmation")
    args = ap.parse_args(argv)
    R, sample = build(args)
    with open(args.html, "w") as f:
        f.write("\n".join(R.parts))
    write_tsv(R, args.tsv, sample)
    if args.summary_txt:
        with open(args.summary_txt, "w") as f:
            f.write(R.plain_text + "\n")


if __name__ == "__main__":
    sys.exit(main())
