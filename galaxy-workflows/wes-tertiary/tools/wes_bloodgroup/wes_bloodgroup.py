#!/usr/bin/env python3
"""Blood groups from an exome: red-cell antigen alleles of the ISBT systems, from the reads.

Each ISBT-defined variant of the allele tables (data/, from bloodAGENT, BSD-2, which encodes the ISBT allele tables)
is genotyped from the reads at its position (bcftools mpileup: allele depths; a site with too few reads is "not
covered", never "reference"). In each system the pair of ISBT alleles that explains the genotypes best (fewest
differences in allele dosage) is chosen; ties go to the pair of more frequent alleles, and a tie between pairs that
mean different antigens is reported as ambiguous. RHD copies come from read depth over the RHD exons against the
RHCE exons (paralogues captured alike): the common whole-gene RHD deletion makes RhD-negative people.

    wes_bloodgroup.py --bam sample.bam --reference ref.fa --json out.json --tsv out.tsv [--sample NAME]
"""
import argparse
import collections
import itertools
import json
import math
import os
import re
import subprocess
import sys
import tempfile
import time

VERSION = "0.2.0"
HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data")
MIN_DEPTH = 8          # reads below which a site is "not covered"
HET_AF = (0.15, 0.85)  # alt fraction: below -> reference, above -> homozygous
MAPQ = 20
# RHD/RHCE exon depth ratio cut-offs for 0 / 1 / 2 RHD copies (set on the tuning half of the validation)
RHD_CUTS = (0.25, 0.75)
NOT_TYPED = "not typed"
AMBIGUOUS_PRIOR = 0.1  # an equally good pair counts as an alternative when its prior is at least this share
NOT_ASSESSABLE = {  # systems an exome cannot type (validation, README section 7)
    "GYPA": "M/N: the N-defining sequence of GYPA exon 2 is shared with GYPB and GYPE, so short reads cannot place it",
    "P1PK": "P1/P2: decided by an intronic variant (A4GALT c.-188+2252C>T) outside the exome"}
RHCE_C_NOTE = ("C/c not counted: the C allele's exon 2 is RHD's, so C is counted from the RHD-like reads at its "
               "exon 2 sites, which needs the RHD copies and at least {} reads there")
PAIR_SYSTEMS = {  # the two ISBT allele families of an antithetical antigen pair and the antigens they carry
    "KEL": ("K", "k"), "FY": ("Fy(a)", "Fy(b)"), "JK": ("Jk(a)", "Jk(b)"), "GYPA": ("M", "N"),
    "GYPB": ("S", "s"), "LU": ("Lu(a)", "Lu(b)"), "DI": ("Di(a)", "Di(b)"), "DO": ("Do(a)", "Do(b)"),
    "CO": ("Co(a)", "Co(b)"), "YT": ("Yt(a)", "Yt(b)"), "SC": ("Sc1", "Sc2")}
PAIR_FAMILY = {"GYPB": (3, 4)}  # GYPB*03 S, GYPB*04 s; the others *01 / *02
CLINICAL = ("ABO", "RHD", "RHCE", "KEL", "FY", "JK", "GYPA", "GYPB")


def log(*a):
    print(time.strftime("%H:%M:%S"), *a, file=sys.stderr, flush=True)


def run(cmd, **kw):
    return subprocess.run(cmd, check=True, capture_output=True, text=True, **kw).stdout


# ------------------------------------------------------------------------------------------------------- tables
def load_variants(path):
    """{(system, short name): (chrom, pos, ref, alt)} in hg38 VCF representation."""
    out = {}
    for line in open(path, encoding="utf-8"):
        t = line.rstrip("\n").split("\t")
        if line.startswith(("#", "system/gene")) or len(t) < 27:
            continue
        try:
            out[(t[0], t[2].lstrip("!"))] = (t[14], int(t[24]), t[25].upper(), t[26].upper())
        except ValueError:
            continue
    return out


COMPLEMENT = str.maketrans("ACGT", "TGCA")
COMPLEMENT_TABLE = COMPLEMENT


def load_inverted(path):
    """Variants whose hg38 VCF record is the reverse of the named change, so their dosage is 2 minus the alt's: where
    GRCh38 itself carries the change (ABO c.261delG, the O allele's deletion: the VCF alt re-inserts the base). Checked
    against the record, not taken from the table's "!" mark, which also marks variants recorded the usual way."""
    out = set()
    for line in open(path, encoding="utf-8"):
        t = line.rstrip("\n").split("\t")
        if line.startswith(("#", "system/gene")) or len(t) < 27:
            continue
        name, strand, ref, alt = t[2].lstrip("!"), t[17], t[25].upper(), t[26].upper()
        m = re.search(r"([ACGT])>([ACGT])$", name)
        if m and len(ref) == len(alt) == 1:
            want = m.group(2) if strand == "+" else m.group(2).translate(COMPLEMENT)
            if alt != want and ref == want:
                out.add((t[0], name))
        elif "del" in name and "ins" not in name and len(alt) > len(ref):
            out.add((t[0], name))
        elif ("ins" in name or "dup" in name) and "del" not in name and len(alt) < len(ref):
            out.add((t[0], name))
    return out


def pct(x):
    try:
        return float(x.strip().rstrip("%")) / 100
    except ValueError:
        return 0.0


def load_alleles(path):
    """{system: [allele dict]}; an allele's defining variants as short names."""
    out = collections.defaultdict(list)
    for line in open(path, encoding="utf-8"):
        t = line.rstrip("\n").split("\t")
        if line.startswith(("#", "PureSystem")) or len(t) < 8 or not t[1]:
            continue
        out[t[1]].append({"system": t[1], "gene": t[2], "name": t[3], "pdf": t[4], "flat": t[6],
                          "variants": tuple(v for v in t[7].split() if v and v != "0"),
                          "incidence": pct(t[9]) if len(t) > 9 else 0.0})
    return out


def load_exons(path, gene):
    for line in open(path, encoding="utf-8"):
        t = line.rstrip("\n").split("\t")
        if len(t) > 10 and t[10] == gene and not line.startswith("known"):
            st = [int(x) for x in t[8].strip(",").split(",")]
            en = [int(x) for x in t[9].strip(",").split(",")]
            return t[2], list(zip(st, en))
    raise SystemExit(f"{gene} not in {path}")


# ---------------------------------------------------------------------------------------------------- genotypes
def bam_chroms(bam):
    return {line.split("\t")[1][3:] for line in run(["samtools", "view", "-H", bam]).splitlines()
            if line.startswith("@SQ")}


def normalise(ref, sites, chroms):
    """The ISBT sites in the reference's chromosome names, left-aligned and minimal like a pileup's:
    {(chrom, pos, ref, alt) as in the table: (chrom, pos, ref, alt) normalised}."""
    chr_named = "chr1" in chroms

    def name(c):
        return c if chr_named else c.replace("chr", "", 1)
    keys = sorted({s for s in sites if re.fullmatch("[ACGT]+", s[2]) and re.fullmatch("[ACGT]+", s[3])
                   and name(s[0]) in chroms}, key=lambda s: (s[0], s[1]))
    with tempfile.TemporaryDirectory() as d:
        vcf = os.path.join(d, "sites.vcf")
        with open(vcf, "w") as f:
            f.write("##fileformat=VCFv4.2\n")
            for c in sorted({name(k[0]) for k in keys}):
                f.write(f"##contig=<ID={c}>\n")
            f.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
            for i, (c, p, r, a) in enumerate(keys):
                f.write(f"{name(c)}\t{p}\t{i}\t{r}\t{a}\t.\t.\t.\n")
        norm = subprocess.run(["bcftools", "norm", "-f", ref, "-c", "w", vcf], capture_output=True, text=True).stdout
    out = {}
    for line in norm.splitlines():
        if not line.startswith("#"):
            t = line.split("\t")
            out[keys[int(t[2])]] = (t[0], int(t[1]), t[3], t[4])
    return out


def genotype_sites(bam, ref, sites, threads=1, mapq=None):
    """{(chrom, pos, ref, alt): (depth, alt reads)} for each site, matched after normalisation."""
    normed = normalise(ref, sites, bam_chroms(bam))
    with tempfile.TemporaryDirectory() as d:
        bed = os.path.join(d, "sites.bed")
        with open(bed, "w") as f:
            for c, p, r, a in sorted(set(normed.values()), key=lambda x: (x[0], x[1])):
                f.write(f"{c}\t{max(0, p - 1)}\t{p + max(len(r), len(a))}\n")
        pile = subprocess.run(
            ["bcftools", "mpileup", "-f", ref, "-R", bed, "-a", "AD,DP", "-q", str(MAPQ if mapq is None else mapq),
             "-Q", "13", "-d", "10000", "--threads", str(threads), "-Ou", bam], capture_output=True, check=True).stdout
        split = subprocess.run(["bcftools", "norm", "-f", ref, "-m", "-", "-Ov", "-"], input=pile,
                               capture_output=True, check=True).stdout.decode()
    depth_at, alt_reads = {}, {}
    for line in split.splitlines():
        if line.startswith("#"):
            continue
        t = line.split("\t")
        c, p, r, a = t[0], int(t[1]), t[3], t[4]
        fmt = dict(zip(t[8].split(":"), t[9].split(":")))
        ad = [int(x) if x != "." else 0 for x in fmt.get("AD", "0,0").split(",")]
        dp = sum(ad)
        is_indel = len(r) != len(a) and a != "<*>"
        depth_at[(c, p, is_indel)] = max(depth_at.get((c, p, is_indel), 0), dp)
        if a != "<*>":
            alt_reads[(c, p, r, a)] = ad[1] if len(ad) > 1 else 0
    out = {}
    for k, nk in normed.items():
        c, p, r, a = nk
        indel = len(r) != len(a)
        dp = depth_at.get((c, p, indel)) or depth_at.get((c, p, False), 0)
        out[k] = (dp, alt_reads.get(nk, 0))
    return out


def dosage(dp, alt):
    if dp < MIN_DEPTH:
        return None
    f = alt / dp
    return 0 if f < HET_AF[0] else (1 if f <= HET_AF[1] else 2)


# ------------------------------------------------------------------------------------------------------ RHD copies
def bedcov(bam, chrom, exons, chr_named):
    c = chrom if chr_named else chrom.replace("chr", "", 1)
    with tempfile.NamedTemporaryFile("w", suffix=".bed", delete=False) as f:
        for s, e in exons:
            f.write(f"{c}\t{s}\t{e}\n")
    try:
        out = run(["samtools", "bedcov", "-Q", str(MAPQ), "-j", f.name, bam])
    finally:
        os.remove(f.name)
    return sum(int(line.split("\t")[3]) for line in out.splitlines())


# Rh C/c: the C allele's RHCE exon 2 is RHD's, so its reads align to RHD as often as to RHCE (README section 4x).
# At the exon 2 sites where C differs from c, every read of RHD or RHCE with the D-like base comes from an RHD copy or
# a C allele: D-like share = (RHD copies + C alleles) / (RHD copies + 2). Positions on GRCh38 (1-based), by RHCE cDNA
# position: (RHCE position, RHCE c base, RHCE C base, RHD position, RHD base), genome strand (RHCE is on -, RHD on +).
RHC_SITES = {150: (25408868, "G", "A", 25284574, "T"), 178: (25408840, "G", "T", 25284602, "A"),
             201: (25408817, "T", "C", 25284625, "G"), 203: (25408815, "T", "C", 25284627, "G"),
             307: (25408711, "G", "A", 25284731, "T")}
RHC_MIN_READS = 40  # reads over the five sites (both genes) needed to count C alleles


def pileup_bases(bam, ref, chrom, positions, chr_named):
    """{position: Counter of read bases} at mapping quality 0 or more (reads placed on either gene count)."""
    c = chrom if chr_named else chrom.replace("chr", "", 1)
    with tempfile.NamedTemporaryFile("w", suffix=".bed", delete=False) as f:
        for x in sorted(positions):
            f.write(f"{c}\t{x - 1}\t{x}\n")
    try:
        # -r makes samtools jump through the index (-l alone streams the whole BAM)
        out = run(["samtools", "mpileup", "-q", "0", "-Q", "13", "-B", "-l", f.name, "-r",
                   f"{c}:{min(positions)}-{max(positions)}", "-f", ref, bam])
    finally:
        os.remove(f.name)
    res = {}
    for line in out.splitlines():
        t = line.split("\t")
        pos, refb, bases = int(t[1]), t[2].upper(), t[4]
        bases = re.sub(r"\^.", "", bases).replace("$", "")
        clean, i = [], 0
        while i < len(bases):  # skip indel sequences (+2AC, -2AC)
            if bases[i] in "+-":
                n = re.match(r"\d+", bases[i + 1:]).group(0)
                i += 1 + len(n) + int(n)
                continue
            clean.append(bases[i])
            i += 1
        cnt = collections.Counter()
        for b in clean:
            if b in ".,":
                cnt[refb] += 1
            elif b.upper() in "ACGT":
                cnt[b.upper()] += 1
        res[pos] = cnt
    return res


def rhc_share(bam, ref):
    """(reads with the D-like base, reads with the D-like or the c base) over the C/c sites of both genes."""
    chr_named = "chr1" in bam_chroms(bam)
    pos = [v[0] for v in RHC_SITES.values()] + [v[3] for v in RHC_SITES.values()]
    pile = pileup_bases(bam, ref, "chr1", pos, chr_named)
    dlike = other = 0
    for ce_pos, c_base, C_base, d_pos, d_base in RHC_SITES.values():
        a, b = pile.get(ce_pos, {}), pile.get(d_pos, {})
        dlike += a.get(C_base, 0) + b.get(d_base, 0)
        # the c base read at RHD's position is RHCE's c base on the + strand of RHD (the complement)
        other += a.get(c_base, 0) + b.get(c_base.translate(COMPLEMENT_TABLE), 0)
    return dlike, dlike + other


def rhc_alleles(dlike, total, rhd_cn):
    """(D-like share, C alleles 0-2) from rhc_share and the RHD copies; (share, None) when it cannot be counted."""
    share = round(dlike / total, 3) if total else None
    if rhd_cn is None or total < RHC_MIN_READS:
        return share, None
    x = share * (rhd_cn + 2) - rhd_cn
    return share, max(0, min(2, math.floor(x + 0.5)))


def rhd_copies(bam, targets):
    chr_named = "chr1" in bam_chroms(bam)
    c, rhd = load_exons(targets, "RHD")
    _, rhce = load_exons(targets, "RHCE")
    a, b = bedcov(bam, c, rhd, chr_named), bedcov(bam, c, rhce, chr_named)
    if b < 1000 * len(rhce):  # under about 1x over RHCE: no measure
        return None, None
    ratio = a / b
    return round(ratio, 3), (0 if ratio < RHD_CUTS[0] else 1 if ratio < RHD_CUTS[1] else 2)


# --------------------------------------------------------------------------------------------------- allele pairs
def fit(alleles, d, forced=None, single=False, uncovered=frozenset()):
    """Allele pairs (or single alleles) ranked for observed dosages d {variant: 0/1/2} of typed variants: fewest
    dosage differences first, then fewest defining variants at sites without reads (assumed, not seen), then the
    alleles' frequencies. Returns [(differences, assumed, -prior, [alleles])]."""
    typed = set(d)
    avs = [(a, [v for v in a["variants"] if v in typed]) for a in alleles]
    # alleles with more than one typed defining variant absent cannot fit well: prune for speed
    cand = [(a, vs) for a, vs in avs if sum(d[v] == 0 for v in vs) <= 1]
    if not cand:
        return []
    if single:
        pairs = [((a, vs),) for a, vs in cand]
    elif forced is not None:
        pairs = [((forced, []), x) for x in cand]
    else:
        pairs = itertools.combinations_with_replacement(cand, 2)
    res = []
    for pr in pairs:
        e = collections.Counter()
        for _, vs in pr:
            e.update(vs)
        score = sum(abs(d[v] - e.get(v, 0)) for v in typed)
        prior = 1.0
        for a, _ in pr:
            prior *= max(a["incidence"], 1e-4)
        assumed = sum(v in uncovered for a, _ in pr for v in a["variants"])
        res.append((score, assumed, -prior, [a for a, _ in pr]))
    res.sort(key=lambda x: x[:3])
    return res


def antigens(system, allele):
    """Clinical meaning of one allele: a short label."""
    n = allele["name"]
    m = re.match(r"[A-Z0-9]+\*(\d+)([A-Z]*)", n)
    if system == "ABO":
        p = (allele["flat"] or allele["pdf"] or "").strip()
        if "cis" in n:
            return "AB"
        return "O" if p.startswith("O") or "*O" in n else ("A" if p.startswith("A") or "*A" in n else
                                                          ("B" if p.startswith("B") or "*B" in n else p or "?"))
    if system == "RHD":
        if n == "RHD*01":
            return "D"
        if "*01N" in n or n.startswith("RHD*08N"):
            return "D-null"
        if "*01W" in n:
            return "weak D"
        if "*01EL" in n:
            return "DEL"
        return "variant D"
    if system == "RHCE" and m:
        return {"01": "ce", "02": "Ce", "03": "cE", "04": "CE"}.get(m.group(1), "?")
    if system in PAIR_SYSTEMS and m:
        fam = PAIR_FAMILY.get(system, (1, 2))
        k = int(m.group(1))
        if k not in fam:
            return n
        ag = PAIR_SYSTEMS[system][fam.index(k)]
        if "N" in m.group(2):
            return f"{ag}-null" + (" (erythroid)" if system == "FY" and n.endswith("N.01") else "")
        return ag + ("w" if "W" in m.group(2) else "")
    return n


def phenotype(system, pair):
    labels = [antigens(system, a) for a in pair]
    if system == "ABO":
        s = {x for x in "".join(labels) if x in "AB"}
        return "AB" if s == {"A", "B"} else (s.pop() if s else "O")
    if system == "RHD":
        if all(x == "D-null" for x in labels):
            return "RhD negative"
        if "D" in labels:
            return "RhD positive"
        if "weak D" in labels:
            return "RhD positive (weak D)"
        if "DEL" in labels:
            return "RhD negative by serology (DEL)"
        return "RhD variant (" + ", ".join(a["name"] for a in pair if antigens(system, a) == "variant D") + ")"
    if system == "RHCE":  # E/e from the alleles; type_systems adds C/c from read depth (rhc_alleles)
        e = "E+" if any("E" in x for x in labels) else "E-"
        ee = "e+" if any("e" in x for x in labels) else "e-"
        return f"{e} {ee}"
    if system in PAIR_SYSTEMS:
        out = []
        for ag in PAIR_SYSTEMS[system]:
            # weak expression (an allele *W) still carries the antigen: noted separately (weak_alleles)
            hit = [x for x in labels if x.startswith(ag) and "null" not in x]
            out.append(ag + ("+" if hit else "-"))
        return " ".join(out)
    return " / ".join(sorted(a["name"] for a in pair))


def weak_alleles(system, pair):
    return [a["name"] for a in pair if system in PAIR_SYSTEMS and antigens(system, a).endswith("w")]


def type_systems(alleles, variants, geno, rhd, inverted=frozenset(), rhc=(None, None)):
    rows = []
    for system in sorted(alleles):
        al = alleles[system]
        if system in NOT_ASSESSABLE:
            rows.append({"system": system, "alleles": NOT_TYPED, "phenotype": "not assessable from an exome",
                         "differences": None, "sites_typed": 0, "sites_not_covered": 0, "ambiguous": False,
                         "note": NOT_ASSESSABLE[system]})
            continue
        d, uncovered = {}, []
        for v in {v for a in al for v in a["variants"]}:
            site = variants.get((system, v))
            if site is None or site not in geno:
                continue
            g = dosage(*geno[site])
            if g is None:
                uncovered.append(v)
            else:
                d[v] = 2 - g if (system, v) in inverted else g
        note = []
        if system == "RHCE":
            note.append(RHCE_C_NOTE.format(RHC_MIN_READS) if rhc[1] is None else
                        f"C alleles {rhc[1]} (C/c from the RHD-like share {rhc[0]} of the exon 2 reads of RHD and RHCE)")
        if system == "RHD" and rhd[1] is not None:
            null = next((a for a in al if a["name"] == "RHD*01N.01"), None)
            # the whole-gene deletion is measured as copies: not a candidate for the remaining copies
            al = [a for a in al if a["name"] != "RHD*01N.01"]
            if rhd[1] == 0:
                res = [(0, 0, -1.0, [null, null])]
            elif rhd[1] == 1:
                res = fit(al, d, forced=null, uncovered=set(uncovered))
            else:
                res = fit(al, d, uncovered=set(uncovered))
            note.append(f"RHD copies {rhd[1]} (RHD/RHCE exon depth {rhd[0]})")
        else:
            res = fit(al, d, uncovered=set(uncovered))
            if system == "RHD":
                note.append("RHD copies not measured: the whole-gene deletion is not detected")
        forced_null = system == "RHD" and rhd[1] == 0  # no RHD gene: negative whatever its sites show
        if (not d and not forced_null) or not res:
            rows.append({"system": system, "alleles": NOT_TYPED, "phenotype": NOT_TYPED, "differences": None,
                         "sites_typed": len(d), "sites_not_covered": len(uncovered), "ambiguous": False,
                         "note": "; ".join(note)})
            continue
        best = res[0]
        # equally few differences and not much rarer (a site without reads can hide the difference)
        tied = [r for r in res if r[0] == best[0] and r[2] <= best[2] * AMBIGUOUS_PRIOR]
        phen = phenotype(system, best[3])
        other = sorted({phenotype(system, r[3]) for r in tied} - {phen})
        if system == "RHCE":  # C/c from read depth, E/e from the alleles
            cpart = "C/c not counted" if rhc[1] is None else \
                ("C+" if rhc[1] >= 1 else "C-") + " " + ("c+" if rhc[1] <= 1 else "c-")
            phen = f"{cpart} {phen}"
            other = [f"{cpart} {x}" for x in other]
        if other:
            # alternatives that need more variants at sites without reads than the best: the exome cannot tell
            unseen = all(r[1] > best[1] for r in tied if phenotype(system, r[3]) != phen)
            note.append(("also fits if the sites without reads carry its variants: " if unseen else "also fits: ")
                        + ", ".join(other[:3]))
        weak = weak_alleles(system, best[3])
        if weak:
            note.append("weak expression: " + ", ".join(weak))
        rows.append({"system": system, "alleles": "/".join(a["name"] for a in best[3]), "phenotype": phen,
                     "differences": best[0], "sites_typed": len(d), "sites_not_covered": len(uncovered),
                     "ambiguous": bool(other), "note": "; ".join(note)})
    return rows


# ------------------------------------------------------------------------------------------------------- output
def clinical(rows):
    by = {r["system"]: r for r in rows}
    abo, rhd = by.get("ABO", {}).get("phenotype"), by.get("RHD", {}).get("phenotype")
    out = []
    if abo and abo != NOT_TYPED:
        out.append(f"Blood group {abo}" + (f", {rhd}" if rhd and rhd != NOT_TYPED else "") + ".")
    if rhd == "RhD negative":
        out.append("RhD negative (no RHD gene): transfusions need RhD-negative blood; in pregnancy, anti-D prophylaxis "
                   "prevents RhD immunisation if the baby may be RhD positive.")
    elif rhd and rhd.startswith("RhD variant"):
        out.append(f"{rhd}: some D variants (partial D) can make anti-D, so until a blood bank has typed it, manage as "
                   "RhD negative for transfusion and anti-D prophylaxis; serological D typing may read positive.")
    elif rhd == "RhD positive (weak D)":
        out.append("Weak D: weak D types 1, 2 and 3 are managed as RhD positive, other weak D types as RhD negative "
                   "until a blood bank has typed them.")
    elif rhd and "DEL" in rhd:
        out.append("DEL variant: typed RhD negative by serology but carries some D; as a donor counted RhD positive.")
    if "c-" in by.get("RHCE", {}).get("phenotype", "").split():
        out.append("Rh c negative (C+ c-): can form anti-c, a cause of haemolytic disease of the newborn and of "
                   "transfusion reactions; needs c-negative blood if anti-c forms.")
    for s, ag in (("KEL", "K+"), ("FY", "Fy(a-"), ("JK", "Jk(a-")):
        p = by.get(s, {}).get("phenotype", "")
        if s == "KEL" and ag in p:
            out.append("Kell K positive (about 9 % of Europeans): a K-negative partner's pregnancy can be affected by "
                       "anti-K; K-negative recipients need K-negative blood.")
        if s == "FY" and "Fy(a)-" in p and "Fy(b)-" in p:
            out.append("Duffy-null (Fy(a-b-)): common in people of African ancestry; protects against Plasmodium "
                       "vivax malaria and explains a lower neutrophil count (Duffy-null associated neutrophil count), "
                       "which is benign; needs Fy(a-b-) blood only if anti-Fy3 forms.")
        if s == "JK" and "Jk(a)-" in p and "Jk(b)-" in p:
            out.append("Kidd-null (Jk(a-b-)): needs Jk(a-b-) blood if anti-Jk3 forms; urea concentration defect.")
    return out


def write(args, rows, rhd, sec, rhc=(None, None)):
    js = {"version": VERSION, "sample": args.sample, "rhd_ratio": rhd[0], "rhd_copies": rhd[1],
          "rhc_share": rhc[0], "c_alleles": rhc[1],
          "systems": rows, "clinical": clinical(rows), "seconds": round(sec, 1),
          "summary": {r["system"]: r["phenotype"] for r in rows if r["system"] in CLINICAL}}
    with open(args.json, "w") as f:
        json.dump(js, f, indent=1)
    if args.tsv:
        cols = ["system", "alleles", "phenotype", "differences", "sites_typed", "sites_not_covered", "ambiguous", "note"]
        with open(args.tsv, "w") as f:
            f.write(f"## wes_bloodgroup {VERSION}; sample {args.sample}; RHD copies {rhd[1]} (ratio {rhd[0]})\n")
            f.write("\t".join(cols) + "\n")
            for r in rows:
                f.write("\t".join("" if r[c] is None else str(r[c]) for c in cols) + "\n")
    return js


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--bam", required=True)
    ap.add_argument("--reference", required=True)
    ap.add_argument("--json", required=True)
    ap.add_argument("--tsv")
    ap.add_argument("--sample", default="sample")
    ap.add_argument("--data", default=DATA)
    ap.add_argument("--threads", type=int, default=2)
    ap.add_argument("--version", action="version", version=VERSION)
    args = ap.parse_args(argv)
    t0 = time.time()
    variants = load_variants(os.path.join(args.data, "variation_annotation.dat"))
    alleles = load_alleles(os.path.join(args.data, "genotype_to_phenotype_annotation.dat"))
    geno = genotype_sites(args.bam, args.reference, set(variants.values()), args.threads)
    log(len(geno), "ISBT sites genotyped")
    rhd = rhd_copies(args.bam, os.path.join(args.data, "exonic_annotation.hg38.BGStarget.txt"))
    inverted = load_inverted(os.path.join(args.data, "variation_annotation.dat"))
    rhc = rhc_alleles(*rhc_share(args.bam, args.reference), rhd[1])
    rows = type_systems(alleles, variants, geno, rhd, inverted, rhc)
    js = write(args, rows, rhd, time.time() - t0, rhc)
    log({k: v for k, v in js["summary"].items()}, f"{js['seconds']} s")
    return 0


if __name__ == "__main__":
    sys.exit(main())
