#!/usr/bin/env python3
"""STRC (and CATSPER2) gene copies from an exome, read together with the pseudogene copy STRCP1 (and CATSPER2P1).

STRC (stereocilin; DFNB16, mild-to-moderate hearing loss) and its neighbour CATSPER2 (male infertility) lie in a
~60 kb block that a ~100 kb pseudogene copy (STRCP1, CATSPER2P1) repeats 90 kb away in the same orientation (99-100 %
identical in most coding exons). Recombination between the two copies deletes STRC, often with CATSPER2: biallelic
loss of STRC is, after GJB2, the commonest genetic cause of mild-to-moderate hearing loss; losing CATSPER2 too
(deafness-infertility syndrome) adds male infertility. Most exome reads there get mapping quality 0, so neither the
variant caller nor read-depth CNV calling sees these losses.

Method: every read of both copies (all mapping qualities; no duplicate, secondary, supplementary or failed reads) is
realigned with minimap2 to the gene block alone (data/strc_block.fa, GRCh38 chr15:43,590,001-43,650,000). At each
place where the pseudogene's sequence differs (data/strc_psv.tsv; single bases in the coding exons +- 20 bp) the read
pairs with the gene's base and with the pseudogene's are counted. Per gene, with a kit reference (--kit-reference,
built with --build-reference from >= MIN_KIT of the laboratory's exomes of the same capture kit):
  depth   2 x the gene-base read pairs / the median depth of control exons / the kit's value (a deletion halves it)
  share   2 x the share of gene-base pairs / the kit's share (a conversion lowers it)
  mean    the mean of the two
  total   4 x the read pairs over all the gene's coding exons (both copies pooled) / control depth / the kit's value
Two gene copies is normal, one a carrier of a deletion or conversion, none affected. A screen, not a diagnosis:
METHOD, CUT_ONE and MIN_PAIRS were chosen on the tuning half of 1000 Genomes exomes with phased-assembly truth (README
section 7).

    wes_strc.py --bam s.bam [--reference ref.fa] [--kit-reference kit.tsv] --tsv sites.tsv --json summary.json
    wes_strc.py --build-reference kit.tsv [--reference ref.fa] a.bam b.bam ...
"""
import argparse
import collections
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
DATA = os.path.join(HERE, "data")
BLOCK_FA = os.path.join(DATA, "strc_block.fa")
EXONS = os.path.join(DATA, "strc_exons.tsv")
PSV = os.path.join(DATA, "strc_psv.tsv")
CONTROLS = os.path.join(DATA, "control_exons.bed")
CHROM = "15"
BLOCK_START = 43590001                # GRCh38 position of the block's first base
GENE_LOCUS = (43590001, 43650000)     # STRC and CATSPER2 (the block)
PSEUDO_LOCUS = (43689832, 43747391)   # STRCP1 and CATSPER2P1 (minimap2 asm20 of the block to GRCh38)
GENES = ("STRC", "CATSPER2")
FLAG_EXCLUDE = 0xF04                  # unmapped, secondary, failed, duplicate, supplementary
SPLICE = 20
MIN_BQ = 20
MIN_KIT = 20
# chosen on the tuning half of the 1000 Genomes panel (tests/strc_eval.py, README section 7)
METHOD = "depth"
CUT_ONE = 1.6                         # gene copies below this: one copy (carrier); below CUT_NONE: none
CUT_NONE = 0.5                        # CUT_NONE and CUT_EXTRA were fixed, not tuned
CUT_EXTRA = 2.5                       # above this: three or more
MIN_PAIRS = 20                        # read pairs at the gene's differing sites for an estimate
CIGAR = re.compile(r"(\d+)([MIDNSHP=X])")


def load_block(path=BLOCK_FA):
    return "".join(l.strip() for l in open(path) if not l.startswith(">")).upper()


def load_exons(path=EXONS):
    """[(gene, exon name, first, last)] coding exons, GRCh38 1-based inclusive"""
    out = []
    for line in open(path):
        if not line.startswith("#"):
            t = line.rstrip("\n").split("\t")
            out.append((t[0], t[1], int(t[2]), int(t[3])))
    return out


def load_psv(path=PSV):
    """[(gene, exon, pos, gene base, pseudogene base)]"""
    out = []
    for line in open(path):
        if not line.startswith("#"):
            t = line.rstrip("\n").split("\t")
            out.append((t[0], t[1], int(t[2]), t[3], t[4]))
    return out


def read_bases(pos0, cigar, seq, qual):
    """{block index: base} for the aligned bases of quality >= MIN_BQ, and the (first, last) indices covered"""
    bases = {}
    r, q = pos0, 0
    for n, op in CIGAR.findall(cigar):
        n = int(n)
        if op in "M=X":
            for j in range(n):
                if qual is None or ord(qual[q + j]) - 33 >= MIN_BQ:
                    bases[r + j] = seq[q + j]
            r += n
            q += n
        elif op in "IS":
            q += n
        elif op in "DN":
            r += n
    return bases, (pos0, r - 1)


def collect(bam, reference, pfx, fq):
    """the reads of both copies as FASTQ (name~mate) for realignment; returns their number"""
    regs = [f"{pfx}{CHROM}:{GENE_LOCUS[0]}-{GENE_LOCUS[1]}", f"{pfx}{CHROM}:{PSEUDO_LOCUS[0]}-{PSEUDO_LOCUS[1]}"]
    cmd = ["samtools", "view", "-F", str(FLAG_EXCLUDE)] + (["-T", reference] if reference else []) + [bam] + regs
    res = subprocess.run(cmd, capture_output=True, text=True)
    if res.returncode:
        sys.exit(res.stderr)
    n, seen = 0, set()
    with open(fq, "w") as f:
        for line in res.stdout.splitlines():
            t = line.split("\t", 11)
            key = (t[0], "2" if int(t[1]) & 0x80 else "1")
            if key in seen or t[9] == "*":
                continue
            seen.add(key)
            qual = t[10] if t[10] != "*" else "I" * len(t[9])
            f.write(f"@{t[0]}~{key[1]}\n{t[9]}\n+\n{qual}\n")
            n += 1
    return n


def realign(fq, threads=2):
    res = subprocess.run(["minimap2", "-ax", "sr", "--secondary=no", "-t", str(threads), BLOCK_FA, fq],
                         capture_output=True, text=True)
    if res.returncode:
        sys.exit(res.stderr)
    return res.stdout


def pileup(sam, exons, psv):
    """read pairs per coding exon, and [gene base, pseudogene base, other] read pairs at each differing site"""
    want = {p - BLOCK_START: (g, q) for _gene, _ex, p, g, q in psv}
    spans = [(f"{gene} {ex}", s - BLOCK_START, e - BLOCK_START) for gene, ex, s, e in exons]
    at = collections.defaultdict(dict)          # index -> {fragment: base, None when the mates disagree}
    frag_exons = collections.defaultdict(set)   # exon -> fragments
    for line in sam.splitlines():
        if line.startswith("@"):
            continue
        t = line.split("\t", 11)
        if int(t[1]) & 0x904 or t[5] == "*":
            continue
        name = t[0].split("~")[0]
        bases, (a, b) = read_bases(int(t[3]) - 1, t[5], t[9], t[10] if t[10] != "*" else None)
        for ex, s, e in spans:
            if a <= e and b >= s:
                frag_exons[ex].add(name)
        for i in want:
            if i in bases:
                d = at[i]
                d[name] = None if name in d and d[name] != bases[i] else bases[i]
    sites = {}
    for _gene, _ex, p, g, q in psv:
        c = collections.Counter(x for x in at.get(p - BLOCK_START, {}).values() if x)
        sites[f"{p}:{g}:{q}"] = [c.get(g, 0), c.get(q, 0), sum(c.values()) - c.get(g, 0) - c.get(q, 0)]
    return {"sites": sites, "exons": {ex: len(frag_exons.get(ex, ())) for ex, _s, _e in spans}}


def prefix_of(bam, reference):
    out = subprocess.run(["samtools", "view", "-H"] + (["-T", reference] if reference else []) + [bam],
                         capture_output=True, text=True, check=True).stdout
    return "chr" if re.search(r"SN:chr\d", out) else ""


def control_depth(bam, reference, pfx):
    """median depth of the control exons (samtools bedcov, all mapping qualities)"""
    with tempfile.NamedTemporaryFile("w", suffix=".bed", delete=False) as f:
        for line in open(CONTROLS):
            c, s, e = line.split("\t")[:3]
            f.write(f"{pfx}{c}\t{s}\t{e}\n")
        bed = f.name
    cmd = ["samtools", "bedcov", "-Q", "0", "-G", "1796", "-j"] + (["--reference", reference] if reference else [])
    res = subprocess.run(cmd + [bed, bam], capture_output=True, text=True)
    os.unlink(bed)
    if res.returncode:
        sys.exit(res.stderr)
    vals = [int(t[3]) / max(1, int(t[2]) - int(t[1])) for t in (l.split("\t") for l in res.stdout.splitlines())]
    return statistics.median(vals) if vals else 0.0


def measure(bam, reference=None, threads=2):
    pfx = prefix_of(bam, reference)
    exons, psv = load_exons(), load_psv()
    with tempfile.TemporaryDirectory(prefix="strc") as d:
        fq = os.path.join(d, "r.fq")
        n = collect(bam, reference, pfx, fq)
        sam = realign(fq, threads) if n else ""
    m = pileup(sam, exons, psv)
    m["reads"] = n
    m["norm"] = control_depth(bam, reference, pfx)
    return m



def estimates(m, kit, psv=None):
    """{gene: {"pairs", "gene_pairs", "share", "depth", "share_copies", "mean", "total"}} (copies need a kit)"""
    psv = psv or load_psv()
    exons = load_exons()
    out = {}
    for gene in GENES:
        keys = [f"{p}:{g}:{q}" for ge, _e, p, g, q in psv if ge == gene]
        if kit:
            keys = [k for k in keys if kit["sites"].get(k, (0, 0))[0] > 0]
        gp = sum(m["sites"].get(k, [0, 0, 0])[0] for k in keys)
        pp = sum(m["sites"].get(k, [0, 0, 0])[1] for k in keys)
        r = {"sites": len(keys), "pairs": gp + pp, "gene_pairs": gp,
             "share": round(gp / (gp + pp), 3) if gp + pp else None,
             "depth": None, "share_copies": None, "mean": None, "total": None}
        if kit and m["norm"] and gp + pp:
            exp_g = sum(kit["sites"][k][0] for k in keys)
            r["depth"] = round(2 * gp / m["norm"] / exp_g, 2) if exp_g else None
            ks = kit["share"].get(gene)
            r["share_copies"] = round(2 * (gp / (gp + pp)) / ks, 2) if ks else None
            if r["depth"] is not None and r["share_copies"] is not None:
                r["mean"] = round((r["depth"] + r["share_copies"]) / 2, 2)
            ex = [f"{gene} {e}" for ge, e, _s, _t in exons if ge == gene]
            exp_t = sum(kit["exons"].get(e, 0) for e in ex)
            if exp_t:
                r["total"] = round(4 * sum(m["exons"].get(e, 0) for e in ex) / m["norm"] / exp_t, 2)
        out[gene] = r
    return out


def call(est, method=None, cut_one=None, cut_none=None, cut_extra=None, min_pairs=None):
    """gene copies as a call: "0", "1", "2", "3+", or None when not assessable"""
    method = METHOD if method is None else method
    cut_one = CUT_ONE if cut_one is None else cut_one
    cut_none = CUT_NONE if cut_none is None else cut_none
    cut_extra = CUT_EXTRA if cut_extra is None else cut_extra
    min_pairs = MIN_PAIRS if min_pairs is None else min_pairs
    v = est.get({"share": "share_copies"}.get(method, method))
    if v is None or est["pairs"] < min_pairs:
        return None
    return "0" if v < cut_none else "1" if v < cut_one else "3+" if v > cut_extra else "2"


STATUS = {"0": "no intact copy found (both chromosomes)", "1": "one copy (carrier of a deletion or conversion)",
          "2": "two copies (normal)",
          "3+": "three or more gene-like copies (usually the pseudogene carrying the gene's sequence; not a loss)",
          None: "not assessed"}


def analyse(bam, reference=None, kit=None):
    t0 = time.time()
    m = measure(bam, reference)
    n_kit = kit["n"] if kit else 0
    ok = bool(kit) and n_kit >= MIN_KIT
    est = estimates(m, kit if kit else None)
    genes = {}
    for gene, e in est.items():
        c = call(e) if ok else None
        why = ("" if ok else "no kit reference" if not kit
               else f"kit reference of {n_kit} exomes; {MIN_KIT} needed") or (
            f"too few read pairs at the differing sites ({e['pairs']}; {MIN_PAIRS} needed)" if c is None else "")
        genes[gene] = dict(e, copies=c, assessed=c is not None,
                           status=STATUS[c] if c is not None else f"not assessed ({why})")
    s, c2 = genes["STRC"]["copies"], genes["CATSPER2"]["copies"]
    if s == "0":
        status = ("STRC: no intact copy on either chromosome (DFNB16 hearing loss)"
                  + ("; CATSPER2 also absent (deafness-infertility syndrome in a male)" if c2 == "0" else ""))
    elif s == "1":
        status = ("STRC: one copy (carrier of a deletion or conversion)"
                  + ("; CATSPER2 one copy too (deletion of both genes)" if c2 == "1" else ""))
    elif s is None:
        status = "STRC copies " + genes["STRC"]["status"]
    else:
        status = f"STRC: {STATUS[s]}"
    return {"tool": "wes_strc", "version": VERSION, "gene": "STRC", "paralog": "STRCP1",
            "reads_realigned": m["reads"], "control_depth": round(m["norm"], 1), "calibrated": bool(kit),
            "kit_exomes": n_kit, "settings": {"method": METHOD, "cut_one": CUT_ONE, "cut_none": CUT_NONE,
                                              "cut_extra": CUT_EXTRA, "min_pairs": MIN_PAIRS},
            "genes": genes, "pairs_per_exon": m["exons"], "status": status, "seconds": round(time.time() - t0, 1),
            "_sites": m["sites"]}


def reference_from(ms):
    """kit reference: per site the median gene-base pairs / control depth, per gene the median share, per exon the
    median pairs / control depth"""
    psv = load_psv()
    sites, exons, share = collections.defaultdict(list), collections.defaultdict(list), collections.defaultdict(list)
    for m in ms:
        if not m["norm"]:
            continue
        for k, (g, p, _o) in m["sites"].items():
            sites[k].append(g / m["norm"])
        for e, n in m["exons"].items():
            exons[e].append(n / m["norm"])
        for gene in GENES:
            keys = [f"{p}:{g}:{q}" for ge, _e, p, g, q in psv if ge == gene]
            gp = sum(m["sites"].get(k, [0, 0, 0])[0] for k in keys)
            pp = sum(m["sites"].get(k, [0, 0, 0])[1] for k in keys)
            if gp + pp:
                share[gene].append(gp / (gp + pp))
    return {"n": sum(1 for m in ms if m["norm"]),
            "sites": {k: (statistics.median(v), 0) for k, v in sites.items()},
            "exons": {e: statistics.median(v) for e, v in exons.items()},
            "share": {g: statistics.median(v) for g, v in share.items()}}


def write_kit(path, kit):
    with open(path, "w") as f:
        f.write(f"#wes_strc kit reference {VERSION}\nexomes\t{kit['n']}\t\n")
        for g, v in sorted(kit["share"].items()):
            f.write(f"share\t{g}\t{v:.4f}\n")
        for k, (v, _x) in sorted(kit["sites"].items()):
            f.write(f"site\t{k}\t{v:.4f}\n")
        for e, v in sorted(kit["exons"].items()):
            f.write(f"exon\t{e}\t{v:.4f}\n")


def load_kit(path):
    kit = {"n": 0, "sites": {}, "exons": {}, "share": {}}
    for line in open(path):
        if line.startswith("#"):
            continue
        t = line.rstrip("\n").split("\t")
        if t[0] == "exomes":
            kit["n"] = int(t[1])
        elif t[0] == "share":
            kit["share"][t[1]] = float(t[2])
        elif t[0] == "site":
            kit["sites"][t[1]] = (float(t[2]), 0)
        elif t[0] == "exon":
            kit["exons"][t[1]] = float(t[2])
    return kit


def write_tsv(path, res):
    psv = {f"{p}:{g}:{q}": (ge, ex) for ge, ex, p, g, q in load_psv()}
    with open(path, "w") as f:
        f.write("#gene\texon\tpos\tgene_base\tpseudogene_base\tgene_pairs\tpseudogene_pairs\tother_pairs\n")
        for k, (g, p, o) in sorted(res["_sites"].items(), key=lambda x: int(x[0].split(":")[0])):
            ge, ex = psv.get(k, ("", ""))
            pos, gb, pb = k.split(":")
            f.write(f"{ge}\t{ex}\t{pos}\t{gb}\t{pb}\t{g}\t{p}\t{o}\n")


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--version", action="version", version=VERSION)
    ap.add_argument("--bam")
    ap.add_argument("--reference")
    ap.add_argument("--kit-reference")
    ap.add_argument("--tsv")
    ap.add_argument("--json")
    ap.add_argument("--build-reference", metavar="KIT_TSV")
    ap.add_argument("bams", nargs="*")
    a = ap.parse_args(argv)
    if a.build_reference:
        if len(a.bams) < MIN_KIT:
            print(f"warning: {len(a.bams)} exomes; at least {MIN_KIT} are needed for copies to be called",
                  file=sys.stderr)
        write_kit(a.build_reference, reference_from([measure(b, a.reference) for b in a.bams]))
        return
    if not (a.bam and a.json):
        ap.error("--bam and --json are needed (or --build-reference)")
    res = analyse(a.bam, a.reference, load_kit(a.kit_reference) if a.kit_reference else None)
    if a.tsv:
        write_tsv(a.tsv, res)
    del res["_sites"]
    with open(a.json, "w") as f:
        json.dump(res, f, indent=1)
    print(res["status"])


if __name__ == "__main__":
    main()
