#!/usr/bin/env python3
"""NCF1 c.75_76delGT (chronic granulomatous disease) from an exome, read together with the pseudogenes NCF1B and NCF1C.

NCF1 (p47-phox) and its two pseudogenes NCF1B and NCF1C (in the Williams-Beuren repeats of chromosome 7, NCF1C 1.5 Mb
to the left, NCF1B 0.4 Mb to the right) are 98-99 % identical. The pseudogenes carry a GT deletion at the start of
exon 2 (c.75_76delGT, p.Tyr26fs). Most autosomal recessive chronic granulomatous disease (about a quarter of all CGD)
is that deletion in NCF1 on both chromosomes, put there by recombination with a pseudogene. Normally 2 of the 6 copies
(NCF1 on both chromosomes) have the GT and 4 lack it; a carrier has 1, an affected person none. Reads of exon 2 get
mapping quality 0, so the variant caller does not see the deletion.

Method: every read of the three copies (all mapping qualities; no duplicate, secondary, supplementary or failed
reads) is realigned with minimap2 to NCF1 alone (data/ncf1_block.fa, GRCh38 chr7:74,770,001-74,792,000). At each
place where a pseudogene differs (data/ncf1_sites.tsv: the sequence between two identical anchor bases, in the coding
exons +- 20 bp) the read pairs with NCF1's sequence and with a pseudogene's are counted. With a kit reference
(--kit-reference, built with --build-reference from >= MIN_KIT of the laboratory's exomes of the same capture kit),
the copies with the GT at the c.75_76 site are estimated:
  depth   2 x the GT read pairs / the median depth of control exons / the kit's value
  share   2 x the share of GT pairs / the kit's share
  mean    the mean of the two
Two is normal, one a carrier, none consistent with NCF1 CGD. A pseudogene that carries the GT (a reverse conversion)
counts as a GT copy, so a person with the deletion on both NCF1 copies and such a pseudogene looks like a carrier. A
screen, not a diagnosis: METHOD and CUT_ONE were chosen on the tuning half of 1000 Genomes exomes with
phased-assembly truth (README section 7).

    wes_ncf1.py --bam s.bam [--reference ref.fa] [--kit-reference kit.tsv] --tsv sites.tsv --json summary.json
    wes_ncf1.py --build-reference kit.tsv [--reference ref.fa] a.bam b.bam ...
"""
import argparse
import collections
import json
import math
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
BLOCK_FA = os.path.join(DATA, "ncf1_block.fa")
EXONS = os.path.join(DATA, "ncf1_exons.tsv")
SITES = os.path.join(DATA, "ncf1_sites.tsv")
CONTROLS = os.path.join(DATA, "control_exons.bed")
CHROM = "7"
BLOCK_START = 74770001                # GRCh38 position of the block's first base
GENE_LOCUS = (74770001, 74792000)     # NCF1 (the block)
PSEUDO_LOCI = {"NCF1C": (73216606, 73238631), "NCF1B": (75153933, 75176052)}   # minimap2 asm20, the block to chr7
DISEASE = "c.75_76delGT"
FLAG_EXCLUDE = 0xF04
SPLICE = 20
MIN_KIT = 20
# chosen on the tuning half of the 1000 Genomes panel (tests/ncf1_eval.py, README section 7)
CUT_NONE = 0.5                        # CUT_NONE and CUT_EXTRA are fixed, not tuned
CUT_EXTRA = 2.5
METHOD = "share"
CUT_ONE = 1.4                         # GT copies below this: one (carrier); below CUT_NONE: none
MIN_PAIRS = 10                        # read pairs at the c.75_76 site for an estimate, and at least needed_pairs()
Z_NOISE = 2.33                        # needed_pairs: a normal person or a carrier on the wrong side by chance < 1 %
CIGAR = re.compile(r"(\d+)([MIDNSHP=X])")


def load_block(path=BLOCK_FA):
    return "".join(l.strip() for l in open(path) if not l.startswith(">")).upper()


def load_exons(path=EXONS):
    """[(exon name, first, last)] coding exons, GRCh38 1-based inclusive"""
    out = []
    for line in open(path):
        if not line.startswith("#"):
            t = line.rstrip("\n").split("\t")
            out.append((t[0], int(t[1]), int(t[2])))
    return out


def load_sites(path=SITES):
    """[{"id", "exon", "left", "right", "gene", "pseudo": [...], "copies", "name"}]: anchors are GRCh38 positions of
    identical bases; the alleles are the sequence strictly between them"""
    out = []
    for line in open(path):
        if not line.startswith("#"):
            t = line.rstrip("\n").split("\t")
            out.append({"id": f"{t[1]}-{t[2]}", "exon": t[0], "left": int(t[1]), "right": int(t[2]),
                        "gene": "" if t[3] == "-" else t[3], "pseudo": ["" if x == "-" else x for x in t[4].split(",")],
                        "copies": t[5], "name": t[6] if len(t) > 6 else ""})
    return out


def disease_site(sites):
    return next(s for s in sites if s["name"] == DISEASE)


def ref_to_query(pos0, cigar, want):
    """{block index: query index} for the wanted indices aligned to a read base"""
    out, r, q = {}, pos0, 0
    for n, op in CIGAR.findall(cigar):
        n = int(n)
        if op in "M=X":
            for w in want:
                if r <= w < r + n:
                    out[w] = q + w - r
            r += n
            q += n
        elif op in "IS":
            q += n
        elif op in "DN":
            r += n
    return out


def collect(bam, reference, pfx, fq):
    """the reads of the three copies as FASTQ (name~mate) for realignment; returns their number"""
    regs = [f"{pfx}{CHROM}:{a}-{b}" for a, b in [GENE_LOCUS] + list(PSEUDO_LOCI.values())]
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


def allele_of(site, between):
    return "gene" if between == site["gene"] else "pseudo" if between in site["pseudo"] else "other"


def pileup(sam, exons, sites):
    """read pairs per coding exon, and [NCF1 sequence, pseudogene sequence, other] read pairs at each site"""
    spans = [(ex, s - BLOCK_START, e - BLOCK_START) for ex, s, e in exons]
    calls = collections.defaultdict(dict)       # site id -> {fragment: allele, None when the mates disagree}
    frag_exons = collections.defaultdict(set)
    want = sorted({x for s in sites for x in (s["left"] - BLOCK_START, s["right"] - BLOCK_START)})
    for line in sam.splitlines():
        if line.startswith("@"):
            continue
        t = line.split("\t", 11)
        if int(t[1]) & 0x904 or t[5] == "*":
            continue
        name, pos0, cig, seq = t[0].split("~")[0], int(t[3]) - 1, t[5], t[9]
        span = sum(int(n) for n, op in CIGAR.findall(cig) if op in "MDN=X")
        for ex, s, e in spans:
            if pos0 <= e and pos0 + span - 1 >= s:
                frag_exons[ex].add(name)
        near = [w for w in want if pos0 <= w < pos0 + span]
        if not near:
            continue
        m = ref_to_query(pos0, cig, near)
        for s in sites:
            a, b = s["left"] - BLOCK_START, s["right"] - BLOCK_START
            if a in m and b in m:
                x = allele_of(s, seq[m[a] + 1:m[b]])
                d = calls[s["id"]]
                d[name] = None if name in d and d[name] != x else x
    out = {}
    for s in sites:
        c = collections.Counter(x for x in calls.get(s["id"], {}).values() if x)
        out[s["id"]] = [c["gene"], c["pseudo"], c["other"]]
    return {"sites": out, "exons": {ex: len(frag_exons.get(ex, ())) for ex, _s, _e in spans}}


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
    with tempfile.TemporaryDirectory(prefix="ncf1") as d:
        fq = os.path.join(d, "r.fq")
        n = collect(bam, reference, pfx, fq)
        sam = realign(fq, threads) if n else ""
    m = pileup(sam, load_exons(), load_sites())
    m["reads"] = n
    m["norm"] = control_depth(bam, reference, pfx)
    return m


def estimates(m, kit, sites=None):
    """GT copies at the c.75_76 site: {"pairs", "gt_pairs", "share", "depth", "share_copies", "mean"}"""
    s = disease_site(sites or load_sites())
    g, p, _o = m["sites"].get(s["id"], [0, 0, 0])
    r = {"pairs": g + p, "gt_pairs": g, "share": round(g / (g + p), 3) if g + p else None,
         "depth": None, "share_copies": None, "mean": None}
    if kit and m["norm"] and g + p:
        kg, ks = kit["site"].get(s["id"], 0), kit["share"]
        r["kit_share"] = ks
        r["pairs_needed"] = max(MIN_PAIRS, needed_pairs(ks))
        r["depth"] = round(2 * g / m["norm"] / kg, 2) if kg else None
        r["share_copies"] = round(2 * (g / (g + p)) / ks, 2) if ks else None
        if r["depth"] is not None and r["share_copies"] is not None:
            r["mean"] = round((r["depth"] + r["share_copies"]) / 2, 2)
    return r


def needed_pairs(kit_share, cut_one=None):
    """read pairs at the site for the share estimate to put a person with two GT copies above cut_one, and a carrier
    (one GT copy) below it, each with probability 1 - 1 % (binomial noise of the share of GT pairs; README section 7:
    added after the tuning, which could not test it, because the GIAB exomes have 40-70 pairs)"""
    cut_one = CUT_ONE if cut_one is None else cut_one
    if not kit_share or not 0 < kit_share < 1:
        return 0
    need = 0
    for p, margin in ((kit_share, 2 - cut_one), (kit_share / 2, cut_one - 1)):
        sd_one_pair = 2 * math.sqrt(p * (1 - p)) / kit_share       # in copies, for one read pair
        need = max(need, math.ceil((Z_NOISE * sd_one_pair / margin) ** 2))
    return need


def call(est, method=None, cut_one=None, cut_none=None, cut_extra=None, min_pairs=None):
    """GT copies as a call: "0", "1", "2", "3+", or None when not assessable"""
    method = METHOD if method is None else method
    cut_one = CUT_ONE if cut_one is None else cut_one
    cut_none = CUT_NONE if cut_none is None else cut_none
    cut_extra = CUT_EXTRA if cut_extra is None else cut_extra
    min_pairs = MIN_PAIRS if min_pairs is None else min_pairs
    v = est.get({"share": "share_copies"}.get(method, method))
    if v is None or est["pairs"] < max(min_pairs, needed_pairs(est.get("kit_share"), cut_one)):
        return None
    return "0" if v < cut_none else "1" if v < cut_one else "3+" if v > cut_extra else "2"


STATUS = {"0": "no copy with the GT: consistent with NCF1 c.75_76delGT on both chromosomes (chronic granulomatous "
               "disease)",
          "1": "one copy with the GT: carrier of NCF1 c.75_76delGT",
          "2": "two copies with the GT (normal)",
          "3+": "three or more copies with the GT (a pseudogene carrying the GT; not a carrier sign)"}


def analyse(bam, reference=None, kit=None):
    t0 = time.time()
    m = measure(bam, reference)
    n_kit = kit["n"] if kit else 0
    ok = bool(kit) and n_kit >= MIN_KIT
    est = estimates(m, kit)
    c = call(est) if ok else None
    why = ("no kit reference" if not kit else f"kit reference of {n_kit} exomes; {MIN_KIT} needed" if not ok
           else f"too few read pairs at the c.75_76 site ({est['pairs']}; {est.get('pairs_needed', MIN_PAIRS)} "
                 "needed for the kit's GT share)")
    status = f"NCF1: {STATUS[c]}" if c else f"NCF1 c.75_76delGT not assessed ({why})"
    return {"tool": "wes_ncf1", "version": VERSION, "gene": "NCF1", "paralogs": list(PSEUDO_LOCI),
            "variant": f"NCF1 {DISEASE} (p.Tyr26fs)", "reads_realigned": m["reads"],
            "control_depth": round(m["norm"], 1),
            "calibrated": bool(kit), "kit_exomes": n_kit,
            "settings": {"method": METHOD, "cut_one": CUT_ONE, "cut_none": CUT_NONE, "cut_extra": CUT_EXTRA,
                         "min_pairs": MIN_PAIRS, "z_noise": Z_NOISE},
            "gt_copies": dict(est, copies=c, assessed=c is not None), "pairs_per_exon": m["exons"],
            "status": status, "seconds": round(time.time() - t0, 1), "_sites": m["sites"]}


def reference_from(ms):
    s = disease_site(load_sites())
    site, share = [], []
    for m in ms:
        g, p, _o = m["sites"].get(s["id"], [0, 0, 0])
        if m["norm"] and g + p:
            site.append(g / m["norm"])
            share.append(g / (g + p))
    return {"n": sum(1 for m in ms if m["norm"]), "site": {s["id"]: statistics.median(site) if site else 0.0},
            "share": statistics.median(share) if share else 0.0}


def write_kit(path, kit):
    with open(path, "w") as f:
        f.write(f"#wes_ncf1 kit reference {VERSION}\nexomes\t{kit['n']}\t\nshare\tc.75_76\t{kit['share']:.4f}\n")
        for k, v in sorted(kit["site"].items()):
            f.write(f"site\t{k}\t{v:.4f}\n")


def load_kit(path):
    kit = {"n": 0, "site": {}, "share": 0.0}
    for line in open(path):
        if line.startswith("#"):
            continue
        t = line.rstrip("\n").split("\t")
        if t[0] == "exomes":
            kit["n"] = int(t[1])
        elif t[0] == "share":
            kit["share"] = float(t[2])
        elif t[0] == "site":
            kit["site"][t[1]] = float(t[2])
    return kit


def write_tsv(path, res):
    with open(path, "w") as f:
        f.write("#exon\tleft_anchor\tright_anchor\tNCF1_sequence\tpseudogene_sequence\tvariant\tNCF1_pairs\t"
                "pseudogene_pairs\tother_pairs\n")
        for s in load_sites():
            g, p, o = res["_sites"].get(s["id"], [0, 0, 0])
            ps = ",".join(x or "-" for x in s["pseudo"])
            f.write(f"{s['exon']}\t{s['left']}\t{s['right']}\t{s['gene'] or '-'}\t{ps}"
                    f"\t{s['name']}\t{g}\t{p}\t{o}\n")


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
