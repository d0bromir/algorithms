#!/usr/bin/env python3
"""PMS2 exons 11-15 (Lynch syndrome) from an exome: variants and exon deletions where PMS2CL makes the reads
ambiguous.

PMS2CL, 0.7 Mb away and inverted, is a copy of PMS2's last 19 kb (exons 9 and 11-15, 98 % identical, 99-100 % in
exons 12-15). Most reads of exons 12-15 get mapping quality 0 or land on PMS2CL, so the variant caller (FreeBayes,
mapping quality >= 30) does not see them, and a PMS2 variant can be misplaced on PMS2CL.
Method: every read of both loci (all mapping qualities; no duplicate, secondary, supplementary or failed reads) is
realigned with minimap2 to the PMS2 block alone (data/pms2_block.fa, GRCh38 chr7:5,970,001-5,990,000), so reads of
the four copies (two PMS2, two PMS2CL) pile up on PMS2's coordinates. Bases with quality >= 20 and indels
(left-aligned) are counted per read pair over the coding exons 11-15 +- 20 bp. The positions where PMS2CL's own
sequence differs from PMS2 (data/pms2_psv.tsv) are not variants. A variant on one of the four copies is seen in
about a quarter of the pairs; it is called at >= AF_CUT of the pairs and >= MIN_ALT pairs. Whether it lies in PMS2 or
in PMS2CL is not known from an exome (the share of its reads placed on PMS2 is shown as a hint only): every call
needs long-range PCR or a PMS2-specific assay before it is used.
Exon copies (with a kit reference, --kit-reference, built with --build-reference from >= 20 of the laboratory's
exomes of the same capture kit): read pairs on each exon after realignment / the median depth of the control exons
(data/control_exons.bed) / the kit's value, x 4, summed over runs of neighbouring exons. Four copies is normal; a run
below DEL_CUT copies and >= DEL_Z of the kit's standard deviations below 4 is called: an exon lost on one
chromosome of PMS2 or of PMS2CL (not told apart).
AF_CUT, MIN_ALT, DEL_CUT and DEL_Z were chosen on the tuning half of 1000 Genomes exomes with phased-assembly truth
(README section 7). A screen, not a diagnosis.

    wes_pms2.py --bam s.bam [--reference ref.fa] [--kit-reference kit.tsv] [--clinvar clinvar.vcf.gz]
        --tsv calls.tsv --json summary.json
    wes_pms2.py --build-reference kit.tsv [--reference ref.fa] a.bam b.bam ...
"""
import argparse
import collections
import gzip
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
BLOCK_FA = os.path.join(DATA, "pms2_block.fa")
EXONS = os.path.join(DATA, "pms2_exons.tsv")
PSV = os.path.join(DATA, "pms2_psv.tsv")
CONTROLS = os.path.join(DATA, "control_exons.bed")
CHROM = "7"
BLOCK_START = 5970001                 # GRCh38 position of the block's first base
PMS2_LOCUS = (5970001, 5990000)       # the block itself
PMS2CL_LOCUS = (6735645, 6754792)     # its copy (minimap2 asm20 of the block to GRCh38, inverted)
FLAG_EXCLUDE = 0xF04                  # unmapped, secondary, failed, duplicate, supplementary
SPLICE = 20                           # bp of intron either side of each coding exon
MIN_BQ = 20
HIGH_MAPQ = 30                        # what FreeBayes in the workflow keeps
COPIES = 4                            # PMS2 and PMS2CL, both chromosomes
# chosen on the tuning half of the 1000 Genomes panel (tests/pms2_eval.py, README section 7)
AF_CUT = 0.10
MIN_ALT = 2
DEL_CUT = 3.4
DEL_Z = 3.5                           # and this many of the kit's standard deviations below 4
MIN_SD = 0.1
MIN_KIT = 20
CIGAR = re.compile(r"(\d+)([MIDNSHP=X])")


def load_block(path=BLOCK_FA):
    return "".join(l.strip() for l in open(path) if not l.startswith(">")).upper()


def load_exons(path=EXONS):
    """[(name, first, last)] coding exons, GRCh38 1-based inclusive"""
    out = []
    for line in open(path):
        if not line.startswith("#"):
            t = line.rstrip("\n").split("\t")
            out.append((t[0], int(t[1]), int(t[2])))
    return out


def load_psv(path=PSV):
    out = set()
    for line in open(path):
        if not line.startswith("#"):
            p, r, a = line.split()[:3]
            out.add((int(p), r, a))
    return out


def targets(exons):
    return [(n, s - SPLICE, e + SPLICE) for n, s, e in exons]


def in_targets(pos, tg):
    return any(s <= pos <= e for _n, s, e in tg)


def normalize(block, i, ref, alt):
    """left-align an indel given at block index i (VCF style, anchor base first); returns (index, ref, alt)"""
    if len(ref) == len(alt):
        return i, ref, alt
    if len(ref) > len(alt):      # deletion of block[i+1 : i+len(ref)]
        L = len(ref) - len(alt)
        p = i + 1
        while p > 1 and block[p - 1] == block[p + L - 1]:
            p -= 1
        return p - 1, block[p - 1:p + L], block[p - 1]
    ins = alt[1:]                # insertion after block[i]
    p = i + 1
    while p > 1 and block[p - 1] == ins[-1]:
        ins = ins[-1] + ins[:-1]
        p -= 1
    return p - 1, block[p - 1], block[p - 1] + ins


def read_events(block, pos0, cigar, seq, qual, lo, hi):
    """the read's view of block indices lo..hi: (covered (first, last), {index: base}, [indel keys]); bases need
    quality >= MIN_BQ; indel keys are (index, ref, alt), left-aligned"""
    bases, indels = {}, []
    r, q = pos0, 0
    ops = [(int(n), op) for n, op in CIGAR.findall(cigar)]
    first = None
    last = pos0 - 1
    for k, (n, op) in enumerate(ops):
        if op in "M=X":
            for j in range(n):
                if lo <= r + j <= hi and (qual is None or ord(qual[q + j]) - 33 >= MIN_BQ):
                    bases[r + j] = seq[q + j]
            first = r if first is None else first
            r += n
            q += n
            last = r - 1
        elif op == "I":
            if 0 < r <= len(block) and k > 0:
                i, rf, al = normalize(block, r - 1, block[r - 1], block[r - 1] + seq[q:q + n])
                indels.append((i, rf, al))
            q += n
        elif op in "DN":
            if op == "D" and r > 0:
                i, rf, al = normalize(block, r - 1, block[r - 1:r + n], block[r - 1])
                indels.append((i, rf, al))
            r += n
            last = r - 1
        elif op == "S":
            q += n
    return (pos0 if first is None else first, last), bases, indels


def collect(bam, reference, pfx, fq):
    """write the reads of both loci to a FASTQ (name~mate~origin) for realignment; returns their number"""
    regs = [f"{pfx}{CHROM}:{PMS2_LOCUS[0]}-{PMS2_LOCUS[1]}", f"{pfx}{CHROM}:{PMS2CL_LOCUS[0]}-{PMS2CL_LOCUS[1]}"]
    cmd = ["samtools", "view", "-F", str(FLAG_EXCLUDE)] + (["-T", reference] if reference else []) + [bam] + regs
    res = subprocess.run(cmd, capture_output=True, text=True)
    if res.returncode:
        sys.exit(res.stderr)
    n = 0
    seen = set()
    with open(fq, "w") as f:
        for line in res.stdout.splitlines():
            t = line.split("\t", 11)
            flag, pos, mapq = int(t[1]), int(t[3]), int(t[4])
            mate = "2" if flag & 0x80 else "1"
            key = (t[0], mate)
            if key in seen or t[9] == "*":
                continue
            seen.add(key)
            origin = "P" if pos <= PMS2_LOCUS[1] + 1000 else "C"
            qual = t[10] if t[10] != "*" else "I" * len(t[9])
            f.write(f"@{t[0]}~{mate}~{origin}{mapq}\n{t[9]}\n+\n{qual}\n")
            n += 1
    return n


def realign(fq, threads=2):
    res = subprocess.run(["minimap2", "-ax", "sr", "--secondary=no", "-t", str(threads), BLOCK_FA, fq],
                         capture_output=True, text=True)
    if res.returncode:
        sys.exit(res.stderr)
    return res.stdout


def pileup(sam, block, exons):
    """counts per read pair over the targets: depth, bases, indels; exon pairs by original placement"""
    tg = targets(exons)
    lo = min(s for _n, s, _e in tg) - BLOCK_START
    hi = max(e for _n, _s, e in tg) - BLOCK_START
    base = collections.defaultdict(dict)        # index -> {fragment: base or None when the mates disagree}
    cover = collections.defaultdict(set)        # index -> fragments
    indel = collections.defaultdict(set)        # key -> fragments
    origin = collections.defaultdict(set)       # fragment -> {"P30", "C30", "P", "C"}
    for line in sam.splitlines():
        if line.startswith("@"):
            continue
        t = line.split("\t", 11)
        flag = int(t[1])
        if flag & 0x904 or t[5] == "*":
            continue
        name, _mate, org = t[0].split("~")
        side, mq = org[0], int(org[1:])
        origin[name].add(side + ("30" if mq >= HIGH_MAPQ else ""))
        pos0 = int(t[3]) - 1
        (a, b), bases, ind = read_events(block, pos0, t[5], t[9], t[10] if t[10] != "*" else None, lo, hi)
        for i in range(max(a, lo), min(b, hi) + 1):
            cover[i].add(name)
        for i, x in bases.items():
            d = base[i]
            if name in d and d[name] != x:
                d[name] = None
            else:
                d[name] = x
        for k in ind:
            if lo <= k[0] <= hi:
                indel[k].add(name)
    pos = {}
    for i in sorted(cover):
        p = BLOCK_START + i
        if not in_targets(p, tg):
            continue
        c = collections.Counter(x for x in base[i].values() if x)
        pos[str(p)] = {"n": len(cover[i]), "ref": c.get(block[i], 0),
                       "alt": {k: v for k, v in c.items() if k != block[i]}}
    ind = {}
    for (i, r, a), fr in indel.items():
        p = BLOCK_START + i
        if in_targets(p, tg) or in_targets(p + 1, tg):
            ind[f"{p}:{r}:{a}"] = len(fr)
    # where the reads of each allele came from (a hint only)
    alt_origin = {}
    for i, d in base.items():
        p = BLOCK_START + i
        if str(p) not in pos:
            continue
        for b2 in set(x for x in d.values() if x and x != block[i]):
            fr = [f for f, x in d.items() if x == b2]
            if len(fr) >= 2:
                alt_origin[f"{p}:{block[i]}:{b2}"] = placed(fr, origin)
    for (i, r, a), fr in indel.items():
        k = f"{BLOCK_START + i}:{r}:{a}"
        if k in ind and len(fr) >= 2:
            alt_origin[k] = placed(fr, origin)
    ex = {}
    for name, s, e in exons:
        frs = set()
        for i in range(s - BLOCK_START, e - BLOCK_START + 1):
            frs |= cover.get(i, set())
        cls = collections.Counter("P" if "P30" in origin[f] else "C" if "C30" in origin[f] else "L" for f in frs)
        ex[name] = {"P": cls["P"], "C": cls["C"], "L": cls["L"]}
    return {"pos": pos, "indel": ind, "alt_origin": alt_origin, "exons": ex}


def placed(fragments, origin):
    """[read pairs with a read placed on PMS2, on PMS2CL only]"""
    p = sum(1 for f in fragments if any(o.startswith("P") for o in origin[f]))
    return [p, len(fragments) - p]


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
    vals = []
    for line in res.stdout.splitlines():
        c, s, e, tot = line.split("\t")[:4]
        vals.append(int(tot) / max(1, int(e) - int(s)))
    return statistics.median(vals) if vals else 0.0


def measure(bam, reference=None, threads=2):
    pfx = prefix_of(bam, reference)
    block, exons = load_block(), load_exons()
    with tempfile.TemporaryDirectory(prefix="pms2") as d:
        fq = os.path.join(d, "r.fq")
        n = collect(bam, reference, pfx, fq)
        sam = realign(fq, threads) if n else ""
    m = pileup(sam, block, exons)
    m["reads"] = n
    m["norm"] = control_depth(bam, reference, pfx)
    return m


def variants(m, af_cut=None, min_alt=None, psv=None):
    """called variants: [{"key", "pos", "ref", "alt", "alt_pairs", "depth", "af"}]"""
    af_cut = AF_CUT if af_cut is None else af_cut
    min_alt = MIN_ALT if min_alt is None else min_alt
    psv = load_psv() if psv is None else psv
    block = load_block()
    cand = []
    for p, c in m["pos"].items():
        tot = c["ref"] + sum(c["alt"].values())
        for b, n in c["alt"].items():
            cand.append((int(p), block[int(p) - BLOCK_START], b, n, tot))
    for k, n in m["indel"].items():
        p, r, a = k.split(":")
        cand.append((int(p), r, a, n, m["pos"].get(p, {}).get("n", 0)))
    calls = []
    for p, r, a, n, tot in cand:
        if n < min_alt or not tot or n / tot < af_cut or (p, r, a) in psv:
            continue
        calls.append({"key": f"{p}:{r}:{a}", "pos": p, "ref": r, "alt": a, "alt_pairs": n, "depth": tot,
                      "af": round(n / tot, 3)})
    return calls


def exon_copies(m, kit):
    """pooled copies (PMS2 + PMS2CL) per exon against the kit, or {} without one"""
    if not kit or not m["norm"]:
        return {}
    out = {}
    for ex, c in m["exons"].items():
        v = kit["exons"].get(ex)
        if v:
            out[ex] = round(COPIES * (c["P"] + c["C"] + c["L"]) / m["norm"] / v, 2)
    return out


def run_copies(m, kit):
    """pooled copies of every run of neighbouring exons (their read pairs summed): {(exon, ...): copies}"""
    if not kit or not m["norm"]:
        return {}
    exs = sorted((e for e in m["exons"] if kit["exons"].get(e)), key=lambda x: -int(x.split()[-1]))
    out = {}
    for i in range(len(exs)):
        for j in range(i, len(exs)):
            run = tuple(exs[i:j + 1])
            obs = sum(sum(m["exons"][e].values()) for e in run)
            exp = sum(kit["exons"][e] for e in run)
            out[run] = COPIES * obs / m["norm"] / exp
    return out


def exon_calls(m, kit, cut=None, z=None):
    """the run of neighbouring exons that is lowest against the kit's spread for it, when its copies are below
    the cut and at least z of the kit's standard deviations below 4: [{"exons": [...], "copies": x, "z": z}] or []"""
    cut = DEL_CUT if cut is None else cut
    z = DEL_Z if z is None else z
    low = []
    for r, v in run_copies(m, kit).items():
        sd = max(kit["runs"].get(",".join(r), 0.0), MIN_SD)
        zz = (v - COPIES) / sd
        if v < cut and zz <= -z:
            low.append((zz, r, v))
    if not low:
        return []
    zz, r, v = min(low)
    return [{"exons": list(r), "copies": round(v, 2), "z": round(zz, 1)}]


def run_spread(ms, exons_kit):
    """robust standard deviation (1.4826 x MAD) of each run's copies over the kit's exomes"""
    vals = collections.defaultdict(list)
    kit = {"exons": exons_kit, "runs": {}}
    for m in ms:
        for r, v in run_copies(m, kit).items():
            vals[",".join(r)].append(v)
    out = {}
    for r, v in vals.items():
        med = statistics.median(v)
        out[r] = 1.4826 * statistics.median(abs(x - med) for x in v)
    return out


def opener(path):
    with open(path, "rb") as f:
        gz = f.read(2) == b"\x1f\x8b"
    return gzip.open(path, "rt") if gz else open(path)


def clinvar_lookup(path, keys):
    """(pos, ref, alt) -> {CLNSIG, CLNREVSTAT, CLNDN, id} for the wanted variants (chromosome 7 records only)"""
    out = {}
    if not path or not keys:
        return out
    want = {(p, r, a) for p, r, a in keys}
    lo, hi = PMS2_LOCUS
    seen7 = False
    with opener(path) as f:
        for line in f:
            if line[0] == "#":
                continue
            c = line[:line.index("\t")]
            if c not in ("7", "chr7"):
                if seen7:
                    break
                continue
            seen7 = True
            t = line.rstrip("\r\n").split("\t", 8)
            p = int(t[1])
            if p < lo or p > hi:
                continue
            for alt in t[4].split(","):
                if (p, t[3], alt) in want:
                    info = {}
                    for kv in t[7].split(";"):
                        k, _, v = kv.partition("=")
                        if k in ("CLNSIG", "CLNREVSTAT", "CLNDN", "CLNHGVS", "GENEINFO", "MC"):
                            info[k] = v
                    info["id"] = t[2]
                    out[(p, t[3], alt)] = info
    return out


def exon_of(pos, exons):
    for n, s, e in exons:
        if s - SPLICE <= pos <= e + SPLICE:
            where = "" if s <= pos <= e else " (splice region)"
            return n + where
    return ""


def analyse(bam, reference=None, kit=None, clinvar=None):
    t0 = time.time()
    m = measure(bam, reference)
    exons = load_exons()
    calls = variants(m)
    cv = clinvar_lookup(clinvar, [(c["pos"], c["ref"], c["alt"]) for c in calls])
    n_kit = kit["n"] if kit else 0
    for c in calls:
        c["exon"] = exon_of(c["pos"], exons)
        o = m["alt_origin"].get(c["key"])
        c["placed_on_pms2"] = round(o[0] / sum(o), 2) if o and sum(o) else None
        x = cv.get((c["pos"], c["ref"], c["alt"]), {})
        c["clinvar"] = x.get("CLNSIG", "").replace("_", " ")
        c["clinvar_review"] = x.get("CLNREVSTAT", "").replace("_", " ")
        c["clinvar_condition"] = x.get("CLNDN", "").replace("_", " ").split("|")[0]
        c["clinvar_id"] = x.get("id", "")
        c["in_kit"] = f'{kit["variants"].get(c["key"], 0)} of {n_kit}' if kit else ""
        c["common_in_kit"] = bool(kit) and kit["variants"].get(c["key"], 0) >= max(2, 0.05 * n_kit)
        c["copies_with_it"] = round(COPIES * c["af"], 1)
    copies = exon_copies(m, kit)
    # a kit's spread needs MIN_KIT exomes: with fewer, exon copies are shown but no loss is called
    losses_called = bool(kit) and n_kit >= MIN_KIT
    dels = exon_calls(m, kit) if losses_called else []
    depth = {ex: sum(v.values()) for ex, v in m["exons"].items()}
    return {"tool": "wes_pms2", "version": VERSION, "gene": "PMS2", "paralog": "PMS2CL",
            "exons_assessed": [e[0] for e in exons], "reads_realigned": m["reads"], "control_depth": round(m["norm"], 1),
            "pairs_per_exon": depth, "calibrated": bool(kit), "kit_exomes": n_kit, "exon_losses_called": losses_called,
            "kit_warning": (f"the kit reference has {n_kit} exomes, fewer than the {MIN_KIT} needed to call exon "
                            "losses: exon copies are shown only") if kit and n_kit < MIN_KIT else "",
            "settings": {"af_cut": AF_CUT, "min_alt": MIN_ALT, "del_cut": DEL_CUT, "del_z": DEL_Z},
            "variants": calls, "exon_copies": copies, "exon_losses": dels,
            "status": status(calls, dels, losses_called, n_kit), "seconds": round(time.time() - t0, 1)}


def status(calls, dels, calibrated, n_kit=0):
    rare = [c for c in calls if not c["common_in_kit"]]
    path = [c for c in rare if "athogenic" in c["clinvar"] and "onflicting" not in c["clinvar"]]
    parts = []
    if path:
        parts.append(f"{len(path)} ClinVar pathogenic variant(s) in PMS2 or PMS2CL exons 11-15")
    elif rare:
        parts.append(f"{len(rare)} rare variant(s) in PMS2 or PMS2CL exons 11-15, none ClinVar pathogenic")
    else:
        parts.append("no rare variant in PMS2 or PMS2CL exons 11-15")
    if dels:
        parts.append("exon copies lowered: " + "; ".join(f'{", ".join(d["exons"])} ({d["copies"]} of 4)' for d in dels))
    elif calibrated:
        parts.append("exon copies normal")
    elif n_kit:
        parts.append(f"exon losses not called (kit reference of {n_kit} exomes; {MIN_KIT} needed)")
    else:
        parts.append("exon copies not assessed (no kit reference)")
    return "; ".join(parts)


def build_reference(path, bams, reference):
    ms = [measure(b, reference) for b in bams]
    write_kit(path, reference_from(ms))


def reference_from(ms, af_cut=None, min_alt=None):
    ex = collections.defaultdict(list)
    var = collections.Counter()
    for m in ms:
        if m["norm"]:
            for e, c in m["exons"].items():
                ex[e].append((c["P"] + c["C"] + c["L"]) / m["norm"])
        for c in variants(m, af_cut, min_alt):
            var[c["key"]] += 1
    exons = {e: statistics.median(v) for e, v in ex.items()}
    return {"n": len(ms), "exons": exons, "runs": run_spread([m for m in ms if m["norm"]], exons),
            "variants": dict(var)}


def write_kit(path, kit):
    with open(path, "w") as f:
        f.write(f"#wes_pms2 kit reference {VERSION}\nexomes\t{kit['n']}\t\n")
        for e, v in sorted(kit["exons"].items()):
            f.write(f"exon\t{e}\t{v:.4f}\n")
        for r, v in sorted(kit["runs"].items()):
            f.write(f"run\t{r}\t{v:.4f}\n")
        for k, v in sorted(kit["variants"].items()):
            f.write(f"variant\t{k}\t{v}\n")


def load_kit(path):
    kit = {"n": 0, "exons": {}, "runs": {}, "variants": {}}
    for line in open(path):
        if line.startswith("#"):
            continue
        t = line.rstrip("\n").split("\t")
        if t[0] == "exomes":
            kit["n"] = int(t[1])
        elif t[0] == "exon":
            kit["exons"][t[1]] = float(t[2])
        elif t[0] == "run":
            kit["runs"][t[1]] = float(t[2])
        elif t[0] == "variant":
            kit["variants"][t[1]] = int(t[2])
    return kit


def write_tsv(path, out):
    cols = ["pos", "ref", "alt", "exon", "alt_pairs", "depth", "af", "copies_with_it", "placed_on_pms2", "clinvar",
            "clinvar_review", "clinvar_condition", "clinvar_id", "in_kit", "common_in_kit"]
    with open(path, "w") as f:
        f.write("#chrom\t" + "\t".join(cols) + "\n")
        for c in out["variants"]:
            f.write(CHROM + "\t" + "\t".join("" if c.get(k) is None else str(c.get(k)) for k in cols) + "\n")


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--version", action="version", version=VERSION)
    ap.add_argument("--bam")
    ap.add_argument("--reference", help="FASTA, for CRAM input")
    ap.add_argument("--kit-reference")
    ap.add_argument("--clinvar")
    ap.add_argument("--tsv")
    ap.add_argument("--json")
    ap.add_argument("--build-reference", metavar="KIT_TSV")
    ap.add_argument("bams", nargs="*")
    a = ap.parse_args(argv)
    if a.build_reference:
        if len(a.bams) < MIN_KIT:  # allowed (a demonstration kit), but the summary says so
            print(f"warning: {len(a.bams)} exomes; at least {MIN_KIT} are recommended", file=sys.stderr)
        build_reference(a.build_reference, a.bams, a.reference)
        return
    if not (a.bam and a.tsv and a.json):
        ap.error("--bam, --tsv and --json are needed")
    kit = load_kit(a.kit_reference) if a.kit_reference else None
    out = analyse(a.bam, a.reference, kit, a.clinvar)
    write_tsv(a.tsv, out)
    json.dump(out, open(a.json, "w"), indent=1)
    print(out["status"])


if __name__ == "__main__":
    main()
