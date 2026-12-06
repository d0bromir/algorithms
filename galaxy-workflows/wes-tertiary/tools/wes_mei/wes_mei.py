#!/usr/bin/env python3
"""Mobile-element insertions (Alu, L1, SVA, HERV-K) in and next to coding exons, from the soft-clipped reads of an
exome BAM.

A new mobile-element copy splits the reads that cross its two junctions: the part of a read in the flank aligns to
the reference, the part in the element is soft-clipped. The tool collects reads clipped by at least --min-clip bases
near the capture targets, groups the clips by position and side, and names each group's element by the share of its
clipped bases covered by k-mers of the Dfam consensus sequences of the active human families (data/mei_consensus.fa,
CC0); the 3' junction of Alu, L1 and SVA insertions is often the element's poly(A) tail, which counts as support of
an insertion whose other junction names the element. Clips that match the reference next to them (an alignment
artefact) are dropped. A second pass over each candidate site counts the reads that span it unclipped (genotype),
the read pairs with a distant or unmapped mate next to it, and the target-site duplication between the two
junctions. Each call gets the canonical coding exons it lies in or near, gnomAD-SV v4.1 mobile-element insertions
of the same family within 100 bp (frequency), and optionally the number of the laboratory's other exomes with the
same call (kit reference).

    wes_mei.py --bam S.bam --targets targets.bed --exons cds.bed --tsv calls.tsv --json summary.json
               [--kit-reference kit.tsv] [--samtools samtools] [--threads 4]
    wes_mei.py --build-reference kit.tsv calls1.tsv calls2.tsv ...     (wes_mei TSVs of other exomes of the kit)
"""
import argparse
import bisect
import collections
import gzip
import json
import os
import re
import subprocess
import sys
import tempfile
import time

VERSION = "0.1.0"
HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data")
K = 13
# chosen on HG002 (README section 7); --param name=value overrides any of them
PARAMS = {"min_clip": 20, "min_bq": 20, "min_mapq": 20, "min_cover": 0.5, "min_clips": 2, "min_reads": 3, "min_element": 2, "min_af": 0.3,
          "hc_reads": 5,
          "pad": 300, "cluster": 5, "local_bp": 3000, "tsd_max": 40, "near_exon": 50, "kit_recurrent": 2, "common_af": 0.01}
CIGAR = re.compile(r"(\d+)([MIDNSHP=X])")


def opener(p):
    return gzip.open(p, "rt") if p.endswith(".gz") else open(p)


def revcomp(s):
    return s.translate(str.maketrans("ACGTN", "TGCAN"))[::-1]


def family_group(name):
    """Alu, L1, SVA or HERVK from a Dfam family name."""
    for g, pre in (("Alu", ("Alu",)), ("L1", ("L1",)), ("SVA", ("SVA",)), ("HERVK", ("HERVK", "LTR5"))):
        if name.startswith(pre):
            return g
    return None


def load_consensus(path):
    """{k-mer: group} over both strands of every consensus; a k-mer shared by two groups is dropped."""
    seqs, name = collections.defaultdict(list), None
    for line in opener(path):
        if line.startswith(">"):
            name = line[1:].split()[0]
        elif name:
            seqs[name].append(line.strip().upper())
    idx, clash = {}, set()
    for n, parts in seqs.items():
        g = family_group(n)
        if not g:
            continue
        s = "".join(parts)
        for t in (s, revcomp(s)):
            for i in range(len(t) - K + 1):
                k = t[i:i + K]
                if idx.get(k, g) != g:
                    clash.add(k)
                idx[k] = g
    for k in clash:
        del idx[k]
    return idx


def classify(seq, idx):
    """(group, share of the bases covered by that group's k-mers, poly(A/T) share) of one sequence."""
    seq = seq.upper()
    n = len(seq)
    if n < K:
        return None, 0.0, 0.0
    cov = collections.defaultdict(lambda: bytearray(n))
    for i in range(n - K + 1):
        g = idx.get(seq[i:i + K])
        if g:
            c = cov[g]
            c[i:i + K] = b"\x01" * K
    best, share = None, 0.0
    for g, c in cov.items():
        f = sum(c) / n
        if f > share:
            best, share = g, f
    pa = max(seq.count("A"), seq.count("T")) / n
    return best, share, pa


def is_polya(seq):
    """a clip that is (mostly) a poly(A) or poly(T) tail: at least 10 bases, >= 80 % one of them"""
    return len(seq) >= 10 and max(seq.count("A"), seq.count("T")) >= 0.8 * len(seq)


def load_bed(path, pad=0):
    out = collections.defaultdict(list)
    for line in opener(path):
        if not line.strip() or line.startswith(("#", "track", "browser")):
            continue
        t = line.rstrip("\n").split("\t")
        c = t[0][3:] if t[0].startswith("chr") else t[0]
        out[c].append((max(0, int(t[1]) - pad), int(t[2]) + pad) + tuple(t[3:4]))
    for c in out:
        out[c].sort()
    return out


def merged(bed):
    out = {}
    for c, v in bed.items():
        m = []
        for s, e, *_ in v:
            if m and s <= m[-1][1]:
                m[-1][1] = max(m[-1][1], e)
            else:
                m.append([s, e])
        out[c] = m
    return out


def near(m, c, pos):
    v = m.get(c, [])
    i = bisect.bisect_right(v, [pos, float("inf")]) - 1
    return i >= 0 and v[i][0] <= pos <= v[i][1]


def exon_context(exons, c, pos, near_bp):
    """(location, genes, exons) of a breakpoint: coding exon, within near_bp of one, or other."""
    hit, close = [], []
    for s, e, *g in exons.get(c, []):
        if s - near_bp > pos:
            break
        if s < pos <= e:
            hit.append(g[0] if g else "")
        elif s - near_bp < pos <= e + near_bp:
            close.append(g[0] if g else "")
    if hit:
        return "coding exon", sorted(set(hit))
    if close:
        return f"within {near_bp} bp of a coding exon", sorted(set(close))
    return "other", []


def load_gnomad(path):
    """{chrom: [(pos, group, af)]} of gnomAD-SV mobile-element insertions"""
    out = collections.defaultdict(list)
    if not path or not os.path.exists(path):
        return out
    for line in opener(path):
        if line.startswith("#"):
            continue
        t = line.rstrip("\n").split("\t")
        if not t[3].startswith("INS:ME:"):
            continue
        g = {"ALU": "Alu", "LINE1": "L1", "SVA": "SVA", "HERVK": "HERVK"}.get(t[3].split(":")[2])
        out[t[0]].append((int(t[1]), g, float(t[5]) if t[5] not in ("", ".", "NA") else None))
    for c in out:
        out[c].sort()
    return out


def gnomad_af(gn, c, pos, group, win=100):
    v = gn.get(c, [])
    i = bisect.bisect_left(v, (pos - win,))
    best = None
    while i < len(v) and v[i][0] <= pos + win:
        if v[i][1] == group and v[i][2] is not None:
            best = max(best or 0.0, v[i][2])
        i += 1
    return best


def load_kit(path):
    out = collections.defaultdict(list)
    if not path:
        return out, 0
    n = 0
    for line in opener(path):
        if line.startswith("#"):
            m = re.search(r"(\d+) exomes", line)
            n = int(m.group(1)) if m else n
            continue
        c, p, g, k = line.rstrip("\n").split("\t")[:4]
        out[c].append((int(p), g, int(k)))
    for c in out:
        out[c].sort()
    return out, n


def kit_count(kit, c, pos, group, win=50):
    v = kit.get(c, [])
    i = bisect.bisect_left(v, (pos - win,))
    best = 0
    while i < len(v) and v[i][0] <= pos + win:
        if v[i][1] == group:
            best = max(best, v[i][2])
        i += 1
    return best


def sam_lines(cmd):
    p = subprocess.Popen(cmd, stdout=subprocess.PIPE, text=True, bufsize=1 << 20)
    for line in p.stdout:
        yield line.split("\t", 11)
    if p.wait():
        raise SystemExit(f"{cmd[0]} failed: {' '.join(cmd)}")


def collect_clips(a, P, bedfile):
    """pass 1: {(chrom, side): [(breakpoint, clip sequence)]} of reads clipped by >= min_clip with good base quality;
    side R: the clip follows the aligned part (breakpoint after the alignment end), L: precedes it."""
    clips = collections.defaultdict(list)
    n = 0
    expr = f'cigar=~"([2-9][0-9]|[1-9][0-9][0-9]+)S"' if P["min_clip"] >= 20 else 'cigar=~"S"'
    cmd = [a.samtools, "view", "--no-PG", "-@", str(a.threads), "-F", "0xF04", "-q", str(P["min_mapq"]), "-M",
           "-L", bedfile, "-e", expr, a.bam]
    seen = set()
    for t in sam_lines(cmd):
        flag, c, pos, cig, seq, qual = int(t[1]), t[2], int(t[3]), t[5], t[9], t[10]
        key = (t[0], flag & 0xC0)
        if key in seen:  # -M with overlapping regions can return a read twice
            continue
        seen.add(key)
        ops = CIGAR.findall(cig)
        c = c[3:] if c.startswith("chr") else c
        n += 1
        if ops[0][1] == "S" and int(ops[0][0]) >= P["min_clip"]:
            L = int(ops[0][0])
            if sum(ord(q) - 33 for q in qual[:L]) / L >= P["min_bq"]:
                clips[(c, "L")].append((pos, seq[:L]))
        if ops[-1][1] == "S" and int(ops[-1][0]) >= P["min_clip"]:
            L = int(ops[-1][0])
            end = pos + sum(int(x) for x, o in ops if o in "MDN=X")
            if sum(ord(q) - 33 for q in qual[-L:]) / L >= P["min_bq"]:
                clips[(c, "R")].append((end, seq[-L:]))
    return clips, n


def clusters(clips, P):
    """[(chrom, side, breakpoint, [clip sequences])] of >= min_clips clips within `cluster` bp"""
    out = []
    for (c, side), v in clips.items():
        v.sort()
        grp = []
        for p, s in v + [(float("inf"), "")]:
            if grp and p - grp[0][0] > P["cluster"]:
                if len(grp) >= P["min_clips"]:
                    bp = collections.Counter(x for x, _ in grp).most_common(1)[0][0]
                    out.append((c, side, bp, [x for _, x in grp]))
                grp = []
            grp.append((p, s))
    return out


def faidx(samtools, ref, regions):
    """{region: sequence} for 'c:s-e' regions (1-based)"""
    if not regions or not ref:
        return {}
    with tempfile.NamedTemporaryFile("w", suffix=".txt", delete=False) as f:
        f.write("\n".join(regions) + "\n")
    out, cur = {}, None
    try:
        r = subprocess.run([samtools, "faidx", "--continue", ref, "-r", f.name], capture_output=True, text=True)
        for line in r.stdout.splitlines():
            if line.startswith(">"):
                cur = line[1:].strip()
                out[cur] = []
            elif cur:
                out[cur].append(line.strip().upper())
    finally:
        os.unlink(f.name)
    return {k: "".join(v) for k, v in out.items()}


def mismatch(a, b):
    n = min(len(a), len(b))
    return 1.0 if n == 0 else sum(1 for x, y in zip(a[:n], b[:n]) if x != y) / n


def name_clip(s, side, idx, P):
    """('polyA', group or None) of one clipped sequence: a poly(A/T) run next to the junction is the element's tail;
    what follows it (or the whole clip) is named by the consensus k-mers"""
    if is_polya(s):
        return True, None
    run = re.match(r"A{8,}|T{8,}", s if side == "R" else s[::-1])
    rest = s
    if run:
        n = run.end()
        rest = s[n:] if side == "R" else s[:len(s) - n]
    if len(rest) < K + 5:
        return bool(run), None
    g, share, _pa = classify(rest, idx)
    return bool(run), (g if g and share >= P["min_cover"] else None)


def junctions(cl, idx, ref_seq, P):
    """one junction per clip group whose clips name an element or are poly(A/T) tails; clips that match the reference
    next to the breakpoint (an alignment artefact) are not counted"""
    out = []
    for c, side, bp, seqs in cl:
        rs = ref_seq.get((c, side, bp), "")
        votes, polya, refl = collections.Counter(), 0, 0
        for s in seqs:
            if rs and mismatch(s[::-1] if side == "L" else s, rs[::-1] if side == "L" else rs) < 0.2:
                refl += 1
                continue
            pa, g = name_clip(s, side, idx, P)
            polya += pa
            if g:
                votes[g] += 1
        if refl > len(seqs) / 2 or not (votes or polya >= 2):
            continue
        out.append({"chrom": c, "side": side, "bp": bp, "votes": votes, "polya_reads": polya,
                    "clipped": len(seqs), "reference_like": refl, "seqs": seqs})
    return out


def drop_local(js, samtools, ref, pre, P):
    """junctions whose clips continue as reference sequence (their first 30-40 bases, exactly) within local_bp of the breakpoint (either strand) are a
    deletion, duplication or inversion nearby, not an inserted element: dropped when that is true of most clips"""
    if not ref or not js:
        return js
    W = P["local_bp"]
    reg = {id(j): f"{pre}{j['chrom']}:{max(1, j['bp'] - W)}-{j['bp'] + W}" for j in js}
    got = faidx(samtools, ref, sorted(set(reg.values())))
    out = []
    for j in js:
        win = got.get(reg[id(j)], "")
        rc = revcomp(win)
        loc = 0
        for s in j["seqs"]:
            k = s[:40] if j["side"] == "R" else s[-40:]
            if len(k) >= 30 and not is_polya(k) and (k in win or k in rc):
                loc += 1
        j["local"] = loc
        if loc <= len(j["seqs"]) / 2:
            out.append(j)
    return out


def pair_junctions(js, P):
    """an insertion: an R junction (left flank's clips) and an L junction (right flank's) at most tsd_max bp apart (the
    target-site duplication between them), or one junction alone"""
    by = collections.defaultdict(list)
    for j in js:
        by[j["chrom"]].append(j)
    calls = []
    for c, v in by.items():
        v.sort(key=lambda j: j["bp"])
        used = set()
        for i, a in enumerate(v):
            if i in used:
                continue
            used.add(i)
            parts = [a]
            for k in range(i + 1, len(v)):
                b = v[k]
                if b["bp"] - a["bp"] > P["tsd_max"]:
                    break
                ga, gb = a["votes"].most_common(1), b["votes"].most_common(1)
                if k in used or a["side"] == b["side"] or (ga and gb and ga[0][0] != gb[0][0]):
                    continue
                used.add(k)
                parts.append(b)
                break
            lj = next((p for p in parts if p["side"] == "L"), None)
            rj = next((p for p in parts if p["side"] == "R"), None)
            calls.append({"chrom": c, "pos": min(p["bp"] for p in parts),
                          "tsd": rj["bp"] - lj["bp"] if lj and rj else None, "junctions": len(parts),
                          "lbp": lj["bp"] if lj else None, "rbp": rj["bp"] if rj else None, "parts": parts})
    return calls


def view(a, bed_lines, flags="0xF00"):
    with tempfile.NamedTemporaryFile("w", suffix=".bed", delete=False) as f:
        f.write("".join(bed_lines))
    try:
        seen = set()
        for t in sam_lines([a.samtools, "view", "--no-PG", "-F", flags, "-M", "-L", f.name, a.bam]):
            key = (t[0], int(t[1]) & 0xC0)
            if key not in seen:
                seen.add(key)
                yield t
    finally:
        os.unlink(f.name)


def site_evidence(a, P, idx, calls, pre):
    """pass 2 at each candidate: reads spanning the site unclipped (reference allele); read pairs anchored next to the
    site pointing at it whose mate is unmapped or maps far away (another chromosome, > 100 kb): the mate's sequence,
    fetched where it maps, is named by the consensus k-mers"""
    if not calls:
        return
    sites = collections.defaultdict(list)
    for x in calls:
        x["spanning"], x["discordant"], x["mate_votes"] = 0, 0, collections.Counter()
        sites[x["chrom"]].append(x)
    W = 600
    bed = [f"{pre}{x['chrom']}\t{max(0, x['pos'] - W)}\t{x['pos'] + (x['tsd'] or 0) + W}\n" for x in calls]
    want, unm = collections.defaultdict(list), {}
    for t in view(a, bed):
        flag, c, pos, cig = int(t[1]), t[2], int(t[3]), t[5]
        c = c[3:] if c.startswith("chr") else c
        if flag & 0x4:  # an unmapped mate placed next to its anchor
            unm[(t[0], flag & 0xC0)] = t[9]
            continue
        if int(t[4]) < P["min_mapq"]:
            continue
        ops = CIGAR.findall(cig)
        end = pos + sum(int(n) for n, o in ops if o in "MDN=X") - 1
        lc = int(ops[0][0]) if ops[0][1] == "S" else 0
        rc = int(ops[-1][0]) if ops[-1][1] == "S" else 0
        distant = (flag & 0x8) or (t[6] != "=" and t[6] != t[2]) or abs(int(t[7]) - pos) > 100000
        rev = bool(flag & 0x10)
        for x in sites.get(c, ()):
            lo, hi = x["pos"], x["pos"] + max(0, x["tsd"] or 0)
            if pos <= lo - 10 and end >= hi + 10 and not (lc >= 5 and abs(pos - lo) < 10) and \
                    not (rc >= 5 and abs(end - hi) < 10):
                x["spanning"] += 1
            # an anchor left of the site on the forward strand, or right of it on the reverse strand
            if distant and ((not rev and lo - W <= pos and end <= hi + 10) or (rev and pos >= lo - 10 and pos <= hi + W)):
                x["discordant"] += 1
                mate = (t[0], 0xC0 ^ (flag & 0xC0))
                if flag & 0x8:
                    want[mate].append(x)
                else:
                    want[mate].append(x)
                    x.setdefault("_mates", []).append((t[6] if t[6] != "=" else t[2], int(t[7])))
    # mates mapped elsewhere: fetch them where they map
    mbed = sorted({f"{mc}\t{max(0, mp - 1)}\t{mp}\n" for x in calls for mc, mp in x.pop("_mates", [])})
    seqs = dict(unm)
    if mbed:
        for t in view(a, mbed):
            key = (t[0], int(t[1]) & 0xC0)
            if key in want and key not in seqs:
                seqs[key] = t[9]
    for key, xs in want.items():
        s = seqs.get(key)
        if not s:
            continue
        g, share, _pa = classify(s, idx)
        if g and share >= P["min_cover"]:
            for x in xs:
                x["mate_votes"][g] += 1


def call_mei(a, P, idx, targets_bed, exons, gn, kit, kit_n):
    t0 = time.time()
    tg = load_bed(targets_bed, P["pad"])
    pref = merged(tg)
    with tempfile.NamedTemporaryFile("w", suffix=".bed", delete=False) as f:
        hdr = subprocess.run([a.samtools, "view", "-H", a.bam], capture_output=True, text=True).stdout
        pre = "chr" if "\tSN:chr1\t" in hdr else ""
        for c, v in pref.items():
            for s, e in v:
                f.write(f"{pre}{c}\t{s}\t{e}\n")
    try:
        clips, nreads = collect_clips(a, P, f.name)
    finally:
        os.unlink(f.name)
    t1 = time.time()
    cl = clusters(clips, P)
    ref_seq = {}
    rpre = ""
    if a.reference and os.path.exists(a.reference + ".fai"):
        with open(a.reference + ".fai") as fai:
            rpre = "chr" if fai.readline().startswith("chr") else ""
    if a.reference:
        reg = {}
        for c, side, bp, seqs in cl:
            L = max(len(s) for s in seqs)
            r = f"{rpre}{c}:{max(1, bp - L)}-{bp - 1}" if side == "L" else f"{rpre}{c}:{bp}-{bp + L - 1}"
            reg[(c, side, bp)] = r
        got = faidx(a.samtools, a.reference, sorted(set(reg.values())))
        ref_seq = {k: got.get(r, "") for k, r in reg.items()}
    js = drop_local(junctions(cl, idx, ref_seq, P), a.samtools, a.reference, rpre, P)
    cand = pair_junctions(js, P)
    site_evidence(a, P, idx, cand, pre)
    out = []
    for x in cand:
        parts = x.pop("parts")
        votes = sum((p["votes"] for p in parts), collections.Counter()) + x.pop("mate_votes")
        if not votes:
            continue
        g, el = votes.most_common(1)[0]
        clip_el = sum(p["votes"][g] for p in parts)
        pr = sum(p["polya_reads"] for p in parts)
        sup = el + pr
        if el < P["min_element"] or sup < P["min_reads"]:
            continue
        x["group"] = g
        er = clip_el
        x["mate_reads"] = el - clip_el
        loc, genes = exon_context(exons, x["chrom"], x["pos"], P["near_exon"])
        af = gnomad_af(gn, x["chrom"], x["pos"], x["group"])
        kc = kit_count(kit, x["chrom"], x["pos"], x["group"]) if kit_n else None
        vaf = sup / (sup + x["spanning"]) if sup + x["spanning"] else None
        if vaf is not None and vaf < P["min_af"]:
            continue
        conf = "high" if (x["junctions"] == 2 or el >= P["hc_reads"]) else "low"
        x.update({"element_reads": er, "polya_reads": pr, "support": sup,
                  "alt_fraction": round(vaf, 3) if vaf is not None else None,
                  "genotype": "hom" if vaf is not None and vaf >= 0.85 else "het",
                  "location": loc, "genes": genes, "gnomad_af": af, "kit_exomes": kc, "confidence": conf})
        if loc == "other":
            cat = "not coding"
        elif conf == "low":
            cat = "low confidence"
        elif af is not None and af >= P["common_af"]:
            cat = "common"
        elif kc is not None and kc >= P["kit_recurrent"]:
            cat = "recurrent in the kit"
        else:
            cat = "of interest"
        x["category"] = cat
        out.append(x)
    out.sort(key=lambda x: (x["chrom"].zfill(3) if x["chrom"].isdigit() else x["chrom"], x["pos"]))
    return out, {"reads_clipped": nreads, "clip_groups": len(cl), "junctions": len(js),
                 "seconds_pass1": round(t1 - t0, 1), "seconds": round(time.time() - t0, 1)}


TSV_COLS = ("chrom", "pos", "group", "junctions", "tsd", "element_reads", "mate_reads", "polya_reads", "support",
            "spanning", "alt_fraction", "genotype", "discordant", "location", "genes", "gnomad_af", "kit_exomes",
            "confidence", "category")


def write_tsv(path, calls, meta):
    with open(path, "w") as f:
        f.write(f"# wes_mei {VERSION}; {meta}\n" + "\t".join(TSV_COLS) + "\n")
        for x in calls:
            f.write("\t".join("" if x.get(k) is None else ",".join(x[k]) if isinstance(x[k], list) else str(x[k])
                              for k in TSV_COLS) + "\n")


def build_reference(out, paths):
    """kit reference: for each call (chrom, pos, group) the number of exomes with a call of the group within 50 bp"""
    per = []
    for p in paths:
        calls = []
        for line in opener(p):
            if line.startswith(("#", "chrom\t")):
                continue
            t = dict(zip(TSV_COLS, line.rstrip("\n").split("\t")))
            calls.append((t["chrom"], int(t["pos"]), t["group"]))
        per.append(calls)
    allc = sorted({c for calls in per for c in calls})
    with open(out, "w") as f:
        f.write(f"# wes_mei {VERSION} kit reference: {len(paths)} exomes\n")
        for c, p, g in allc:
            k = sum(1 for calls in per if any(x[0] == c and x[2] == g and abs(x[1] - p) <= 50 for x in calls))
            f.write(f"{c}\t{p}\t{g}\t{k}\n")
    print(f"kit reference: {len(paths)} exomes, {len(allc)} calls -> {out}")


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--version", action="version", version=f"wes_mei {VERSION}")
    ap.add_argument("--bam")
    ap.add_argument("--reference", help="FASTA (indexed): clips that match the reference are dropped")
    ap.add_argument("--targets")
    ap.add_argument("--exons", help="canonical coding exons (BED: chrom, start, end, gene)")
    ap.add_argument("--consensus", default=os.path.join(DATA, "mei_consensus.fa"))
    ap.add_argument("--gnomad", default=os.path.join(DATA, "gnomad_sv_mei.tsv.gz"))
    ap.add_argument("--kit-reference")
    ap.add_argument("--tsv")
    ap.add_argument("--json")
    ap.add_argument("--samtools", default="samtools")
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--param", action="append", default=[], help="name=value, overrides a setting (tuning)")
    ap.add_argument("--build-reference", metavar="KIT_TSV")
    ap.add_argument("tsvs", nargs="*")
    a = ap.parse_args(argv)
    if a.build_reference:
        build_reference(a.build_reference, a.tsvs)
        return
    if not (a.bam and a.targets and a.exons and (a.tsv or a.json)):
        ap.error("--bam, --targets, --exons and --tsv or --json are needed")
    P = dict(PARAMS)
    for kv in a.param:
        k, v = kv.split("=", 1)
        P[k] = type(PARAMS[k])(v)
    idx = load_consensus(a.consensus)
    exons = load_bed(a.exons)
    gn = load_gnomad(a.gnomad)
    kit, kit_n = load_kit(a.kit_reference)
    calls, stats = call_mei(a, P, idx, a.targets, exons, gn, kit, kit_n)
    meta = f"{stats['reads_clipped']} clipped reads, {len(calls)} calls"
    if a.tsv:
        write_tsv(a.tsv, calls, meta)
    if a.json:
        cnt = collections.Counter(x["category"] for x in calls)
        coding = [x for x in calls if x["location"] != "other"]
        json.dump({"tool": "wes_mei", "version": VERSION, "params": P, "stats": stats,
                   "counts": {"calls": len(calls), "coding": len(coding), **cnt},
                   "kit_exomes": kit_n, "of_interest": [x for x in calls if x["category"] == "of interest"],
                   "coding_calls": coding,
                   "data": {"consensus": "Dfam 4.0 curated consensus sequences (CC0): " + str(len(set(idx.values())))
                            + " groups", "gnomad": "gnomAD-SV v4.1 INS:ME sites near canonical coding exons"}},
                  open(a.json, "w"), indent=1)
    print(f"wes_mei {VERSION}: {meta} ({stats['seconds']} s)", file=sys.stderr)


if __name__ == "__main__":
    main()
