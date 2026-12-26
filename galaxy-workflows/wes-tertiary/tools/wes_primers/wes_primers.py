#!/usr/bin/env python3
"""Sanger confirmation primers for the variants a WES report asks to confirm (wes-tertiary release 0.42).

For each variant of the report's findings TSV in a category that needs confirmation, Primer3 designs PCR primer pairs
around it (the variant at least MARGIN bp from either primer, so that it falls in the readable part of both Sanger
reads), keeping primers off common gnomAD SNPs and off the sample's own other variants (a heterozygous variant under
a primer can make one allele drop out). Every primer is then searched in the whole genome with up to 3 mismatches
(bwa aln -N, exhaustive), a site counts as a priming site unless it has at least 2 mismatches in all and at least 2 in
the primer's last 5 bases at the 3' end (Primer-BLAST's default rule), and the PCR products of the pair's priming
sites up to MAX_PRODUCT bp are listed. The first pair (in Primer3's order) whose only product is the intended amplicon
is chosen. Variants that no pair reaches uniquely (paralogues, segmental duplications) or that are too long for a
Sanger amplicon are named with what to do instead.

    wes_primers.py --findings report.tsv --reference ref.fa --bwa-index ref.fa [--vcf sample.vcf.gz]
                   [--gnomad gnomad.bcf] --tsv primers.tsv --html primers.html

Needs primer3_core (2.6), bwa (0.7.19), samtools and bcftools on the PATH.
"""
import argparse
import bisect
import collections
import csv
import gzip
import html
import json
import os
import re
import subprocess
import sys
import tempfile
import time

VERSION = "0.1.1"
# report categories whose variants need confirmation before they are reported or acted on
CONFIRM = ("diagnostic", "acmg_sf_reportable", "acmg_sf_review", "de_novo", "de_novo_possible", "pathogenic_review",
           "clinvar_leans_pathogenic", "carrier", "candidate", "mosaic_candidate")
FLANK = 500           # template on each side of the variant
MARGIN = 60           # bases between a primer's 3' end and the variant (the first ~40 bases of a Sanger read are poor)
MAX_VARIANT = 200     # longer REF or ALT: not a Sanger target
MAX_PRODUCT = 4000    # longest off-target product counted
MIN_PRODUCT = 40      # shorter: the two sites overlap, nothing between them to amplify
REPEAT_K = 18         # k-mer length of the repeat mask
REPEAT_COPIES = 5     # a k-mer found this often in the genome (a random 18-mer: about 0.1 times) marks a repeat
COMMON_AF = 0.01      # gnomAD group-maximum frequency of a SNP to keep primers off
MAX_SITES = 50000     # a primer with more near-matches than this is repetitive (no specificity possible); a random
                      # 20-mer has a few hundred sites with 3 mismatches in GRCh38, which the 3' rule then screens
PRIMER3 = {
    "PRIMER_TASK": "generic", "PRIMER_PICK_LEFT_PRIMER": 1, "PRIMER_PICK_RIGHT_PRIMER": 1,
    "PRIMER_PICK_INTERNAL_OLIGO": 0, "PRIMER_OPT_SIZE": 20, "PRIMER_MIN_SIZE": 18, "PRIMER_MAX_SIZE": 27,
    "PRIMER_OPT_TM": 60.0, "PRIMER_MIN_TM": 57.0, "PRIMER_MAX_TM": 63.0, "PRIMER_PAIR_MAX_DIFF_TM": 3.0,
    "PRIMER_MIN_GC": 30.0, "PRIMER_MAX_GC": 70.0, "PRIMER_MAX_POLY_X": 4,
    "PRIMER_PRODUCT_SIZE_RANGE": "250-500 500-700", "PRIMER_NUM_RETURN": 10, "PRIMER_EXPLAIN_FLAG": 1,
}
# genes whose disease alleles sit in near-identical copies: the report names the gene-specific test
PARALOG_HINT = {"PMS2": "long-range PCR of PMS2 (exons 11-15) or MLPA", "SMN1": "SMN1/SMN2 MLPA or digital PCR",
                "SMN2": "SMN1/SMN2 MLPA or digital PCR", "CYP21A2": "long-range PCR of CYP21A2 with sequencing",
                "GBA1": "long-range PCR of GBA1 with sequencing", "STRC": "STRC long-range PCR or MLPA",
                "NCF1": "NCF1 gene-specific PCR (GT-dinucleotide assay)", "HBA1": "alpha-globin gap-PCR or MLPA",
                "HBA2": "alpha-globin gap-PCR or MLPA", "CYP2D6": "CYP2D6 long-range PCR",
                "IKBKG": "IKBKG long-range PCR (pseudogene IKBKGP1)", "NEB": "NEB-specific long-range PCR",
                "OTOA": "OTOA long-range PCR (pseudogene OTOAP1)", "SBDS": "SBDS-specific PCR (pseudogene SBDSP1)",
                "CHEK2": "CHEK2-specific long-range PCR", "PKD1": "PKD1 long-range PCR"}
COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def rc(s):
    return s.translate(COMP)[::-1]


def log(*a):
    print(time.strftime("%H:%M:%S"), *a, file=sys.stderr, flush=True)


def run(cmd, **kw):
    r = subprocess.run(cmd, capture_output=True, text=True, **kw)
    if r.returncode:
        sys.exit(f"{cmd[0]} failed ({r.returncode}): {r.stderr[-2000:]}")
    return r.stdout


def faidx(ref, regions):
    """{region: sequence (upper case)} for 'chrom:start-end' regions (1-based, inclusive), in one samtools call."""
    out = {}
    if not regions:
        return out
    with tempfile.NamedTemporaryFile("w", suffix=".txt", delete=False) as f:
        f.write("\n".join(regions) + "\n")
    try:
        name, seq = None, []
        for line in run(["samtools", "faidx", "-r", f.name, ref]).splitlines():
            if line.startswith(">"):
                if name:
                    out[name] = "".join(seq).upper()
                name, seq = line[1:].split()[0], []
            else:
                seq.append(line.strip())
        if name:
            out[name] = "".join(seq).upper()
    finally:
        os.unlink(f.name)
    return out


def contig_lengths(ref):
    return {t[0]: int(t[1]) for t in (line.split("\t") for line in open(ref + ".fai"))}


def load_findings(path):
    """Variants to confirm: {(chrom, pos, ref, alt): {gene, hgvs, categories, alt_fraction, confidence}}."""
    out = collections.OrderedDict()
    with open(path) as f:
        for r in csv.DictReader((x for x in f if not x.startswith("##")), delimiter="\t"):
            if r.get("category") not in CONFIRM or not r.get("pos", "").isdigit() or not r.get("ref") or not r.get("alt"):
                continue
            k = (r["chrom"], int(r["pos"]), r["ref"].upper(), r["alt"].upper())
            v = out.setdefault(k, {"gene": r.get("gene", ""), "hgvs": r.get("hgvs_c") or r.get("hgvs_g") or "",
                                   "hgvs_p": r.get("hgvs_p", ""), "categories": [], "alt_fraction": r.get("alt_fraction", ""),
                                   "confidence": r.get("confidence", ""), "sample": r.get("sample", "")})
            if r["category"] not in v["categories"]:
                v["categories"].append(r["category"])
    return out


def sample_variants(path, wanted):
    """The sample's own called variants near the wanted ones: {chrom: [(start, end)]} (1-based, inclusive)."""
    near = collections.defaultdict(list)
    for c, p, *_ in wanted:
        near[c].append(p)
    out = collections.defaultdict(list)
    op = gzip.open if open(path, "rb").read(2) == b"\x1f\x8b" else open
    with op(path, "rt") as f:
        for line in f:
            if line.startswith("#"):
                continue
            t = line.split("\t", 10)
            c, p = t[0], int(t[1])
            if c not in near or not any(abs(p - q) <= FLANK + 50 for q in near[c]):
                continue
            gt = t[9].split(":")[0] if len(t) > 9 else "1"
            if all(a in "0./|" for a in gt):
                continue
            out[c].append((p, p + len(t[3]) - 1))
    return out


def common_snps(bcf, regions):
    """gnomAD sites with group-maximum AF >= COMMON_AF in the regions: {chrom: [(start, end)]}."""
    out = collections.defaultdict(list)
    if not regions:
        return out
    with tempfile.NamedTemporaryFile("w", suffix=".txt", delete=False) as f:
        for c, s, e in regions:
            f.write(f"{c}\t{s}\t{e}\n")
    try:
        indexed = any(os.path.exists(bcf + x) for x in (".csi", ".tbi"))
        q = run(["bcftools", "query", "-R" if indexed else "-T", f.name, "-i", f"INFO/gnomAD_grpmax_AF>={COMMON_AF} || INFO/gnomAD_AF>={COMMON_AF}",
                 "-f", "%CHROM\t%POS\t%REF\n", bcf])
    finally:
        os.unlink(f.name)
    for line in q.splitlines():
        c, p, r = line.split("\t")
        out[c].append((int(p), int(p) + len(r) - 1))
    return out


def primer3(records):
    """Run primer3_core on boulder records; {SEQUENCE_ID: {key: value}}."""
    text = "".join("".join(f"{k}={v}\n" for k, v in r.items()) + "=\n" for r in records)
    res, cur = {}, {}
    for line in run(["primer3_core"], input=text).splitlines():
        if line == "=":
            res[cur.get("SEQUENCE_ID")] = cur
            cur = {}
        elif "=" in line:
            k, v = line.split("=", 1)
            cur[k] = v
    return res


def bwa_aln(index, seqs, mismatches, report, threads):
    """bwa aln -N (every hit with up to `mismatches` mismatches, no gaps, no seeding) and samse; SAM text."""
    with tempfile.TemporaryDirectory() as d:
        fa = os.path.join(d, "p.fa")
        with open(fa, "w") as f:
            for i, s in enumerate(seqs):
                f.write(f">p{i}\n{s}\n")
        sai = os.path.join(d, "p.sai")
        with open(sai, "wb") as f:
            r = subprocess.run(["bwa", "aln", "-N", "-n", str(mismatches), "-o", "0", "-l", "1000", "-t", str(threads),
                                index, fa], stdout=f, stderr=subprocess.PIPE)
        if r.returncode:
            sys.exit("bwa aln failed: " + r.stderr.decode()[-2000:])
        return run(["bwa", "samse", "-n", str(report), index, sai, fa])


def repeat_runs(index, templates, threads):
    """Stretches of each template covered by REPEAT_K-mers found REPEAT_COPIES or more times in the genome (exact,
    both strands): {template id: [(start, length)]} (0-based), for Primer3's excluded regions. The reference is not
    repeat-masked; this keeps primers out of Alu, L1 and other repeats."""
    kmers = {}
    for seq in templates.values():
        for i in range(len(seq) - REPEAT_K + 1):
            k = seq[i:i + REPEAT_K]
            if "N" not in k:
                kmers.setdefault(k, None)
    seqs = sorted(kmers)
    for line in (bwa_aln(index, seqs, 0, 1, threads).splitlines() if seqs else ()):
        if line.startswith("@"):
            continue
        t = line.split("\t")
        tags = dict((x[:2], x[5:]) for x in t[11:])
        kmers[seqs[int(t[0][1:])]] = int(tags.get("X0", 0))
    out = {}
    for tid, seq in templates.items():
        rep = [False] * len(seq)
        for i in range(len(seq) - REPEAT_K + 1):
            if (kmers.get(seq[i:i + REPEAT_K]) or 0) >= REPEAT_COPIES:
                for j in range(i, i + REPEAT_K):
                    rep[j] = True
        runs, i = [], 0
        while i < len(seq):
            if rep[i]:
                j = i
                while j < len(seq) and rep[j]:
                    j += 1
                runs.append((i, j - i))
                i = j
            else:
                i += 1
        out[tid] = runs
    return out


def search(index, primers, threads):
    """Every genome site of each primer with up to 3 mismatches: {seq: [(chrom, pos, strand)] or None (repetitive)}."""
    seqs = sorted(primers)
    sam = bwa_aln(index, seqs, 3, MAX_SITES, threads)
    out = {}
    for line in sam.splitlines():
        if line.startswith("@"):
            continue
        t = line.split("\t")
        s = seqs[int(t[0][1:])]
        flag = int(t[1])
        tags = dict((x[:2], x[5:]) for x in t[11:])
        if flag & 4:
            out[s] = []
            continue
        n = int(tags.get("X0", 0)) + int(tags.get("X1", 0))
        if n > MAX_SITES or ("XA" not in tags and n > 1):
            out[s] = None  # more sites than bwa lists: repetitive
            continue
        hits = [(t[2], int(t[3]), "-" if flag & 16 else "+")]
        for x in tags.get("XA", "").split(";"):
            if x:
                c, p, _cig, _nm = x.split(",")
                hits.append((c, abs(int(p)), "-" if p.startswith("-") else "+"))
        out[s] = hits
    return out


def priming_sites(ref, found):
    """Apply Primer-BLAST's rule to each site: {seq: [(chrom, start, end, strand)] or None}. A site primes unless it has
    at least 2 mismatches in all and at least 2 in the primer's last 5 bases at the 3' end."""
    regions = {}
    for s, hits in found.items():
        for c, p, _st in hits or ():
            regions[f"{c}:{p}-{p + len(s) - 1}"] = None
    seq = faidx(ref, list(regions))
    out = {}
    for s, hits in found.items():
        if hits is None:
            out[s] = None
            continue
        sites = []
        for c, p, st in hits:
            g = seq.get(f"{c}:{p}-{p + len(s) - 1}", "")
            if len(g) != len(s):
                continue
            q = s if st == "+" else rc(s)  # primer as it reads on the + strand
            mm = [i for i in range(len(s)) if q[i] != g[i]]
            # 3' end: rightmost on + (forward primer), leftmost on - (reverse primer)
            three = [i for i in mm if (i >= len(s) - 5 if st == "+" else i < 5)]
            if len(mm) >= 2 and len(three) >= 2:
                continue
            sites.append((c, p, p + len(s) - 1, st))
        out[s] = sites
    return out


def products(sites_a, sites_b):
    """PCR products (chrom, start, end) of two primers' priming sites, any combination, up to MAX_PRODUCT bp."""
    allsites = (sites_a or []) + (sites_b or [])
    rev = collections.defaultdict(list)
    for c, s, e, st in allsites:
        if st == "-":
            rev[c].append(e)
    for v in rev.values():
        v.sort()
    out = []
    for c, s in sorted({(c, s) for c, s, e, st in allsites if st == "+"}):
        ends = rev.get(c, [])
        i = bisect.bisect_left(ends, s + MIN_PRODUCT - 1)  # sites that overlap (shorter than two primers) amplify nothing
        while i < len(ends) and ends[i] - s + 1 <= MAX_PRODUCT:
            out.append((c, s, ends[i]))
            i += 1
    return sorted(set(out))


def homopolymer(seq, n=10):
    m = max((len(x.group(0)) for x in re.finditer(r"(A+|C+|G+|T+)", seq)), default=0)
    return m if m >= n else 0


def design(args):
    t0 = time.time()
    lengths = contig_lengths(args.reference)
    wanted = load_findings(args.findings)
    log(len(wanted), "variants to confirm")
    rows, todo = [], []
    for (c, p, r, a), info in wanted.items():
        base = {"chrom": c, "pos": p, "ref": r, "alt": a, **info, "categories": ",".join(info["categories"])}
        if c not in lengths:
            rows.append({**base, "status": "not_designed", "note": f"contig {c} not in the reference"})
            continue
        if c in ("MT", "chrM"):
            rows.append({**base, "status": "not_designed",
                         "note": "mitochondrial: confirm heteroplasmy by long-range PCR of the mtDNA or a dedicated assay"})
            continue
        if max(len(r), len(a)) > MAX_VARIANT:
            rows.append({**base, "status": "not_designed",
                         "note": f"{max(len(r), len(a))} bp change: too long for a Sanger amplicon; breakpoint PCR or MLPA"})
            continue
        s = max(1, p - FLANK)
        e = min(lengths[c], p + len(r) - 1 + FLANK)
        todo.append((base, s, e))
    tmpl = faidx(args.reference, [f"{c['chrom']}:{s}-{e}" for c, s, e in todo])
    own = sample_variants(args.vcf, wanted) if args.vcf else {}
    common = common_snps(args.gnomad, [(b["chrom"], s, e) for b, s, e in todo]) if args.gnomad else {}
    t1 = time.time()
    reps = repeat_runs(args.bwa_index, {f"v{i}": tmpl.get(f"{b['chrom']}:{s}-{e}", "") for i, (b, s, e) in enumerate(todo)},
                       args.threads) if todo else {}
    log(f"repeat mask {time.time() - t1:.0f} s")
    recs, meta = [], {}
    for i, (b, s, e) in enumerate(todo):
        seq = tmpl.get(f"{b['chrom']}:{s}-{e}", "")
        v0 = b["pos"] - s  # 0-based offset of the variant in the template
        vlen = len(b["ref"])
        tgt_s = max(0, v0 - MARGIN)
        tgt_l = min(len(seq) - tgt_s, vlen + 2 * MARGIN)
        excl = []
        for lst in (own.get(b["chrom"], []), common.get(b["chrom"], [])):
            for xs, xe in lst:
                if xe < s or xs > e or (xs <= b["pos"] + vlen - 1 and xe >= b["pos"]):
                    continue  # outside, or the variant itself
                a0 = max(0, xs - s)
                excl.append(f"{a0},{min(len(seq), xe - s + 1) - a0}")
        rid = f"v{i}"
        nown = len(excl)
        nrep = sum(n for _a, n in reps.get(rid, []))
        excl += [f"{a0},{n}" for a0, n in reps.get(rid, [])]
        rec = {"SEQUENCE_ID": rid, "SEQUENCE_TEMPLATE": seq, "SEQUENCE_TARGET": f"{tgt_s},{tgt_l}", **PRIMER3}
        if excl:
            rec["SEQUENCE_EXCLUDED_REGION"] = " ".join(excl)
        recs.append(rec)
        meta[rid] = (b, s, seq, nown, nrep)
    res = primer3(recs) if recs else {}
    pairs, primers = {}, set()
    for rid, (b, s, seq, nx, nrep) in meta.items():
        r = res.get(rid, {})
        lst = []
        for j in range(int(r.get("PRIMER_PAIR_NUM_RETURNED", 0))):
            ls, ll = map(int, r[f"PRIMER_LEFT_{j}"].split(","))
            rs, rl = map(int, r[f"PRIMER_RIGHT_{j}"].split(","))
            lst.append({"left": r[f"PRIMER_LEFT_{j}_SEQUENCE"].upper(), "right": r[f"PRIMER_RIGHT_{j}_SEQUENCE"].upper(),
                        "tm_left": float(r[f"PRIMER_LEFT_{j}_TM"]), "tm_right": float(r[f"PRIMER_RIGHT_{j}_TM"]),
                        "amp_start": s + ls, "amp_end": s + rs, "size": int(r[f"PRIMER_PAIR_{j}_PRODUCT_SIZE"])})
            primers.update((lst[-1]["left"], lst[-1]["right"]))
        pairs[rid] = (lst, r.get("PRIMER_PAIR_EXPLAIN", "") + "; " + r.get("PRIMER_ERROR", ""))
    log(len(primers), "primers to search in the genome")
    t1 = time.time()
    sites = priming_sites(args.reference, search(args.bwa_index, primers, args.threads)) if primers else {}
    log(f"genome search {time.time() - t1:.0f} s")
    for rid, (b, s, seq, nx, nrep) in meta.items():
        lst, explain = pairs[rid]
        row = {**b, "excluded_sites": nx, "repeat_bp": nrep}
        chosen, best = None, None
        for k, pr in enumerate(lst):
            sa, sb = sites.get(pr["left"]), sites.get(pr["right"])
            if sa is None or sb is None:
                prods = None
            else:
                prods = products(sa, sb)
            intended = (b["chrom"], pr["amp_start"], pr["amp_end"])
            if prods == [intended]:
                chosen = (k, pr)
                break
            if best is None and prods is not None:
                best = (pr, [x for x in prods if x != intended], intended in prods)
        if chosen:
            k, pr = chosen
            amp = seq[pr["amp_start"] - s: pr["amp_end"] - s + 1]
            notes = []
            hp = homopolymer(amp)
            if hp:
                notes.append(f"homopolymer of {hp} in the amplicon: sequence from both primers (reads may slip after it)")
            try:
                if b["alt_fraction"] and float(b["alt_fraction"]) < 0.2:
                    notes.append(f"allele fraction {float(b['alt_fraction']):.2f}: Sanger detects about 15-20 %; a lower "
                                 "fraction needs deep amplicon sequencing")
            except ValueError:
                pass
            if b["gene"] in PARALOG_HINT:
                notes.append("gene with a near-identical copy: the pair is unique in the reference, but gene "
                             f"conversions are missed; the report's test: {PARALOG_HINT[b['gene']]}")
            if not args.gnomad:
                notes.append("common SNPs not checked (no gnomAD file)")
            row.update({"status": "designed", "pair_rank": k + 1, "left_primer": pr["left"], "right_primer": pr["right"],
                        "tm_left": f"{pr['tm_left']:.1f}", "tm_right": f"{pr['tm_right']:.1f}", "product_bp": pr["size"],
                        "amplicon": f"{b['chrom']}:{pr['amp_start']}-{pr['amp_end']}",
                        "variant_from_left": b["pos"] - (pr["amp_start"] + len(pr["left"]) - 1),
                        "variant_from_right": (pr["amp_end"] - len(pr["right"]) + 1) - (b["pos"] + len(b["ref"]) - 1),
                        "note": "; ".join(notes)})
        elif not lst:
            row.update({"status": "no_pair", "note": "Primer3 found no pair: " + explain.strip("; ")[:200]})
        else:
            hint = PARALOG_HINT.get(b["gene"], "long-range PCR with gene-specific primers, or another method")
            if best is None:
                why = "every candidate primer has more than %d genome sites (repetitive)" % MAX_SITES
            else:
                pr, other, ok = best
                why = (f"{len(other)} other product(s) of the first pair, e.g. "
                       + ", ".join(f"{c}:{x}-{y}" for c, x, y in other[:3]))
            row.update({"status": "no_unique_pair", "note": f"no unique pair among {len(lst)}: {why}; use {hint}"})
        rows.append(row)
    order = {k: i for i, k in enumerate(wanted)}
    rows.sort(key=lambda r: order[(r["chrom"], r["pos"], r["ref"], r["alt"])])
    return rows, {"version": VERSION, "variants": len(rows), "designed": sum(r["status"] == "designed" for r in rows),
                  "seconds": round(time.time() - t0, 1)}


COLS = ["sample", "gene", "chrom", "pos", "ref", "alt", "hgvs", "hgvs_p", "categories", "confidence", "status",
        "left_primer", "right_primer", "tm_left", "tm_right", "product_bp", "amplicon", "variant_from_left",
        "variant_from_right", "excluded_sites", "repeat_bp", "pair_rank", "note"]


def write(rows, summary, tsv, out_html):
    with open(tsv, "w", newline="") as f:
        f.write(f"## wes_primers {VERSION}: Primer3 2.6, Tm 57-63 C, product 250-700 bp, variant >= {MARGIN} bp from "
                f"each primer; specific = one product in GRCh38 (Primer-BLAST mismatch rule, up to 3 mismatches searched)\n")
        w = csv.DictWriter(f, COLS, delimiter="\t", extrasaction="ignore", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    if not out_html:
        return
    e = html.escape
    st = collections.Counter(r["status"] for r in rows)
    h = ["<!DOCTYPE html><html><head><meta charset='utf-8'><title>Confirmation primers</title><style>"
         "body{font-family:sans-serif;font-size:13px}table{border-collapse:collapse}td,th{border:1px solid #ccc;"
         "padding:3px 6px;vertical-align:top}code{font-size:12px}.no{color:#a33}</style></head><body>",
         "<h2>Sanger confirmation primers</h2>",
         f"<p>{len(rows)} variants the report asks to confirm: {st['designed']} with a primer pair unique in the genome, "
         f"{st['no_unique_pair']} without a unique pair, {st['no_pair']} where Primer3 found none, "
         f"{st['not_designed']} not suited to Sanger. Primers: Primer3 2.6 (18-27 nt, Tm 57-63 &deg;C, product "
         f"250-700 bp), the variant at least {MARGIN} bp from each primer; kept off common gnomAD SNPs (group "
         f"frequency &ge; 1 %) and the sample's other variants; each primer searched in the whole genome with up to 3 "
         "mismatches, a pair chosen only when its sole PCR product is the intended amplicon. Order the primers after "
         "review; wes_primers " + VERSION + ".</p><table><tr><th>Gene / variant</th><th>Why</th><th>Forward 5'-3'</th>"
         "<th>Reverse 5'-3'</th><th>Product</th><th>Notes</th></tr>"]
    for r in rows:
        var = f"<b>{e(r['gene'])}</b> {e(r['hgvs'])} {e(r.get('hgvs_p', ''))}<br>{e(r['chrom'])}:{r['pos']} {e(r['ref'])}&gt;{e(r['alt'])}"
        if r["status"] == "designed":
            h.append(f"<tr><td>{var}</td><td>{e(r['categories'])}</td><td><code>{e(r['left_primer'])}</code> ({r['tm_left']})</td>"
                     f"<td><code>{e(r['right_primer'])}</code> ({r['tm_right']})</td><td>{r['product_bp']} bp<br>"
                     f"{e(r['amplicon'])}</td><td>{e(r.get('note', ''))}</td></tr>")
        else:
            h.append(f"<tr><td>{var}</td><td>{e(r['categories'])}</td><td colspan='3' class='no'>{e(r['status'].replace('_', ' '))}"
                     f"</td><td>{e(r.get('note', ''))}</td></tr>")
    h.append("</table></body></html>")
    with open(out_html, "w") as f:
        f.write("\n".join(h))


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--version", action="version", version=VERSION)
    ap.add_argument("--findings", required=True, help="the report's findings TSV")
    ap.add_argument("--reference", required=True, help="reference FASTA (with .fai) the variants are called on")
    ap.add_argument("--bwa-index", required=True, help="BWA index prefix of the same reference")
    ap.add_argument("--vcf", help="the sample's variant calls (its other variants are kept out of the primers)")
    ap.add_argument("--gnomad", help="gnomAD BCF with INFO/gnomAD_grpmax_AF (common SNPs kept out of the primers)")
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--tsv", required=True)
    ap.add_argument("--html")
    ap.add_argument("--json", help="summary counts and time")
    a = ap.parse_args(argv)
    rows, summary = design(a)
    write(rows, summary, a.tsv, a.html)
    if a.json:
        with open(a.json, "w") as f:
            json.dump(summary, f, indent=1)
    log(summary)


if __name__ == "__main__":
    main()
