#!/usr/bin/env python3
"""Validation of wes_primers (release 0.42, README section 7).

Variants: ClinVar pathogenic / likely pathogenic SNVs and indels (at most 200 bp, review status 2 stars or more) of the
ACMG SF genes, up to --per-gene per gene (fixed seed); the genes sorted by name and split alternately into a tuning
and a held-out half. wes_primers runs on each half as if every variant were a reportable secondary finding (no sample
VCF). Every chosen pair is then checked independently with BLAST+ (blastn-short, word size 7, gapped) against the same
reference: a primer site is a BLAST alignment that reaches the primer's 3' end, counted as priming unless it has at
least 2 differences in all (mismatches, gaps, unaligned 5' bases) and at least 2 in the last 5 bases; a pair passes
when its only product up to 4 kb is the intended amplicon.

    primers_eval.py --reference ref.fa --bwa-index ref.fa --clinvar clinvar.vcf.gz --gnomad gnomad.bcf
                    --segdups segdups.bed --work DIR [--per-gene 20] [--threads 32]

Prints one TSV row per half: variants, designed, no unique pair, no pair, not designed, BLAST-checked pairs, pairs with
an off-target product by BLAST, designed among variants in segmental duplications, time and peak memory.
"""
import argparse
import collections
import csv
import gzip
import os
import random
import shutil
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "tools", "wes_clinical_report"))
sys.path.insert(0, os.path.join(HERE, "..", "tools", "wes_primers"))
import wes_clinical_report as rep  # noqa: E402
import wes_primers as wp  # noqa: E402

STARS2 = ("criteria_provided,_multiple_submitters,_no_conflicts", "reviewed_by_expert_panel", "practice_guideline")
PLP = ("Pathogenic", "Likely_pathogenic", "Pathogenic/Likely_pathogenic")


def clinvar_variants(path, genes):
    by = collections.defaultdict(list)
    with gzip.open(path, "rt") as f:
        for line in f:
            if line.startswith("#"):
                continue
            t = line.rstrip("\n").split("\t")
            if t[0] not in [str(i) for i in range(1, 23)] + ["X", "Y"] or max(len(t[3]), len(t[4])) > 200 \
                    or t[4] in (".", "*") or not t[4].isalpha():
                continue
            info = dict(x.split("=", 1) for x in t[7].split(";") if "=" in x)
            if info.get("CLNSIG") not in PLP or info.get("CLNREVSTAT") not in STARS2:
                continue
            g = info.get("GENEINFO", "").split(":")[0]
            if g in genes and "|" not in info.get("GENEINFO", ""):
                by[g].append((t[0], int(t[1]), t[3], t[4]))
    return by


def blast_sites(db, primers, threads, work):
    """BLAST priming sites of each primer: {seq: [(chrom, start, end, strand)]}."""
    seqs = sorted(primers)
    fa = os.path.join(work, "blast_q.fa")
    with open(fa, "w") as f:
        for i, s in enumerate(seqs):
            f.write(f">q{i}\n{s}\n")
    out = os.path.join(work, "blast.tsv")
    if os.path.exists(out + ".done") and open(out + ".done").read() == open(fa).read():
        print("BLAST output of the same primers reused", file=sys.stderr)
    else:
        subprocess.run(["blastn", "-task", "blastn-short", "-word_size", "7", "-evalue", "1000", "-db", db, "-query", fa,
                        "-num_threads", str(threads), "-max_target_seqs", "100000", "-max_hsps", "100000", "-dust", "no",
                        "-soft_masking", "false", "-outfmt",
                        "6 qseqid sseqid sstart send qstart qend qlen sstrand qseq sseq", "-out", out], check=True)
        shutil.copyfile(fa, out + ".done")
    sites = collections.defaultdict(list)
    for line in open(out):
        q, sid, ss, se, qs, qe, ql, strand, qa, sa = line.rstrip("\n").split("\t")
        if int(qe) != int(ql):
            continue  # the 3' end does not align: no extension
        diffs = [i for i in range(len(qa)) if qa[i] != sa[i]]
        total = len(diffs) + int(qs) - 1
        # positions from the 3' end along the alignment: the last 5 query bases
        qpos, tail = int(qs) - 1, 0
        for i in range(len(qa)):
            if qa[i] != "-":
                qpos += 1
            if qa[i] != sa[i] and qpos > int(ql) - 5:
                tail += 1
        # Primer-BLAST's defaults: targets with 6 or more mismatches are ignored; otherwise a site primes unless it
        # has at least 2 mismatches in all and at least 2 in the last 5 bases at the 3' end
        if total >= 6 or (total >= 2 and tail >= 2):
            continue
        a, b = sorted((int(ss), int(se)))
        sites[seqs[int(q[1:])]].append((sid, a, b, "+" if strand == "plus" else "-"))
    return sites


def segdup_index(path):
    idx = collections.defaultdict(list)
    for line in open(path):
        t = line.split("\t")
        if len(t) >= 3 and not line.startswith(("#", "track")):
            idx[t[0].replace("chr", "")].append((int(t[1]), int(t[2])))
    return idx


def in_segdup(idx, c, p):
    return any(s < p <= e for s, e in idx.get(c, ()))


def main():
    ap = argparse.ArgumentParser()
    for x in ("--reference", "--bwa-index", "--clinvar", "--gnomad", "--segdups", "--work"):
        ap.add_argument(x, required=True)
    ap.add_argument("--per-gene", type=int, default=20)
    ap.add_argument("--threads", type=int, default=32)
    ap.add_argument("--halves", default="tuning,held_out")
    a = ap.parse_args()
    os.makedirs(a.work, exist_ok=True)
    genes = sorted(rep.ACMG_SF)
    by = clinvar_variants(a.clinvar, set(genes))
    sd = segdup_index(a.segdups)
    db = os.path.join(a.work, "blastdb", "ref")
    if not os.path.exists(db + ".nal") and not os.path.exists(db + ".nsq") and not os.path.exists(db + ".00.nsq"):
        os.makedirs(os.path.dirname(db), exist_ok=True)
        subprocess.run(["makeblastdb", "-in", a.reference, "-dbtype", "nucl", "-out", db, "-parse_seqids"], check=True,
                       stdout=subprocess.DEVNULL)
    print("\t".join(["half", "genes", "variants", "designed", "no_unique_pair", "no_pair", "not_designed",
                     "blast_checked", "blast_off_target", "segdup_variants", "segdup_designed", "segdup_blast_off_target",
                     "design_s", "design_peak_GiB", "blast_s"]), flush=True)
    for h, name in enumerate(("tuning", "held_out")):
        if name not in a.halves.split(","):
            continue
        hg = [g for i, g in enumerate(genes) if i % 2 == h]
        vs = []
        for g in hg:
            lst = sorted(by.get(g, []))
            random.Random(g).shuffle(lst)
            vs += [(g, *v) for v in lst[:a.per_gene]]
        fin = os.path.join(a.work, f"{name}.findings.tsv")
        with open(fin, "w", newline="") as f:
            w = csv.writer(f, delimiter="\t", lineterminator="\n")
            w.writerow(["sample", "category", "gene", "chrom", "pos", "ref", "alt", "hgvs_c", "alt_fraction"])
            for g, c, p, r, x in vs:
                w.writerow(["clinvar", "acmg_sf_reportable", g, c, p, r, x, f"{c}:{p}{r}>{x}", "0.5"])
        out = os.path.join(a.work, f"{name}.primers.tsv")
        mem = os.path.join(a.work, f"{name}.mem")
        t0 = time.time()
        subprocess.run(["/usr/bin/time", "-f", "%M", "-o", mem, sys.executable, os.path.join(HERE, "..", "tools",
                        "wes_primers", "wes_primers.py"), "--findings", fin, "--reference", a.reference, "--bwa-index",
                        a.bwa_index, "--gnomad", a.gnomad, "--threads", str(a.threads), "--tsv", out], check=True)
        design_s = time.time() - t0
        peak = int(open(mem).read().split()[-1]) / 1024 ** 2
        rows = list(csv.DictReader((x for x in open(out) if not x.startswith("##")), delimiter="\t"))
        st = collections.Counter(r["status"] for r in rows)
        des = [r for r in rows if r["status"] == "designed"]
        t1 = time.time()
        sites = blast_sites(db, {r["left_primer"] for r in des} | {r["right_primer"] for r in des}, a.threads, a.work)
        blast_s = time.time() - t1
        off = []
        for r in des:
            c, se = r["amplicon"].split(":")
            s, e = map(int, se.split("-"))
            prods = wp.products(sites.get(r["left_primer"], []), sites.get(r["right_primer"], []))
            other = [x for x in prods if x != (c, s, e)]
            if other or (c, s, e) not in prods:
                off.append((r, other, (c, s, e) in prods))
        with open(os.path.join(a.work, f"{name}.blast_off_target.tsv"), "w") as f:
            for r, other, found in off:
                f.write(f"{r['gene']}\t{r['chrom']}:{r['pos']}\t{r['amplicon']}\tintended_found={found}\t"
                        + ",".join(f"{c}:{s}-{e}" for c, s, e in other[:5]) + "\n")
        segv = [r for r in rows if in_segdup(sd, r["chrom"], int(r["pos"]))]
        segd = [r for r in segv if r["status"] == "designed"]
        offk = {(r["chrom"], r["pos"], r["ref"], r["alt"]) for r, _o, _f in off}
        print("\t".join(map(str, [name, len(hg), len(rows), st["designed"], st["no_unique_pair"], st["no_pair"],
                                  st["not_designed"], len(des), len(off), len(segv), len(segd),
                                  sum((r["chrom"], r["pos"], r["ref"], r["alt"]) in offk for r in segd),
                                  f"{design_s:.0f}", f"{peak:.2f}", f"{blast_s:.0f}"])), flush=True)


if __name__ == "__main__":
    main()
