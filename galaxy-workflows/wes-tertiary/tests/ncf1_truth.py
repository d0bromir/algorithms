#!/usr/bin/env python3
"""NCF1-like copies with and without the GT at c.75_76 from phased assemblies (truth for ncf1_eval.py).

Source: the HPRC release 2 assemblies, aligned to GRCh38 by the HPRC with winnowmap, read remotely (as
paralog_truth.py does) over one window from left of NCF1C to right of NCF1B (the three copies lie in the Williams-
Beuren repeats, which invert and recombine, so one window holds all three whatever their order). Per haplotype the
contig spanning the window is cut between its anchors (stitched when its alignment is split). When no contig spans it
(the assemblies often break in these repeats), three windows are used instead, each copy +- LOCAL bp, and the
haplotype counts only when a contig spans each of the three; otherwise it has no truth. The piece is aligned to
wes_ncf1's block (minimap2 asm20, supplementary alignments kept): each alignment of at least MIN_COPY bp that covers
the c.75_76 site is one NCF1-like copy (gene or pseudogene). At each of the tool's sites a copy has NCF1's sequence
("G"), a pseudogene's ("P"), another ("O") or does not cover it ("-").

The truth is the number of copies with NCF1's GTGT at c.75_76 ("GT copies"), whichever locus they lie at: that is
what the tool measures. Normally one per haplotype (NCF1); a haplotype with none carries NCF1 c.75_76delGT.

    ncf1_truth.py measure --index r2_grch38.csv --assemblies assemblies.csv --samples ids.txt --tool wes_ncf1.py
        --cache truth_ncf1.jsonl [--jobs 8]
    ncf1_truth.py reference --tool wes_ncf1.py --reference GRCh38.fa
"""
import argparse
import importlib.util
import json
import multiprocessing
import os
import subprocess
import tempfile

import pysam

import paralog_truth as PT

WINDOW = {"chrom": "7", "window": (73100000, 75260000)}
LOCAL = 30000         # the fallback: one window per copy, the copy +- LOCAL bp
MIN_COPY = 5000
W = {}


def load_tool(path):
    spec = importlib.util.spec_from_file_location("wes_ncf1", path)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def init(tool):
    T = load_tool(tool)
    W.update(T=T, sites=T.load_sites(), tmp=tempfile.mkdtemp(prefix="ncf1truth"))


def copies(seq):
    """each alignment of the piece to the block covering the c.75_76 site: {"piece": [start, end], "span",
    "strand", "sites": "GP-O...", "gt": the sequence at c.75_76}"""
    T = W["T"]
    q = os.path.join(W["tmp"], f"q{os.getpid()}.fa")
    open(q, "w").write(">piece\n" + seq + "\n")
    sam = subprocess.run(["minimap2", "-ax", "asm20", "--secondary=no", T.BLOCK_FA, q],
                         capture_output=True, text=True, check=True).stdout
    want = sorted({x for s in W["sites"] for x in (s["left"] - T.BLOCK_START, s["right"] - T.BLOCK_START)})
    dis = T.disease_site(W["sites"])
    out = []
    for line in sam.splitlines():
        if line.startswith("@"):
            continue
        t = line.split("\t", 11)
        flag = int(t[1])
        if flag & 0x104 or t[5] == "*":
            continue
        pos0 = int(t[3]) - 1
        span = sum(int(n) for n, op in T.CIGAR.findall(t[5]) if op in "MD=X")
        if span < MIN_COPY:
            continue
        m = T.ref_to_query(pos0, t[5], want)
        sq = t[9]
        s, gt = "", None
        for x in W["sites"]:
            a, b = x["left"] - T.BLOCK_START, x["right"] - T.BLOCK_START
            if a in m and b in m:
                between = sq[m[a] + 1:m[b]]
                s += {"gene": "G", "pseudo": "P"}.get(T.allele_of(x, between), "O")
                if x is dis:
                    gt = between
            else:
                s += "-"
        if gt is None:
            continue
        clip = int(T.CIGAR.findall(t[5])[0][0]) if T.CIGAR.findall(t[5])[0][1] in "SH" else 0
        out.append({"span": [T.BLOCK_START + pos0, T.BLOCK_START + pos0 + span - 1],
                    "strand": "-" if flag & 16 else "+",
                    "query_clip": clip, "sites": s, "gt": gt})
    return out


def count(cs):
    dis = W["T"].disease_site(W["sites"])
    return {"copies": len(cs), "gt": sum(1 for c in cs if c["gt"] == dis["gene"]),
            "delgt": sum(1 for c in cs if c["gt"] in dis["pseudo"])}


def measure_one(job):
    sample, hap, loc, fasta = job
    url = loc.replace("s3://human-pangenomics/", PT.S3)
    c, (L, R) = WINDOW["chrom"], WINDOW["window"]
    res = {"sample": sample, "hap": hap}
    sl = os.path.join(W["tmp"], f"{sample}.{hap}.bam")
    try:
        subprocess.run(["samtools", "view", "-b", "-o", sl, "-X", url, url + ".bai", f"chr{c}:{L - 5000}-{R + 5000}"],
                       check=True, capture_output=True, timeout=900)
        subprocess.run(["samtools", "index", sl], check=True)
        fa = fasta.replace("s3://human-pangenomics/", PT.S3)
        seq, why = PT.segment(sl, fa, WINDOW)
        if seq is None:                     # fall back on three windows, one per copy; all three must be spanned
            T = W["T"]
            pieces = []
            for s0, e0 in [T.GENE_LOCUS] + list(T.PSEUDO_LOCI.values()):
                p, w = PT.segment(sl, fa, {"chrom": c, "window": (s0 - LOCAL, e0 + LOCAL)})
                pieces.append((p, w))
            if all(p for p, _w in pieces):
                seq, why = [p for p, _w in pieces], "three windows: " + "; ".join(w for _p, w in pieces)
    except Exception as e:  # noqa: BLE001 - recorded as no truth
        res["error"] = str(e)[:200]
        return res
    finally:
        for p in (sl, sl + ".bai"):
            if os.path.exists(p):
                os.remove(p)
    if seq is None:
        res["error"] = why
        return res
    cs = copies(seq) if isinstance(seq, str) else [x for p in seq for x in copies(p)]
    res.update(contig=why, length=len(seq) if isinstance(seq, str) else sum(len(p) for p in seq), copy_list=cs,
               **count(cs))
    return res


def measure(a):
    want = set(open(a.samples).read().split()) if a.samples else None
    done = set()
    if os.path.exists(a.cache):
        for line in open(a.cache):
            x = json.loads(line)
            done.add((x["sample"], x["hap"]))
    fastas = {}
    for line in open(a.assemblies):
        t = line.rstrip("\n").split(",")
        if t[0] != "sample_id":
            fastas[(t[0], t[1])] = t[-1]
    jobs = []
    for line in open(a.index):
        t = line.rstrip("\n").split(",")
        if t[0] == "sample_id" or (want and t[0] not in want) or (t[0], t[1]) in done:
            continue
        jobs.append((t[0], t[1], t[3], fastas[(t[0], t[1])]))
    print(len(jobs), "haplotypes to measure", flush=True)
    with multiprocessing.Pool(a.jobs, init, (a.tool,)) as p, open(a.cache, "a") as out:
        for i, x in enumerate(p.imap_unordered(measure_one, jobs)):
            out.write(json.dumps(x) + "\n")
            out.flush()
            if i % 10 == 0:
                print(i, x["sample"], x["hap"], x.get("error") or (x["length"], x["copies"], x["gt"]), flush=True)


def reference(a):
    init(a.tool)
    with pysam.FastaFile(a.reference) as fa:
        c = WINDOW["chrom"] if WINDOW["chrom"] in fa.references else "chr" + WINDOW["chrom"]
        seq = fa.fetch(c, WINDOW["window"][0] - 1, WINDOW["window"][1]).upper()
    cs = copies(seq)
    for x in cs:
        print(x)
    print(count(cs))


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    m = sub.add_parser("measure")
    for k in ("index", "assemblies", "tool", "cache"):
        m.add_argument("--" + k, required=True)
    m.add_argument("--samples")
    m.add_argument("--jobs", type=int, default=8)
    r = sub.add_parser("reference")
    for k in ("tool", "reference"):
        r.add_argument("--" + k, required=True)
    a = ap.parse_args(argv)
    {"measure": measure, "reference": reference}[a.cmd](a)


if __name__ == "__main__":
    main()
