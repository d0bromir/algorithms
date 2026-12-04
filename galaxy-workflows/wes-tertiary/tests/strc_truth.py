#!/usr/bin/env python3
"""STRC and CATSPER2 copies from phased assemblies (truth for strc_eval.py).

Source: the HPRC release 2 assemblies, aligned to GRCh38 by the HPRC with winnowmap, read remotely (as
paralog_truth.py does) over one window from unique sequence left of STRC to unique sequence right of STRCP1, so a
deletion between the two copies stays inside it. Per haplotype the contig spanning the window is cut between its
anchors (stitched when the alignment is split); a haplotype without one has no truth. The piece is aligned to
wes_strc's block (minimap2 asm20, supplementary alignments kept): each alignment of at least MIN_COPY bp is one copy
of the block (gene or pseudogene). At each of the tool's differing sites a copy has the gene's base ("G"), the
pseudogene's ("P"), another ("O") or does not cover it ("-").

A copy counts as an intact gene copy of STRC (or CATSPER2) when its alignment spans the gene's coding region (first
to last coding exon) and it has the gene's base at more than half of the gene's covered differing sites. Small indels
inside an exon do not make a copy non-intact (the first rule, every exon aligned base by base, counted a recurrent
12-bp in-frame deletion at STRC exon 6 and a 3-bp one in exon 1 as lost copies; README section 7).

    strc_truth.py measure --index r2_grch38.csv --assemblies assemblies.csv --samples ids.txt --tool wes_strc.py
        --cache truth_strc.jsonl [--jobs 8]
    strc_truth.py recount --tool wes_strc.py --cache truth_strc.jsonl
    strc_truth.py reference --tool wes_strc.py --reference GRCh38.fa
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

WINDOW = {"chrom": "15", "window": (43560000, 43780000)}
MIN_COPY = 5000
W = {}


def load_tool(path):
    spec = importlib.util.spec_from_file_location("wes_strc", path)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def init(tool):
    T = load_tool(tool)
    W.update(T=T, block=T.load_block(), exons=T.load_exons(), psv=T.load_psv(),
             tmp=tempfile.mkdtemp(prefix="strctruth"))


def copies(seq):
    """each alignment of the piece to the block: {"span", "strand", "exons" covered whole, "sites": "GP-O..."}"""
    T, block = W["T"], W["block"]
    q = os.path.join(W["tmp"], f"q{os.getpid()}.fa")
    open(q, "w").write(">piece\n" + seq + "\n")
    sam = subprocess.run(["minimap2", "-ax", "asm20", "--secondary=no", T.BLOCK_FA, q],
                         capture_output=True, text=True, check=True).stdout
    out = []
    for line in sam.splitlines():
        if line.startswith("@"):
            continue
        t = line.split("\t", 11)
        flag = int(t[1])
        if flag & 0x104 or t[5] == "*":
            continue
        bases, (a, b) = T.read_bases(int(t[3]) - 1, t[5], t[9], None)
        if b - a + 1 < MIN_COPY:
            continue
        s = ""
        for _gene, _ex, p, g, pb in W["psv"]:
            x = bases.get(p - T.BLOCK_START)
            s += "-" if x is None else "G" if x == g else "P" if x == pb else "O"
        ex = [f"{gene} {n}" for gene, n, s0, e0 in W["exons"]
              if all((i - T.BLOCK_START) in bases for i in range(s0, e0 + 1))]
        out.append({"span": [T.BLOCK_START + a, T.BLOCK_START + b], "strand": "-" if flag & 16 else "+",
                    "exons": ex, "sites": s})
    return out


def intact(copy, gene, psv, exons):
    """is the copy an intact copy of the gene: it spans the gene's coding region, the gene's base at most
    differing sites"""
    lo = min(s for ge, _n, s, _e in exons if ge == gene)
    hi = max(e for ge, _n, _s, e in exons if ge == gene)
    if not (copy["span"][0] <= lo and hi <= copy["span"][1]):
        return False
    got = [copy["sites"][i] for i, x in enumerate(psv) if x[0] == gene and copy["sites"][i] != "-"]
    return bool(got) and sum(1 for c in got if c == "G") > len(got) / 2


def recount(path, tool):
    """the intact copies of a cached truth file again, with the current rule"""
    init(tool)
    out = []
    for line in open(path):
        x = json.loads(line)
        if "copies" in x:
            x["intact"] = {g: sum(intact(c, g, W["psv"], W["exons"]) for c in x["copies"]) for g in W["T"].GENES}
        out.append(json.dumps(x))
    open(path, "w").write("\n".join(out) + "\n")


def measure_one(job):
    sample, hap, loc, fasta = job
    url = loc.replace("s3://human-pangenomics/", PT.S3)
    c, (L, R) = WINDOW["chrom"], WINDOW["window"]
    res = {"sample": sample, "hap": hap}
    sl = os.path.join(W["tmp"], f"{sample}.{hap}.bam")
    try:
        subprocess.run(["samtools", "view", "-b", "-o", sl, "-X", url, url + ".bai", f"chr{c}:{L - 5000}-{R + 5000}"],
                       check=True, capture_output=True, timeout=600)
        subprocess.run(["samtools", "index", sl], check=True)
        seq, why = PT.segment(sl, fasta.replace("s3://human-pangenomics/", PT.S3), WINDOW)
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
    cs = copies(seq)
    res.update(contig=why, length=len(seq), copies=cs,
               intact={g: sum(intact(x, g, W["psv"], W["exons"]) for x in cs) for g in W["T"].GENES})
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
            if i % 20 == 0:
                print(i, x["sample"], x["hap"], x.get("error") or (x["length"], x["intact"]), flush=True)


def reference(a):
    init(a.tool)
    with pysam.FastaFile(a.reference) as fa:
        c = WINDOW["chrom"] if WINDOW["chrom"] in fa.references else "chr" + WINDOW["chrom"]
        seq = fa.fetch(c, WINDOW["window"][0] - 1, WINDOW["window"][1]).upper()
    for x in copies(seq):
        print(x["span"], x["strand"], len(x["exons"]), "exons whole", x["sites"],
              {g: intact(x, g, W["psv"], W["exons"]) for g in W["T"].GENES})


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    m = sub.add_parser("measure")
    for k in ("index", "assemblies", "tool", "cache"):
        m.add_argument("--" + k, required=True)
    m.add_argument("--samples")
    m.add_argument("--jobs", type=int, default=8)
    rc = sub.add_parser("recount")
    for k in ("tool", "cache"):
        rc.add_argument("--" + k, required=True)
    r = sub.add_parser("reference")
    for k in ("tool", "reference"):
        r.add_argument("--" + k, required=True)
    a = ap.parse_args(argv)
    if a.cmd == "recount":
        recount(a.cache, a.tool)
        return
    {"measure": measure, "reference": reference}[a.cmd](a)


if __name__ == "__main__":
    main()
