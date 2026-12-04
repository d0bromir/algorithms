#!/usr/bin/env python3
"""Copies of PMS2's last 20 kb (exons 11-15 and PMS2CL) and their variants, from phased assemblies (truth for
pms2_eval.py).

Source: the HPRC release 2 assemblies, aligned to GRCh38 by the HPRC with winnowmap, read remotely over two windows
(as paralog_truth.py does): around PMS2's block and around PMS2CL. Per haplotype and window, the contig spanning the
window is cut between its anchors (stitched when the alignment is split); a window without one has no truth.
The piece is aligned to wes_pms2's block (minimap2 asm20, supplementary alignments kept): each alignment of at least
MIN_COPY bp is one copy of the block. Each copy is read over the targets (coding exons 11-15 +- 20 bp) with the
tool's own read_events (indels left-aligned the same way): its differences from the block, and which exons it covers
whole. Differences that are PMS2CL's own reference sequence (data/pms2_psv.tsv) are kept here and removed in the
evaluation, as the tool removes them.

    pms2_truth.py measure --index r2_grch38.csv --assemblies assemblies.csv --samples ids.txt --tool wes_pms2.py
        --cache truth_pms2.jsonl [--jobs 8]
    pms2_truth.py reference --tool wes_pms2.py --reference GRCh38.fa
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

WINDOWS = {"PMS2": {"chrom": "7", "window": (5962000, 5996000)},
           "PMS2CL": {"chrom": "7", "window": (6728000, 6762000)}}
MIN_COPY = 2000
W = {}


def load_tool(path):
    spec = importlib.util.spec_from_file_location("wes_pms2", path)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def init(tool):
    T = load_tool(tool)
    W.update(T=T, block=T.load_block(), exons=T.load_exons(), tmp=tempfile.mkdtemp(prefix="pms2truth"))


def copies(seq):
    """each alignment of the piece to the block: {"span", "strand", "exons" covered whole, "variants"}"""
    T, block = W["T"], W["block"]
    tg = T.targets(W["exons"])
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
        (a, b), bases, ind = T.read_events(block, int(t[3]) - 1, t[5], t[9], None, 0, len(block) - 1)
        if b - a + 1 < MIN_COPY:
            continue
        var = set()
        for i, x in bases.items():
            if x != block[i] and T.in_targets(T.BLOCK_START + i, tg):
                var.add(f"{T.BLOCK_START + i}:{block[i]}:{x}")
        for i, r, al in ind:
            p = T.BLOCK_START + i
            if T.in_targets(p, tg) or T.in_targets(p + 1, tg):
                var.add(f"{p}:{r}:{al}")
        # an exon is covered when the alignment spans it and every base of it is aligned (no deletion inside)
        ex = [n for n, s, e in W["exons"]
              if a <= s - T.BLOCK_START and e - T.BLOCK_START <= b
              and all((i - T.BLOCK_START) in bases for i in range(s, e + 1))]
        out.append({"span": [T.BLOCK_START + a, T.BLOCK_START + b], "strand": "-" if flag & 16 else "+",
                    "exons": ex, "variants": sorted(var)})
    return out


def measure_one(job):
    sample, hap, loc, fasta = job
    url = loc.replace("s3://human-pangenomics/", PT.S3)
    res = {"sample": sample, "hap": hap}
    for name, g in WINDOWS.items():
        c, (L, R) = g["chrom"], g["window"]
        sl = os.path.join(W["tmp"], f"{sample}.{hap}.{name}.bam")
        try:
            subprocess.run(["samtools", "view", "-b", "-o", sl, "-X", url, url + ".bai",
                            f"chr{c}:{L - 5000}-{R + 5000}"], check=True, capture_output=True, timeout=600)
            subprocess.run(["samtools", "index", sl], check=True)
            seq, why = PT.segment(sl, fasta.replace("s3://human-pangenomics/", PT.S3), g)
        except Exception as e:  # noqa: BLE001 - recorded as no truth
            res[name] = {"error": str(e)[:200]}
            continue
        finally:
            for p in (sl, sl + ".bai"):
                if os.path.exists(p):
                    os.remove(p)
        res[name] = {"error": why} if seq is None else {"contig": why, "length": len(seq), "copies": copies(seq)}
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
                print(i, x["sample"], x["hap"],
                      {k: x[k].get("error") or [len(c["variants"]) for c in x[k]["copies"]] for k in WINDOWS},
                      flush=True)


def reference(a):
    init(a.tool)
    with pysam.FastaFile(a.reference) as fa:
        for name, g in WINDOWS.items():
            c = g["chrom"] if g["chrom"] in fa.references else "chr" + g["chrom"]
            seq = fa.fetch(c, g["window"][0] - 1, g["window"][1]).upper()
            for x in copies(seq):
                print(name, x["span"], x["strand"], x["exons"], len(x["variants"]), x["variants"][:8])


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
