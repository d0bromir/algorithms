#!/usr/bin/env python3
"""Positive controls for repeat expansions in exomes: simulated heterozygous expansions in GIAB exomes.

No public exome of a patient with a repeat expansion was available, so for each repeat (--repeats: the interpretable
repeats of tests/repeats_eval.py) an expanded allele is simulated: the reference flanks (+-1 kb) around the repeat
with the motif repeated to the target size: just inside the pathogenic range (pathogenic minimum + 5) and a large
expansion longer than a read (max(pathogenic minimum, 50) + 50 units). wgsim makes paired 150 bp reads of it
(insert 350, error 0.2 %) at half the locus's depth in the background exome; all simulated reads are aligned in one
run with BWA-MEM (GRCh38 primary assembly), as the workflow aligns, and merged with half of the background exome's
reads at the locus (a heterozygote). ExpansionHunter then sizes the repeat. Reported: the larger allele called,
whether it is in the pathogenic range, and the reads that lie entirely in the repeat.

    repeats_simulate.py --catalog repeat_catalog.grch38.json --loci repeat_loci.tsv --reference ref.fa
        --bwa-index Homo_sapiens.GRCh38.dna.primary_assembly.fa --bams DIR --out DIR --eh ExpansionHunter --bwa bwa
"""
import argparse
import collections
import json
import os
import re
import statistics
import subprocess

BACKGROUNDS = ("HG003", "HG006", "NA12892")
FLANK = 1000


def sh(*cmd, **kw):
    return subprocess.run(cmd, check=True, capture_output=True, text=True, **kw).stdout


def motif_of(structure):
    m = re.match(r"\(([ACGTN]+)\)", structure)
    return m.group(1).replace("N", "C") if m else None


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    for k in ("catalog", "loci", "reference", "bwa-index", "bams", "out", "eh", "bwa"):
        ap.add_argument("--" + k, required=True)
    a = ap.parse_args(argv)
    os.makedirs(a.out, exist_ok=True)
    cat = {}
    for x in json.load(open(a.catalog)):
        ids = x.get("VariantId") or [x["LocusId"]]
        regs = x["ReferenceRegion"] if isinstance(x["ReferenceRegion"], list) else [x["ReferenceRegion"]]
        for vid, reg in zip(ids if isinstance(ids, list) else [ids], regs):
            cat[vid] = (x, reg)
    loci = [l.rstrip("\n").split("\t") for l in open(a.loci) if not l.startswith("#")]
    cases = []
    for t in loci:
        vid, _loc, gene, _dis, _inh, nmax, pmin, _flag, status = t[:9]
        if status not in ("interpretable", "screened", "candidate") or vid not in cat or pmin in ("", "None"):
            continue
        x, reg = cat[vid]
        mot = motif_of(x["LocusStructure"]) if len(x["LocusStructure"].split(")")) <= 2 else None
        if not mot:
            continue
        pmin = int(pmin)
        for size in (pmin + 5, max(pmin, 50) + 50):
            cases.append((vid, gene, reg, mot, pmin, size))
    print(f"{len(cases)} simulated expansions of {len({c[0] for c in cases})} repeats")
    fq1, fq2 = open(os.path.join(a.out, "sim_1.fq"), "w"), open(os.path.join(a.out, "sim_2.fq"), "w")
    depth = {}
    for b in BACKGROUNDS:
        for i, (vid, gene, reg, mot, pmin, size) in enumerate(cases):
            ch, se = reg.split(":")
            s, e = (int(x) for x in se.split("-"))
            key = (b, reg)
            if key not in depth:
                cov = sh("samtools", "depth", "-a", "-r", f"{ch}:{max(1, s - 300)}-{e + 300}",
                         os.path.join(a.bams, b + ".bam")).splitlines()
                depth[key] = statistics.median([int(l.split("\t")[2]) for l in cov]) if cov else 0
            seq_l = "".join(sh("samtools", "faidx", a.reference, f"{ch}:{s - FLANK}-{s}").split("\n")[1:])
            seq_r = "".join(sh("samtools", "faidx", a.reference, f"{ch}:{e + 1}-{e + FLANK}").split("\n")[1:])
            hap = seq_l + mot * size + seq_r
            fa = os.path.join(a.out, f"hap{i}.fa")
            open(fa, "w").write(f">h\n{hap}\n")
            n = max(20, int(depth[key] / 2 * len(hap) / 300))
            o1, o2 = os.path.join(a.out, "t1.fq"), os.path.join(a.out, "t2.fq")
            sh("wgsim", "-e", "0.002", "-r", "0", "-R", "0", "-d", "350", "-s", "50", "-N", str(n), "-1", "150", "-2",
               "150", "-S", str(i + 1), fa, o1, o2)
            for src, dst in ((o1, fq1), (o2, fq2)):
                for k, line in enumerate(open(src)):
                    dst.write(f"@{b}|{i}|{line[1:]}" if k % 4 == 0 else line)
    fq1.close()
    fq2.close()
    bam = os.path.join(a.out, "sim.bam")
    if not os.path.exists(bam + ".bai"):
        p1 = subprocess.Popen([a.bwa, "mem", "-t", "16", "-R", "@RG\\tID:sim\\tSM:sim", a.bwa_index,
                               os.path.join(a.out, "sim_1.fq"), os.path.join(a.out, "sim_2.fq")], stdout=subprocess.PIPE)
        subprocess.run(["samtools", "sort", "-@", "8", "-o", bam], stdin=p1.stdout, check=True)
        p1.wait()
        sh("samtools", "index", bam)
    res = []
    for b in BACKGROUNDS:
        for i, (vid, gene, reg, mot, pmin, size) in enumerate(cases):
            ch, se = reg.split(":")
            s, e = (int(x) for x in se.split("-"))
            region = f"{ch}:{max(1, s - 3000)}-{e + 3000}"
            mine = os.path.join(a.out, f"{b}.{i}.sim.bam")
            half = os.path.join(a.out, f"{b}.{i}.bg.bam")
            mix = os.path.join(a.out, f"{b}.{i}.mix.bam")
            names = os.path.join(a.out, "names.txt")
            sim_sam = sh("samtools", "view", "-h", bam, region)
            keep = "\n".join(l for l in sim_sam.splitlines() if l.startswith("@") or l.startswith(f"{b}|{i}|"))
            subprocess.run(["samtools", "view", "-b", "-o", mine, "-"], input=keep + "\n", text=True, check=True)
            sh("samtools", "view", "-b", "-s", f"{i + 7}.5", "-o", half, os.path.join(a.bams, b + ".bam"), region)
            sh("samtools", "merge", "-f", "-o", mix, half, mine)
            sh("samtools", "index", mix)
            one = {"LocusId": cat[vid][0]["LocusId"], "LocusStructure": cat[vid][0]["LocusStructure"],
                   "ReferenceRegion": cat[vid][0]["ReferenceRegion"], "VariantType": cat[vid][0]["VariantType"]}
            if "VariantId" in cat[vid][0]:
                one["VariantId"] = cat[vid][0]["VariantId"]
            cj = os.path.join(a.out, "one.json")
            json.dump([one], open(cj, "w"))
            pre = os.path.join(a.out, f"{b}.{i}.eh")
            subprocess.run([a.eh, "--reads", mix, "--reference", a.reference, "--variant-catalog", cj,
                            "--output-prefix", pre, "--sex", "female"], capture_output=True)
            d = json.load(open(pre + ".json")) if os.path.exists(pre + ".json") else {}
            var = next((v for loc in d.get("LocusResults", {}).values() for k, v in loc.get("Variants", {}).items()
                        if k == vid), {})
            g = var.get("Genotype")
            big = max(int(x) for x in g.split("/")) if g else None
            irr = sum(int(y) for _x, y in re.findall(r"\((\d+), (\d+)\)", var.get("CountsOfInrepeatReads", "") or ""))
            res.append((b, vid, gene, pmin, size, big, g, var.get("GenotypeConfidenceInterval"), irr))
            for f in (mine, half, mix, mix + ".bai"):
                if os.path.exists(f):
                    os.remove(f)
    by = collections.defaultdict(list)
    for b, vid, gene, pmin, size, big, g, ci, irr in res:
        kind = "just pathogenic" if size == pmin + 5 else "long (beyond a read)"
        by[kind].append(big is not None and big >= pmin)
        print(f"  {b} {gene:10s} {vid:28s} simulated {size:4d} (pathogenic >= {pmin}): called {g} CI {ci} "
              f"in-repeat reads {irr} -> {'detected' if big is not None and big >= pmin else 'MISSED'}")
    for k, v in by.items():
        print(f"{k}: {sum(v)}/{len(v)} ({100 * sum(v) / len(v):.0f} %) in the pathogenic range")
    json.dump(res, open(os.path.join(a.out, "simulate.json"), "w"))


if __name__ == "__main__":
    main()
