#!/usr/bin/env python3
"""Mask the copies of GRCh38 that make reads of real genes unmappable (MAPQ 0) in an Ensembl primary assembly.

    mask_reference.py --fasta GRCh38.ensembl115.primary_assembly.fa --exclusions GRC_exclusions.bed --out masked.fa

Two kinds of sequence are there twice in the assembly although a person has them once:
  * the pseudoautosomal regions, on X and on Y (SHOX, CSF2RA, CRLF2, ...): the Y copy is masked, as in the analysis
    sets of NCBI and in hs38DH;
  * the regions the Genome Reference Consortium declares a false duplication or a contamination (chromosome 21: CBS,
    CRYAA, U2AF1, SIK1, ...): `GCA_000001405.15_GRCh38_GRC_exclusions.bed` of NCBI, the wrong copy masked.
Masked bases become N, so every coordinate stays as it was. Standard library only; works on an uncompressed FASTA.
"""
import argparse
import collections
import re
import sys

# GRCh38 pseudoautosomal regions on Y (0-based, half-open)
PAR_Y = [("Y", 10000, 2781479, "PAR1"), ("Y", 56887902, 57217415, "PAR2")]


def ensembl_name(c):
    """chr21 -> 21, chr22_KI270734v1_random -> KI270734.1, chrUn_KI270752v1 -> KI270752.1; None for alt contigs"""
    m = re.search(r"_((?:KI|GL)\d+)v(\d+)(_alt)?", c)
    if m:
        return None if m.group(3) else f"{m.group(1)}.{m.group(2)}"
    return {"chrM": "MT"}.get(c, c[3:] if c.startswith("chr") else c)


def regions(path):
    out = collections.defaultdict(list)
    for c, s, e, why in PAR_Y:
        out[c].append((s, e, why))
    for line in open(path):
        t = line.split()
        if len(t) < 3 or not t[0].startswith("chr") or not t[1].isdigit():
            continue
        c = ensembl_name(t[0])
        if c:
            out[c].append((int(t[1]), int(t[2]), t[3] if len(t) > 3 else ""))
    return {c: sorted(v) for c, v in out.items()}


def mask(lines, regs, out):
    """write the FASTA lines with the regions as N -> {sequence: masked bases}"""
    done, reg, pos, name = collections.Counter(), [], 0, None
    for line in lines:
        if line.startswith(">"):
            name = line[1:].split()[0]
            reg, pos = regs.get(name, []), 0
            out.write(line)
            continue
        seq = line.rstrip("\n")
        end = pos + len(seq)
        for s, e, _why in reg:
            a, b = max(s, pos) - pos, min(e, end) - pos
            if a < b:
                done[name] += b - a - seq.count("N", a, b)
                seq = seq[:a] + "N" * (b - a) + seq[b:]
        out.write(seq + "\n")
        pos = end
    return done


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--fasta", required=True)
    ap.add_argument("--exclusions", required=True, help="GCA_000001405.15_GRCh38_GRC_exclusions.bed (NCBI)")
    ap.add_argument("--out", required=True)
    a = ap.parse_args(argv)
    regs = regions(a.exclusions)
    with open(a.fasta) as f, open(a.out, "w", newline="\n") as o:
        done = mask(f, regs, o)
    for c in sorted(regs):
        print(c, "regions:", len(regs[c]), "bases newly masked:", done[c])
    if not done["21"] and not done["Y"]:
        sys.exit("nothing was masked on 21 and Y: are the names Ensembl names (21, Y), and is it GRCh38?")


if __name__ == "__main__":
    main()
