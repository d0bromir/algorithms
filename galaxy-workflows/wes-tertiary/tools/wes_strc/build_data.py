#!/usr/bin/env python3
"""Build wes_strc's data files (run once by the developers; the results are shipped with the tool).

data/strc_block.fa   GRCh38 chr15:43,590,001-43,650,000: STRC and CATSPER2, the part STRCP1/CATSPER2P1 repeats
data/strc_exons.tsv  the coding exons of STRC and CATSPER2 (canonical CDS, Ensembl 115; both genes are on the minus
                     strand, so exon 1 is the rightmost; checked by the start codon)
data/strc_psv.tsv    every single base in the coding exons +- 20 bp where the pseudogene copy's reference sequence
                     differs (the pseudogene copy aligned to the block with minimap2 asm20)

    build_data.py --reference GRCh38.fa --cds canonical_cds.bed [--chrom-prefix chr]
"""
import argparse
import os
import subprocess
import tempfile

import wes_strc as T

COMP = str.maketrans("ACGT", "TGCA")


def fetch(ref, region):
    out = subprocess.run(["samtools", "faidx", ref, region], capture_output=True, text=True, check=True).stdout
    return "".join(out.splitlines()[1:]).upper()


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--reference", required=True)
    ap.add_argument("--cds", required=True)
    ap.add_argument("--chrom-prefix", default="")
    a = ap.parse_args(argv)
    c = a.chrom_prefix + T.CHROM
    block = fetch(a.reference, f"{c}:{T.GENE_LOCUS[0]}-{T.GENE_LOCUS[1]}")
    os.makedirs(T.DATA, exist_ok=True)
    with open(T.BLOCK_FA, "w") as f:
        f.write(f">STRC_block GRCh38 chr15:{T.GENE_LOCUS[0]}-{T.GENE_LOCUS[1]}\n")
        for i in range(0, len(block), 60):
            f.write(block[i:i + 60] + "\n")
    exons = []
    for gene in T.GENES:
        rows = [l.split() for l in open(a.cds) if not l.startswith(("#", "track"))]
        cds = sorted(((int(t[1]) + 1, int(t[2])) for t in rows
                      if len(t) > 3 and t[3] == gene and t[0].replace("chr", "") == T.CHROM), reverse=True)
        s, e = cds[0]
        start = block[e - 3 - T.BLOCK_START + 1:e - T.BLOCK_START + 1][::-1].translate(COMP)
        assert start == "ATG", (gene, start)          # minus strand: the rightmost coding exon starts the protein
        for k, (s, e) in enumerate(cds, 1):
            assert T.GENE_LOCUS[0] < s and e < T.GENE_LOCUS[1]
            exons.append((gene, f"exon {k}", s, e))
    with open(T.EXONS, "w") as f:
        f.write("#gene\texon\tfirst\tlast (GRCh38, 1-based, coding part; numbered among the coding exons)\n")
        for x in exons:
            f.write("\t".join(map(str, x)) + "\n")
    ps = fetch(a.reference, f"{c}:{T.PSEUDO_LOCUS[0]}-{T.PSEUDO_LOCUS[1]}")
    with tempfile.TemporaryDirectory() as d:
        q = os.path.join(d, "p.fa")
        open(q, "w").write(">pseudo\n" + ps + "\n")
        sam = subprocess.run(["minimap2", "-ax", "asm20", "--secondary=no", T.BLOCK_FA, q],
                             capture_output=True, text=True, check=True).stdout
    psv = []
    for line in sam.splitlines():
        if line.startswith("@"):
            continue
        t = line.split("\t", 11)
        if int(t[1]) & 0x904:
            continue
        bases, (s, e) = T.read_bases(int(t[3]) - 1, t[5], t[9], None)
        print("pseudogene copy aligned over block", T.BLOCK_START + s, T.BLOCK_START + e)
        for i, b in sorted(bases.items()):
            p = T.BLOCK_START + i
            if b == block[i] or b not in "ACGT":
                continue
            for gene, ex, s2, e2 in exons:
                if s2 - T.SPLICE <= p <= e2 + T.SPLICE:
                    psv.append((gene, ex, p, block[i], b))
    with open(T.PSV, "w") as f:
        f.write("#gene\texon\tpos\tgene base\tpseudogene base\n")
        for x in psv:
            f.write("\t".join(map(str, x)) + "\n")
    for gene in T.GENES:
        print(gene, sum(1 for x in psv if x[0] == gene), "differing single bases in the coding exons +- 20 bp")


if __name__ == "__main__":
    main()
