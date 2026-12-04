#!/usr/bin/env python3
"""Build wes_pms2's data files (run once by the developers; the results are shipped with the tool).

data/pms2_block.fa   GRCh38 chr7:5,970,001-5,990,000: PMS2's last 20 kb, the part PMS2CL copies
data/pms2_exons.tsv  PMS2's coding exons 11-15 (canonical CDS, Ensembl 115; the gene is on the minus strand, so
                     exon 15 is the leftmost)
data/pms2_psv.tsv    every place in the block where PMS2CL's reference sequence differs (PMS2CL aligned to the block
                     with minimap2 asm20, read the way wes_pms2 reads a read; indels left-aligned)

    build_data.py --reference GRCh38.fa --cds canonical_cds.bed [--chrom-prefix chr]
"""
import argparse
import os
import subprocess
import tempfile

import wes_pms2 as T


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
    block = fetch(a.reference, f"{c}:{T.PMS2_LOCUS[0]}-{T.PMS2_LOCUS[1]}")
    os.makedirs(T.DATA, exist_ok=True)
    with open(T.BLOCK_FA, "w") as f:
        f.write(f">PMS2_block GRCh38 chr7:{T.PMS2_LOCUS[0]}-{T.PMS2_LOCUS[1]}\n")
        for i in range(0, len(block), 60):
            f.write(block[i:i + 60] + "\n")
    cds = []
    for line in open(a.cds):
        t = line.split()
        if t[3] == "PMS2" and t[0].replace("chr", "") == T.CHROM:
            cds.append((int(t[1]) + 1, int(t[2])))
    cds.sort()
    with open(T.EXONS, "w") as f:
        f.write("#exon\tfirst\tlast (GRCh38, 1-based, coding part)\n")
        for k, (s, e) in enumerate(cds[:5]):
            assert T.PMS2_LOCUS[0] < s and e < T.PMS2_LOCUS[1]
            f.write(f"exon {15 - k}\t{s}\t{e}\n")
    cl = fetch(a.reference, f"{c}:{T.PMS2CL_LOCUS[0]}-{T.PMS2CL_LOCUS[1]}")
    with tempfile.TemporaryDirectory() as d:
        q = os.path.join(d, "cl.fa")
        open(q, "w").write(">PMS2CL\n" + cl + "\n")
        sam = subprocess.run(["minimap2", "-ax", "asm20", "--secondary=no", T.BLOCK_FA, q],
                             capture_output=True, text=True, check=True).stdout
    psv = set()
    for line in sam.splitlines():
        if line.startswith("@"):
            continue
        t = line.split("\t", 11)
        if int(t[1]) & 0x904:
            continue
        (s, e), bases, ind = T.read_events(block, int(t[3]) - 1, t[5], t[9], None, 0, len(block) - 1)
        for i, b in bases.items():
            if b != block[i]:
                psv.add((T.BLOCK_START + i, block[i], b))
        for i, r, al in ind:
            psv.add((T.BLOCK_START + i, r, al))
        print("PMS2CL aligned over block", T.BLOCK_START + s, T.BLOCK_START + e)
    tg = T.targets(T.load_exons())
    with open(T.PSV, "w") as f:
        f.write("#pos\tref (PMS2)\talt (PMS2CL)\tin exons 11-15 +-20 bp\n")
        for p, r, al in sorted(psv):
            f.write(f"{p}\t{r}\t{al}\t{int(T.in_targets(p, tg))}\n")
    print(len(psv), "PMS2CL differences,", sum(T.in_targets(p, tg) for p, _r, _a in psv), "in the targets")


if __name__ == "__main__":
    main()
