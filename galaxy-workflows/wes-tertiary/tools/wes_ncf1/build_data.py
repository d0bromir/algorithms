#!/usr/bin/env python3
"""Build wes_ncf1's data files (run once by the developers; the results are shipped with the tool).

data/ncf1_block.fa   GRCh38 chr7:74,770,001-74,792,000: NCF1 and its flanks, the part NCF1B and NCF1C repeat
data/ncf1_exons.tsv  NCF1's coding exons (canonical CDS, Ensembl 115; plus strand, checked by the start codon)
data/ncf1_sites.tsv  every place in the coding exons +- 20 bp where a pseudogene copy's reference sequence differs,
                     as the sequence between two anchor bases identical in all three copies; an indel is widened over
                     any repeat it can slide in, so that any placement of the gap in a read gives the same sequence

    build_data.py --reference GRCh38.fa --cds canonical_cds.bed [--chrom-prefix chr]
"""
import argparse
import os
import subprocess
import tempfile

import wes_ncf1 as T


def fetch(ref, region):
    out = subprocess.run(["samtools", "faidx", ref, region], capture_output=True, text=True, check=True).stdout
    return "".join(out.splitlines()[1:]).upper()


def align(block_fa, seq):
    """(block index -> query index of an aligned base, insertions {block index: inserted sequence after it},
    the query sequence as aligned)"""
    with tempfile.TemporaryDirectory() as d:
        q = os.path.join(d, "p.fa")
        open(q, "w").write(">pseudo\n" + seq + "\n")
        sam = subprocess.run(["minimap2", "-ax", "asm20", "--secondary=no", block_fa, q],
                             capture_output=True, text=True, check=True).stdout
    best = None
    for line in sam.splitlines():
        if line.startswith("@"):
            continue
        t = line.split("\t", 11)
        if int(t[1]) & 0x904:
            continue
        span = sum(int(n) for n, op in T.CIGAR.findall(t[5]) if op in "MD=X")
        if best is None or span > best[0]:
            best = (span, int(t[3]) - 1, t[5], t[9])
    _span, r, cig, qs = best
    m, ins, q = {}, {}, 0
    for n, op in T.CIGAR.findall(cig):
        n = int(n)
        if op in "M=X":
            for k in range(n):
                m[r + k] = q + k
            r += n
            q += n
        elif op == "I":
            ins[r - 1] = qs[q:q + n]
            q += n
        elif op == "S":
            q += n
        elif op == "D":
            r += n
    return m, ins, qs


def shiftable(gene, allele, left):
    """an indel between gene and allele (same anchors) that could also be placed one base further out"""
    d = len(gene) - len(allele)
    if d > 0:
        return gene[d:] == allele if left else gene[:-d] == allele
    if d < 0:
        return allele[-d:] == gene if left else allele[:d] == gene
    return False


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
        f.write(f">NCF1_block GRCh38 chr7:{T.GENE_LOCUS[0]}-{T.GENE_LOCUS[1]}\n")
        for i in range(0, len(block), 60):
            f.write(block[i:i + 60] + "\n")
    rows = [l.split() for l in open(a.cds) if not l.startswith(("#", "track"))]
    cds = sorted((int(t[1]) + 1, int(t[2])) for t in rows
                 if len(t) > 3 and t[3] == "NCF1" and t[0].replace("chr", "") == T.CHROM)
    s0 = cds[0][0] - T.BLOCK_START
    assert block[s0:s0 + 3] == "ATG", block[s0:s0 + 3]      # plus strand: the leftmost coding exon starts the protein
    exons = [(f"exon {k}", s, e) for k, (s, e) in enumerate(cds, 1)]
    with open(T.EXONS, "w") as f:
        f.write("#exon\tfirst\tlast (GRCh38, 1-based, coding part; numbered among the coding exons)\n")
        for x in exons:
            f.write("\t".join(map(str, x)) + "\n")
    copies = {}
    for name, (s, e) in T.PSEUDO_LOCI.items():
        copies[name] = align(T.BLOCK_FA, fetch(a.reference, f"{c}:{s}-{e}"))
        m = copies[name][0]
        print(name, "aligned over block", T.BLOCK_START + min(m), T.BLOCK_START + max(m))

    def good(i):
        return all(i in m and qs[m[i]] == block[i] for m, _ins, qs in copies.values())

    def differs(i):           # block base i differs (mismatch or deleted) or is followed by an insertion in a copy
        return any(i not in m or qs[m[i]] != block[i] or i in ins for m, ins, qs in copies.values())

    zones = [(s - T.BLOCK_START - T.SPLICE, e - T.BLOCK_START + T.SPLICE) for _x, s, e in exons]
    raw = []
    for lo, hi in zones:
        for i in range(lo, hi + 1):
            if not differs(i):
                continue
            a0 = i if good(i) else i - 1     # good(i): only an insertion after i
            b0 = i + 1
            raw.append((a0, b0))
    raw.sort()
    merged = []
    for x, y in raw:                         # merge overlapping intervals, then move anchors to good bases
        if merged and x < merged[-1][1]:
            merged[-1] = (merged[-1][0], max(merged[-1][1], y))
        else:
            merged.append((x, y))
    sites, last = [], None
    for x, y in merged:
        while True:                          # anchors on good bases, then out over any repeat an indel can slide in
            while not good(x):
                x -= 1
            while not good(y):
                y += 1
            al = {n: (block[x + 1:y], qs[m[x] + 1:m[y]]) for n, (m, _ins, qs) in copies.items()}
            if any(shiftable(block[x] + g, block[x] + p, True) for g, p in al.values()):
                x -= 1
            elif any(shiftable(g + block[y], p + block[y], False) for g, p in al.values()):
                y += 1
            else:
                break
        if last and x < last[1]:
            last = (last[0], max(last[1], y))
            sites[-1] = last
        else:
            last = (x, y)
            sites.append(last)
    out = []
    ex2 = exons[1][1] - T.BLOCK_START
    for x, y in sites:
        gene = block[x + 1:y]
        alleles = {n: qs[m[x] + 1:m[y]] for n, (m, _ins, qs) in copies.items()}
        diff = [n for n, s in alleles.items() if s != gene]
        if not diff:
            continue
        inside = [ex for ex, s, e in exons
                  if s - T.SPLICE <= T.BLOCK_START + x + 1 and T.BLOCK_START + y - 1 <= e + T.SPLICE]
        exon = inside[0] if inside else "flank"
        disease = abs(x - ex2) < 10 and all(len(alleles[n]) == len(gene) - 2 for n in copies) and "GT" in gene
        out.append((exon, T.BLOCK_START + x, T.BLOCK_START + y, gene or "-",
                    ",".join(sorted({alleles[n] or "-" for n in diff})), ",".join(diff),
                    T.DISEASE if disease else ""))
    assert sum(1 for r in out if r[6]) == 1, [r for r in out if abs(r[1] - T.BLOCK_START - ex2) < 30]
    with open(T.SITES, "w") as f:
        f.write("#exon\tleft_anchor\tright_anchor\tNCF1_sequence\tpseudogene_sequences\tdiffering_copies\tvariant\n")
        for r in out:
            f.write("\t".join(map(str, r)) + "\n")
    print(len(out), "sites in the coding exons +- 20 bp;", sum(1 for r in out if len(r[3]) != len(r[4].split(",")[0])),
          "with an indel")
    print("disease site:", [r for r in out if r[6]])


if __name__ == "__main__":
    main()
