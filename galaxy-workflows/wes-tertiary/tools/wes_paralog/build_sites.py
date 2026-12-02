#!/usr/bin/env python3
"""Build data/paralog_sites.tsv: the sites where a gene and its pseudogene differ, for wes_paralog.py.

Run once by the developers (needs minimap2 and pysam; the result is shipped with the tool). The gene's GRCh38 span
(with FLANK bp either side) is aligned with minimap2 (asm20) to a window holding both copies; the hit that is not the
gene itself is the pseudogene. Every difference between the two (substitutions, insertions, deletions) is a site;
differences closer than MERGE bp are one site, so that each site has an identical base on both copies either side
(its anchors) and a read is classified by the sequence it carries between them.
A site is labelled with the ClinVar pathogenic or likely pathogenic variants of the gene whose alternate allele is
the pseudogene's sequence there ('full': the variant turns the gene's sequence into the pseudogene's; 'part': it brings
it closer, by edit distance, as one of several differences of the site). These are the pseudogene-derived alleles
(gene conversions and the 5' ends of gene-pseudogene fusions).

It also writes data/control_exons.bed: the coding exons (canonical CDS, merged per exon) of each gene's CONTROL span on
the same chromosome, outside segmental duplications, which the depth of the sites is measured against.

    build_sites.py --reference GRCh38.fa --clinvar clinvar.vcf.gz --names names.tsv --out data/paralog_sites.tsv
        --cds canonical_cds.bed --segdups segdups.bed --controls data/control_exons.bed
"""
import argparse
import os
import re
import subprocess
import tempfile

import pysam

GENES = {
    # gene: chrom, gene span (1-based, inclusive), window holding the gene and the pseudogene, pseudogene name
    "CYP21A2": ("6", 32038265, 32041670, 31990000, 32050000, "CYP21A1P"),
    "GBA1": ("1", 155234452, 155244627, 155205000, 155250000, "GBAP1"),
}
# control spans: unique coding sequence near each gene, away from the MHC (HLA depth varies with the haplotypes)
CONTROL = {"CYP21A2": ("6", 34000000, 37000000), "GBA1": ("1", 153500000, 157500000)}
FLANK = 200
MERGE = 12


def controls(cds, segdups, out):
    dup = []
    for line in open(segdups):
        t = line.split("\t")
        dup.append((t[0].replace("chr", ""), int(t[1]), int(t[2])))
    n = 0
    with open(out, "w") as f:
        for line in open(cds):
            c, s, e, g = line.rstrip("\n").split("\t")[:4]
            s, e = int(s), int(e)
            for gene, (cc, lo, hi) in CONTROL.items():
                if c == cc and lo <= s and e <= hi and e - s >= 60 and g not in GENES \
                        and not any(dc == c and ds < e and s < de for dc, ds, de in dup):
                    f.write(f"{c}\t{s}\t{e}\t{g}\t{gene}\n")
                    n += 1
    print("control exons", n)
PATHOGENIC = re.compile(r"CLNSIG=(Pathogenic|Likely_pathogenic|Pathogenic/Likely_pathogenic)[;|]")


def edit(a, b):
    prev = list(range(len(b) + 1))
    for i, x in enumerate(a, 1):
        cur = [i]
        for j, y in enumerate(b, 1):
            cur.append(min(prev[j] + 1, cur[j - 1] + 1, prev[j - 1] + (x != y)))
        prev = cur
    return prev[-1]


def cs_events(cs, q0, t0):
    """differences of a minimap2 cs string as (query offset, query end, target offset, target end)"""
    ev, q, t = [], q0, t0
    for op, val in re.findall(r"([:*+\-])([0-9]+|[acgtn]+)", cs):
        if op == ":":
            q += int(val)
            t += int(val)
        elif op == "*":
            ev.append((q, q + 1, t, t + 1))
            q += 1
            t += 1
        elif op == "+":
            ev.append((q, q + len(val), t, t))
            q += len(val)
        else:
            ev.append((q, q, t, t + len(val)))
            t += len(val)
    return ev


def clusters(ev):
    out = []
    for e in ev:
        if out and e[0] - out[-1][1] < MERGE:
            out[-1] = (out[-1][0], e[1], out[-1][2], e[3])
        else:
            out.append(e)
    return out


def clinvar(path, chrom, s, e):
    out = []
    with pysam.TabixFile(path) as tb:
        for line in tb.fetch(chrom, s - 1, e):
            t = line.split("\t")
            if PATHOGENIC.search(t[7] + ";"):
                for alt in t[4].split(","):
                    if re.fullmatch(r"[ACGT]+", alt):
                        out.append((int(t[1]), t[3], alt, t[2]))
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--reference", required=True)
    ap.add_argument("--clinvar", required=True)
    ap.add_argument("--names", help="ClinVar id -> variant name (tab-separated), for the labels")
    ap.add_argument("--out", required=True)
    ap.add_argument("--cds", required=True, help="canonical CDS exons (chrom, start, end, gene)")
    ap.add_argument("--segdups", required=True)
    ap.add_argument("--controls", required=True)
    a = ap.parse_args(argv)
    controls(a.cds, a.segdups, a.controls)
    names = {}
    if a.names:
        for line in open(a.names):
            if line.strip() and not line.startswith("#"):
                k, v = line.rstrip("\n").split("\t")[:2]
                names[k] = v
    tmp = tempfile.mkdtemp(prefix="psites")
    fa = pysam.FastaFile(a.reference)
    rows = []
    for gene, (c, gs, ge, ws, we, para) in GENES.items():
        q0 = gs - FLANK
        query = fa.fetch(c, q0 - 1, ge + FLANK).upper()
        target = fa.fetch(c, ws - 1, we).upper()
        open(os.path.join(tmp, "q.fa"), "w").write(">q\n" + query + "\n")
        open(os.path.join(tmp, "t.fa"), "w").write(">t\n" + target + "\n")
        paf = subprocess.run(["minimap2", "-c", "--cs", "-x", "asm20", "-N", "20", "-p", "0.2", "--secondary=yes",
                              os.path.join(tmp, "t.fa"), os.path.join(tmp, "q.fa")],
                             capture_output=True, text=True, check=True).stdout
        hits = [x.split("\t") for x in paf.splitlines()]
        hits = [h for h in hits if h[4] == "+" and abs(ws + int(h[7]) - q0) > 1000]
        h = max(hits, key=lambda h: int(h[9]))
        cs = next(x[5:] for x in h[12:] if x.startswith("cs:Z:"))
        cv = clinvar(a.clinvar, c, gs - FLANK, ge + FLANK)
        n_lab = 0
        for qa, qb, ta, tb in clusters(cs_events(cs, int(h[2]), int(h[7]))):
            gstr, pstr = query[qa:qb], target[ta:tb]
            # anchors: the identical base either side (1-based genomic positions)
            g_left, g_right = q0 + qa - 1, q0 + qb
            p_left, p_right = ws + ta - 1, ws + tb
            labels = []
            for pos, ref, alt, vid in cv:
                off = pos - (q0 + qa)
                if off < -1 or off + len(ref) > len(gstr) + 1:
                    continue
                # the variant applied to the site's gene sequence (with its anchors)
                full_g = query[qa - 1:qb + 1]
                o = pos - (q0 + qa - 1)
                if o < 0 or o + len(ref) > len(full_g) or full_g[o:o + len(ref)] != ref:
                    continue
                applied = full_g[:o] + alt + full_g[o + len(ref):]
                full_p = target[ta - 1:tb + 1]
                if applied == full_p:
                    labels.append(f"{vid}:full")
                elif edit(applied, full_p) < edit(full_g, full_p):
                    labels.append(f"{vid}:part")
            if labels:
                n_lab += 1
            name = "; ".join(sorted({names[l.split(':')[0]] for l in labels if l.split(':')[0] in names}))
            rows.append((gene, para, c, g_left, g_right, gstr or "-", p_left, p_right, pstr or "-",
                         ",".join(labels), name))
        print(gene, para, "sites", sum(1 for r in rows if r[0] == gene), "pathogenic", n_lab,
              "identity", round(int(h[9]) / int(h[10]), 4))
    with open(a.out, "w") as f:
        f.write("#gene\tparalog\tchrom\tgene_left\tgene_right\tgene_seq\tparalog_left\tparalog_right\tparalog_seq"
                "\tclinvar\tname\n")
        for r in rows:
            f.write("\t".join(map(str, r)) + "\n")


if __name__ == "__main__":
    main()
