#!/usr/bin/env python3
"""Data files of tools/wes_smn: the SMN1/SMN2 differing sites, the paired coding exons and the control exons.

smn_sites.tsv: the 16 sites where SMN1 and SMN2 differ (SMNCopyNumberCaller data/SMN_SNP_38.txt, Illumina,
Apache-2.0), GRCh38, without the chr prefix; c.840C>T in exon 7 (SMN1 C, SMN2 T) decides which gene a copy is.
smn_exons.tsv: the SMN1 and SMN2 coding exons of the Ensembl canonical transcripts (canonical_cds.GRCh38.<release>.bed
of install.sh), paired in order (exon 1 ... exon 7).
control_exons.bed: canonical coding exons of chr5 at 55-69 Mb and 72-85 Mb, outside segmental duplications
(GRCh38_segdups.bed) and at least 80 bp long: their depth is the two-copy reference for the SMN exons.

    build_smn_data.py --snp SMN_SNP_38.txt --cds canonical_cds.GRCh38.115.bed --segdups GRCh38_segdups.bed --out DIR
"""
import argparse
import os

CONTROL = ((55_000_000, 69_000_000), (72_000_000, 85_000_000))


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    for k in ("snp", "cds", "segdups", "out"):
        ap.add_argument("--" + k, required=True)
    a = ap.parse_args(argv)
    os.makedirs(a.out, exist_ok=True)
    with open(os.path.join(a.out, "smn_sites.tsv"), "w") as f:
        f.write("# SMN1/SMN2 differing sites, GRCh38 (SMNCopyNumberCaller data/SMN_SNP_38.txt, Illumina, Apache-2.0)\n"
                "#pos_smn1\tbase_smn1\tpos_smn2\tbase_smn2\tannotation\n")
        for line in open(a.snp):
            t = line.split()
            if line.startswith("#") or len(t) < 6:
                continue
            f.write("\t".join([t[1], t[2], t[3], t[4], t[5]]) + "\n")
    ex = {"SMN1": [], "SMN2": []}
    cds = []
    for line in open(a.cds):
        c, s, e, g = line.rstrip("\n").split("\t")[:4]
        c = c.replace("chr", "")
        if g in ex:
            ex[g].append((int(s), int(e)))
        if c == "5":
            cds.append((int(s), int(e), g))
    assert len(ex["SMN1"]) == len(ex["SMN2"]) == 8, {g: len(v) for g, v in ex.items()}
    with open(os.path.join(a.out, "smn_exons.tsv"), "w") as f:
        f.write("#exon\tchrom\tstart_smn1\tend_smn1\tstart_smn2\tend_smn2\n")
        names = ["exon1", "exon2a", "exon2b", "exon3", "exon4", "exon5", "exon6", "exon7"]
        for n, (s1, e1), (s2, e2) in zip(names, sorted(ex["SMN1"]), sorted(ex["SMN2"])):
            f.write(f"{n}\t5\t{s1}\t{e1}\t{s2}\t{e2}\n")
    sd = []
    for line in open(a.segdups):
        t = line.split("\t")
        if t[0].replace("chr", "") == "5":
            sd.append((int(t[1]), int(t[2])))
    n = 0
    with open(os.path.join(a.out, "control_exons.bed"), "w") as f:
        for s, e, g in sorted(set(cds)):
            if e - s < 80 or not any(lo <= s and e <= hi for lo, hi in CONTROL):
                continue
            if any(s < y and e > x for x, y in sd):
                continue
            f.write(f"5\t{s}\t{e}\t{g}\n")
            n += 1
    print(f"{sum(1 for l in open(a.snp) if not l.startswith('#') and l.strip())} sites; 8 exon pairs; {n} control exons")


if __name__ == "__main__":
    main()
