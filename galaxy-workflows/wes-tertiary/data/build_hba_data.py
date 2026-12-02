#!/usr/bin/env python3
"""Data files of tools/wes_hba: the alpha-globin cluster's coding exons and the control exons.

globin_exons.tsv: the coding exons of HBZ, HBM, HBA2, HBA1 and HBQ1 (Ensembl canonical transcripts,
canonical_cds.GRCh38.<release>.bed of install.sh), numbered in genomic order per gene. HBA2 and HBA1 are near
identical, so their exons are paired (exon 1 of HBA2 with exon 1 of HBA1, ...) and counted together.
control_exons.bed: canonical coding exons of chr16 at 0.2-1.5 Mb (16p13.3, GC-rich like the globin cluster), outside
the cluster (140-200 kb) and segmental duplications (GRCh38_segdups.bed), at least 80 bp long: their depth is the
two-copy reference.

    build_hba_data.py --cds canonical_cds.GRCh38.115.bed --segdups GRCh38_segdups.bed --out DIR
"""
import argparse
import os

GENES = ("HBZ", "HBM", "HBA2", "HBA1", "HBQ1")
CONTROL = (200_000, 1_500_000)
CLUSTER = (140_000, 200_000)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    for k in ("cds", "segdups", "out"):
        ap.add_argument("--" + k, required=True)
    a = ap.parse_args(argv)
    os.makedirs(a.out, exist_ok=True)
    ex = {g: [] for g in GENES}
    cds = []
    for line in open(a.cds):
        c, s, e, g = line.rstrip("\n").split("\t")[:4]
        if c.replace("chr", "") != "16":
            continue
        if g in ex:
            ex[g].append((int(s), int(e)))
        cds.append((int(s), int(e), g))
    assert all(len(v) == 3 for v in ex.values()), {g: len(v) for g, v in ex.items()}
    with open(os.path.join(a.out, "globin_exons.tsv"), "w") as f:
        f.write("# alpha-globin cluster coding exons, GRCh38 (Ensembl canonical); HBA2 and HBA1 exons are paired\n"
                "#gene\texon\tchrom\tstart\tend\n")
        for g in GENES:
            for i, (s, e) in enumerate(sorted(ex[g]), 1):
                f.write(f"{g}\texon{i}\t16\t{s}\t{e}\n")
    sd = []
    for line in open(a.segdups):
        t = line.split("\t")
        if t[0].replace("chr", "") == "16":
            sd.append((int(t[1]), int(t[2])))
    n = 0
    with open(os.path.join(a.out, "control_exons.bed"), "w") as f:
        for s, e, g in sorted(set(cds)):
            if e - s < 80 or not (CONTROL[0] <= s and e <= CONTROL[1]) or s < CLUSTER[1] and e > CLUSTER[0]:
                continue
            if any(s < y and e > x for x, y in sd):
                continue
            f.write(f"16\t{s}\t{e}\t{g}\n")
            n += 1
    print(f"{sum(len(v) for v in ex.values())} globin exons; {n} control exons")


if __name__ == "__main__":
    main()
