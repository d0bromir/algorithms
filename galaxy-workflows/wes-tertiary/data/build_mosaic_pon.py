#!/usr/bin/env python3
"""Panel of normals for wes_mosaic: the sites where low allele-fraction candidates recur across exomes.

    build_mosaic_pon.py --min-samples 2 [--add giab_pon.vcf] pon.vcf scan1.tsv scan2.tsv ...

Each scan is the TSV of `wes_mosaic.py --all` on one exome of the laboratory (same capture kit and pipeline; the
exomes should not be related to the patients analysed later). A site with a candidate in at least --min-samples
exomes is a recurrent artefact of the kit, the chemistry or the alignment, and wes_mosaic --pon drops it. --add
merges the sites of another panel (e.g. the GIAB panel), which then carry PON_N=. unless the scans have them too.
With three GIAB exomes and --min-samples 2 the false calls of a pure exome fell from 22 to 20 (tuning). With 10 of
the laboratory's Twist Exome 2.5 exomes, --min-samples 2 and the GIAB panel added, a held-out exome gave 2-5 times
fewer calls than with the GIAB panel alone and no variant found in read mixtures was lost (README section 7).
Chromosome names are written as Ensembl names (1, MT) whatever the scans use. Standard library only.
"""
import argparse
import collections
import csv


def norm(c):
    return "MT" if c == "chrM" else c[3:] if c.startswith("chr") else c


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("out")
    ap.add_argument("scans", nargs="+")
    ap.add_argument("--min-samples", type=int, default=2)
    ap.add_argument("--add", action="append", default=[], help="another panel (VCF) whose sites are merged in")
    a = ap.parse_args(argv)
    n = collections.Counter()
    for path in a.scans:
        n.update({(norm(r["chrom"]), int(r["pos"])) for r in csv.DictReader(open(path), delimiter="\t")})
    keep = {k: str(c) for k, c in n.items() if c >= a.min_samples}
    added = 0
    for path in a.add:
        for ln in open(path):
            if ln[0] != "#":
                t = ln.split("\t", 2)
                k = (norm(t[0]), int(t[1]))
                if k not in keep:
                    keep[k] = "."
                    added += 1
    with open(a.out, "w", newline="\n") as f:
        f.write("##fileformat=VCFv4.2\n")
        f.write(f"##source=build_mosaic_pon.py ({len(a.scans)} exomes, sites in >= {a.min_samples}"
                + (f"; plus {', '.join(a.add)}" if a.add else "") + ")\n")
        f.write('##INFO=<ID=PON_N,Number=1,Type=String,Description="Exomes with a low allele-fraction candidate '
                '(. = only in an added panel)">\n')
        f.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        for c, p in sorted(keep, key=lambda k: (k[0].zfill(3) if k[0].isdigit() else k[0], k[1])):
            f.write(f"{c}\t{p}\t.\tN\t.\t.\t.\tPON_N={keep[(c, p)]}\n")
    print(f"{len(keep) - added} sites in >= {a.min_samples} of {len(a.scans)} exomes, {added} added -> {a.out}")


if __name__ == "__main__":
    main()
