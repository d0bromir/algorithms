#!/usr/bin/env python3
"""Evaluate wes_traits.

  genotypes  the tool's genotypes (its JSON files) against a VCF of the same person: another caller, or the GIAB
             benchmark (--bed: confident regions; a site in them without a record is homozygous reference)
  population the rules on the 1000 Genomes 30x genotypes (VCF/BCF with the trait sites), share of every result per
             population: a reversed allele shows as a wrong geography
  yloss      chromosome Y loss simulated in real male exomes (per-target depth files): Y depths thinned binomially

    traits_eval.py genotypes --tool wes_traits.py L1.json=L1.vcf.gz ... [--bed HG001.bed]
    traits_eval.py population --tool wes_traits.py --vcf sites.bcf --samples truth.tsv
    traits_eval.py yloss --males L2.bed L3.bed ... --females L1.bed ...
"""
import argparse
import collections
import importlib.util
import json
import random
import statistics
import subprocess


def load(path):
    s = importlib.util.spec_from_file_location("wt", path)
    m = importlib.util.module_from_spec(s)
    s.loader.exec_module(m)
    return m


def vcf_genotypes(t, vcf, sample=None):
    """{rs: {sample: alt dosage}} of the records that match a trait site's alleles"""
    names = subprocess.run(["bcftools", "query", "-l", vcf], capture_output=True, text=True, check=True).stdout.split()
    hdr = subprocess.run(["bcftools", "view", "-h", vcf], capture_output=True, text=True, check=True).stdout
    pre = "chr" if "##contig=<ID=chr" in hdr else ""
    reg = ",".join(f"{pre}{c}:{p}-{p}" for c, p, *_ in t.SITES.values())
    q = subprocess.run(["bcftools", "query", "-r", reg, "-f", "%CHROM\t%POS\t%REF\t%ALT[\t%GT]\n", vcf],
                       capture_output=True, text=True, check=True).stdout
    key = {(c, p, r, a): rs for rs, (c, p, r, a, *_) in t.SITES.items()}
    out = {}
    for line in q.splitlines():
        x = line.split("\t")
        for i, a in enumerate(x[3].split(","), 1):
            rs = key.get((x[0].removeprefix("chr"), int(x[1]), x[2], a))
            if rs:
                out[rs] = {n: None if "." in g else sum(h == str(i) for h in g.replace("|", "/").split("/"))
                           for n, g in zip(names, x[4:])}
    return out


def genotypes(a):
    t = load(a.tool)
    c = collections.Counter()
    for pair in a.pairs:
        js, vcf = pair.split("=")[:2]
        bed = pair.split("=")[2] if pair.count("=") == 2 else None
        d = json.load(open(js))
        mine = {s["rs"]: s for x in d["traits"] for s in x["sites"]}
        truth = vcf_genotypes(t, vcf)
        conf = None
        if bed:
            iv = collections.defaultdict(list)
            for line in open(bed):
                x = line.split()
                iv[x[0].removeprefix("chr")].append((int(x[1]), int(x[2])))
            conf = {rs for rs, (ch, p, *_) in t.SITES.items() if any(s < p <= e for s, e in iv[ch])}
        for rs, s in mine.items():
            if conf is not None and rs not in conf:
                c["outside the benchmark"] += 1
                continue
            if s["genotype"] is None:
                c["not read"] += 1
                continue
            got = t.genotypes({rs: s["reads"]})[rs]
            exp = next(iter(truth[rs].values())) if rs in truth else 0
            c["same" if got == exp else "different"] += 1
            c["same, not homozygous reference"] += got == exp != 0
            if got != exp:
                print("  differs:", js, rs, s["gene"], "tool", got, s["reads"], "VCF", exp)
    print(dict(c))


def population(a):
    t = load(a.tool)
    pop = {x[0]: x[1] for x in (line.rstrip("\n").split("\t") for line in open(a.samples))}
    gt = vcf_genotypes(t, a.vcf)
    print("sites found:", len(gt), "of", len(t.SITES), "missing:", sorted(set(t.SITES) - set(gt)))
    people = [s for s in next(iter(gt.values())) if s in pop]
    tab = collections.defaultdict(lambda: collections.defaultdict(collections.Counter))
    for s in people:
        for trait, res, *_ in t.rules({rs: gt[rs][s] if rs in gt else 0 for rs in t.SITES}):
            tab[trait][res][pop[s]] += 1
    size = collections.Counter(pop[s] for s in people)
    ps = [p for p in "CEU GBR FIN IBS TSI PJL GIH BEB CHB CHS JPT KHV YRI LWK GWD MXL PEL PUR".split() if size[p]]
    print("trait\tresult\t" + "\t".join(f"{p} ({size[p]})" for p in ps))
    for trait, r in tab.items():
        for res, c in r.items():
            print(trait, res, *[f"{100 * c[p] / size[p]:.0f}" for p in ps], sep="\t")


def yloss(a):
    par = [(10000, 2781479), (56887902, 57217415)]

    def rd(p):
        return {(x[0], int(x[1]), int(x[2])): float(x[-1]) for x in (line.split("\t") for line in open(p))}

    def frac(d, ys, m, keep=1.0, rng=None):
        v = [d[k] for k in ys]
        if keep < 1:
            v = [sum(rng.random() < keep for _ in range(round(x * (k[2] - k[1]) / 100))) / ((k[2] - k[1]) / 100) if x else 0
                 for x, k in zip(v, ys)]
        return statistics.quantiles(v, n=4)[2] / m  # as wes_cnv: 75th percentile of the Y targets over the autosomal median
    men = {p: rd(p) for p in a.males}
    ys = [k for k in next(iter(men.values())) if k[0] == "Y" and not any(s <= k[1] < e for s, e in par)]
    med = {p: statistics.median(v for k, v in d.items() if k[0] not in ("X", "Y", "MT")) for p, d in men.items()}
    base = {p: frac(men[p], ys, med[p]) for p in men}
    rng = random.Random(1)
    for loss in (0, .05, .1, .15, .2, .25, .3, .4, .5):
        r = [frac(men[p], ys, med[p], 1 - loss, rng) / statistics.median(v for q, v in base.items() if q != p)
             for p in men for _ in range(20 if loss else 1)]
        print(f"cells without Y {100 * loss:.0f}%: Y ratio {min(r):.2f}-{max(r):.2f}; flagged (< {a.cut}) {sum(x < a.cut for x in r)}/{len(r)}")


def main():
    ap = argparse.ArgumentParser()
    sp = ap.add_subparsers(dest="cmd", required=True)
    p = sp.add_parser("genotypes")
    p.add_argument("--tool", required=True)
    p.add_argument("pairs", nargs="+", help="tool.json=person.vcf.gz[=confident.bed]")
    p = sp.add_parser("population")
    for x in ("--tool", "--vcf", "--samples"):
        p.add_argument(x, required=True)
    p = sp.add_parser("yloss")
    p.add_argument("--males", nargs="+", required=True, help="per-target depth (mosdepth regions BED)")
    p.add_argument("--cut", type=float, default=0.85)
    a = ap.parse_args()
    {"genotypes": genotypes, "population": population, "yloss": yloss}[a.cmd](a)


if __name__ == "__main__":
    main()
