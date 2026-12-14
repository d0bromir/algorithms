#!/usr/bin/env python3
"""Does the person's own gnomAD group help (ROADMAP item 28)?

  filter    the ClinVar benchmark (tests/acmg_clinvar_set.py), tuning half = odd chromosomes and X, held-out half = even:
            variants that pass today's frequency cut-off (overall AF and highest FAF95 < 1 %) and would fail with the
            person's own group's FAF95 added, for a person of each group
  carriers  1000 Genomes people: carriers seen per gene and group against the carrier frequency predicted from gnomAD
            for that group, for the most affected group and overall, from the same alleles

    ancestry_freq_eval.py filter ANNOTATED.vcf truth.tsv groups.tsv.gz
    ancestry_freq_eval.py carriers alleles.tsv people.tsv genotypes.tsv
"""
import collections
import gzip
import math
import sys

GROUPS = ("afr", "amr", "asj", "eas", "fin", "mid", "nfe", "sas")


def faf95(ac, an):
    """Lower bound of the frequency: the largest AF whose Poisson chance of >= ac alleles is <= 5 % (Whiffin et al. 2017)."""
    if not an or ac < 1:
        return 0.0
    lo, hi = 0.0, float(ac)
    for _ in range(50):
        m = (lo + hi) / 2
        t, s = math.exp(-m) if m < 700 else 0.0, 0.0
        if m >= 700 or ac > 400:  # normal approximation
            s = 0.5 * math.erfc(-(ac - 1 + 0.5 - m) / math.sqrt(2 * m)) if m > 0 else 1.0
        else:
            for k in range(ac):
                s += t
                t *= m / (k + 1)
        lo, hi = (m, hi) if s >= 0.95 else (lo, m)
    return lo / an


def read_groups(path):
    with gzip.open(path, "rt") as f:
        col = {c: i for i, c in enumerate(f.readline().rstrip("\n").split("\t"))}
        out = {}
        for line in f:
            t = line.rstrip("\n").split("\t")
            num = lambda x: int(x) if x not in (".", "") else 0
            out[tuple(t[:4])] = {g: (num(t[col["AC_" + g]]), num(t[col["AN_" + g]])) for g in GROUPS}
    return out


def filter_eval(vcf, truth, groups, cut=0.01):
    gr = read_groups(groups)
    cls = {}
    for line in open(truth):
        t = line.rstrip("\n").split("\t")
        cls[tuple(t[:4])] = (t[5], int(t[6]) if t[6].isdigit() else 0, t[7])
    res = {h: collections.Counter() for h in ("tune", "holdout")}
    lost = collections.defaultdict(list)
    for line in open(vcf):
        if line[0] == "#":
            continue
        t = line.split("\t", 8)
        k = (t[0], t[1], t[3], t[4])
        if k not in cls:
            continue
        info = dict(x.split("=", 1) for x in t[7].split(";") if "=" in x)
        fr = [float(x) for x in (info.get("gnomAD_AF", "."), info.get("gnomAD_FAF95", ".")) if x not in (".", "")]
        half = "tune" if t[0] == "X" or int(t[0]) % 2 else "holdout"
        side = "PLP" if cls[k][0] in ("P", "LP") else "BLB"
        res[half][side, "all"] += 1
        if fr and max(fr) >= cut:
            continue
        res[half][side, "pass"] += 1
        g = gr.get(k)
        for x in GROUPS if g else ():
            q = faf95(*g[x])
            if q >= cut:
                res[half][side, x] += 1
                if side == "PLP":
                    lost[half].append((x, *k, cls[k][2], cls[k][0], f"{g[x][0]}/{g[x][1]}"))
    for h in ("tune", "holdout"):
        print(f"## {h}")
        for side in ("BLB", "PLP"):
            c = res[h]
            print(side, "all", c[side, "all"], "passing today", c[side, "pass"], "| removed with the own group:",
                  " ".join(f"{x}:{c[side, x]} ({100 * c[side, x] / max(1, c[side, 'pass']):.2f}%)" for x in GROUPS))
        for x in lost[h]:
            print("   P/LP lost:", *x)


def carriers(alleles, people, genotypes):
    """alleles.tsv: chrom pos ref alt gene AF grpmax_AF then AC:AN per group; people.tsv: sample group;
    genotypes.tsv: header chrom pos ref alt sample...; GT per sample"""
    q, gene = {}, {}
    for line in open(alleles):
        t = line.rstrip("\n").split("\t")
        gene[tuple(t[:4])] = t[4]
        q[tuple(t[:4])] = {"all": float(t[5]), "max": float(t[6]),
                           **{g: (lambda a, b: a / b if b else 0.0)(*map(int, x.split(":"))) for g, x in zip(GROUPS, t[7:])}}
    grp = dict(line.split() for line in open(people))
    seen = collections.defaultdict(set)
    with open(genotypes) as f:
        names = f.readline().rstrip("\n").split("\t")[4:]
        size = collections.Counter(grp[n] for n in names if n in grp)
        for line in f:
            t = line.rstrip("\n").split("\t")
            k = tuple(t[:4])
            if k in gene:
                for n, x in zip(names, t[4:]):
                    if "1" in x and n in grp:
                        seen[gene[k], grp[n]].add(n)
    pred = collections.defaultdict(collections.Counter)
    for k, g in gene.items():
        for what, x in q[k].items():
            pred[what][g] += 2 * x
    print("group\tpeople\tcarriers seen (gene x person)\tpredicted: own group\tmost affected group\toverall\tmean |error| per gene: own\tmax\toverall")
    tot = collections.Counter()
    genes = sorted(set(gene.values()))
    for g in GROUPS:
        if not size[g]:
            continue
        n = size[g]
        obs = {x: len(seen[x, g]) for x in genes}
        row = [sum(obs.values())] + [sum(pred[w][x] for x in genes) * n for w in (g, "max", "all")]
        err = [sum(abs(obs[x] - n * pred[w][x]) for x in genes) / len(genes) for w in (g, "max", "all")]
        print(g, n, row[0], *[f"{x:.0f}" for x in row[1:]], *[f"{x:.3f}" for x in err], sep="\t")
        for i, x in enumerate(row):
            tot[i] += x
    print("all", sum(size.values()), tot[0], *[f"{tot[i]:.0f}" for i in (1, 2, 3)], sep="\t")


if __name__ == "__main__":
    {"filter": filter_eval, "carriers": carriers}[sys.argv[1]](*sys.argv[2:])
