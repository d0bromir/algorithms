"""A FASTQ workflow run against an earlier one and the DRAGEN-based report (ROADMAP item 55).

    python3 tests/fastq_release_eval.py findings NEW.tsv DRAGEN.tsv [OLD.tsv]
    python3 tests/fastq_release_eval.py calls NEW.vcf[.gz] OLD.vcf[.gz]

findings: variants that both reports list for the same gene with the same genotype must have the same category, ACMG class and
codes (condition 3); with OLD, the rows of the read-based typing tools are compared with it (condition 4). calls: share of the
old raw calls (allele and genotype) found again, and of the new ones known before (condition 2). Prints no patient's variant
unless --show is given."""
import collections, csv, gzip, sys

SHOW = "--show" in sys.argv
KEY = ("chrom", "pos", "ref", "alt", "gene", "genotype")
SAME = ("category", "acmg_class", "acmg_codes")
TYPING = ("hla", "blood", "haplo", "kir", "pms2", "hba", "pgx")


def rows(p):
    with open(p, encoding="utf-8") as f:
        return [r for r in csv.DictReader(f, delimiter="\t") if r["category"] != "report_meta"]


def norm(gt):
    return "/".join(sorted((gt or "").replace("|", "/").split("/")))


def by_variant(rs):
    out = collections.defaultdict(set)
    for r in rs:
        if r["pos"] and r["ref"] and r["alt"] and r["genotype"]:
            out[tuple(norm(r[k]) if k == "genotype" else r[k] for k in KEY)].add(tuple(r[k] or "" for k in SAME))
    return out


def findings(new, dragen, old=None):
    a, b = by_variant(rows(new)), by_variant(rows(dragen))
    both = sorted(set(a) & set(b))
    diff = [k for k in both if a[k] != b[k]]
    print(f"variants listed: new {len(a)}, DRAGEN {len(b)}, both with the same genotype {len(both)}; "
          f"same category, class and codes {len(both) - len(diff)} ({100 * (len(both) - len(diff)) / max(1, len(both)):.2f} %)")
    what = collections.Counter()
    for k in diff:
        x, y = sorted(a[k]), sorted(b[k])
        what[", ".join(n for i, n in enumerate(SAME) if {t[i] for t in x} != {t[i] for t in y}) or "combination"] += 1
        if SHOW:
            print("  ", k, "new", x, "DRAGEN", y)
    print("  differ in:", dict(what))
    if old:
        cut = lambda p: collections.Counter((r["category"], r["gene"], r["genotype"], r["note"]) for r in rows(p)
                                            if any(t in r["category"].lower() for t in TYPING))
        n, o = cut(new), cut(old)
        print(f"typing rows: new {sum(n.values())}, old {sum(o.values())}, same {sum((n & o).values())}")
        if SHOW:
            for t, c in (("only new", n - o), ("only old", o - n)):
                for k in c:
                    print("  ", t, k)
    return len(both), len(diff)


def calls(p):
    out = collections.Counter()
    with (gzip.open if p.endswith("gz") else open)(p, "rt") as f:
        for line in f:
            if line[0] != "#":
                t = line.rstrip("\n").split("\t")
                out[(t[0], t[1], t[3], t[4], norm(t[9].split(":")[0]) if len(t) > 9 else "")] += 1
    return out


def compare_calls(new, old):
    n, o = calls(new), calls(old)
    same = sum((n & o).values())
    print(f"raw calls: new {sum(n.values())}, old {sum(o.values())}, same {same}: "
          f"{100 * same / max(1, sum(o.values())):.3f} % of the old, {100 * same / max(1, sum(n.values())):.3f} % of the new")
    return same


if __name__ == "__main__":
    args = [x for x in sys.argv[1:] if x != "--show"]
    if len(args) < 3:
        sys.exit(__doc__)
    (findings if args[0] == "findings" else compare_calls)(*args[1:])
