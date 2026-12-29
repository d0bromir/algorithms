"""The disease a ClinVar variant is named after, against ClinGen's expert panels (ROADMAP item 58; README section 7).

    python3 tests/condition_eval.py tune|holdout clinvar.vcf.gz erepo_variants.tsv gencc-submissions.tsv [MODE]

P/LP variants with at least two real names, the panel's disease among them. tune: odd chromosomes and X, modes A-E;
holdout: even chromosomes, MODE only."""
import collections, csv, gzip, os, resource, sys, time
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "tools", "wes_clinical_report"))
import conditions as C

part, vcf, erepo, gencc = sys.argv[1:5]
modes = "ABCDE" if part == "tune" else sys.argv[5]
t0 = time.time()
panel = collections.defaultdict(set)
with open(erepo, encoding="utf-8") as f:
    for r in csv.DictReader((l for l in f if not l.startswith("#")), delimiter="\t"):
        panel[r["hgvs_g"]].add((r["gene"], r["mondo"]))
known, other = C.load_gencc(gencc), C.load_gencc(gencc, without=("ClinGen",))
counts, V = collections.defaultdict(collections.Counter), []
with gzip.open(vcf, "rt", encoding="utf-8") as f:
    for line in f:
        if line[0] == "#" or "athogenic" not in line:
            continue
        t = line.rstrip("\n").split("\t")
        i = dict(x.split("=", 1) for x in t[7].split(";") if "=" in x)
        s = i.get("CLNSIG", "").lower()
        if "pathogenic" not in s or "conflicting" in s:
            continue
        cs = C.parse(i.get("CLNDN"), i.get("CLNDISDB"))
        for g in {x.split(":")[0] for x in i.get("GENEINFO", "").split("|")}:
            counts[g].update({C.mondo(d) for _n, d in cs} - {None})
        p = panel.get(i.get("CLNHGVS"))
        if p and len(p) == 1:
            V.append((t[0], *next(iter(p)), cs, i["CLNDN"].replace("_", " ").split("|"), i["CLNDISDB"].split("|")))
odd = lambda c: c == "X" or (c.isdigit() and int(c) % 2)
V = [v for v in V if v[0] in {*map(str, range(1, 23)), "X"} and bool(odd(v[0])) == (part == "tune")]
print(len(V), "P/LP variants with one panel disease;", end=" ")
V = [v for v in V if len(v[3]) > 1 and any(C.mondo(d) == v[2] for _n, d in v[3])]
print(len(V), "with a choice, in", len({v[1] for v in V}), "genes")


def now(v):
    """the first name that is not one of three placeholders (the report until 0.58.0)"""
    return next((C.mondo(d) for n, d in zip(v[4], v[5]) if n.lower() not in ("not provided", "not specified", "see cases")), None)


def show(label, pick):
    by = collections.defaultdict(list)
    for v in V:
        by[v[1]].append(pick(v) == v[2])
    n = sum(map(sum, by.values()))
    print(f"  {label:26} right {n}/{len(V)} = {100 * n / len(V):.1f} %; mean over genes {100 * sum(sum(x) / len(x) for x in by.values()) / len(by):.1f} %")
    return by


show("now", now)
for m in modes:
    top = lambda v, k: C.mondo(C.choose(v[3], k.get(v[1]), counts[v[1]], m)[0][1])
    by = show(m, lambda v: top(v, known))
    show(m + " without ClinGen", lambda v: top(v, other))
wrong = collections.Counter((v[1], C.choose(v[3], known.get(v[1]), counts[v[1]], modes[-1])[0][0], next(n for n, d in v[3] if C.mondo(d) == v[2]))
                            for v in V if top(v, known) != v[2])
print(f"most frequent differences ({modes[-1]}): gene, chosen, panel")
for k, n in wrong.most_common(14):
    print("  ", n, *k, sep=" | ")
print(f"{time.time() - t0:.0f} s, {resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e6:.2f} GB")
