#!/usr/bin/env python3
"""Do reports find the disease of renamed genes? (ROADMAP item 50, README section 7), conditions 3 and 4.

    symbols_effect.py assoc ANNOTATED.vcf clinvar_truth.tsv MANE OLD_DIR NEW_DIR
        P/LP variants in genes with a GenCC entry of moderate or better: does the report find the disease, the curated entry and a
        PanelApp panel, with the tables as downloaded (OLD_DIR) and with one name per gene (NEW_DIR)?
    symbols_effect.py rows gene_symbols.tsv OLD.tsv NEW.tsv
        two reports of one sample: rows that differ, split into renamed genes and others (which must be none).
Standard library only."""
import collections, csv, os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "tools", "wes_clinical_report"))
import wes_clinical_report as R

if sys.argv[1] == "assoc":
    vcf, truthp, mane, old, new = sys.argv[2:7]
    truth = {(r["chrom"], int(r["pos"]), r["ref"], r["alt"]): r for r in csv.DictReader(open(truthp), delimiter="\t")}
    R.MANE.update(R.load_mane(mane))
    vs = [v for v in R.parse_vcf(vcf)[2] if (v.chrom, v.pos, v.ref, v.alt) in truth]
    for v in vs:
        R.apply_main_annotation(v)
    strong = {"Definitive", "Strong", "Moderate"}

    def tables(d):
        panels = {t[7] for t in (l.split("\t") for l in open(f"{d}/panelapp_panels.tsv", encoding="utf-8")) if len(t) > 9}
        return ({g for g, x in R.load_gencc(f"{d}/gencc-submissions.tsv").items() if any(e[2] in strong for e in x)},
                set(R.load_gene_disease(f"{d}/gene_disease.tsv")[0]), panels)
    o, n = tables(old), tables(new)
    plp = [v for v in vs if truth[v.chrom, v.pos, v.ref, v.alt]["class"] in ("P", "LP")]
    for k, name in enumerate(("GenCC, moderate or better", "curated gene-disease table", "any PanelApp panel")):
        x = [v for v in plp if truth[v.chrom, v.pos, v.ref, v.alt]["gene"] in n[k]]
        a, b = (sum(v.gene in t[k] for v in x) for t in (o, n))
        lost = sorted({(truth[v.chrom, v.pos, v.ref, v.alt]["gene"], v.gene) for v in x if v.gene not in n[k]})
        print(f"{name}: {len(x)} P/LP variants in {len({v.gene for v in x})} genes; found {a} ({100 * a / len(x):.1f} %) -> {b} ({100 * b / len(x):.1f} %); not found {lost[:8]}")
    print("annotated", len(vs), "of", len(truth))
else:
    names = {}
    for l in open(sys.argv[2]):
        t = l.rstrip("\n").split("\t")
        names[t[1]] = names[t[0]] = 1

    def rows(p):
        return collections.Counter(tuple(sorted((k, v or "") for k, v in r.items())) for r in csv.DictReader(open(p), delimiter="\t"))
    a, b = rows(sys.argv[3]), rows(sys.argv[4])
    ch = [dict(x) for x in (a - b) + (b - a)]
    print(f"{os.path.basename(sys.argv[4])}: rows {sum(a.values())} -> {sum(b.values())}; differing", collections.Counter((r["category"], r["gene"]) for r in ch).most_common(12))
