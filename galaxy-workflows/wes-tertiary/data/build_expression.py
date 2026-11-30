#!/usr/bin/env python3
"""Tissue expression tables for the report from GTEx v10 and the HPO ontology.

gene_organ_expression.tsv.gz: gene symbol -> median TPM per organ (the highest of the organ's GTEx v10 tissues;
GTEx_Analysis_v10_RNASeQCv2.4.2_gene_median_tpm.gct.gz, open access).
hpo_organs.tsv: HPO term -> the organs of the organ systems it belongs to (hp.obo is_a ancestors under the
systems of ORGAN_SYSTEMS); systems GTEx does not sample (eye, ear, skeleton, growth ...) give no organ.

    build_expression.py --gtex GTEx_Analysis_v10_RNASeQCv2.4.2_gene_median_tpm.gct.gz --hpo hp.obo --out DIR
"""
import argparse
import collections
import gzip
import os

# GTEx tissue -> organ (prefix match on the tissue name)
ORGANS = {"brain": ("Brain_",), "nerve": ("Nerve_",), "heart": ("Heart_",), "artery": ("Artery_",),
          "muscle": ("Muscle_",), "liver": ("Liver",), "kidney": ("Kidney_",), "bladder": ("Bladder",),
          "lung": ("Lung",), "skin": ("Skin_",), "blood": ("Whole_Blood", "Cells_EBV"), "spleen": ("Spleen",),
          "thyroid": ("Thyroid",), "adrenal": ("Adrenal",), "pituitary": ("Pituitary",), "pancreas": ("Pancreas",),
          "gut": ("Colon_", "Small_Intestine", "Stomach", "Esophagus_"), "testis": ("Testis",),
          "ovary": ("Ovary",), "uterus": ("Uterus", "Cervix_", "Vagina", "Fallopian"), "prostate": ("Prostate",),
          "breast": ("Breast",), "adipose": ("Adipose_",)}
# HPO organ systems (children of HP:0000118 and some of their parts) -> organs
ORGAN_SYSTEMS = {
    "HP:0000707": ("brain", "nerve"),            # nervous system
    "HP:0001626": ("heart", "artery"),            # cardiovascular system
    "HP:0003011": ("muscle",),                    # musculature
    "HP:0001392": ("liver",),                     # liver
    "HP:0025031": ("gut", "liver", "pancreas"),   # digestive system
    "HP:0000077": ("kidney",),                    # kidney
    "HP:0000079": ("kidney", "bladder"),          # urinary system
    "HP:0000078": ("testis", "ovary", "uterus", "prostate"),  # genital system
    "HP:0002086": ("lung",),                      # respiratory system
    "HP:0001574": ("skin",),                      # integument
    "HP:0000818": ("thyroid", "adrenal", "pituitary", "pancreas"),  # endocrine system
    "HP:0001871": ("blood", "spleen"),            # blood and blood-forming tissues
    "HP:0002715": ("blood", "spleen"),            # immune system
    "HP:0000769": ("breast",),                    # breast
}


def organ_of(tissue):
    return next((o for o, ps in ORGANS.items() if any(tissue.startswith(p) for p in ps)), None)


def parents(path):
    par, term = collections.defaultdict(set), None
    for line in open(path):
        line = line.rstrip("\n")
        if line == "[Term]":
            term = None
        elif line.startswith("id: HP:"):
            term = line[4:]
        elif line.startswith("is_a: HP:") and term:
            par[term].add(line[6:16])
    return par


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    for k in ("gtex", "hpo", "out"):
        ap.add_argument("--" + k, required=True)
    a = ap.parse_args(argv)
    os.makedirs(a.out, exist_ok=True)
    with gzip.open(a.gtex, "rt") as f:
        f.readline()
        f.readline()
        head = f.readline().rstrip("\n").split("\t")
        cols = [(i, organ_of(t)) for i, t in enumerate(head) if i >= 2 and organ_of(t)]
        organs = list(ORGANS)
        best = {}
        for line in f:
            t = line.rstrip("\n").split("\t")
            sym = t[1]
            row = best.setdefault(sym, dict.fromkeys(organs, 0.0))
            for i, o in cols:
                row[o] = max(row[o], float(t[i]))
    with gzip.open(os.path.join(a.out, "gene_organ_expression.tsv.gz"), "wt") as f:
        f.write("# GTEx v10 median TPM, highest tissue per organ\n#gene\t" + "\t".join(organs) + "\n")
        for g in sorted(best):
            f.write(g + "\t" + "\t".join(f"{best[g][o]:.2f}" for o in organs) + "\n")
    par = parents(a.hpo)
    memo = {}

    def anc(t):
        if t not in memo:
            memo[t] = {t}
            for p in par.get(t, ()):
                memo[t] |= anc(p)
        return memo[t]
    n = 0
    with open(os.path.join(a.out, "hpo_organs.tsv"), "w") as f:
        f.write("# HPO term -> organs of its organ systems (data/build_expression.py)\n#term\torgans\n")
        for t in sorted(par):
            org = sorted({o for s, os_ in ORGAN_SYSTEMS.items() if s in anc(t) for o in os_})
            if org:
                f.write(f"{t}\t{','.join(org)}\n")
                n += 1
    print(f"{len(best):,} genes x {len(organs)} organs; {n:,} HPO terms with organs")


if __name__ == "__main__":
    main()
