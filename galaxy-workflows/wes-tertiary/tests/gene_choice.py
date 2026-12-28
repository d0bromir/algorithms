"""Which of several overlapping disease genes a variant is judged in (ROADMAP item 54; tested, not adopted).

The report takes the first disease gene in SnpEff's list. "A": the one with the most severe effect on its principal transcript;
"B": as A, but loss of function counts little in a gene where it is no mechanism. Used by tests/acmg_clinvar_eval.py --gene-choice."""


def choose_gene(R, mode, v, disease_gene, lof_matters):
    """Put the annotations of the chosen gene first. R: the report module; disease_gene(g), lof_matters(g): functions.
    Returns True when the gene changes."""
    if mode not in ("A", "B"):
        return False
    genes = [g for g in R.genes_of(v) if disease_gene(g) and (not R.MANE or any(R.mane_of(a) for a in v.anns if a[3] == g))]
    if len(genes) < 2:
        return False

    def severity(g):
        a = R.main_ann(v, g)
        if mode == "B" and any(e in a[1] for e in R.LOF_EFFECTS) and not lof_matters(g):
            return R.IMPACT_RANK["LOW"]
        return R.IMPACT_RANK.get(a[2], 3)
    best = min(genes, key=severity)  # the first of equals
    if best == genes[0]:
        return False
    v.anns = [a for a in v.anns if a[3] == best] + [a for a in v.anns if a[3] != best]
    v.gene = best
    return True
