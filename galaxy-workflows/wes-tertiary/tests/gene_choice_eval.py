"""The gene a variant is judged in, against ClinVar's disease (ROADMAP item 54; README section 7).

    python3 tests/gene_choice_eval.py clinvar_truth.tsv OFF.tsv NEW.tsv [NEW2.tsv]

OFF and NEW: tests/acmg_clinvar_eval.py --gene-choice off|A|B --tsv on tests/gene_choice_set.py's set (13th column: the disease genes
SnpEff annotates). A P/LP variant counts when ClinVar's diseases belong to exactly one of these genes."""
import math, sys
rows = lambda p: {tuple(t[:4]): t for t in (l.rstrip("\n").split("\t") for l in open(p))}
src = {k: set(t[8].split(";")) for k, t in rows(sys.argv[1]).items()}
off = rows(sys.argv[2])
GENES = 12  # not the last column: --truncations adds more after it


def mcnemar(b, c):
    """Two-sided exact p of b against c discordant pairs."""
    n = b + c
    return min(1.0, 2 * sum(math.comb(n, i) for i in range(min(b, c) + 1)) / 2 ** n) if n else 1.0


def score(new):
    truth = {}
    for k, t in off.items():
        two = set(t[GENES].split(";")) - {"-"}
        if len(two) >= 2 and t[5] in ("P", "LP") and len(two & src[k]) == 1:
            truth[k] = min(two & src[k])
    n = len(truth)
    r0, r1 = ({k for k, g in truth.items() if t[k][4] == g} for t in (off, new))
    gain, loss = len(r1 - r0), len(r0 - r1)
    p = mcnemar(gain, loss)
    call = lambda t, ks: sum(t[k][7] in ("P", "LP") for k in ks)
    B = [k for k, t in off.items() if t[5] not in ("P", "LP") and ";" in t[GENES]]
    a0, a1, b0, b1 = call(off, truth), call(new, truth), call(off, B), call(new, B)
    pc = lambda x, m: f"{x}/{m} ({100 * x / max(1, m):.2f} %)"
    print(f"  right gene, P/LP: {pc(len(r0), n)} -> {pc(len(r1), n)}; wrong to right {gain}, right to wrong {loss}, p = {p:.2g}")
    print(f"  P/LP called P/LP: {pc(a0, n)} -> {pc(a1, n)}; B/LB called P/LP: {pc(b0, len(B))} -> {pc(b1, len(B))}")
    w0, w1 = n - len(r0), n - len(r1)
    print("  rule: (1) n >= 100:", n >= 100, "| (2) wrong falls by a third, p < 0.05:", w0 > 0 and w1 <= w0 * 2 / 3 and gain > loss and p < .05,
          "| (3) at most 1 % lost:", loss <= .01 * len(r0), "| (4):", a1 >= a0 and 100 * (b1 - b0) <= len(B))
    return len(r1)


if __name__ == "__main__":
    for f in sys.argv[3:]:
        print(f); score(rows(f))
