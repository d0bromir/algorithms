"""BP7 on top of BP4 (ROADMAP item 43; README section 7): the rule fixed beforehand, for each kind.

    python3 tests/bp7_eval.py OLD.tsv PAIR.tsv

The tables are tests/acmg_clinvar_eval.py --bp7 old|pair --tsv for tests/acmg_clinvar_set.py --silent. Standard library."""
import math, sys


def load(p):
    return {tuple(t[:4]): t for t in (l.rstrip("\n").split("\t") for l in open(p))}


old, new = load(sys.argv[1]), load(sys.argv[2])
assert old.keys() == new.keys()
PL, BL = ("P", "LP"), ("LB", "B")
for kind, name in (("synonymous", "silent"), ("intronic", "intronic")):
    ks = [k for k, t in new.items() if t[10].startswith(kind)]
    P, B = [k for k in ks if new[k][5] in PL], [k for k in ks if new[k][5] in BL]
    has = lambda k: {"BP4_Supporting", "BP7"} <= set(new[k][9].split(","))
    a, b = sum(map(has, P)), sum(map(has, B))
    x = (a / len(P)) / (b / len(B)); s = math.sqrt(1 / max(a, .5) - 1 / len(P) + 1 / b - 1 / len(B)); hi = x * math.exp(1.96 * s)
    share = lambda ks, t, cl: 100 * sum(t[k][7] in cl for k in ks) / len(ks)
    print(f"\n{name}: {len(P)} P/LP, {len(B)} B/LB")
    print(f"  BP4 + BP7: P/LP {a} ({100 * a / len(P):.1f} %), B/LB {b} ({100 * b / len(B):.1f} %), LR {x:.3f} "
          f"({x * math.exp(-1.96 * s):.3f}-{hi:.3f})")
    d = {}
    for lab, g, cl in (("B/LB -> LB/B", B, BL), ("P/LP -> LB/B", P, BL), ("P/LP -> P/LP", P, PL), ("B/LB -> P/LP", B, PL)):
        d[lab] = share(g, new, cl) - share(g, old, cl)
        print(f"  {lab}: {share(g, old, cl):.1f} -> {share(g, new, cl):.1f} %")
    ok = [hi <= 0.23, d["B/LB -> LB/B"] >= 10, d["P/LP -> LB/B"] <= 3, d["P/LP -> P/LP"] >= -1]
    print("  rule: LR limit <= 0.23, B/LB +10, P/LP -> LB/B at most +3, P/LP -> P/LP at most -1:", ok, "PASS" if all(ok) else "FAIL")
