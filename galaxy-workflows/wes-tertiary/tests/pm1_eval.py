"""PM1 at Moderate in ClinVar missense hotspots (ROADMAP item 44; README section 7): the rule fixed beforehand.

    python3 tests/pm1_eval.py SUPPORTING.tsv MODERATE.tsv

The tables are tests/acmg_clinvar_eval.py --split all --pm1 supporting|moderate --tsv for the missense SNVs of
tests/acmg_clinvar_set.py --missense-since classified after the report's ClinVar table. A likelihood ratio with no B/LB variant
counts half a variant. Standard library only."""
import collections, math, sys


def load(p):
    return {tuple(t[:4]): t for t in (l.rstrip("\n").split("\t") for l in open(p)) if t[10] == "missense"}


old, new = load(sys.argv[1]), load(sys.argv[2])
assert old.keys() == new.keys()
PL, BL = ("P", "LP"), ("LB", "B")
codes = lambda k: {c.split("_")[0] for c in new[k][9].split(",")}


def lr(ks, name):
    P, B = [k for k in ks if new[k][5] in PL], [k for k in ks if new[k][5] in BL]
    a, b = sum("PM1" in codes(k) for k in P), sum("PM1" in codes(k) for k in B)
    x = (a / len(P)) / ((b or .5) / len(B)); s = math.sqrt(1 / max(a, .5) - 1 / len(P) + 1 / (b or .5) - 1 / len(B))
    print(f"{name}: PM1 on {a}/{len(P)} P/LP ({100 * a / len(P):.1f} %), {b}/{len(B)} B/LB ({100 * b / len(B):.1f} %), "
          f"LR {'>= ' if not b else ''}{x:.1f} ({x * math.exp(-1.96 * s):.1f}-{x * math.exp(1.96 * s):.1f})")
    return a, x * math.exp(-1.96 * s)


n, lo = lr(list(new), "all")
_, lo2 = lr([k for k in new if not codes(k) & {"PS1", "PM5"}], "without PS1 or PM5")
lr([k for k in new if int(new[k][6]) >= 2], ">= 2 stars")
d = {}
for lab, side, cl in (("P/LP -> P/LP", PL, PL), ("B/LB -> P/LP", BL, PL), ("P/LP -> LB/B", PL, BL), ("B/LB -> LB/B", BL, BL)):
    ks = [k for k in new if new[k][5] in side]
    x, y = (sum(t[k][7] in cl for k in ks) for t in (old, new))
    d[lab] = 100 * (y - x) / len(ks)
    print(f"{lab}: {x} -> {y} of {len(ks)} ({100 * x / len(ks):.1f} -> {100 * y / len(ks):.1f} %)")
g = collections.Counter(new[k][4] for k in new if new[k][5] in PL and "PM1" in codes(k))
print("genes of the P/LP with PM1:", len(g), "; largest share", max(g.values(), default=0))
ok = [n >= 50, lo >= 4.3, lo2 >= 4.3, d["P/LP -> P/LP"] >= 2, d["B/LB -> P/LP"] <= 0.5]
print("rule: >= 50 P/LP with PM1, LR limit >= 4.3, also without PS1/PM5, P/LP -> P/LP +2, B/LB -> P/LP at most +0.5:", ok,
      "PASS" if all(ok) else "FAIL")
