"""PM5 at Strong with two or more pathogenic changes at the residue (ROADMAP item 45; README section 7).

    python3 tests/pm5_eval.py tune MODERATE.tsv ANY.tsv NO_BENIGN.tsv
    python3 tests/pm5_eval.py rule MODERATE.tsv CHOSEN.tsv

The tables are tests/acmg_clinvar_eval.py --pm5 moderate|any|no_benign --tsv for the newly classified missense SNVs of
tests/acmg_clinvar_set.py --missense-since (residues from the older ClinVar). A likelihood ratio with no B/LB variant
counts half a variant. Standard library only."""
import collections, math, sys
PL, BL = ("P", "LP"), ("LB", "B")


def load(p):
    return {tuple(t[:4]): t for t in (l.rstrip("\n").split("\t") for l in open(p)) if t[10] == "missense"}


def codes(t):
    return set(t[9].split(","))


def lr(ts, name, has=lambda t: "PM5_Strong" in codes(t)):
    P, B = [t for t in ts if t[5] in PL], [t for t in ts if t[5] in BL]
    a, b = sum(map(has, P)), sum(map(has, B))
    x = (a / len(P)) / ((b or .5) / len(B))
    s = math.sqrt(1 / max(a, .5) - 1 / len(P) + 1 / (b or .5) - 1 / len(B))
    print(f"{name}: {a}/{len(P)} P/LP ({100 * a / len(P):.1f} %), {b}/{len(B)} B/LB ({100 * b / len(B):.2f} %), "
          f"LR {'>= ' if not b else ''}{x:.1f} ({x * math.exp(-1.96 * s):.1f}-{x * math.exp(1.96 * s):.1f})")
    return a, x, x * math.exp(-1.96 * s)


def moved(old, new):
    d = {}
    for lab, side, cl in (("P/LP -> P/LP", PL, PL), ("B/LB -> P/LP", BL, PL), ("P/LP -> LB/B", PL, BL), ("B/LB -> LB/B", BL, BL)):
        ks = [k for k in new if new[k][5] in side]
        x, y = (sum(t[k][7] in cl for k in ks) for t in (old, new))
        d[lab] = 100 * (y - x) / len(ks)
        print(f"  {lab}: {x} -> {y} of {len(ks)} ({100 * x / len(ks):.2f} -> {100 * y / len(ks):.2f} %)")
    return d


tabs = [load(p) for p in sys.argv[2:]]
assert all(t.keys() == tabs[0].keys() for t in tabs)
old = tabs[0]
lr(old.values(), "PM5 at any strength, before", lambda t: any(c.startswith("PM5") for c in codes(t)))
if sys.argv[1] == "tune":
    best = None
    for name, new in zip(("any", "no_benign"), tabs[1:]):
        n, x, _lo = lr(new.values(), "PM5_Strong, " + name)
        lr(new.values(), "  PM5 left at Moderate", lambda t: "PM5" in codes(t))
        moved(old, new)
        if x >= 25 and (best is None or n > best[0]):
            best = (n, name)
    print("chosen (likelihood ratio >= 25, most P/LP):", best[1] if best else "none")
else:
    new = tabs[1]
    n, x, lo = lr(new.values(), "PM5_Strong, all")
    two = lr([t for t in new.values() if int(t[6]) >= 2], "  >= 2 stars")
    alone = lr([t for t in new.values() if "PS1" not in codes(t) and t[12] != "hotspot"], "  without PS1 and PM1 hotspot")
    lr(new.values(), "  PM5 left at Moderate", lambda t: "PM5" in codes(t))
    d = moved(old, new)
    g = collections.Counter(t[4] for t in new.values() if t[5] in PL and "PM5_Strong" in codes(t))
    print("  genes of the P/LP with PM5_Strong:", len(g), "; largest", g.most_common(3))
    ok = [n >= 50, lo >= 18.7, two[1] >= 18.7, alone[1] >= 18.7, d["P/LP -> P/LP"] >= 1, d["B/LB -> P/LP"] <= 0.5]
    print("rule: >= 50 P/LP, LR limit >= 18.7, >= 18.7 at >= 2 stars, and without PS1/hotspot, P/LP -> P/LP +1, "
          "B/LB -> P/LP at most +0.5:", ok, "PASS" if all(ok) else "FAIL")
