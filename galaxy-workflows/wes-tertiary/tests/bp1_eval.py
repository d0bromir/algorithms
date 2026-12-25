"""BP1 in genes where missense variants rarely cause the disease (ROADMAP item 46; README section 7).

    python3 tests/bp1_eval.py tune WITHOUT.tsv
    python3 tests/bp1_eval.py rule WITHOUT.tsv WITH.tsv

The tables are tests/acmg_clinvar_eval.py --bp1 -1 (without) or --bp1 CUT (with) --tsv for the newly classified missense
SNVs of tests/acmg_clinvar_set.py --missense-since (gene counts from the older ClinVar). Standard library only."""
import collections, math, sys
PL, BL = ("P", "LP"), ("LB", "B")
EDGES = (0, 0.02, 0.05, 0.1, 0.2, 0.3)


def load(p):
    return {tuple(t[:4]): t for t in (l.rstrip("\n").split("\t") for l in open(p)) if t[10] == "missense"}


def codes(t):
    return set(t[9].split(","))


def lr(ts, name, has=lambda t: "BP1" in codes(t)):
    """(B/LB with the code, likelihood ratio, upper 95 % limit); no P/LP variant counts as half a one."""
    P, B = [t for t in ts if t[5] in PL], [t for t in ts if t[5] in BL]
    a, b = sum(map(has, P)), sum(map(has, B))
    if not b:
        print(f"{name}: {a}/{len(P)} P/LP, 0/{len(B)} B/LB")
        return 0, math.inf, math.inf
    x = ((a or .5) / len(P)) / (b / len(B))
    s = math.sqrt(1 / (a or .5) - 1 / len(P) + 1 / b - 1 / len(B))
    print(f"{name}: {a}/{len(P)} P/LP ({100 * a / len(P):.2f} %), {b}/{len(B)} B/LB ({100 * b / len(B):.1f} %), "
          f"LR {'<= ' if not a else ''}{x:.3f} ({x * math.exp(-1.96 * s):.3f}-{x * math.exp(1.96 * s):.3f})")
    return b, x, x * math.exp(1.96 * s)


old = load(sys.argv[2])
if sys.argv[1] == "tune":
    share = lambda t: int(t[12]) / (int(t[12]) + int(t[13]))
    could = [t for t in old.values() if t[14] == "True" and int(t[12]) + int(t[13]) >= 10]
    print(len(could), "of", len(old), "missense variants could get BP1")
    lo, cut, going, pend = -1.0, None, True, -1.0
    for hi in EDGES:
        ks = {tuple(t[:4]) for t in could if pend < share(t) <= hi}
        if len(ks) < 20:
            continue  # joined to the next bin
        _b, x, _u = lr(old.values(), f"share {max(pend, 0):g}-{hi:g}", lambda t: tuple(t[:4]) in ks)
        pend = hi
        going = going and x <= 0.4
        cut = hi if going else cut
    print("cut:", cut)
else:
    new = load(sys.argv[3])
    assert old.keys() == new.keys()
    n, x, hi = lr(new.values(), "BP1, all")
    two = lr([t for t in new.values() if int(t[6]) >= 2], "  >= 2 stars")
    nob = lr([t for t in new.values() if not any(c.startswith("BP4") for c in codes(t))], "  without BP4")
    d = {}
    for lab, side, cl in (("P/LP -> P/LP", PL, PL), ("B/LB -> P/LP", BL, PL), ("P/LP -> LB/B", PL, BL), ("B/LB -> LB/B", BL, BL)):
        ks = [k for k in new if new[k][5] in side]
        u, w = (sum(t[k][7] in cl for k in ks) for t in (old, new))
        d[lab] = 100 * (w - u) / len(ks)
        print(f"  {lab}: {u} -> {w} of {len(ks)} ({100 * u / len(ks):.2f} -> {100 * w / len(ks):.2f} %)")
    g = collections.Counter(t[4] for t in new.values() if t[5] in PL and "BP1" in codes(t))
    print("  P/LP with BP1:", sum(g.values()), "in", len(g), "genes;", g.most_common(5))
    print("  genes of the B/LB with BP1:", len({t[4] for t in new.values() if t[5] in BL and "BP1" in codes(t)}))
    ok = [n >= 200, hi <= 0.48, two[1] <= 0.48, nob[1] <= 0.48, d["B/LB -> LB/B"] >= 3, d["P/LP -> LB/B"] <= 0.5, d["P/LP -> P/LP"] >= -0.5]
    print("rule: >= 200 B/LB, LR limit <= 0.48, <= 0.48 at >= 2 stars, and without BP4, B/LB -> LB/B +3, P/LP -> LB/B at most "
          "+0.5, P/LP -> P/LP at most -0.5:", ok, "PASS" if all(ok) else "FAIL")
