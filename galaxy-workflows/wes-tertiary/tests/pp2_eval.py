"""PP2 only in genes where missense variants cause disease (ROADMAP item 42; README section 7).

    python3 tests/pp2_eval.py tune TUNE.tsv
    python3 tests/pp2_eval.py compare BEFORE.tsv AFTER.tsv

The tables are tests/acmg_clinvar_eval.py --pp2 MODE --tsv for the newly classified missense SNVs of
tests/acmg_clinvar_set.py --missense-since (gene counts from the older ClinVar). tune: the likelihood ratio in bins of
the gene's P/LP share and the candidates A, B, C (genes with a panel that does not use PP2 count as without the code,
as in the report). compare: the rule fixed beforehand. Standard library only."""
import math, sys
MIN_P, MIN_Z = 3, 3.09


def load(p):
    out = []
    for l in open(p):
        t = l.rstrip("\n").split("\t")
        if t[10] == "missense":
            out.append({"p": t[5] in ("P", "LP"), "stars": int(t[6]), "auto": t[7], "ev": t[9].split(","), "gene": t[4],
                        "z": None if t[12] == "None" else float(t[12]), "np": int(t[13]), "nb": int(t[14]), "used": t[15] == "True"})
    return out


def lr(rs, f):
    """likelihood ratio of f among rs, 95 % limits (log method), and the counts with f."""
    n = [sum(r["p"] for r in rs), sum(not r["p"] for r in rs)]
    a, b = sum(r["p"] and f(r) for r in rs), sum(not r["p"] and f(r) for r in rs)
    if not a or not b:
        return (math.inf if a else 0.0, 0.0, math.inf, a, b)
    x = (a / n[0]) / (b / n[1])
    s = math.sqrt(1 / a - 1 / n[0] + 1 / b - 1 / n[1])
    return x, x * math.exp(-1.96 * s), x * math.exp(1.96 * s), a, b


def show(name, rs, f):
    x = lr(rs, f)
    n = [sum(r["p"] for r in rs), sum(not r["p"] for r in rs)]
    print(f"{name:34} LR {x[0]:6.2f} ({x[1]:.2f}-{x[2]:.2f})  P/LP {x[3]}/{n[0]} ({100 * x[3] / n[0]:.1f} %)  "
          f"B/LB {x[4]}/{n[1]} ({100 * x[4] / n[1]:.1f} %)  J {x[3] / n[0] - x[4] / n[1]:.3f}")
    return x


def share(r):
    return r["np"] / (r["np"] + r["nb"]) if r["np"] >= MIN_P and r["used"] else None


if __name__ == "__main__" and sys.argv[1] == "tune":
    rs = load(sys.argv[2])
    print(len(rs), "missense variants")
    bins = [(i, [r for r in rs if share(r) is not None and min(int(share(r) * 10 + 1e-9), 9) == i]) for i in range(10)]
    joined, carry = [], []
    for i, b in bins:
        carry = carry + b
        start = i if len(carry) == len(b) else start
        if len(carry) >= 20 or i == 9:
            joined.append((start, carry)); carry = []
    cut = None
    for i, b in reversed(joined):
        ids = set(map(id, b))
        x = show(f"share from {i / 10:.1f}", rs, lambda r: id(r) in ids)
        if x[0] >= 2.1 and cut != "stop":
            best = i / 10; cut = best
        elif cut != "stop":
            final, cut = cut, "stop"
    cut = final if cut == "stop" else cut
    print("cut of B:", cut)
    Z = lambda r: r["used"] and r["z"] is not None and r["z"] > MIN_Z
    A = lambda r: r["np"] >= MIN_P and Z(r)
    B = lambda r: cut is not None and share(r) is not None and share(r) >= cut
    show("now: Z alone", rs, Z)
    show("A: Z, >= 3 P/LP", rs, A); show("B: share", rs, B); show("C: A or B", rs, lambda r: A(r) or B(r))
elif __name__ == "__main__":
    old, new = load(sys.argv[2]), load(sys.argv[3])
    has = lambda r: "PP2" in r["ev"]
    clin = lambda r: not any(c.split("_")[0] in ("PS1", "PM5", "PM1") for c in r["ev"])
    for name, rs in (("before", old), ("after", new)):
        print(name); show("  all", rs, has)
        show("  >= 2 stars", [r for r in rs if r["stars"] >= 2], has)
        show("  without PS1, PM5, PM1", [r for r in rs if clin(r)], has)
        for side in (True, False):
            q = [r for r in rs if r["p"] == side]
            c = {k: sum(r["auto"] in v for r in q) for k, v in (("P/LP", ("P", "LP")), ("VUS", ("VUS",)), ("LB/B", ("LB", "B")))}
            print("  ClinVar", "P/LP" if side else "B/LB", len(q), {k: f"{v} ({100 * v / len(q):.2f} %)" for k, v in c.items()})
