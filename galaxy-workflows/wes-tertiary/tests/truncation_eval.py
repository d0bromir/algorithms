"""Truncations that escape NMD, with ClinVar's truncations further along (ROADMAP item 51; README section 7).

    python3 tests/truncation_eval.py tune OFF.tsv A.tsv B.tsv C.tsv OFF_D.tsv
    python3 tests/truncation_eval.py rule OFF.tsv CHOSEN.tsv
    python3 tests/truncation_eval.py gnomad OFF.tsv CHOSEN.tsv clinvar_truth.tsv   (tests/truncation_gnomad_set.py, item 52)

The tables are tests/acmg_clinvar_eval.py --truncations ... --trunc-mode off|A|B|C [--trunc-benign on] --tsv for the set of
tests/acmg_clinvar_set.py --truncating. The last three columns: PVS1 strength by size, P/LP truncations further along,
B/LB ones before. A likelihood ratio with an empty cell counts half a variant. Standard library only."""
import math, sys
PL, BL = ("P", "LP"), ("LB", "B")


def load(p):
    return {tuple(t[:4]): t for t in (l.rstrip("\n").split("\t") for l in open(p))}


def lr(ts, name, has):
    P, B = [t for t in ts if t[5] in PL], [t for t in ts if t[5] in BL]
    a, b = sum(map(has, P)), sum(map(has, B))
    if not P or not B:
        print(f"  {name}: {a}/{len(P)} P/LP, {b}/{len(B)} B/LB: no ratio")
        return 0, 0, float("inf")
    x = ((a or .5) / len(P)) / ((b or .5) / len(B))
    s = math.sqrt(max(0, 1 / (a or .5) - 1 / len(P) + 1 / (b or .5) - 1 / len(B)))
    lo, hi = x * math.exp(-1.96 * s), x * math.exp(1.96 * s)
    print(f"  {name}: {a}/{len(P)} P/LP ({100 * a / len(P):.1f} %), {b}/{len(B)} B/LB ({100 * b / len(B):.1f} %), "
          f"LR {x:.2f} ({lo:.2f}-{hi:.2f})")
    return x, lo, hi


def moved(old, new, name):
    d = {}
    for lab, side in (("P/LP -> P/LP", PL), ("B/LB -> P/LP", BL)):
        ks = [k for k in new if new[k][5] in side]
        x, y = (sum(t[k][7] in PL for k in ks) for t in (old, new))
        d[lab] = 100 * (y - x) / len(ks)
        print(f"  {name}: {lab}: {x} -> {y} of {len(ks)} ({100 * x / len(ks):.1f} -> {100 * y / len(ks):.1f} %)")
    return d


GNOMAD = sys.argv[1] == "gnomad"
tabs = [load(p) for p in sys.argv[2:4 if GNOMAD else None]]
old = tabs[0]
disputed = []
if GNOMAD:  # too frequent for the disease, but P/LP in ClinVar: reported, not counted
    odd = {tuple(t[:4]) for t in (l.rstrip("\n").split("\t") for l in open(sys.argv[4])) if t[5] == "B" and t[8] == "P"}
    disputed = [old[k] for k in old if k in odd]
    tabs = [{k: t for k, t in x.items() if k not in odd} for x in tabs]
    old = tabs[0]
assert all(t.keys() == old.keys() for t in tabs)
esc = [t for t in old.values() if t[-3] in ("PVS1_Strong", "PVS1_Moderate")]
further = lambda t: int(t[-2]) > 0 and int(t[-1]) == 0
before = lambda t: int(t[-1]) > 0
print(f"{len(old)} variants; NMD-escaping PVS1: {sum(t[5] in PL for t in esc)} P/LP, {sum(t[5] in BL for t in esc)} B/LB")
r = {"all": lr(esc, "P/LP further along, no B/LB before", further)}
for k, n in (("PVS1_Moderate", "<= 10 % lost"), ("PVS1_Strong", "> 10 % lost")):
    r[k] = lr([t for t in esc if t[-3] == k], "  " + n, further)
r["one"] = lr([t for t in esc if t[-3] == "PVS1_Moderate"], "  <= 10 % lost, exactly one", lambda t: further(t) and int(t[-2]) == 1)
r["two"] = lr([t for t in esc if t[-3] == "PVS1_Moderate"], "  <= 10 % lost, at least two", lambda t: further(t) and int(t[-2]) > 1)
r["before"] = lr(esc, "B/LB before", before)
if sys.argv[1] == "tune":
    best = None
    for n, t in zip("ABC", tabs[1:4]):
        d = moved(old, t, n)
        if d["B/LB -> P/LP"] <= 2 and (best is None or d["P/LP -> P/LP"] > best[0]):
            best = (d["P/LP -> P/LP"], n)
    print("chosen:", best and best[1])
    d = moved(old, tabs[4], "D")
    taken = sum(before(t) for t in esc if t[5] in BL)
    print("  D takes PVS1 from", taken, "B/LB;", "chosen" if d["P/LP -> P/LP"] >= -.5 and taken else "not chosen")
elif GNOMAD:
    moved(old, tabs[1], "chosen")
    e = [t for t in disputed if t[-3] in ("PVS1_Strong", "PVS1_Moderate")]
    print(f"  too frequent but P/LP in ClinVar: {len(e)}, with a P/LP further along {sum(map(further, e))}")
    print("rule (1) LR limit >= 4.3:", r["all"][1] >= 4.3, "| (2) > 10 %:", r["PVS1_Strong"][0] >= 2.1,
          "| <= 10 %, one:", r["one"][0] >= 4.3, "| two:", r["two"][0] >= 9.0)
else:
    d = moved(old, tabs[1], "chosen")
    print("rule (1) P/LP +5:", d["P/LP -> P/LP"] >= 5, "| (2) LR limit >= 4.3:", r["all"][1] >= 4.3,
          "| <= 10 %:", r["PVS1_Moderate"][0] >= 4.3, "| > 10 %:", r["PVS1_Strong"][0] >= 4.3,
          "| (3) B/LB at most +2:", d["B/LB -> P/LP"] <= 2, "| (4) D, upper limit <= 0.48:", r["before"][2] <= 0.48)
