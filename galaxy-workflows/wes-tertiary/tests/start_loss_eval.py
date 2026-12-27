"""Start-loss variants and ClinVar's other changes of the start codon (ROADMAP item 53; README section 7).

    python3 tests/start_loss_eval.py OFF.tsv ON.tsv clinvar_truth.tsv

OFF and ON are tests/acmg_clinvar_eval.py --truncations TABLE --start-mode off|on --tsv on tests/start_loss_set.py's set. The
last three columns: PVS1 strength, P/LP and B/LB other changes. Decisive: P/LP new to ClinVar, and every B/LB."""
import math, sys
rows = lambda p: {tuple(t[:4]): t for t in (l.rstrip("\n").split("\t") for l in open(p))}
off, on, src = rows(sys.argv[1]), rows(sys.argv[2]), {k: t[8] for k, t in rows(sys.argv[3]).items()}
PL = ("P", "LP")
side = {k: "P" if t[5] in PL else "B" for k, t in off.items()}
start = {k for k, t in off.items() if t[-3] == "PVS1_Moderate"}
print({(s, o): sum(side[k] == s and src[k] == o for k in start) for s in "PB" for o in ("new", "old", "gnomad")}, "with PVS1 for a start loss, of", len(off))


def lr(P, B, name, has):
    a, b = sum(has(off[k]) for k in P), sum(has(off[k]) for k in B)
    x = ((a or .5) / len(P)) / ((b or .5) / len(B))
    s = math.sqrt(max(0, 1 / (a or .5) - 1 / len(P) + 1 / (b or .5) - 1 / len(B)))
    lo, hi = x * math.exp(-1.96 * s), x * math.exp(1.96 * s)
    print(f"  {name}: {a}/{len(P)} P/LP ({100 * a / len(P):.1f} %), {b}/{len(B)} B/LB ({100 * b / len(B):.1f} %), LR {x:.2f} ({lo:.2f}-{hi:.2f})")
    return x, lo, hi


known = lambda t: int(t[-2]) > 0 and int(t[-1]) == 0
benign = lambda t: int(t[-1]) > 0
P, O, B = ([k for k in start if side[k] == s and src[k] in o] for s, o in (("P", ("new",)), ("P", ("old",)), ("B", ("new", "old", "gnomad"))))
r = lr(P, B, "another change P/LP, none B/LB", known)
q = lr(P, B, "another change B/LB", benign)
lr(O, B, "older P/LP: another change P/LP", known)
for n in ("old", "gnomad"):
    lr(P, [k for k in B if src[k] == n], f"B/LB from {n if n == 'gnomad' else 'ClinVar'}: another change P/LP", known)
d = {}
for s, ks in (("P/LP (new)", [k for k in off if side[k] == "P" and src[k] == "new"]), ("P/LP (old)", [k for k in off if side[k] == "P" and src[k] == "old"]),
              ("B/LB", [k for k in off if side[k] == "B"])):
    x, y = (sum(t[k][7] in PL for k in ks) for t in (off, on))
    d[s] = 100 * (y - x) / len(ks)
    print(f"  {s} -> P/LP: {x} -> {y} of {len(ks)} ({100 * x / len(ks):.1f} -> {100 * y / len(ks):.1f} %)")
print("rule (1) LR >= 9.0:", r[0] >= 9, "| limit >= 4.3:", r[1] >= 4.3, "| (2) P/LP +5:", d["P/LP (new)"] >= 5, "| B/LB at most +5:", d["B/LB"] <= 5,
      "| (3) benign, upper limit <= 0.48:", q[2] <= .48)
