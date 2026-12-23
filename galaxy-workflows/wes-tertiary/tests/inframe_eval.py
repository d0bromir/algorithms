"""PM4 strength of in-frame changes from the AlphaMissense score of the affected residues (ROADMAP item 41).

    python3 tests/inframe_eval.py tune TUNE.tsv             # chooses the residues scored and the cuts
    python3 tests/inframe_eval.py compare OFF.tsv ON.tsv    # the rule, on the held-out half

The TSVs are tests/acmg_clinvar_eval.py --am-residues --tsv, without and with --pm4-cuts."""
import math
import sys


def read(p):
    out = []
    for l in open(p):
        t = l.rstrip("\n").split("\t")
        out.append(dict(key=tuple(t[:4]), P=t[5] in ("P", "LP"), auto=t[7], codes=t[9].split(","), effect=t[12],
                        s={0: None if t[14] == "None" else float(t[14]), 2: None if t[15] == "None" else float(t[15])}))
    return out


def pm4(r):
    return next((c for c in r["codes"] if c.startswith("PM4")), None)


def lr(rows, hit):
    """Likelihood ratio with its 95 % interval (0.5 added to every cell where one is empty)."""
    P, B = [r for r in rows if r["P"]], [r for r in rows if not r["P"]]
    a, b = sum(map(hit, P)), sum(map(hit, B))
    k = 0.5 if not a or not b else 0
    x, y = (a + k) / (len(P) + 2 * k), (b + k) / (len(B) + 2 * k)
    se = math.sqrt(1 / (a + k) - 1 / (len(P) + 2 * k) + 1 / (b + k) - 1 / (len(B) + 2 * k))
    return a, b, x / y, x / y * math.exp(-1.96 * se), x / y * math.exp(1.96 * se)


def auc(rows, f):
    x = sorted((r["s"][f], r["P"]) for r in rows)
    nP = sum(p for _s, p in x)
    total = i = 0
    while i < len(x):
        j = i
        while j < len(x) and x[j][0] == x[i][0]:
            j += 1
        total += sum(p for _s, p in x[i:j]) * (i + j + 1) / 2
        i = j
    return (total - nP * (nP + 1) / 2) / (nP * (len(x) - nP))


def tune(path):
    rows = [r for r in read(path) if "stop_lost" not in r["effect"]]
    use = [r for r in rows if pm4(r) and r["s"][0] is not None and r["s"][2] is not None]
    print(f"in-frame variants {len(rows)}, with PM4 and a score {len(use)} (P/LP {sum(r['P'] for r in use)})")
    A = {f: auc(use, f) for f in (0, 2)}
    f = max(A, key=A.get)
    print("AUC", {k: round(v, 4) for k, v in A.items()}, "-> flank", f)
    bins, lo = [], 0
    for i in range(1, 11):
        n = sum(lo / 10 <= r["s"][f] < (i / 10 if i < 10 else 9) for r in use)
        if n >= 20 or i == 10:
            bins.append((lo / 10, i / 10 if i < 10 else 9))
            lo = i
    good = []
    for a, b in bins:
        x = lr(use, lambda r: a <= r["s"][f] < b)
        good.append((a, x[2]))
        print(f"  {a:.1f}-{min(b, 1):.1f}: P/LP {x[0]}, B/LB {x[1]}, LR {x[2]:.2f} ({x[3]:.2f}-{x[4]:.2f})")

    def cut(need):
        c = None
        for a, x in reversed(good):
            if x < need:
                break
            c = a
        return c
    print("cuts: lower", cut(2.1), "upper", cut(4.3))


def compare(off, on):
    A, B = read(off), {r["key"]: r for r in read(on)}
    for name, stop in (("in-frame", False), ("stop loss", True)):
        a = [r for r in A if ("stop_lost" in r["effect"]) == stop]
        b = [B[r["key"]] for r in a]
        print(f"{name}: P/LP {sum(r['P'] for r in a)}, B/LB {sum(not r['P'] for r in a)}")
        for label, rows in (("off", a), ("on", b)):
            for c in ("PM4", "PM4_Supporting"):
                x = lr(rows, lambda r: pm4(r) == c)
                if x[0] + x[1]:
                    print(f"  {label} {c}: P/LP {x[0]}, B/LB {x[1]}, LR {x[2]:.2f} ({x[3]:.2f}-{x[4]:.2f})")
            for side in (True, False):
                z = [r for r in rows if r["P"] == side]
                print(f"  {label} {'P/LP' if side else 'B/LB'}: any PM4 {sum(bool(pm4(r)) for r in z)}, classified P/LP "
                      f"{sum(r['auto'] in ('P', 'LP') for r in z)}, B/LB {sum(r['auto'] in ('B', 'LB') for r in z)} of {len(z)}")


if __name__ == "__main__":
    {"tune": tune, "compare": compare}[sys.argv[1]](*sys.argv[2:])
