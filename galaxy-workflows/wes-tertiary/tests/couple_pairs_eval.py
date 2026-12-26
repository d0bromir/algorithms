#!/usr/bin/env python3
"""Two versions of the couple tool on every pair of people (ROADMAP item 49, README section 7): what the newer one adds.

    couple_pairs_eval.py --old old/wes_couple.py --new wes_couple.py --carrier-genes carrier_genes.tsv OUTDIR A.tsv B.tsv ...

The tables are findings tables of the clinical report (>= 0.56.0). The people are paired only to test the software: prints
counts, no genes or variants. Standard library only."""
import argparse, collections, csv, itertools, os, subprocess, sys
from concurrent.futures import ThreadPoolExecutor

ap = argparse.ArgumentParser()
for x in ("--old", "--new", "--carrier-genes"):
    ap.add_argument(x, required=True)
ap.add_argument("outdir")
ap.add_argument("tables", nargs="+")
a = ap.parse_args()
os.makedirs(a.outdir, exist_ok=True)


def run(job):
    tool, tag, x, y = job
    out = os.path.join(a.outdir, "_".join([tag] + [os.path.basename(p)[:-4] for p in (x, y)]))
    subprocess.run([sys.executable, tool, "--a", x, "--b", y, "--carrier-genes", a.carrier_genes, "--html", out + ".html", "--tsv",
                    out + ".tsv"], check=True, capture_output=True)
    return [(r["category"], r["gene"], r["risk"]) for r in csv.DictReader(open(out + ".tsv"), delimiter="\t")]


pairs = list(itertools.combinations(a.tables, 2))
with ThreadPoolExecutor(16) as ex:
    old = list(ex.map(run, [(a.old, "old", *p) for p in pairs]))
    new = list(ex.map(run, [(a.new, "new", *p) for p in pairs]))
firm = lambda rows: {r for r in rows if r[0] in ("both_carriers", "x_linked")}
changed = sum(firm(o) != firm(n) for o, n in zip(old, new))
c = [collections.Counter(r[0] for rows in side for r in rows) for side in (old, new)]
print(f"{len(pairs)} pairs; pairs whose firm risks changed: {changed}")
for k in sorted(set(c[0]) | set(c[1])):
    print(f"  {k}: {c[0][k]} -> {c[1][k]}")
add = (c[1]["both_carriers_confirm"] - c[0]["both_carriers_confirm"]) / len(pairs)
ok = [changed == 0, add <= 0.1]
print(f"  additional 'to confirm' genes per pair: {add:.3f}")
print("  rule: firm risks unchanged, at most 0.1 more to confirm per pair:", ok, "PASS" if all(ok) else "FAIL")
