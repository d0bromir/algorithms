"""Choose the noisy-site rule of the artefact list by the rules of ROADMAP item 34, fixed before the results.

    noisy_rule_tune.py DIR

DIR holds, for each caller (fb: FreeBayes, dragen) and rule (qual, repeat, percentile), the output of
noisy_sites_eval.py (CALLER.RULE.tsv) and its leave-one-out lists (CALLER.RULE/loo.SAMPLE.vcf.gz). A candidate rule
(repeat, percentile) qualifies if (1) every FreeBayes list holds a noisy site over MSH2's poly(A) splice donor
(2:47414410-47414440) and (2) the DRAGEN lists keep >= 90 % of the noisy sites of the current rule (qual), counted over
all lists by overlap; of those that qualify, the one with fewer rare calls marked in the tuning exomes (both callers)
is chosen.
"""
import csv
import glob
import os
import subprocess
import sys

MSH2 = ("2", 47414410, 47414440)
CANDIDATES = ("repeat", "percentile")


def sites(path):
    out = []
    for line in subprocess.run(["bcftools", "view", "-H", path], capture_output=True, text=True,
                               check=True).stdout.splitlines():
        t = line.split("\t")
        if t[4] == "<NOISY>":
            out.append((t[0], int(t[1]), int(next(x for x in t[7].split(";") if x.startswith("END="))[4:])))
    return out


def lists(d, caller, rule):
    return {os.path.basename(p)[4:-7]: sites(p) for p in sorted(glob.glob(os.path.join(d, f"{caller}.{rule}",
                                                                                         "loo.*.vcf.gz")))}


def marked(d, caller, rule):
    with open(os.path.join(d, f"{caller}.{rule}.tsv")) as f:
        return sum(int(r["calls_marked"]) for r in csv.DictReader(f, delimiter="\t"))


def overlaps(x, ys):
    return any(c == x[0] and s <= x[2] and x[1] <= e for c, s, e in ys)


def main(argv=None):
    d = (sys.argv[1:] if argv is None else argv)[0]
    base = lists(d, "dragen", "qual")
    rows, ok = [], {}
    for rule in ("qual",) + CANDIDATES:
        fb = lists(d, "fb", rule)
        msh2 = sum(overlaps(MSH2, v) for v in fb.values())
        dr = lists(d, "dragen", rule)
        kept = sum(overlaps(x, dr.get(s, [])) for s, v in base.items() for x in v)
        total = sum(map(len, base.values()))
        share = kept / total if total else 0
        m = marked(d, "fb", rule) + marked(d, "dragen", rule)
        rows.append((rule, f"{msh2}/{len(fb)}", sum(map(len, fb.values())), sum(map(len, dr.values())),
                     f"{share:.3f}", marked(d, "fb", rule), marked(d, "dragen", rule)))
        if rule in CANDIDATES:
            ok[rule] = (msh2 == len(fb) and len(fb) > 0, share >= 0.9, m)
    print("rule\tFreeBayes lists with MSH2\tFreeBayes noisy sites\tDRAGEN noisy sites\tDRAGEN qual sites kept"
          "\tmarked FreeBayes\tmarked DRAGEN")
    for r in rows:
        print(*r, sep="\t")
    good = sorted((v[2], k) for k, v in ok.items() if v[0] and v[1])
    for k, v in ok.items():
        print(f"{k}: MSH2 in every FreeBayes list {'yes' if v[0] else 'no'}, DRAGEN sites kept >= 90 % "
              f"{'yes' if v[1] else 'no'}, rare calls marked {v[2]}")
    print("chosen:", good[0][1] if good else "none qualifies")


if __name__ == "__main__":
    main()
