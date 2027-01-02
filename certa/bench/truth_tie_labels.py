#!/usr/bin/env python3
"""truth_tie_labels.py: do the truth labels favour CERTA's choices at exact ties? (results/truth_2027-01_ties/PLAN.txt)

  truth_tie_labels.py score TRUTH.npz OFF.npz CAP.npz FAI --other bwa-mem2=NPZ [--other minibwa=NPZ ...]
      [--label NAME] [--time NAME=FILE ...] [--boot 2000] [--seed 1] [--tsv OUT.tsv] > report.md
  truth_tie_labels.py rule H.tsv A.tsv > rule.out

OFF and CAP: truth_far.py parse files of CERTA's --far-copies off and cap runs. --other: other aligners'
placements (truth_t2t.py place files); the first is the rule's comparator. --time: /usr/bin/time files (%e %U %S
%M) by name: certa, then each comparator's name.

E, the mates at an exact tie: both mates of the pair have AS, and the mate's XJ (CAP's best other proper pair
found with the mate elsewhere) equals S, the pair's two AS summed. At the truth: on the truth's contig and strand
within 150 bp of its leftmost base (truth_far.py's ok_of). Chromosome: a contig that CERTA's tie order does not
put last as unplaced (Reference::unplaced_start in src/index.cpp).

D, per comparator O: labelled mates in E that O gives MAPQ 0, that CERTA and O both place on chromosomes, and
not at the same locus (the same contig and strand within 150 bp). Both choices are then coin tosses between
copies (CERTA's tie_key hash, BWA-MEM's read hash), so if the labels favour neither, CERTA and O are at the
truth equally often: q = c / (c + o), c and o the mates of D at the truth by CERTA only and by O only. The 95 %
interval is a percentile bootstrap over the truth's 100-kb bins.

score first checks that CAP changed MAPQ alone (as truth_far.py score does); otherwise nothing is judged. rule
reads the first comparator's row of test H's and test A's TSV and prints the plan's outcome."""

import argparse
import csv
import os
import sys
from collections import Counter

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from truth_far import LOCUS, SAME, ok_of  # noqa: E402
from truth_lift import CLS_TRUTH, CLS_UNLAB, Ref  # noqa: E402
from truth_search_miss import NA, times  # noqa: E402

BIN = 100_000
PAR1, PAR2 = (10_001, 2_781_479), (155_701_383, 156_030_895)  # GRCh38 chrX, 1-based
MIN_D, MIN_BINS = 300, 30
HEAD = "mates | CERTA at the truth | comparator at the truth | same locus in both |\n|---|---:|---:|---:|---:|\n"
COLS = ("test", "comparator", "D", "certa_only", "other_only", "both", "neither", "q", "lo", "hi", "bins",
        "top10")


def unplaced_name(n):
    """CERTA's test of a contig name (Reference::unplaced_start in src/index.cpp)."""
    return (n.startswith("chrUn") or "_random" in n or "_alt" in n or "_fix" in n or "decoy" in n
            or n.startswith("GL0") or n.startswith("KI270") or n.startswith("HLA-")
            or n in ("hs37d5", "chrEBV", "NC_007605"))


def unplaced_mask(ref):
    """The contigs at the end of the reference that CERTA orders last in ties."""
    c = len(ref.names)
    while c > 0 and unplaced_name(ref.names[c - 1]):
        c -= 1
    m = np.zeros(len(ref.names), bool)
    if 0 < c < len(ref.names):
        m[c:] = True
    return m


def on(r, unpl, want_unplaced):
    rc = r["rc"].astype(np.int64)
    u = unpl[np.clip(rc, 0, None)]
    return r["placed"] & (rc >= 0) & (u if want_unplaced else ~u)


def same_locus(a, b):
    return (a["placed"] & b["placed"] & (a["rc"].astype(np.int64) == b["rc"].astype(np.int64))
            & (a["strand"] == b["strand"])
            & (np.abs(a["left"].astype(np.int64) - b["left"].astype(np.int64)) <= LOCUS))


def share(k, n):
    return f"{100.0 * k / n:.1f} %" if n else "–"


def boot(cb, ob, reps, seed):
    """Percentile interval of sum(cb) / sum(cb + ob) over bins drawn with replacement."""
    nb = len(cb)
    if nb == 0:
        return float("nan"), float("nan")
    rng = np.random.default_rng(seed)
    qs = []
    for s in range(0, reps, 100):
        idx = rng.integers(0, nb, size=(min(100, reps - s), nb))
        num, den = cb[idx].sum(axis=1), (cb + ob)[idx].sum(axis=1)
        qs.append(np.where(den > 0, num / np.maximum(den, 1), np.nan))
    lo, hi = np.nanpercentile(np.concatenate(qs), [2.5, 97.5])
    return float(lo), float(hi)


def cost(tm, name):
    if name not in tm:
        return "–"
    c, g = tm[name]
    return f"{c:,.0f} s / {g:.2f} GiB"


def cmd_score(a):
    t, off, cap = dict(np.load(a.truth)), dict(np.load(a.off)), dict(np.load(a.cap))
    n = off["placed"].shape[0]
    assert t["tc"].shape[0] == n and cap["placed"].shape[0] == n, "pair counts differ"
    problems = [k for k in SAME if not (off[k] == cap[k]).all()]
    if (cap["mapq"] > off["mapq"]).any():
        problems.append("MAPQ higher in CAP")
    if (off["xj"] != NA).any():
        problems.append("XJ in OFF")
    if ((cap["mapq"] < off["mapq"]) & (cap["xj"] == NA)).any():
        problems.append("MAPQ lower without XJ")
    w = sys.stdout.write
    w(f"## {a.label}\n\n")
    if problems:
        w("**Check failed:** " + ", ".join(problems) + ". Nothing is judged.\n")
        sys.exit(1)
    w("**Check:** the cap run changed MAPQ alone (placements, tiers, AS and proper flags the same, MAPQ never "
      "higher, lower only with XJ, no XJ in the off run).\n\n")
    unpl = unplaced_mask(Ref(a.fai))
    tm = times(a.time)
    lab = t["cls"] == CLS_TRUTH
    both_as = (off["asc"] != NA).all(axis=1, keepdims=True)
    s_pair = off["asc"].astype(np.int64).sum(axis=1, keepdims=True)
    has = cap["xj"] != NA
    gap = np.broadcast_to(s_pair, has.shape) - cap["xj"].astype(np.int64)
    E = off["placed"] & both_as & has & (gap == 0)
    okc = ok_of(off, t)
    chr_c, unp_c = on(off, unpl, False), on(off, unpl, True)
    tc = t["tc"].astype(np.int64)
    t_unp = lab & (tc >= 0) & unpl[np.clip(tc, 0, None)]
    key = tc * 10_000 + t["tp"].astype(np.int64) // BIN
    w(f"Pairs {n:,}; labelled mates {int(lab.sum()):,}; mates at an exact tie (E) {int(E.sum()):,}, of them "
      f"labelled {int((E & lab).sum()):,}, CERTA at the truth for {int((E & lab & okc).sum()):,} "
      f"({share(int((E & lab & okc).sum()), int((E & lab).sum()))}).\n\n")

    others = []
    for spec in a.other:
        name, path = spec.split("=", 1)
        o = dict(np.load(path))
        assert o["placed"].shape[0] == n, f"{name}'s pair count differs"
        others.append((name, o, ok_of(o, t)))

    w("### D: labelled mates at exact ties that CERTA and the comparator put on different chromosome copies\n\n"
      "The comparator gives them MAPQ 0, so both choices are coin tosses between copies. q: CERTA's share of "
      "the mates that exactly one of the two places at the truth; 95 % interval by resampling the truth's "
      f"100-kb bins ({a.boot:,} times, seed {a.seed}).\n\n"
      "| comparator | D | CERTA only at the truth | comparator only | both | neither | q (95 % interval) | "
      "truth bins (top 10's share of D) | CERTA CPU / peak memory | comparator CPU / peak memory |\n"
      "|---|---:|---:|---:|---:|---:|---|---|---|---|\n")
    rows = []
    for name, o, oko in others:
        D = E & lab & o["placed"] & (o["mapq"] == 0) & chr_c & on(o, unpl, False) & ~same_locus(off, o)
        c1, o1 = D & okc & ~oko, D & oko & ~okc
        nb_both, nb_none = int((D & okc & oko).sum()), int((D & ~okc & ~oko).sum())
        ids, inv = np.unique(key[D], return_inverse=True)
        cb = np.bincount(inv, weights=c1[D].astype(np.float64), minlength=len(ids))
        ob = np.bincount(inv, weights=o1[D].astype(np.float64), minlength=len(ids))
        sz = np.bincount(inv, minlength=len(ids))
        top = float(np.sort(sz)[::-1][:10].sum() / max(1, sz.sum()))
        c, oo = int(c1.sum()), int(o1.sum())
        q = c / (c + oo) if c + oo else float("nan")
        lo, hi = boot(cb, ob, a.boot, a.seed)
        rows.append(dict(test=a.label, comparator=name, D=int(D.sum()), certa_only=c, other_only=oo, both=nb_both,
                         neither=nb_none, q=f"{q:.4f}", lo=f"{lo:.4f}", hi=f"{hi:.4f}", bins=len(ids),
                         top10=f"{top:.4f}"))
        w(f"| {name} | {int(D.sum()):,} | {c:,} | {oo:,} | {nb_both:,} | {nb_none:,} | {q:.3f} ({lo:.3f}–{hi:.3f}) "
          f"| {len(ids):,} ({100 * top:.1f} %) | {cost(tm, 'certa')} | {cost(tm, name)} |\n")
        if "src" in t:
            parts = []
            for s, sname in ((1, "the mate's own edit certificate"), (2, "the pair certificate")):
                m = D & (t["src"] == s)
                cs, os_ = int((m & okc & ~oko).sum()), int((m & oko & ~okc).sum())
                parts.append(f"{sname}: D {int(m.sum()):,}, q {cs / (cs + os_):.3f}" if cs + os_
                             else f"{sname}: D {int(m.sum()):,}")
            rows[-1]["by_source"] = "; ".join(parts)
    for r in rows:
        if "by_source" in r:
            w(f"\n{r['comparator']}'s D by label: {r.pop('by_source')}.")
    w("\n\n")

    name0, o0, ok0 = others[0]
    tie0 = o0["placed"] & (o0["mapq"] == 0)
    w(f"### Labelled mates at exact ties, by {name0}'s MAPQ: each aligner's share at the truth\n\n"
      "| set | mates | CERTA | " + " | ".join(nm for nm, _, _ in others) + " |\n|---|---:|---:|"
      + "---:|" * len(others) + "\n")
    for title, m in ((f"{name0} MAPQ 0", E & lab & tie0),
                     (f"{name0} MAPQ above 0", E & lab & o0["placed"] & (o0["mapq"] > 0)),
                     (f"{name0} unmapped", E & lab & ~o0["placed"]), ("all", E & lab)):
        k = int(m.sum())
        w(f"| {title} | {k:,} | {share(int((m & okc).sum()), k)} | "
          + " | ".join(share(int((m & oko).sum()), k) for _, _, oko in others) + " |\n")

    w("\n### Labelled mates at exact ties, by where CERTA and the truth are\n\n"
      "| CERTA's placement | truth | mates | CERTA at the truth |\n|---|---|---:|---:|\n")
    t_chr = lab & (tc >= 0) & ~t_unp
    for cn, cm in (("chromosome", chr_c), ("unplaced contig", unp_c)):
        for tn, tmk in (("chromosome", t_chr), ("unplaced contig", t_unp)):
            m = E & lab & cm & tmk
            k = int(m.sum())
            w(f"| {cn} | {tn} | {k:,} | {share(int((m & okc).sum()), k)} |\n")

    w(f"\n### Ties between a chromosome copy and an unplaced one (CERTA and {name0} apart, {name0} MAPQ 0)\n\n"
      "| CERTA | " + name0 + " | mates | the chromosome copy at the truth | the unplaced copy at the truth | "
      "neither |\n|---|---|---:|---:|---:|---:|\n")
    apart = E & lab & tie0 & ~same_locus(off, o0)
    for cn, cm, onm, om, ok_chr, ok_unp in (
            ("chromosome", chr_c, "unplaced contig", on(o0, unpl, True), okc, ok0),
            ("unplaced contig", unp_c, "chromosome", on(o0, unpl, False), ok0, okc)):
        m = apart & cm & om
        k = int(m.sum())
        w(f"| {cn} | {onm} | {k:,} | {int((m & ok_chr).sum()):,} | {int((m & ok_unp).sum()):,} | "
          f"{int((m & ~ok_chr & ~ok_unp).sum()):,} |\n")

    fell = cap["mapq"] < off["mapq"]
    lf = fell & lab
    w(f"\n### The cap's lowered labelled mates (truth_2027-01_far): {int(lf.sum()):,}, CERTA at the truth for "
      f"{int((lf & okc).sum()):,} ({share(int((lf & okc).sum()), int(lf.sum()))})\n\n"
      "| S - XJ | mates | CERTA at the truth |\n|---|---:|---:|\n")
    g = np.where(has & both_as, gap, -1)
    for title, m in (("0", g == 0), ("1-4", (g >= 1) & (g <= 4)), ("5-9", (g >= 5) & (g <= 9)),
                     ("10 or more", g >= 10), ("other (no XJ, or a mate without AS)", g < 0)):
        mm = lf & m
        k = int(mm.sum())
        w(f"| {title} | {k:,} | {share(int((mm & okc).sum()), k)} |\n")
    dec = Counter((off["mapq"][lf] // 10 * 10).tolist())
    w("\nTheir MAPQ before the cap, by decade: " + ", ".join(f"{x}: {v:,}" for x, v in sorted(dec.items())) + ".\n")

    if a.tsv:
        with open(a.tsv, "w", newline="") as f:
            wr = csv.DictWriter(f, fieldnames=COLS, delimiter="\t", extrasaction="ignore")
            wr.writeheader()
            wr.writerows(rows)


def cmd_diag(a):
    """Post hoc (after the rule): the labelled mates at exact ties that the comparator gives MAPQ 0, split."""
    from truth_search_miss import TIERS
    t, off, cap, o = dict(np.load(a.truth)), dict(np.load(a.off)), dict(np.load(a.cap)), dict(np.load(a.other))
    ref = Ref(a.fai)
    both_as = (off["asc"] != NA).all(axis=1, keepdims=True)
    s_pair = off["asc"].astype(np.int64).sum(axis=1, keepdims=True)
    has = cap["xj"] != NA
    E = off["placed"] & both_as & has & (np.broadcast_to(s_pair, has.shape) - cap["xj"].astype(np.int64) == 0)
    lab = t["cls"] == CLS_TRUTH
    X = E & lab & o["placed"] & (o["mapq"] == 0)
    okc, oko, same = ok_of(off, t), ok_of(o, t), same_locus(off, o)
    w = sys.stdout.write
    w(f"## {a.label}: post hoc, labelled mates at exact ties that the comparator gives MAPQ 0 ({int(X.sum()):,})\n\n"
      f"| split | {HEAD}")

    def row(title, m):
        k = int(m.sum())
        w(f"| {title} | {k:,} | {share(int((m & okc).sum()), k)} | {share(int((m & oko).sum()), k)} | "
          f"{share(int((m & same).sum()), k)} |\n")

    row("all", X)
    for i, tn in enumerate(TIERS):
        if (X & (off["tier"] == i)).any():
            row(f"CERTA's tier {tn}", X & (off["tier"] == i))
    partner = E[:, ::-1]
    row("partner mate also at an exact tie", X & partner)
    row("partner mate not at an exact tie", X & ~partner)
    if "hap" in t:
        for code, hn in ((0, "maternal only"), (1, "paternal only"), (2, "both haplotypes, the same GRCh38 locus")):
            row(f"label: {hn}", X & (t["hap"] == code))
    tc = t["tc"].astype(np.int64)
    tp = t["tp"].astype(np.int64)
    in_par = ((tp >= PAR1[0]) & (tp <= PAR1[1])) | ((tp >= PAR2[0]) & (tp <= PAR2[1]))
    par = lab & (tc == ref.index.get("X", -9)) & in_par
    row("truth in chrX's PARs", X & par)
    row("truth outside the PARs", X & ~par)
    fell = cap["mapq"] < off["mapq"]
    w(f"\nLabelled mates with a truth in chrX's PARs: {int(par.sum()):,} of {int(lab.sum()):,}; at an exact tie "
      f"{int((par & E).sum()):,} of {int((lab & E).sum()):,}; lowered by the cap {int((par & fell).sum()):,} of "
      f"{int((lab & fell).sum()):,}, CERTA at the truth for {int((par & fell & okc).sum()):,} of them.\n")
    if a.mask_par:
        t2 = dict(t)
        t2["cls"] = t["cls"].copy()
        t2["cls"][par] = CLS_UNLAB
        np.savez(a.mask_par, **t2)
        w(f"\n(The truth without the PAR labels: {os.path.basename(a.mask_par)}.)\n")
    key = tc * 10_000 + t["tp"].astype(np.int64) // BIN
    ids, inv, cnt = np.unique(key[X], return_inverse=True, return_counts=True)
    w(f"\nThe 10 truth bins (100 kb) with the most of them, of {len(ids):,}:\n\n"
      f"| bin | {HEAD}")
    for j in np.argsort(-cnt, kind="stable")[:10]:
        c, b = int(ids[j] // 10_000), int(ids[j] % 10_000)
        m = X & (key == ids[j])
        k = int(m.sum())
        w(f"| {ref.names[c]}:{b * BIN // 1000:,}-{(b + 1) * BIN // 1000:,} kb | {k:,} | "
          f"{share(int((m & okc).sum()), k)} | {share(int((m & oko).sum()), k)} | "
          f"{share(int((m & same).sum()), k)} |\n")
    rest = X & ~np.isin(key, ids[np.argsort(-cnt, kind="stable")[:10]])
    k = int(rest.sum())
    w(f"| outside those 10 bins | {k:,} | {share(int((rest & okc).sum()), k)} | {share(int((rest & oko).sum()), k)} | "
      f"{share(int((rest & same).sum()), k)} |\n")


def read_row(path):
    with open(path, newline="") as f:
        r = next(csv.DictReader(f, delimiter="\t"))
    for k in ("D", "bins"):
        r[k] = int(r[k])
    for k in ("q", "lo", "hi"):
        r[k] = float(r[k])
    return r


def cmd_rule(a):
    h, x = read_row(a.h), read_row(a.a)
    few = lambda r: r["D"] < MIN_D or r["bins"] < MIN_BINS  # noqa: E731
    for r, nm in ((h, "test H"), (x, "test A")):
        print(f"{nm} ({r['comparator']}): D {r['D']:,} in {r['bins']:,} bins, q {r['q']:.3f} "
              f"({r['lo']:.3f}-{r['hi']:.3f})" + (", too few" if few(r) else ""))
    if few(h):
        v = "(4) too few in test H: no conclusion"
    elif h["lo"] <= 0.5 <= h["hi"]:
        v = "(2) the labels are fair at chromosome ties"
    elif h["hi"] < 0.5:
        v = "(2b) the labels favour the comparator's choices at chromosome ties"
    elif few(x):
        v = "(4') test H above 0.5, test A too few: (1) and (3) cannot be told apart"
    elif x["lo"] > 0.5:
        v = "(3) CERTA's choice between chromosome copies carries information that is not the labels'"
    else:
        v = "(1) the labels favour CERTA's choices at chromosome ties"
    print(f"verdict: {v}")


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest="cmd", required=True)
    s = sub.add_parser("score")
    s.add_argument("truth")
    s.add_argument("off")
    s.add_argument("cap")
    s.add_argument("fai")
    s.add_argument("--other", action="append", required=True)
    s.add_argument("--label", default="test")
    s.add_argument("--time", action="append")
    s.add_argument("--boot", type=int, default=2000)
    s.add_argument("--seed", type=int, default=1)
    s.add_argument("--tsv")
    r = sub.add_parser("rule")
    r.add_argument("h")
    r.add_argument("a")
    d = sub.add_parser("diag")
    d.add_argument("truth")
    d.add_argument("off")
    d.add_argument("cap")
    d.add_argument("fai")
    d.add_argument("other")
    d.add_argument("--label", default="test")
    d.add_argument("--mask-par", help="write the truth without the labels in chrX's PARs")
    a = p.parse_args()
    {"score": cmd_score, "rule": cmd_rule, "diag": cmd_diag}[a.cmd](a)


if __name__ == "__main__":
    main()
