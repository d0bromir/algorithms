#!/usr/bin/env python3
"""The pair-aware MAPQ of `certa map --intervals --mapq pair`
(bench/VALIDATION_RESULTS.md, "A MAPQ from both mates"): gradient-boosted
trees over both mates' records, fitted at the locus on HG002, written as
include/certa/mapq_model.h.

  samtools view RUN.bam | truth_mapq_pair.py feat truth.npz REF.fai OUT.npz
  truth_mapq_pair.py fit [--cv] [--xm] OUT.npz ... > include/certa/mapq_model.h
  truth_mapq_pair.py fit --t2t [--xm] OUT.npz ... > include/certa/mapq_model_t2t.h
  truth_mapq_pair.py relabel OUT.npz truth.npz RELABELLED.npz
  truth_mapq_pair.py eval [--half] [--src S] [--workers N] --model MODEL.h ... truth.npz OUT.npz NAME=RUN.npz ...
  samtools view PAIR.bam | truth_mapq_pair.py replay [--bwa PAIR_MODEL_H] [--workers N] MODEL.h FEAT.npz

RUN is paired interval mode with --iv-mapq cert, --iv-pair all,
--mapq-limit 10, --feature-tags and --long-gaps 0: --mapq pair reads each
mate's certified alignment, which --long-gaps 1 (the default) may write
realigned, with other fields. `feat` keeps per mate the SAM fields the
model reads (flag, MAPQ, |TLEN|, soft clips, XT, XE, XD, XO, XN, XB, XQ, AS,
NM, XS, XM; -1 when absent and for an unmapped record; with --t2t also XC,
the mate's placement on T2T-CHM13), whether it is placed with a truth, and
whether it is at the locus (truth_eval.py's rule at 150 bp). It also keeps
the placement itself (contig, unclipped leftmost position, strand), so that
`relabel` labels the same records against another truth of the read set (for
example truth_label.py's labels from the pair certificate) without mapping
again. `eval` takes the truth the features were labelled with; --src S counts
only the mates whose label came from source S (truth_label.py's src: 1 the
mate's own edit certificate, 2 the pair's).

The model's inputs (`features`, mirrored by pair_model_features in
certa/interval.h) are, per mate, its own record's
  tier, MAPQ, gap to the second-best locus (XD, else XO, minus XE; 11: none),
  XE, log2 of the clusters verified, XB, XQ, NM, soft clips / 5, the pair
  margin of a PR mate (AS + the other mate's AS - XS), proper / mate-unmapped
  flags, and |TLEN| in classes;
and the other mate's tier, MAPQ, gap, XE, XQ, NM, soft clips and margin.
With --t2t (t2t_model_features) also the mate's T2T placement: whether it
lifts to the record's locus, elsewhere, or not at all; its gap to the
second-best locus there, XE minus its XE there, its MAPQ there / 5 and its
tier; and the other mate's class and gap. With --xm the last input is XM,
the margin of a pair placed from the alignments found (place_pair's score
minus the best other pair found or the unpaired alternative; one value for
both mates): min(XM, 40) + 1, 0 when absent. A header says by its number of
inputs whether the trees read XM; CERTA reads only models fitted without it
(certa/pair_model.h): on HG002's held-out half XM changed the misplaced mates
by under 2 % at every N (truth_pair.sh fit, 2026-11-20).

`fit` trains trees of depth --depth (4) by Newton boosting on the log loss of
"placed more than 150 bp from the truth" (--rounds 300, rate 0.1, L2 1, every
misplaced mate and 1 in 8 of the others, weighted 8; seed 7), so the score is
the log odds of a misplacement. The committed T2T model is --depth 6
--rounds 400 (truth_pair.sh fit). MAPQ is -10 log10 of that probability, rounded, at most 60;
the header holds the log-odds thresholds of every MAPQ value, so that CERTA
and this script compute it with the same additions and comparisons. --cv fits
on the even pairs and reports the odd pairs at matched N.
"""
import argparse
import re
import sys

import numpy as np

sys.path.insert(0, __import__("os").path.dirname(__file__))
from truth_eval import read_sam  # noqa: E402
from truth_lift import CLS_TRUTH, STRATA, Ref  # noqa: E402

TIERS = ("S0", "S1", "SR", "S2", "SL", "PR", "R", "IV", "MR")
PR = TIERS.index("PR")
KEYS = ("XE", "XD", "XO", "XN", "XB", "XQ", "AS", "NM", "XS", "XM")
XC = ("t_cls", "t_tier", "t_mq", "t_xe", "t_xd", "t_xo")  # --t2t: XC:Z:cls,tier,mapq,xe,xd,xo
TG = re.compile(r"\t(" + "|".join(KEYS) + r"):i:(-?\d+)")
CLIP = re.compile(r"(\d+)S")
TLEN_BINS = (1, 200, 300, 400, 500, 700, 1000)
OWN = ("tier", "mq", "gap", "xe", "xn", "xb", "xq", "nm", "clip", "margin", "pp", "tlen")
PART = ("tier", "mq", "gap", "xe", "xq", "nm", "clip", "margin")
NAMES = OWN + tuple("p_" + k for k in PART)
T2T = ("t_cls", "t_gap", "t_dx", "t_mq", "t_tier", "p_t_cls", "p_t_gap")
DEPTH, ROUNDS, RATE, LAM, MIN_H, KEEP, SEED = 4, 300, 0.1, 1.0, 20.0, 8, 7  # --depth, --rounds


def names(t2t, xm):
    """The model's inputs in order: NAMES, then T2T (--t2t), then xm last (--xm)."""
    return NAMES + (T2T if t2t else ()) + (("xm",) if xm else ())


def cmd_feat(a):
    t = np.load(a.truth)
    n = t["cls"].shape[0]
    ref = Ref(a.fai)
    f = {k: np.full((n, 2), -1, np.int32) for k in KEYS + XC}
    f["t_cls"][:] = 0
    tier = np.full((n, 2), -1, np.int8)
    flag2, clip, tlen, mq = (np.zeros((n, 2), d) for d in (np.int16, np.int16, np.int32, np.int16))

    def tee():
        for line in sys.stdin:
            if line[0] != "@":
                c = line.split("\t", 11)
                flag = int(c[1])
                if not flag & (256 | 2048):
                    i, m = int(c[0][1:]), 1 if flag & 128 else 0
                    flag2[i, m] = flag
                    if not flag & 4:
                        mq[i, m] = int(c[4])
                        tlen[i, m] = abs(int(c[8]))
                        clip[i, m] = sum(int(x) for x in CLIP.findall(c[5]))
                        if len(c) > 11:
                            rest = "\t" + c[11]
                            for k, v in TG.findall(rest):
                                f[k][i, m] = int(v)
                            x = re.search(r"\tXT:Z:(\w+)", rest)
                            if x and x.group(1) in TIERS:
                                tier[i, m] = TIERS.index(x.group(1))
                            x = re.search(r"\tXC:Z:([-\d,]+)", rest)
                            if x:
                                for k, v in zip(XC, x.group(1).split(",")):
                                    f[k][i, m] = int(v)
            yield line
    r = read_sam(tee(), n, ref.index)
    ref.par_to_x(r["rc"], r["left"])
    truth, ok = labels(r, t)
    np.savez(a.out, truth=truth, placed=r["placed"], ok=ok, mapq=mq, tier=tier, flag=flag2, clip=clip, tlen=tlen,
             rc=r["rc"].astype(np.int32), left=r["left"], strand=r["strand"], **f)


def labels(z, t):
    """Which mates have a truth, and which of them are placed at the locus (feat's rule)."""
    truth = t["cls"] == CLS_TRUTH
    ok = z["placed"] & truth & (z["rc"] == t["tc"]) & (z["strand"] == t["ts"]) & \
        (np.abs(z["left"] + 1 - t["tp"].astype(np.int64)) <= 150)
    return truth, ok


def cmd_relabel(a):
    """OUT.npz of feat, labelled against another truth of the same read set; every other array is copied."""
    z = dict(np.load(a.npz))
    if "rc" not in z:
        raise SystemExit(f"{a.npz} has no placements (feat before 2026-12-28): map again")
    t = np.load(a.truth)
    if t["cls"].shape != z["truth"].shape:
        raise SystemExit(f"{a.truth} is of another read set ({t['cls'].shape[0]:,} pairs, not {z['truth'].shape[0]:,})")
    z["truth"], z["ok"] = labels(z, t)
    np.savez(a.out, **z)
    print(f"[relabel] {int(z['truth'].sum()):,} mates with a truth, {int((z['placed'] & z['truth'] & ~z['ok']).sum()):,} "
          f"of them placed elsewhere", file=sys.stderr)


def log2i(v):
    """floor(log2(v)) for integers v >= 1 (exact)."""
    return np.frexp(v.astype(np.float64))[1].astype(np.int32) - 1


def features(z, t2t=False, xm=False, skip=-1):
    """(n, 2, F) int32: each mate's own inputs, then the other mate's (pair_model_features); with t2t
    also the T2T-CHM13 inputs (t2t_model_features); with xm the pair's XM last. skip >= 0 emulates a lean
    --t2t: a pair whose mates are both of tier S0 or S1 with gap >= skip has no T2T lookup (class 4, no T2T
    placement, for both mates)."""
    mapped = (z["flag"] & 4) == 0
    g = lambda k: np.where(mapped, z[k], -1)  # noqa: E731
    tier = np.where(mapped, z["tier"].astype(np.int32), -1)
    xe, xd, xo = g("XE"), g("XD"), g("XO")
    second = np.where(xd >= 0, xd, xo)
    own = {
        "tier": tier + 1,
        "mq": np.where(mapped, np.clip(z["mapq"], 0, 60), 0),
        "gap": np.where(mapped & (second >= 0), np.clip(second - xe, 0, 10), 11),
        "xe": np.clip(xe, -1, 10) + 1,
        "xn": np.minimum(log2i(np.maximum(g("XN"), 0) + 1), 15),
        "xb": np.clip(g("XB"), 0, 3),
        "xq": np.clip(g("XQ"), 0, 60),
        "nm": np.clip(g("NM"), 0, 15),
        "clip": np.where(mapped, np.minimum(z["clip"] // 5, 15), 0),
        "pp": ((z["flag"] & 2) > 0) * 2 + ((z["flag"] & 8) > 0),
        "tlen": np.where(mapped, np.digitize(z["tlen"], TLEN_BINS), 0),
    }
    AS, xs = g("AS"), g("XS")
    pm = mapped[:, ::-1]
    own["margin"] = np.where((tier == PR) & (xs > -1000) & pm, np.clip(AS + AS[:, ::-1] - xs, 0, 40) + 1, 0)
    cols = [own[k] for k in OWN] + [own[k][:, ::-1] for k in PART]
    if t2t:
        cls = np.where(mapped, z["t_cls"], 0)
        sk = np.zeros_like(mapped)
        if skip >= 0:
            s = mapped & (tier >= 0) & (tier <= 1) & (own["gap"] >= skip)
            sk[:] = (s[:, 0] & s[:, 1])[:, None]
        cls = np.where(sk, 4, cls)
        on = (cls > 0) & ~sk
        tsec = np.where(z["t_xd"] >= 0, z["t_xd"], z["t_xo"])
        tgap = np.where(sk, 11, np.where(~on, 12, np.where(tsec >= 0, np.clip(tsec - z["t_xe"], 0, 10), 11)))
        tdx = np.where(on & (z["t_xe"] >= 0) & (xe >= 0), np.clip(xe - z["t_xe"], -3, 5) + 3, 9)
        cols += [cls, tgap, tdx, np.where(on, np.minimum(z["t_mq"], 60) // 5, 0), np.where(on, z["t_tier"] + 1, 0),
                 cls[:, ::-1], tgap[:, ::-1]]
    if xm:
        x = g("XM")
        cols.append(np.where(x >= 0, np.minimum(x, 40) + 1, 0))
    return np.stack(cols, axis=-1).astype(np.int32)


class Trees:
    """Trees of depth `depth` in level order: node k of level d at (1 << d) - 1 + k
    goes right when x[feat] > thr (feat -1: always left)."""

    def __init__(self, base, feat, thr, leaf, depth):
        self.base, self.feat, self.thr, self.leaf, self.depth = base, feat, thr, leaf, depth

    def score(self, X):
        n = X.shape[0]
        f = np.full(n, self.base)
        rows = np.arange(n)
        for t in range(len(self.leaf)):
            node = np.zeros(n, np.int64)
            for d in range(self.depth):
                k = (1 << d) - 1 + node
                fj = self.feat[t][k]
                go = (fj >= 0) & (X[rows, np.maximum(fj, 0)] > self.thr[t][k])
                node = node * 2 + go
            f += self.leaf[t][node]
        return f


# fit --workers N: N forked processes compute a level's histograms, each for
# its share of the inputs, from arrays they share with this process. The
# splits are chosen here from the same sums in the same order, so the trees
# are those of the serial fit, bit for bit.
_SHARED = {}


def _histograms(job):
    j, nn, b = job
    s = _SHARED
    key = s["node"] * b + s["X"][j]
    return np.bincount(key, s["gr"], nn * b), np.bincount(key, s["h"], nn * b)


def fit(X, y, w, base, depth=DEPTH, rounds=ROUNDS, log=sys.stderr, workers=1):
    n, F = X.shape
    nb = X.max(axis=0) + 1
    Xc = np.ascontiguousarray(X.T)  # one input per row, read contiguously
    f = np.full(n, base)
    nodes = (1 << depth) - 1
    feat = np.full((rounds, nodes), -1, np.int64)
    thr = np.zeros((rounds, nodes), np.int64)
    leaf = np.zeros((rounds, 1 << depth))
    rows = np.arange(n)
    pool = None
    if workers > 1:
        import multiprocessing as mp
        ctx = mp.get_context("fork")
        _SHARED.update(X=Xc, gr=np.frombuffer(ctx.RawArray("d", n)), h=np.frombuffer(ctx.RawArray("d", n)),
                       node=np.frombuffer(ctx.RawArray("q", n), np.int64))
        pool = ctx.Pool(workers)
    try:
        for r in range(rounds):
            p = 1 / (1 + np.exp(-f))
            gr = (p - y) * w
            h = np.maximum(p * (1 - p), 1e-6) * w
            node = np.zeros(n, np.int64)
            if pool:
                _SHARED["gr"][:] = gr
                _SHARED["h"][:] = h
            for d in range(depth):
                nn = 1 << d
                best_gain = np.zeros(nn)
                if pool:
                    _SHARED["node"][:] = node
                    hist = pool.map(_histograms, [(j, nn, int(nb[j])) for j in range(F)])
                for j in range(F):
                    b = int(nb[j])
                    if pool:
                        G, H = hist[j]
                    else:
                        key = node * b + Xc[j]
                        G, H = np.bincount(key, gr, nn * b), np.bincount(key, h, nn * b)
                    G, H = G.reshape(nn, b), H.reshape(nn, b)
                    GL, HL = np.cumsum(G, 1), np.cumsum(H, 1)
                    GT, HT = GL[:, -1:], HL[:, -1:]
                    GR, HR = GT - GL, HT - HL
                    gain = GL ** 2 / (HL + LAM) + GR ** 2 / (HR + LAM) - GT ** 2 / (HT + LAM)
                    gain[(HL < MIN_H) | (HR < MIN_H)] = 0
                    gain[:, -1] = 0
                    bi = np.argmax(gain, axis=1)
                    bg = gain[np.arange(nn), bi]
                    better = bg > best_gain
                    k = (1 << d) - 1 + np.arange(nn)
                    feat[r, k[better]] = j
                    thr[r, k[better]] = bi[better]
                    best_gain = np.where(better, bg, best_gain)
                k = (1 << d) - 1 + node
                fj = feat[r, k]
                go = (fj >= 0) & (Xc[np.maximum(fj, 0), rows] > thr[r, k])
                node = node * 2 + go
            G = np.bincount(node, gr, 1 << depth)
            H = np.bincount(node, h, 1 << depth)
            leaf[r] = -G / (H + LAM) * RATE
            f += leaf[r][node]
            if r % 50 == 0 or r == rounds - 1:
                ll = -np.sum(w * (y * np.log(p + 1e-12) + (1 - y) * np.log(1 - p + 1e-12))) / w.sum()
                print(f"[fit] round {r}: log loss {ll:.6f}", file=log, flush=True)
    finally:
        if pool:
            pool.close()
            pool.join()
            _SHARED.clear()
    return Trees(base, feat, thr, leaf, depth)


# eval --workers N: N forked processes score blocks of the mates, from inputs
# they share with this process. Each mate's sum runs over the trees in the same
# order, so the MAPQ are those of the serial score, bit for bit.
_ROWS = {}


def _score_block(job):
    lo, hi = job
    return _ROWS["m"].score(_ROWS["X"][lo:hi])


def score_rows(m, X, workers=1):
    """m.score(X), in `workers` forked processes (Linux) when the rows are many enough."""
    n = X.shape[0]
    if workers <= 1 or n < 1000 * workers:
        return m.score(X)
    import multiprocessing as mp
    step = -(-n // workers)
    _ROWS.update(m=m, X=X)
    try:
        with mp.get_context("fork").Pool(workers) as pool:
            return np.concatenate(pool.map(_score_block, [(lo, min(lo + step, n)) for lo in range(0, n, step)]))
    finally:
        _ROWS.clear()


def q_thresholds():
    """MAPQ q >= 1 when the log odds are <= T[q]: -10 log10 p >= q - 0.5."""
    p = 10.0 ** (-(np.arange(1, 61) - 0.5) / 10)
    return np.log(p / (1 - p))


def to_mapq(score, T):
    return (score[:, None] <= T[None, :]).sum(axis=1)


def training_set(paths, half, t2t, drop=(), xm=False, skip=-1):
    Xs, ys = [], []
    for p in paths:
        z = np.load(p)
        F = features(z, t2t, xm, skip)
        for k in drop:  # held at 0: one bin, so no split on it
            F[..., names(t2t, xm).index(k)] = 0
        n = F.shape[0]
        sel = z["placed"] & z["truth"]
        if half is not None:
            sel &= (np.arange(n) % 2 == half)[:, None]
        Xs.append(F[sel])
        ys.append((~z["ok"][sel]).astype(np.float64))
    X, y = np.concatenate(Xs), np.concatenate(ys)
    rng = np.random.default_rng(SEED)
    keep = (y == 1) | (rng.random(len(y)) < 1 / KEEP)
    X, y = X[keep], y[keep]
    w = np.where(y == 1, 1.0, float(KEEP))
    return X, y, w, float(np.log(np.sum(w * y) / np.sum(w * (1 - y))))


def write_header(m, paths, t2t, xm=False, out=sys.stdout, skip=-1):
    T = q_thresholds()
    nodes = (1 << m.depth) - 1
    k = "kT2tModel" if t2t else "kModel"
    nf = len(names(t2t, xm))
    what = ("both mates' records and their placements on T2T-CHM13 (--t2t)" if t2t else "both mates' records")
    if xm:
        what += ",\n// the last input the pair's XM"
    if skip >= 0:
        what += f",\n// t2t-skip {skip}: pairs of S0/S1 mates with gap >= {skip} have no T2T lookup (class 4)"
    out.write("// Generated by bench/truth_mapq_pair.py from " + ", ".join(p.rsplit("/", 1)[-1] for p in paths) +
              f".\n// The MAPQ of `certa map --intervals --mapq pair`: boosted trees over {what}\n"
              "// (bench/VALIDATION_RESULTS.md, \"A MAPQ from both mates\"). Inputs: certa/pair_model.h.\n"
              "#pragma once\n#include <cstdint>\n\nnamespace certa {\n\n")
    out.write(f"constexpr int {k}Features = {nf}, {k}Trees = {len(m.leaf)}, {k}Depth = {m.depth};\n")
    out.write(f"constexpr double {k}Base = {m.base!r};\n")
    out.write(f"// MAPQ q >= 1 when the score is <= {k}Q[q - 1].\n")
    out.write(f"constexpr double {k}Q[60] = {{" + ", ".join(repr(float(v)) for v in T) + "};\n")
    out.write("// Per tree, node k of level d at (1 << d) - 1 + k: right when x[feat] > thr (feat -1: left).\n")
    for name, arr, typ, width in (("Feat", m.feat, "int8_t", nodes), ("Thr", m.thr, "int8_t", nodes),
                                  ("Leaf", m.leaf, "double", 1 << m.depth)):
        out.write(f"constexpr {typ} {k}{name}[{len(m.leaf)}][{width}] = {{\n")
        for t in range(len(m.leaf)):
            vals = (repr(float(v)) for v in arr[t]) if typ == "double" else (str(int(v)) for v in arr[t])
            out.write("  {" + ", ".join(vals) + "},\n")
        out.write("};\n")
    out.write("\n}  // namespace certa\n")


def read_header(path):
    """(trees, MAPQ thresholds, whether the model reads the T2T inputs, whether it reads XM, its t2t-skip
    threshold or -1)."""
    s = open(path).read()
    t2t = "kT2tModelBase" in s
    sm = re.search(r"// t2t-skip (\d+):", s)
    skip = int(sm.group(1)) if sm else -1
    k = "kT2tModel" if t2t else "kModel"
    nf = int(re.search(k + r"Features = (\d+)", s).group(1))
    if nf not in (len(names(t2t, False)), len(names(t2t, True))):
        raise SystemExit(f"{path}: {nf} inputs, not a layout of this script")
    xm = nf == len(names(t2t, True))

    def arr(name):
        body = s[s.index(name):]
        body = body[body.index("{") + 1:body.index("};")]
        return [float(v) for v in re.findall(r"-?\d+(?:\.\d*)?(?:e-?\d+)?", body)]
    nt = int(re.search(k + r"Trees = (\d+)", s).group(1))
    depth = int(re.search(k + r"Depth = (\d+)", s).group(1))
    nodes = (1 << depth) - 1
    base = float(re.search(k + r"Base = (\S+);", s).group(1))
    feat = np.array(arr(k + "Feat["), np.int64).reshape(nt, nodes)
    thr = np.array(arr(k + "Thr["), np.int64).reshape(nt, nodes)
    leaf = np.array(arr(k + "Leaf["), np.float64).reshape(nt, 1 << depth)
    T = np.array(arr(k + "Q["), np.float64)
    return Trees(base, feat, thr, leaf, depth), T, t2t, xm, skip


def at_n(mq, bad, n):
    """Misplaced among the n most confident (the boundary MAPQ pro rata)."""
    order = np.argsort(-mq, kind="stable")
    m, b = mq[order], bad[order]
    if n >= len(m):
        return float(b.sum())
    q = m[n - 1]
    above = m > q
    at = m == q
    return float(b[above].sum()) + (n - int(above.sum())) * float(b[at].sum()) / float(at.sum())


def cmd_fit(a):
    drop = [k for k in a.drop.split(",") if k]
    if a.t2t_skip >= 0 and not a.t2t:
        raise SystemExit("--t2t-skip needs --t2t")
    X, y, w, base = training_set(a.npz, 0 if a.cv else None, a.t2t, drop, a.xm, a.t2t_skip)
    print(f"[fit] {len(y):,} rows, {int(y.sum()):,} misplaced; inputs: {len(names(a.t2t, a.xm))} "
          f"(XM: {'yes' if a.xm else 'no'}); not split on: {', '.join(drop) or 'none'}; "
          f"t2t-skip: {a.t2t_skip if a.t2t_skip >= 0 else 'none'}", file=sys.stderr)
    m = fit(X, y, w, base, a.depth, a.rounds, workers=a.workers)
    write_header(m, a.npz, a.t2t, a.xm, skip=a.t2t_skip)


def mapq_of(z, m, T, t2t, xm, mask=None, skip=-1, workers=1):
    """The model's MAPQ of every mapped mate (of the mates in mask, if given; 0 elsewhere)."""
    F = features(z, t2t, xm, skip)
    sel = (z["flag"] & 4) == 0
    if mask is not None:
        sel = sel & mask
    q = np.zeros(z["flag"].shape, np.int64)
    q[sel] = to_mapq(score_rows(m, F[sel], workers), T)
    return q


def cmd_eval(a):
    """Misplaced per million at matched N: the models on FEAT.npz (--half: odd pairs only), the run's own
    MAPQ, and other runs (truth_t2t.py place npz files) on the same mates. --src and --stratum score a subset;
    --ref adds the N of truth_pair_labels.py: that run's mates with MAPQ >= 40 in the set."""
    z = np.load(a.npz)
    n = z["truth"].shape[0]
    half = (np.arange(n) % 2 == 1)[:, None] if a.half else np.ones((n, 1), bool)
    t = np.load(a.truth)
    if not np.array_equal(z["truth"], t["cls"] == CLS_TRUTH):
        raise SystemExit(f"{a.npz} was labelled with another truth than {a.truth}: relabel it")
    truth = (t["cls"] == CLS_TRUTH) & half
    if a.src is not None:
        if "src" not in t.files:
            raise SystemExit(f"{a.truth} has no label sources (truth_label.py before 2026-12-19)")
        truth &= t["src"] == a.src
    if a.stratum is not None:
        names = [name for name, _, _ in STRATA]
        if a.stratum not in names:
            raise SystemExit(f"--stratum {a.stratum}: not one of {', '.join(names)}")
        truth &= ((t["st"] >> names.index(a.stratum)) & 1).astype(bool)
    nt = int(truth.sum())
    runs = {"the run's MAPQ": (z["mapq"].astype(np.int64), z["placed"], z["ok"])}
    for path in a.model:
        m, T, t2t, xm, skip = read_header(path)
        runs[f"--mapq pair ({path.rsplit('/', 1)[-1]})"] = (mapq_of(z, m, T, t2t, xm, z["placed"] & truth, skip, a.workers),
                                                           z["placed"], z["ok"])
    for spec in a.runs:
        name, p = spec.split("=", 1)
        r = np.load(p)
        ok = r["placed"] & (r["rc"] == t["tc"]) & (r["strand"] == t["ts"]) & \
            (np.abs(r["left"].astype(np.int64) - (t["tp"].astype(np.int64) - 1)) <= 150)
        runs[name] = (r["mapq"].astype(np.int64), r["placed"], ok)
    shares = [float(s) for s in a.shares.split(",")]
    ns = [int(round(s * nt)) for s in shares]
    head = [f"{100 * s:.2f} %" for s in shares]
    if a.ref is not None:
        if a.ref not in runs:
            raise SystemExit(f"--ref {a.ref}: no such run")
        mq, pl, _ = runs[a.ref]
        ns.append(int((pl & truth & (mq >= 40)).sum()))
        head.append(f"{a.ref}'s MAPQ >= 40 ({100 * ns[-1] / max(nt, 1):.2f} %)")
    print("| run | " + " | ".join(head) + " | MAPQ >= 40 |")
    print("|---|" + "---|" * (len(ns) + 1))
    for name, (mq, pl, ok) in runs.items():
        sel = pl & truth
        row = [at_n(mq[sel], ~ok[sel], k) / k * 1e6 if k else 0.0 for k in ns]
        print(f"| {name} | " + " | ".join(f"{v:,.1f}" for v in row) + f" | {100 * np.mean(mq[sel] >= 40):.2f} % |")
    of = f" labelled from source {a.src}" if a.src is not None else ""
    if a.stratum is not None:
        of += f" in the {a.stratum} stratum"
    print(f"\n{nt:,} mates with a truth{of}; misplaced per million among each run's N most confident.")


def bwa_scale(path):
    """kBwaScale of certa/pair_model.h: the model's MAPQ (a Phred) on BWA-MEM's scale."""
    s = open(path).read()
    body = s[s.index("kBwaScale[kBwaScaleMax + 1] = {"):]
    return np.array([int(v) for v in re.findall(r"\d+", body[body.index("{") + 1:body.index("}")])], np.int64)


def cmd_replay(a):
    """CERTA's --mapq pair MAPQ (stdin) against this script's on the same records (FEAT.npz: the same run's
    features, from --feature-tags). --bwa: CERTA wrote it on BWA-MEM's scale (--mapq-scale bwa, the default)."""
    m, T, t2t, xm, skip = read_header(a.model)
    z = np.load(a.npz)
    want = mapq_of(z, m, T, t2t, xm, skip=skip, workers=a.workers)
    if a.bwa:
        sc = bwa_scale(a.bwa)
        want = sc[np.minimum(want, len(sc) - 1)]
    n = want.shape[0]
    got = np.full((n, 2), -1, np.int64)
    for line in sys.stdin:
        if line[0] == "@":
            continue
        c = line.split("\t", 6)
        flag = int(c[1])
        if flag & (256 | 2048 | 4):
            continue
        got[int(c[0][1:]), 1 if flag & 128 else 0] = int(c[4])
    mapped = (z["flag"] & 4) == 0
    bad = mapped & (got != want)
    print(f"[replay] {int(mapped.sum()):,} mapped mates, {int(bad.sum()):,} differ")
    sys.exit(1 if bad.any() else 0)


def main():
    ap = argparse.ArgumentParser()
    sp = ap.add_subparsers(dest="cmd", required=True)
    p = sp.add_parser("feat")
    p.add_argument("truth"), p.add_argument("fai"), p.add_argument("out")
    p = sp.add_parser("fit")
    p.add_argument("--cv", action="store_true")
    p.add_argument("--t2t", action="store_true")
    p.add_argument("--depth", type=int, default=DEPTH)
    p.add_argument("--rounds", type=int, default=ROUNDS)
    p.add_argument("--xm", action="store_true", help="XM, the margin of a pair placed from the alignments found, "
                   "as the last input")
    p.add_argument("--workers", type=int, default=1, help="processes for a level's histograms (Linux: fork); "
                   "the trees are the same for every value")
    p.add_argument("--drop", default="", help="inputs the trees may not split on (comma-separated names, e.g. "
                   "xe,nm,clip,xq,p_xe,p_nm,p_clip,p_xq: the counts of the read's own edits)")
    p.add_argument("--t2t-skip", type=int, default=-1, help="with --t2t, emulate a lean --t2t: pairs whose mates "
                   "are both S0/S1 with gap >= this have no T2T lookup (class 4); recorded in the header for eval "
                   "and replay")
    p.add_argument("npz", nargs="+")
    p = sp.add_parser("relabel")
    p.add_argument("npz"), p.add_argument("truth"), p.add_argument("out")
    p = sp.add_parser("eval")
    p.add_argument("--half", action="store_true")
    p.add_argument("--src", type=int, default=None, help="only the mates labelled from this source (truth_label.py "
                   "src: 1 the mate's own edit certificate, 2 the pair's)")
    p.add_argument("--stratum", default=None, help="only the mates in this GIAB stratum (truth_lift.py STRATA, "
                   "e.g. segdup)")
    p.add_argument("--ref", default=None, help="also at N = this run's mates with MAPQ >= 40 in the set "
                   "(truth_pair_labels.py's N), e.g. minibwa")
    p.add_argument("--shares", default="0.9975,0.9929,0.98,0.95")
    p.add_argument("--model", action="append", default=[])
    p.add_argument("--workers", type=int, default=1, help="processes scoring the mates (Linux: fork); "
                   "the same MAPQ as one")
    p.add_argument("truth"), p.add_argument("npz"), p.add_argument("runs", nargs="*")
    p = sp.add_parser("replay")
    p.add_argument("--bwa", help="certa/pair_model.h: the records' MAPQ is on BWA-MEM's scale")
    p.add_argument("--workers", type=int, default=1, help="processes scoring the mates (Linux: fork); "
                   "the same MAPQ as one")
    p.add_argument("model"), p.add_argument("npz")
    a = ap.parse_args()
    {"feat": cmd_feat, "relabel": cmd_relabel, "fit": cmd_fit, "eval": cmd_eval, "replay": cmd_replay}[a.cmd](a)


if __name__ == "__main__":
    main()
