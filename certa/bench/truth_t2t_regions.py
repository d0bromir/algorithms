#!/usr/bin/env python3
"""Could a T2T-CHM13 index of GRCh38's hard regions alone keep --t2t's gain?

  truth_t2t_regions.py TRUTH.npz FAI CHAIN STRAT_DIR DEFAULT.npz T2T.npz BWA_T2T.npz
      [--index T2T.cidx] [--time NAME=FILE ...] [--label TEXT] [--tsv OUT.tsv] > report.md

--t2t maps every pair on T2T-CHM13 as well, and the pair model reads where
that placement lifts to on GRCh38. An index of a set R of T2T-CHM13's
sequence alone (the rest masked to N, so that the chain still lifts it) finds
the same T2T placement when it lies in R, and none otherwise. Three sets, each
with the T2T sequence that does not lift to GRCh38:
  R0  nothing else: a sink for the sequence GRCh38 lacks;
  R1  and the sequence that lifts into GIAB's low-mappability regions and
      segmental duplications (Union/GRCh38_alllowmapandsegdupregions);
  R2  and the sequence that lifts into any of GIAB's difficult regions
      (Union/GRCh38_alldifficultregions).

The estimate, before any index is built: a mate keeps --t2t's MAPQ (T2T.npz)
when its T2T placement lies in R, and takes the default build's (DEFAULT.npz)
otherwise. BWA-MEM2's placement on T2T-CHM13 (truth_t2t.py place --chain,
BWA_T2T.npz) stands in for CERTA's own, which the records do not keep. It is in
R when it is mapped without a lift, or when it lifts to a read span (150 bp)
that overlaps the set's regions. A mate that BWA-MEM2 leaves unmapped there
keeps --t2t's MAPQ. The two runs place every mate alike, so only the MAPQ
mixes. Scored as truth_nopar.py, with all labels and without chrX's PAR labels.

R's share of T2T-CHM13 comes from the chain's blocks (CHAIN, T2T-CHM13 to
GRCh38) and the BEDs. --index reads the full T2T index's layout to estimate
the memory of one masked to R: the same reference and bucket directory, and
R's share of the entries.
"""
import argparse
import csv
import gzip
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from truth_far import SHARES, ok_of  # noqa: E402
from truth_lift import CLS_TRUTH, Ref, ensembl  # noqa: E402
from truth_nopar import par_mask, score  # noqa: E402
from truth_search_miss import times  # noqa: E402

SPAN = 150
SETS = (("R0", None), ("R1", "Union/GRCh38_alllowmapandsegdupregions.bed.gz"),
        ("R2", "Union/GRCh38_alldifficultregions.bed.gz"))
# BWA-MEM2's T2T placements (truth_t2t.py place --chain): state 1 lifts to GRCh38, 2 is mapped without a lift.
CLASSES = ("no lift", "lifts into R1's regions", "lifts into R2's other regions", "lifts outside both", "unmapped")
GIB = float(1 << 30)


def merged(iv):
    """Sorted, disjoint (starts, ends) of a list of half-open intervals."""
    iv.sort()
    m = []
    for s, e in iv:
        if m and s <= m[-1][1]:
            m[-1][1] = max(m[-1][1], e)
        else:
            m.append([s, e])
    a = np.array(m, dtype=np.int64).reshape(-1, 2)
    return a[:, 0], a[:, 1]


def read_bed(path):
    """{contig: (starts, ends)} in the BED's own names."""
    iv = {}
    with (gzip.open(path, "rt") if path.endswith(".gz") else open(path)) as f:
        for line in f:
            if line.startswith(("#", "track", "browser")):
                continue
            c, s, e = line.split("\t", 3)[:3]
            iv.setdefault(c, []).append((int(s), int(e)))
    return {c: merged(v) for c, v in iv.items()}


def upto(S, E, x):
    """Bases of the disjoint sorted intervals (S, E) below each x."""
    L = np.concatenate(([0], np.cumsum(E - S)))
    i = np.searchsorted(S, x, side="left")
    over = np.where(i > 0, np.maximum(0, E[np.maximum(i - 1, 0)] - x), 0)
    return L[i] - over


def read_chain(path):
    """Each chain: (t name, t size, q name, q size, q strand, (n, 3) blocks of t start, q start, size)."""
    with (gzip.open(path, "rt") if path.endswith(".gz") else open(path)) as f:
        head, blocks, t, q = None, [], 0, 0
        for line in f:
            p = line.split()
            if not p:
                continue
            if p[0] == "chain":
                if head:
                    yield head + (np.array(blocks, dtype=np.int64).reshape(-1, 3),)
                assert p[4] == "+", "the chain's T2T side is on the reverse strand"
                head, blocks, t, q = (p[2], int(p[3]), p[7], int(p[8]), p[9]), [], int(p[5]), int(p[10])
                continue
            n = int(p[0])
            blocks.append((t, q, n))
            if len(p) == 3:
                t, q = t + n + int(p[1]), q + n + int(p[2])
        if head:
            yield head + (np.array(blocks, dtype=np.int64).reshape(-1, 3),)


def r_share(chain, beds):
    """T2T-CHM13's length, its bases no block covers, the blocks' length, and per BED the bases lifting into it."""
    size, tiv, into, blocks = {}, {}, {k: 0 for k in beds}, 0
    for tname, tsize, qname, qsize, qstrand, b in read_chain(chain):
        size[tname] = tsize
        tiv.setdefault(tname, []).append(np.stack([b[:, 0], b[:, 0] + b[:, 2]], axis=1))
        blocks += int(b[:, 2].sum())
        qa = b[:, 1] if qstrand == "+" else qsize - b[:, 1] - b[:, 2]
        for k, bed in beds.items():
            if qname in bed:
                S, E = bed[qname]
                into[k] += int((upto(S, E, qa + b[:, 2]) - upto(S, E, qa)).sum())
    covered = 0
    for parts in tiv.values():
        iv = np.concatenate(parts)
        iv = iv[np.argsort(iv[:, 0], kind="stable")]
        top = np.concatenate(([-1], np.maximum.accumulate(iv[:, 1])[:-1]))
        covered += int(np.maximum(0, iv[:, 1] - np.maximum(iv[:, 0], top)).sum())
    total = sum(size.values())
    return total, total - covered, blocks, covered, into, len(size)


def index_layout(path):
    """(reference length, entries, bytes an entry holds in memory, directory entries) of a v3 CERTA index."""
    with open(path, "rb") as f:
        assert f.read(8) == b"CERTAIX3", f"{path}: not a v3 CERTA index"
        _q, _s, _dir_bits, key_bits = np.frombuffer(f.read(16), dtype="<i4")
        n = int(np.frombuffer(f.read(8), dtype="<u8")[0])
        for _ in range(n):
            f.seek(int(np.frombuffer(f.read(8), dtype="<u8")[0]) + 16, 1)

        def array(width):
            count = int(np.frombuffer(f.read(8), dtype="<u8")[0])
            f.seek((64 - f.tell() % 64) % 64 + count * width, 1)
            return count

        ref = array(1)
        keys = array(2 if key_bits == 16 else 8)
        pos = array(4)
        dirn = array(8)
    assert keys == pos
    return ref, pos, (2 if key_bits == 16 else 8) + 4, dirn


class Regions:
    """A BED's regions on GRCh38 (Ensembl names, global coordinates), tested by read span."""

    def __init__(self, ref, path):
        iv = []
        for c, (S, E) in read_bed(path).items():
            k = ref.index.get(ensembl(c))
            if k is not None:
                iv += [(ref.offsets[k] + s, ref.offsets[k] + e) for s, e in zip(S.tolist(), E.tolist())]
        self.S, self.E = merged(iv)
        self.ref = ref

    def hit(self, contig, left):
        ok = contig >= 0
        qs = np.where(ok, self.ref.offsets[np.maximum(contig, 0)] + left.astype(np.int64), -1)
        i = np.searchsorted(self.E, qs, side="right")
        return ok & (i < len(self.S)) & (self.S[np.minimum(i, len(self.S) - 1)] < qs + SPAN)


def top_weights(mq, sel, k):
    """Each selected mate's weight in the run's k most confident: 1 above the boundary MAPQ, pro rata at it."""
    w = np.zeros(mq.shape, dtype=np.float64)
    v = np.sort(mq[sel])[::-1]
    if k <= 0 or not len(v):
        return w
    b = v[min(k, len(v)) - 1]
    above = sel & (mq > b)
    at = sel & (mq == b)
    w[above] = 1.0
    if at.any():
        w[at] = (min(k, len(v)) - above.sum()) / at.sum()
    return w


def parser():
    """The command line, shared with the post hoc checks beside the results."""
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    for x in ("truth", "fai", "chain", "strat", "default", "t2t", "bwa_t2t"):
        p.add_argument(x)
    p.add_argument("--index", help="the full T2T-CHM13 CERTA index, for the memory estimate")
    p.add_argument("--time", action="append", help="NAME=FILE for default and t2t")
    p.add_argument("--label", default="test")
    p.add_argument("--tsv")
    return p


class Setup:
    """The two runs, each mate's class by BWA-MEM2's T2T placement, the estimates, the sets' shares, the costs."""

    SHOWN = {"default": "default build", "t2t": "`--t2t`", "R0": "R0, estimate", "R1": "R1, estimate",
             "R2": "R2, estimate"}

    def __init__(self, a):
        t = self.t = dict(np.load(a.truth))
        ref = self.ref = Ref(a.fai)
        d, x, w = (dict(np.load(f)) for f in (a.default, a.t2t, a.bwa_t2t))
        for name, r in (("default", d), ("t2t", x), ("bwa_t2t", w)):
            assert r["placed"].shape == t["cls"].shape, f"{name}: the mate count differs from the truth's"
        self.d, self.x, self.w = d, x, w
        self.same = [k for k in ("placed", "rc", "left", "strand") if not np.array_equal(d[k], x[k])]

        # Where BWA-MEM2 places each mate on T2T-CHM13, by the sets.
        reg = self.reg = {k: Regions(ref, os.path.join(a.strat, path)) for k, path in SETS if path}
        st = w["state"]
        lifted = st == 1
        in1 = lifted & reg["R1"].hit(np.where(lifted, w["rc"], -1), w["left"])
        in2 = lifted & reg["R2"].hit(np.where(lifted, w["rc"], -1), w["left"])
        cls = self.cls = np.full(st.shape, 3, dtype=np.int8)
        cls[st == 2] = 0
        cls[in1] = 1
        cls[in2 & ~in1] = 2
        cls[(st != 1) & (st != 2)] = 4
        self.member = {"R0": (cls == 0) | (cls == 4), "R1": (cls <= 1) | (cls == 4), "R2": (cls <= 2) | (cls == 4)}
        self.runs = {"default": d, "t2t": x}
        for k, m in self.member.items():
            self.runs[k] = dict(d, mapq=np.where(m, x["mapq"], d["mapq"]))
        self.lab = t["cls"] == CLS_TRUTH
        self.par = self.lab & par_mask(t, ref)

        # Each set's share of T2T-CHM13, and the memory of an index masked to it.
        beds = {k: read_bed(os.path.join(a.strat, path)) for k, path in SETS if path}
        self.total, self.nolift, self.blocks, self.covered, self.into, self.contigs = r_share(a.chain, beds)
        self.share = {"R0": self.nolift / self.total}
        for k in ("R1", "R2"):
            self.share[k] = (self.nolift + self.into[k]) / self.total
        self.layout, self.full, self.mem = None, None, {}
        if a.index:
            rlen, n, per, dirn = self.layout = index_layout(a.index)
            self.full = (rlen + per * n + 4 * dirn) / GIB
            self.mem = {k: (rlen + per * n * v + 4 * dirn) / GIB for k, v in self.share.items()}
        self.tm = times(a.time)

    def cost(self, name):
        """A run's CPU and memory cells. An estimate's memory is --t2t's peak with the T2T index masked to the set,
        and its CPU is not measured."""
        if name in self.share:
            if self.mem and "t2t" in self.tm:
                return f"not measured | about {self.tm['t2t'][1] - (self.full - self.mem[name]):.1f} GiB"
            return "not measured | not measured"
        if name in self.tm:
            return f"{self.tm[name][0]:,.0f} s | {self.tm[name][1]:.2f} GiB"
        return "not measured | not measured"


def class_table(e, m, runs, ns, out):
    """Each run's misplaced mates in its N, by where BWA-MEM2 places them on T2T-CHM13, with the run's costs."""
    out("| N | run | " + " | ".join(CLASSES) + " | CPU | memory |\n|---|---|" + "---:|" * (len(CLASSES) + 2)
        + "\n")
    ok = {name: ok_of(e.runs[name], e.t) for name in runs}
    for s, k in zip(SHARES, ns):
        for name in runs:
            r = e.runs[name]
            wr = top_weights(r["mapq"].astype(np.int64), r["placed"] & m, k) * ~ok[name]
            out(f"| {100 * s:.2f} % | {e.SHOWN[name]} | "
                + " | ".join(f"{wr[e.cls == i].sum():,.0f}" for i in range(len(CLASSES))) + f" | {e.cost(name)} |\n")


def main():
    a = parser().parse_args()
    e = Setup(a)
    out = sys.stdout.write
    out(f"# {a.label}: a T2T-CHM13 index of GRCh38's hard regions alone, estimated\n\nProduced by "
        "`truth_t2t_regions.py` (bench/truth_t2t_regions.py); the plan is PLAN.txt beside this file.\n\n")
    out(f"- *Placements:* {'the same in both runs' if not e.same else 'differ in ' + ', '.join(e.same)}.\n")
    out(f"- *T2T-CHM13:* {e.total:,} bases in {e.contigs} contigs; the chain's blocks cover {e.covered:,} "
        f"({e.blocks:,} summed over blocks), so {e.nolift:,} ({100.0 * e.nolift / e.total:.2f} %) do not lift.\n")
    for k in ("R1", "R2"):
        out(f"- *{k}:* {e.into[k]:,} more bases lift into its regions; {100.0 * e.share[k]:.2f} % of T2T-CHM13 in "
            "all.\n")
    if e.mem:
        rlen, n, per, dirn = e.layout
        out(f"- *Memory:* the full T2T index holds {e.full:.2f} GiB ({rlen:,} reference bytes, {n:,} entries of "
            f"{per} bytes, a directory of {dirn:,}). Masked to each set, it would hold "
            + ", ".join(f"{k} {v:.2f} GiB" for k, v in e.mem.items()) + ".\n")
    out("- *BWA-MEM2's T2T placements of the labelled mates:* " +
        ", ".join(f"{c} {int((e.lab & (e.cls == i)).sum()):,}" for i, c in enumerate(CLASSES)) + ".\n\n")

    rows = []
    for title, m in (("without the PAR labels", e.lab & ~e.par), ("all labels", e.lab)):
        res = {name: score(r, e.t, m) for name, r in e.runs.items()}
        ns = res["default"]["ns"]
        out(f"**{title[0].upper() + title[1:]}** ({int(m.sum()):,} mates). Misplaced per million among each "
            "run's N most confident placed labelled mates; in brackets, the share of --t2t's gain (default "
            "minus --t2t) that the estimate keeps.\n\n")
        out("| run | T2T-CHM13 indexed | " + " | ".join(f"{100 * s:.2f} %" for s in SHARES) +
            " | CPU | memory |\n|---|---:|" + "---:|" * len(ns) + "---:|---:|\n")
        g = [u - v for u, v in zip(res["default"]["per_m"], res["t2t"]["per_m"])]
        for name, v in res.items():
            if name in e.share:
                cells = [f"{y:,.1f} ({100.0 * (u - y) / gg:.0f} %)" if gg else f"{y:,.1f}"
                         for y, u, gg in zip(v["per_m"], res["default"]["per_m"], g)]
                idx = f"{100.0 * e.share[name]:.1f} %"
            else:
                cells = [f"{y:,.1f}" for y in v["per_m"]]
                idx = "none" if name == "default" else "100 %"
            out(f"| {e.SHOWN[name]} | {idx} | " + " | ".join(cells) + f" | {e.cost(name)} |\n")
            rows.append([a.label, title, name, v["labelled"]] + [f"{y:.3f}" for y in v["per_m"]])
        out(f"\n*Where the gain lies ({title}):* misplaced mates in each run's N, by where BWA-MEM2 places them "
            "on T2T-CHM13.\n\n")
        class_table(e, m, ("default", "t2t"), ns, out)
        out("\n")
    out("CPU: user + system; memory: peak resident. The estimates are not runs: their memory is --t2t's peak "
        "with the T2T index masked to the set (its size from the index's layout), and their CPU is not "
        "measured.\n")
    if a.tsv:
        with open(a.tsv, "w", newline="") as f:
            c = csv.writer(f, delimiter="\t", lineterminator="\n")
            c.writerow(["test", "labels", "run", "labelled"] + [f"per_m_{s}" for s in SHARES])
            c.writerows(rows)


if __name__ == "__main__":
    main()
