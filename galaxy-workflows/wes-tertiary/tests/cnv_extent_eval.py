"""How far a CNV can reach (ROADMAP item 37): the largest extent of wes_cnv's calls against simulated deletions and
duplications with known breakpoints in real exomes, and against GIAB HG002 truth deletions.

    cnv_extent_eval.py simulate --out results.jsonl --reference ref.fa SAMPLE=REGIONS.bed:PANEL_DIR_OR_GLOB ...
                       [--runs 5 --events 20 --jobs 16]
    cnv_extent_eval.py truth --sample HG002=REGIONS.bed:PANEL --truth-vcf v5.0q.vcf.gz --truth-bed bench.bed
                       --reference ref.fa
    cnv_extent_eval.py score results.jsonl --tuning L1,L2,...

Simulation (fixed beforehand): per run, --events events placed on autosomal targets at least 60 targets apart, each
covering 3-30 targets (uniform), half heterozygous losses and half single-copy gains. The left breakpoint is uniform
between the end of the target before the event and the end of its first target (in the gap or inside the first target);
the right one likewise between the start of its last target and the start of the target after it. Each target's read
count (mean depth x length / 150) is changed by the share of the target the event covers: binomial sampling with
1 - share/2 (loss) or added Poisson reads with mean share/2 of the count (gain).

Scored: an event is found when a call of its type overlaps it (calls that overlap the same event are joined); it is
contained when both breakpoints lie inside the joined calls' largest extent (outer_start <= left, right <= outer_end;
NA: open). The rule (ROADMAP item 37): adopted if contained for at least 95 % of the found held-out events.
"""
import argparse
import bisect
import glob
import json
import multiprocessing
import os
import random
import statistics
import sys
import tempfile
import time
import zlib

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "tools", "wes_cnv"))
import wes_cnv  # noqa: E402
from aneuploidy_eval import binomial, poisson, READ_LENGTH  # noqa: E402

AUTOSOMES = [str(i) for i in range(1, 23)]


def read_rows(path):
    rows = []
    with wes_cnv.opener(path) as f:
        for line in f:
            if line.startswith(("#", "track")):
                continue
            t = line.rstrip("\n").split("\t")
            if len(t) >= 4:
                rows.append(t)
    return rows


def place_events(rows, n_events, rng):
    """[(chrom, left, right, type)] with breakpoints drawn as in the module docstring; rows are the BED rows."""
    auto = [i for i, t in enumerate(rows) if wes_cnv.norm_chrom(t[0]) in AUTOSOMES]
    taken, out = [], []
    tries = 0
    while len(out) < n_events and tries < 10000:
        tries += 1
        n = rng.randint(3, 30)
        k = rng.randrange(1, len(auto) - n - 1)
        i0, i1 = auto[k], auto[k + n - 1]
        prev, nxt = auto[k - 1], auto[k + n]
        c = wes_cnv.norm_chrom(rows[i0][0])
        if any(wes_cnv.norm_chrom(rows[j][0]) != c for j in (prev, i1, nxt)) or i1 - i0 != n - 1:
            continue
        if any(abs(k - q) < 60 for q in taken):
            continue
        left = rng.randrange(int(rows[prev][2]), int(rows[i0][2]))
        right = rng.randrange(int(rows[i1][1]) + 1, int(rows[nxt][1]) + 1)
        taken.append(k)
        out.append((c, left, right, "DEL" if len(out) % 2 == 0 else "DUP", n))
    return out


def simulate(src, dst, evs, seed):
    rng = random.Random(seed)
    by = {}
    for c, l, r, ty, _n in evs:
        by.setdefault(c, []).append((l, r, ty))
    for v in by.values():
        v.sort()
    with open(dst, "w") as fo:
        for t in read_rows(src):
            c, s, e = wes_cnv.norm_chrom(t[0]), int(t[1]), int(t[2])
            for l, r, ty in by.get(c, ()):
                if l < e and r > s and e > s:
                    share = (min(e, r) - max(s, l)) / (e - s)
                    n = int(round(float(t[-1]) * (e - s) / READ_LENGTH))
                    n2 = binomial(rng, n, 1 - share / 2) if ty == "DEL" else n + poisson(rng, n * share / 2)
                    t[-1] = f"{n2 * READ_LENGTH / (e - s):.2f}"
            fo.write("\t".join(t) + "\n")


def read_calls(path):
    calls, cols = [], None
    for line in open(path):
        if line.startswith("##"):
            continue
        t = line.rstrip("\n").split("\t")
        if line.startswith("#"):
            cols = [x.lstrip("#") for x in t]
            continue
        calls.append(dict(zip(cols, t)))
    return calls


def call_wes_cnv(sample_bed, name, panel, reference, d):
    argv = ["--sample", sample_bed, "--sample-name", name, "--panel"] + panel + \
           ["--calls", os.path.join(d, "c.tsv"), "--summary", os.path.join(d, "s.json"), "--extent"]
    if reference:
        argv += ["--reference", reference]
    old = sys.stdout
    sys.stdout = open(os.devnull, "w")
    try:
        wes_cnv.main(argv)
    finally:
        sys.stdout.close()
        sys.stdout = old
    return read_calls(os.path.join(d, "c.tsv"))


def match(evs, calls):
    """Per event: found, contained, left and right uncertainty (bp), genes only in the largest extent."""
    out = []
    for c, l, r, ty, n in evs:
        hit = [x for x in calls if x["chrom"] == c and x["type"] == ty and int(x["start"]) < r and int(x["end"]) > l]
        rec = {"chrom": c, "left": l, "right": r, "type": ty, "targets": n, "found": bool(hit)}
        if hit:
            os_ = [x["outer_start"] for x in hit]
            oe_ = [x["outer_end"] for x in hit]
            lo = None if "NA" in os_ else min(int(v) for v in os_)
            hi = None if "NA" in oe_ else max(int(v) for v in oe_)
            s, e = min(int(x["start"]) for x in hit), max(int(x["end"]) for x in hit)
            rec.update(start=s, end=e, outer_start=lo, outer_end=hi,
                       contained=(lo is None or lo <= l) and (hi is None or r <= hi),
                       left_width=None if lo is None else s - lo, right_width=None if hi is None else hi - e,
                       outer_genes=sorted({g for x in hit for g in x.get("outer_genes", "").split(",") if g}),
                       high=any(x["confidence"] == "high" for x in hit), calls=len(hit))
        out.append(rec)
    return out


def run_one(args):
    sample, regions, panel, reference, run, n_events, seed = args
    rng = random.Random(seed)
    evs = place_events(read_rows(regions), n_events, rng)
    with tempfile.TemporaryDirectory() as d:
        sim = os.path.join(d, f"{sample}.regions.bed")
        simulate(regions, sim, evs, seed + 1)
        t0 = time.time()
        calls = call_wes_cnv(sim, sample, panel, reference, d)
        secs = time.time() - t0
    return {"sample": sample, "run": run, "seconds": round(secs, 1), "events": match(evs, calls)}


def panel_of(pspec, regions):
    panel = sorted(glob.glob(os.path.join(pspec, "*.regions.bed")) if os.path.isdir(pspec) else glob.glob(pspec))
    return [p for p in panel if os.path.realpath(p) != os.path.realpath(regions)]


def cmd_simulate(a):
    done = set()
    if os.path.exists(a.out):
        done = {(r["sample"], r["run"]) for r in map(json.loads, open(a.out))}
    tasks = []
    for item in a.samples:
        sample, rest = item.split("=", 1)
        regions, pspec = rest.split(":", 1)
        for run in range(a.runs):
            if (sample, run) not in done:
                tasks.append((sample, regions, panel_of(pspec, regions), a.reference, run, a.events,
                              zlib.crc32(f"{sample}:{run}".encode())))
    with multiprocessing.Pool(a.jobs) as pool, open(a.out, "a") as out:
        for r in pool.imap_unordered(run_one, tasks):
            out.write(json.dumps(r) + "\n")
            out.flush()


def cmd_truth(a):
    import cnv_small_eval as E
    sample, rest = a.sample.split("=", 1)
    regions, pspec = rest.split(":", 1)
    bench = E.intervals(a.truth_bed)
    rows = read_rows(regions)
    by = {}
    for t in rows:
        by.setdefault(wes_cnv.norm_chrom(t[0]), []).append((int(t[1]), int(t[2])))
    evs = []
    for c, s, e, _gt in E.read_truth_vcf(a.truth_vcf):
        if E.overlap_frac(bench, c, s, e) < 0.99:
            continue
        iv = by.get(c, [])
        i = bisect.bisect_left(iv, (s, 0))
        n = sum(1 for ts, te in iv[max(0, i - 1):i + 400] if min(e, te) - max(s, ts) >= 0.5 * (te - ts))
        if n >= 3:
            evs.append((c, s, e, "DEL", n))
    with tempfile.TemporaryDirectory() as d:
        calls = call_wes_cnv(regions, sample, panel_of(pspec, regions), a.reference, d)
    for r in match(evs, calls):
        print(json.dumps(r))


def pct(x, n):
    return f"{x}/{n} = {100 * x / n:.1f} %" if n else "0/0"


def cmd_score(a):
    rows = [json.loads(x) for x in open(a.results)]
    tuning = set(a.tuning.split(","))
    for label, keep in (("tuning", lambda s: s in tuning), ("held out", lambda s: s not in tuning)):
        evs = [e for r in rows if keep(r["sample"]) for e in r["events"]]
        found = [e for e in evs if e["found"]]
        print(f"\n{label}: {len(evs)} events in {len({r['sample'] for r in rows if keep(r['sample'])})} exomes")
        for ty in ("DEL", "DUP", None):
            f = [e for e in found if ty in (None, e["type"])]
            n_all = sum(1 for e in evs if ty in (None, e["type"]))
            tag = ty or "all"
            cont = sum(e["contained"] for e in f)
            lw = [e["left_width"] for e in f if e["left_width"] is not None]
            rw = [e["right_width"] for e in f if e["right_width"] is not None]
            print(f"  {tag}: found {pct(len(f), n_all)}; both breakpoints inside the largest extent {pct(cont, len(f))}; "
                  f"median uncertainty left {statistics.median(lw) if lw else 0:.0f} bp, right "
                  f"{statistics.median(rw) if rw else 0:.0f} bp; genes only in the largest extent "
                  f"{pct(sum(bool(e['outer_genes']) for e in f), len(f))}")
            hi = [e for e in f if e.get("high")]
            print(f"     high-confidence calls: contained {pct(sum(e['contained'] for e in hi), len(hi))}")
        bad = [e for e in found if not e["contained"]]
        if bad and "start" in bad[0]:
            # how far outside the largest extent the breakpoints lie, and whether the call reaches them at all
            out = [max((e["outer_start"] - e["left"]) if e["outer_start"] is not None else 0,
                       (e["right"] - e["outer_end"]) if e["outer_end"] is not None else 0) for e in bad]
            print(f"  not contained: {len(bad)}; breakpoint beyond the largest extent by median {statistics.median(out):.0f}"
                  f" bp (90th percentile {sorted(out)[int(0.9 * len(out))]:.0f} bp)")
            for k in (1000, 5000, 20000):
                print(f"    within {k} bp of it: {pct(sum(x <= k for x in out), len(out))}")
        for e in bad[:a.show]:
            print("   not contained:", json.dumps(e))
    secs = [r["seconds"] for r in rows]
    print(f"\nwes_cnv runs: {len(rows)}, median {statistics.median(secs):.1f} s")


def main():
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    s = sub.add_parser("simulate")
    s.add_argument("--out", required=True)
    s.add_argument("--reference")
    s.add_argument("--runs", type=int, default=5)
    s.add_argument("--events", type=int, default=20)
    s.add_argument("--jobs", type=int, default=16)
    s.add_argument("samples", nargs="+")
    t = sub.add_parser("truth")
    t.add_argument("--sample", required=True)
    t.add_argument("--truth-vcf", required=True)
    t.add_argument("--truth-bed", required=True)
    t.add_argument("--reference")
    c = sub.add_parser("score")
    c.add_argument("results")
    c.add_argument("--tuning", required=True)
    c.add_argument("--show", type=int, default=10)
    a = ap.parse_args()
    {"simulate": cmd_simulate, "truth": cmd_truth, "score": cmd_score}[a.cmd](a)


if __name__ == "__main__":
    main()
