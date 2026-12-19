"""Chromosome and arm dosage of wes_cnv on simulated aneuploidies in real exomes (ROADMAP item 35).

    aneuploidy_eval.py --out results.jsonl --reference ref.fa SAMPLE=REGIONS.bed:PANEL_DIR_OR_GLOB ... [--jobs 16]
    aneuploidy_eval.py --score results.jsonl --tuning L1,L2,... [--chrom-bound B --arm-bound B]

Simulation: the sample's per-target mean depths are turned into read counts (depth x length / 150) and changed by
binomial sampling (loss) or by adding Poisson reads (gain) on a whole chromosome or one arm, by the factor of a mosaic
fraction f: 1 + f/2 for a gain, 1 - f/2 for a loss. The events are fixed beforehand: chromosomes 8, 13, 18 and 21 and
arms 1q, 5p, 12p and 18q, each gained and lost, at f = 0.1, 0.2, 0.3, 0.5 and 1.0; and the unmodified exome. Each run
of wes_cnv writes one JSON line (sample, event, chromosome and arm dosage).

Scoring by the rule fixed beforehand: the chromosome bound and the arm bound are each the largest deviation from 1 of
any chromosome (arm) median in the unmodified tuning exomes, plus 0.01. Then per event kind and fraction: detected
(the median of the changed chromosome or arm beyond the bound, in the right direction) among the held-out exomes, the
error of the fraction estimated as 2 |ratio - 1|, and false calls (any chromosome or arm beyond its bound) in every
unmodified exome.
"""
import argparse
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

CHROMS = ["8", "13", "18", "21"]
ARMS = ["1q", "5p", "12p", "18q"]
FRACTIONS = [0.1, 0.2, 0.3, 0.5, 1.0]
READ_LENGTH = 150.0


def events():
    out = [("none", None, 0.0, 0)]
    for kind, places in (("chrom", CHROMS), ("arm", ARMS)):
        for p in places:
            for sign in (+1, -1):
                for f in FRACTIONS:
                    out.append((kind, p, f, sign))
    return out


def in_place(kind, place, c, s, e):
    if kind == "chrom":
        return c == place
    chrom, arm = place[:-1], place[-1]
    if c != chrom:
        return False
    cs, ce = wes_cnv.CENTROMERES[chrom]
    return e <= cs if arm == "p" else s >= ce


def poisson(rng, lam):
    if lam <= 0:
        return 0
    if lam > 50:  # normal approximation
        return max(0, int(round(rng.gauss(lam, lam ** 0.5))))
    x, p, L = 0, 1.0, pow(2.718281828459045, -lam)
    while True:
        p *= rng.random()
        if p <= L:
            return x
        x += 1


def binomial(rng, n, q):
    if n > 50:
        m = n * q
        return min(n, max(0, int(round(rng.gauss(m, (m * (1 - q)) ** 0.5)))))
    return sum(rng.random() < q for _ in range(n))


def simulate(src, dst, ev, seed):
    kind, place, f, sign = ev
    rng = random.Random(seed)
    factor = 1 + sign * f / 2
    with wes_cnv.opener(src) as fi, open(dst, "w") as fo:
        for line in fi:
            t = line.rstrip("\n").split("\t")
            if kind != "none" and len(t) >= 4 and not line.startswith(("#", "track")):
                c, s, e = wes_cnv.norm_chrom(t[0]), int(t[1]), int(t[2])
                if in_place(kind, place, c, s, e) and e > s:
                    n = int(round(float(t[-1]) * (e - s) / READ_LENGTH))
                    n2 = binomial(rng, n, factor) if factor < 1 else n + poisson(rng, n * (factor - 1))
                    t[-1] = f"{n2 * READ_LENGTH / (e - s):.2f}"
            fo.write("\t".join(t) + "\n")


def run_one(args):
    sample, regions, panel, reference, ev, seed = args
    with tempfile.TemporaryDirectory() as d:
        sim = os.path.join(d, f"{sample}.regions.bed")
        simulate(regions, sim, ev, seed)
        summ = os.path.join(d, "s.json")
        t0 = time.time()
        argv = ["--sample", sim, "--sample-name", sample, "--panel"] + panel + \
               ["--calls", os.path.join(d, "c.tsv"), "--summary", summ]
        if reference:
            argv += ["--reference", reference]
        old = sys.stdout
        sys.stdout = open(os.devnull, "w")
        try:
            wes_cnv.main(argv)
        finally:
            sys.stdout.close()
            sys.stdout = old
        s = json.load(open(summ))
    return {"sample": sample, "kind": ev[0], "place": ev[1], "fraction": ev[2], "sign": ev[3],
            "chrom": s.get("chromosome_dosage", {}), "arm": s.get("arm_dosage", {}), "seconds": round(time.time() - t0, 1)}


def run(a):
    done = set()
    if os.path.exists(a.out):
        for line in open(a.out):
            r = json.loads(line)
            done.add((r["sample"], r["kind"], r["place"], r["fraction"], r["sign"]))
    tasks = []
    for item in a.samples:
        sample, rest = item.split("=", 1)
        regions, pspec = rest.split(":", 1)
        panel = sorted(glob.glob(os.path.join(pspec, "*.regions.bed")) if os.path.isdir(pspec) else glob.glob(pspec))
        panel = [p for p in panel if os.path.realpath(p) != os.path.realpath(regions)]
        for i, ev in enumerate(events()):
            if (sample,) + ev not in done:
                tasks.append((sample, regions, panel, a.reference, ev, zlib.crc32(f"{sample}:{i}".encode())))
    with multiprocessing.Pool(a.jobs) as pool, open(a.out, "a") as out:
        for r in pool.imap_unordered(run_one, tasks):
            out.write(json.dumps(r) + "\n")
            out.flush()


AUTOSOMES = [str(i) for i in range(1, 23)]


def autosomal(d):
    """the autosomes' (or their arms') medians: calls are made on the autosomes only"""
    return {k: v for k, v in d.items() if k in AUTOSOMES or k[:-1] in AUTOSOMES}


def spread(d):
    v = list(autosomal(d).values())
    if len(v) < 3:
        return 0.0
    m = statistics.median(v)
    return 1.4826 * statistics.median([abs(x - m) for x in v])


def score(a):
    rows = [json.loads(x) for x in open(a.score)]
    for r in rows:
        r["chrom"], r["arm"] = autosomal(r["chrom"]), autosomal(r["arm"])
    tuning = set(a.tuning.split(","))
    none = [r for r in rows if r["kind"] == "none"]
    dev = lambda d: max((abs(v - 1) for v in d.values()), default=0.0)  # noqa: E731
    cb = a.chrom_bound if a.chrom_bound is not None else round(max(dev(r["chrom"]) for r in none
                                                                   if r["sample"] in tuning) + 0.01, 4)
    ab = a.arm_bound if a.arm_bound is not None else round(max(dev(r["arm"]) for r in none
                                                               if r["sample"] in tuning) + 0.01, 4)
    print(f"chromosome bound {cb}, arm bound {ab}"
          + (" (given)" if a.chrom_bound is not None or a.arm_bound is not None else " (from the unmodified tuning exomes)"))
    k = a.spread_k
    eff = lambda r: (max(cb, k * spread(r["chrom"])), max(ab, k * spread(r["arm"])))  # noqa: E731
    if k:
        print(f"bounds raised to {k} x the exome's own spread (MAD) of its chromosome and arm medians where larger")
    print("\nunmodified exomes: largest deviation of a chromosome / an arm, spread (MAD) of chromosomes / arms, bounds used, "
          "false calls")
    for r in sorted(none, key=lambda r: r["sample"]):
        c_b, a_b = eff(r)
        fc = [c for c, v in r["chrom"].items() if abs(v - 1) >= c_b] + [x for x, v in r["arm"].items() if abs(v - 1) >= a_b]
        print(f"  {r['sample']}{' (tuning)' if r['sample'] in tuning else ''}\t{dev(r['chrom']):.4f}\t{dev(r['arm']):.4f}"
              f"\t{spread(r['chrom']):.4f}\t{spread(r['arm']):.4f}\t{c_b:.4f}\t{a_b:.4f}\t{','.join(fc) or '-'}")
    print("\nheld-out exomes: detected / simulated, fraction estimated 2|r-1| (median, and its absolute error)")
    print("kind\tchange\tf\tdetected\testimate\terror")
    held = [r for r in rows if r["kind"] != "none" and r["sample"] not in tuning]
    for kind in ("chrom", "arm"):
        for sign in (+1, -1):
            for f in FRACTIONS:
                sel = [r for r in held if r["kind"] == kind and r["sign"] == sign and r["fraction"] == f]
                if not sel:
                    continue
                det, est = 0, []
                for r in sel:
                    v = (r["chrom"] if kind == "chrom" else r["arm"]).get(r["place"])
                    if v is None:
                        continue
                    bound = eff(r)[0 if kind == "chrom" else 1]
                    det += (v - 1) * sign >= bound
                    est.append(min(1.0, 2 * abs(v - 1)))
                err = [abs(e - f) for e in est]
                print(f"{kind}\t{'gain' if sign > 0 else 'loss'}\t{f}\t{det}/{len(sel)}\t"
                      f"{statistics.median(est):.3f}\t{statistics.median(err):.3f}")
    secs = [r["seconds"] for r in rows]
    print(f"\nwes_cnv runs: {len(rows)}, median {statistics.median(secs)} s each")


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("samples", nargs="*")
    ap.add_argument("--out")
    ap.add_argument("--reference")
    ap.add_argument("--jobs", type=int, default=8)
    ap.add_argument("--score")
    ap.add_argument("--tuning", default="")
    ap.add_argument("--chrom-bound", type=float)
    ap.add_argument("--arm-bound", type=float)
    ap.add_argument("--spread-k", type=float, default=0.0, help="raise each bound to K x the exome's spread of medians")
    a = ap.parse_args(argv)
    score(a) if a.score else run(a)


if __name__ == "__main__":
    main()
