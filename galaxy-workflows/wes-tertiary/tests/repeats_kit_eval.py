#!/usr/bin/env python3
"""The kit-background guard of wes_repeats (README section 7, "Repeat call guard"): its cut-off and its effect.

1. Cut-off: the per mille of reads above the size flagged (spanning, flanking and in-repeat reads; what
   --build-reference records per exome) of the simulated expansions that were flagged (tests/repeats_simulate.py
   output: --sim DIR with simulate.json and <background>.<i>.eh.json), tuning backgrounds HG003 and HG006 and the
   held-out NA12892 apart. NOISE_PERMILLE is the 10th percentile of the tuning ones, rounded.
2. Effect: for each cohort (--cohort NAME=JSON,JSON,...: ExpansionHunter JSONs of exomes of one kit, e.g. those
   wes_repeats --eh-json writes), each exome against a kit reference of the cohort's other exomes (leave-one-out),
   the repeats whose class changes, those still flagged and those that are kit background.

    repeats_kit_eval.py --sim sim2/ --cohort lab=L1.json,...,L12.json --cohort giab=HG001.json,...
"""
import argparse
import importlib.util
import json
import os
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
TOOL = os.path.join(HERE, "..", "tools", "wes_repeats", "wes_repeats.py")
spec = importlib.util.spec_from_file_location("wes_repeats", TOOL)
rep = importlib.util.module_from_spec(spec)
spec.loader.exec_module(rep)
TUNING = ("HG003", "HG006")


def simulated(sim_dir, loci):
    sim = json.load(open(os.path.join(sim_dir, "simulate.json")))
    n = len(sim) // 3
    out = {"tuning": [], "held out": []}
    for j, (b, vid, _gene, _pmin, _size, big, _g, _ci, _irr) in enumerate(sim):
        meta = loci.get(vid)
        if not meta or meta["status"] != "screened" or big is None or big <= rep.flag_of(meta):
            continue  # only expansions that were flagged: the signal a true expansion gives
        d = json.load(open(os.path.join(sim_dir, f"{b}.{j % n}.eh.json")))
        var = next(v["Variants"][vid] for v in d["LocusResults"].values() if vid in v.get("Variants", {}))
        out["tuning" if b in TUNING else "held out"].append(rep.above_permille(var, rep.flag_of(meta)))
    for k, x in out.items():
        x.sort()
        print(f"simulated expansions flagged, {k}: {len(x)}; per mille above the flag: 10th percentile "
              f"{x[len(x) // 10]:g}, median {x[len(x) // 2]:g}; below {rep.NOISE_PERMILLE}: "
              f"{sum(v < rep.NOISE_PERMILLE for v in x)}")


def cohort(name, files, loci):
    with tempfile.TemporaryDirectory() as d:
        for f in files:
            kit = os.path.join(d, "kit.tsv")
            subprocess.run([sys.executable, TOOL, "--build-reference", kit, "--reference", "-"]
                           + [g for g in files if g != f], check=True)
            k = rep.load_kit(kit)
            eh = json.load(open(f))
            before = {r["variant"]: r["class"] for r in rep.rows_from(eh, loci)}
            after = {r["variant"]: r["class"] for r in rep.rows_from(eh, loci, k)}
            changed = {v: f"{before[v]} -> {c}" for v, c in after.items() if before.get(v) != c}
            flagged = sorted(v for v, c in after.items() if c in ("pathogenic range", "possible expansion"))
            print(f"{name}\t{os.path.basename(f)}\tchanged: {changed or '-'}\tflagged: {', '.join(flagged) or '-'}")


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--loci", default=rep.LOCI)
    ap.add_argument("--sim")
    ap.add_argument("--cohort", action="append", default=[], metavar="NAME=JSON,JSON,...")
    a = ap.parse_args(argv)
    loci = rep.load_loci(a.loci)
    if a.sim:
        simulated(a.sim, loci)
    for c in a.cohort:
        name, files = c.split("=", 1)
        cohort(name, files.split(","), loci)


if __name__ == "__main__":
    main()
