#!/usr/bin/env python3
"""Tests of the exome CNV caller (tools/wes_cnv) on simulated per-target depths.

    python -m pytest tests/test_cnv.py

Needs numpy. Depth per target = Poisson(reads) with a capture efficiency per target shared by all samples (the
dominant source of depth variation in exomes) and 150 bp targets.
"""
import importlib.util
import json
import os
import tempfile

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("wes_cnv", os.path.join(HERE, "..", "tools", "wes_cnv", "wes_cnv.py"))
cnv = importlib.util.module_from_spec(spec)
spec.loader.exec_module(cnv)

CHROMS = [str(i) for i in range(1, 23)] + ["X", "Y"]
PER_CHROM = 400


def targets():
    out = []
    for c in CHROMS:
        n = PER_CHROM if c != "Y" else 60
        for i in range(n):
            s = 3_000_000 + i * 5000  # outside the PARs
            out.append((c, s, s + 150))
    return out


T = targets()
EFF = np.random.default_rng(1).lognormal(0, 0.35, len(T))


def write_sample(path, sex, events=(), seed=0, depth=80.0):
    """events: [(chrom, first_target_index_in_chrom, n_targets, copy_factor)] relative to two copies."""
    rng = np.random.default_rng(seed)
    with open(path, "w") as f:
        idx_in_chrom = {}
        for t, (c, s, e) in enumerate(T):
            i = idx_in_chrom[c] = idx_in_chrom.get(c, -1) + 1
            copies = 2.0
            if c == "X" and sex == "male":
                copies = 1.0
            if c == "Y":
                copies = 1.0 if sex == "male" else 0.0
            for ec, first, n, factor in events:
                if ec == c and first <= i < first + n:
                    copies *= factor
            lam = depth * EFF[t] * copies / 2 * 150 / 150
            f.write(f"{c}\t{s}\t{e}\t{rng.poisson(lam):.2f}\n")


def run(sample_events, sex="female", n_panel=6, extra=()):
    d = tempfile.mkdtemp()
    panel = []
    for k in range(n_panel):
        p = os.path.join(d, f"P{k}.bed")
        write_sample(p, "male" if k % 2 else "female", seed=100 + k)
        panel.append(p)
    s = os.path.join(d, "S.bed")
    write_sample(s, sex, sample_events, seed=7)
    calls, summ = os.path.join(d, "calls.tsv"), os.path.join(d, "summary.json")
    cnv.main(["--sample", s, "--sample-name", "S", "--panel", *panel, "--calls", calls, "--summary", summ,
              "--min-depth", "10", *extra])
    rows = []
    for line in open(calls):
        if line.startswith("#"):
            continue
        t = line.rstrip("\n").split("\t")
        rows.append({"chrom": t[1], "start": int(t[2]), "type": t[5], "cn": int(t[6]), "targets": int(t[8]),
                     "confidence": t[13], "missing_copy_fraction": float(t[15])})
    return rows, json.load(open(summ))


def test_deletions_and_duplication():
    ev = [("2", 100, 8, 0.5), ("5", 200, 10, 1.5), ("7", 50, 3, 0.0)]
    rows, summ = run(ev)
    found = {(r["chrom"], r["type"], r["cn"]) for r in rows}
    assert ("2", "DEL", 1) in found, rows
    assert ("5", "DUP", 3) in found, rows
    assert ("7", "DEL", 0) in found, rows
    other = [r for r in rows if r["chrom"] not in ("2", "5", "7")]
    assert len(other) <= 1, f"false calls on a clean simulation: {other}"
    assert summ["sex_complement"] == "XX" and summ["aneuploidy"] == []
    het = next(r for r in rows if r["chrom"] == "2")
    assert 6 <= het["targets"] <= 9 and het["confidence"] == "high"


def test_male_x_and_aneuploidy():
    rows, summ = run([("21", 0, PER_CHROM, 1.5), ("X", 30, 6, 0.0)], sex="male")
    assert summ["sex_complement"] == "XY", summ
    assert any(a.startswith("chromosome 21: gain of a whole copy") for a in summ["aneuploidy"]), summ
    x = [r for r in rows if r["chrom"] == "X"]
    assert x and x[0]["type"] == "DEL" and x[0]["cn"] == 0, "hemizygous loss on a male X"
    rows, summ = run([("X", 0, PER_CHROM, 2.0)], sex="male")
    assert summ["sex_complement"] == "XXY" and any("XXY" in a for a in summ["aneuploidy"])


def test_dosage_calls_arms_and_mosaic_fraction():
    chrom = {c: 1.0 for c in CHROMS[:22]}
    arms = {c + a: 1.0 for c in CHROMS[:22] for a in "pq"}
    assert cnv.dosage_calls(chrom, arms, 0.05, 0.06) == []
    chrom["21"], arms["21q"] = 1.48, 1.48            # trisomy 21: the chromosome, not its arm
    chrom["8"] = 1.10                                # mosaic trisomy 8 in about 20 % of cells
    chrom["5"], arms["5p"] = 0.97, 0.75              # 5p loss in about half of the cells, below the chromosome bound
    arms["12p"] = 1.45                               # a whole extra copy of 12p
    out = cnv.dosage_calls(chrom, arms, 0.05, 0.06)
    assert out[0].startswith("chromosome 8: partial gain (mosaic trisomy in about 20 % of cells"), out
    assert out[1].startswith("chromosome 21: gain of a whole copy"), out
    assert out[2].startswith("arm 5p of chromosome 5: loss in about 50 % of cells"), out
    assert out[3].startswith("arm 12p of chromosome 12: gain of one copy of the arm"), out
    assert len(out) == 4 and not any(x.startswith("arm 21q") for x in out)
    assert cnv.cells(0.04) == 10 and cnv.cells(-0.6) == 100
    noisy = {c: 1.0 + (0.03 if int(c) % 2 else -0.03) for c in CHROMS[:22]}
    assert abs(cnv.dosage_spread(noisy) - 1.4826 * 0.03) < 1e-9   # a noisy exome: bounds raised past its scatter
    assert cnv.dosage_spread(chrom) < 0.01                        # one trisomy hardly moves the spread


def test_small_panel_not_analysed():
    rows, summ = run([], n_panel=2)
    assert rows == [] and summ["status"].startswith("not analysed")


def test_fixed_width_gc_bins():
    gc = np.concatenate([np.full(5000, 0.45), np.full(200, 0.82)])
    ratio = np.concatenate([np.ones(5000), np.full(200, 0.7)])
    corr = cnv.fixed_width_correction(ratio, gc)
    assert abs(corr[-1] - 0.7) < 1e-6 and abs(corr[0] - 1.0) < 1e-6, "GC extremes keep their own bin"


def test_missing_copy_abstention():
    # a heterozygous deletion on chr2 targets 100-107 (positions 3,500,000-3,540,000)
    ev = [("2", 100, 8, 0.5)]
    rows, _ = run(ev)
    base = next(r for r in rows if r["chrom"] == "2")
    assert base["confidence"] == "high" and base["missing_copy_fraction"] == 0.0

    d = tempfile.mkdtemp()
    mc = os.path.join(d, "mc.bed")  # B8-style annotation: score 1000 = missing_fraction 1.0
    with open(mc, "w") as f:
        f.write("2\t3500000\t3540000\tmc_0\t1000\t.\n")
    rows, _ = run(ev, extra=("--missing-copy", mc))
    het = next(r for r in rows if r["chrom"] == "2")
    assert het["confidence"].startswith("low") and "missing-copy evidence" in het["confidence"], het
    assert het["missing_copy_fraction"] > 0.5, het

    # an annotation on another chromosome must not down-weight this call
    mc2 = os.path.join(d, "mc_other.bed")
    with open(mc2, "w") as f:
        f.write("5\t3500000\t3540000\tmc_1\t1000\t.\n")
    rows, _ = run(ev, extra=("--missing-copy", mc2))
    assert next(r for r in rows if r["chrom"] == "2")["confidence"] == "high"

    # a sub-threshold score does not down-weight (default threshold 0.5)
    mc3 = os.path.join(d, "mc_low.bed")
    with open(mc3, "w") as f:
        f.write("2\t3500000\t3540000\tmc_2\t200\t.\n")
    rows, _ = run(ev, extra=("--missing-copy", mc3))
    assert next(r for r in rows if r["chrom"] == "2")["confidence"] == "high"


def test_short_scan_opt_in():
    # a homozygous single-target deletion: the HMM's entry penalty leaves it normal; the opt-in short-event scan
    # (--short-bf, tested in 0.3.0 and not adopted as default) calls it, never as high confidence below --short-high
    ev = [("4", 120, 1, 0.0)]
    rows, _ = run(ev)
    assert not any(r["chrom"] == "4" for r in rows), rows
    rows, _ = run(ev, extra=("--short-bf", "3", "--short-high", "1000"))
    hit = [r for r in rows if r["chrom"] == "4" and r["type"] == "DEL"]
    assert hit and hit[0]["targets"] == 1 and hit[0]["cn"] == 0, rows
    assert hit[0]["confidence"].startswith("low") and "weak evidence" in hit[0]["confidence"], hit
    rows2, _ = run(ev, extra=("--ref-select", "best"))
    assert not any(r["chrom"] == "4" for r in rows2)


def test_extent_research_option():
    """--extent (item 37, tested, not adopted): each call's largest extent, to the nearest used targets outside it."""
    ev = [("2", 100, 8, 0.5)]
    d = tempfile.mkdtemp()
    panel = []
    for k in range(6):
        p = os.path.join(d, f"P{k}.bed")
        write_sample(p, "male" if k % 2 else "female", seed=100 + k)
        panel.append(p)
    s = os.path.join(d, "S.bed")
    write_sample(s, "female", ev, seed=7)
    for extra, want in (([], False), (["--extent"], True)):
        calls = os.path.join(d, "c.tsv")
        cnv.main(["--sample", s, "--sample-name", "S", "--panel", *panel, "--calls", calls, "--summary",
                  os.path.join(d, "s.json"), "--min-depth", "10", *extra])
        lines = [x.rstrip("\n").split("\t") for x in open(calls) if not x.startswith("##")]
        cols = [x.lstrip("#") for x in lines[0]]
        assert ("outer_start" in cols) == want, "the default output is unchanged"
        if want:
            c = next(dict(zip(cols, t)) for t in lines[1:] if t[1] == "2")
            assert int(c["outer_start"]) <= int(c["start"]) and int(c["outer_end"]) >= int(c["end"])
            assert int(c["start"]) - int(c["outer_start"]) <= 5000 * 3, "the previous used target is close"
