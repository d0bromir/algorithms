#!/usr/bin/env python3
"""Tests of the CYP2D6 copy-number tool (tools/wes_cyp2d6) and its evaluation's truth parser, without samtools."""
import importlib.util
import os

HERE = os.path.dirname(os.path.abspath(__file__))


def load(name, *path):
    spec = importlib.util.spec_from_file_location(name, os.path.join(HERE, "..", *path))
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


cyp = load("wes_cyp2d6", "tools", "wes_cyp2d6", "wes_cyp2d6.py")
ev = load("cyp2d6_eval", "tests", "cyp2d6_eval.py")


def test_truth_from_cyrius_genotypes():
    assert ev.truth("*1/*1") == (2, 0, False)
    assert ev.truth("*4/*5") == (1, 0, True)
    assert ev.truth("*5/*5") == (0, 0, True)
    assert ev.truth("*1/*2x2") == (3, 0, False)
    assert ev.truth("*3/*68+*4") == (2, 0, False), "*68 has only the CYP2D6 5' end"
    assert ev.truth("*1/*36+*10") == (3, 1, False), "*36 is a CYP2D6 copy with a CYP2D7 3' end"
    assert ev.truth("*13/*2") == (1, 0, False)


def rows(odds_by_ann, reads=40):
    out, pos = [], 1000
    for ann, o in odds_by_ann:
        n6 = round(reads * o / (1 + o))
        out.append({"pos_cyp2d6": pos, "pos_cyp2d7": pos + 13000, "annotation": ann, "cyp2d6_reads": n6,
                    "cyp2d7_reads": reads - n6})
        pos += 10
    return out


def test_estimate_calibrated():
    sites = [("exon1", 1.0)] * 4 + [("exon3", 1.0)] * 8
    kit = {"site": {r["pos_cyp2d6"]: cyp.odds(r) for r in rows(sites)},
           "exon": {f"exon{i}": 1.0 for i in range(1, 10)}}
    ratios = {f"exon{i}": 1.0 for i in range(1, 10)}
    r = cyp.estimate(rows(sites), ratios, 50.0, kit)
    assert r["calibrated"] and r["copies"] == 2 and r["hybrid_68"] == 0
    dele = [("exon1", 0.5)] * 4 + [("exon3", 0.5)] * 8  # one CYP2D6 copy against two CYP2D7
    r = cyp.estimate(rows(dele), {e: 0.75 for e in ratios}, 50.0, kit)
    assert r["copies"] == 1 and "deletion" in r["call"], r
    dup = [("exon1", 1.5)] * 4 + [("exon3", 1.5)] * 8
    r = cyp.estimate(rows(dup), {e: 1.25 for e in ratios}, 50.0, kit)
    assert r["copies"] == 3 and "duplication" in r["call"], r
    h68 = [("exon1", 1.5)] * 4 + [("exon3", 2 / 3)] * 8  # *3/*68+*4: CYP2D6 5' x3, body 2 vs 3 CYP2D7-like
    r = cyp.estimate(rows(h68), {e: 1.25 for e in ratios}, 50.0, kit)
    assert r["hybrid_68"] == 1 and r["copies"] == 2, r


def test_uncalibrated_and_too_few_sites():
    r = cyp.estimate(rows([("exon3", 1.0)] * 8), {}, 50.0, None)
    assert not r["calibrated"] and "uncalibrated" in r["call"]
    r = cyp.estimate(rows([("exon3", 1.0)] * 2, reads=5), {}, 50.0, None)
    assert r["copies"] is None and r["call"] == "not determined"
