#!/usr/bin/env python3
"""Tests of plant_variants.py on made-up reads."""
import os
import sys

import pytest

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import plant_variants as pv  # noqa: E402

SNV, DEL = pv.parse("7:103:G:A:0/1"), pv.parse("7:103:GTA:G:1/1")
PAIRS = {99 + i: i for i in range(1, 9)}  # positions 100.. (0-based) at read index 1..


def test_snv():
    assert pv.edit("nACGTACGT", "012345678", PAIRS, SNV) == ("nACATACGT", "012345678")
    assert pv.edit("nACTTACGT", "012345678", PAIRS, SNV) is None, "the read already differs"
    assert pv.edit("nACGTACGT", "012345678", {}, SNV) is None


def test_deletion():
    assert pv.edit("nACGTACGT", "012345678", PAIRS, DEL) == ("nACGCGT", "0123678")
    assert pv.edit("nACGTA", "012345", {k: v for k, v in PAIRS.items() if v < 6}, DEL) is None, "ends at the deletion"


def test_original_strand():
    assert pv.original("AACG", "1234", True) == ("CGTT", "4321")
    assert pv.original("AACG", "1234", False) == ("AACG", "1234")


def test_half_of_the_templates():
    n = sum(pv.carries(f"read{i}", SNV) for i in range(10000))
    assert 4800 < n < 5200
    assert all(pv.carries(f"read{i}", DEL) for i in range(100)), "homozygous: every template"


def test_parse():
    for bad in ("7:1:A:AT:0/1", "7:1:A:G:0/2", "7:1:TA:G:0/1"):
        with pytest.raises(SystemExit):
            pv.parse(bad)
