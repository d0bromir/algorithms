"""wes_traits: the rules, the cut-offs and the age part (no reads needed)."""
import importlib.util
import os

import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("wes_traits", os.path.join(HERE, "..", "tools", "wes_traits", "wes_traits.py"))
t = importlib.util.module_from_spec(spec)
spec.loader.exec_module(t)


def trait(name, **g):
    """result of one trait; sites not given are homozygous reference"""
    full = {rs: g.get(rs, 0) for rs in t.SITES}
    return next(r for r in t.rules(full) if r[0].startswith(name))


@pytest.mark.parametrize("name,g,res", [
    ("Eye", {"rs12913832": 2}, "blue"), ("Eye", {"rs12913832": 1}, "between"), ("Eye", {}, "brown"),
    ("Red", {"rs1805007": 2}, "red hair possible"), ("Red", {"rs1805007": 1, "rs1805008": 1}, "red hair possible"),
    ("Red", {"rs1805009": 1}, "red hair unlikely; carrier"), ("Red", {}, "red hair very unlikely"),
    ("Skin", {"rs1426654": 0, "rs16891982": 2}, "light"), ("Skin", {"rs1426654": 2}, "not predicted"),
    ("Hair", {"rs3827760": 1}, "thick"), ("Earwax", {"rs17822931": 2}, "dry"), ("Earwax", {"rs17822931": 1}, "wet"),
    ("Lactose", {"rs4988235": 1}, "can digest"), ("Lactose", {"rs145946881": 1}, "can digest"), ("Lactose", {}, "milk sugar probably poorly"),
    ("Alcohol", {"rs671": 1, "rs1229984": 2}, "flushing"), ("Alcohol", {"rs1229984": 2}, "no ALDH2 flushing"),
    ("Alcohol", {"rs1229984": 1}, "no ALDH2 flushing; faster"), ("Bitter", {"rs713598": 0}, "tastes it weakly"),
    ("Smell of violets", {"rs6591536": 2}, "barely"), ("Smell of violets", {"rs6591536": 1}, "smells it well"),
    ("Smell of androstenone", {"rs61729907": 1, "rs5020278": 1}, "in between"), ("Muscle", {"rs1815739": 2}, "absent"),
    ("Secretor", {"rs601338": 2}, "non-secretor"), ("Secretor", {"rs601338": 1}, "secretor"),
    ("Secretor", {"rs1047781": 2}, "weak or non-secretor"), ("CCR5", {"rs333": 2}, "no working"), ("CCR5", {"rs333": 1}, "one working")])
def test_rules(name, g, res):
    assert trait(name, **g)[1].startswith(res)


def test_unread_sites_never_give_a_result():
    for r in t.rules({rs: None for rs in t.SITES}):
        assert r[1] == "not readable" and not r[3], r
    assert trait("Alcohol", rs671=None, rs1229984=0)[1] == "not readable"
    assert trait("Eye", rs12913832=None)[1] == "not readable"
    assert trait("Lactose", rs4988235=None)[1] == "not readable"
    assert trait("Lactose", rs4988235=None, rs41380347=1)[1].startswith("can digest")
    assert "some sites not read" in trait("Red", rs1805007=None)[1]
    assert trait("Secretor", rs1047781=None)[1] == "not readable"


def test_genotype_cutoffs():
    g = t.genotypes({"a": (5, 4), "b": (20, 0), "c": (12, 10), "d": (1, 30), "e": (19, 2)})
    assert g == {"a": None, "b": 0, "c": 1, "d": 2, "e": 0}


def test_age():
    a = t.age()
    assert a["age_in_years"] is None and not a["findings"] and not a["assessed"]
    a = t.age({"y_ratio": 0.98, "sex_complement": "XY"}, [])
    assert a["y_loss"] is False and not a["findings"] and len(a["assessed"]) == 2
    a = t.age({"y_ratio": 0.6, "sex_complement": "XY"})
    assert a["y_loss"] and "about 40 %" in a["findings"][0] and a["assessed"] == ["chromosome Y"]
    a = t.age({"y_ratio": 0.0, "sex_complement": "XX"}, [])
    assert a["y_loss"] == "not applicable" and not a["findings"]
    call = dict(chrom="2", pos="1", ref="C", alt="T", vaf="0.09", flags="", gene="DNMT3A")
    a = t.age(None, [call, dict(call, gene="TTN"), dict(call, gene="TET2", flags="clustered")])
    assert len(a["findings"]) == 1 and "DNMT3A" in a["findings"][0] and "18 %" in a["findings"][0]
    assert "age_in_years" in a and a["age_in_years"] is None
