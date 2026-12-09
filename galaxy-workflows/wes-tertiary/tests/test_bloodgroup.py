#!/usr/bin/env python3
"""Tests of the blood group tool (tools/wes_bloodgroup) without reads: allele tables, inverted sites, the fit, the
RHD copies, phenotypes and the clinical notes."""
import importlib.util
import os

HERE = os.path.dirname(os.path.abspath(__file__))
TOOL = os.path.join(HERE, "..", "tools", "wes_bloodgroup")
spec = importlib.util.spec_from_file_location("wes_bloodgroup", os.path.join(TOOL, "wes_bloodgroup.py"))
bg = importlib.util.module_from_spec(spec)
spec.loader.exec_module(bg)
DATA = os.path.join(TOOL, "data")
VARIANTS = bg.load_variants(os.path.join(DATA, "variation_annotation.dat"))
ALLELES = bg.load_alleles(os.path.join(DATA, "genotype_to_phenotype_annotation.dat"))
INVERTED = bg.load_inverted(os.path.join(DATA, "variation_annotation.dat"))


def allele(system, name):
    return next(a for a in ALLELES[system] if a["name"] == name)


def geno(system, dos, inverted=()):
    """{variant: dosage 0/1/2} -> the {site: (depth, alt reads)} the pileup gives, every other site reference."""
    out = {}
    for v in {v for a in ALLELES[system] for v in a["variants"]}:
        site = VARIANTS.get((system, v))
        if site is None:
            continue
        g = dos.get(v, 0)
        if (system, v) in INVERTED:
            g = 2 - g
        out[site] = (30, {0: 0, 1: 15, 2: 30}[g])
    return out


def typed(system, dos, rhd=(1.0, 2)):
    rows = bg.type_systems({system: ALLELES[system]}, VARIANTS, geno(system, dos), rhd, INVERTED)
    return rows[0]


def test_tables():
    assert len(ALLELES) == 40 and sum(len(a) for a in ALLELES.values()) == 1378
    assert ("ABO", "261delG") in INVERTED, "GRCh38 carries the O allele's deletion"
    assert ("RHD", "1136C>T") in INVERTED, "GRCh38's RHD is the DAU0 allele at c.1136"
    assert ("P1PK", "109A>G") not in INVERTED, "a '!' mark alone does not invert a site"


def test_abo():
    o = allele("ABO", "ABO*O.01.01")["variants"]
    r = typed("ABO", {v: 2 for v in o})
    assert r["phenotype"] == "O" and r["differences"] == 0
    r = typed("ABO", {v: 1 for v in o})
    assert r["phenotype"] == "A", "one O allele and a reference (A1) allele"
    b = allele("ABO", "ABO*B.01")["variants"]
    r = typed("ABO", {**{v: 1 for v in o}, **{v: 1 for v in b if v not in o}})
    assert r["phenotype"] == "B", r


def test_pair_systems():
    r = typed("KEL", {v: 1 for v in allele("KEL", "KEL*01.01")["variants"]})
    assert r["phenotype"] == "K+ k+"
    r = typed("FY", {v: 2 for v in allele("FY", "FY*02N.01")["variants"]})
    assert r["phenotype"] == "Fy(a)- Fy(b)-"
    js = bg.clinical([r])
    assert any("Duffy-null" in x for x in js)


def test_rhd_copies():
    assert bg.RHD_CUTS == (0.25, 0.75), "copies 0 below 0.25 of the RHCE depth, 1 below 0.75"
    r = typed("RHD", {}, rhd=(0.05, 0))
    assert r["phenotype"] == "RhD negative" and "RHD copies 0" in r["note"]
    r = typed("RHD", {}, rhd=(0.55, 1))
    assert r["phenotype"] == "RhD positive" and "RhD negative" not in r["note"], \
        "one copy is measured: the deletion is not an alternative for the other"
    r = bg.type_systems({"RHD": ALLELES["RHD"]}, VARIANTS, {}, (0.0, 0), INVERTED)[0]
    assert r["phenotype"] == "RhD negative", "no RHD gene and so no reads at its sites: still RhD negative"
    r = typed("RHD", {}, rhd=(None, None))
    assert "not measured" in r["note"]


def test_not_assessable():
    r = bg.type_systems({"GYPA": ALLELES["GYPA"]}, VARIANTS, {}, (1.0, 2), INVERTED)[0]
    assert r["phenotype"] == "not assessable from an exome" and "GYPB" in r["note"]


def test_fit_prefers_fewer_differences_then_frequency():
    al = [{"name": "X*01", "variants": [], "incidence": 0.5},
          {"name": "X*02", "variants": ["a"], "incidence": 0.0},
          {"name": "X*03", "variants": ["a", "b"], "incidence": 0.4}]
    res = bg.fit(al, {"a": 2, "b": 2})
    assert [x["name"] for x in res[0][3]] == ["X*03", "X*03"] and res[0][0] == 0
    res = bg.fit(al, {"a": 1})
    assert sorted(x["name"] for x in res[0][3]) == ["X*01", "X*03"], "b untyped: the frequent allele wins the tie"
    res = bg.fit(al, {"a": 1}, uncovered={"b"})
    assert sorted(x["name"] for x in res[0][3]) == ["X*01", "X*02"], "b without reads: assume as little as possible"


def test_rhc_alleles():
    # D-like share = (RHD copies + C alleles) / (RHD copies + 2)
    assert bg.rhc_alleles(0, 100, 0) == (0.0, 0), "rr: no RHD, c/c"
    assert bg.rhc_alleles(67, 100, 1)[1] == 1, "one RHD copy and one C: 2/3"
    assert bg.rhc_alleles(50, 100, 2)[1] == 0, "two RHD copies, c/c: 1/2"
    assert bg.rhc_alleles(75, 100, 2)[1] == 1 and bg.rhc_alleles(100, 100, 2)[1] == 2
    assert bg.rhc_alleles(10, 20, 2) == (0.5, None), "too few reads: not counted"
    assert bg.rhc_alleles(50, 100, None) == (0.5, None), "RHD copies unknown: not counted"


def test_rhc_phenotype():
    rows = bg.type_systems({"RHCE": ALLELES["RHCE"]}, VARIANTS, geno("RHCE", {}), (1.0, 2), INVERTED, (0.75, 1))
    assert rows[0]["phenotype"] == "C+ c+ E- e+" and "C alleles 1" in rows[0]["note"]
    rows = bg.type_systems({"RHCE": ALLELES["RHCE"]}, VARIANTS, geno("RHCE", {}), (1.0, 2), INVERTED, (1.0, 2))
    assert rows[0]["phenotype"] == "C+ c- E- e+"
    assert any("anti-c" in x for x in bg.clinical(rows))
    rows = bg.type_systems({"RHCE": ALLELES["RHCE"]}, VARIANTS, geno("RHCE", {}), (1.0, 2), INVERTED)
    assert rows[0]["phenotype"] == "C/c not counted E- e+"


def test_pileup_parsing(monkeypatch):
    line = "chr1\t25408711\tG\t9\t.,A+2ACa-1G,^]a$.*\tIIIIIIIII\n"
    monkeypatch.setattr(bg, "run", lambda cmd, **kw: line)
    c = bg.pileup_bases("x.bam", "ref.fa", "chr1", [25408711], True)[25408711]
    assert c["G"] == 4 and c["A"] == 3, c
