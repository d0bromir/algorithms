#!/usr/bin/env python3
"""Tests of the repeat-expansion tool (tools/wes_repeats) on a synthetic ExpansionHunter result."""
import importlib.util
import os
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("wes_repeats", os.path.join(HERE, "..", "tools", "wes_repeats",
                                                                         "wes_repeats.py"))
rep = importlib.util.module_from_spec(spec)
spec.loader.exec_module(rep)

LOCI = """# test
#variant\tlocus\tgene\tdisease\tinheritance\tnormal_max\tpathogenic_min\tflag_above\tstatus\tvalidation
HD_HTT_4:1-2\tHD_HTT\tHTT\tHuntington disease\tAD\t26\t36\t27\tscreened\t
HD_HTT_4:3-4\tHD_HTT\tHTT\tHuntington disease\tAD\t\t\t\tsizes only\t
SCA1_ATXN1\tSCA1_ATXN1\tATXN1\tSCA1\tAD\t35\t39\t36\tscreened\t
SCA2_ATXN2\tSCA2_ATXN2\tATXN2\tSCA2\tAD\t28\t35\t28\tscreened\t
SCA3_ATXN3\tSCA3_ATXN3\tATXN3\tSCA3\tAD\t44\t60\t44\tsizes only\t
FXS_FMR1\tFXS_FMR1\tFMR1\tFragile X syndrome\tXD\t44\t200\t\tnot assessable\t
"""


def eh(variants):
    return {"LocusResults": {k.split("_4:")[0] if "_4:" in k else k: {"Coverage": 40, "Variants": {k: v}}
                             for k, v in variants.items()}}


def test_classification():
    p = os.path.join(tempfile.mkdtemp(), "loci.tsv")
    open(p, "w").write(LOCI)
    loci = rep.load_loci(p)
    res = {"HD_HTT_4:1-2": {"Genotype": "17/42", "GenotypeConfidenceInterval": "17-17/40-45",
                            "CountsOfSpanningReads": "(17, 10)", "CountsOfInrepeatReads": "(42, 2)"},
           "SCA1_ATXN1": {"Genotype": "30/37", "CountsOfSpanningReads": "(30, 8), (37, 6)"},
           "SCA2_ATXN2": {"Genotype": "22/23", "CountsOfSpanningReads": "(22, 9), (23, 7)"},
           "SCA3_ATXN3": {"Genotype": "14/70"}}
    rows = {r["variant"]: r for r in rep.rows_from(eh(res), loci)}
    assert rows["HD_HTT_4:1-2"]["class"] == "pathogenic range" and "longer than the reads" in rows["HD_HTT_4:1-2"]["note"]
    assert rows["SCA1_ATXN1"]["class"] == "possible expansion", "above the normal maximum, below the pathogenic minimum"
    assert rows["SCA2_ATXN2"]["class"] == "normal"
    assert rows["SCA3_ATXN3"]["class"] == "", "sizes only: no classification even for a long allele"
    assert rows["FXS_FMR1"]["status"] == "not assessable" and rows["FXS_FMR1"]["class"] == ""
    assert rows["HD_HTT_4:3-4"]["class"] == "not called"
    first = rep.rows_from(eh(res), loci)[0]
    assert first["variant"] == "HD_HTT_4:1-2", "findings first"


def test_classify():
    assert rep.classify([20, 25], 26, 36) == "normal"
    assert rep.classify([20, 30], 26, 36) == "possible expansion"
    assert rep.classify([20, 40], 26, 36) == "pathogenic range"
    assert rep.classify([20, 40], None, None) == ""
