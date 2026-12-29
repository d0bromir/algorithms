"""Which of ClinVar's condition names a variant is reported with (conditions.py, ROADMAP item 58)."""
import os
import sys
import types

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "tools", "wes_clinical_report"))
import conditions as c
import wes_clinical_report as rep

NAMES = "Fetal_anomalies|CFTR-related_disorder|Cystic_fibrosis|not_provided|Pancreatitis,_hereditary|ivacaftor_response_-_Efficacy|See_cases"
IDS = ".|MONDO:MONDO:7770004|MONDO:MONDO:0009061,OMIM:219700|MedGen:C3661900|MONDO:MONDO:0008185|.|."


def test_parse_drops_placeholders_and_keeps_commas():
    x = c.parse(NAMES, IDS)
    assert [n for n, _ in x] == ["Fetal anomalies", "CFTR-related disorder", "Cystic fibrosis", "Pancreatitis, hereditary"]
    assert [c.mondo(i) for _, i in x] == [None, "MONDO:7770004", "MONDO:0009061", "MONDO:0008185"]
    assert c.parse("not_provided|See_cases", ".|.") == [] and c.parse("", "") == []
    assert c.parse("A|B", "MONDO:MONDO:1") == [("A", ""), ("B", "")], "numbers that do not fit the names are not used"


def test_choose():
    x = c.parse(NAMES, IDS)
    known = {"MONDO:0009061": (4, 3, True), "MONDO:0008185": (4, 5, False)}
    first = lambda m, k=known: c.choose(x, k, mode=m)[0][0]
    assert first("") == "Fetal anomalies", "ClinVar's order"
    assert first("A") == "CFTR-related disorder" and first("B") == "Cystic fibrosis"
    assert first("C") == "Pancreatitis, hereditary" and first("E") == "Cystic fibrosis"
    assert first("E", {}) == "CFTR-related disorder", "a gene without GenCC: a disease before a name without number"


def test_load_gencc(tmp_path):
    p = tmp_path / "g.tsv"
    p.write_text("gene_symbol\tdisease_curie\tclassification_title\tsubmitter_title\nG\tMONDO:1\tStrong\tA\nG\tMONDO:1\tDefinitive\tClinGen\n"
                 "G\tMONDO:2\tLimited\tB\n")
    assert c.load_gencc(str(p)) == {"G": {"MONDO:1": (4, 2, True)}}
    assert c.load_gencc(str(p), without=("ClinGen",)) == {"G": {"MONDO:1": (3, 1, False)}} and c.load_gencc(None) == {}


def test_plain_condition():
    v = types.SimpleNamespace(clndn="not provided|Epilepsy, X-linked, with tremor|Other disease", info={}, gene="G")
    assert rep._plain_condition(v) == "Epilepsy, X-linked, with tremor (and 1 more)"
    v.clndn = "not specified"
    assert rep._plain_condition(v) == ""


def test_common_recessive_exception_is_off():
    v = types.SimpleNamespace(clnsig="Pathogenic", stars=2)
    assert rep.established_recessive(v, {"AR"}) and not rep.established_recessive(v, {"AD"})
    v.stars = 1
    assert not rep.established_recessive(v, {"AR"}) and rep.BS_EXCEPTION is False
