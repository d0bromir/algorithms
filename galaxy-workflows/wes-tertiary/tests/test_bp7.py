"""BP7 on top of BP4 for silent and intronic variants (ROADMAP item 43)."""
import os, sys
import pytest
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "tools", "wes_clinical_report"))
import wes_clinical_report as rep


def _codes(effect, hgvs_c, sai=0.01, gene="G"):
    v = rep.Variant()
    v.anns = [["A", effect, "LOW", gene, gene, "transcript", "T", "protein_coding", "1/2", hgvs_c, "", "", "", ""]]
    v.info, v.af, v.faf, v.nhomalt, v.am, v.sai, v.chrom = {}, None, None, None, None, sai, "1"
    v.pos, v.ref, v.alt = 100, "A", "G"
    return {c for c in rep.acmg_evidence(v, gene, {"AD"}, {}, False, 0.01, {}) if c.startswith(("BP", "PP"))}


@pytest.fixture
def pair(monkeypatch):
    monkeypatch.setattr(rep, "BP7_PAIR", {"synonymous", "intronic"})


BOTH, BP4 = {"BP4_Supporting", "BP7"}, {"BP4_Supporting"}


def test_silent(pair):
    assert _codes("synonymous_variant", "c.30A>G") == BOTH
    assert _codes("splice_region_variant&synonymous_variant", "c.30A>G") == BP4, "edge of the exon"
    assert _codes("synonymous_variant", "c.30A>G", 0.15) == set()
    assert _codes("synonymous_variant", "c.30A>G", 0.3) == {"PP3_Supporting"}
    assert _codes("synonymous_variant", "c.30A>G", None) == set(), "no splice score, no evidence"


def test_intron_positions(pair):
    for c, want in (("c.30+6A>G", BP4), ("c.30+7A>G", BOTH), ("c.31-20A>G", BP4), ("c.31-21A>G", BOTH),
                    ("c.-15-40A>G", BOTH), ("c.*15+8A>G", BOTH), ("c.-40A>G", BP4)):
        assert _codes("intron_variant", c) == want, c
    assert _codes("5_prime_UTR_variant", "c.-40A>G") == BP4, "UTR: no BP7"


def test_panel_conservation(pair, monkeypatch):
    ask = "a synonymous variant AND the nucleotide is not highly conserved"
    assert rep.asks_conservation(ask) and rep.asks_conservation("SpliceAI <= 0.2 AND PhyloP < 0.1")
    for t in ("Apply if BP4 is met", 'Use "as is", but no conservation requirement', "conservation is **not required** here",
              "Conservation does not have to be considered", "Conservation metrics are not required"):
        assert not rep.asks_conservation(t), t
    assert rep.asks_conservation("x" * rep.VCEP_TEXT_LENGTH), "cut off: unknown"
    spec = {"spec": "GN1", "version": "1", "panel": "P", "freq": {}, "codes": {"BP4": {"Supporting"}, "BP7": {"Supporting"}}}
    monkeypatch.setitem(rep.VCEP, "G", [dict(spec, bp7_conservation=True)])
    assert _codes("synonymous_variant", "c.30A>G") == BP4
    monkeypatch.setitem(rep.VCEP, "G", [dict(spec, bp7_conservation=False)])
    assert _codes("synonymous_variant", "c.30A>G") == BOTH


def test_report_default_is_one_code():
    assert _codes("synonymous_variant", "c.30A>G") == {"BP7"}
    assert _codes("intron_variant", "c.30+50A>G") == BP4
