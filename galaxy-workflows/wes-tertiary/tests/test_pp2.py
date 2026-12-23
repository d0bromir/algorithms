"""PP2 only in genes where missense variants are a common cause of disease (ROADMAP item 42)."""
import os, sys, types
import pytest
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "tools", "wes_clinical_report"))
import wes_clinical_report as R


def v(pos):
    return types.SimpleNamespace(chrom="1", pos=pos, ref="A", alt="G")


@pytest.fixture
def genes(monkeypatch):
    cvp = {("MIS", i): [("Ala", "Gly", "P", 1, "1", "1", i, "A", "G")] for i in range(1, 5)}
    cvp.update({("BEN", i): [("Ala", "Gly", "P" if i < 14 else "B", 1, "1", "1", i, "A", "G")] for i in range(11, 21)})
    cvp[("ZERO", 1)] = [("Ala", "Gly", "P", 0, "1", "1", 99, "A", "G")]  # no star: not counted
    monkeypatch.setattr(R, "GENE_MISSENSE", R.gene_missense(cvp))


def test_counts_leave_the_variant_out(genes):
    assert R.missense_counts(v(100), "MIS") == (4, 0)
    assert R.missense_counts(v(2), "MIS") == (3, 0), "the variant's own class is never evidence"
    assert R.missense_counts(v(1), "BEN") == (3, 7)
    assert R.missense_counts(v(1), "ZERO") == (0, 0)


def test_modes(genes, monkeypatch):
    z = {"MIS": (None, None, 1.0), "BEN": (None, None, 4.0), "OTHER": (None, None, 4.0)}
    got = {}
    monkeypatch.setattr(R, "PP2_SHARE", 0.9)
    for m in ("z_only", "z", "share", "either"):
        monkeypatch.setattr(R, "PP2_MODE", m)
        got[m] = [R.pp2(v(100), g, z) for g in ("MIS", "BEN", "OTHER")]
    assert got == {"z_only": [False, True, True], "z": [False, True, False],
                   "share": [True, False, False], "either": [True, True, False]}


def test_too_few_pathogenic_and_no_table(genes, monkeypatch):
    monkeypatch.setattr(R, "PP2_MODE", "share")
    monkeypatch.setattr(R, "PP2_MIN_PATHOGENIC", 4)
    assert R.pp2(v(100), "MIS", {}) and not R.pp2(v(2), "MIS", {})
    monkeypatch.setattr(R, "GENE_MISSENSE", {})
    assert R.pp2(v(1), "X", {"X": (None, None, 3.2)}) and not R.pp2(v(1), "X", {}), "without the table: Z alone"
