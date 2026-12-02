import importlib.util
import os

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("wes_hba", os.path.join(HERE, "..", "tools", "wes_hba", "wes_hba.py"))
hba = importlib.util.module_from_spec(spec)
spec.loader.exec_module(hba)
READS = 1000


def ratios(alpha=4, hbq1=2):
    """Depth ratios of a sample with the given gene copies at 0.25 per copy for every exon."""
    r = {f"HBA_exon{i}": 0.25 * alpha for i in (1, 2, 3)}
    r.update({f"HBQ1_exon{i}": 0.25 * hbq1 for i in (1, 2, 3)})
    r.update({f"HBZ_exon{i}": 0.5 for i in (1, 2, 3)})
    r.update({f"HBM_exon{i}": 0.5 for i in (1, 2, 3)})
    return r


def kit():
    return hba.reference_from([(ratios(), 50.0, READS)] * 14 + [(ratios(3), 50.0, READS)] * 6)


def test_reference():
    k = kit()
    assert k["n"] == 20
    assert abs(k["exon"]["HBA_exon1"] - 0.25) < 1e-9 and abs(k["exon"]["HBQ1_exon2"] - 0.25) < 1e-9, \
        "median per copy: carriers in the reference set do not move it"


def test_counts():
    k = kit()
    for n, want in ((0, 0), (1, 1), (2, 2), (3, 3), (4, 4), (5.6, 5)):
        r = hba.estimate(ratios(n), 50.0, READS, k)
        assert r["alpha_genes"] == want, (n, r)
    assert "silent alpha-thalassaemia carrier" in hba.estimate(ratios(3), 50.0, READS, k)["call"]
    assert "HbH" in hba.estimate(ratios(1), 50.0, READS, k)["call"]
    assert hba.estimate(ratios(3.4), 50.0, READS, k)["alpha_genes"] == 3, "cut 3.45 between three and four genes"


def test_no_call_band():
    r = hba.estimate(ratios(5.3), 50.0, READS, kit())
    assert r["alpha_genes"] is None and r["alpha_estimate"] == 5.3 and "between two gene counts" in r["call"]


def test_pooled_exons():
    r = ratios()
    r["HBA_exon1"] = 0.25 * 3      # one exon low: pooled (sum / sum) = 11/12 of four genes
    assert abs(hba.gene_copies(r, kit(), "HBA") - 11 / 3) < 1e-9


def test_cis_from_hbq1():
    k = kit()
    r = hba.estimate(ratios(2, 1), 50.0, READS, k)
    assert r["cis"] is True and "--SEA" in r["call"]
    r = hba.estimate(ratios(2, 1.4), 50.0, READS, k)
    assert r["cis"] is None and "trait" in r["call"], "HBQ1 1.4: cis or trans not known"


def test_no_call():
    r = hba.estimate(ratios(), 50.0, READS)
    assert r["alpha_genes"] is None and "uncalibrated" in r["call"]
    r = hba.estimate(ratios(3), 50.0, 400, kit())
    assert r["alpha_genes"] is None and "fewer than the 600" in r["call"]
