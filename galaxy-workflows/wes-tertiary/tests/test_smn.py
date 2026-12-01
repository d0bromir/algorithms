import importlib.util
import os
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("wes_smn", os.path.join(HERE, "..", "tools", "wes_smn", "wes_smn.py"))
smn = importlib.util.module_from_spec(spec)
spec.loader.exec_module(smn)


def rows(n1, n2, near=(0, 0)):
    """c.840 with n1 SMN1 and n2 SMN2 reads, a site 148 bp away with near reads, a far intron 6 site."""
    return [{"pos_smn1": smn.C840, "pos_smn2": 70076526, "annotation": "exon7", "smn1_reads": n1, "smn2_reads": n2},
            {"pos_smn1": smn.C840 + 148, "pos_smn2": 70076674, "annotation": "intron7", "smn1_reads": near[0],
             "smn2_reads": near[1]},
            {"pos_smn1": 70948315, "pos_smn2": 70072890, "annotation": "intron6", "smn1_reads": 50, "smn2_reads": 0}]


RATIOS = {"exon1": 2.0, "exon7": 1.0}  # four copies at the kit's depth per copy (0.5 and 0.25)


def kit():
    # reference exomes with two SMN1 of four copies (f = 0.5): per copy = r f / 2
    return smn.reference_from([(rows(50, 50), RATIOS, 40.0)] * 15)


def test_share_and_sites():
    assert smn.share(rows(30, 10))[0] == 0.75
    assert smn.share(rows(4, 4)) == (None, 8), "too few reads"
    f, n = smn.share(rows(10, 10, (30, 10)), "near", 20)
    assert n == 60 and abs(f - 40 / 60) < 1e-9, "near: sites within NEAR_BP of c.840, not the far intron 6 site"


def test_reference_and_copies():
    k = kit()
    assert k["n"] == 15 and abs(k["exon"]["exon1"] - 0.5) < 1e-9 and abs(k["exon"]["exon7"] - 0.25) < 1e-9
    r = smn.estimate(rows(25, 75), RATIOS, 40.0, k)
    assert r["smn1_copies"] == 1 and r["smn2_copies"] == 3 and "carrier" in r["call"]
    r = smn.estimate(rows(50, 50), RATIOS, 40.0, k)
    assert r["smn1_copies"] == 2 and "not a carrier" in r["call"]
    r = smn.estimate(rows(0, 80), RATIOS, 40.0, k)
    assert r["smn1_copies"] == 0 and "spinal muscular atrophy" in r["call"]


def test_uncalibrated():
    r = smn.estimate(rows(1, 80), RATIOS, 40.0)
    assert r["smn1_copies"] == 0 and not r["calibrated"], "no SMN1 at exon 7 needs no kit reference"
    r = smn.estimate(rows(40, 40), RATIOS, 40.0)
    assert r["smn1_copies"] is None and "not assessed" in r["call"]
    r = smn.estimate(rows(3, 3), RATIOS, 40.0)
    assert r["call"] == "not determined"


def test_carrier_needs_reads():
    r = smn.estimate(rows(15, 45), RATIOS, 40.0, kit())
    assert r["smn1_copies"] is None and r["smn1_copies_low_depth"] == 1 and "fewer than the 100" in r["call"]
    r = smn.estimate(rows(0, 60), RATIOS, 40.0, kit())
    assert r["smn1_copies"] == 0, "no SMN1 is called with fewer reads"


def test_missing_copy_flag():
    r = smn.estimate(rows(50, 50), RATIOS, 40.0, kit())
    assert "not a carrier" in r["call"] and "missing_copy_fraction" not in r
    smn.flag_missing_copy(r, 0.9, 0.5)
    assert r["missing_copy_fraction"] == 0.9 and r["missing_copy_note"] and "missing-copy evidence" in r["call"]
    assert "not a carrier" in r["call"], "the clinical call is preserved"
    r2 = smn.estimate(rows(50, 50), RATIOS, 40.0, kit())
    smn.flag_missing_copy(r2, 0.2, 0.5)
    assert r2["missing_copy_fraction"] == 0.2 and r2["missing_copy_note"] == "" and "missing-copy" not in r2["call"]

    d = tempfile.mkdtemp()
    mc = os.path.join(d, "mc.bed")  # B8-style annotation over the SMN locus (chr5:~70.95 Mb)
    with open(mc, "w") as f:
        f.write("5\t70950000\t70953000\tmc_0\t1000\t.\n")
    assert smn.mc_evidence(mc, "chr5", 70951000, 70952000) == 1.0
    assert smn.mc_evidence(mc, "5", 70951000, 70952000) == 1.0, "chr prefix normalized"
    assert smn.mc_evidence(mc, "chr5", 70960000, 70961000) == 0.0, "no overlap"
    assert smn.mc_evidence(mc, "chr22", 70951000, 70952000) == 0.0, "wrong chromosome"
