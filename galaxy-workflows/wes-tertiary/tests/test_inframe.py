import gzip, os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [os.path.join(HERE, "..", "tools", "wes_clinical_report"), os.path.join(HERE, "..", "data")]
import build_am_residues as b
import inframe as f
import wes_clinical_report as rep


def test_residues():
    assert f.residues("p.Lys45del") == (45, 45) and f.residues("p.Lys45_Glu48del") == (45, 48)
    assert f.residues("p.Lys45delinsGlnVal") == (45, 45) and f.residues("p.Lys45_Glu46insGln") == (45, 46)
    assert f.residues("p.Ala12dup") == (12, 13) and f.residues("p.Ala12_Gly14dup") == (14, 15)
    for x in ("p.Lys45fs", "p.Lys45Glu", "p.Glu5_Ter7del", "p.Lys45*", "", None):
        assert f.residues(x) is None


def test_score(tmp_path):
    assert all(abs(f.decode(f.encode(x / 100)) - x / 100) < 0.006 for x in range(101)) and f.decode(f.encode(None)) is None
    p = tmp_path / "t.gz"
    with gzip.open(p, "wt") as h:
        h.write("#transcript\tgene\tresidues\nT1\tG\t" + "".join(map(f.encode, (None, 0.1, 0.5, 0.9))) + "\nT2\tH\t~~\n")
    t = f.load(p)
    assert abs(f.score(t, "T1.3", "p.Ala2_Ala3del", 0) - 0.3) < 0.01 and abs(f.score(t, "T1", "p.Ala3del", 2) - 0.5) < 0.01
    assert abs(f.score(t, "T1", "p.Ala1del", 1) - 0.1) < 0.01      # residue 1 has no score
    assert abs(f.score(t, "T1", "p.Ala4dup", 0) - 0.9) < 0.01      # at the end of the protein
    assert f.score(t, "T2", "p.Ala1del", 0) is None and f.score(t, "T9", "p.Ala1del", 0) is None
    assert set(f.load(p, {"T2"})) == {"T2"}


def test_cds_positions():
    ex = [(100, 110), (200, 210)]
    assert b.cds_positions("+", 108, 203, ex) == [108, 109, 110, 200, 201, 202, 203]
    assert b.cds_positions("-", 203, 108, ex) == [203, 202, 201, 200, 110, 109, 108]


def test_pm4_code():
    a = lambda e, p: ["", e, "", "G", "", "", "T1", "", "", "", p]
    old = rep.PM4_CUTS, dict(rep.AM_RESIDUES)
    try:
        rep.AM_RESIDUES.update(T1="".join(map(f.encode, [0.1] * 6 + [0.5] * 6 + [0.9] * 6)))
        rep.PM4_CUTS = None
        assert rep.pm4_code(a("inframe_deletion", "p.Ala1del")) == "PM4"
        rep.PM4_CUTS = (0.3, 0.7)
        assert rep.pm4_code(a("conservative_inframe_deletion", "p.Ala16del")) == "PM4"
        assert rep.pm4_code(a("disruptive_inframe_insertion", "p.Ala9_Gly10insTrp")) == "PM4_Supporting"
        assert rep.pm4_code(a("conservative_inframe_deletion", "p.Ala1del")) is None
        assert rep.pm4_code(a("stop_lost", "p.Ter4Glnext*?")) == "PM4"
        assert rep.pm4_code(["", "inframe_deletion", "", "G", "", "", "T9", "", "", "", "p.Ala1del"]) == "PM4"
        rep.PM4_CUTS = (0.4, 0.4)
        v = rep.Variant()
        v.gene, v.anns = "G", [a("conservative_inframe_deletion", "p.Ala1del") + [""] * 5]
        assert "tolerates change" in rep.inframe_text(v) and "PM4 not given" in rep.inframe_text(v)
        v.anns = [a("conservative_inframe_deletion", "p.Ala16del") + [""] * 5]
        assert "does not tolerate change" in rep.inframe_text(v) and "not given" not in rep.inframe_text(v)
        v.anns = [a("splice_donor_variant&conservative_inframe_deletion", "p.Ala16del") + [""] * 5]
        assert rep.inframe_text(v) is None
        v.anns = [a("missense_variant", "p.Ala16Gly") + [""] * 5]
        assert rep.inframe_text(v) is None
    finally:
        rep.PM4_CUTS = old[0]
        rep.AM_RESIDUES.clear()
        rep.AM_RESIDUES.update(old[1])
