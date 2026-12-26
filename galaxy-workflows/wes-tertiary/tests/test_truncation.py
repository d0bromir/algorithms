"""Truncations that escape NMD against ClinVar's truncations of the same protein end (truncation.py, ROADMAP item 51)."""
import gzip, os, sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [os.path.join(HERE, "..", "tools", "wes_clinical_report"), os.path.join(HERE, "..", "data")]
import build_clinvar_truncation as b
import truncation as t
import utr
import wes_clinical_report as rep

PLUS = utr.Tx("T1.1", "G", "1", "+", [(101, 200), (301, 400), (501, 700)], 151, 650)
MINUS = utr.Tx("T2", "H", "1", "-", [(101, 300), (401, 500), (601, 700)], 660, 150)
SINGLE = utr.Tx("T3", "S", "1", "+", [(101, 700)], 151, 650)


def test_region():
    assert t.region(PLUS) == (150, 349), "50 bases before the last junction to the last coding base"
    assert t.region(MINUS) == (150, 350)
    assert t.region(SINGLE) == (50, 549), "a single exon: the whole protein"
    assert t.region(utr.Tx("T4", "G", "1", "+", [(101, 400), (501, 700)], 151, 200)) is None, "protein ends before: always NMD"


def test_start_and_compare():
    assert t.start(PLUS, 510, "C", "T") == 209 and t.start(PLUS, 450, "C", "T") is None
    assert t.start(PLUS, 510, "CAG", "C") == 210, "the shared base is not changed"
    assert t.start(MINUS, 200, "G", "A") == 300 and t.start(MINUS, 199, "TGA", "T") == 299
    row = lambda at, cls, pos: dict(at=at, cls=cls, stars=1, vid="1", chrom="1", pos=pos, ref="C", alt="T")
    table = {"T1": [row(205, "B", 506), row(209, "P", 510), row(220, "P", 521), row(230, "B", 531)]}
    further, before = t.compare(PLUS, 510, "C", "T", table)
    assert [r["at"] for r in further] == [220] and [r["at"] for r in before] == [205], "never the variant itself"
    assert t.compare(PLUS, 510, "C", "A", table)[0][0]["at"] == 220, "the same base does not count as further along"
    assert t.compare(PLUS, 450, "C", "T", table) == ([], [])


def test_builder(tmp_path, monkeypatch):
    info = "CLNSIG={};CLNREVSTAT={};MC=SO:0001587|{}"
    one = "criteria_provided,_single_submitter"
    with gzip.open(tmp_path / "cv.gz", "wt") as f:
        for pos, i in ((160, info.format("Pathogenic", one, "nonsense")), (510, info.format("Likely_pathogenic", one, "nonsense")),
                       (511, info.format("Benign", one, "nonsense")), (512, info.format("Pathogenic", "no_assertion_criteria_provided", "nonsense")),
                       (513, info.format("Uncertain_significance", one, "nonsense")), (514, info.format("Pathogenic", one, "missense_variant"))):
            f.write(f"1\t{pos}\t{pos}\tC\tT\t.\t.\t{i}\n")
    monkeypatch.setattr(b.utr, "load_models", lambda _p: {"T1": PLUS})
    monkeypatch.setattr(sys, "argv", ["b", str(tmp_path / "cv.gz"), "m", str(tmp_path / "o.gz")])
    b.main()
    assert [(r["pos"], r["cls"], r["at"]) for r in t.load(str(tmp_path / "o.gz"))["T1"]] == [(510, "P", 209), (511, "B", 210)]


def test_codes(monkeypatch):
    v = rep.Variant()
    a = ["T", "stop_gained", "HIGH", "G", "", "", "T1.1", "", "3/3", "c.1C>T", "p.Gln1*", "", "", "150/166", "", ""]
    monkeypatch.setattr(rep, "main_ann", lambda _v, _g: a)
    P = dict(cls="P")
    go = lambda code, f, bef, mode, benign=False: (setattr(v, "trunc", ("T1", [P] * f, [P] * bef)),
                                                   setattr(rep, "TRUNC_MODE", mode), setattr(rep, "TRUNC_BENIGN", benign),
                                                   rep.truncation_codes(v, "G", code))[-1]
    was = rep.TRUNC_MODE, rep.TRUNC_BENIGN
    try:
        S, M, Q = "PVS1_Strong", "PVS1_Moderate", "PM5_Supporting"
        assert go(M, 1, 0, None) == [M] and go(M, 1, 0, "A") == [S] and go(S, 1, 0, "A") == [S]
        assert go(S, 1, 0, "B") == [S, Q] and go(M, 2, 0, "B") == [S]
        assert go(M, 1, 0, "C") == [S] and go(M, 2, 0, "C") == [S, Q], "one known variant is not counted twice"
        assert go(M, 2, 1, "C") == [M] and go(M, 2, 1, "C", True) == [], "a benign truncation that removes more"
        assert go("PVS1", 2, 0, "C") == ["PVS1"], "NMD predicted: nothing to add"
        monkeypatch.setitem(rep.VCEP, "G", [{"codes": {}}])
        assert go(S, 2, 0, "C") == [S], "genes with an expert panel: no PM5 from this rule"
        v.trunc = ("OTHER", [P], [])
        assert rep.truncation_codes(v, "G", M) == [M], "only on the transcript the variant is classified on"
    finally:
        rep.TRUNC_MODE, rep.TRUNC_BENIGN = was


def test_report(tmp_path):
    import subprocess
    tool = os.path.join(HERE, "..", "tools", "wes_clinical_report"); d = os.path.join(tool, "test-data")
    P = lambda n: os.path.join(d, n)
    out = {}
    for name, extra in (("with", ["--clinvar-truncation", P("clinvar_truncation.tsv")]), ("without", [])):
        o = str(tmp_path / name)
        subprocess.run([sys.executable, os.path.join(tool, "wes_clinical_report.py"), "--vcf", P("truncation.vcf"), "--gencc", P("gencc.tsv"),
                        "--constraint", P("constraint.tsv"), "--utr-models", P("utr_models.tsv"), "--html", o + ".html",
                        "--tsv", o + ".tsv", "--summary-txt", o + ".txt"] + extra, check=True, env={**os.environ, "PYTHONUTF8": "1"})
        out[name] = open(o + ".tsv", encoding="utf-8").read()
    assert "PVS1_Strong,PM5_Supporting" in out["with"] and "2 truncating variants further along are pathogenic" in out["with"]
    assert "ClinVar 777, 2 stars" in out["with"], "the best-reviewed one is named"
    assert "PVS1_Moderate" in out["without"] and "PM5" not in out["without"]


def test_start_codon(tmp_path, monkeypatch):
    assert list(t.start_codon(PLUS)) == [50, 51, 52] and list(t.start_codon(MINUS)) == [40, 41, 42]
    row = lambda pos, alt, cls: dict(at=50, cls=cls, stars=1, vid="9", chrom="1", pos=pos, ref="A", alt=alt)
    table = {"T1": [row(151, "G", "SP"), row(152, "C", "SB"), row(510, "T", "P")]}
    assert [len(x) for x in t.same_start(PLUS, 151, "A", "G", table)] == [0, 1], "never the variant itself"
    assert [len(x) for x in t.same_start(PLUS, 151, "A", "C", table)] == [1, 1], "another base change of the same position counts"
    info = "CLNSIG={};CLNREVSTAT=criteria_provided,_single_submitter;MC=SO:0001582|{}"
    with gzip.open(tmp_path / "cv.gz", "wt") as f:
        for pos, ref, alt, sig in ((151, "A", "G", "Pathogenic"), (153, "G", "A", "Benign"), (154, "G", "A", "Pathogenic"), (151, "AT", "A", "Pathogenic")):
            f.write(f"1\t{pos}\t{pos}\t{ref}\t{alt}\t.\t.\t{info.format(sig, 'initiator_codon_variant')}\n")
    monkeypatch.setattr(b.utr, "load_models", lambda _p: {"T1": PLUS})
    monkeypatch.setattr(sys, "argv", ["b", str(tmp_path / "cv.gz"), "m", str(tmp_path / "o.gz")])
    b.main()
    assert [(r["pos"], r["cls"]) for r in t.load(str(tmp_path / "o.gz"))["T1"]] == [(151, "SP"), (153, "SB")]


def test_start_codes(monkeypatch):
    v = rep.Variant(); v.gene = "G"
    a = ["G", "start_lost", "HIGH", "G", "", "", "T1.1", "", "1/3", "c.1A>G", "p.Met1?", "", "", "1/166", "", ""]
    v.anns = [a]
    monkeypatch.setattr(rep, "main_ann", lambda _v, _g: a)
    r = dict(cls="SP", stars=1, vid="9", chrom="1", pos=151, ref="A", alt="G")
    code = rep.pvs1_code(v, "G"); assert code == "PVS1_Moderate"
    def go(known, benign, mode, off):
        v.trunc = ("T1", [r] * known, [r] * benign) if known or benign else None
        monkeypatch.setattr(rep, "START_MODE", mode); monkeypatch.setattr(rep, "START_BENIGN", off)
        return rep.truncation_codes(v, "G", code), rep.truncation_text(v)
    assert go(1, 0, True, True)[0] == ["PVS1_Strong", "PM5_Supporting"]
    codes, text = go(1, 0, False, True)
    assert codes == ["PVS1_Moderate"] and "is pathogenic" in text and "(not scored)" in text
    codes, text = go(2, 1, True, True)
    assert codes == [] and "is benign" in text and "PVS1 not given" in text
    assert go(0, 0, True, True) == (["PVS1_Moderate"], None)
