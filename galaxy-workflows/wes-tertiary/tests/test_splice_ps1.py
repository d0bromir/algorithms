import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "tools", "wes_clinical_report"))
import splice_ps1 as sp
import utr

PLUS = utr.Tx("T1", "G", "1", "+", [(100, 200), (300, 400)], 110)
MINUS = utr.Tx("T2", "H", "2", "-", [(100, 200), (300, 400)], 390)


def test_motifs():
    m = sp.motifs([PLUS, MINUS])
    assert m[("1", 201)] == [("G:donor:200", True, False)] and m[("1", 202)][0][1] and not m[("1", 203)][0][1]
    assert m[("1", 198)] == [("G:donor:200", False, True)] and ("1", 197) not in m
    assert ("1", 206) in m and ("1", 207) not in m
    assert m[("1", 299)] == [("G:acceptor:300", True, False)] and m[("1", 300)] == [("G:acceptor:300", False, True)]
    assert ("1", 280) in m and ("1", 279) not in m and ("1", 301) not in m
    assert sp.motifs([PLUS], {("1", 202)}) == {("1", 202): m[("1", 202)]}
    assert m[("2", 299)] == [("H:donor:300", True, False)] and m[("2", 302)][0][2]     # minus strand
    assert m[("2", 201)] == [("H:acceptor:200", True, False)] and ("2", 220) in m and ("2", 221) not in m


def test_event():
    f = "A|G|0.00|0.10|0.05|0.90|3|4|5|-3,T|G|0.50|0.00|0.00|0.00|1|2|3|4"
    assert sp.event(f, "A", 203) == ("donor loss", 200, 0.9)
    assert sp.event(f, "T", 203) == ("acceptor gain", 204, 0.5)
    assert sp.event(f, "C", 203) is None and sp.event("A|G|.|.|.|.|.|.|.|.", "A", 203) is None


def test_ps1():
    row = lambda pos, alt, cls, d, t="donor loss", at=200: dict(chrom="1", pos=pos, ref="G", alt=alt, cls=cls, stars=1,
                                                                 vid="1", type=t, at=at, delta=d)
    here = [("G:donor:200", False, False)]
    ev = ("donor loss", 200, 0.8)
    go = lambda rows, ev=ev, here=here, tol=0.0: sp.ps1("1", 205, "G", "A", ev, here, {"G:donor:200": rows}, tol)[0]
    assert go([row(205, "T", "P", 0.8)]) == "PS1" and go([row(205, "T", "LP", 0.8)]) == "PS1_Moderate"
    assert go([row(201, "T", "P", 0.8)]) == "PS1_Moderate" and go([row(201, "T", "LP", 0.8)]) == "PS1_Supporting"
    assert go([row(205, "A", "P", 0.8)]) is None, "never the variant itself"
    assert go([row(201, "T", "P", 0.9)]) is None and go([row(201, "T", "P", 0.9)], tol=0.1) == "PS1_Moderate"
    assert go([row(201, "T", "P", 0.8, "donor gain")]) is None and go([row(201, "T", "P", 0.8, at=150)]) is None
    assert go([row(201, "T", "LP", 0.5), row(205, "C", "P", 0.5)]) == "PS1", "the strongest comparison counts"
    assert go([row(205, "T", "P", 0.1)], ev=("donor loss", 200, 0.1)) is None, "needs PP3"
    assert go([row(205, "T", "P", 0.8)], here=[("G:donor:200", True, False)]) is None, "+-1,2 is left to PVS1"


def test_report_code():
    import wes_clinical_report as rep
    v = rep.Variant()
    v.chrom, v.pos, v.ref, v.alt, v.gene, v.sai, v.sai_gene = "1", 205, "G", "A", "G", 0.8, "G"
    v.anns = [["A", "splice_region_variant&intron_variant", "LOW", "G"] + [""] * 12]
    v.af = v.faf = v.nhomalt = v.am = None
    v.info = {"SpliceAI": "A|G|0.00|0.00|0.00|0.80|3|4|5|-5"}
    row = dict(chrom="1", pos=205, ref="G", alt="T", cls="P", stars=1, vid="1", type="donor loss", at=200, delta=0.8)
    real = rep.utr.load_models
    rep.utr.load_models = lambda _p: {"T1": PLUS}
    try:
        assert rep.splice_ps1_evidence([v], {"G:donor:200": [row]}, "models") == {"PS1": 1}
    finally:
        rep.utr.load_models = real
    go = lambda gene: rep.acmg_evidence(v, gene, {"AR"}, {}, False, 0.01)
    assert "PS1" not in go("G"), "shown, not scored (ROADMAP item 40)"
    t = rep.splice_known_text(v)
    assert "known pathogenic variant at the same base" in t and "1-205-G-T (ClinVar 1, 1 star)" in t and "not scored" in t
    rep.PS1_SPLICE = True
    try:
        ev = go("G")
        assert {"PS1", "PP3_Supporting", "PM2_supporting"} <= set(ev) and rep.acmg_classify(ev) == ("likely pathogenic", 6)
        assert "PS1" not in go("OTHER"), "only in the motif's gene"
    finally:
        rep.PS1_SPLICE = False
    assert rep.splice_known_text(rep.Variant()) is None


def test_builder_reuses_scores(tmp_path, monkeypatch, capsys):
    import gzip
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "data"))
    import build_clinvar_splice as b
    info = "CLNSIG={};CLNREVSTAT=criteria_provided,_single_submitter;MC=SO:0001627|intron_variant"
    with gzip.open(tmp_path / "cv.gz", "wt") as f:
        f.write("1\t205\t11\tG\tA\t.\t.\t" + info.format("Pathogenic") + "\n"
                "1\t205\t12\tG\tT\t.\t.\t" + info.format("Likely_pathogenic") + "\n"
                "1\t205\t13\tG\tC\t.\t.\t" + info.format("Benign") + "\n")
    (tmp_path / "fai").write_text("1\t1000\t0\t60\t61\n")
    monkeypatch.setattr(b.utr, "load_models", lambda _p: {"T1": PLUS})
    P = lambda n: str(tmp_path / n)
    with gzip.open(P("old.gz"), "wt") as f:
        f.write("#x\nG:donor:200\t1\t205\tG\tA\tLP\t1\t11\tdonor loss\t200\t0.80\n")
    monkeypatch.setattr(sys, "argv", ["b", "select", P("cv.gz"), "m", P("fai"), P("sites.vcf"), P("old.gz")])
    b.main()
    sites = [l for l in open(P("sites.vcf")) if l[0] != "#"]
    assert len(sites) == 1 and sites[0].split("\t")[4] == "T", "only the new P/LP variant is scored"
    (tmp_path / "scored.vcf").write_text("1\t205\t12\tG\tT\t.\t.\tSpliceAI=T|G|0.00|0.00|0.00|0.70|3|4|5|-5\n")
    monkeypatch.setattr(sys, "argv", ["b", "table", P("scored.vcf"), P("cv.gz"), "m", P("new.gz"), P("old.gz")])
    b.main()
    got = sp.load(P("new.gz"))["G:donor:200"]
    assert [(c["alt"], c["cls"], c["delta"], c["at"]) for c in got] == [("A", "P", 0.8, 200), ("T", "LP", 0.7, 200)], \
        "the class is this release's, the score of a known variant the earlier one's"
