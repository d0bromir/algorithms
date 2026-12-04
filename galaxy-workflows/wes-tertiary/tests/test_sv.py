import importlib.util
import json
import os
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
TOOL = os.path.join(HERE, "..", "tools", "wes_sv", "wes_sv.py")
spec = importlib.util.spec_from_file_location("wes_sv", TOOL)
sv = importlib.util.module_from_spec(spec)
spec.loader.exec_module(sv)
TD = os.path.join(HERE, "..", "tools", "wes_sv", "test-data")

HEAD = "##fileformat=VCFv4.1\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n"


def vcf(tmp, rows):
    p = os.path.join(tmp, "x.vcf")
    with open(p, "w") as f:
        f.write(HEAD)
        for r in rows:
            f.write("\t".join(str(v) for v in r) + "\n")
    return p


def call(**k):
    x = {"chrom": "1", "pos": 1000, "end": 1000, "type": "DEL", "len": 100, "id": "a", "filter": "PASS",
         "qual": 500.0, "gt": "0/1", "pairs": 10, "split": 10, "ref_pairs": 10, "ref_split": 10, "mate": None,
         "inv": False, "mateid": None, "imprecise": False}
    x.update(k)
    return x


# gene A: exons 1000-1100, 2000-2100, 3000-3100; gene B: 10000-10200
EXONS = {"1": [(1000, 1100, "A", 1), (2000, 2100, "A", 2), (3000, 3100, "A", 3), (10000, 10200, "B", 1)]}


def test_read_vcf():
    with tempfile.TemporaryDirectory() as tmp:
        p = vcf(tmp, [
            ["chr1", 1000, "d1", "N", "<DEL>", 300, "PASS", "END=1500;SVTYPE=DEL;SVLEN=-500", "GT:PR:SR",
             "0/1:20,5:30,7"],
            ["chr1", 2000, "i1", "A", "A" + "C" * 80, 200, "MinQUAL", "END=2000;SVTYPE=INS", "GT:PR:SR",
             "1/1:0,0:0,9"],
            ["chr1", 5000, "b1", "N", "N[chr7:300[", 90, "PASS", "SVTYPE=BND;MATEID=b2;IMPRECISE", "GT:PR",
             "0/1:8,4"],
            ["chr7", 300, "b2", "N", "]chr1:5000]N", 90, "PASS", "SVTYPE=BND;MATEID=b1;IMPRECISE", "GT:PR",
             "0/1:8,4"],
        ])
        c = sv.read_vcf(p)
    assert len(c) == 3                                   # the BND mate record is dropped
    d, i, b = c
    assert (d["chrom"], d["pos"], d["end"], d["len"], d["pairs"], d["split"]) == ("1", 1000, 1500, 500, 5, 7)
    assert i["len"] == 80 and i["filter"] == "MinQUAL" and i["gt"] == "1/1" and i["split"] == 9
    assert b["mate"] == ("7", 300) and b["imprecise"] and b["split"] == 0
    assert sv.breakpoints(b) == [("1", 5000), ("7", 300)]
    assert sv.breakpoints(d) == [("1", 1000), ("1", 1500)]


def test_same_sv():
    assert sv.same_sv(call(len=100), call(pos=1150, end=1250, len=150))
    assert not sv.same_sv(call(len=100), call(len=300))                 # size beyond a factor 2
    assert not sv.same_sv(call(), call(pos=1500, end=1600))             # too far
    assert sv.same_sv(call(type="DUP"), call(type="INS"))               # both add sequence
    assert not sv.same_sv(call(type="DEL"), call(type="INS"))


def test_retrocopy():
    # an intron cut out exactly (exon 1 end to exon 2 start, within EDGE bp)
    assert sv.retrocopy(call(pos=1100, end=2003, len=903), EXONS) == "A"
    assert sv.retrocopy(call(pos=1098, end=3000, len=1902), EXONS) == "A"     # two introns and an exon
    assert sv.retrocopy(call(pos=1050, end=2000, len=950), EXONS) is None     # starts inside an exon
    assert sv.retrocopy(call(type="DUP", pos=1100, end=2000), EXONS) is None


def test_annotate():
    spans = sv.gene_spans(EXONS)
    totals = sv.exon_totals(EXONS)
    genes, hits, effect = sv.annotate(call(pos=1500, end=3500, len=2000), EXONS, spans, totals)
    assert genes == ["A"] and hits == ["A 2 of 3 coding exons"] and effect == "coding exons deleted"
    _g, hits, effect = sv.annotate(call(type="DUP", pos=500, end=10100, len=9600), EXONS, spans, totals)
    assert set(hits) == {"A 3 of 3 coding exons", "B 1 of 1 coding exons"} and effect == "coding exons duplicated"
    _g, hits, effect = sv.annotate(call(pos=1300, end=1400), EXONS, spans, totals)
    assert hits == ["A intron"] and effect == "breakpoint in an intron"
    _g, hits, effect = sv.annotate(call(type="INS", pos=10050, end=10050), EXONS, spans, totals)
    assert hits == ["B coding exon"] and effect == "insertion in a coding exon"
    _g, _h, effect = sv.annotate(call(pos=50000, end=50200), EXONS, spans, totals)
    assert effect == "outside coding genes"


def test_analyse_and_category():
    targets = {"1": [[950, 1150], [1950, 2150], [2950, 3150], [9950, 10250]]}
    calls = [
        call(id="retro", pos=1100, end=2000, len=900),                          # retrocopy of A
        call(id="inA", pos=2050, end=3050, len=1000, pairs=1, split=0),          # weak: not kept
        call(id="del", type="DEL", pos=9990, end=10100, len=110),               # B exon: of interest
        call(id="common", type="INS", pos=10100, end=10100, len=300),
        call(id="lowq", type="DEL", pos=10020, end=10150, len=130, qual=20),
        call(id="far", pos=50000, end=50200),                                   # not near a target
        call(id="bnd", type="BND", pos=2050, end=2050, len=None, mate=("9", 777)),  # joins A to the insertion site
    ]
    gnomad = sv.index([{"chrom": "1", "pos": 10110, "end": 10111, "type": "INS", "len": 280, "af": 0.2}])
    rows, retro = sv.analyse(calls, targets, EXONS, gnomad, {}, {}, None, 0)
    by = {x["id"]: x for x in rows}
    assert "far" not in by
    assert list(retro) == ["A"] and {x["id"] for x in retro["A"]} == {"retro", "bnd"}
    assert by["retro"]["why"] == "retrocopy of A" and by["bnd"]["why"] == "retrocopy of A"
    assert by["inA"]["why"].startswith("support 1 < 2")
    assert by["lowq"]["why"] == "quality 20 < 50"
    assert sv.category(by["del"]) == "of interest" and by["del"]["gnomad_af"] == 0.0
    assert sv.category(by["common"]) == "common"
    assert sv.category(by["inA"]) == "not kept"
    # recurrent in the kit (2 of 3 exomes) wins over of interest; a kit of fewer than MIN_KIT exomes is ignored
    kit = sv.index([dict(call(pos=9995, end=10100, len=105), count=2)])
    rows, _ = sv.analyse(calls, targets, EXONS, gnomad, {}, {}, kit, 3)
    assert sv.category({x["id"]: x for x in rows}["del"]) == "recurrent in the kit"
    rows, _ = sv.analyse(calls, targets, EXONS, gnomad, {}, {}, kit, 2)
    assert sv.category({x["id"]: x for x in rows}["del"]) == "of interest"
    # a breakpoint in a segmental duplication: low confidence
    rows, _ = sv.analyse(calls, targets, EXONS, gnomad, {}, {"1": [[9900, 10000]]}, None, 0)
    assert sv.category({x["id"]: x for x in rows}["del"]) == "low confidence"
    # a breakpoint in a tandem repeat
    rows, _ = sv.analyse(calls, targets, EXONS, gnomad, {"1": [[10080, 10120]]}, {}, None, 0)
    assert sv.category({x["id"]: x for x in rows}["del"]) == "tandem repeat"


def test_build_and_load_kit():
    with tempfile.TemporaryDirectory() as tmp:
        a = vcf(tmp, [["chr1", 1000, "d", "N", "<DEL>", 300, "PASS", "END=1500;SVTYPE=DEL;SVLEN=-500", "GT", "0/1"]])
        os.rename(a, os.path.join(tmp, "a.vcf"))
        b = vcf(tmp, [["chr1", 1020, "d", "N", "<DEL>", 300, "PASS", "END=1530;SVTYPE=DEL;SVLEN=-510", "GT", "0/1"],
                      ["chr2", 5000, "e", "N", "<DEL>", 300, "PASS", "END=5300;SVTYPE=DEL;SVLEN=-300", "GT", "1/1"],
                      ["chr2", 9000, "s", "N", "<DEL>", 300, "PASS", "END=9020;SVTYPE=DEL;SVLEN=-20", "GT", "1/1"]])
        out = os.path.join(tmp, "kit.tsv")
        sv.build_reference(out, [os.path.join(tmp, "a.vcf"), b])
        idx, n = sv.load_kit(out)
    assert n == 2
    rows = [x for v in idx.values() for x in v]
    assert len(rows) == 2                                # the 20-bp deletion is below MIN_LEN
    assert {(x["chrom"], x["count"]) for x in rows} == {("1", 2), ("2", 1)}
    assert sv.load_kit(None) == (None, 0)


def test_main_on_test_data():
    with tempfile.TemporaryDirectory() as tmp:
        tsv, js = os.path.join(tmp, "c.tsv"), os.path.join(tmp, "s.json")
        assert sv.main(["--vcf", os.path.join(TD, "sv_manta.vcf.gz"), "--targets", os.path.join(TD, "sv_targets.bed"),
                        "--exons", os.path.join(TD, "sv_cds.bed"), "--kit-reference", os.path.join(TD, "sv_kit.tsv"),
                        "--tsv", tsv, "--json", js]) == 0
        s = json.load(open(js))
        lines = open(tsv).read().splitlines()
    assert s["kit_used"] and s["kit_exomes"] == 6
    assert s["near_targets"] == 14 and s["kept"] == 1
    [x] = s["of_interest"]
    assert x["description"] == "deletion 13:19,173,946-19,174,718, 772 bp"
    assert x["genes"] == ["TUBA3C"] and x["coding_exons"] == ["TUBA3C 1 of 5 coding exons"]
    assert x["zygosity"] == "heterozygous" and x["gnomad_sv_af"] < 0.01
    assert [r["gene"] for r in s["retrocopies"]] == ["TYRO3"] and s["retrocopies"][0]["introns_spliced"] == 12
    assert len(lines) == 15 and lines[0].split("\t")[-3:] == ["confidence", "category", "mate"]
