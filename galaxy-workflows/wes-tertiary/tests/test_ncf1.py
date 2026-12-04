import importlib.util
import json
import os
import random
import shutil
import subprocess
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
TOOL = os.path.join(HERE, "..", "tools", "wes_ncf1", "wes_ncf1.py")
spec = importlib.util.spec_from_file_location("wes_ncf1", TOOL)
ncf1 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(ncf1)
BLOCK = ncf1.load_block()
EXONS = ncf1.load_exons()
SITES = ncf1.load_sites()
TD = os.path.join(HERE, "..", "tools", "wes_ncf1", "test-data")


def test_data_files():
    assert len(BLOCK) == ncf1.GENE_LOCUS[1] - ncf1.GENE_LOCUS[0] + 1
    assert len(EXONS) == 11 and EXONS[0][0] == "exon 1"
    s = EXONS[0][1] - ncf1.BLOCK_START
    assert BLOCK[s:s + 3] == "ATG"                       # plus strand: exon 1 is the leftmost
    for x in SITES:
        # anchors are block bases; the alleles are what lies strictly between them
        assert BLOCK[x["left"] - ncf1.BLOCK_START + 1:x["right"] - ncf1.BLOCK_START] == x["gene"]
        assert x["gene"] not in x["pseudo"]
    d = ncf1.disease_site(SITES)
    # the GT deletion, widened over the GTGT repeat so that any placement of the gap gives the same sequence
    assert d["exon"] == "exon 2" and d["gene"] == "GTGT" and d["pseudo"] == ["GT"]
    assert d["copies"] == "NCF1C,NCF1B"
    assert sum(1 for x in SITES if x["name"]) == 1


def test_ref_to_query():
    m = ncf1.ref_to_query(100, "5S10M2D10M3I5M", [100, 109, 110, 112, 122, 125])
    assert m == {100: 5, 109: 14, 112: 15, 122: 28, 125: 31}


def read(name, pos0, seq):
    return f"{name}\t0\tNCF1_block\t{pos0 + 1}\t60\t{len(seq)}M\t*\t0\t0\t{seq}\t*"


def test_pileup_gap_placement():
    """a read with the GT deleted at either end of the repeat gives the pseudogene's sequence"""
    d = ncf1.disease_site(SITES)
    a = d["left"] - ncf1.BLOCK_START
    left, right = BLOCK[a - 30:a + 1], BLOCK[a + 5:a + 35]
    gt = left + "GTGT" + right
    assert len(left) == 31 and len(right) == 30
    sam = "\n".join([read("g1", a - 30, gt),
                     f"p1\t0\tNCF1_block\t{a - 29}\t60\t31M2D32M\t*\t0\t0\t{left}GT{right}\t*",       # gap at the left
                     f"p2\t0\tNCF1_block\t{a - 29}\t60\t33M2D30M\t*\t0\t0\t{left}GT{right}\t*",       # gap at the right
                     f"p2\t0\tNCF1_block\t{a - 29}\t60\t33M2D30M\t*\t0\t0\t{left}GT{right}\t*"])      # its mate
    p = ncf1.pileup(sam, EXONS, SITES)
    assert p["sites"][d["id"]] == [1, 2, 0]


def measured(gt=2, per_copy=50.0, rng=None):
    """a person's counts: `gt` copies with the GT of 6 NCF1-like copies"""
    rng = rng or random.Random(1)
    sites = {x["id"]: [max(0, round(rng.gauss(per_copy * gt, 2))), max(0, round(rng.gauss(per_copy * (6 - gt), 8))),
                       0] for x in SITES}
    return {"sites": sites, "exons": {}, "norm": 50.0, "reads": 0}


def test_copies_against_kit():
    rng = random.Random(3)
    kit = ncf1.reference_from([measured(rng=rng) for _ in range(30)])
    assert kit["n"] == 30 and 0.28 < kit["share"] < 0.38
    normal = ncf1.estimates(measured(rng=rng), kit)
    assert 1.7 < normal["depth"] < 2.3 and 1.7 < normal["share_copies"] < 2.3
    assert ncf1.call(normal, "mean", 1.5, 0.5, 2.5, 20) == "2"
    assert ncf1.call(ncf1.estimates(measured(gt=1, rng=rng), kit), "mean", 1.5, 0.5, 2.5, 20) == "1"
    assert ncf1.call(ncf1.estimates(measured(gt=0, rng=rng), kit), "share", 1.5, 0.5, 2.5, 20) == "0"
    assert ncf1.call(ncf1.estimates(measured(gt=3, per_copy=60, rng=rng), kit), "mean", 1.5, 0.5, 2.5, 20) == "3+"
    assert ncf1.call(dict(normal, pairs=10), "mean", 1.5, 0.5, 2.5, 20) is None     # too few pairs


def test_kit_roundtrip():
    rng = random.Random(5)
    kit = ncf1.reference_from([measured(rng=rng) for _ in range(6)])
    with tempfile.TemporaryDirectory() as d:
        p = os.path.join(d, "kit.tsv")
        ncf1.write_kit(p, kit)
        back = ncf1.load_kit(p)
    assert back["n"] == 6 and set(back["site"]) == set(kit["site"])
    k = next(iter(kit["site"]))
    assert abs(back["site"][k] - kit["site"][k]) < 1e-3 and abs(back["share"] - kit["share"]) < 1e-3


def test_on_reads():
    """the shipped HG001 slice, if samtools and minimap2 are installed"""
    if not (shutil.which("samtools") and shutil.which("minimap2")):
        return
    with tempfile.TemporaryDirectory() as d:
        out = os.path.join(d, "s.json")
        bam = os.path.join(d, "s.bam")
        shutil.copy(os.path.join(TD, "ncf1.bam"), bam)
        subprocess.run(["samtools", "index", bam], check=True)
        subprocess.run(["python3", TOOL, "--bam", bam, "--kit-reference", os.path.join(TD, "ncf1_kit.tsv"),
                        "--tsv", os.path.join(d, "s.tsv"), "--json", out], check=True, capture_output=True)
        s = json.load(open(out))
        rows = open(os.path.join(d, "s.tsv")).read().splitlines()
    assert s["calibrated"] and s["kit_exomes"] == 6 and not s["gt_copies"]["assessed"]
    assert "kit reference of 6 exomes" in s["status"]
    g = s["gt_copies"]
    assert g["pairs"] >= 30 and g["gt_pairs"] > 0 and g["mean"] is not None    # HG001: about 1.1 against this kit
    assert len(rows) == 1 + len(SITES)


def test_needed_pairs():
    # the binomial floor at a cut-off of 1.4: about 120 read pairs at a kit share of 0.44, about 170 at 1/3
    assert 115 < ncf1.needed_pairs(0.44) < 130 and 160 < ncf1.needed_pairs(1 / 3) < 180
    assert ncf1.needed_pairs(0) == 0
    est = {"pairs": 60, "share_copies": 1.2, "kit_share": 0.44}
    assert ncf1.call(est, "share", 1.5, 0.5, 2.5, 10) is None                  # 60 pairs: too noisy to call
    assert ncf1.call(dict(est, pairs=150), "share", 1.5, 0.5, 2.5, 10) == "1"
