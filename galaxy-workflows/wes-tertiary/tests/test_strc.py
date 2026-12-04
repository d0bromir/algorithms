import importlib.util
import json
import os
import random
import shutil
import subprocess
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
TOOL = os.path.join(HERE, "..", "tools", "wes_strc", "wes_strc.py")
spec = importlib.util.spec_from_file_location("wes_strc", TOOL)
strc = importlib.util.module_from_spec(spec)
spec.loader.exec_module(strc)
BLOCK = strc.load_block()
EXONS = strc.load_exons()
PSV = strc.load_psv()
TD = os.path.join(HERE, "..", "tools", "wes_strc", "test-data")
COMP = str.maketrans("ACGT", "TGCA")


def test_data_files():
    assert len(BLOCK) == strc.GENE_LOCUS[1] - strc.GENE_LOCUS[0] + 1
    for gene, n in (("STRC", 29), ("CATSPER2", 11)):
        ex = [e for e in EXONS if e[0] == gene]
        assert len(ex) == n and ex[0][1] == "exon 1"
        # minus strand: exon 1 is the rightmost and ends with the start codon (reverse complement of CAT)
        e = ex[0][3] - strc.BLOCK_START
        assert BLOCK[e - 2:e + 1][::-1].translate(COMP) == "ATG"
        assert ex[0][2] > ex[-1][2]
    # every differing site is a single base inside a coding exon +- 20 bp, with the block's base as the gene's
    assert sum(1 for x in PSV if x[0] == "STRC") == 37 and sum(1 for x in PSV if x[0] == "CATSPER2") == 51
    for gene, ex, p, g, q in PSV:
        assert BLOCK[p - strc.BLOCK_START] == g and g != q
        s, e = next((s, e) for ge, n, s, e in EXONS if ge == gene and n == ex)
        assert s - strc.SPLICE <= p <= e + strc.SPLICE
    # STRC's differing sites gather in exons 23-26
    assert sum(1 for x in PSV if x[0] == "STRC" and x[1] in ("exon 23", "exon 24", "exon 25", "exon 26")) >= 20


def test_read_bases():
    bases, (a, b) = strc.read_bases(100, "5S10M2D10M3I5M", "N" * 5 + "A" * 10 + "C" * 10 + "GGG" + "T" * 5, None)
    assert (a, b) == (100, 126)
    assert bases[100] == "A" and bases[109] == "A" and 110 not in bases and bases[112] == "C" and bases[122] == "T"


def measured(copies=2, conv=0, per_copy=10.0, rng=None):
    """a person's counts: `copies` intact STRC/CATSPER2 copies (2 pseudogene copies), `conv` of them converted"""
    rng = rng or random.Random(1)
    sites = {}
    for gene, _ex, p, g, q in PSV:
        gene_c = copies - (conv if gene == "STRC" else 0)
        ps_c = 2 + (conv if gene == "STRC" else 0)
        sites[f"{p}:{g}:{q}"] = [max(0, round(rng.gauss(per_copy * gene_c, 2))),
                                 max(0, round(rng.gauss(per_copy * ps_c * 0.7, 2))), 0]
    ex = {f"{ge} {n}": round(per_copy * (copies + 2) * (e - s + 1) / 100) for ge, n, s, e in EXONS}
    return {"sites": sites, "exons": ex, "norm": 50.0, "reads": 0}


def test_copies_against_kit():
    rng = random.Random(3)
    kit = strc.reference_from([measured(rng=rng) for _ in range(30)])
    assert kit["n"] == 30 and 0.4 < kit["share"]["STRC"] < 0.7
    normal = strc.estimates(measured(rng=rng), kit)
    assert 1.8 < normal["STRC"]["depth"] < 2.2 and 1.8 < normal["STRC"]["share_copies"] < 2.2
    assert strc.call(normal["STRC"], "mean", 1.5, 0.5, 2.5, 40) == "2"
    one = strc.estimates(measured(copies=1, rng=rng), kit)
    assert strc.call(one["STRC"], "depth", 1.5, 0.5, 2.5, 40) == "1"
    assert strc.call(one["CATSPER2"], "depth", 1.5, 0.5, 2.5, 40) == "1"
    none = strc.estimates(measured(copies=0, rng=rng), kit)
    assert strc.call(none["STRC"], "mean", 1.5, 0.5, 2.5, 40) == "0"
    conv = strc.estimates(measured(conv=1, rng=rng), kit)
    assert strc.call(conv["STRC"], "share", 1.5, 0.5, 2.5, 40) == "1"
    assert strc.call(conv["CATSPER2"], "share", 1.5, 0.5, 2.5, 40) == "2"
    assert strc.call(dict(normal["STRC"], pairs=10), "mean", 1.5, 0.5, 2.5, 40) is None   # too few pairs


def test_kit_roundtrip():
    rng = random.Random(5)
    kit = strc.reference_from([measured(rng=rng) for _ in range(6)])
    with tempfile.TemporaryDirectory() as d:
        p = os.path.join(d, "kit.tsv")
        strc.write_kit(p, kit)
        back = strc.load_kit(p)
    assert back["n"] == 6 and set(back["sites"]) == set(kit["sites"])
    k = next(iter(kit["sites"]))
    assert abs(back["sites"][k][0] - kit["sites"][k][0]) < 1e-3
    assert abs(back["share"]["STRC"] - kit["share"]["STRC"]) < 1e-3


def test_on_reads():
    """the shipped HG001 slice, if samtools and minimap2 are installed"""
    if not (shutil.which("samtools") and shutil.which("minimap2")):
        return
    with tempfile.TemporaryDirectory() as d:
        out = os.path.join(d, "s.json")
        bam = os.path.join(d, "s.bam")
        shutil.copy(os.path.join(TD, "strc.bam"), bam)
        subprocess.run(["samtools", "index", bam], check=True)
        subprocess.run(["python3", TOOL, "--bam", bam, "--kit-reference", os.path.join(TD, "strc_kit.tsv"),
                        "--tsv", os.path.join(d, "s.tsv"), "--json", out], check=True, capture_output=True)
        s = json.load(open(out))
        rows = open(os.path.join(d, "s.tsv")).read().splitlines()
    assert s["calibrated"] and s["kit_exomes"] == 6 and not s["genes"]["STRC"]["assessed"]
    assert "kit reference of 6 exomes" in s["status"]
    st = s["genes"]["STRC"]
    assert st["pairs"] > 1000 and 1.6 < st["depth"] < 2.4 and 1.6 < st["mean"] < 2.4
    assert len(rows) == 1 + len(PSV)
