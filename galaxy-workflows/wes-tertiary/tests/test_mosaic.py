#!/usr/bin/env python3
"""Tests of the mosaic tool (tools/wes_mosaic) without bcftools: error test, homopolymers, genes, panel of normals."""
import importlib.util
import math
import os
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))


def load(name, *path):
    spec = importlib.util.spec_from_file_location(name, os.path.join(HERE, "..", *path))
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


mos = load("wes_mosaic", "tools", "wes_mosaic", "wes_mosaic.py")
pon = load("build_mosaic_pon", "data", "build_mosaic_pon.py")


def test_binomial():
    assert mos.binom_sf(0, 10, 0.01) == 1.0
    assert math.isclose(mos.binom_sf(1, 10, 0.1), 1 - 0.9 ** 10, rel_tol=1e-9)
    assert mos.binom_sf(6, 60, 0.002) < 1e-6 < mos.binom_sf(3, 60, 0.002), "6 of 60 reads: not an error; 3: maybe"
    assert mos.binom_sf(43, 191, 0.002) < 1e-60


def test_homopolymer():
    assert mos.homopolymer("ACGTAAAAAAGTC", 4) == 6
    assert mos.homopolymer("ACGTCAAAAAAGT", 4) == 6, "a run next to the position counts"
    assert mos.homopolymer("ACGTACGTACG", 5) == 1


def test_gene_at():
    d = tempfile.mkdtemp()
    bed = os.path.join(d, "cds.bed")
    with open(bed, "w") as f:
        f.write("1\t1000\t1100\tGENEA\n1\t5000\t5200\tGENEB\n2\t100\t200\tGENEC\n")
    idx = mos.gene_index(bed)
    assert mos.gene_at(idx, "1", 1050) == "GENEA"
    assert mos.gene_at(idx, "1", 1140) == "GENEA", "within 50 bp: splice region"
    assert mos.gene_at(idx, "1", 3000) == ""
    assert mos.gene_at(idx, "2", 150) == "GENEC" and mos.gene_at(idx, "3", 150) == ""


def test_panel_of_normals():
    d = tempfile.mkdtemp()
    scans = []
    for i, sites in enumerate([[("1", 10), ("1", 20)], [("1", 10), ("2", 5)], [("1", 10), ("2", 5), ("3", 7)]]):
        p = os.path.join(d, f"s{i}.tsv")
        with open(p, "w") as f:
            f.write("chrom\tpos\tref\talt\n" + "".join(f"{c}\t{x}\tA\tG\n" for c, x in sites))
        scans.append(p)
    out = os.path.join(d, "pon.vcf")
    pon.main(["--min-samples", "2", out] + scans)
    body = [line.split("\t") for line in open(out) if not line.startswith("#")]
    assert [(t[0], t[1], t[7].strip()) for t in body] == [("1", "10", "PON_N=3"), ("2", "5", "PON_N=2")]
    got = mos.load_germline(out)
    assert {("1", 10), ("2", 5)} <= got and ("1", 20) not in got, "the tool reads the panel like a VCF"
    assert ("chr1", 10) in got, "and matches either chromosome naming"
    # another panel merged in (chr names normalised), scans' counts kept where both have the site
    giab = os.path.join(d, "giab.vcf")
    with open(giab, "w") as f:
        f.write("##fileformat=VCFv4.2\n#CHROM\tPOS\n1\t10\t.\nchr4\t9\t.\n")
    pon.main(["--min-samples", "2", "--add", giab, out] + scans)
    body = [line.split("\t") for line in open(out) if not line.startswith("#")]
    assert [(t[0], t[1], t[7].strip()) for t in body] == [("1", "10", "PON_N=3"), ("2", "5", "PON_N=2"),
                                                           ("4", "9", "PON_N=.")]


def test_chromosome_names():
    d = tempfile.mkdtemp()
    p = os.path.join(d, "g.vcf")
    with open(p, "w") as f:
        f.write("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\n" "chr7\t100\t.\tA\tG\nchrM\t50\t.\tC\tT\nX\t9\t.\tG\tA\n")
    got = mos.load_germline(p)
    assert {("7", 100), ("chr7", 100), ("MT", 50), ("chrM", 50), ("X", 9), ("chrX", 9)} <= got


def test_lookup_clinvar_and_scores():
    """ClinVar and missense scores at the call's allele (bcftools; skipped without it)."""
    import shutil
    if not shutil.which("bcftools"):
        return
    td = os.path.join(HERE, "..", "tools", "wes_mosaic", "test-data")
    work = tempfile.mkdtemp()
    rows = [["t", 1001, "C", "A"], ["t", 1001, "C", "T"]]
    cv = mos.lookup(os.path.join(td, "mosaic_clinvar.vcf.gz"), rows, work, ["CLNSIG", "CLNREVSTAT"], "cv")
    assert cv == {("t", 1001, "C", "A"): ["Pathogenic", "criteria_provided,_multiple_submitters,_no_conflicts"]}
    ms = mos.lookup(os.path.join(td, "mosaic_missense.bcf"), rows, work, ["AM_score", "REVEL", "CADD"], "ms")
    assert ms[("t", 1001, "C", "A")] == ["0.9871", "0.912", ""], "first ALT; a field the file lacks stays empty"
    assert ("t", 1001, "C", "T") not in ms


def test_repeat_run():
    # one A deleted from AAAAA: the run of the unit A after the anchor
    assert mos.repeat_run("AAAAAGC", "CA", "C") == 5
    # CAG inserted before CAGCAG: 6 bases of CAG repeat
    assert mos.repeat_run("CAGCAGTT", "T", "TCAG") == 6
    # unit of an insertion of ATAT is AT
    assert mos.repeat_run("ATATATG", "G", "GATAT") == 6
    # no repeat: run of 0 when the next base differs
    assert mos.repeat_run("GGGG", "TA", "T") == 0
