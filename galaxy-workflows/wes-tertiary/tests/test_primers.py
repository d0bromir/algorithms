"""Tests of the confirmation-primer tool (tools/wes_primers). The end-to-end test needs primer3_core, bwa, samtools on
the PATH and is skipped without them."""
import csv
import json
import os
import shutil
import subprocess
import sys
import tempfile

import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
TOOL = os.path.join(HERE, "..", "tools", "wes_primers")
sys.path.insert(0, TOOL)
import wes_primers as wp  # noqa: E402

DATA = os.path.join(TOOL, "test-data")


def test_products_any_combination():
    a = [("1", 100, 119, "+"), ("1", 5000, 5019, "-")]
    b = [("1", 400, 419, "-"), ("2", 10, 29, "+")]
    assert wp.products(a, b) == [("1", 100, 419)], "forward of one primer, reverse of the other, within 4 kb"
    assert ("1", 100, 5019) not in wp.products(a, b), "longer than MAX_PRODUCT"
    assert wp.products([("1", 100, 119, "+"), ("1", 300, 319, "-")], []) == [("1", 100, 319)], "one primer alone"
    assert wp.products([("1", 100, 119, "+"), ("1", 101, 120, "-")], []) == [], "overlapping sites: no product"


def test_priming_rule(monkeypatch):
    # primer 20 nt; a + site with 2 mismatches both in the last 5 bases does not prime; with one there, it does
    p = "ACGTACGTACGTACGTACGT"
    sites = {"1:1-20": "ACGTACGTACGTACGTACCA",   # 2 mismatches, both in the last 5: ignored
             "1:101-120": "ACGTACGTACGTACGTACGA",  # 1 mismatch: primes
             "1:201-220": "TCGAACGTACGTACGTACGT"}  # 2 mismatches at the 5' end: primes
    monkeypatch.setattr(wp, "faidx", lambda ref, regions: {r: sites[r] for r in regions})
    out = wp.priming_sites("ref", {p: [("1", 1, "+"), ("1", 101, "+"), ("1", 201, "+")]})
    assert [s[1] for s in out[p]] == [101, 201]
    # on the - strand the primer's 3' end is the leftmost base of the site
    monkeypatch.setattr(wp, "faidx", lambda ref, regions: {"1:1-20": wp.rc("ACGTACGTACGTACGTACCA")})
    assert wp.priming_sites("ref", {p: [("1", 1, "-")]})[p] == []


def test_homopolymer():
    assert wp.homopolymer("ACGT" + "A" * 12 + "CG") == 12 and wp.homopolymer("ACGTTTTTTTTTG") == 0


def test_findings_categories():
    rows = wp.load_findings(os.path.join(DATA, "primers_findings.tsv"))
    assert list(rows) == [("t1", 1500, "T", "C"), ("t1", 4300, "T", "C")], "clinvar_association rows are not confirmed"


@pytest.mark.skipif(not all(shutil.which(x) for x in ("primer3_core", "bwa", "samtools")), reason="needs primer3, bwa")
def test_end_to_end():
    d = tempfile.mkdtemp()
    ref = os.path.join(d, "ref.fa")
    shutil.copy(os.path.join(DATA, "primers_ref.fa"), ref)
    subprocess.run(["samtools", "faidx", ref], check=True)
    subprocess.run(["bwa", "index", ref], check=True, capture_output=True)
    tsv, js = os.path.join(d, "p.tsv"), os.path.join(d, "p.json")
    wp.main(["--findings", os.path.join(DATA, "primers_findings.tsv"), "--reference", ref, "--bwa-index", ref,
             "--tsv", tsv, "--json", js, "--html", os.path.join(d, "p.html")])
    rows = {int(r["pos"]): r for r in csv.DictReader((x for x in open(tsv) if not x.startswith("##")), delimiter="\t")}
    assert rows[1500]["status"] == "designed" and rows[4300]["status"] == "no_unique_pair"
    r = rows[1500]
    s, e = map(int, r["amplicon"].split(":")[1].split("-"))
    assert s + len(r["left_primer"]) - 1 + wp.MARGIN <= 1500 <= e - len(r["right_primer"]) + 1 - wp.MARGIN
    assert 250 <= int(r["product_bp"]) <= 700 and int(r["variant_from_left"]) >= wp.MARGIN
    seq = "".join(open(ref).read().split(">t2")[0].split("\n")[1:])
    assert seq[s - 1:s - 1 + len(r["left_primer"])] == r["left_primer"], "left primer reads the + strand at its start"
    assert wp.rc(seq[e - len(r["right_primer"]):e]) == r["right_primer"]
    assert json.load(open(js))["designed"] == 1
