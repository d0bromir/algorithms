"""Known disease variants at positions the exome could not read (ROADMAP item 62)."""
import csv
import gzip
import os
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
TOOL = os.path.join(HERE, "..", "tools", "wes_clinical_report")
sys.path[:0] = [TOOL, os.path.join(HERE, "..", "data")]
import build_clinvar_sites as b  # noqa: E402
import unread  # noqa: E402
import wes_clinical_report as rep  # noqa: E402

DATA = os.path.join(TOOL, "test-data")
S = unread.Site


def test_table():
    """P/LP with a star, short, on GRCh38 only; indels at the first changed base; every gene of the row"""
    head = ["VariationID", "Assembly", "ClinicalSignificance", "ReviewStatus", "ReferenceAlleleVCF", "AlternateAlleleVCF",
            "PositionVCF", "Chromosome", "GeneSymbol", "Name"]
    one = "criteria provided, single submitter"
    recs = [["1", "GRCh38", "Pathogenic", one, "A", "G", "100", "1", "G1", "NM_1.2(G1):c.5A>G (p.Lys2Arg)"],
            ["2", "GRCh38", "Likely pathogenic", "reviewed by expert panel", "CAG", "C", "200", "1", "G1;G2", "NM_1.2(G1):c.7_8del"],
            ["8", "GRCh38", "Pathogenic", one, "A", "T", "300", "1", "G2", "Single allele"],
            ["3", "GRCh37", "Pathogenic", one, "A", "G", "100", "1", "G1", "x"],
            ["4", "GRCh38", "Pathogenic", "no assertion criteria provided", "A", "G", "101", "1", "G1", "x"],
            ["5", "GRCh38", "Conflicting classifications of pathogenicity", one, "A", "G", "102", "1", "G1", "x"],
            ["6", "GRCh38", "Pathogenic", one, "A" * 60, "A", "103", "1", "G1", "x"],
            ["7", "GRCh38", "Benign", one, "A", "G", "104", "1", "G1", "x"]]
    d = tempfile.mkdtemp()
    src, dst = os.path.join(d, "s.gz"), os.path.join(d, "t.gz")
    with gzip.open(src, "wt") as f:
        f.write("#" + "\n".join("\t".join(r) for r in [head] + recs) + "\n")
    b.main(src, dst)
    assert unread.load(dst, {"G1", "G2"}) == {
        "G1": [S("1", 100, 1, "1", "c.5A>G (p.Lys2Arg)"), S("1", 201, 3, "2", "c.7_8del")], 
        "G2": [S("1", 201, 3, "2", "c.7_8del"), S("1", 300, 1, "8", "1:300 A>T")]}
    assert unread.load(dst, {"G2"}).keys() == {"G2"} and unread.load(None, {"G1"}) == {}


def test_far_and_summary():
    assert [unread.far_from_exon(n) for n in ("c.100+21A>G", "c.100+20A>G", "c.*5-300del", "c.7A>G (p.Lys3Arg)")] == [True, False, True, False]
    sites = {"A": [S("1", 1, 1, "1", "c.1A>G"), S("1", 2, 3, "2", "c.2A>G"), S("1", 3, 4, "3", "c.9+99A>G")], "B": [S("1", 9, 2, "4", "c.4A>G")]}
    rows = unread.summary(sites, {("1", 1): 9, ("1", 2): 0, ("1", 3): 0, ("1", 9): 10})
    assert [r[:4] for r in rows] == [("A", 3, 3, 1)], "9 reads are too few, 10 are enough"
    assert [s.vid for s in rows[0][4]] == ["2", "1", "3"], "best established first, far from the exons last"


def test_report(monkeypatch):
    """The section, its table rows and the summary statement; without reads it says that nothing was assessed."""
    d = tempfile.mkdtemp()
    t = os.path.join(d, "sites.tsv")
    with open(t, "w") as f:
        f.write("#gene\tchrom\tpos\tstars\tvariation_id\tname\nBRCA2\t13\t32340301\t3\t9\tc.5946del\nBRCA2\t13\t32340400\t1\t8\tc.6045A>T\n"
                "BRCA2\t13\t32341000\t2\t7\tc.6200+90A>T\nNOTHERE\t1\t5\t1\t6\tc.1A>T\n")
    depth = {32340301: 3, 32340400: 40, 32341000: 0}
    monkeypatch.setattr(unread, "depths", lambda bam, pos, prefix: {p: depth[p[1]] for p in pos})
    R = rep.Report()
    rep.unread_section(R, {"BRCA2": "ACMG secondary findings"}, t, "x.bam", "")
    assert R.unread[:2] == (3, 2) and [r[0] for r in R.rows] == ["unread_known_variants"]
    assert R.rows[0][2] == ("BRCA2", "2 of 3 known disease variants not read", "1 far from an exon; c.5946del; c.6200+90A>T")
    assert "2 of 3" in "".join(R.parts) and "a negative result does not cover" in "".join(R.parts)
    html, tsv, txt = (os.path.join(d, x) for x in ("r.html", "r.tsv", "s.txt"))
    rep.main(["--vcf", os.path.join(DATA, "annotated.vcf"), "--clinvar-sites", t, "--html", html, "--tsv", tsv, "--summary-txt", txt])
    assert "Not assessed: the aligned reads were not given" in open(html).read()
    assert not [r for r in csv.DictReader(open(tsv), delimiter="\t") if r["category"] == "unread_known_variants"]


def test_depths_on_reads():
    """samtools path on a small BAM: duplicates and low MAPQ do not count (skipped without samtools)"""
    import shutil
    import pytest
    if not shutil.which("samtools"):
        pytest.skip("samtools not installed")
    d = tempfile.mkdtemp()
    sam = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:1000\n" + "".join(
        f"r{i}\t{flag}\tchr1\t101\t{mq}\t10M\t*\t0\t0\tACGTACGTAC\t{'I' * 10}\n" for i, (flag, mq) in
        enumerate([(0, 60)] * 3 + [(1024, 60)] * 2 + [(0, 5)] * 4))
    bam = os.path.join(d, "a.bam")
    subprocess.run(["samtools", "view", "-b", "-o", bam, "-"], input=sam, text=True, check=True)
    subprocess.run(["samtools", "index", bam], check=True)
    assert unread.depths(bam, {("1", 105), ("1", 110), ("1", 111)}, "chr") == {("1", 105): 3, ("1", 110): 3, ("1", 111): 0}
