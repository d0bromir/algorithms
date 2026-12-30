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


def test_pileup_reads():
    assert unread.pileup_reads("^]A$a,.+2ACg-1NT*^+C") == [("A", "", False), ("A", "", True), (",", "", True), (".", "+AC", False), ("G", "-N", True), ("T", "", False), ("*", "", False), ("C", "", False)]
    assert unread.changed(5, "ACG", "ATG") == [6] and unread.changed(5, "ACG", "A") == [6, 7] and unread.changed(5, "A", "ACC") == [5]


def test_allele_table(tmp_path):
    t = tmp_path / "t.tsv"
    t.write_text("#gene\tchrom\tpos\tstars\tvariation_id\tname\tref\talt\nA\t1\t101\t1\t5\tc.1del\tGT\tG\n"
                 "B\t1\t101\t1\t5\tc.1del\tGT\tG\n covers 9 genes\t1\t7\t1\t6\tx\tA\tC\nA\t1\t9\t2\t7\tc.2A>C\tA\tC\n")
    assert unread.load_alleles(t) == {("1", 100, "GT", "G"): (["A", "B"], 1, "5", "c.1del"), ("1", 9, "A", "C"): (["A"], 2, "7", "c.2A>C")}
    assert unread.load(t, {"A"})["A"][0] == S("1", 101, 1, "5", "c.1del"), "the older reader's columns are unchanged"
    t.write_text("#gene\tchrom\tpos\tstars\tvariation_id\tname\nA\t1\t101\t1\t5\tc.1del\n")
    assert unread.load_alleles(t) == {}, "a table built before 0.71 has no alleles"


def _bam(d, reads, flags=None):
    sam = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:1000\n" + "".join(
        f"r{i}\t{flags[i] if flags else 0}\tchr1\t101\t60\t{cig}\t*\t0\t0\t{seq}\t{'I' * len(seq)}\n" for i, (cig, seq) in enumerate(reads))
    bam = os.path.join(d, "a.bam")
    subprocess.run(["samtools", "view", "-b", "-o", bam, "-"], input=sam, text=True, check=True)
    subprocess.run(["samtools", "index", bam], check=True)
    return bam


def test_known_alleles_in_reads(tmp_path):
    """exact allele only; at least 2 reads and 20 %; nothing where a call covers the bases (skipped without samtools)"""
    import shutil
    import pytest
    if not shutil.which("samtools"):
        pytest.skip("samtools not installed")
    ref = "ACGTACGTACGT"
    bam = _bam(tmp_path, [("12M", ref)] * 4 + [("12M", "ACTTACGTACGT")] * 2 + [("5M2D5M", "ACGTATACGT")] * 2 + [("5M2I7M", "ACGTAGGCGTACGT")] * 1
               + [("12M", "ACGTACGTTCGT")] * 1)
    snv, dele, one, other, ins, mnv = (("1", 103, "G", "T"), ("1", 105, "ACG", "A"), ("1", 109, "A", "T"), ("1", 103, "G", "C"),
                                       ("1", 105, "A", "AGG"), ("1", 102, "CG", "TT"))
    n = unread.allele_reads(bam, [snv, dele, one, other, ins, mnv], "chr")
    assert n == {snv: (2, 10, 0), dele: (2, 10, 0), one: (1, 10, 0), other: (0, 10, 0), ins: (1, 10, 0), mnv: (0, 10, 0)}
    a = [snv, dele, one, other, ins, mnv]
    assert {x[0] for x in unread.uncalled(a, [], bam, "chr")[0]} == {snv, dele}
    assert {x[0] for x in unread.uncalled(a, [("1", 103, "G", "T")], bam, "chr")[0]} == {dele}, "called already"
    assert {x[0] for x in unread.uncalled(a, [("1", 102, "CGT", "CTT")], bam, "chr")[0]} == {dele}, "called as part of a longer change"


def test_one_strand(tmp_path):
    """An allele on one strand only is left out if 3 reads of the other strand lack it (skipped without samtools)"""
    import shutil
    import pytest
    if not shutil.which("samtools"):
        pytest.skip("samtools not installed")
    ref, snv, dele = "ACGTACGTACGT", ("12M", "ACTTACGTACGT"), ("5M2D5M", "ACGTATACGT")
    S1, D1 = ("1", 103, "G", "T"), ("1", 105, "ACG", "A")
    for other, both, want in ((3, False, set()), (2, False, {S1, D1}), (3, True, {S1, D1})):
        reads = [(0, *snv)] * 2 + [(0, *dele)] * 2 + [(0, "12M", ref)] + [(16, "12M", ref)] * other + ([(16, *snv), (16, *dele)] if both else [])
        if not both:  # only the reads without either allele are on the other strand
            assert {f for f, _c, s in reads if s != ref} == {0}
        bam = _bam(tmp_path, [r[1:] for r in reads], [r[0] for r in reads])
        found, left = unread.uncalled([S1, D1], [], bam, "chr")
        assert {x[0] for x in found} == want and left == 2 - len(want)


def test_overlapping_mates(tmp_path):
    """A pair counts once: the better base decides, an insertion counts if either mate shows it (skipped without samtools)"""
    import shutil
    import pytest
    if not shutil.which("samtools"):
        pytest.skip("samtools not installed")
    rows = [("a", 99, "12M", "ACGTACGTACGT", "I" * 12), ("a", 147, "5M2I7M", "ACGTAGGCGTACGT", "I" * 14),
            ("b", 99, "12M", "ACTTACGTACGT", "I" * 12), ("b", 147, "12M", "ACGTACGTACGT", "5" * 12),
            ("c", 99, "12M", "ACGTACGTACGT", "I" * 12), ("c", 147, "12M", "ACTTACGTACGT", "5" * 12)]
    sam = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:1000\n" + "".join(
        f"{n}\t{f}\tchr1\t101\t60\t{cig}\t=\t101\t0\t{seq}\t{q}\n" for n, f, cig, seq, q in rows)
    bam = str(tmp_path / "a.bam")
    subprocess.run(["samtools", "view", "-b", "-o", bam, "-"], input=sam, text=True, check=True)
    subprocess.run(["samtools", "index", bam], check=True)
    ins, snv = ("1", 105, "A", "AGG"), ("1", 103, "G", "T")
    assert unread.allele_reads(bam, [ins, snv], "chr") == {ins: (1, 3, 3), snv: (1, 3, 0)}


def test_seen_section(monkeypatch, tmp_path):
    """The row, the note on inheritance and copies, and the statement in the summary"""
    t = tmp_path / "t.tsv"
    t.write_text("#h\nCFTR\t7\t117559592\t3\t7105\tc.1521_1523del (p.Phe508del)\tTCTT\tT\nSTRC\t15\t9\t1\t8\tc.1A>C\tA\tC\n")
    monkeypatch.setattr(unread, "uncalled", lambda known, called, bam, prefix: ([(x, 3, 8) for x in known], 4))
    R = rep.Report()
    rep.seen_uncalled_section(R, str(t), "x.bam", "", [], lambda g: {"AR"})
    assert [r[2][:2] for r in R.rows] == [("CFTR", "7:117559591 TCTT>T, 3 of 8 reads"), ("STRC", "15:9 A>C, 3 of 8 reads")]
    assert "inheritance AR" in R.rows[0][2][2] and "near-identical copy" in R.rows[1][2][2] and "not calls" in "".join(R.parts) and "Left out: 4 seen" in "".join(R.parts)
    txt = " ".join(st.text for _h, sts in rep.plain_sections(R, {"sex": "female", "traits": None}) for st in sts)
    assert "CFTR c.1521_1523del (p.Phe508del), 3 of 8 reads" in txt and "only makes a carrier" in txt
