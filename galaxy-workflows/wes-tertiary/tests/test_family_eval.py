"""tests/family_eval.py on made-up calls."""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import family_eval as fe  # noqa: E402


def test_trim():
    assert fe.trim(10, "CATCT", "CA") == (11, "ATCT", "A")
    assert fe.trim(10, "GAC", "GTC") == (11, "A", "T")


def test_genotypes(tmp_path):
    p = tmp_path / "x.vcf"
    p.write_text("##x\n1\t75761161\t.\tA\tC,G\t9\t.\t.\tGT:DP\t2|2:30\n12\t49052961\t.\tG\tA\t9\t.\t.\tGT\t0/1\n7\t117642566\t.\tG\tA\t9\t.\t.\tGT\t0/0\n")
    g = fe.genotypes(str(p))
    assert [g[k] for k in fe.PLANTED] == ["0/1", "0/0", "0/0", "1/1"]


def test_rank():
    r = {"category": "ranked_gene", "gene": "G", "hgvs_c": "rank 2"}
    assert fe.rank([r], "G") == 2 and fe.rank([r], "H") is None
