"""Tests of the comparison of two runs (index_eval.py)."""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import index_eval as ie  # noqa: E402


def test_digest_sees_order_and_content():
    a = ie.digest([b"r1\t0\n", b"r2\t0\n"])
    assert a == ie.digest([b"r1\t0\n", b"r2\t0\n"]) and a[0] == 2
    assert a != ie.digest([b"r2\t0\n", b"r1\t0\n"]) and a != ie.digest([b"r1\t0\n", b"r2\t16\n"])


def test_rows_steps_and_records(tmp_path):
    assert ie.rows_differing(["a", "a", "b"], ["a", "b", "c"]) == (["a"], ["c"])
    p = tmp_path / "s.tsv"
    p.write_text("step\tstate\tseconds\tjob\nmapping\tok\t4585\tx\nfastqc\tok\t10\ty\nfastqc\terror\t12\tz\n")
    assert ie.steps(p) == ({"mapping": 4585, "fastqc": 12}, ["ok", "ok", "error"])
    v = tmp_path / "v.vcf"
    v.write_bytes(b"##date=1\n#CHROM\n1\t5\n")
    assert ie.vcf_records(v) == [b"1\t5\n"]
