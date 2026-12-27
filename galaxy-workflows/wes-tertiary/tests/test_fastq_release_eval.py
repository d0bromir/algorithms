"""tests/fastq_release_eval.py on made-up reports and calls."""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import fastq_release_eval as e

HEAD = ["category", "gene", "chrom", "pos", "ref", "alt", "genotype", "note", "acmg_class", "acmg_codes"]


def write(p, *rs):
    p.write_text("\n".join("\t".join(r) for r in [HEAD, *rs]) + "\n", encoding="utf-8"); return str(p)


def test_findings(tmp_path):
    same = ["candidate", "G", "1", "5", "A", "T", "0/1", "", "LP", "PVS1"]
    a = write(tmp_path / "a", same, ["candidate", "H", "2", "7", "C", "G", "0/1", "", "VUS", "PM2"], ["candidate", "K", "3", "9", "C", "G", "1/1", "", "LP", "PVS1"])
    b = write(tmp_path / "b", same[:6] + ["1|0"] + same[7:], ["candidate", "H", "2", "7", "C", "G", "0/1", "", "VUS", ""], ["candidate", "K", "3", "9", "C", "G", "0/1", "", "LP", "PVS1"])
    assert e.findings(a, b) == (2, 1), "phase does not matter; another genotype is not compared"


def test_calls(tmp_path):
    p, q = tmp_path / "n.vcf", tmp_path / "o.vcf"
    line = lambda pos, gt: f"1\t{pos}\t.\tA\tT\t9\t.\t.\tGT:DP\t{gt}:8\n"
    p.write_text("#x\n" + line(1, "0/1") + line(2, "1/1")); q.write_text("#x\n" + line(1, "0/1") + line(2, "0/1") + line(3, "0/1"))
    assert e.compare_calls(str(p), str(q)) == 1
