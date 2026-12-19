"""noisy_repeat_filter.py: which noisy sites overlap a reference repeat"""
import io
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "data"))
import noisy_repeat_filter as F  # noqa: E402


def test_repeats_and_filter(tmp_path, monkeypatch, capsys):
    #        1234567890123456789012345678901234567890
    seq = ("ACGTCAGT" + "A" * 9 + "CGTCAG" + "CA" * 6 + "GTCAGTCTGA" + "ACGGTCATGC" * 3)
    fa = tmp_path / "r.fa"
    fa.write_text(">c\n" + "\n".join(seq[i:i + 20] for i in range(0, len(seq), 20)) + "\n")
    (tmp_path / "r.fa.fai").write_text(f"c\t{len(seq)}\t3\t20\t21\n")
    idx = F.fai(str(fa))
    with open(fa, "rb") as fh:
        got, start = F.fetch(fh, idx, "c", 5, 30)
    assert got == seq[4:30] and start == 5
    assert F.in_repeat(seq, 1, 12, 12, 8, 12)          # inside the 9-A homopolymer
    assert not F.in_repeat(seq, 1, 12, 12, 10, 99)     # a homopolymer of 9 is below 10
    assert F.in_repeat(seq, 1, 26, 27, 99, 12)         # the (CA)6 repeat spans 12
    assert not F.in_repeat(seq, 1, 50, 52, 8, 12)      # plain sequence
    rec = "c\t{}\t.\tA\t<NOISY>\t.\t.\tEND={};NOISY_N=3\n"
    monkeypatch.setattr(sys, "stdin", io.StringIO(rec.format(12, 13) + rec.format(50, 52)))
    F.main([str(fa), "8", "12"])
    assert capsys.readouterr().out == rec.format(12, 13)
