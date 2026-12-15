"""Upstream ATGs in 5'UTRs (tools/wes_clinical_report/utr.py)."""
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "tools", "wes_clinical_report"))
import utr as U  # noqa: E402

# genome positions 1..: 5'UTR exon 1 = 1-20, intron 21-30, exon 2 = 31-70 (UTR 31-40, protein ATG at 41)
UTR1 = "CCCGCCACCCTTCCCAGCCC"       # 1-20, no ATG
INTRON = "GTAAGTTTAG"               # 21-30
UTR2 = "CCAACCTGCC"                 # 31-40
CDS = "ATGGCCGCTGCAGCCTGATAAATAAATAACCCCCCCCC"  # 41-78, stops in all three frames after the protein
GEN = UTR1 + INTRON + UTR2 + CDS
fetch = lambda _c, a, b: GEN[a - 1:b]
TX = U.Tx("T1", "G", "1", "+", [(1, 20), (31, 78)], 41)


def test_transcript_positions():
    assert TX.tpos(1) == 0 and TX.tpos(20) == 19 and TX.tpos(25) is None and TX.tpos(31) == 20
    assert TX.utr_len() == 30 and U.spliced(TX, fetch)[30:33] == "ATG"


def test_reference_has_no_upstream_atg():
    seq = U.spliced(TX, fetch)
    assert U.orfs(seq, 30) == {}


def test_gained_out_of_frame_atg_is_marked():
    assert GEN[35:38] == "CTG"  # C36A makes an ATG 5 nt before the protein's start, out of frame with it
    r = U.annotate(TX, fetch, 36, "C", "A")
    assert r["marked"] and r["changes"][0][0] == "uAUG_gained" and r["changes"][0][3] == "oORF_out", r
    assert r["changes"][0][1] == 5 and "out of frame" in U.describe(r)


def test_inframe_and_upstream_orfs_are_not_marked():
    r = U.annotate(TX, fetch, 33, "A", "ATGTGA")  # ATG at transcript 22 with its stop right after: a uORF
    assert r["changes"] == [("uAUG_gained", 13, None, "uORF", "weak")] and not r["marked"], r
    r = U.annotate(TX, fetch, 33, "A", "ATGCC")  # ATG at 22, 12 nt before the start: in frame, a longer protein
    assert r["changes"][0][3] == "inframe_ext" and not r["marked"], r


def test_outside_the_utr_or_mismatch():
    assert U.annotate(TX, fetch, 25, "T", "A") is None, "intron"
    assert U.annotate(TX, fetch, 41, "A", "G") is None, "the protein's start"
    assert U.annotate(TX, fetch, 37, "G", "A") is None, "reference does not match"


def test_minus_strand_and_lost_atg():
    g = U.revcomp(GEN)
    f = lambda _c, a, b: g[a - 1:b]
    n = len(g)
    tx = U.Tx("T2", "G", "1", "-", [(n - 19, n), (n - 77, n - 30)], n - 40)
    assert U.spliced(tx, f) == UTR1 + UTR2 + CDS
    # the gained ATG of the plus-strand test, in minus-strand coordinates: transcript pos 25 is genome n-35 (C -> A means G -> T)
    p = n - 35
    assert g[p - 1] == "G"
    r = U.annotate(tx, f, p, "G", "T")
    assert r["marked"] and r["changes"][0][3] == "oORF_out"
    # and its loss, starting from the changed sequence
    g2 = g[:p - 1] + "T" + g[p:]
    f2 = lambda _c, a, b: g2[a - 1:b]
    r = U.annotate(tx, f2, p, "T", "G")
    assert r["marked"] and r["changes"][0][0] == "uAUG_lost"


def test_stop_lost_turns_a_uorf_into_an_overlapping_one():
    utr = "CCATGCCCTAACCCCC"  # uORF ATG at 2, stop TAA at 8; 16 nt UTR
    gen = utr + "ATGGCCGCTGCAGCCTGATAAATAAATAA" + "C" * 20
    f = lambda _c, a, b: gen[a - 1:b]
    tx = U.Tx("T3", "G", "1", "+", [(1, len(gen))], 17)
    assert U.orfs(U.spliced(tx, f), 16)[2][0] == "uORF"
    r = U.annotate(tx, f, 10, "A", "C")  # TAA -> TCA
    assert r["marked"] and r["changes"][0][0] == "uSTOP_lost" and r["changes"][0][3] == "oORF_out", r
    r = U.annotate(tx, f, 13, "C", "A")  # no effect on the frame
    assert r == {"marked": False, "changes": []}
    assert U.kozak("CCATGG", 2) == "adequate" and U.kozak("ACCATGG", 3) == "strong" and U.kozak("CCCATGC", 3) == "weak"


def test_models_round_trip_and_report(tmp_path, monkeypatch):
    p = str(tmp_path / "m.tsv.gz")
    U.write_models({"T1": TX}, p)
    m = U.load_models(p)
    assert m["T1"].exons == TX.exons and m["T1"].cds_start == 41 and m["T1"].strand == "+"
    os.replace(p, str(tmp_path / "dataset_1.dat"))  # as Galaxy keeps it
    p = str(tmp_path / "dataset_1.dat")
    assert U.load_models(p)["T1"].exons == TX.exons
    import wes_clinical_report as R

    def samtools(args):
        o = ""
        for q in args[2:]:
            a, b = map(int, q.split(":")[1].split("-"))
            o += f">{q}\n{GEN[a - 1:b]}\n"
        return o
    monkeypatch.setattr(R, "run_samtools", samtools)
    vs = []
    for pos, ref, alt in ((36, "C", "A"), (33, "A", "ATGTGA"), (25, "T", "A")):
        v = R.Variant()
        v.chrom, v.pos, v.ref, v.alt, v.gene = "1", pos, ref, alt, "G"
        v.anns = [[alt, "5_prime_UTR_variant", "MODIFIER", "G", "", "", "T1.3", "protein_coding", "1/2", "c.-5C>A", "",
                   "", "", ""]]
        vs.append(v)
    n = R.upstream_atgs(vs, p, "ref.fa", "")
    assert n == {"checked": 2, "upstream ATG changed": 2, "marked": 1, "outside the 5′UTR exons": 1}, n
    assert R.utr_candidate(vs[0]) and not R.utr_candidate(vs[1]) and vs[2].utr is None
    assert R.upstream_atgs(vs, None, "ref.fa", "") == {}, "no models given: nothing checked"
