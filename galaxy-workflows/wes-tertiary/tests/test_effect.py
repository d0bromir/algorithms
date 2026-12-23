"""effect.py: the effect of an SNV on a transcript (ROADMAP item 36), on a small two-exon gene."""
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "tools", "wes_clinical_report"))
import effect  # noqa: E402
import utr  # noqa: E402

# + strand: exon 1 101-120, exon 2 201-230; protein from 105: ATG CGT TGG GAA CAG G|AA TAA (M R W E Q E *)
G = {}
for start, seq in ((101, "GGCCATGCGTTGGGAACAGG"), (121, "GTAAGT" + "C" * 72 + "AG"), (201, "AATAA" + "C" * 25)):
    for i, b in enumerate(seq):
        G[start + i] = b


def fetch(_c, a, b):
    return "".join(G[i] for i in range(a, b + 1))


TX = utr.Tx("ENST1", "GENE", "1", "+", [(101, 120), (201, 230)], 105, 205)
C = effect.Coding(TX, fetch)


def eff(pos, alt):
    return effect.snv_effect(C, pos, G[pos], alt)


def test_coding():
    assert C.cds_s == 4 and C.cds_e == 25
    t, p, hc, hp = eff(109, "T")
    assert p == "missense_variant" and hc == "c.5G>T" and hp == "p.Arg2Leu"
    assert eff(113, "A")[1] == "stop_gained" and eff(113, "A")[3] == "p.Trp3Ter"
    assert eff(105, "G")[1] == "start_lost"
    assert eff(110, "C")[1] == "synonymous_variant" and eff(110, "C")[3] == "p.Arg2="
    assert eff(205, "G")[1] == "stop_retained_variant"
    assert eff(204, "C")[1] == "stop_lost"
    t, p, _hc, hp = eff(119, "C")
    assert p == "missense_variant" and "splice_region_variant" in t and hp == "p.Gln5His", "last exonic bases"


def test_splice_and_utr():
    assert eff(121, "A")[1] == "splice_donor_variant"
    assert eff(122, "C")[1] == "splice_donor_variant"
    assert eff(123, "G")[1] == "splice_region_variant"
    assert eff(199, "C")[1] == "splice_acceptor_variant"
    assert eff(195, "A")[1] == "splice_region_variant"
    assert eff(150, "A")[1] == "intron_variant"
    assert eff(102, "T")[1] == "5_prime_UTR_variant" and eff(102, "T")[2] == "c.-3G>T"
    assert eff(215, "A")[1] == "3_prime_UTR_variant" and eff(215, "A")[2] == "c.*10C>A"
    assert eff(101, "T")[1] == "5_prime_UTR_variant", "transcript start: no splice region"
    assert effect.snv_effect(C, 400, "C", "A")[1] == "outside_transcript"


def test_minus_strand_and_selenocysteine():
    # - strand, one exon 301-315: transcript ATG TGA GGC TAA CC read 5' to 3' from 315 down; TGA at codon 2 is a
    # selenocysteine when the annotation's coding end is further on
    tseq = "ATGTGAGGCTAACCC"
    for i, b in enumerate(utr.revcomp(tseq)):
        G[301 + i] = b
    tx = utr.Tx("ENST2", "SEL", "1", "-", [(301, 315)], 315, 304)
    c = effect.Coding(tx, fetch)
    assert c.cds_e == 12, "read through the UGA to the annotated end"
    pos = 315 - 6   # transcript position 6: G of GGC (codon 3); genomic base is the complement, C
    assert G[pos] == "C"
    terms, prim, hc, hp = effect.snv_effect(c, pos, "C", "A")   # transcript G>T: GGC -> TGC
    assert prim == "missense_variant" and hc == "c.7G>T" and hp == "p.Gly3Cys"
    tx0 = utr.Tx("ENST2", "SEL", "1", "-", [(301, 315)], 315)
    assert effect.Coding(tx0, fetch).cds_e == 6, "without the annotated end the first stop ends the protein"


def ind(pos, ref, alt):
    return effect.indel_effect(C, pos, ref, alt)


def test_indels():
    # one base deleted at c.5: frameshift from Arg2
    t, p, hc, hp = ind(108, "CG", "C")
    assert p == "frameshift_variant" and hc == "c.5del" and hp.startswith("p.Arg2Leufs")
    # codon 3 (TGG) deleted: in frame
    t, p, hc, hp = ind(110, "TTGG", "T")
    assert p == "inframe_deletion" and hc == "c.7_9del" and hp == "p.Trp3del"
    # GAA inserted after codon 4 (GAA): a duplication
    t, p, hc, hp = ind(116, "A", "AGAA")
    assert p == "inframe_insertion" and hc == "c.10_12dup" and hp == "p.Glu4dup"
    # TAA inserted between codons 2 and 3: stop gained
    assert ind(110, "T", "TTAA")[1] == "stop_gained"
    # the donor GT deleted
    assert ind(120, "GGT", "G")[1] == "splice_donor_variant"
    # SNVs go through variant_effect unchanged
    assert effect.variant_effect(C, 109, "G", "T") == effect.snv_effect(C, 109, "G", "T")


def test_shift3():
    # + strand: a deleted G of GG moves to the last G; an inserted A before AA moves after them
    w = (100, "ACGGTAAC")  # positions 100..107
    assert effect.shift3("+", 102, "G", "", w) == (103, "G", "")
    assert effect.shift3("+", 105, "", "A", w) == (107, "", "A")
    # - strand: moves left (already leftmost in VCF style)
    assert effect.shift3("-", 103, "G", "", w) == (102, "G", "")
    # without a window, or for a deletion-insertion, nothing moves
    assert effect.shift3("+", 102, "G", "", None) == (102, "G", "")
    assert effect.shift3("+", 102, "G", "T", w) == (102, "G", "T")


def test_exon_skip():
    # four exons: E1 101-110 (5'UTR GGCC, ATG AAA), E2 201-209 (CCC GGG TTT, in frame), E3 301-310 (10 bases),
    # E4 401-437 (CA + GCA x4 + TAA + C x20); protein M K P G F K P G S A A A A * (13 residues)
    g = {}
    for start, seq in ((101, "GGCCATGAAA"), (201, "CCCGGGTTT"), (301, "AAACCCGGGT"),
                       (401, "CA" + "GCA" * 4 + "TAA" + "C" * 20)):
        for i, b in enumerate(seq):
            g[start + i] = b
    tx = utr.Tx("ENST2", "GENE2", "1", "+", [(101, 110), (201, 209), (301, 310), (401, 437)], 105, 417)
    c = effect.Coding(tx, lambda _c, a, b: "".join(g[i] for i in range(a, b + 1)))
    kind, lost = effect.exon_skip(c, 210)          # donor of E2: 3 residues of 13 skipped in frame
    assert kind == "inframe" and abs(lost - 3 / 13) < 1e-9
    kind, lost = effect.exon_skip(c, 300)          # acceptor of E3: 10 bases, frame lost from residue 6
    assert kind == "frameshift" and abs(lost - (1 - 5 / 13)) < 1e-9
    assert effect.exon_skip(c, 111) == ("start", None)   # E1 holds the start codon
    assert effect.exon_skip(c, 205) is None              # exonic, not a canonical site
    assert effect.exon_skip(c, 214) is None              # intron +5: splice region only
