"""Variants read together (tools/wes_clinical_report/codon.py)."""
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "tools", "wes_clinical_report"))
import codon as C  # noqa: E402

#        1         2         3
CDS = "ATGTGGCAAGCTTCAGGATTTCTGAAACGTGAGTAA"  # M W Q A S G F L K R E *
GEN = "CCCCC" + CDS + "CCCCCCCCCCCCCCC"


def fetch(seq):
    return lambda c, a, b: seq[a - 1:b]


def mem(cds, alt, strand="+", gen=GEN):
    """single-base change at a CDS position, annotated as SnpEff would"""
    p = cds + 5
    aa = C.translate(CDS)
    m = CDS[:cds - 1] + alt + CDS[cds:]
    i = (cds - 1) // 3
    hp = f"p.{C.THREE[aa[i]]}{i + 1}" + ("*" if C.translate(m)[i] == "*" else C.THREE[C.translate(m)[i]])
    ref = CDS[cds - 1]
    gref, galt, pos = (ref, alt, p) if strand == "+" else (C.revcomp(ref), C.revcomp(alt), len(gen) - p + 1)
    ann = [galt, "missense_variant", "", "G", "", "", "T", "protein_coding", "", f"c.{cds}{ref}>{alt}", hp, "", f"{cds}/36"]
    return C.member(None, "1", pos, gref, galt, ann)


def test_codon_table():
    assert C.translate(CDS) == "MWQASGFLKRE*" and len(C.CODONS) == 64


def test_both_strands():
    # Gln3 CAA: c.7C>T alone is a stop (TAA); with c.8A>G it is Trp-less TGA (stop), with c.9A>T it is TAT Tyr
    for s, g in (("+", GEN), ("-", C.revcomp(GEN))):
        a, b = mem(7, "T", s, g), mem(9, "T", s, g)
        (kind, grp), = C.find_groups([a, b])
        r = C.combine(kind, grp, fetch(g))
        assert (r["result"], r["hgvs_p"]) == ("stop avoided", "p.Gln3Tyr"), s
        assert g[r["start"] - 1:r["start"] - 1 + len(r["ref"])] == r["ref"]


def test_stop_gained_changed_same():
    f = fetch(GEN)
    g = [mem(13, "A"), mem(14, "A")]  # Ser5 TCA: ACA Thr, TAA stop -> AAA Lys
    assert C.combine("codon", g, f)["result"] == "stop avoided"
    g = [mem(22, "T"), mem(23, "A")]  # Leu8 CTG: TTG Leu, CAG Gln -> TAG stop, neither alone
    r = C.combine("codon", g, f)
    assert (r["result"], r["hgvs_p"], r["ref"], r["alt"]) == ("stop gained", "p.Leu8*", "CT", "TA")
    g = [mem(28, "A"), mem(29, "A")]  # Arg10 CGT: AGT Ser, CAT His -> AAT Asn
    assert C.combine("codon", g, f)["result"] == "changed"


def test_wrong_model_is_left_out():
    a, b = mem(22, "T"), mem(23, "A")
    assert C.combine("codon", [a._replace(hgvs_p="p.Val8Leu"), b], fetch(GEN)) is None, "other amino acid than SnpEff's"
    assert C.combine("codon", [a._replace(pos=a.pos - 50), b], fetch(GEN)) is None, "codon split by an intron"


def test_cis_sets():
    a, b, c = mem(22, "T"), mem(23, "A"), mem(24, "A")
    hom = lambda *x: lambda m: m in x
    assert C.cis_sets([a, b], hom(a, b), None) == [([a, b], "hom")]
    assert C.cis_sets([a, b], hom(a), None) == [([a, b], "het")], "a homozygous variant is on both copies"
    assert C.cis_sets([a, b], hom(), lambda x, y: "trans") == []
    assert C.cis_sets([a, b], hom(), lambda x, y: "unclear") == []
    d = mem(22, "A")
    assert C.cis_sets([a, d, b], hom(), lambda x, y: "cis") == [([a, b], "het")], "two alleles of one site: never together"
    ph = lambda x, y: "cis" if {x, y} == {a, b} else "trans"
    assert C.cis_sets([a, b, c], hom(), ph) == [([a, b], "het")]


def indel(pos_cds, ref, alt, hp):
    return C.member(None, "1", pos_cds + 5, ref, alt, [alt, "frameshift_variant", "", "G", "", "", "T", "protein_coding", "", "c.", hp, "",
                                                       f"{pos_cds + 1}/36"])


def test_frame_restored():
    # delete A14.. of Ser5 (TCA GGA TTT): c.15delA, then insert a base 6 bp later
    d = indel(14, "CA", "C", "p.Gly6fs")
    i = indel(21, "T", "TC", "p.Leu8fs")
    (kind, grp), = C.find_groups([d, i])
    r = C.combine(kind, grp, fetch(GEN))
    assert kind == "frame" and r["result"] == "frame restored", r
    assert C.find_groups([d, indel(21, "T", "TCC", "p.Leu8fs")]) == [], "net change of one base"
    two = indel(21, "T", "TCGAT", "p.Leu8fs")
    assert len(C.find_groups([d, i, two])) == 2, "both alleles of the next site are tried"


def report_variants(*specs):
    """specs: (cds, alt, zygosity, quality)"""
    import wes_clinical_report as R
    out = []
    for cds, alt, zyg, qual in specs:
        m = mem(cds, alt)
        v = R.Variant()
        v.chrom, v.pos, v.ref, v.alt, v.zyg, v.qual, v.dp, v.gene = "1", m.pos, m.ref, m.alt, zyg, qual, 50, "G"
        eff = "stop_gained" if m.hgvs_p.endswith("*") else "missense_variant"
        v.anns = [[m.alt, eff, "HIGH" if eff == "stop_gained" else "MODERATE", "G", "", "", "T", "protein_coding", "2/9",
                   f"c.{cds}{m.ref}>{m.alt}", m.hgvs_p, "", f"{cds}/36", f"{(cds + 2) // 3}/12"]]
        v.am, v.revel, v.cadd = 0.9, 0.9, 30
        R.apply_main_annotation(v)
        out.append(v)
    return R, out


def run(R, vs, phase, monkeypatch, together=20):
    def samtools(args):
        o = ""
        for q in args[2:]:
            a, b = map(int, q.split(":")[1].split("-"))
            o += f">{q}\n{GEN[a - 1:b]}\n"
        return o
    monkeypatch.setattr(R, "run_samtools", samtools)
    monkeypatch.setattr(R, "phase_pair", lambda *a: (phase, 9, 0))
    monkeypatch.setattr(R, "joint_reads", lambda *a: together)
    return R.read_together(vs, "ref.fa", "", "x.bam", "")


def test_report_uses_the_combined_change(monkeypatch):
    R, vs = report_variants((7, "T", "het", 99), (9, "T", "het", 99))  # Gln3: stop / His -> Tyr
    assert R.is_lof(vs[0])
    rows, n = run(R, vs, "cis", monkeypatch)
    assert n == {"stop avoided": 1} and not R.is_lof(vs[0]) and {v.hgvs_p for v in vs} == {"p.Gln3Tyr"}
    assert vs[0].am is None and "alone p.Gln3*" in vs[0].joint
    assert R.combined(vs[0], vs[1]) and R.combined(vs[1], vs[0]) and not R.combined(vs[0], vs[0])
    R, vs = report_variants((22, "T", "het", 99), (23, "A", "het", 99))
    run(R, vs, "cis", monkeypatch)
    assert all(R.is_lof(v) and v.hgvs_p == "p.Leu8*" for v in vs), "a stop neither makes alone"


def test_report_leaves_undecided_groups_alone(monkeypatch):
    for phase, reads, word in (("trans", 0, "on different copies"), ("unclear", 2, "phase unclear"), ("cis", 3, "stop avoided")):
        R, vs = report_variants((7, "T", "het", 99), (9, "T", "het", 99))
        _rows, n = run(R, vs, phase, monkeypatch, reads)
        assert n == {word: 1} and R.is_lof(vs[0]) and vs[0].am == 0.9, phase
        assert not R.combined(vs[0])
    assert "not applied" in vs[0].joint, "too few reads show both: noted only"
    R, vs = report_variants((7, "T", "het", 12), (9, "T", "het", 99))
    run(R, vs, "cis", monkeypatch)
    assert not R.is_lof(vs[0]) and vs[1].joint_rank >= 2, "the reads decide, not QUAL; the lost missense evidence is remembered"
    R, vs = report_variants((7, "T", "hom", 99), (9, "T", "het", 99))
    run(R, vs, "unclear", monkeypatch)
    assert R.is_lof(vs[0]) and vs[1].hgvs_p == "p.Gln3Tyr", "the stop stays on the other copy"


def test_split_homozygote_is_one_variant():
    import wes_clinical_report as R
    R, (a, b, c) = report_variants((7, "T", "het", 99), (7, "T", "het", 99), (9, "T", "het", 99))
    a.gt, b.gt, c.gt, a.ab, b.ab = "1/0", "0/1", "0/1", .5, .5
    out = R.merge_split_homozygotes([a, b, c])
    assert out == [a, c] and (a.zyg, a.gt, a.ab) == ("hom", "1/1", 1.0)
    a.gt = b.gt = "0/1"
    assert len(R.merge_split_homozygotes([a, b, c])) == 3, "the same record twice says nothing about the other copy"
