"""An allele listed twice by the normalisation is one variant with all its database fields, in any record order (item 66)."""
import itertools
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "tools", "wes_clinical_report"))
import wes_clinical_report as R  # noqa: E402

HEAD = "##fileformat=VCFv4.2\n##contig=<ID=1,length=1000>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
DB = "gnomAD_AF=0.5;gnomAD_FAF95=0.4;CLNSIG=Benign;CLNREVSTAT=reviewed_by_expert_panel;RS=7;REVEL=0.1;CADD=3"


def rec(pos, ref, alt, gt, info="DP=9", ad="0,18"):
    return f"1\t{pos}\t.\t{ref}\t{alt}\t50\tPASS\t{info}\tGT:DP:AD\t{gt}:40:{ad}\n"


def read(tmp_path, records):
    p = tmp_path / "a.vcf"
    p.write_text(HEAD + "".join(records))
    sample, contigs, vs, prefix = R.parse_vcf(str(p))
    assert (sample, contigs, prefix) == ("S1", {"1": 1000}, "")
    return [(v.key(), v.zyg, v.gt, v.af, v.faf, v.clnsig, v.stars, v.rs, v.revel, v.cadd, v.ab and round(v.ab, 3)) for v in vs]


def test_doubled_allele_has_its_fields_in_any_order(tmp_path):
    """the two halves of a homozygote; only one of them was annotated"""
    recs = [rec(10, "A", "G,*", "1/0", ad="10,5,."), rec(10, "A", "G", "0/1", DB, ad="10,10"), rec(10, "A", "AT,*", "1/0", "gnomAD_AF=0.001,.")]
    got = {tuple(read(tmp_path, p)) for p in itertools.permutations(recs)}
    assert len(got) == 1, "the order of the records changes nothing"
    at, g = sorted(got.pop(), key=lambda v: v[0] != "1:10:A>AT")
    assert g == ("1:10:A>G", "hom", "1/1", 0.5, 0.4, "Benign", 3, "rs7", 0.1, 3.0, 0.833)
    assert at[:4] == ("1:10:A>AT", "het", "1/0", 0.001) and at[5] == "", "another allele of the position does not get them"


def test_fields_from_a_record_the_sample_does_not_carry(tmp_path):
    for recs in ([rec(10, "G", "C,*", "0/0", DB), rec(10, "G", "C,*", "0/1")], [rec(10, "G", "C,*", "0/1"), rec(10, "G", "C,*", "0/0", DB)]):
        (v,) = read(tmp_path, recs)
        assert v[1:6] == ("het", "0/1", 0.5, 0.4, "Benign")


def test_each_database_is_filled_on_its_own(tmp_path):
    (v,) = read(tmp_path, [rec(10, "A", "G", "1/0", "gnomAD_AF=0.5"), rec(10, "A", "G", "0/1", "gnomAD_AF=0.5;CLNSIG=Pathogenic;CADD=30")])
    assert (v[3], v[4], v[5], v[9]) == (0.5, None, "Pathogenic", 30.0)


def test_single_records_and_neighbours_are_left_alone(tmp_path):
    vs = read(tmp_path, [rec(10, "A", "G", "0/1", DB), rec(11, "A", "G", "0/1"), rec(12, "A", "G,*", "1/1"), rec(13, "A", "*", "0/0")])
    assert [(v[0], v[3]) for v in vs] == [("1:10:A>G", 0.5), ("1:11:A>G", None), ("1:12:A>G", None)]
