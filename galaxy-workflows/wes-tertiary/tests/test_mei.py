"""Tests of wes_mei (mobile-element insertions) that need no BAM or samtools: consensus classification, clip naming,
junction pairing, the kit reference and annotation. The BAM path is tested by the Galaxy tool test."""
import collections
import importlib.util
import os
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("wes_mei", os.path.join(HERE, "..", "tools", "wes_mei", "wes_mei.py"))
mei = importlib.util.module_from_spec(spec)
spec.loader.exec_module(mei)
IDX = mei.load_consensus(mei.os.path.join(mei.DATA, "mei_consensus.fa"))


def consensus(name):
    seq, on = [], False
    for line in open(os.path.join(mei.DATA, "mei_consensus.fa")):
        if line.startswith(">"):
            on = line[1:].split()[0] == name
        elif on:
            seq.append(line.strip())
    return "".join(seq)


def test_consensus_families():
    groups = collections.Counter(IDX.values())
    assert set(groups) == {"Alu", "L1", "SVA", "HERVK"}
    assert consensus("AluY") and consensus("L1HS_3end") and consensus("SVA_F")


def test_classify_both_strands():
    alu = consensus("AluY")
    for s in (alu[40:100], mei.revcomp(alu[40:100])):
        g, share, _pa = mei.classify(s, IDX)
        assert g == "Alu" and share > 0.7  # k-mers Alu shares with SVA (Alu-like region) count for neither
    l1 = consensus("L1P1_orf2")[1000:1060]
    assert mei.classify(l1, IDX)[0] == "L1"
    g, share, _pa = mei.classify("ACGTTGCAAGTCCGATTAGCCATGCAAGTCGATCGGATCCATG", IDX)
    assert share < 0.5, "unrelated sequence"


def test_clip_naming_with_tail():
    P = mei.PARAMS
    alu = consensus("AluY")
    assert mei.name_clip("T" * 40, "R", IDX, P) == (True, None), "a poly(T) tail alone"
    # left flank read clipped into the antisense element: poly(T) next to the junction, then element sequence
    pa, g = mei.name_clip("T" * 20 + mei.revcomp(alu)[30:70], "R", IDX, P)
    assert pa and g == "Alu"
    # right flank read: element, then its poly(A) tail next to the junction
    pa, g = mei.name_clip(alu[200:240] + "A" * 20, "L", IDX, P)
    assert pa and g == "Alu"


def test_pairing_with_tsd():
    j = lambda side, bp, g: {"chrom": "1", "side": side, "bp": bp, "votes": collections.Counter({g: 3} if g else {}),
                             "polya_reads": 0 if g else 3}
    calls = mei.pair_junctions([j("L", 1000, "Alu"), j("R", 1014, None), j("R", 5000, "L1")], mei.PARAMS)
    two = [c for c in calls if c["junctions"] == 2]
    assert len(two) == 1 and two[0]["tsd"] == 14 and two[0]["pos"] == 1000
    assert any(c["junctions"] == 1 and c["pos"] == 5000 for c in calls)
    calls = mei.pair_junctions([j("L", 1000, "Alu"), j("R", 1010, "SVA")], mei.PARAMS)
    assert all(c["junctions"] == 1 for c in calls), "different elements are not one insertion"


def test_kit_reference_and_annotation():
    d = tempfile.mkdtemp()
    paths = []
    for k, pos in enumerate((1000, 1020, 9000)):
        p = os.path.join(d, f"{k}.tsv")
        with open(p, "w") as f:
            f.write("# wes_mei\n" + "\t".join(mei.TSV_COLS) + "\n")
            row = {c: "" for c in mei.TSV_COLS}
            row.update(chrom="1", pos=str(pos), group="Alu")
            f.write("\t".join(row[c] for c in mei.TSV_COLS) + "\n")
        paths.append(p)
    out = os.path.join(d, "kit.tsv")
    mei.build_reference(out, paths)
    kit, n = mei.load_kit(out)
    assert n == 3 and mei.kit_count(kit, "1", 1010, "Alu") == 2 and mei.kit_count(kit, "1", 1010, "L1") == 0
    exons = {"1": [(900, 1100, "GENE")]}
    assert mei.exon_context(exons, "1", 1000, 50) == ("coding exon", ["GENE"])
    assert mei.exon_context(exons, "1", 1130, 50)[0] == "within 50 bp of a coding exon"
    assert mei.exon_context(exons, "1", 5000, 50) == ("other", [])
    gn = mei.load_gnomad(os.path.join(mei.DATA, "gnomad_sv_mei.tsv.gz"))
    assert gn and mei.gnomad_af(gn, "11", 47785104, "Alu") > 0.3, "the common NUP160 Alu of the tool test"


if __name__ == "__main__":
    for k, f in list(globals().items()):
        if k.startswith("test_"):
            f()
    print("ok")
