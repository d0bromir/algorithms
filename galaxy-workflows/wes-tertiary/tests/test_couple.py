#!/usr/bin/env python3
"""Tests of the couple carrier screening tool (tools/wes_couple) on synthetic findings tables."""
import csv
import importlib.util
import os
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
TOOL = os.path.join(HERE, "..", "tools", "wes_couple")
DATA = os.path.join(TOOL, "test-data")
spec = importlib.util.spec_from_file_location("wes_couple", os.path.join(TOOL, "wes_couple.py"))
couple = importlib.util.module_from_spec(spec)
spec.loader.exec_module(couple)


def run(extra=()):
    d = tempfile.mkdtemp()
    h, t = os.path.join(d, "c.html"), os.path.join(d, "c.tsv")
    couple.main(["--a", os.path.join(DATA, "partnerA.tsv"), "--b", os.path.join(DATA, "partnerB.tsv"),
                 "--carrier-genes", os.path.join(DATA, "carrier_genes.tsv"), "--html", h, "--tsv", t, *extra])
    with open(t) as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    with open(h) as f:
        return rows, f.read()


def test_couple_risks():
    rows, html = run()
    by = {(r["category"], r["gene"]): r for r in rows}
    assert by[("both_carriers", "CFTR")]["risk"] == "1 in 4", "both partners carry a CFTR P allele"
    assert "newborn screening" in by[("both_carriers", "CFTR")]["treatable"]
    assert ("x_linked", "DMD") in by and by[("x_linked", "DMD")]["risk"] == "1 in 2 sons", "female carrier (automated P)"
    assert ("both_carriers", "PAH") not in by, "partner A's PAH variant is a VUS"
    assert by[("one_carrier", "PAH")]["partner"] == "B", "partner B's PAH deletion (high-confidence CNV) counts"
    assert ("both_carriers", "GJB2") not in by and by[("one_carrier", "GJB2")]["partner"] == "A", \
        "partner B's GJB2 allele is labelled risk factor in ClinVar: not a carrier allele"
    assert by[("one_carrier", "BRCA2")]["partner"] == "A", "low-confidence calls are kept for confirmation"
    assert "CONFIRM: alt fraction &lt; 0.25 (low-confidence call)" in html
    assert "ANNA (female)" in html and "BEN (male)" in html


def test_sex_override_and_residual():
    rows, _ = run(["--a-sex", "male", "--miss", "0.2"])
    by = {(r["category"], r["gene"]): r for r in rows}
    assert by[("x_linked", "DMD")]["risk"] == "daughters carriers"
    assert abs(float(by[("one_carrier", "PAH")]["residual"]) - 0.0008) < 1e-9, "partner A is East Asian: 0.004 x 0.2 missed"
    assert abs(float(by[("one_carrier", "BRCA2")]["residual"]) - 0.0012) < 1e-9, "partner B's group unknown: the highest, 0.006 x 0.2"
    assert by[("one_carrier", "GJB2")]["residual"] == "not given", "a common allele is not in the table"


def test_identical_rare_allele_flag(tmp_path=None):
    d = tempfile.mkdtemp()
    b2 = os.path.join(d, "B2.tsv")
    with open(os.path.join(DATA, "partnerB.tsv")) as f, open(b2, "w", newline="\n") as o:
        for line in f:
            o.write(line)
    with open(os.path.join(DATA, "partnerA.tsv")) as f:
        cftr = [l for l in f if "\tCFTR\t" in l][0]
    with open(b2, "a", newline="\n") as o:
        o.write(cftr.replace("ANNA", "BEN").replace("practice guideline", "").replace("\t\t\t\t", "\t\t\t\t", 1))
    h, t = os.path.join(d, "c.html"), os.path.join(d, "c.tsv")
    couple.main(["--a", os.path.join(DATA, "partnerA.tsv"), "--b", b2, "--carrier-genes",
                 os.path.join(DATA, "carrier_genes.tsv"), "--html", h, "--tsv", t])
    html = open(h).read()
    assert "the same allele, absent or &lt; 0.01 % in gnomAD, in both partners" in html
    rows = list(csv.DictReader(open(t), delimiter="\t"))
    assert [r["category"] for r in rows if r["gene"] == "CFTR"] == ["both_carriers_confirm"]


def cn_row(sample, cat, gene, genotype):
    cols = ["sample", "category", "gene", "chrom", "pos", "ref", "alt", "genotype"] + [""] * 16 + ["note"]
    r = [sample, cat, gene, "", "", "", "", genotype] + [""] * 16 + ["n"]
    return "\t".join(r + [""] * 6) + "\n"


def run_cn(a_rows, b_rows):
    d = tempfile.mkdtemp()
    paths = []
    for src, extra, nm in (("partnerA.tsv", a_rows, "ANNA"), ("partnerB.tsv", b_rows, "BEN")):
        p = os.path.join(d, src)
        with open(os.path.join(DATA, src)) as f, open(p, "w", newline="\n") as o:
            o.write(f.read())
            for cat, gene, gt in extra:
                o.write(cn_row(nm, cat, gene, gt))
        paths.append(p)
    h, t = os.path.join(d, "c.html"), os.path.join(d, "c.tsv")
    couple.main(["--a", paths[0], "--b", paths[1], "--carrier-genes", os.path.join(DATA, "carrier_genes.tsv"),
                 "--html", h, "--tsv", t])
    rows = [r for r in csv.DictReader(open(t), delimiter="\t") if r["gene"] in ("SMN1", "HBA1/HBA2")]
    return rows, open(h).read()


def test_haplotype_model():
    assert couple.child_risk(couple.smn_haplotypes(1), couple.smn_haplotypes(1), 0) == 0.25
    assert couple.child_risk(couple.smn_haplotypes(2), couple.smn_haplotypes(1), 0) == 0
    cis, trans, silent = couple.hba_haplotypes(2, True), couple.hba_haplotypes(2, False), couple.hba_haplotypes(3, False)
    assert couple.child_risk(cis, cis, 0) == 0.25, "--/aa x --/aa: Hb Bart's 1 in 4"
    assert couple.child_risk(cis, silent, 1) == 0.25, "--/aa x -a/aa: HbH 1 in 4"
    assert couple.child_risk(trans, trans, 0) == 0 and couple.child_risk(trans, trans, 1) == 0
    assert couple.child_risk(cis, trans, 1) == 0.5, "--/aa x -a/-a: HbH 1 in 2"


def test_sma_and_alpha_couple():
    rows, html = run_cn([("smn_carrier", "SMN1", "1 copies; SMN2 2 copies"),
                         ("hba_trait", "HBA1/HBA2", "2 alpha-globin genes; HBQ1 deleted on one chromosome (cis)")],
                        [("smn_carrier", "SMN1", "1 copies; SMN2 1 copies"),
                         ("hba_carrier", "HBA1/HBA2", "3 alpha-globin genes")])
    by = {(r["category"], r["gene"], r["conditions"].split(" (")[0]): r for r in rows}
    assert by[("both_carriers", "SMN1", "Spinal muscular atrophy")]["risk"] == "1 in 4"
    assert "newborn screening" in by[("both_carriers", "SMN1", "Spinal muscular atrophy")]["treatable"]
    assert by[("both_carriers", "HBA1/HBA2", "HbH disease")]["risk"] == "1 in 4"
    assert not any(k[2].startswith("Hb Bart") for k in by)
    assert "2</b> risk(s) from gene copy numbers" in html


def test_trans_two_genes_and_residual():
    rows, html = run_cn([("smn_carrier", "SMN1", "1 copies"), ("hba_trait", "HBA1/HBA2", "2 alpha-globin genes")],
                        [("smn_copy_number", "SMN1", "2 copies"),
                         ("hba_trait", "HBA1/HBA2", "2 alpha-globin genes; HBQ1 deleted on one chromosome (cis)")])
    cats = {(r["category"], r["gene"]): r for r in rows}
    assert cats[("both_carriers", "HBA1/HBA2")]["risk"] == "1 in 2", "-a/-a x --/aa: HbH 1 in 2"
    assert cats[("both_carriers_confirm", "HBA1/HBA2")]["risk"] == "1 in 4 Hb Bart's", "-a/-a could be --/aa"
    assert cats[("one_carrier", "SMN1")]["partner"] == "A" and "1 in 130 (African American)" in cats[("one_carrier", "SMN1")]["conditions"]


def test_not_counted():
    rows, html = run_cn([("smn_carrier", "SMN1", "1 copies")], [])
    assert [r["category"] for r in rows] == ["one_carrier"] and "not counted" in rows[0]["conditions"]
    assert "BEN: not counted" in html
