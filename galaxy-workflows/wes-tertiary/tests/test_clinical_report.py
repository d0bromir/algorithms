#!/usr/bin/env python3
"""Tests of the clinical report tool (tools/wes_clinical_report) on small synthetic inputs.

    python -m pytest tests/test_clinical_report.py      (or run this file directly)

Only the standard library is needed; the BAM/reference features (samtools) are not exercised here.
"""
import collections
import csv
import importlib.util
import json
import os
import re
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
TOOL = os.path.join(HERE, "..", "tools", "wes_clinical_report")
DATA = os.path.join(TOOL, "test-data")

spec = importlib.util.spec_from_file_location("wes_clinical_report", os.path.join(TOOL, "wes_clinical_report.py"))
rep = importlib.util.module_from_spec(spec)
spec.loader.exec_module(rep)


def run_report(extra=()):
    out = tempfile.mkdtemp()
    html, tsv = os.path.join(out, "r.html"), os.path.join(out, "r.tsv")
    rep.main(["--vcf", os.path.join(DATA, "annotated.vcf"), "--gencc", os.path.join(DATA, "gencc.tsv"),
              "--constraint", os.path.join(DATA, "constraint.tsv"), "--html", html, "--tsv", tsv, *extra])
    with open(tsv) as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    with open(html) as f:
        return rows, f.read()


def categories(rows, gene):
    return {r["category"] for r in rows if r["gene"] == gene and r["category"] != "ranked_gene"}


def test_acmg_sf_list():
    assert len(rep.ACMG_SF) == 84, "ACMG SF v3.3"
    assert rep.ACMG_SF["MUTYH"] == "biallelic" and rep.ACMG_SF["HFE"] == "hfe" and rep.ACMG_SF["TTN"] == "ttn"
    assert rep.ACMG_SF["PLN"] == "het" and rep.ACMG_SF["CYP27A1"] == "biallelic" and rep.ACMG_SF["ABCD1"] == "xl"
    assert set(rep.ACMG_SF) == set(rep.ACMG_SF_CATEGORY)


def test_sf_v33_genes():
    rows, html = run_report()
    assert categories(rows, "PLN") == {"diagnostic", "acmg_sf_reportable"}, "PLN P/LP het: reportable (dominant)"
    assert "acmg_sf_not" in categories(rows, "ABCD1"), "a single heterozygous ABCD1 variant is not an SF"
    assert "acmg_sf_reportable" not in categories(rows, "ABCD1")
    assert "ACMG SF v3.3 (84 genes)" in html


def test_gnomad_v41_frequency_rules():
    rows, html = run_report()
    assert categories(rows, "GENEF") == {"pathogenic_review"}, \
        "overall AF 0.0004 but grpmax FAF95 0.004: too common for a dominant disorder"
    f = next(r for r in rows if r["gene"] == "GENEF")
    assert f["gnomad_faf95"] == "0.004" and f["gnomad_grpmax_af"] == "0.006"
    assert "gnomAD site filtered (EXOMES_FILTERED)" in f["qc_flags"] and f["confidence"] == "high"
    assert categories(rows, "GENER") == {"candidate_inheritance_not_met"}, "6 homozygotes in gnomAD"
    assert "6 homozygotes in gnomAD" in next(r["note"] for r in rows if r["gene"] == "GENER")
    assert "FAF95 0.004 (afr)" in html


def test_freq():
    v = rep.Variant()
    v.af, v.faf = None, None
    assert rep.freq(v) is None
    v.af, v.faf = 0.02, 0.001
    assert rep.freq(v) == 0.02, "founder variants: FAF excludes bottlenecked groups"
    v.af, v.faf = 0.0004, 0.004
    assert rep.freq(v) == 0.004


def test_findings_by_inheritance():
    rows, html = run_report()
    assert categories(rows, "BRCA2") == {"diagnostic", "acmg_sf_reportable"}, "dominant P/LP: diagnostic + SF"
    assert categories(rows, "PAH") == {"carrier"}, "single P/LP allele in a recessive gene: carrier"
    assert "carrier" in categories(rows, "MUTYH") and "acmg_sf_reportable" not in categories(rows, "MUTYH"), \
        "MUTYH is reportable as a secondary finding only when biallelic"
    assert categories(rows, "GENEX") == {"candidate"}, "rare stop-gain in a LoF-intolerant dominant gene"
    assert not categories(rows, "TP53"), "benign common variant must not be reported"
    assert "Research use / decision support only" in html


def test_common_pathogenic_is_reviewed():
    rows, _ = run_report()
    assert categories(rows, "GENED") == {"pathogenic_review"}, "ClinVar P but gnomAD AF 0.2 must not be diagnostic"


def test_mixed_inheritance_homozygous_lof():
    rows, _ = run_report()
    assert categories(rows, "GENEM") == {"candidate"}, \
        "homozygous LoF in a gene with a recessive disorder fits, even if the gene is LoF-tolerant for dominant disease"


def test_artefact_list():
    rows, html = run_report()
    g = next(r for r in rows if r["gene"] == "GENEX")
    assert g["confidence"] == "high" and "recurrent artefact" not in g["qc_flags"]
    assert "No recurrent-artefact list was provided" in html
    rows, html = run_report(["--artefacts", os.path.join(DATA, "artefacts.vcf")])
    g = next(r for r in rows if r["gene"] == "GENEX")
    assert "recurrent artefact: called in 12/40" in g["qc_flags"], "matched on CHROM (chr prefix ignored)/POS/REF/ALT"
    assert g["confidence"].startswith("low") and "recurrent assay artefact" in g["confidence"]
    assert categories(rows, "GENEX") == {"candidate"}, "flagged, not removed"
    assert "2 alleles called in many" in html and "1 calls of this sample match it" in html
    s = next(r for r in rows if r["gene"] == "GENES")
    assert "noisy site, 30/40" in s["qc_flags"] and "7 different alleles" in s["qc_flags"], "a rare call in a noisy site"
    assert s["confidence"].startswith("low") and "recurrent assay artefact" in s["confidence"]
    assert "1 noisy sites" in html and "2 rare calls of this sample lie in one" in html
    a = rep.load_artefacts(os.path.join(DATA, "artefacts.vcf"))
    assert a.noisy_site("2", 2000505, 2000510) and not a.noisy_site("2", 2000506, 2000510)


def test_artefact_secondary_finding():
    """A secondary finding on a noisy site (the MSH2 poly(A) splice donor of run 261008) is review, not reportable."""
    rows, _ = run_report()
    assert "acmg_sf_reportable" in categories(rows, "BRCA2")
    p = os.path.join(tempfile.mkdtemp(), "noisy.vcf")
    with open(p, "w") as f:
        f.write("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
                "13\t32340299\t.\tC\t<NOISY>\t.\t.\tEND=32340303;NOISY_N=12;NOISY_ALLELES=9;ARTEFACT_TOTAL=12\n")
    rows, html = run_report(["--artefacts", p])
    r = next(r for r in rows if r["gene"] == "BRCA2" and r["category"].startswith("acmg_sf"))
    assert r["category"] == "acmg_sf_review" and "confirm (e.g. Sanger) before reporting" in r["note"]
    assert "would be a medically actionable finding (ACMG list), but it lies" in html, "plain-language summary"
    assert "BRCA2 c.68_69delAG (described above) is in a gene on the ACMG list" not in html


def test_minority_moi():
    """A single weak dominant submission does not make a recessive gene dominant (as for NARS2 and SELENON in GenCC)."""
    nars2 = [("COXPD24", "Autosomal recessive", "Definitive", "G2P"), ("COXPD24", "Autosomal recessive", "Strong", "x"),
             ("COXPD24", "Autosomal dominant", "Moderate", "Ambry")]
    assert rep.gene_moi(nars2) == {"AR"}
    assert rep.gene_moi(nars2 + [("y", "Autosomal dominant", "Moderate", "other")]) == {"AR", "AD"}, "two submitters"
    assert rep.gene_moi(nars2[2:]) == {"AD"}, "the only mode stays, however weak"
    assert rep.gene_moi([("a", "Autosomal recessive", "Moderate", "s"), ("b", "Autosomal dominant", "Supportive", "o")]) \
        == {"AR", "AD"}, "nothing to outweigh it without a Strong or Definitive mode"
    assert rep.gene_moi([("G6PD deficiency", "X-linked", "Definitive", "ClinGen")]) == {"XL"}


def test_modes_of_a_disease_group():
    """An Orphanet entry for a group of diseases with several modes does not make a gene dominant (ROADMAP item 67)."""
    def row(source, mois, validity, did=""):
        return {"source": source, "disease": "d", "disease_id": did, "mois": mois, "validity": validity, "mechanism": "",
                "role": "Disease-causing germline mutation(s) in"}
    e = [("nephrosis", "Autosomal dominant", "Supportive", "Orphanet")]
    old_c, old_o = dict(rep.CURATED), dict(rep.GENCC_ORPHA)
    try:
        rep.CURATED.clear()
        rep.GENCC_ORPHA.clear()
        rep.GENCC_ORPHA[("G", "nephrosis", "Autosomal dominant")] = "656"
        rep.CURATED["G"] = [row("Orphanet", ["AD", "AR", "XLR"], "assessed", "ORPHA:656")]
        assert rep.gene_modes("G", e, "1") == {"AD", "AR"}, "the group's modes possible on an autosome"
        assert rep.gene_modes("G", e, "X") == {"XL"}
        assert rep.gene_modes("G", e, "1", {"AR"}) == {"AR"}, "the gene's own OMIM disease first"
        rep.CURATED["G"].append(row("ClinGen", ["AR"], "limited"))
        assert rep.gene_modes("G", e, "1", {"AD"}) == {"AR"}, "an entry of limited validity before that"
        assert rep.gene_modes("G", e + [("x", "Autosomal dominant", "Moderate", "G2P")], "1") == {"AD"}, "own evidence"
        rep.CURATED["G"] = [row("Orphanet", ["AD"], "assessed", "ORPHA:656")]
        assert rep.gene_modes("G", e, "1", {"AR"}) == {"AD"}, "one listed mode is evidence, as before"
        assert rep.gene_modes("H", [("y", "Autosomal dominant", "Supportive", "Orphanet")], "1", {"AR"}) == {"AD"}
    finally:
        rep.CURATED.clear()
        rep.CURATED.update(old_c)
        rep.GENCC_ORPHA.clear()
        rep.GENCC_ORPHA.update(old_o)


def test_pvs1_by_evidence():
    """PVS1 follows how well the gene's disease is established (Abou Tayoun et al. 2018, Table 1; ROADMAP item 68)."""
    e = lambda c, s="G2P": [("d", "Autosomal recessive", c, s)]
    ev = rep.gene_evidence
    old_c, old_l = dict(rep.CURATED), dict(rep.GENCC_LOW)
    try:
        rep.CURATED.clear()
        rep.GENCC_LOW.clear()
        assert ev("G", e("Strong"), {}, False) == "established" and ev("G", [], {"G": (3, None)}, False) == "established"
        assert ev("BRCA1", [], {}, False) == "established", "ACMG SF"
        assert ev("G", e("Moderate"), {}, False) == "intermediate" == ev("G", [], {"G": (2, None)}, False)
        assert ev("G", e("Supportive", "Orphanet"), {}, True) == "intermediate", "an OMIM disease nobody has classified"
        assert ev("G", e("Supportive", "Orphanet"), {}, False) == "weak" == ev("G", [], {}, False)
        rep.GENCC_LOW["G"] = {"Limited"}
        assert ev("G", e("Supportive", "Orphanet"), {}, True) == "weak"
        rep.CURATED["K"] = [{"source": "ClinGen", "validity": "limited"}]
        assert ev("K", [], {}, True) == "weak"
        rep.CURATED["K"].append({"source": "G2P", "validity": "definitive"})
        assert ev("K", [], {}, True) == "established"
    finally:
        rep.CURATED.clear()
        rep.CURATED.update(old_c)
        rep.GENCC_LOW.clear()
        rep.GENCC_LOW.update(old_l)

    class V:
        def key(self):
            return "1:1:A>T"
    old_e, old_n = dict(rep.EVIDENCE), rep.PVS1_INTERMEDIATE
    try:
        rep.EVIDENCE.update(I="intermediate", W="weak", S="established")
        f = lambda codes, g: rep.pvs1_by_evidence(codes, V(), g)
        rep.PVS1_INTERMEDIATE = 2
        assert f(["PVS1"], "I") == ["PVS1_Moderate"] and f(["PVS1_Strong", "PM5_Supporting"], "I") == ["PVS1_Supporting", "PM5_Supporting"]
        assert f(["PVS1_Moderate"], "I") == [] and f(["PVS1"], "W") == [] and f(["PVS1"], "S") == ["PVS1"] == f(["PVS1"], "?")
        rep.PVS1_INTERMEDIATE = 1
        assert f(["PVS1"], "I") == ["PVS1_Strong"] and "lowered to PVS1_Strong" in rep.PVS1_NOTES[("1:1:A>T", "I")]
        assert rep.code_points("PVS1_Supporting") == 1
    finally:
        rep.PVS1_INTERMEDIATE = old_n
        rep.EVIDENCE.clear()
        rep.EVIDENCE.update(old_e)
        rep.PVS1_NOTES.clear()


def test_gencc_formats(tmp_path=None):
    """The GenCC export keyed on sgc_id/version_number (current) and the legacy uuid one parse alike."""
    new = rep.load_gencc(os.path.join(DATA, "gencc.tsv"))
    d = tmp_path or tempfile.mkdtemp()
    legacy = os.path.join(str(d), "gencc_legacy.tsv")
    with open(os.path.join(DATA, "gencc.tsv")) as f, open(legacy, "w") as g:
        for i, line in enumerate(f):
            g.write(("uuid" if i == 0 else "x") + "\t" + line.split("\t", 2)[2])
    assert new and dict(new) == dict(rep.load_gencc(legacy))
    assert ("phenylketonuria", "Autosomal recessive", "Definitive", "Test submitter") in new["PAH"]


def test_predictor_candidates():
    rows, html = run_report()
    p = next(r for r in rows if r["gene"] == "GENEP")
    assert p["category"] == "candidate" and "PP3_Strong" in p["note"] and p["alphamissense"] == "0.995"
    s = next(r for r in rows if r["gene"] == "GENES")
    assert s["category"] == "candidate" and "PP3_Supporting" in s["note"] and s["spliceai"] == "0.71"
    assert "AlphaMissense 0.995" in html and "Scores present for this sample: REVEL 0, AlphaMissense 1, CADD 0, SpliceAI 2" in html


def test_predictor_codes():
    assert [rep.am_code(x) for x in (0.990, 0.989, 0.906, 0.905, 0.792, 0.791, 0.170, 0.169, 0.100, 0.099)] == [
        "PP3_Strong", "PP3_Moderate", "PP3_Moderate", "PP3_Supporting", "PP3_Supporting", None, None,
        "BP4_Supporting", "BP4_Supporting", "BP4_Moderate"], "Bergquist 2025 intervals"
    assert rep.spliceai_max("A|G1|0.1|0.3|0|0|1|2|3|4,T|G1|0.9|0|0|0|1|1|1|1,A|G2|0.05|0|0|0.4|1|1|1|1", "A") == (0.4, "G2")

    def mis(am, sai, effect="missense_variant"):
        v = rep.Variant()
        v.anns = [["A", effect, "MODERATE", "G", "G", "transcript", "T", "protein_coding", "1/2", "c.1A>T", "p.X1Y"]]
        v.am, v.sai = am, sai
        return rep.predictor_codes(v, "G")
    assert mis(0.95, 0.3) == ["PP3_Moderate"], "missense and splice PP3 are not summed"
    assert mis(0.05, 0.5) == ["PP3_Supporting"], "a splice prediction overrides a benign missense score"
    assert mis(0.05, 0.15) == [], "missense BP4 needs SpliceAI <= 0.1"
    assert mis(0.05, None) == ["BP4_Moderate"]
    assert mis(None, 0.9, "splice_donor_variant") == [], "canonical +/-1,2: PVS1 decision tree, not PP3"


def test_candidate_evidence_codes():
    rows, _ = run_report()
    g = next(r for r in rows if r["gene"] == "GENEX")
    assert "PVS1" in g["note"] and "PM2_supporting" in g["note"]
    assert g["acmg_class"] in ("likely pathogenic", "pathogenic") and int(g["acmg_points"]) >= 6
    assert all(r["acmg_class"] == "" for r in rows if r["category"].startswith("pgx"))


def _var(effect, gene="G", aa="", info=None, af=None, nhomalt=None, hgvs_c="c.1A>T"):
    v = rep.Variant()
    v.anns = [["A", effect, "HIGH", gene, gene, "transcript", "T", "protein_coding", "1/2", hgvs_c, "p.X1Y", "", "", aa]]
    v.info, v.af, v.faf, v.nhomalt, v.am, v.sai, v.chrom = info or {}, af, None, nhomalt, None, None, "1"
    return v


def test_acmg_points_and_classes():
    cl = rep.acmg_classify
    assert cl(["PVS1", "PM2_supporting"]) == ("likely pathogenic", 9), "PVS1 + PM2_Supporting is LP (Tavtigian)"
    assert cl(["PVS1", "PS1"]) == ("pathogenic", 12)
    assert cl(["PM2_supporting", "PP3_Moderate", "PM5"]) == ("uncertain significance", 5)
    assert cl(["PM2_supporting", "PP3_Strong", "PM1_Supporting", "PM5"]) == ("likely pathogenic", 7), \
        "PM1 + PP3 count at most 4 points"
    assert cl(["BS1", "BP4_Moderate", "BP7"]) == ("benign", -7)
    assert cl(["BS2_Supporting", "BP4_Supporting"]) == ("likely benign", -2)
    assert cl(["BA1"]) == ("benign", 0) and cl(["BA1", "PP3_Strong"])[0] == "conflicting (BA1)"
    assert [rep.code_points(c) for c in ("PVS1_Strong", "PVS1_Moderate", "PM3_Supporting", "PS2_Moderate", "BP3")] == \
        [4, 2, 1, 2, -1]


def test_acmg_criteria():
    nmd = _var("stop_gained", aa="10/400", info={"NMD": "(G|G|1|1.00)"})
    assert rep.pvs1_code(nmd, "G") == "PVS1"
    assert rep.pvs1_code(_var("stop_gained", aa="100/400"), "G") == "PVS1_Strong", "escapes NMD, removes 75 %"
    assert rep.pvs1_code(_var("frameshift_variant", aa="390/400"), "G") == "PVS1_Moderate", "removes < 10 %"
    sp = _var("splice_donor_variant")
    sp.effect, sp.skip = "splice_donor_variant", ("inframe", 0.05)
    assert rep.pvs1_code(sp, "G") == "PVS1", "exon skip shown, not scored (ROADMAP item 39)"
    assert "5 % of the protein lost" in rep.skip_text(sp) and "not scored" in rep.skip_text(sp)
    rep.PVS1_SPLICE_TREE = True
    try:
        assert rep.pvs1_code(sp, "G") == "PVS1_Moderate"
        sp.skip = ("inframe", 0.2)
        assert rep.pvs1_code(sp, "G") == "PVS1_Strong"
        sp.skip = ("nmd", 0.8)
        assert rep.pvs1_code(sp, "G") == "PVS1"
    finally:
        rep.PVS1_SPLICE_TREE = False
    assert rep.pvs1_code(_var("start_lost"), "G") == "PVS1_Moderate"
    assert rep.pvs1_code(_var("splice_donor_variant&intron_variant"), "G") == "PVS1"
    ev = lambda v, moi={"AR"}: rep.acmg_evidence(v, "G", moi, {}, False, 0.01, {})
    assert "BA1" in ev(_var("missense_variant", af=0.2))
    hfe = rep.acmg_evidence(_var("missense_variant", gene="HFE", af=0.06, hgvs_c="c.845G>A"), "HFE", {"AR"}, {}, False,
                            0.01, {})
    assert "BA1" not in hfe and "BS1" not in hfe, "ClinGen BA1 exception list"
    assert "BS1" in ev(_var("missense_variant", af=0.002), {"AD"}) and "BS1" not in ev(_var("missense_variant", af=0.002))
    assert "BS2_Supporting" in ev(_var("missense_variant", af=0.004, nhomalt=3))
    assert "BS2_Supporting" not in ev(_var("missense_variant", af=0.004, nhomalt=3), {"AD", "AR"})
    inf = _var("inframe_deletion")
    assert "PM4" in ev(inf)
    inf.repeat = "tandem repeat ((GCA) x6)"
    assert "BP3" in ev(inf) and "PM4" not in ev(inf)
    syn = _var("synonymous_variant")
    syn.sai = 0.02
    assert "BP7" in ev(syn) and "BP4_Supporting" not in ev(syn)
    early = _var("frameshift_variant", aa="100/400")
    early.anns[0][8] = "3/10"
    assert rep.pvs1_code(early, "G") == "PVS1", "stop before the penultimate exon: NMD (50-nt rule)"
    minor = _var("stop_gained", aa="20/120")  # LoF on a short isoform only; the principal transcript is missense
    minor.anns.append(["A", "missense_variant", "MODERATE", "G", "G", "transcript", "T2", "protein_coding", "2/9",
                       "c.60A>T", "p.K20N", "", "", "20/800"])
    assert rep.main_ann(minor, "G")[6] == "T2"
    assert not [c for c in ev(minor) if c.startswith("PVS1")]
    assert "PVS1" in ev(_var("splice_donor_variant&intron_variant", hgvs_c="c.100+1G>A"))
    assert not [c for c in ev(_var("splice_donor_variant&intron_variant", hgvs_c="c.-187+2T>C")) if
                c.startswith("PVS1")], "splice site of a 5' UTR intron"


def test_pm1_from_clinvar_residues():
    v = _var("missense_variant")
    v.anns[0][10] = "p.Arg50Trp"
    v.pos, v.ref, v.alt = 100, "C", "T"
    cvp = {("G", r): [("Gly", "Asp", "P", 2, "1", "1", 1, "G", "A")] for r in (47, 48, 52)}
    assert "PM1" in rep.protein_evidence(v, "G", cvp)[0]
    cvp[("G", 53)] = [("Ala", "Thr", "B", 2, "2", "1", 2, "G", "A")]
    assert "PM1" not in rep.protein_evidence(v, "G", cvp)[0], "a benign missense nearby: no hot spot"
    cvp2 = {("G", 50): [("Arg", "Gln", "P", 2, "1", "1", 1, "G", "A")] * 3}
    codes = rep.protein_evidence(v, "G", cvp2)[0]
    assert "PM5" in codes and "PM1" not in codes, "the variant's own residue counts for PM5 only"


def test_pm1_strength_and_panels(monkeypatch):
    assert rep.PM1_CODE == "PM1" and rep.code_points("PM1") == 2
    assert rep.acmg_classify(["PM2_supporting", "PP2", "PP3_Moderate", "PM1"]) == ("likely pathogenic", 6)
    assert rep.acmg_classify(["PM2_supporting", "PP3_Strong", "PM1"])[1] == 5, "PM1 + PP3 count at most 4 points"
    spec = {"spec": "GN1", "version": "1", "panel": "P", "freq": {}}
    for allowed, want in (({"Supporting"}, ["PM1_Supporting"]), ({"Moderate"}, ["PM1"]), ({"Strong"}, ["PM1"]),
                          ({"Moderate", "Supporting"}, ["PM1"]), (set(), [])):
        monkeypatch.setitem(rep.VCEP, "G", [dict(spec, codes={"PM1": allowed})] * 2)
        assert rep.vcep_adjust("G", ["PM1"], None)[0] == want, allowed


def test_conflict_counts():
    n = rep.conflict_counts
    assert n("Pathogenic_(9)|Likely_pathogenic_(2)|Uncertain_significance_(1)") == (11, 1, 0)
    assert n("Pathogenic(1)|Likely_benign(2)|Benign(3)") == (1, 0, 5), "ClinVar's 2025 spelling"
    assert n("Pathogenic,_low_penetrance_(2)|Uncertain_risk_allele_(1)|VUS-high_(1)") == (0, 4, 0)
    assert n("") == n(None) == (0, 0, 0)
    lean = rep.leans_pathogenic
    assert rep.CONFLICT_RULE == "A" and lean("Likely_pathogenic_(2)|Uncertain_significance_(1)")
    assert not lean("Pathogenic_(1)|Uncertain_significance_(1)"), "a tie"
    assert not lean("Pathogenic_(9)|Uncertain_significance_(1)|Likely_benign_(1)"), "one laboratory says benign"
    assert not lean("Pathogenic_(9)|Uncertain_significance_(1)", "") and not lean(None)
    assert not lean("Pathogenic_(2)|Uncertain_significance_(1)", "C") and lean("Pathogenic_(3)|Uncertain_significance_(1)", "C")


def test_clinvar_leans_pathogenic(tmp_path, monkeypatch):
    """A ClinVar conflict that most laboratories call pathogenic: own table and summary line, never diagnostic."""
    src = open(os.path.join(DATA, "annotated.vcf")).read().rstrip("\n").split("\n")
    row = lambda c, p, g, conf, gt="0/1", af="0.0001": "\t".join((
        c, str(p), ".", "C", "T", "200", "PASS", "CLNSIG=Conflicting_classifications_of_pathogenicity;CLNREVSTAT=criteria_provided,"
        f"_conflicting_classifications;CLNSIGCONF={conf};gnomAD_AF={af};ANN=T|missense_variant|MODERATE|{g}|{g}|transcript|T{g}|"
        "protein_coding|1/10|c.7C>T|p.Arg3Cys|||||", "GT:DP:AD", f"{gt}:40:20,20"))
    most = "Pathogenic_(4)|Likely_pathogenic_(1)|Uncertain_significance_(1)"
    rows = [row("17", 41900001, "GENED", most), row("12", 102900001, "PAH", most),
            row("17", 41900002, "GENED", "Pathogenic_(1)|Uncertain_significance_(3)"), row("17", 41900003, "GENED", most, af="0.2")]
    head = [i for i, l in enumerate(src) if l.startswith("#CHROM")][0]
    vcf = tmp_path / "in.vcf"
    vcf.write_text("\n".join(src[:head] + ['##INFO=<ID=CLNSIGCONF,Number=.,Type=String,Description="x">'] + src[head:] + rows) + "\n")
    txt = tmp_path / "s.txt"
    out, html = run_report(["--vcf", str(vcf), "--summary-txt", str(txt)])
    got = {r["pos"]: r for r in out if r["category"] == "clinvar_leans_pathogenic"}
    assert set(got) == {"41900001", "102900001"}, "not the minority one, not the common one"
    assert "5 pathogenic or likely pathogenic, 1 uncertain" in got["41900001"]["note"]
    assert "one allele in a gene with dominant" in got["41900001"]["note"], "GENED has another P variant: beside the point"
    assert "two alleles of this gene" in got["102900001"]["note"], "PAH is recessive and has a P variant"
    assert not [r for r in out if r["pos"] in got and r["category"] in ("diagnostic", "pathogenic_review", "carrier")]
    assert "most say pathogenic (review)" in html
    text = " ".join(txt.read_text().split())
    assert "5 of 6 in ClinVar, none calls it harmless" in text
    assert "most say pathogenic (review)" not in run_report()[1], "no table without such a variant"


def test_plus_clinical(monkeypatch):
    for tx, st in (("TS", "MANE Select"), ("TP", "MANE Plus Clinical")):
        monkeypatch.setitem(rep.MANE, tx, {"enst": tx, "nm": "NM_" + tx, "ensp": "", "np": "", "status": st, "gene": "G"})
    ann = lambda tx, effect, impact: ["A", effect, impact, "G", "G", "transcript", tx, "protein_coding", "2/9", "c.1A>T", "", "", "", ""]
    v = _var("missense_variant")
    v.gene = "G"
    used = lambda s, p: (setattr(v, "anns", [ann("TX", "stop_gained", "HIGH"), ann("TP", *p), ann("TS", *s)]), rep.main_ann(v, "G")[6])[1]
    intron, syn = ("intron_variant", "MODIFIER"), ("synonymous_variant", "LOW")
    mis, stop = ("missense_variant", "MODERATE"), ("stop_gained", "HIGH")
    assert rep.PLUS_CLINICAL
    monkeypatch.setattr(rep, "PLUS_CLINICAL", False)
    assert used(intron, stop) == "TS"
    monkeypatch.setattr(rep, "PLUS_CLINICAL", True)
    assert used(intron, stop) == used(intron, mis) == used(intron, syn) == used(syn, mis) == "TP"
    assert "intron_variant" not in rep.plus_clinical_text(v) and "synonymous_variant on MANE Select TS" in rep.plus_clinical_text(v)
    assert used(mis, stop) == used(stop, mis) == used(syn, syn) == used(syn, intron) == "TS", "Select stays"
    assert rep.plus_clinical_text(v) == ""
    v.anns = [ann("TP", *mis)]
    assert rep.main_ann(v, "G")[6] == "TP" and rep.plus_clinical_text(v) == "", "Select is not hit at all"


def test_bp1(monkeypatch):
    v = _var("missense_variant")
    v.pos, v.ref, v.alt, v.sai = 100, "C", "T", 0.0
    counts = lambda p, b: {("1", i, "A", "G"): "P" if i < p else "B" for i in range(p + b)}
    ev = lambda moi=("AR",), pc=(): rep.acmg_evidence(v, "G", set(moi), {}, False, 0.01, {}, list(pc))
    monkeypatch.setitem(rep.GENE_MISSENSE, "G", counts(1, 19))
    assert not rep.BP1_SCORED and rep.BP1_SHARE == 0.1 and "BP1" not in ev(), "shown, not scored"
    text = lambda codes=(), lof=True: rep.bp1_text(v, "G", codes, lof)
    assert "only 1 of 20 classified" in text() and "not scored" in text()
    assert text(["PM5"]) is None and text(["PP2"]) is None and text(lof=False) is None
    monkeypatch.setattr(rep, "BP1_SCORED", True)
    monkeypatch.setattr(rep, "BP1_SHARE", 0.05)
    assert "BP1" in ev() and rep.code_points("BP1") == -1
    assert "BP1" not in ev(moi=("AD",)), "loss of function is not a known mechanism"
    for c in ("PS1", "PM5", "PM5_Strong", "PM1"):
        assert "BP1" not in ev(pc=[c]), c
    v.sai = 0.2
    assert "BP1" not in ev(), "the change may act through splicing"
    v.sai = 0.0
    monkeypatch.setitem(rep.GENE_MISSENSE, "G", counts(2, 18))
    assert "BP1" not in ev(), "10 % pathogenic"
    monkeypatch.setitem(rep.GENE_MISSENSE, "G", counts(0, 9))
    assert "BP1" not in ev(), "too few classified variants"
    monkeypatch.setitem(rep.GENE_MISSENSE, "G", counts(0, 30))
    spec = {"spec": "GN1", "version": "1", "panel": "P", "freq": {}}
    for allowed, every, want in ((set(), False, False), ({"Supporting"}, False, False), ({"Supporting"}, True, True)):
        monkeypatch.setitem(rep.VCEP, "G", [dict(spec, codes={"BP1": allowed}, bp1_all_missense=every)])
        assert ("BP1" in ev()) == want, (allowed, every)
        assert bool(text()) == want and (not want or "expert panel" in text())
    monkeypatch.setitem(rep.VCEP, "G", [dict(spec, codes={"PM1": set()})])
    assert "BP1" in ev(), "the panel does not mention BP1"
    assert "none of 30 classified" in text()


def test_pm5_strong(monkeypatch):
    v = _var("missense_variant")
    v.anns[0][10] = "p.Arg50Trp"
    v.pos, v.ref, v.alt = 100, "C", "T"
    known = lambda alt, cls="P", stars=1, pos=1: ("Arg", alt, cls, stars, "1", "1", pos, "G", "A")
    codes = lambda *xs: rep.protein_evidence(v, "G", {("G", 50): list(xs)})[0]
    two = (known("Gln"), known("Leu", pos=2))
    assert rep.PM5_STRONG == "any"
    monkeypatch.setattr(rep, "PM5_STRONG", None)
    assert codes(*two) == ["PM5"]
    monkeypatch.setattr(rep, "PM5_STRONG", "any")
    assert codes(*two) == ["PM5_Strong"] and rep.code_points("PM5_Strong") == 4
    assert codes(known("Gln"), known("Gln", pos=2)) == ["PM5"], "one amino-acid change by two nucleotide changes"
    assert codes(known("Gln"), known("Leu", stars=0)) == ["PM5"], "a 0-star entry is not counted"
    assert codes(known("Gln"), known("Trp", pos=2)) == ["PS1", "PM5"], "the same change is PS1, not PM5"
    assert codes(*two, known("Trp", pos=3)) == ["PS1", "PM5"], "PM5 stays Moderate beside PS1"
    assert codes(*two, known("Gly", "B", pos=3)) == ["PM5_Strong"]
    monkeypatch.setattr(rep, "PM5_STRONG", "no_benign")
    assert codes(*two) == ["PM5_Strong"] and codes(*two, known("Gly", "B", pos=3)) == ["PM5"]
    # not together with PM1, unless the panel takes the Strong level away
    ev = lambda: rep.acmg_evidence(v, "G", {"AD"}, {}, False, 0.01, {}, ["PM5_Strong", "PM1"])
    assert "PM5_Strong" in ev() and "PM1" not in ev()
    spec = {"spec": "GN1", "version": "1", "panel": "P", "freq": {}}
    monkeypatch.setitem(rep.VCEP, "G", [dict(spec, codes={"PM5": {"Moderate", "Supporting"}})])
    assert {"PM5", "PM1"} <= set(ev()) and "PM5_Strong" not in ev()
    monkeypatch.setitem(rep.VCEP, "G", [dict(spec, codes={"PM5": set()})])
    assert "PM1" in ev() and not [c for c in ev() if c.startswith("PM5")]
    assert rep.pm5_truncating_only("Strong: Protein termination codon (PTC) variant in an exon | Moderate: missense")
    assert not rep.pm5_truncating_only("Strong: Missense change where 2 others | Supporting: nonsense variants")


def test_pharmacogenomics_vcf_only():
    rows, html = run_report()
    pgx = {r["gene"]: (r["genotype"], r["note"]) for r in rows if r["category"] == "pgx"}
    assert pgx["CYP2C19"] == ("*2/*2", "Poor metabolizer")
    assert pgx["CYP2C9"][1].startswith("Normal metabolizer")
    assert all(len(r) == 33 and None not in r.values() for r in rows)
    assert "absence of a variant is assumed to be the reference allele" in html


def test_pharmcat_calls():
    rows, html = run_report(["--pharmcat", os.path.join(DATA, "pharmcat.tsv")])
    pc = {r["gene"]: (r["genotype"], r["note"]) for r in rows if r["category"] == "pgx_pharmcat"}
    assert pc["CYP2C19"] == ("*1/*2", "Intermediate Metabolizer"), "PharmCAT 3.4.0 on HG001 (GeT-RM: *1/*2)"
    assert pc["CYP3A5"] == ("*3/*3", "Poor Metabolizer")
    assert "<h3>PharmCAT 3.4.0</h3>" in html and "Missing positions" in html
    assert all(len(r) == 33 for r in rows)
    _, html = run_report()
    assert "PharmCAT" not in html.split("<h2>7. Pharmacogenomics")[1].split("<h2>8.")[0]


def test_hpo_ranking(tmp_path=None):
    d = tmp_path or tempfile.mkdtemp()
    p = os.path.join(str(d), "p2g.txt")
    with open(p, "w") as f:
        f.write("hpo_id\thpo_name\tncbi_gene_id\tgene_symbol\tdisease_id\nHP:0000001\tExample\t1\tGENEX\tOMIM:1\n")
    rows, html = run_report(["--hpo-genes", p, "--hpo-terms", "HP:0000001"])
    assert "phenotype match: Example" in html
    note = next(r["note"] for r in rows if r["gene"] == "GENEX")
    assert "PP4" in note


def test_low_confidence():
    def var(ref, alt, zyg="het", ab=0.5, qual=200.0, flags=()):
        v = rep.Variant()
        v.ref, v.alt, v.zyg, v.ab, v.qual, v.flags = ref, alt, zyg, ab, qual, list(flags)
        return v
    assert rep.low_confidence(var("C", "T")) == []
    assert rep.low_confidence(var("C", "T", ab=0.30, qual=36, flags=["low depth (10x)"])) == [], "TPP1-like true call"
    assert "alt fraction < 0.25" in rep.low_confidence(var("C", "T", ab=0.17))
    assert "QUAL < 30" in rep.low_confidence(var("C", "T", qual=20))
    assert "indel in a repeat" in rep.low_confidence(var("CT", "C", ab=0.28, flags=["homopolymer (T x10)"]))
    assert rep.low_confidence(var("CT", "C", flags=["homopolymer (T x6)"])) == []
    assert rep.low_confidence(var("C", "T", flags=["segmental duplication / pseudogene: short-read calls unreliable"]))


def test_repeat_flag():
    assert rep.repeat_flag("ACGTTTTTTTTGCA", 3, 2) == "homopolymer (T x8)"
    assert rep.repeat_flag("GGACACACACACTT", 3, 1).startswith("tandem repeat")
    assert rep.repeat_flag("ACGTACGGTCAT", 5, 1) is None


def test_pgx_rules():
    # DPYD: one no-function and one decreased-function allele (assumed in trans) -> activity score 0.5
    dpyd = [("*2A (c.1905+1G>A)", "", "", 1, None, ""), ("*13 (c.1679T>G)", "", "", 0, None, ""),
            ("c.2846A>T", "", "", 1, None, ""), ("HapB3 (c.1236G>A)", "", "", 0, None, "")]
    assert rep.pgx_pheno("DPYD", dpyd) == ("activity score 0.5", "Poor metabolizer (two variants assumed in trans)")
    cyp2c19 = [("*2", "", "", 1, None, ""), ("*3", "", "", 0, None, ""), ("*17", "", "", 1, None, "")]
    assert rep.pgx_pheno("CYP2C19", cyp2c19) == ("*2/*17", "Intermediate metabolizer")
    cyp2c9 = [("*2", "", "", 1, None, ""), ("*3", "", "", 1, None, "")]
    assert rep.pgx_pheno("CYP2C9", cyp2c9) == ("*2/*3", "Poor metabolizer (activity score 0.5)")
    tpmt = [("*2 (c.238G>C)", "", "", 0, None, ""), ("*3B (c.460G>A)", "", "", 1, None, ""), ("*3C (c.719A>G)", "", "", 1, None, "")]
    assert rep.pgx_pheno("TPMT", tpmt) == ("*3A/*1", "Intermediate metabolizer")
    unknown = [("*2", "", "", None, None, ""), ("*3", "", "", 0, None, ""), ("*17", "", "", 0, None, "")]
    assert rep.pgx_pheno("CYP2C19", unknown)[0] == "indeterminate"


def test_protein_evidence():
    cvp = rep.load_clinvar_protein(os.path.join(DATA, "clinvar_protein.tsv"))
    _s, _c, variants, _p = rep.parse_vcf(os.path.join(DATA, "annotated.vcf"))
    v = next(x for x in variants if x.gene == "GENEP")
    codes, notes = rep.protein_evidence(v, "GENEP", cvp)
    assert codes == ["PS1", "PM5"], "p.Arg67His pathogenic by another nucleotide change; p.Arg67Cys pathogenic"
    assert "p.Arg67Cys" in notes[1] and "VCV000001001" in notes[0]
    assert any("3 pathogenic, 1 benign" in n for n in notes), "0-star p.Ala68Val is not counted"
    f = next(x for x in variants if x.gene == "GENEF")
    assert rep.protein_evidence(f, "GENEF", cvp) == ([], ["ClinVar residue 4 is Gly, not Arg: transcripts numbered differently"])
    v.sai = 0.3
    assert rep.protein_evidence(v, "GENEP", cvp)[0] == ["PM5"], "no PS1 if the variant may act through splicing"
    rows, html = run_report(["--clinvar-protein", os.path.join(DATA, "clinvar_protein.tsv")])
    note = next(r["note"] for r in rows if r["gene"] == "GENEP")
    assert "PS1" in note and "PM5" in note and ">PS1</span>" in html and "pathogenic cluster" not in html


def test_clingen_dosage():
    d = rep.load_dosage(os.path.join(DATA, "clingen_dosage.tsv"))
    assert d == {"GENEX": (40, 0), "BRCA2": (3, 1), "PAH": (30, None)}
    assert rep.lof_mechanism("BRCA2", {"AD"}, {}, d), "HI 3 without constraint data"
    assert not rep.lof_mechanism("GENEX", {"AD"}, {"GENEX": (0.2, 1.0, 0.0)}, d), "HI 40 overrides LOEUF"
    rows, html = run_report()
    assert "PVS1" in next(r["note"] for r in rows if r["gene"] == "GENEX"), "LOEUF < 0.6 in the test constraint file"
    rows, html = run_report(["--clingen-dosage", os.path.join(DATA, "clingen_dosage.tsv")])
    g = next(r for r in rows if r["gene"] == "GENEX")
    assert g["category"] == "candidate_inheritance_not_met" and "haploinsufficiency unlikely" in g["note"]
    assert "PVS1" not in g["note"]
    assert "ClinGen haploinsufficiency: sufficient evidence" in html


def test_disputed_gencc(tmp_path=None):
    d = tmp_path or tempfile.mkdtemp()
    p = os.path.join(str(d), "gencc.tsv")
    with open(os.path.join(DATA, "gencc.tsv")) as f, open(p, "w") as out:
        out.write(f.read())
        out.write("SGC-9\t1\tHGNC:9\tGENEP\tMONDO:9\tGene P cardiomyopathy\tRefuted Evidence\tAutosomal dominant\tLab X\n")
    assert rep.load_gencc_disputed(p) == {"GENEP": [("Gene P cardiomyopathy", "Refuted Evidence", "Lab X")]}
    out = tempfile.mkdtemp()
    rep.main(["--vcf", os.path.join(DATA, "annotated.vcf"), "--gencc", p, "--html", os.path.join(out, "r.html"),
              "--tsv", os.path.join(out, "r.tsv")])
    assert "refuted: Gene P cardiomyopathy (Lab X)" in open(os.path.join(out, "r.html")).read()


def test_disease_phenotype_match():
    terms = {"HP:0001250", "HP:0001263"}
    ph = rep.load_hpo(os.path.join(DATA, "p2g.txt"), terms)
    assert ph.gene_terms["GENEP"] == terms and ph.gene_all["PAH"] == {"OMIM:100003"}
    best = ph.best_diseases("GENEP", 2)
    assert best[0][1] == "OMIM:100001" and abs(best[0][0] - 1.0) < 1e-9, "both terms explained"
    assert best[1][1] == "OMIM:100002" and 0 < best[1][0] < 1
    assert ph.ic["HP:0001263"] > ph.ic["HP:0001250"], "the rarer term carries more information"
    hpoa = rep.load_hpoa(os.path.join(DATA, "phenotype.hpoa"))
    assert hpoa["OMIM:100001"] == {"name": "Gene P syndrome", "onset": ["infantile"], "course": [],
                                   "inheritance": ["AD"], "n_features": 2}
    rows, html = run_report(["--hpo-genes", os.path.join(DATA, "p2g.txt"), "--hpo-terms", "HP:0001250,HP:0001263",
                             "--hpo-annotations", os.path.join(DATA, "phenotype.hpoa")])
    assert "best match: <b>Gene P syndrome</b> (OMIM:100001): 2 of 2 terms, 100% of the phenotype information; " \
           "onset infantile; AD" in html
    pm = [r for r in rows if r["category"] == "phenotype_match"]
    assert pm and pm[0]["gene"] == "GENEP" and pm[0]["genotype"] == "OMIM:100001"
    assert "Diseases matching the phenotype in genes with a finding" in html
    _rows, html = run_report(["--hpo-genes", os.path.join(DATA, "p2g.txt"),
                              "--hpo-annotations", os.path.join(DATA, "phenotype.hpoa")])
    assert "HPO: Phenylketonuria: onset congenital; AR" in html, "disease features without patient terms"


def sam(name, pos, cigar, seq):
    return "\t".join([name, "99", "1", str(pos), "60", cigar, "=", str(pos + 100), "200", seq, "I" * len(seq)])


def test_read_alleles():
    def var(pos, ref, alt):
        v = rep.Variant()
        v.chrom, v.pos, v.ref, v.alt = "1", pos, ref, alt
        return v
    snv, dele, ins = var(103, "C", "T"), var(106, "GA", "G"), var(108, "A", "AT")
    # ref: 101 AAC GTG AAC 109; read with T at 103, deletion of A at 107 and insertion of T after 108
    r = rep.read_alleles(101, "6M1D1M1I2M", "AATGTGATCC", (snv, dele, ins))
    assert r == {snv.key(): "alt", dele.key(): "alt", ins.key(): "alt"}
    r = rep.read_alleles(101, "10M", "AACGTGAACC", (snv, dele, ins))
    assert r == {snv.key(): "ref", dele.key(): "ref", ins.key(): "ref"}
    assert rep.read_alleles(104, "5M", "GTGAA", (snv,)) == {snv.key(): None}, "not covered"


def test_phase_pair():
    def var(pos, ref, alt):
        v = rep.Variant()
        v.chrom, v.pos, v.ref, v.alt, v.zyg = "1", pos, ref, alt, "het"
        return v
    a, b = var(103, "C", "T"), var(110, "G", "A")
    trans = [sam(f"r{i}", 101, "12M", "AATGTGAACGTT") for i in range(3)] + \
            [sam(f"s{i}", 101, "12M", "AACGTGAACATT") for i in range(3)]
    old = rep.run_samtools
    try:
        rep.run_samtools = lambda args: "\n".join(trans)
        assert rep.phase_pair("x.bam", "", a, b) == ("trans", 0, 6)
        rep.run_samtools = lambda args: "\n".join([sam(f"r{i}", 101, "12M", "AATGTGAACATT") for i in range(5)])
        assert rep.phase_pair("x.bam", "", a, b)[0] == "cis"
        assert rep.phase_pair("x.bam", "", a, var(5000, "G", "A"))[0] == "too far apart"
        assert "in trans" in rep.phase_text(("trans", 0, 6)) and "test the parents" in rep.phase_text(("unclear", 1, 1))
    finally:
        rep.run_samtools = old


def test_decompose():
    assert rep.decompose(100, "TCC", "TTC") == [(101, "C", "T")], "MNP split into SNVs"
    assert rep.decompose(100, "ACGT", "AGGA") == [(101, "C", "G"), (103, "T", "A")]
    assert rep.decompose(100, "ACCT", "ACT") == [(100, "AC", "A")], "suffix then prefix trimmed, anchor kept"
    assert rep.decompose(100, "G", "GA") == [(100, "G", "GA")]
    p = rep.load_parent_vcf(os.path.join(DATA, "mother.vcf"))
    assert p[("1", 5000006, "C", "T")][0] == "het" and p[("1", 5000000, "ACGTAAC", "G")][0] == "het", "1/2 split"


def trio_report(extra=()):
    return run_report(["--mother-vcf", os.path.join(DATA, "mother.vcf"), "--father-vcf", os.path.join(DATA, "father.vcf"),
                       "--hpo-genes", os.path.join(DATA, "p2g.txt"), "--hpo-terms", "HP:0001250,HP:0001263", *extra])


def test_trio_origin():
    rows, html = trio_report(["--affected-parents", "none"])
    x = next(r for r in rows if r["gene"] == "GENEX")
    assert x["category"] == "candidate_inheritance_not_met" and "inherited from the unaffected father" in x["note"]
    assert "inherited from the mother" in next(r["note"] for r in rows if r["gene"] == "PAH")
    assert "inherited from the father" in next(r["note"] for r in rows if r["gene"] == "MUTYH")
    p = next(r for r in rows if r["gene"] == "GENEP" and r["category"].startswith("candidate"))
    assert "possible de novo" in p["note"] and "PM6_Supporting" in p["note"], "no parental reads: assumed de novo"
    assert any(r["category"] == "de_novo_possible" and r["gene"] == "GENEP" for r in rows)
    assert "De novo variants (trio)" in html and "Too few common sites" in html
    rows, _ = trio_report(["--affected-parents", "father"])
    x = next(r for r in rows if r["gene"] == "GENEX")
    assert x["category"] == "candidate" and "inherited from the affected father" in x["note"]
    rows, html = run_report(["--father-vcf", os.path.join(DATA, "father.vcf")])
    assert "Only one parent given" in html and not any(r["category"].startswith("de_novo") for r in rows)


def test_trio_denovo_cluster():
    """three parent-absent changes within 10 bp (reads of a paralogous copy): possibly de novo, no de novo points"""
    out = tempfile.mkdtemp()
    vcf = os.path.join(out, "cluster.vcf")
    with open(os.path.join(DATA, "annotated.vcf")) as f, open(vcf, "w") as w:
        for line in f:
            w.write(line)
            if line.startswith("2\t2000100\t"):
                for pos, ref, alt in ((2000104, "C", "T"), (2000108, "G", "T")):
                    t = line.split("\t")
                    t[1], t[3], t[4] = str(pos), ref, alt
                    t[7] = t[7].replace("p.Arg67His", f"p.Gly{pos - 2000100 + 67}Val").replace("SpliceAI=A|", f"SpliceAI={alt}|")
                    t[7] = t[7].replace("ANN=A|", f"ANN={alt}|")
                    w.write("\t".join(t))
                t = line.split("\t")  # a heterozygous call without reference reads (other allele: another variant)
                t[1], t[9] = "3000100", "0/1:40:0,40\n"
                w.write("\t".join(t))
    html, tsv = os.path.join(out, "r.html"), os.path.join(out, "r.tsv")
    rep.main(["--vcf", vcf, "--gencc", os.path.join(DATA, "gencc.tsv"), "--constraint", os.path.join(DATA, "constraint.tsv"),
              "--mother-vcf", os.path.join(DATA, "mother.vcf"), "--father-vcf", os.path.join(DATA, "father.vcf"),
              "--hpo-genes", os.path.join(DATA, "p2g.txt"), "--hpo-terms", "HP:0001250,HP:0001263",
              "--affected-parents", "none", "--html", html, "--tsv", tsv])
    rows = list(csv.DictReader(open(tsv), delimiter="\t"))
    dn = [r for r in rows if r["category"].startswith("de_novo") and r["gene"] == "GENEP"]
    assert len(dn) == 4 and all(r["category"] == "de_novo_possible" for r in dn)
    assert sum("paralogous copy" in r["note"] for r in dn) == 3
    assert "no reference reads" in next(r["note"] for r in dn if r["pos"] == "3000100")
    assert not any("PM6" in r["note"] or "PS2" in r["note"] for r in rows if r["gene"] == "GENEP")
    assert "4 listed variants lie in a cluster" in open(html).read()
    s = [rep.Variant() for _ in range(4)]
    for v, p in zip(s, (100, 104, 108, 200)):
        v.chrom, v.pos = "1", p
    assert rep.denovo_clusters(s) == s[:3] and rep.denovo_clusters(s[:2] + s[3:]) == []
    m = rep.Variant()
    m.zyg, m.dp, m.ab = "het", 120, 0.267
    assert rep.mosaic_p(m) < 1e-3, "32 of 120 reads: below a heterozygote"
    m.dp, m.ab = 40, 0.35
    assert rep.mosaic_p(m) > 1e-3, "14 of 40 reads: consistent with a heterozygote"


def test_trio_reads_and_phase():
    def var(chrom, pos, ref, alt, zyg="het"):
        v = rep.Variant()
        v.chrom, v.pos, v.ref, v.alt, v.zyg = chrom, pos, ref, alt, zyg
        return v
    t = rep.Trio(os.path.join(DATA, "mother.vcf"), os.path.join(DATA, "father.vcf"), "m.bam", "f.bam")
    counts = {("mother", "2:2000100:G>A"): (0, 30), ("father", "2:2000100:G>A"): (1, 25),
              ("mother", "3:5:G>A"): (0, 8), ("father", "3:5:G>A"): (0, 30),
              ("mother", "3:6:G>A"): (6, 20), ("father", "3:6:G>A"): (0, 30)}
    t.counts = lambda who, v: counts.get((who, v.key()))
    assert t.origin(var("2", 2000100, "G", "A"), "female")[0] == "de novo", "parents' reads: 0 and 1 alt"
    assert t.origin(var("3", 5, "G", "A"), "female")[0] == "possible de novo", "mother has too few reads"
    assert t.origin(var("3", 6, "G", "A"), "female")[0] == "maternal", "mother's reads carry it, not called"
    assert t.origin(var("1", 1000100, "C", "T", "hom"), "female")[0] == "unknown"
    m, f = var("12", 102840474, "T", "C"), var("1", 1000100, "C", "T")
    m.gene = f.gene = "G"
    assert rep.trio_phase(t, m, f, "female") == "trans", "one from each parent"
    m2 = var("1", 45331556, "C", "T")
    assert rep.trio_phase(t, f, m2, "female") == "cis", "both paternal"
    assert rep.de_novo_codes("de novo", True, True) == ["PS2_Moderate"]
    assert rep.de_novo_codes("de novo", True, True, parentage_ok=False) == []
    assert rep.de_novo_codes("possible de novo", True, True) == ["PM6_Supporting"]
    assert rep.de_novo_codes("de novo", False, True) == [] and rep.de_novo_codes("de novo", True, False) == []


def test_sample_name_from_vcf_before_dataset_label():
    # in the workflow the dataset label is the renamed step output, not the patient (0.34.1)
    _, html = run_report(["--dataset-name", "Annotated variants (VCF)"])
    assert "TEST1" in html and "Sample Annotated variants" not in html
    _, html = run_report(["--sample-name", "P7", "--dataset-name", "Annotated variants (VCF)"])
    assert "Sample P7" in html or "P7" in html


if __name__ == "__main__":
    failed = 0
    for name, fn in sorted(globals().items()):
        if name.startswith("test_") and callable(fn):
            try:
                fn()
                print(f"ok   {name}")
            except AssertionError as e:
                failed += 1
                print(f"FAIL {name}: {e}")
    sys.exit(1 if failed else 0)


def _cnv_inputs(d):
    """Synthetic wes_cnv outputs: calls, summary, ClinGen regions and both parents' per-target ratios."""
    cols = ["sample", "chrom", "start", "end", "length_bp", "type", "copy_number", "normal_copies", "targets",
            "mean_ratio", "log10_bf", "segdup_fraction", "panel_carriers", "confidence", "genes"]
    calls = [
        ("13", 32315000, 32400000, "DEL", 1, 27, 0.5, 40.0, 0.0, 0, "high", "BRCA2:27/27"),  # whole HI-3 gene
        ("12", 102860000, 102900000, "DEL", 1, 3, 0.48, 9.0, 0.0, 0, "high", "PAH:3/13"),  # + PAH P het: comp. het?
        ("1", 1000, 5000, "DEL", 1, 4, 0.5, 8.0, 0.0, 0, "high", "GENEX:2/9"),  # inside a benign population region
        ("22", 22100000, 22200000, "DEL", 1, 6, 0.5, 12.0, 0.0, 0, "high", "IGLL5:1/1"),  # IGL locus
        ("16", 74410535, 74412246, "DEL", 1, 4, 0.52, 7.0, 0.9, 0, "low: segmental duplication", "CLEC18B:2/4"),
    ]
    p = os.path.join(d, "calls.tsv")
    with open(p, "w") as f:
        f.write("##wes_cnv 0.1.0; panel 6 samples\n#" + "\t".join(cols) + "\n")
        for c, s, e, t, cn, n, r, bf, sdf, pc, conf, genes in calls:
            f.write("\t".join(map(str, ["S", c, s, e, e - s, t, cn, 2, n, r, bf, sdf, pc, conf, genes])) + "\n")
    js = os.path.join(d, "summary.json")
    with open(js, "w") as f:
        f.write('{"status": "analysed", "panel": ["A", "B", "C", "D", "E", "F"], "targets_used": 190000, '
                '"ratio_sd_autosomes": 0.16, "sex_complement": "XY", "chromosome_dosage": {"21": 1.48, "1": 1.0}, '
                '"aneuploidy": ["chromosome 21: gain of a whole copy (trisomy), median ratio 1.48"]}')
    reg = os.path.join(d, "regions.tsv")
    with open(reg, "w") as f:
        f.write("#ClinGen Region Curation Results\n#ISCA ID\tISCA Region Name\tcytoBand\tGenomic Location\t"
                "Haploinsufficiency Score\tHaploinsufficiency Description\tTriplosensitivity Score\n")
        f.write("ISCA-1\t1p36 population region\t1p36.33\tchr1:500-9000\t40\tDosage sensitivity unlikely\t40\n")
        f.write("ISCA-2\t13q13 test region\t13q13.1\tchr13:32300000-32410000\t3\tSufficient evidence\t1\n")
    parents = []
    for who, r_brca2 in (("mother", 1.01), ("father", 0.98)):
        t = os.path.join(d, f"{who}.targets.tsv")
        with open(t, "w") as f:
            f.write("chrom\tstart\tend\tdepth\tpanel_depth\tratio\tsd\tused\tcall_copy\tgc\n")
            for i in range(27):  # BRCA2: normal in both parents -> de novo
                s = 32315000 + i * 3000
                f.write(f"13\t{s}\t{s + 150}\t50\t50\t{r_brca2}\t0.1\t1\t2\t0.4\n")
            for i in range(3):  # PAH: the mother carries the deletion
                s = 102860000 + i * 10000
                f.write(f"12\t{s}\t{s + 150}\t50\t50\t{0.5 if who == 'mother' else 1.0}\t0.1\t1\t"
                        f"{1 if who == 'mother' else 2}\t0.4\n")
        parents += [f"--{who}-cnv", t]
    return ["--cnv-calls", p, "--cnv-summary", js, "--clingen-regions", reg,
            "--clingen-dosage", os.path.join(DATA, "clingen_dosage.tsv"), *parents, "--affected-parents", "none"]


def test_cnv_interpretation():
    d = tempfile.mkdtemp()
    rows, html = run_report(_cnv_inputs(d))
    cnv = {r["gene"]: r for r in rows if r["category"].startswith("cnv")}
    b = cnv["BRCA2"]
    assert b["category"] == "cnv_pathogenic" and b["chrom"] == "13" and b["alt"] == "<DEL>", b
    assert "2A +1.00" in b["note"] and "5A" in b["note"] and "de novo" in b["note"], "whole HI-3 gene/region, de novo"
    assert "heterozygous loss in a dominant gene" in b["note"]
    p = cnv["PAH"]
    assert "possible compound heterozygote" in p["note"] and "inherited (unaffected)" in p["note"] \
        and "5B -0.30" in p["note"], "PAH deletion from the mother plus a pathogenic PAH variant"
    assert "2F -1.00" in cnv["GENEX"]["note"] and cnv["GENEX"]["category"] == "cnv_high_confidence", \
        "inside a ClinGen population region: benign evidence, not of interest"
    assert cnv["IGLL5"]["confidence"].startswith("low") and "IGL locus" in cnv["IGLL5"]["note"]
    assert cnv["CLEC18B"]["category"] == "cnv_low_confidence"
    assert "<h2>4. Copy-number variants and chromosome dosage</h2>" in html
    assert "Down syndrome" in html and "Chromosome dosage</b>: <b>chromosome 21" in html
    assert "<h2>5. Secondary findings" in html and "<h2>13. Methods" in html


def test_cnv_not_analysed():
    d = tempfile.mkdtemp()
    p = os.path.join(d, "calls.tsv")
    with open(p, "w") as f:
        f.write("##wes_cnv 0.1.0; not analysed: 1 panel samples other than S (at least 3 of the same kit are needed)\n"
                "#sample\tchrom\tstart\tend\n")
    rows, html = run_report(["--cnv-calls", p])
    assert not [r for r in rows if r["category"].startswith("cnv")]
    assert "Not analysed: not analysed: 1 panel samples" not in html and "at least 3 of the same kit" in html
    rows, html = run_report()
    assert "no copy-number calls given" in html


def _upd_trio(event=None, seed=3, n=300, step=200_000, chroms=("1", "2", "7", "15", "21")):
    """Synthetic trio of common SNVs (AF 0.3) spaced `step` apart. event: (chrom, kind, donor) with kind iso | het |
    tri (two donor alleles plus one of the other parent). Returns (child variants, Trio, Covered)."""
    import random
    rng = random.Random(seed)
    trio = rep.Trio()
    trio.vcf = {"mother": {}, "father": {}}
    kids, rows = [], []
    for c in chroms:
        for i in range(n):
            pos = 1_000_000 + i * step
            k = (c, pos, "A", "G")
            g = {w: (rng.random() < 0.3) + (rng.random() < 0.3) for w in ("mother", "father")}
            for w, a in g.items():
                if a:
                    trio.vcf[w][k] = ("hom" if a == 2 else "het", 40, a / 2, 60.0)
            take = lambda w: rng.random() < g[w] / 2
            if event and event[0] == c:
                donor, other = event[2], rep.OTHER[event[2]]
                alt, tot = {"iso": (2 * take(donor), 2), "het": (g[donor], 2),
                            "tri": (g[donor] + take(other), 3)}[event[1]]
            else:
                alt, tot = take("mother") + take("father"), 2
            rows.append((c, pos - 11, pos + 10, "t", {"20X": 21}))
            if alt:
                v = rep.Variant()
                v.chrom, v.pos, v.ref, v.alt, v.af, v.qual, v.dp = c, pos, "A", "G", 0.3, 60.0, 40
                v.zyg, v.ab, v.anns, v.gene = ("hom" if alt == tot else "het"), alt / tot, [], ""
                kids.append(v)
    return kids, trio, rep.Covered(rows)


def test_upd_isodisomy_and_heterodisomy():
    kids, trio, cov = _upd_trio()
    assert rep.upd_scan(kids, trio, "male", cov)[0] == [], "a normal trio: no UPD"
    kids, trio, cov = _upd_trio(("15", "iso", "mother"))
    segs, _ = rep.upd_scan(kids, trio, "male", cov)
    assert [(d["chrom"], d["from"], d["kind"]) for d in segs] == [("15", "mother", "isodisomy")]
    assert segs[0]["disorder"].startswith("Prader-Willi") and segs[0]["end"] - segs[0]["start"] > 40_000_000
    assert "maternal isodisomy of chromosome 15" in rep.upd_label(segs[0])
    kids, trio, cov = _upd_trio(("7", "het", "father"))
    segs, _ = rep.upd_scan(kids, trio, "male", cov)
    assert [(d["chrom"], d["from"], d["kind"]) for d in segs] == [("7", "father", "heterodisomy")]
    assert segs[0]["disorder"] == "", "paternal UPD7 has no known imprinting disorder"
    kids, trio, cov = _upd_trio(("15", "iso", "mother"))
    cnv = [{"chrom": "15", "start": 0, "end": 100_000_000, "type": "DEL", "confidence": "high"}]
    assert rep.upd_scan(kids, trio, "male", cov, cnv)[0][0]["deletion"], "a CNV deletion explains it"


def test_upd_ignores_error_clusters():
    kids, trio, cov = _upd_trio()
    for i in range(12):  # 12 Mendelian errors within 60 kb (a paralogous locus): one event, not UPD
        v = rep.Variant()
        v.chrom, v.pos, v.ref, v.alt, v.af, v.qual, v.dp = "2", 5_000_001 + 5000 * i, "C", "T", 0.3, 60.0, 40
        v.zyg, v.ab, v.anns, v.gene = "hom", 1.0, [], ""
        kids.append(v)
    assert rep.upd_scan(kids, trio, "male", cov)[0] == []


def test_aneuploidy_and_x_origin():
    kids, trio, _cov = _upd_trio(("21", "tri", "mother"), n=400)
    share, n = rep.gain_origin(kids, trio, "21")
    assert 0.6 < share < 0.75 and n >= 10 and "extra copy maternal" in rep.gain_origin_text((share, n))
    kids, trio, _cov = _upd_trio(("21", "tri", "father"), n=400)
    assert "extra copy paternal" in rep.gain_origin_text(rep.gain_origin(kids, trio, "21"))
    kids, trio, _cov = _upd_trio(n=400)
    assert "unclear" in rep.gain_origin_text(rep.gain_origin(kids, trio, "21")), "two copies: allele balance 0.5"
    assert "not determined" in rep.gain_origin_text(None)
    kx, tx, cx = _upd_trio(chroms=("X",))
    xp = rep.x_parents(kx, tx, cx)
    assert xp["mother"][0] > 0.9 and xp["father"][0] > 0.9, "a female: one X from each parent"
    male = [v for v in kx if not tx.vcf["father"].get((v.chrom, v.pos, v.ref, v.alt))
            or tx.vcf["mother"].get((v.chrom, v.pos, v.ref, v.alt))]
    assert "no X from the father" in rep.x_parents_text(rep.x_parents(male, tx, cx))


def _write_tsv(rows, path):
    cols = list(rows[0].keys())
    with open(path, "w") as f:
        f.write("\t".join(cols) + "\n")
        for r in rows:
            f.write("\t".join(r[c] for c in cols) + "\n")


def test_reanalysis_changes():
    rows, _ = run_report()
    tmp = tempfile.mkdtemp()
    same = os.path.join(tmp, "same.tsv")
    _write_tsv(rows, same)
    again, html = run_report(["--previous-tsv", same])
    assert not [r for r in again if r["category"].startswith("change_")]  # same inputs: nothing changed
    assert "0</b> new, <b>0</b> changed and <b>0</b> no longer" in html

    prev = [dict(r) for r in rows if r["category"] != "report_meta"]
    prev = [r for r in prev if r["gene"] != "PLN"]  # PLN: new diagnostic and secondary finding
    for r in prev:
        if r["gene"] == "BRCA2":  # BRCA2: previously a VUS in ClinVar, listed as a candidate
            r.update(category="candidate", clinvar="Uncertain_significance")
        if r["gene"] == "CYP2C9":
            r["genotype"] = "*1/*3"
    gone = dict(prev[0], gene="GENEZ", chrom="3", pos="3000100", ref="A", alt="G", category="diagnostic")
    called = dict(prev[0], gene="GENEX", chrom="1", pos="1000100", ref="C", alt="T", category="diagnostic",
                  clinvar="Likely_pathogenic")
    prev = [r for r in prev if r["gene"] != "GENEX"] + [gone, called]
    old = os.path.join(tmp, "old.tsv")
    _write_tsv(prev, old)
    cur, html = run_report(["--previous-tsv", old, "--previous-name", "report of 2025"])
    ch = {(r["category"], r["gene"]): r["note"] for r in cur if r["category"].startswith("change_")}
    assert ("change_new", "PLN") in ch and "tier 3" in ch[("change_new", "PLN")]
    assert "ClinVar Pathogenic (was Uncertain significance)" in ch[("change_changed", "BRCA2")]
    assert "genotype *1/*1 (was *1/*3)" in ch[("change_changed", "CYP2C9")]
    assert "no longer in the variant calls" in ch[("change_removed", "GENEZ")]
    assert "ClinVar not listed (was Likely pathogenic)" in ch[("change_changed", "GENEX")]
    assert "Changes since the previous report" in html and "report of 2025" in html
    assert "a version before 0.10.0" in html  # no report_meta rows in the old TSV
    assert "another sample" not in html
    assert len([k for k in ch if k[1] not in ("PLN", "BRCA2", "CYP2C9", "GENEZ", "GENEX")]) == 0


def test_plain_changes():
    """the plain-language summary names every changed result and finding to review"""
    def ch(kind, tier, name, why=""):
        return {"kind": kind, "tier": tier, "name": name, "before": "candidate", "now": "diagnostic finding", "why": why}
    ok = {"same_sample": True, "found": 30, "sites": 30}
    t = [x.text for x in rep.plain_changes([ch("new", 3, "GENEA p.X"), ch("changed", 3, "GENEB p.Y", "ClinVar changed"),
                                            ch("removed", 2, "GENEC p.Z", "no longer called"), ch("new", 1, "GENED")],
                                           ok, {"date": "2026-11-01"})]
    assert t[0] == "New result: GENEA p.X: diagnostic finding."
    assert t[1] == "Changed result: GENEB p.Y. Before: candidate. Now: diagnostic finding. Why: ClinVar changed."
    assert t[2].startswith("No longer reported (finding to review): GENEC p.Z. Before: candidate.")
    assert t[3].startswith("1 other listed variant changed") and len(t) == 4
    many = rep.plain_changes([ch("new", 3, f"G{i}") for i in range(40)] + [ch("new", 2, f"H{i}") for i in range(30)], ok, {})
    assert len([x for x in many if x.text.startswith("New result")]) == 40  # results are never cut
    assert "5 more findings to review" in many[-1].text
    assert "Nothing changed since the previous report of 2026-11-01" in rep.plain_changes([], ok, {"date": "2026-11-01"})[0].text
    hom = dict(ch("changed", 3, "GENEB"), before="candidate; 0/1", now="carrier; 1/1")
    assert "Before: candidate; one copy. Now: carrier; two copies." in rep.plain_changes([hom], ok, {})[0].text
    other = rep.plain_changes([ch("new", 3, "GENEA")], {"same_sample": False, "found": 5, "sites": 30}, {})
    assert len(other) == 1 and "another person" in other[0].text and "GENEA" not in other[0].text
    for c in ("repeat_expansion", "smn_absent", "mito_pathogenic", "hba_disease"):
        assert rep.change_tier(c) == 3


def test_reanalysis_other_sample():
    rows, _ = run_report()
    tmp = tempfile.mkdtemp()
    meta = [r for r in rows if r["category"] == "report_meta"]
    first = next(r for r in rows if r["category"] != "report_meta" and r["pos"])
    other = [dict(first, pos=str(5_000_000 + i), gene=f"OTHER{i}", gnomad_af="absent") for i in range(24)]
    path = os.path.join(tmp, "other.tsv")
    _write_tsv(meta + other, path)
    _, html = run_report(["--previous-tsv", path])
    assert "the previous report is probably of another sample" in html


def test_hgvs_g():
    v = rep.Variant()
    v.chrom, v.pos, v.ref, v.alt = "1", 1000, "C", "T"
    assert rep.hgvs_g(v) == "NC_000001.11:g.1000C>T"
    # reference ...G[A]AAAT...: POS 1000 is the G (offset 2 in seq)
    seq, off = "TTGAAAATCC", 2
    v.ref, v.alt = "GA", "G"  # one A deleted: 3'-most A is at 1004
    assert rep.hgvs_g(v, (seq, off)) == "NC_000001.11:g.1004del"
    assert rep.hgvs_g(v).endswith("g.1001del (not 3'-shifted)")
    v.ref, v.alt = "G", "GA"  # one more A: a duplication of the last A
    assert rep.hgvs_g(v, (seq, off)) == "NC_000001.11:g.1004dup"
    v.ref, v.alt = "G", "GC"  # C inserted between G and A: not a copy of a neighbour
    assert rep.hgvs_g(v, (seq, off)) == "NC_000001.11:g.1000_1001insC"
    seq2 = "TTGCACAGG"  # POS 1000 = G; CA CA repeat; inserting CA after G -> dup of the last CA (1003_1004)
    v.ref, v.alt = "G", "GCA"
    assert rep.hgvs_g(v, (seq2, 2)) == "NC_000001.11:g.1003_1004dup"
    v.chrom, v.ref, v.alt = "X", "GAT", "GCC"
    assert rep.hgvs_g(v) == "NC_000023.11:g.1001_1002delinsCC"


def test_mane_and_disease_context():
    extra = ["--mane", os.path.join(DATA, "mane.tsv"), "--gene-disease", os.path.join(DATA, "gene_disease.tsv")]
    rows, html = run_report(extra)
    brca2 = next(r for r in rows if r["gene"] == "BRCA2")
    assert brca2["hgvs_refseq"].startswith("NM_000059.4:c.1234C>T") and brca2["transcript"] == "TXB"
    assert "TXB (MANE Select)" in html
    pah = [r for r in rows if r["gene"] == "PAH" and r["category"] != "ranked_gene"]
    assert pah and all("check the numbering" in r["hgvs_refseq"] for r in pah), \
        "MANE pairs TXP.2, SnpEff annotated TXP: the RefSeq name carries a warning"
    assert brca2["hgvs_g"] == "NC_000013.11:g.32340301C>T"
    assert "<h2>11. Disease context of the reported genes</h2>" in html
    assert "BRCA2-related Fanconi anemia" in html and "MONDO:0013697" in html
    assert "autosomal recessive: one allele found" in html, "BRCA2 het: carrier for Fanconi anemia"
    gener = next(r for r in rows if r["gene"] == "GENER")
    assert "PVS1" not in gener["acmg_codes"], "GENER: curated mechanism is gain of function only"
    rows0, _ = run_report()
    assert "PVS1" in next(r for r in rows0 if r["gene"] == "GENER")["acmg_codes"]
    assert "loss of function is not a curated mechanism" in html


def test_curated_moi_and_fit():
    rep.CURATED.clear()
    rep.CURATED.update(rep.load_gene_disease(os.path.join(DATA, "gene_disease.tsv"))[0])
    try:
        assert rep.curated_moi("BRCA2") == {"AD", "AR"}
        assert rep.curated_moi("GENER") == {"AD"}, "Orphanet's disease-group inheritance (AD,AR,XLR) is not used"
        assert rep.lof_not_mechanism("GENER") and not rep.lof_not_mechanism("PAH")
        v = _var("missense_variant")
        v.zyg, v.pos = "het", 100
        assert rep.genotype_fit(["AR"], [v], "female")[0] == "carrier"
        assert rep.genotype_fit(["AD"], [v], "female")[0] == "fits"
        v.chrom = "X"
        assert rep.genotype_fit(["XLR"], [v], "male")[0] == "fits"
        assert rep.genotype_fit(["XLR"], [v], "female")[0] == "carrier"
        w = _var("missense_variant")
        w.zyg, w.pos = "het", 200
        assert rep.genotype_fit(["AR"], [v, w], "female", "in cis (reads)")[0] == "carrier"
    finally:
        rep.CURATED.clear()


def test_vcep_rules():
    rep.VCEP.clear()
    rep.VCEP.update(rep.load_vcep_rules(os.path.join(DATA, "vcep_rules.tsv"))[0])
    try:
        adj = rep.vcep_adjust
        assert adj("BRCA2", ["PM2_supporting", "PP2", "PP3_Strong"], None)[0] == ["PM2_supporting", "PP3_Strong"], \
            "PP2 not used by the panel; the calibrated PP3 strength is kept (VCEP_KEEP_STRENGTH)"
        keep = rep.VCEP_KEEP_STRENGTH
        rep.VCEP_KEEP_STRENGTH = set()
        try:
            assert adj("BRCA2", ["PP3_Strong"], None)[0] == ["PP3_Supporting"], "with caps applied: Supporting only"
        finally:
            rep.VCEP_KEEP_STRENGTH = keep
        assert adj("BRCA2", ["PM2_supporting"], 0.0005)[0] == ["BS1"], "panel BS1 cut-off 0.0001"
        assert adj("BRCA2", ["BS1"], 0.002)[0] == ["BA1"], "panel BA1 cut-off 0.001 (default 5 %)"
        assert adj("GENER", ["PVS1", "PM2_supporting"], None)[0] == ["PM2_supporting"]
        assert adj("OTHER", ["PVS1", "PP2"], None)[0] == ["PVS1", "PP2"], "genes without a specification unchanged"
        assert rep.vcep_frequency("BRCA2") == {"BA1": 0.001, "BS1": 0.0001}
    finally:
        rep.VCEP.clear()


def test_vcep_and_erepo_in_report():
    extra = ["--vcep-rules", os.path.join(DATA, "vcep_rules.tsv"), "--erepo", os.path.join(DATA, "erepo_variants.tsv")]
    rows, html = run_report(extra)
    assert "ClinGen ENIGMA BRCA1 and BRCA2 VCEP: Likely Pathogenic" in html, "ERepo matched by genomic HGVS"
    assert "ClinGen VCEP rules: ENIGMA BRCA1 and BRCA2 VCEP v1.1" in html
    gener = next(r for r in rows if r["gene"] == "GENER")
    assert "PVS1" not in gener["acmg_codes"]
    meta = {r["gene"]: r["note"] for r in rows if r["category"] == "report_meta"}
    assert "vcep_rules" in meta and "erepo" in meta


def test_missense_policy():
    v = _var("missense_variant")
    v.am, v.revel = 0.995, 0.80
    assert rep.revel_code(0.80) == "PP3_Moderate" and rep.revel_code(0.01) == "BP4_Strong"
    assert rep.revel_code(0.29) == "BP4_Supporting" and rep.revel_code(0.5) is None
    assert rep.missense_code(v, "alphamissense") == "PP3_Strong"
    assert rep.missense_code(v, "revel") == "PP3_Moderate"
    assert rep.missense_code(v, "concordant") == "PP3_Moderate", "both pathogenic: the weaker strength"
    v.revel = 0.1
    assert rep.missense_code(v, "concordant") is None, "disagreeing predictors give no PP3/BP4"
    v.revel = None
    assert rep.missense_code(v, "concordant") == "PP3_Strong", "one score alone counts as itself"
    v.revel = 0.80
    assert rep.missense_code(v) == "PP3_Moderate", "default policy: REVEL first"


def test_cnv_collins_dosage():
    d = tempfile.mkdtemp()
    rows, _ = run_report(_cnv_inputs(d) + ["--collins-dosage", os.path.join(DATA, "collins_dosage.tsv")])
    pah = next(r for r in rows if r["category"].startswith("cnv") and r["gene"] == "PAH")
    assert "Collins et al. 2022 pHaplo): PAH 0.91" in pah["note"]
    brca2 = next(r for r in rows if r["category"].startswith("cnv") and r["gene"] == "BRCA2")
    assert "Collins" not in brca2["note"], "pHaplo 0.42 is below the 0.86 cut-off"


def test_mavedb_functional_evidence():
    rows, html = run_report(["--mave", os.path.join(DATA, "mave_evidence.tsv")])
    brca2 = next(r for r in rows if r["gene"] == "BRCA2" and r["acmg_codes"])
    assert "PS3_Moderate" in brca2["acmg_codes"] and "PS3_Strong" not in brca2["acmg_codes"], \
        "the clinical calibration is scored; the research-only one is shown, not scored"
    assert "MaveDB PS3 Strong (research only)" in html


def test_mitochondrial_section():
    rows, html = run_report(["--mito-tsv", os.path.join(DATA, "mito_calls.tsv"),
                             "--mito-json", os.path.join(DATA, "mito_summary.json")])
    assert "<h2>10. Mitochondrial DNA</h2>" in html
    assert "m.3243A&gt;G" in html and "MELAS" in html, "ClinVar pathogenic heteroplasmic variant listed"
    assert "carried, 100%" in html and "not assessable (2 reads)" in html and "not carried (33 reads)" in html
    cats = {(r["category"], r["gene"]) for r in rows}
    assert ("mito_pathogenic", "MT-TL1") in cats and ("pgx", "MT-RNR1") in cats
    assert "MT-RNR1 (aminoglycosides" not in html.split("<h2>8.")[0], "MT-RNR1 no longer listed as not assessed"
    _, html0 = run_report()
    assert "Not analysed: no mitochondrial calls given" in html0


def test_hla_section():
    rows, html = run_report(["--hla", os.path.join(DATA, "hla_summary.json")])
    sec = html.split("<h3>HLA alleles</h3>")[1].split("<h3>")[0]
    assert "B*38:01 / B*57:01" in sec and "IPD-IMGT/HLA 3.66.0" in sec
    assert "abacavir" in sec and "celiac disease" in sec
    cats = {(r["category"], r["gene"]) for r in rows}
    assert ("pgx", "HLA-B") in cats and ("hla_type", "HLA-DQA1") in cats
    assert ("hla_association", "HLA-DQ") not in cats and "not determined" in sec, \
        "DQA1 below the quality cut-off: DQ8 (celiac) is not determined, not reported as present"
    assert "HLA-A/HLA-B alleles" not in html, "HLA no longer listed as not assessed"
    _, html0 = run_report()
    assert "Not typed: no HLA types given" in html0 and "HLA-A/HLA-B alleles" in html0


def test_haplogroups():
    rows, html = run_report(["--mito-tsv", os.path.join(DATA, "mito_calls.tsv"),
                             "--mito-json", os.path.join(DATA, "mito_summary_haplogroup.json"),
                             "--yhaplo", os.path.join(DATA, "yhaplo_summary.json")])
    sec1 = html.split("<h2>1. Sample and data quality</h2>")[1].split("<h2>")[0]
    assert "mtDNA haplogroup (maternal lineage): <b>K1a1b1a</b>" in sec1
    assert "Y haplogroup (paternal lineage): <b>J-L816</b>" in sec1 and "ISOGG J1a2a1a2c1a1" in sec1
    assert "do not describe a person's ancestry" in sec1
    mt = html.split("<h2>10. Mitochondrial DNA</h2>")[1].split("<h2>")[0]
    assert "K1a1b1a*" in mt and "16093C" in mt and "310.1C global private mutation" in mt
    assert {("haplogroup", "mtDNA"), ("haplogroup", "Y")} <= {(r["category"], r["gene"]) for r in rows}
    y = json.load(open(os.path.join(DATA, "yhaplo_summary.json")))
    _, warn, _ = rep.lineage_items({}, y, "female")
    assert warn and "genetic sex is female" in warn[0]
    _, warn, _ = rep.lineage_items({}, {"status": "not typed", "y_x_ratio": 0.012, "note": "no Y"}, "male")
    assert warn and "few reads map to Y" in warn[0]
    items, warn, rows = rep.lineage_items({}, {}, "male")
    assert items == warn == rows == [], "nothing given: nothing shown"
    _, html0 = run_report()
    assert "haplogroup" not in html0.split("<h2>2.")[0]


def test_cnv_gnomad_frequency():
    d = tempfile.mkdtemp()
    rows, _ = run_report(_cnv_inputs(d) + ["--gnomad-cnv", os.path.join(DATA, "gnomad_cnv.vcf")])
    cnv = {r["gene"]: r for r in rows if r["category"].startswith("cnv")}
    assert "4O -1.00" in cnv["PAH"]["note"], "40 of 3,000 NFE exomes (1.3 %): common, benign evidence"
    assert "2 of 464,000 carriers" in cnv["BRCA2"]["note"] and "4O" not in cnv["BRCA2"]["note"]
    assert "not among the rare gnomAD v4.1 exome CNVs" in cnv["GENEX"]["note"]


def test_uniprot_features():
    _, html = run_report(["--uniprot-features", os.path.join(DATA, "uniprot_features.tsv")])
    assert "UniProt P51587: domain BRC repeat test (410-420); region Interaction with NPM1 (300-500)" in html, \
        "BRCA2 p.Gln412*: the narrower domain first"


def test_gnomad_coverage_and_pext():
    extra = ["--gnomad-coverage", os.path.join(DATA, "gnomad_coverage.tsv"), "--pext", os.path.join(DATA, "gnomad_pext.tsv")]
    rows, html = run_report(extra)
    brca2 = next(r for r in rows if r["gene"] == "BRCA2" and r["category"] == "diagnostic")
    assert "PM2" not in brca2["acmg_codes"], "absent from gnomAD where only 10 % of gnomAD exomes reach 20x"
    assert "absence uninformative, no PM2" in html
    gener = next(r for r in rows if r["gene"] == "GENER")
    assert "PVS1" in gener["acmg_codes"], "pext is shown, not scored (PEXT_LOW = None)"
    assert "pext 0.05 (highest tissue 0.05; gene max 0.90): little-expressed exon in GTEx" in html
    old = rep.PEXT_LOW
    rep.PEXT_LOW = 0.1
    try:
        rows, _ = run_report(extra)
        assert "PVS1" not in next(r for r in rows if r["gene"] == "GENER")["acmg_codes"]
    finally:
        rep.PEXT_LOW = old


def test_kir_section():
    rows, html = run_report(["--kir", os.path.join(DATA, "kir_summary.json")])
    sec = html.split("<h3>KIR genes</h3>")[1].split("<h2>")[0]
    assert "IPD-KIR 2.15.0" in sec and "Genotype: <b>Bx</b>" in sec
    assert "A/B / A/A" in sec and "<b>Neutral</b>" in sec, "KIR2DL2/2DS2 with KIR2DL3: Cen A/B; Tel A/A: score 1"
    assert "pair present" in sec and "C*06:02" in sec and "B*57:01" in sec
    assert ("kir_genotype", "KIR") in {(r["category"], r["gene"]) for r in rows}
    _, html0 = run_report()
    assert "Not typed: no KIR summary given" in html0


def test_bloodgroup_section():
    rows, html = run_report(["--bloodgroup", os.path.join(DATA, "bloodgroup_summary.json")])
    sec = html.split("<h3>Blood groups</h3>")[1].split("<h2>")[0]
    assert "RHD copies: 0" in sec and "<b>RhD negative</b>" in sec and "anti-D prophylaxis" in sec
    assert "<b>K- k+</b>" in sec and "not assessable from an exome" in sec, "M/N is shown as not assessable"
    r = next(r for r in rows if r["category"] == "blood_group")
    assert r["gene"] == "ABO/RHD" and "anti-D prophylaxis" in r["note"]
    assert "Blood group, predicted from the DNA: ABO O, RhD negative, Rh C/c, E/e C- c+ E- e+, Kell K- k+" in html
    _, html0 = run_report()
    assert "Not typed: no blood group summary given" in html0
    bg = json.load(open(os.path.join(DATA, "bloodgroup_summary.json")))
    for r in bg["systems"]:
        if r["system"] == "RHD":
            r.update(ambiguous=True, note="also fits if the sites without reads carry its variants: RhD variant")
        if r["system"] == "FY":
            r.update(ambiguous=True, note="also fits: Fy(a)+ Fy(b)-")
    p = os.path.join(tempfile.mkdtemp(), "bg.json")
    json.dump(bg, open(p, "w"))
    rows, _ = run_report(["--bloodgroup", p])
    note = next(r for r in rows if r["category"] == "blood_group")["note"]
    assert "More than one explanation fits the DNA for Duffy." in note
    assert "cannot be excluded for RhD." in note, "an alternative only at unread sites is said as such"
    txt = os.path.join(tempfile.mkdtemp(), "s.txt")
    run_report(["--bloodgroup", p, "--summary-txt", txt])
    assert "[confidence: moderate" in " ".join(open(txt).read().split()).split("Blood group, predicted")[1][:600]


def test_traits():
    p = os.path.join(DATA, "traits_summary.json")
    txt = os.path.join(tempfile.mkdtemp(), "s.txt")
    rows, html = run_report(["--traits", p, "--summary-txt", txt])
    sec = html.split("<h3>Biological traits</h3>")[1].split("<h2>")[0]
    assert "blue or other light" in sec and "MC1R p.Arg151Cys (rs1805007) C/T" in sec
    assert "FUT2 p.Ile140Phe (rs1047781) A/A; 1 not read" in sec, "an unread site is named"
    tr = {r["gene"]: r for r in rows if r["category"] == "trait"}
    assert len(tr) == 12 and "Secretor status" not in tr, "a trait that cannot be read is no finding"
    assert tr["CCR5 (HIV entry)"]["genotype"] == "one working copy"
    t = " ".join(open(txt).read().split())
    assert "BIOLOGICAL TRAITS AND AGE" in t and "Eye colour: blue or other light" in t
    assert "Not readable, too few reads: Secretor status." in t and "no acquired single-base variant" in t
    assert "Age: cannot be determined from an exome." in t and "depth 98% of the laboratory's other men" in t
    assert not [r for r in rows if r["category"] == "age_change"]
    d = json.load(open(p))
    d["age"] = {"age_in_years": None, "y_ratio": 0.6, "y_loss": True, "assessed": ["chromosome Y"],
                "findings": ["loss of chromosome Y in part of the blood cells (about 40 %)", "mosaic DNMT3A variant 2:1 C>T"]}
    q = os.path.join(tempfile.mkdtemp(), "t.json")
    json.dump(d, open(q, "w"))
    rows, html = run_report(["--traits", q, "--summary-txt", txt])
    t = " ".join(open(txt).read().split())
    assert len([r for r in rows if r["category"] == "age_change"]) == 2
    assert "Age-related change in the blood: loss of chromosome Y" in t and "no loss of chromosome Y" not in t
    meta = {r["gene"]: r["note"] for r in rows if r["category"] == "report_meta"}
    assert "not stated" not in meta["plain_summary"], meta["plain_summary"]
    d["age"] = {"age_in_years": None, "y_loss": "not applicable", "findings": [], "assessed": []}
    json.dump(d, open(q, "w"))
    _, html = run_report(["--traits", q])
    assert "Neither could be checked in this run" in html


def test_ancestry_line():
    rows, html = run_report(["--ancestry", os.path.join(DATA, "ancestry_summary.json")])
    li = html.split("Genetic ancestry group (closest gnomAD group): ")[1].split("</li>")[0]
    assert "<b>non-Finnish European</b>" in li and "non-Finnish European 84% &plusmn; 2" in li
    assert "Middle Eastern 6%" in li and "East Asian" not in li, "shares under 5% are not listed"
    assert "not ethnicity" in li and "8,874 common coding SNVs" in li
    r = next(r for r in rows if r["category"] == "ancestry")
    assert r["gene"] == "gnomAD group" and r["genotype"].startswith("non-Finnish European; non-Finnish European 84%")
    assert "Genetic ancestry: the DNA is most similar to the gnomAD reference group(s) non-Finnish European" in html
    _, html0 = run_report()
    assert "genetic ancestry group" in html0.split("Not analysed in this run")[1][:2000]
    anc = json.load(open(os.path.join(DATA, "ancestry_summary.json")))
    anc.update(group="admixed", min_share=0.5, proportions={"nfe": 0.45, "afr": 0.40, "amr": 0.15})
    p = os.path.join(tempfile.mkdtemp(), "anc.json")
    json.dump(anc, open(p, "w"))
    txt = os.path.join(tempfile.mkdtemp(), "s.txt")
    _, html = run_report(["--ancestry", p, "--summary-txt", txt])
    assert "<b>admixed (no gnomAD group reaches 50%)</b>" in html
    t = " ".join(open(txt).read().split())
    assert "Genetic ancestry:" in t and "[confidence: moderate" in t.split("Genetic ancestry:")[1][:600]
    for upd, conf in (({"group": "asj", "named_by": "related groups", "proportions": {"asj": .33, "nfe": .32, "mid": .2,
                        "fin": .08, "sas": .05}}, "moderate"),
                      ({"group": "nfe", "named_by": "share", "proportions": {"nfe": .55, "afr": .45}}, "moderate"),
                      ({"group": "nfe", "named_by": "share", "proportions": {"nfe": .65, "fin": .2, "asj": .15}}, "high")):
        anc.update(upd)
        json.dump(anc, open(p, "w"))
        _, html = run_report(["--ancestry", p, "--summary-txt", txt])
        t = " ".join(open(txt).read().split())
        assert f"[confidence: {conf}" in t.split("Genetic ancestry:")[1][:700], upd
        assert ("closely related groups; closest: Ashkenazi Jewish" in html) == (upd["group"] == "asj")
    anc.update(group="not assessed", sites_with_reads=120)
    json.dump(anc, open(p, "w"))
    rows, html = run_report(["--ancestry", p])
    assert "Genetic ancestry group: not assessed" in html and not [r for r in rows if r["category"] == "ancestry"]


def test_gene_panels():
    hpo = ["--hpo-genes", os.path.join(DATA, "p2g.txt"), "--hpo-terms", "HP:0001250,HP:0001263"]
    rows, html = run_report(["--panels", os.path.join(DATA, "panels.tsv"), "--panel-ids", "R59, au:3, ge:99"] + hpo)
    sec = html.split("<h2>Gene panels</h2>")[1].split("<h2>")[0]
    assert "GE 1 Epilepsy test panel v2.1 (R59)" in sec and "AU 3 Breast cancer test v1.5" in sec
    assert "Panels not found in the snapshot: ge:99" in sec
    assert "Panels suggested by the patient's phenotype" in sec and sec.index("Epilepsy test panel", sec.index(
        "suggested")) < sec.index("Phenylketonuria test", sec.index("suggested")), "GENEP explains both terms"
    brca2 = [r for r in rows if r["gene"] == "BRCA2" and r["category"] == "diagnostic"]
    assert brca2 and brca2[0]["panel"].startswith("green in AU 3 Breast cancer test")
    assert any(r["panel"] == "not in the applied panels" for r in rows if r["gene"] == "PAH")
    assert "panel: green" in html and "not in panel" in html
    assert {"panel_applied", "panel_suggested"} <= {r["category"] for r in rows}
    rows_r, html_r = run_report(["--panels", os.path.join(DATA, "panels.tsv"), "--panel-ids", "R59",
                                 "--panel-scope", "restrict"])
    assert not [r for r in rows_r if r["category"] == "diagnostic" and r["gene"] == "BRCA2"], \
        "restrict: BRCA2 is outside the R59 panel"
    assert "Not listed because outside the panels" in html_r and "BRCA2" in html_r.split("Not listed because")[1]
    assert [r for r in rows_r if r["category"].startswith("acmg_sf") and r["gene"] == "BRCA2"], \
        "secondary findings are reported regardless of the panels"
    _, html0 = run_report()
    assert "<h2>Gene panels</h2>" not in html0 and "panel:" not in html0


def test_cadd_codes():
    """CADD PHRED at the ClinGen-calibrated cut-offs (Pejaver et al. 2022, Table 2) and the missense policies."""
    assert rep.cadd_code(28.1) == "PP3_Moderate" and rep.cadd_code(28.09) == "PP3_Supporting"
    assert rep.cadd_code(25.3) == "PP3_Supporting" and rep.cadd_code(25.29) is None
    assert rep.cadd_code(22.7) == "BP4_Supporting" and rep.cadd_code(22.71) is None
    assert rep.cadd_code(17.3) == "BP4_Moderate" and rep.cadd_code(0.15) == "BP4_Strong"
    assert rep.cadd_code(None) is None

    class V:
        am, revel, cadd, ref, alt = None, None, 30.0, "A", "G"
    assert rep.missense_code(V(), "revel") is None, "no REVEL, no AlphaMissense: nothing under the old policy"
    assert rep.missense_code(V(), "revel_cadd") == "PP3_Moderate", "CADD fills in"
    v = V()
    v.revel = 0.10
    assert rep.missense_code(v, "revel_cadd") == "BP4_Moderate", "REVEL first when it has a score"
    assert rep.missense_code(v, "cadd") == "PP3_Moderate"
    d = V()
    d.ref, d.alt = "ATCT", "A"
    assert rep.missense_code(d, "revel_cadd") is None, "in-frame deletion: CADD is calibrated on missense SNVs only"


def test_mosaic_section():
    rows, html = run_report(["--mosaic-tsv", os.path.join(DATA, "mosaic_calls.tsv"),
                             "--mosaic-json", os.path.join(DATA, "mosaic_summary.json")])
    sec = html.split("<h3>Possible mosaic variants</h3>")[1].split("<h2>")[0]
    assert "2 calls, 1 in genes with a GenCC disease association" in sec, "one-strand call filtered, clustered kept"
    assert "about 6% to be called" in sec and "18.3%" in sec
    assert sec.index("BRCA2") < sec.index("GENEZ"), "disease genes first"
    assert "GENEY" not in sec
    assert ("mosaic_candidate", "BRCA2") in {(r["category"], r["gene"]) for r in rows}
    assert ("mosaic_candidate", "GENEZ") not in {(r["category"], r["gene"]) for r in rows}, "clustered: table only"
    assert "<b>ClinVar Pathogenic (1 stars); AlphaMissense 0.91</b>" in sec, "ClinVar of wes_mosaic 0.3.0, in bold"
    assert "Consequences are not annotated (no transcript models or reference given)" in sec
    note = next(r["note"] for r in rows if r["category"] == "mosaic_candidate")
    assert note == "possible mosaic; ClinVar Pathogenic (1 stars); AlphaMissense 0.91; confirm"
    r = {"gene": "G", "flags": "", "_effect": "stop_gained", "_hgvs_p": "p.Trp3Ter", "_hgvs_c": "c.9G>A"}
    assert rep.mosaic_effect_text(r) == "stop gained p.Trp3Ter (c.9G>A)"
    syn = dict(r, _effect="synonymous_variant", _hgvs_p="p.Arg2=")
    assert rep.mosaic_effect_text(syn) == "synonymous (c.9G>A)"
    mis = dict(r, _effect="missense_variant")
    cl = dict(r, clinvar="Likely pathogenic", _effect="synonymous_variant")
    order = sorted([syn, mis, r, cl], key=lambda x: rep.mosaic_tier(x, [syn, mis, r, cl]))
    assert order == [cl, r, mis, syn], "ClinVar pathogenic, loss of function, protein change, the rest"
    _, html0 = run_report()
    assert "Not analysed: no mosaic scan given" in html0


FULL = ["--hpo-genes", "p2g.txt", "--hpo-terms", "HP:0001250", "--hpo-annotations", "phenotype.hpoa",
        "--clingen-dosage", "clingen_dosage.tsv", "--mother-vcf", "mother.vcf", "--father-vcf", "father.vcf",
        "--cnv-calls", "cnv_calls.tsv", "--cnv-summary", "cnv_summary.json", "--clingen-regions", "clingen_regions.tsv",
        "--pharmcat", "pharmcat.tsv", "--mito-tsv", "mito_calls.tsv", "--mito-json", "mito_summary_haplogroup.json",
        "--hla", "hla_summary.json", "--kir", "kir_summary.json", "--bloodgroup", "bloodgroup_summary.json", "--yhaplo", "yhaplo_summary.json",
        "--mosaic-tsv", "mosaic_calls.tsv", "--mosaic-json", "mosaic_summary.json", "--gene-disease",
        "gene_disease.tsv", "--panels", "panels.tsv"]


def test_plain_summary():
    """Every finding row with a clinical or biological meaning is stated; no finding statement without a row."""
    extra = [x if x.startswith("-") or x.startswith("HP:") else os.path.join(DATA, x) for x in FULL]
    txt = os.path.join(tempfile.mkdtemp(), "s.txt")
    rows, html = run_report(extra + ["--summary-txt", txt])
    meta = {r["gene"]: r["note"] for r in rows if r["category"] == "report_meta"}
    ok, need = map(int, meta["plain_summary"].split()[0].split("/"))
    assert ok == need and need > 30 and "not stated" not in meta["plain_summary"], meta["plain_summary"]
    assert "without a finding" not in meta["plain_summary"]
    text = " ".join(open(txt).read().split())  # unwrapped
    sec = html.split("<h2>14. What this exome shows, in plain language</h2>")[1]
    for part in ("POSSIBLE EXPLANATION OF THE CONDITION", "FINDINGS UNRELATED TO THE REASON FOR TESTING",
                 "CARRIER STATUS", "MEDICINES", "IMMUNE GENES AND ANCESTRAL LINES", "WHAT THIS TEST COULD NOT SEE"):
        assert part in text
    assert text.count("PLN c.40C>T") == 1, "a variant found by several analyses is described once"
    assert "PLN p.Arg14Cys (described above) is also on the ACMG list" in text
    assert "Down syndrome" in text and "heteroplasmic (25%)" in text and "(in 18% of the reads)" in text
    assert "CYP2C19 *2/*2: Poor metabolizer" in text and "a clinical HLA test before prescribing" in text
    assert "APOE genotype (Alzheimer disease risk) was determined but is not stated here" in text
    assert not re.search(r"e[234]/e[234]", sec + text), "APOE genotype withheld from the summary"
    assert "Not analysed in this run (inputs not given): genetic ancestry group; biological traits; runs of homozygosity" in text
    assert "haplogroup K1a1b1a" in text and "KIR immune-receptor genes: Bx" in text
    assert "Genes ranked most likely to explain the condition" in text and "1. GENEP (Gene P syndrome)" in text
    assert "CYP2C9 *1/*2 or *1/*35 (or 2 other possible diplotypes): Intermediate Metabolizer or Indeterminate" in text


def test_plain_summary_minimal():
    txt = os.path.join(tempfile.mkdtemp(), "s.txt")
    rows, html = run_report(["--summary-txt", txt])
    text = " ".join(open(txt).read().split())
    assert "No clinical features (HPO terms) were given" in text
    assert "copy-number changes; mitochondrial DNA; HLA types" in text, "modules without input are named"
    assert "Coverage was not given" in text
    assert "<h2>14. What this exome shows, in plain language</h2>" in html and "section 14" in html


def test_gene_ranking():
    """Combined ranking: ACMG points -> probability (Tavtigian), genotype fit, phenotype weight."""
    assert abs(rep.points_post(0) - 0.1) < 1e-9 and rep.points_post(10) > 0.99 and abs(rep.points_post(6) - 0.9) < 0.01
    assert rep.points_post(-4) < 0.01
    f = {"A": {"entries": [(0.9, True, "het")], "recessive_only": False, "phenotype": 0.2},
         "B": {"entries": [(0.9, False, "het")], "recessive_only": False, "phenotype": 0.2},
         "C": {"entries": [(0.5, True, "het")], "recessive_only": False, "phenotype": 0.9},
         "D": {"entries": [(0.99, True, "het"), (0.2, True, "het")], "recessive_only": True, "phenotype": 0.2}}
    order = [g for _s, g in rep.rank_genes(f)]
    assert order[0] == "C", "a strong phenotype match outranks a better variant in a gene that fits the phenotype less"
    assert order.index("A") < order.index("B"), "a genotype that does not fit the inheritance ranks lower"
    assert abs(rep.rank_parts(f["D"])[0] - (0.99 * 0.2) ** 0.5) < 1e-9, "recessive: both alleles count"
    extra = ["--hpo-genes", os.path.join(DATA, "p2g.txt"), "--hpo-terms", "HP:0001250",
             "--hpo-annotations", os.path.join(DATA, "phenotype.hpoa")]
    rows, html = run_report(extra)
    ranked = [r["gene"] for r in rows if r["category"] == "ranked_gene"]
    assert ranked[0] == "GENEP", "the phenotype-matched likely pathogenic candidate ranks first"
    assert "<h2>Most likely diagnoses: candidate genes ranked</h2>" in html
    assert html.index("Most likely diagnoses") < html.index("<h2>1. Sample and data quality</h2>")


def test_low_confidence_ranks_lower():
    """A low-confidence call (QUAL < 30, indel in a repeat, ...) counts its probability times RANK['lowconf']."""
    f = {"A": {"entries": [(0.99, True, "het", True)], "recessive_only": False, "phenotype": None},
         "B": {"entries": [(0.6, True, "het", False)], "recessive_only": False, "phenotype": None},
         "C": {"entries": [(0.6, True, "het")], "recessive_only": False, "phenotype": None}}
    assert [g for _s, g in rep.rank_genes(f)][:2] == ["B", "C"], "a confident 0.6 outranks a low-confidence 0.99"
    assert abs(rep.rank_parts(f["A"])[0] - 0.99 * rep.RANK["lowconf"]) < 1e-9
    assert rep.rank_parts(f["C"])[0] == 0.6, "entries without the flag (older saved features) are unchanged"


def test_other_copy_of_a_recessive_gene():
    """One pathogenic allele of a recessive gene (PAH): the gene's other rare variants and unread bases are listed beside
    it; benign or common ones are not, and nothing else in the table changes (ROADMAP item 61)."""
    def line(pos, effect, c, p, info="", qual="200"):
        return "\t".join(["12", str(pos), ".", "C", "T", qual, "PASS", f"ANN=T|{effect}|MODERATE|PAH|PAH|transcript|TXP|"
                          f"protein_coding|2/10|{c}|{p}|||||{info}", "GT:DP:AD", "0/1:50:25,25"]) + "\n"
    d = tempfile.mkdtemp()
    cov = os.path.join(d, "cov.bed")
    with open(cov, "w") as o:
        o.write("#chrom\tstart\tend\tregion\t10X\t20X\n12\t1000\t1600\tPAH\t600\t500\n12\t2000\t2400\tPAH\t400\t400\n")

    def report(extra):
        vcf, out = os.path.join(d, "a.vcf"), tempfile.mkdtemp()
        with open(os.path.join(DATA, "annotated.vcf")) as f, open(vcf, "w") as o:
            o.write(f.read() + "".join(extra))
        html, tsv, txt = (os.path.join(out, x) for x in ("r.html", "r.tsv", "s.txt"))
        rep.main(["--vcf", vcf, "--gencc", os.path.join(DATA, "gencc.tsv"), "--constraint", os.path.join(DATA, "constraint.tsv"),
                  "--gene-coverage", cov, "--html", html, "--tsv", tsv, "--summary-txt", txt])
        return list(csv.DictReader(open(tsv), delimiter="\t")), open(html).read(), " ".join(open(txt).read().split())
    base, _h, text0 = report([])
    rows, html, text = report([line(102917000, "missense_variant", "c.200C>T", "p.Ala67Val"),
                               line(102917010, "missense_variant", "c.210C>T", "p.Ala70Val", ";CLNSIG=Likely_benign"),
                               line(102917020, "missense_variant", "c.220C>T", "p.Ala74Val", ";gnomAD_AF=0.03"),
                               line(102917030, "synonymous_variant", "c.230C>T", "p.Ala77="),
                               line(102917040, "splice_region_variant&intron_variant", "c.240+5C>T", "", qual="20")])
    got = [r for r in rows if r["category"] == "carrier_second_allele"]
    assert [r["pos"] for r in got] == ["102917000", "102917040"], "rare and not benign, protein or splice region only"
    assert "102840474" in " ".join(got[0].values()), "the row names the pathogenic allele"
    key = lambda rs: [(r["category"], r["gene"], r["pos"], r["alt"]) for r in rs if r["category"] not in ("report_meta", "carrier_second_allele")]
    assert key(rows) == key(base) and not any(r["category"] == "carrier_second_allele" for r in base)
    assert "The other copy of these genes" in html and "10.0 % (100 of 1,000 bases)" in html
    assert "2 other rare variants in this gene (p.Ala67Val; c.240+5C>T, a low-confidence call)" in text
    assert "PAH, the other copy" in text0 and "10 % of the gene was not read well enough" in text0


def test_carrier_with_automated_second_allele():
    """A ClinVar P/LP carrier allele plus a second allele that only the automated rules rate P/LP, in a recessive
    gene: possibly two-hit, reported for review instead of as carrier status."""
    d = tempfile.mkdtemp()
    vcf = os.path.join(d, "a.vcf")
    with open(os.path.join(DATA, "annotated.vcf")) as f, open(vcf, "w") as o:
        for line in f:
            o.write(line)
        o.write("\t".join(["12", "102917000", ".", "C", "T", "200", "PASS",
                            "ANN=T|stop_gained|HIGH|PAH|PAH|transcript|TXP|protein_coding|2/10|c.200C>T|p.Gln67*|||||",
                            "GT:DP:AD", "0/1:50:25,25"]) + "\n")
    out = tempfile.mkdtemp()
    html, tsv, txt = (os.path.join(out, x) for x in ("r.html", "r.tsv", "s.txt"))
    rep.main(["--vcf", vcf, "--gencc", os.path.join(DATA, "gencc.tsv"), "--constraint",
              os.path.join(DATA, "constraint.tsv"), "--html", html, "--tsv", tsv, "--summary-txt", txt])
    rows = list(csv.DictReader(open(tsv), delimiter="\t"))
    known = [r for r in rows if r["gene"] == "PAH" and r["pos"] == "102840474"]
    assert {r["category"] for r in known} == {"pathogenic_review"}, "no longer a plain carrier"
    assert "possibly two disease-causing alleles" in known[0]["note"] and "p.Gln67*" in known[0]["note"]
    plain = " ".join(open(txt).read().split())
    assert "Possibly two disease-causing variants in PAH" in plain, plain
    assert "Carrier of Phenylketonuria" not in plain
    rows, _h = run_report()
    assert "carrier" in categories(rows, "PAH"), "one allele alone stays a carrier"


def test_cyp2d6_copy_number():
    txt = os.path.join(tempfile.mkdtemp(), "s.txt")
    rows, html = run_report(["--cyp2d6", os.path.join(DATA, "cyp2d6_summary.json"), "--summary-txt", txt])
    sec = html.split("<h3>CYP2D6 copy number</h3>")[1].split("<h3>")[0]
    assert "one gene copy (*5 deletion on one chromosome)" in sec and "exact copy number 86 %" in sec
    assert ("pgx", "CYP2D6") in {(r["category"], r["gene"]) for r in rows}
    assert "CYP2D6 star alleles defined by small variants" in html, "not-assessed note narrowed"
    assert "CYP2D6 1 gene copies (wes_cyp2d6): one gene copy" in " ".join(open(txt).read().split())
    rows, html = run_report(["--cyp2d6", os.path.join(DATA, "cyp2d6_uncalibrated.json")])
    sec = html.split("<h3>CYP2D6 copy number</h3>")[1].split("<h3>")[0]
    assert "copy number not reported" in sec and ("pgx", "CYP2D6") not in {(r["category"], r["gene"]) for r in rows}
    assert "CYP2D6 (gene conversions/duplications with CYP2D7" in html


def test_literature():
    txt = os.path.join(tempfile.mkdtemp(), "s.txt")
    rows, html = run_report(["--literature-variants", os.path.join(DATA, "pubtator_variants.tsv"),
                             "--literature-genes", os.path.join(DATA, "pubtator_genes.tsv"),
                             "--hpo-genes", os.path.join(DATA, "p2g.txt"), "--hpo-terms", "HP:0001250",
                             "--summary-txt", txt])
    pln = [r for r in rows if r["gene"] == "PLN" and r["category"] == "diagnostic"][0]
    assert pln["literature"] == "3 articles; PMID 35000003,30000002,20000001", "p.Arg14Cys -> PLN:p.R14C"
    assert "Literature (PubTator3): 3 articles: <a href='https://pubmed.ncbi.nlm.nih.gov/35000003/'>" in html
    assert "PLN:p.R9C" not in html and "12345678" not in html, "another change at the gene is not this variant"
    genep = [r for r in rows if r["gene"] == "GENEP" and r["category"] == "candidate"][0]
    assert genep["literature"] == "1 article; PMID 31111111", "matched by gene:c."
    assert "1,840 articles" in html and "cardiomyopathy, dilated (412)" in html, "gene literature in the ranking"
    assert "described in 3 articles (PubTator3)" in " ".join(open(txt).read().split())
    rows, _ = run_report()
    assert all(r["literature"] == "" for r in rows), "no tables, no literature"
    assert rep.lit_keys(type("V", (), {"rs": "rs113488022", "gene": "BRAF", "hgvs_p": "p.Val600Glu",
                                       "hgvs_c": "c.1799T>A"})()) == ["rs113488022", "BRAF:p.V600E", "BRAF:c.1799T>A"]
    assert rep.lit_keys(type("V", (), {"rs": "", "gene": "X", "hgvs_p": "p.Gln414ValfsTer25", "hgvs_c": ""})()) \
        == ["X:p.Q414VfsX25"]


def test_smn_copy_number():
    txt = os.path.join(tempfile.mkdtemp(), "s.txt")
    rows, html = run_report(["--smn", os.path.join(DATA, "smn_summary.json"), "--summary-txt", txt])
    sec = html.split("<h3>SMN1 copy number (spinal muscular atrophy)</h3>")[1].split("<h2>")[0]
    assert "one SMN1 copy: SMA carrier" in sec and "c.840C&gt;T; 64 reads" in sec
    assert ("smn_carrier", "SMN1") in {(r["category"], r["gene"]) for r in rows}
    plain = " ".join(open(txt).read().split())
    assert "Carrier of spinal muscular atrophy: one copy of the SMN1 gene (1 copies; SMN2 2 copies" in plain
    assert "e.g. HBA1/HBA2, CYP21A2, PMS2 exons 11-15, GBA1, STRC, NCF1; SMN1 copy number: section 6" in html, "SMN1 no longer 'not detected'"
    two = json.load(open(os.path.join(DATA, "smn_summary.json")))
    two.update(smn1_copies=2, smn1_estimate=2.02, smn2_copies=0, smn2_estimate=0.1, call="two SMN1 copies")
    path = os.path.join(tempfile.mkdtemp(), "smn2.json")
    json.dump(two, open(path, "w"))
    run_report(["--smn", path, "--summary-txt", txt])
    plain = " ".join(open(txt).read().split())
    assert "carrier screening: SMN1 2 copies; SMN2 0 copies, so not a carrier" in plain, "0.34.1: word order"
    rows, html = run_report(["--smn", os.path.join(DATA, "smn_absent.json"), "--summary-txt", txt])
    assert "<b>No SMN1 copy detected</b>" in html and ("smn_absent", "SMN1") in {(r["category"], r["gene"]) for r in rows}
    assert "No copy of the SMN1 gene was detected" in " ".join(open(txt).read().split())
    rows, html = run_report(["--smn", os.path.join(DATA, "smn_uncalibrated.json")])
    assert "SMN1 copy number not reported" in html and not [r for r in rows if r["category"].startswith("smn_")]
    assert "e.g. SMN1/SMN2, HBA1/HBA2, CYP21A2" in html
    _, html = run_report()
    assert "Not analysed: no SMN1/SMN2 copy number given" in html


def test_tissue_expression():
    txt = os.path.join(tempfile.mkdtemp(), "s.txt")
    extra = ["--hpo-genes", os.path.join(DATA, "p2g.txt"), "--hpo-terms", "HP:0001250",
             "--hpo-annotations", os.path.join(DATA, "phenotype.hpoa"), "--summary-txt", txt]
    base, _ = run_report(extra)
    rows, html = run_report(extra + ["--expression", os.path.join(DATA, "expression.tsv"),
                                     "--hpo-organs", os.path.join(DATA, "hpo_organs.tsv")])
    rk = lambda rs: [r["gene"] for r in rs if r["category"] == "ranked_gene"]
    assert rk(rows) == rk(base), "expression is context: the ranking does not change"
    assert "Expression (GTEx v10, median TPM)" in html and "<b>low</b> in the patient's organs (brain 0.2 TPM)" in html
    genep = [r for r in rows if r["category"] == "ranked_gene" and r["gene"] == "GENEP"][0]
    assert "GTEx brain 0.2 TPM (low), highest liver 30.0" in " ".join(genep.values())
    assert "GENEP is little expressed in adult brain, nerve tissue (GTEx), which does not exclude it." in \
        " ".join(open(txt).read().split())
    _, html = run_report()
    assert "Expression (GTEx" not in html


def test_identity_and_contamination():
    txt = os.path.join(tempfile.mkdtemp(), "s.txt")
    rows, html = run_report(["--identity", os.path.join(DATA, "identity_summary.json"), "--summary-txt", txt])
    sec = html.split("<h2>1. Sample and data quality</h2>")[1].split("<h2>")[0]
    assert "<b>4.3%</b> of the reads from another person" in sec and "LAB0042: same person" in sec
    assert "DNA contamination of about 4%" in sec and "The genotypes match sample LAB0042" in sec
    cats = {r["category"] for r in rows}
    assert {"sample_contamination", "sample_relative"} <= cats
    text = " ".join(open(txt).read().split())
    assert "About 4.3% of the DNA comes from another person" in text and "LAB0042 (same person" in text
    rows, html = run_report()
    assert "DNA contamination (" not in html


def test_repeat_expansions():
    txt = os.path.join(tempfile.mkdtemp(), "s.txt")
    rows, html = run_report(["--repeats-tsv", os.path.join(DATA, "repeats.tsv"), "--repeats-json",
                             os.path.join(DATA, "repeats_summary.json"), "--summary-txt", txt])
    sec = html.split("<h3>Repeat expansions</h3>")[1].split("<h2>")[0]
    assert "Possible repeat expansion</b>: HTT 17/41" in sec and "Not assessable from an exome: FMR1" in sec
    assert "SCA3_ATXN3" in sec and "FXS_FMR1" not in sec, "unassessable repeats are named, not tabulated"
    assert ("repeat_expansion", "HTT") in {(r["category"], r["gene"]) for r in rows}
    text = " ".join(open(txt).read().split())
    assert "A repeat in HTT is in the pathogenic range (17/41 repeat units" in text
    assert "repeat expansions at FMR1 (an exome does not cover them)" in text
    _rows, html0 = run_report()
    assert "Not analysed: no repeat sizing given" in html0


def test_alpha_globin_genes():
    txt = os.path.join(tempfile.mkdtemp(), "s.txt")
    rows, html = run_report(["--hba", os.path.join(DATA, "hba_trait_cis.json"), "--summary-txt", txt])
    sec = html.split("<h3>Alpha-globin genes (alpha-thalassaemia)</h3>")[1].split("<h2>")[0]
    assert "alpha-thalassaemia trait" in sec and "HBQ1 deleted on one chromosome" in sec and "1412 reads" in sec
    assert ("hba_trait", "HBA1/HBA2") in {(r["category"], r["gene"]) for r in rows}
    plain = " ".join(open(txt).read().split())
    assert "Alpha-thalassaemia trait: 2 alpha-globin genes; HBQ1 deleted on one chromosome (cis)" in plain
    assert "e.g. SMN1/SMN2, CYP21A2, PMS2 exons 11-15, GBA1, STRC, NCF1; alpha-globin genes: section 6" in html
    rows, html = run_report(["--hba", os.path.join(DATA, "hba_carrier.json"), "--summary-txt", txt])
    assert ("hba_carrier", "HBA1/HBA2") in {(r["category"], r["gene"]) for r in rows}
    assert "Silent carrier of alpha-thalassaemia: 3 alpha-globin genes" in " ".join(open(txt).read().split())
    rows, html = run_report(["--hba", os.path.join(DATA, "hba_low_reads.json")])
    assert "alpha-globin genes not counted (412 reads" in html and not [r for r in rows if r["category"].startswith("hba_")]
    assert "e.g. SMN1/SMN2, HBA1/HBA2, CYP21A2" in html
    _, html = run_report()
    assert "Not analysed: no alpha-globin gene count given" in html


def test_pseudogene_alleles():
    txt = os.path.join(tempfile.mkdtemp(), "s.txt")
    rows, html = run_report(["--paralog", os.path.join(DATA, "paralog_carrier.json"), "--summary-txt", txt])
    sec = html.split("<h3>CYP21A2 and GBA1: disease alleles copied from their pseudogenes</h3>")[1].split("<h2>")[0]
    assert "one copy of c.293-13C&gt;G (carrier)" in sec and "kit reference (40 exomes)" in sec
    cats = {(r["category"], r["gene"]) for r in rows}
    assert ("paralog_carrier", "CYP21A2") in cats and ("paralog_screen", "GBA1") in cats
    plain = " ".join(open(txt).read().split())
    assert "CYP21A2: one copy of c.293-13C>G (carrier), a disease allele copied from the pseudogene CYP21A1P" in plain
    assert "GBA1 (Gaucher disease; one copy raises the risk of Parkinson disease): no pseudogene-derived disease allele at the 12 sites assessed (alleles copied from the pseudogene GBAP1)" in plain
    assert "This screen finds only half to three quarters of the carriers of these alleles, so it does not rule them out." in plain
    assert "PMS2 exons 11-15, STRC, NCF1; the pseudogene-derived alleles of CYP21A2 and GBA1: section 6" in html
    rows, html = run_report(["--paralog", os.path.join(DATA, "paralog_both.json"), "--summary-txt", txt])
    assert "GBA1: disease allele on both chromosomes at c.1448T&gt;C (p.Leu483Pro)</b>, consistent with Gaucher" in html
    assert ("paralog_affected", "GBA1") in {(r["category"], r["gene"]) for r in rows}
    assert "CYP21A2, PMS2 exons 11-15, STRC, NCF1; the pseudogene-derived alleles of GBA1: section 6" in html, "CYP21A2 not assessed"
    plain = " ".join(open(txt).read().split())
    assert "GBA1: disease allele on both chromosomes at c.1448T>C (p.Leu483Pro) (disease alleles copied" in plain
    _, html = run_report()
    assert "Not analysed: no wes_paralog summary given" in html and "CYP21A2, PMS2 exons 11-15, GBA1, STRC, NCF1)" in html


def test_pms2_exons_11_15():
    txt = os.path.join(tempfile.mkdtemp(), "s.txt")
    rows, html = run_report(["--pms2", os.path.join(DATA, "pms2_screen.json"), "--summary-txt", txt])
    sec = html.split("<h3>PMS2 exons 11-15 (Lynch syndrome), read together with PMS2CL</h3>")[1].split("<h2>")[0]
    assert "kit reference (40 exomes)" in sec and "21 of 40 (common)" in sec and "Benign" in sec
    assert [r["category"] for r in rows if r["category"].startswith("pms2_")] == ["pms2_screen"]
    plain = " ".join(open(txt).read().split())
    assert ("PMS2 exons 11-15 (Lynch syndrome), which the usual variant calling cannot read reliably, were read "
            "together with their copy PMS2CL: no ClinVar disease-causing variant, and no exon missing.") in plain
    assert f"In testing this screen found {rep.PMS2_SENSITIVITY}, so it does not rule them out." in plain
    # PMS2 leaves the list of what is not detected; the other genes stay
    assert "e.g. SMN1/SMN2, HBA1/HBA2, CYP21A2, GBA1, STRC, NCF1; PMS2 exons 11-15, read together with PMS2CL: section 5" in html
    rows, html = run_report(["--pms2", os.path.join(DATA, "pms2_variant.json"), "--summary-txt", txt])
    cats = [r["category"] for r in rows if r["category"].startswith("pms2_")]
    assert cats == ["pms2_variant", "pms2_exon_loss"]
    assert "PMS2 or PMS2CL: 7:5978595 C&gt;G (exon 13), ClinVar Pathogenic (Lynch syndrome 4)</b>" in html
    assert "PMS2 or PMS2CL exon 15, exon 14: 2.95 of 4 copies</b>" in html
    plain = " ".join(open(txt).read().split())
    assert "No medically actionable finding in the" not in plain
    assert ("PMS2 (Lynch syndrome, a raised risk of bowel and womb cancer): 7:5978595 C>G (exon 13), ClinVar "
            "Pathogenic (Lynch syndrome 4), found in PMS2 exons 11-15 or in their near-identical copy PMS2CL") in plain
    assert "fewer copies than expected of exon 15, exon 14: 2.95 of 4 copies in PMS2 or its copy PMS2CL" in plain


def test_strc_copy_number():
    txt = os.path.join(tempfile.mkdtemp(), "s.txt")
    rows, html = run_report(["--strc", os.path.join(DATA, "strc_normal.json"), "--summary-txt", txt])
    sec = html.split("<h3>STRC copy number (hearing loss DFNB16), read together with STRCP1</h3>")[1].split("<h")[0]
    assert "kit reference (40 exomes)" in sec and rep.STRC_VALIDATION in html.replace("&#x27;", "'")
    assert [r["category"] for r in rows if r["category"].startswith("strc_")] == ["strc_copy_number"]
    plain = " ".join(open(txt).read().split())
    assert "Hearing-loss carrier screening of STRC: STRC 2 copies; CATSPER2 2 copies, so no STRC deletion found" in plain
    # STRC leaves the list of what is not detected
    assert "GBA1; SMN1" not in html and "STRC copy number: section 6" in html
    rows, html = run_report(["--strc", os.path.join(DATA, "strc_absent.json"), "--summary-txt", txt])
    assert [r["category"] for r in rows if r["category"].startswith("strc_")] == ["strc_absent"]
    assert "<b>No intact STRC copy detected</b>" in html and "deafness-infertility syndrome" in html
    plain = " ".join(open(txt).read().split()).replace("STRC- related", "STRC-related")   # wrapped at the hyphen
    assert ("No intact copy of the STRC gene was detected (STRC 0 copies; CATSPER2 0 copies): consistent with "
            "STRC-related hearing loss (DFNB16, usually mild to moderate); CATSPER2 is missing too") in plain


def test_sv():
    txt = os.path.join(tempfile.mkdtemp(), "s.txt")
    rows, html = run_report(["--sv", os.path.join(DATA, "sv_hg002.json"), "--summary-txt", txt])
    sec = html.split("<h3>Structural variants from split and discordant reads</h3>")[1].split("<h2>")[0]
    assert "129 of 174 calls" in sec and "6 other exomes of the kit" in sec
    assert "<h4>Of interest (1)</h4>" in sec and "deletion 13:19,173,946-19,174,718, 772 bp" in sec
    assert "<h4>Other calls touching coding exons (57)</h4>" in sec
    assert "<b>TYRO3</b>" in sec and "Retrocopies" in sec
    cats = collections.Counter(r["category"] for r in rows if r["category"].startswith("sv_"))
    assert cats == {"sv_of_interest": 1, "sv_review": 57, "sv_retrocopy": 3}
    plain = " ".join(open(txt).read().split())
    assert ("A structural variant from split and discordant reads: deletion 13:19,173,946-19,174,718, 772 bp "
            "(heterozygous; TUBA3C 1 of 5 coding exons; ") in plain
    assert "57 other structural-variant calls touching coding exons" in plain
    assert "Retrocopies (" in plain and "PABPC1, PRKRA, TYRO3." in plain
    # structural variants are now (partly) assessed: the limitations say how much
    assert "most structural variants (section 4 finds about 1 in 7" in html
    # without a summary: not analysed, and the limitations say structural variants are not detected
    rows, html = run_report([])
    assert "Not analysed: no wes_sv summary given" in html
    assert "structural variants, mobile-element insertions" in html
    assert not [r for r in rows if r["category"].startswith("sv_")]


def test_mei():
    d = tempfile.mkdtemp()
    txt = os.path.join(d, "s.txt")
    rows, html = run_report(["--mei", os.path.join(DATA, "mei_hg002.json"), "--summary-txt", txt])
    sec = html.split("<h3>Mobile-element insertions</h3>")[1].split("<h2>")[0]
    assert "14 insertions near the targets, 2 in or within 50 bp of a coding exon" in sec
    assert "<h4>Of interest (0)</h4>" in sec and "<h4>Other insertions in or next to coding exons (2)</h4>" in sec
    assert "Alu insertion at 11:47,785,104" in sec and "<b>NUP160</b>" in sec and "common in gnomAD-SV" in sec
    cats = collections.Counter(r["category"] for r in rows if r["category"].startswith("mei_"))
    assert cats == {"mei_review": 2}
    plain = " ".join(open(txt).read().split())
    assert "2 other mobile-element insertions in or next to coding exons, not of interest" in plain
    assert "most mobile-element insertions (section 4 finds about 2 in 5" in html
    # a rare, high-confidence call next to a coding exon is of interest, with a plain-language statement
    s = json.load(open(os.path.join(DATA, "mei_hg002.json")))
    x = dict(s["coding_calls"][1], gnomad_af=None, category="of interest", junctions=2, tsd=14, kit_exomes=0)
    s.update(of_interest=[x], coding_calls=[x], kit_exomes=10)
    p = os.path.join(d, "mei.json")
    json.dump(s, open(p, "w"))
    rows, html = run_report(["--mei", p, "--summary-txt", txt])
    sec = html.split("<h3>Mobile-element insertions</h3>")[1].split("<h2>")[0]
    assert "<h4>Of interest (1)</h4>" in sec and "14 bp target-site duplication" in sec and "10 other exomes" in sec
    assert [r["category"] for r in rows if r["category"].startswith("mei_")] == ["mei_of_interest"]
    plain = " ".join(open(txt).read().split())
    assert "A mobile-element insertion (a new copy of a repetitive DNA element): Alu insertion at 11:47,785,104" in plain
    assert "PCR across the insertion" in plain
    # without a summary: not analysed, and the limitations say mobile-element insertions are not detected
    rows, html = run_report([])
    assert "Not analysed: no wes_mei summary given" in html and "mobile-element insertions (Alu, LINE-1, SVA)" in html
    assert not [r for r in rows if r["category"].startswith("mei_")]


def test_ncf1_gt():
    txt = os.path.join(tempfile.mkdtemp(), "s.txt")
    rows, html = run_report(["--ncf1", os.path.join(DATA, "ncf1_normal.json"), "--summary-txt", txt])
    sec = html.split("<h3>NCF1 c.75_76delGT (chronic granulomatous disease), read together with NCF1B and NCF1C</h3>")[1]
    sec = sec.split("<h")[0]
    assert "kit reference (40 exomes)" in sec and rep.NCF1_VALIDATION in html.replace("&#x27;", "'")
    assert [r["category"] for r in rows if r["category"].startswith("ncf1_")] == ["ncf1_screen"]
    plain = " ".join(open(txt).read().split())
    assert ("Chronic granulomatous disease carrier screening of NCF1 c.75_76delGT: 2 of the usual 2 NCF1 copies with "
            "the GT, so not a carrier of that deletion") in plain
    # NCF1 leaves the list of what is not detected
    assert "STRC, NCF1;" not in html and "NCF1 c.75_76delGT: section 6" in html
    rows, html = run_report(["--ncf1", os.path.join(DATA, "ncf1_absent.json"), "--summary-txt", txt])
    assert [r["category"] for r in rows if r["category"].startswith("ncf1_")] == ["ncf1_affected"]
    assert "<b>No NCF1 copy with the GT detected</b>" in html
    plain = " ".join(open(txt).read().split())
    assert ("No copy of NCF1 with the GT at c.75_76 was detected (0 of the usual 2 NCF1 copies with the GT): "
            "consistent with NCF1 c.75_76delGT on both chromosomes") in plain
