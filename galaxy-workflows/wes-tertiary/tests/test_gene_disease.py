"""data/build_gene_disease.py: Orphanet's XML before and since 2026-12-14, and a source that yields nothing"""
import csv
import gzip
import os
import subprocess
import sys

import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
TOOL = os.path.join(HERE, "..", "data", "build_gene_disease.py")
sys.path.insert(0, os.path.dirname(TOOL))
import build_gene_disease as b  # noqa: E402

P9 = """<R><Disorder><OrphaCode>58</OrphaCode>
<X><AverageAgeOfOnset><Name>Infancy</Name></AverageAgeOfOnset></X>
<Y><TypeOfInheritance><Name>Autosomal recessive</Name></TypeOfInheritance></Y>
<Y><TypeOfInheritance><Name>Autosomal dominant</Name></TypeOfInheritance></Y></Disorder></R>"""


def p6(rows):
    return "<R><Disorder><OrphaCode>58</OrphaCode><Name>D</Name><L>" + "".join(
        f"<DisorderGeneAssociation>{r}</DisorderGeneAssociation>" for r in rows) + "</L></Disorder></R>"


def old(sym, typ, status):
    return (f"<Gene><Symbol>{sym}</Symbol></Gene><DisorderGeneAssociationType><Name>{typ}</Name></DisorderGeneAssociationType>"
            f"<DisorderGeneAssociationStatus><Name>{status}</Name></DisorderGeneAssociationStatus>")


def new(sym, typ):
    return f"<Type><Name>{typ}</Name></Type><Gene><Name>long name</Name><Smb>{sym}</Smb></Gene><SourceOfValidation/>"


GERM = "Disease-causing germline mutation(s) (loss of function) in"


def build(tmp_path, xml):
    (tmp_path / "p6.xml").write_text(xml)
    (tmp_path / "p9.xml").write_text(P9)
    return b.orphanet(str(tmp_path / "p6.xml"), str(tmp_path / "p9.xml"))


def test_both_formats_agree(tmp_path):
    types = [("A", GERM, "Assessed"), ("B", "Candidate gene tested in", "Not yet assessed"),
             ("C", "Disease-causing somatic mutation(s) in", "Assessed")]
    o = build(tmp_path, p6([old(*t) for t in types]))
    n = build(tmp_path, p6([new(*t[:2]) for t in types]))
    assert o == n and [(r["gene"], r["validity"], r["mechanism"], r["moi"]) for r in n] == [
        ("A", "assessed", "LoF", "AD,AR"), ("B", "not yet assessed", "", "AD,AR")]


def test_status_is_not_guessed_for_other_types(tmp_path):
    assert build(tmp_path, p6([new("A", "Major susceptibility factor in")]))[0]["validity"] == ""


@pytest.mark.parametrize("tag,code", [("Smb", 0), ("Renamed", 1)])
def test_a_source_without_rows_is_an_error(tmp_path, tag, code):
    (tmp_path / "cg.csv").write_text(
        '"GENE SYMBOL","GENE ID (HGNC)","DISEASE LABEL","DISEASE ID (MONDO)","MOI","SOP","CLASSIFICATION","ONLINE REPORT"\n'
        '"A","HGNC:1","d","MONDO:1","AD","x","Definitive","u"\n')
    with gzip.open(tmp_path / "g.csv.gz", "wt", newline="") as f:
        w = csv.writer(f)
        w.writerow(["g2p id", "gene symbol", "disease name", "disease mim", "disease MONDO", "allelic requirement",
                    "confidence", "molecular mechanism", "variant consequence", "phenotypes"])
        w.writerow(["G1", "A", "d", "1", "", "monoallelic_autosomal", "definitive", "loss of function", "", ""])
    (tmp_path / "p6.xml").write_text(p6([new("A", GERM)]).replace("Smb>", tag + ">"))
    (tmp_path / "p9.xml").write_text(P9)
    r = subprocess.run([sys.executable, TOOL, "cg.csv", "g.csv.gz", "p6.xml", "p9.xml", "out.tsv"], cwd=tmp_path,
                       capture_output=True, text=True)
    assert r.returncode == code, r.stderr
    assert (tmp_path / "out.tsv").exists() == (code == 0)
    assert code == 0 or "no rows from Orphanet" in r.stderr
