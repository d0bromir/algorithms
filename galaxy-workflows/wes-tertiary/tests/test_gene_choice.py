"""The gene a variant is judged in where two disease genes overlap (ROADMAP item 54)."""
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [os.path.join(HERE, "..", "tools", "wes_clinical_report"), HERE]
import gene_choice_set as s
import wes_clinical_report as rep


def ann(gene, effect, impact, tx):
    return ["T", effect, impact, gene, "", "transcript", tx + ".1", "", "2/7", "c.5A>T", "", "", "", "9/300", "", ""]


def variant(*anns):
    v = rep.Variant(); v.anns = list(anns); v.gene = anns[0][3]
    return v


def go(monkeypatch, mode, v, disease=("G", "H"), lof=("G", "H"), mane=("TG", "TH", "TN")):
    monkeypatch.setattr(rep, "GENE_CHOICE", mode); monkeypatch.setattr(rep, "MANE", {t: {"status": "MANE Select"} for t in mane})
    return rep.choose_gene(v, lambda g: g in disease, lambda g: g in lof), rep.genes_of(v)


def test_choice(monkeypatch):
    # HIGH in G only on a minor transcript; on the principal ones an intron of G and a missense change of H
    make = lambda: variant(ann("G", "stop_gained", "HIGH", "TX"), ann("H", "missense_variant", "MODERATE", "TH"), ann("G", "intron_variant", "MODIFIER", "TG"))
    assert go(monkeypatch, None, make()) == (False, ["G", "H"])
    assert go(monkeypatch, "A", make()) == (True, ["H", "G"])
    v = make(); go(monkeypatch, "A", v); assert v.gene == "H" and v.anns[0][3] == "H" and len(v.anns) == 3
    assert go(monkeypatch, "A", make(), disease=("G",)) == (False, ["G", "H"]), "one disease gene: as before"
    assert go(monkeypatch, "A", make(), mane=("TG",)) == (False, ["G", "H"]), "no principal transcript of H"


def test_ties_and_mechanism(monkeypatch):
    make = lambda: variant(ann("G", "stop_gained", "HIGH", "TG"), ann("H", "missense_variant", "MODERATE", "TH"))
    assert go(monkeypatch, "A", make(), lof=("H",))[0] is False
    assert go(monkeypatch, "B", make(), lof=("H",)) == (True, ["H", "G"]), "loss of function is no mechanism in G"
    assert go(monkeypatch, "B", make())[0] is False
    same = variant(ann("G", "missense_variant", "MODERATE", "TG"), ann("H", "missense_variant", "MODERATE", "TH"))
    assert go(monkeypatch, "A", same)[0] is False, "a tie keeps the order"


def test_disease_numbers():
    assert s.disease_ids("MONDO:MONDO:0012933,OMIM:612555,Orphanet:145") == {"MONDO:12933", "OMIM:612555", "ORPHA:145"}
    assert s.disease_ids("ORPHA:145 MONDO:0012933") == {"MONDO:12933", "ORPHA:145"}
    assert s.disease_ids("not provided") == set()
