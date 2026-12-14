"""Carrier frequencies per gnomAD group: the table builder, the couple tool and the report's partner chance."""
import csv
import gzip
import importlib.util
import json
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, "..")


def load(name, *path):
    s = importlib.util.spec_from_file_location(name, os.path.join(ROOT, *path))
    m = importlib.util.module_from_spec(s)
    s.loader.exec_module(m)
    return m


B = load("bcg", "data", "build_carrier_genes.py")
C = load("wc", "tools", "wes_couple", "wes_couple.py")
R = load("wcr", "tools", "wes_clinical_report", "wes_clinical_report.py")
ROW = {"carrier_freq": "0.004", "carrier_freq_max_group": "0.04", "max_group": "asj",
       "group_carrier_freq": "asj:0.04;eas:<0.0012;nfe:0.005"}


def test_group_rates():
    al = [{"asj": (150, 10000), "eas": (0, 5000)}, {"asj": (50, 10000), "eas": (1, 5000)}]
    assert B.group_rates(al) == "asj:0.04;eas:<0.0019", "few alleles: the upper bound, 2 x 4.74 / 5000"
    assert B.group_rates([]) == ""


def test_builder_reads_the_table(tmp_path):
    g = tmp_path / "g.tsv.gz"
    head = ["chrom", "pos", "ref", "alt", "filter"] + [f"{k}_{x}" for x in B.GROUPS for k in ("AC", "AN", "hom")]
    with gzip.open(g, "wt") as f:
        f.write("\t".join(head) + "\n" + "\t".join(["7", "100", "G", "A", "PASS"] + ["20", "1000", "0"] * 7 + [".", "0", "."]) + "\n")
    (tmp_path / "gd.tsv").write_text("gene\tsource\tdisease\tid\tmoi\tvalidity\tx\ty\nCFTR\tClinGen\tcystic fibrosis\t1\tAR\tdefinitive\t\t\n")
    (tmp_path / "a.json").write_text(json.dumps({"columns": [], "rows": []}))
    info = "CLNSIG=Pathogenic;CLNREVSTAT=reviewed_by_expert_panel;GENEINFO=CFTR:1;gnomAD_AF=0.01;gnomAD_grpmax_AF=0.02;gnomAD_grpmax=nfe;gnomAD_filter=PASS"
    out = tmp_path / "o.tsv"
    subprocess.run([sys.executable, os.path.join(ROOT, "data", "build_carrier_genes.py"), str(tmp_path / "gd.tsv"), str(tmp_path / "a.json"),
                    str(out), str(g)], input=f"7\t100\t1\tG\tA\t.\t.\t{info}\n", text=True, check=True)
    r = next(csv.DictReader(open(out), delimiter="\t"))
    assert r["carrier_freq_max_group"] == "0.04", "the highest group, not only gnomAD's grpmax"
    assert r["group_carrier_freq"].split(";")[0] == "afr:0.04" and "sas" not in r["group_carrier_freq"]


def test_couple_own_rate():
    assert C.own_rate(ROW, ["nfe"]) == (0.005, False, "nfe")
    assert C.own_rate(ROW, ["eas"]) == (0.0012, True, "eas")
    assert C.own_rate(ROW, ["nfe", "asj"])[0] == 0.04, "uncertain ancestry: the highest of the groups found"
    assert C.own_rate(dict(ROW, carrier_freq_max_group="0.001"), ["eas"])[0] == 0.001, "a bound never exceeds the highest group"
    assert C.own_rate(ROW, []) is None and C.own_rate(dict(ROW, group_carrier_freq=""), ["nfe"]) is None
    assert C.own_rate({}, ["nfe"]) is None, "a table built without the groups"


def test_ancestry_groups():
    a = {"group": "nfe", "named_by": "share", "proportions": {"nfe": .84, "asj": .08, "mid": .06, "afr": .02}}
    assert R.ancestry_groups(a) == ["nfe"]
    assert R.ancestry_groups(dict(a, group="asj", named_by="related groups")) == ["nfe", "asj", "mid"]
    assert R.ancestry_groups(dict(a, group="nfe", proportions={"nfe": .55, "afr": .45})) == ["nfe", "afr"]
    assert R.ancestry_groups({}) == [] and R.ancestry_groups({"group": "not assessed"}) == []


def test_partner_chance():
    short, text = R.partner_chance(ROW, ["nfe"])
    assert short.startswith("1 in 200 in the non-Finnish European group, 1 in 25 in the most affected group") and "Ashkenazi" in short
    assert "about 1 in 200 people" in text
    assert R.partner_chance(ROW, ["asj"])[0] == "1 in 25 in the Ashkenazi Jewish group, the most affected group"
    assert R.partner_chance(ROW, ["eas"])[0].startswith("1 in 250 overall"), "too few carriers seen among East Asians for a figure"
    assert R.partner_chance(ROW, [])[0].startswith("1 in 250 overall")
    assert R.partner_chance(None, ["nfe"]) == ("", "") and R.partner_chance(dict(ROW, carrier_freq="0"), ["nfe"]) == ("", "")


def test_undercounted_genes_get_no_chance():
    assert B.undercounted("SMN1", 0, 0.001, None) == "exon 7 deletion"
    assert B.undercounted("X1", 0.01, 0.004, (0.005, "1:5 A>G")) == "a common allele is not counted (1:5 A>G)"
    assert B.undercounted("X1", 0.01, 0.02, (0.005, "1:5 A>G")) == "" == B.undercounted("X1", 0.001, 0, (0.0005, "1:5 A>G"))
    short, text = R.partner_chance(dict(ROW, undercounted="exon 7 deletion"), ["nfe"])
    assert short.startswith("not given") and "1 in" not in short + text
