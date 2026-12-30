"""Age and agreement of the knowledge files (tools/wes_clinical_report/knowledge.py) and the installer's manifest"""
import datetime
import gzip
import os
import shutil
import subprocess
import sys

import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "tools", "wes_clinical_report"))
import knowledge as k  # noqa: E402

TODAY = datetime.date(2026, 12, 30)
HEAD = "file\tgalaxy_datatype\tsource\tdate\tbytes\tlines\n"


def manifest(tmp_path, rows, head=HEAD):
    p = tmp_path / "MANIFEST.tsv"
    p.write_text(head + "".join("\t".join(r) + "\n" for r in rows))
    return k.load(str(p))


def vcf(day, made="2026-12-30"):
    return ("clinvar.GRCh38.vcf.gz", "vcf_bgzip", f"https://x/clinvar.vcf.gz ({day})", made, "9", "")


def table(tmp_path, name, text="a\nb\n"):
    p = tmp_path / name
    p.write_text(text)
    return str(p)


def test_lines(tmp_path):
    assert k.lines_of(table(tmp_path, "a", "x\ny\n")) == 2
    assert k.lines_of(table(tmp_path, "b", "x\ny")) == 2
    assert k.lines_of(table(tmp_path, "c", "")) == 0
    with gzip.open(tmp_path / "d.gz", "wt") as f:
        f.write("x\ny\nz\n")
    assert k.lines_of(str(tmp_path / "d.gz")) == 3


def test_one_release(tmp_path):
    p = table(tmp_path, "p")
    m = manifest(tmp_path, [vcf("2026-12-28"), ("clinvar_protein.tsv.gz", "tabular", "y (ClinVar 2026-12-27)", "2026-12-30", "9", "2")])
    d, rows, warn = k.check(m, {"clinvar_protein": p}, TODAY)
    assert str(d) == "2026-12-28" and warn == [] and [r[3] for r in rows] == [None, True]


def test_mixed_dates_as_found(tmp_path):
    """the live release of 2026-12-30: VCF of November, tables of December, written before the ClinVar date and the
    number of lines were recorded"""
    m = manifest(tmp_path, [vcf("2026-11-22", "2026-11-28")[:5], ("clinvar_protein.tsv.gz", "tabular", "y via z", "2026-12-26", "9")],
                 HEAD.replace("\tlines", ""))
    _d, _r, warn = k.check(m, {"clinvar_protein": table(tmp_path, "p")}, TODAY)
    assert len(warn) == 1 and "2026-11-22 to 2026-12-26" in warn[0]
    assert k.check(m, {"clinvar_protein": None}, TODAY)[2] == []  # a table the report did not use does not count


@pytest.mark.parametrize("apart,warns", [(14, False), (15, True)])
def test_limit_apart(tmp_path, apart, warns):
    day = datetime.date(2026, 12, 28) - datetime.timedelta(apart)
    m = manifest(tmp_path, [vcf("2026-12-28"), ("carrier_genes.tsv", "tabular", f"y (ClinVar {day})", "2026-12-30", "9", "2")])
    assert bool(k.check(m, {"carrier_genes": table(tmp_path, "c")}, TODAY)[2]) == warns


@pytest.mark.parametrize("age,warns", [(90, False), (91, True)])
def test_limit_age(tmp_path, age, warns):
    m = manifest(tmp_path, [vcf(str(TODAY - datetime.timedelta(age)))])
    w = k.check(m, {}, TODAY)[2]
    assert bool(w) == warns and (not w or f"{age} days" in w[0])


def test_other_file(tmp_path):
    m = manifest(tmp_path, [vcf("2026-12-28"), ("clinvar_sites.tsv.gz", "tabular", "y (ClinVar 2026-10-01)", "2026-10-01", "9", "7")])
    w = k.check(m, {"clinvar_sites": table(tmp_path, "s")}, TODAY)[2]
    assert len(w) == 1 and "another release: clinvar_sites.tsv.gz is not" in w[0]  # its date does not count


def test_not_a_manifest(tmp_path):
    p = tmp_path / "x"
    p.write_text("gene\tmoi\nA\tAD\n")
    with pytest.raises(SystemExit):
        k.load(str(p))


@pytest.mark.skipif(os.name == "nt" or not shutil.which("bash"), reason="needs bash and GNU tools")
def test_installer_manifest(tmp_path):
    """install.sh: a table made now names ClinVar's date, one made before keeps its row"""
    s = open(os.path.join(HERE, "..", "install.sh"), encoding="utf-8").read()
    fn = s[s.index("    manifest() {  # file"):s.index("    fetch() {  # url")]
    with gzip.open(tmp_path / "t.tsv.gz", "wt") as f:
        f.write("a\nb\n")
    (tmp_path / "MANIFEST.tsv").write_text(HEAD)
    run = lambda c: subprocess.run(["bash", "-euo", "pipefail", "-c", "M=MANIFEST.tsv\n" + fn + c], cwd=tmp_path, check=True)
    run("clinvar_table t.tsv.gz 'via x' 2026-12-28")
    want = (tmp_path / "MANIFEST.tsv").read_text()
    assert want.split("\n")[1].split("\t")[2] == "via x (ClinVar 2026-12-28)" and want.rstrip().endswith("\t2")
    run("clinvar_table t.tsv.gz 'via x' ''")
    assert (tmp_path / "MANIFEST.tsv").read_text() == want


@pytest.mark.skipif(os.name == "nt" or not shutil.which("curl"), reason="needs bash and GNU tools")
def test_installer_keeps_a_file_whose_source_is_gone(tmp_path):
    """one unavailable source does not stop a refresh, but ClinVar's own files are never kept"""
    s = open(os.path.join(HERE, "..", "install.sh"), encoding="utf-8").read()
    fn = s[s.index("    fetch() {  # url"):s.index("    get_gene_disease() {")].replace("--retry 8", "--retry 0")
    for d in ("current", "new"):
        (tmp_path / d).mkdir()
    for f in ("panels.tsv", "clinvar.vcf"):
        (tmp_path / "current" / f).write_text("old\n")

    def run(c, where="new"):
        return subprocess.run(["bash", "-euo", "pipefail", "-c", fn + c], cwd=tmp_path / where, capture_output=True, text=True)
    gone = f"file://{tmp_path}/nothing"
    r = run(f"fetch {gone} panels.tsv; echo after")
    assert r.returncode == 0 and "WARNING: panels.tsv" in r.stdout and "after" in r.stdout
    assert (tmp_path / "new" / "panels.tsv").read_text() == "old\n"
    for f, where in (("clinvar.vcf", "new"), ("never_had.tsv", "new"), ("x.tsv", "current")):
        r = run(f"fetch {gone} {f}; echo after", where)
        assert r.returncode != 0 and "after" not in r.stdout and not (tmp_path / "new" / f).exists()
