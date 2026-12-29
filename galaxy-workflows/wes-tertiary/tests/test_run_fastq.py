#!/usr/bin/env python3
"""Tests of run_fastq.py's family handling that need no Galaxy."""
import json
import os
import sys
import types

import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, ".."))
import run_fastq as rf  # noqa: E402

FAM = {"C": {"mother": "M", "father": "F", "affected": "none"}}


def families(tmp_path, text, known="CMFXYZ"):
    p = tmp_path / "fam.tsv"
    p.write_text(text)
    return rf.read_families(str(p), known)


def test_read_families(tmp_path):
    assert families(tmp_path, "#child\tmother\tfather\taffected\nC\tM\tF\tNone\n\nX\tY\t-\n") == {
        **FAM, "X": {"mother": "Y", "father": None, "affected": "unknown"}}
    for bad in ("C\tM\n", "C\t-\t-\n", "C\tM\tM\n", "C\tC\tF\n", "C\tM\tQ\n", "C\tM\tF\tyes\n", "C\tM\tF\nC\tX\tY\n"):
        with pytest.raises(SystemExit):
            families(tmp_path, bad)


def test_relatives():
    three = {**FAM, "D": {"mother": "M", "father": "F"}, "G": {"mother": "C", "father": None}}
    assert rf.relatives(three, "G") == {"C", "M", "F", "D"}
    assert rf.relatives(three, "X") == set()


def test_batches():
    assert rf.batches(["C"], FAM) == [["M", "F"], ["C"]], "parents are added and run first"
    assert rf.batches(["X", "M", "C"], FAM) == [["X"], ["M"], ["F"], ["C"]]
    assert rf.batches(["C"], {**FAM, "M": {"mother": "G", "father": None}}) == [["G"], ["M", "F"], ["C"]]
    with pytest.raises(SystemExit):
        rf.batches(["C"], {**FAM, "M": {"mother": "C", "father": None}})


def fake(**change):
    s = {n: {"name": n, "invocation": n, "report_job": "r", "failed_steps": []} for n in "MF"}
    s["M"].update(change)
    return types.SimpleNamespace(st={"samples": s}, outputs=lambda j: {
        "output_vcf": j + ".vcf", "outFile": j + ".bam", "targets": j + ".cnv"})


def steps_of(inv):
    return [(x, {"id": f"{inv}.{x}"}) for x in ("variant_calling", "mark_duplicates", "cnv_calling", "multiqc")]


def test_parent_inputs():
    x = rf.parent_inputs(fake(), FAM, "C", steps_of)
    assert x.pop("Affected parents") == "none"
    assert {k: v["id"] for k, v in x.items()} == {
        "Mother: variant calls (VCF)": "M.variant_calling.vcf", "Father: variant calls (VCF)": "F.variant_calling.vcf",
        "Mother: aligned reads (BAM)": "M.mark_duplicates.bam", "Father: aligned reads (BAM)": "F.mark_duplicates.bam",
        "Mother: CNV per-target ratios": "M.cnv_calling.cnv", "Father: CNV per-target ratios": "F.cnv_calling.cnv"}
    assert rf.parent_inputs(fake(), FAM, "M", steps_of) == {}
    for bad in ({"report_job": None}, {"failed_steps": ["mapping"]}, {"dropped": ["mark_duplicates"]}):
        with pytest.raises(SystemExit):
            rf.parent_inputs(fake(**bad), FAM, "C", steps_of)


def test_labels_exist():
    """the parents' inputs, steps and outputs are those of the FASTQ workflow"""
    wf = json.load(open(os.path.join(HERE, "..", "wes-tertiary-from-fastq.ga"), encoding="utf8"))["steps"].values()
    labels = {s["label"] for s in wf if s["type"] != "tool"}
    outputs = {(s["label"], w["output_name"]) for s in wf for w in s["workflow_outputs"]}
    assert set(rf.PARENT_INPUTS.values()) <= outputs
    assert {f"{w}: {x}" for w in ("Mother", "Father") for x in rf.PARENT_INPUTS} | {"Affected parents"} <= labels


def test_panel_relatives(tmp_path):
    (tmp_path / "panel.json").write_text(json.dumps({"exomes": ["A", "M"]}))
    assert rf.panel_relatives(str(tmp_path), {"M", "F"}) == ["M"]
    assert rf.panel_relatives(str(tmp_path), set()) == [] == rf.panel_relatives(None, {"M"})


def test_dragen_members(tmp_path):
    """relatives stay out of each other's laboratory references"""
    import run_dragen as rd
    p = tmp_path / "fam.tsv"
    p.write_text("L1\tL2\tL3\n")
    R = object.__new__(rd.Run)
    R.st = {"samples": {str(i): {"name": f"L{i}"} for i in range(1, 6)}}
    R.a = types.SimpleNamespace(exclude=["5"], families=str(p))
    assert R.members("1") == ["4"] and R.members("2") == ["4"] and R.members("4") == ["1", "2", "3"]
    R.a.families = None
    assert R.members("1") == ["2", "3", "4"]


def test_lost_reads(tmp_path):
    fq = lambda n: f"##FastQC\t0.12.1\nFilename\tx.gz\nTotal Sequences\t{n}\nTotal Bases\t1 Mbp\n"
    fp = lambda n: json.dumps({"summary": {"before_filtering": {"total_reads": n}}})
    assert rf.lost_reads([fq(100), fq(100)], fp(200)) is None
    assert "only 180" in rf.lost_reads([fq(100), fq(100)], fp(180))
    assert "R2 90" in rf.lost_reads([fq(100), fq(90)], fp(180))
    assert rf.lost_reads([fq(100)], fp(200))

    class R:
        gi = saved = None
        def outputs(self, j): return {"text_file": j, "report_json": j}
        def file_of(self, x): return str(tmp_path / x)
        def save(self): self.saved = True
    for n, t in (("q1", fq(100)), ("q2", fq(100)), ("t", fp(180))):
        (tmp_path / n).write_text(t)
    job = lambda i, state="ok": {"id": i, "state": state}
    by = {"fastqc_raw": [job("q1"), job("q2")], "trimming": [job("t", "running")]}
    rf.check_reads(R(), s := {"name": "A", "invocation": "i"}, by)
    assert "reads_checked" not in s, "not before both are done"
    by["trimming"] = [job("t")]
    stopped, rf_cancel = [], rf.cancel
    rf.cancel = lambda gi, inv: stopped.append(inv)
    try:
        with pytest.raises(SystemExit):
            rf.check_reads(R(), s, by)
    finally:
        rf.cancel = rf_cancel
    assert stopped == ["i"]
    (tmp_path / "t").write_text(fp(200))
    rf.check_reads(R(), s, by)
    assert s["reads_checked"]


def test_arguments():
    for bad in ([], ["--lab-work", "a", "--kit-bed", "b"]):
        with pytest.raises(SystemExit) as e:
            rf.main(["--fastq-dir", "d", "--name", "n", "--work", "w", "--reference-history", "h"] + bad)
        assert e.value.code == 2


def make_index(d, name, text, age=0):
    fa = d / name
    fa.write_text(text)
    for e in rf.INDEX_FILES:
        (d / (name + e)).write_text("x")
        t = os.path.getmtime(fa) + 5 - age
        os.utime(d / (name + e), (t, t))
    return str(fa)


def test_shared_index(tmp_path):
    plain, masked = make_index(tmp_path, "a.fa", ">1\nACGT\n"), make_index(tmp_path, "m.fa", ">1\nACNN\n")
    run = tmp_path / "run.fa"  # another file with the masked content
    run.write_text(">1\nACNN\n")
    rows = [["plain", "hg38", "n", plain], ["masked", "hg38", "n", masked]]
    assert rf.shared_index(rows, str(run)) == ("masked", masked)
    assert rf.shared_index(rows, str(run), "none")[0] is None
    v, why = rf.shared_index(rows, str(run), "plain")  # same length, other content
    assert v is None and "another FASTA" in why
    assert rf.shared_index(rows[:1], str(run))[0] is None and rf.shared_index([], str(run))[0] is None
    old = make_index(tmp_path, "o.fa", ">1\nACNN\n", age=60)
    v, why = rf.shared_index([["old", "hg38", "n", old]], str(run))
    assert v is None and "older" in why
    os.remove(masked + ".sa")
    v, why = rf.shared_index(rows, str(run))
    assert v is None and "not all there" in why


def test_with_index():
    p = os.path.join(HERE, "..", "wes-tertiary-from-fastq.ga")
    wf = json.load(open(p, encoding="utf-8"))
    new = rf.with_index(wf, "masked")
    assert wf == json.load(open(p, encoding="utf-8"))  # the original is left alone
    diff = [k for k in wf["steps"] if wf["steps"][k] != new["steps"][k]]
    assert [wf["steps"][k]["label"] for k in diff] == ["mapping"]
    st = new["steps"][diff[0]]
    assert list(st["input_connections"]) == ["fastq_input|fastq_input1"]
    a, b = json.loads(wf["steps"][diff[0]]["tool_state"]), json.loads(st["tool_state"])
    assert b.pop("reference_source")["ref_file"] == "masked" and a.pop("reference_source") and a == b
    assert new["name"] != wf["name"]
    with pytest.raises(SystemExit):
        rf.with_index({"name": "x", "steps": {}}, "masked")
