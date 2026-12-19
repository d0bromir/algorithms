#!/usr/bin/env python3
"""Tests of run_dragen.py that need no Galaxy: chromosome renaming of BEDs, the workflow inputs it fills, arguments."""
import importlib.util
import json
import os
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("run_dragen", os.path.join(HERE, "..", "run_dragen.py"))
rd = importlib.util.module_from_spec(spec)
spec.loader.exec_module(rd)


def write(d, name, text):
    p = os.path.join(d, name)
    with open(p, "w") as f:
        f.write(text)
    return p


def test_rename_bed():
    with tempfile.TemporaryDirectory() as d:
        src = write(d, "kit.bed", "track name=x\nchr1\t10\t20\tA\nchrM\t1\t5\tB\nchr1_KI270706v1_random\t1\t9\tC\n"
                                  "chrUn_GL000220v1\t1\t9\tD\nchrX\t5\t6\tE\n")
        assert rd.rename_bed(src, os.path.join(d, "e.bed"), False, keep_mt=False) == 2
        assert open(os.path.join(d, "e.bed")).read() == "1\t10\t20\tA\nX\t5\t6\tE\n"
        assert rd.rename_bed(src, os.path.join(d, "c.bed"), True) == 3
        assert open(os.path.join(d, "c.bed")).read() == "chr1\t10\t20\tA\nchrM\t1\t5\tB\nchrX\t5\t6\tE\n"
        ens = write(d, "cds.bed", "1\t10\t20\tGENE\nMT\t1\t5\tMT-ND1\nGL000220.1\t1\t9\tX\n")
        assert rd.rename_bed(ens, os.path.join(d, "c2.bed"), True) == 2
        assert open(os.path.join(d, "c2.bed")).read() == "chr1\t10\t20\tGENE\nchrM\t1\t5\tMT-ND1\n"


def test_ensembl_text():
    with tempfile.TemporaryDirectory() as d:
        src = write(d, "t.bed", "#chrom\tstart\tend\nchr1\t1\t2\t5\nchrM\t3\t4\t6\nchrX\t5\t6\t7\n")
        rd.ensembl_text(src, os.path.join(d, "o.bed"))
        assert open(os.path.join(d, "o.bed")).read() == "#chrom\tstart\tend\n1\t1\t2\t5\nMT\t3\t4\t6\nX\t5\t6\t7\n"


def test_workflow_labels():
    """every reference role and parameter the driver fills is an input of the VCF workflow, and every input of the
    workflow is filled or optional"""
    wf = json.load(open(os.path.join(HERE, "..", "wes-tertiary-from-vcf.ga"), encoding="utf8"))
    labels = {s["label"]: s for s in wf["steps"].values() if s["type"] != "tool" and s.get("label")}
    filled = set(rd.WF_REF) | set(rd.WF_PARAMS)
    assert filled <= set(labels), filled - set(labels)
    assert set(rd.WF_REF.values()) <= set(rd.REF)
    source = open(os.path.join(HERE, "..", "run_dragen.py"), encoding="utf8").read()
    per_sample = {lab for lab in labels if f'"{lab}"' in source} - filled
    unfilled = set(labels) - filled - per_sample
    optional = {lab for lab in unfilled if json.loads(labels[lab]["tool_state"]).get("optional")}
    assert unfilled == optional, unfilled - optional


def test_reference_order():
    """a preferred name in a later history beats an older name in an earlier one (in run 261008 the HG001
    history's alphamissense.hg38.bcf was taken before release-2026-11-28's insilico_scores.hg38.bcf: no CADD, REVEL)"""
    with tempfile.TemporaryDirectory() as d:
        R = object.__new__(rd.Run)
        R.work, R.a = d, type("A", (), {"ref": {}, "reference_history": ["old", "new"]})()
        R._refs = [("old", {"alphamissense.hg38.bcf": "a1", "hla.dat (IPD-IMGT/HLA 3.66.0)": "h1", "clinvar.GRCh38.vcf.gz": "c1"}),
                   ("new", {"insilico_scores.hg38.bcf": "i2", "clinvar.GRCh38.vcf.gz": "c2"})]
        R._resolved = {}
        assert R.ref("missense") == "i2"
        assert R.ref("clinvar") == "c1", "the same name: the first history given"
        assert R.ref("hla_dat") == "h1", "prefix match"
        R.a.ref = {"missense": ["alphamissense.hg38.bcf"]}
        R._resolved = {}
        assert R.ref("missense") == "a1"
        assert len(open(os.path.join(d, "references.tsv")).read().splitlines()) == 4


def test_arguments():
    base = ["--run-dir", "r", "--name", "n", "--kit-bed", "k", "--kit-name", "K", "--reference-history", "h",
            "--hs38dh", "x", "--work", "w"]
    for bad in (["nosuchstep"], ["--ref", "nosuchrole=x"]):
        try:
            rd.main(base + bad)
        except SystemExit as e:
            assert e.code == 2
        else:
            raise AssertionError(bad)
    fq = ["--name", "n", "--kit-bed", "k", "--kit-name", "K", "--reference-history", "h", "--work", "w"]
    for bad in ([], ["--run-dir", "r"], ["--run-dir", "r", "--hs38dh", "x", "--from-fastq", "f"]):
        try:
            rd.main(fq + bad)
        except SystemExit as e:
            assert e.code == 2, bad
        else:
            raise AssertionError(bad)


def test_adopt():
    """--from-fastq: complete runs only, a later directory wins, FASTQ steps stand for the read tools"""
    import sys
    import types
    jobs = {"inv_a": ["mark_duplicates", "variant_calling"] + list(rd.FASTQ_STEPS) + ["tertiary/clinical_report"],
            "inv_b": ["mark_duplicates", "variant_calling"] + list(rd.FASTQ_STEPS)}
    sys.modules["run_fastq"] = types.SimpleNamespace(
        step_jobs=lambda gi, inv: [(x, {"id": f"{inv}:{x}"}) for x in jobs[inv]])
    with tempfile.TemporaryDirectory() as d:
        for name, samples in (("fq1", {"1": {"name": "L1", "invocation": "inv_b", "failed_steps": [], "report_job": "r"},
                                       "2": {"name": "L2", "invocation": "inv_b", "failed_steps": ["x"]}}),
                              ("fq2", {"1": {"name": "L1", "invocation": "inv_a", "failed_steps": [], "report_job": "r"}})):
            os.makedirs(os.path.join(d, name))
            json.dump({"samples": samples}, open(os.path.join(d, name, "state.json"), "w"))
        R = object.__new__(rd.Run)
        R.work, R.st, cmds = d, {"samples": {}}, []
        R.a = type("A", (), {"from_fastq": [os.path.join(d, "fq1"), os.path.join(d, "fq2")], "exclude": [],
                             "samples": [], "name": "run", "kit_name": "K", "ref_given": {"fasta"}})()
        R.save = lambda: None
        R.ref = lambda role: "masked_fa"
        R.file_of = lambda x: "/galaxy/" + x
        R.outputs = lambda j: {"outFile": "bam:" + j, "output_vcf": "vcf:" + j}

        def sh(c):
            cmds.append(c)
            for x in c.split("'")[1::2]:
                if x.endswith(".bam") or x.endswith(".vcf.gz"):
                    open(x + (".bai" if x.endswith(".bam") else ".tbi"), "w").close()
        R.sh = sh

        class DS:
            def show_dataset(self, x):
                return {"file_name": "/galaxy/" + x, "deleted": False}

        class H:
            def create_history(self, n):
                return {"id": "h:" + n}
        R.gi = type("GI", (), {"datasets": DS(), "histories": H()})()
        old = rd.shared_inputs
        rd.shared_inputs = lambda R: None
        try:
            rd.adopt(R)
        finally:
            rd.shared_inputs = old
            del sys.modules["run_fastq"]
        assert list(R.st["samples"]) == ["1"], "L2's run failed: not used"
        s = R.st["samples"]["1"]
        assert s["fastq_invocation"] == "inv_a", "the later directory wins"
        assert s["dragen_bam"] == "bam:inv_a:mark_duplicates" and s["vcf"] == "vcf:inv_a:variant_calling"
        assert s["jobs"]["wes_mei_pass1"] == "inv_a:mei_calls" and s["jobs"]["mosdepth_targets"] == "inv_a:target_coverage"
        assert s["hs38dh"] == "masked_fa" and s["bam"].endswith(os.path.join("L1", "L1.bam"))
        assert len(cmds) == 2 and "samtools index" in cmds[0] and "bcftools view" in cmds[1]


if __name__ == "__main__":
    for k, f in list(globals().items()):
        if k.startswith("test_"):
            f()
            print(k, "ok")
