#!/usr/bin/env python3
"""Tests of reanalyse.py that need no Galaxy: which inputs change, the ClinVar fields replaced, the change table."""
import os
import sys
import types

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, ".."))
import pytest  # noqa: E402

import reanalyse as ra  # noqa: E402


def test_knowledge_from_the_workflow():
    """every knowledge table is refreshed; nothing that comes from the sample, nor its genome, is"""
    roles, (tool, cols) = ra.workflow_knowledge()
    assert {"gencc", "erepo", "clinvar_protein", "clinvar_splice", "gene_disease", "panels"} <= set(roles)
    assert not {"vcf", "bam", "reference", "cnv_calls", "roh", "artefacts", "previous_tsv", "mother_vcf",
                "target_coverage", "hla", "mosaic_tsv"} & set(roles)
    assert "bcftools_annotate" in tool and {"CLNSIG", "CLNDISDB", "ALLELEID"} <= set(cols.split(","))


def test_plan():
    old = {"vcf": "v", "previous_tsv": "p", "bam": "b", "reference": "g", "gencc": "old1", "pext": "old2"}
    params = {"hpo_terms": '"HP:1"', "max_af": "0.01", "mother_vcf": None, "bam": '{"values": []}', "chromInfo": "x",
              "dbkey": "?", "__input_ext": "vcf", "panel_scope": '"mark"', "sample_name": '""'}
    data, par = ra.plan(old, params, {"gencc": "gencc", "pext": "pext", "erepo": "erepo", "mave": "mave"},
                        {"gencc": "new1", "erepo": "new3", "pext": None, "mave": None})
    assert data == {"bam": "b", "reference": "g", "gencc": "new1", "pext": "old2", "erepo": "new3"}
    assert par == {"hpo_terms": "HP:1", "max_af": 0.01, "panel_scope": "mark", "sample_name": ""}


def test_stale_fields(tmp_path):
    p = tmp_path / "a.vcf"
    p.write_text("##fileformat=VCFv4.2\n##INFO=<ID=CLNSIG,Number=.>\n##INFO=<ID=CLNDN,Number=.>\n"
                 "##INFO=<ID=CLNSIGCONFX,Number=.>\n#CHROM\n1\t1\t.\tA\tC\t.\t.\tCLNDISDB=x\n")
    assert ra.stale_fields(str(p), "CLNSIG,CLNDN,CLNDISDB,CLNSIGCONF") == ["CLNSIG", "CLNDN"]


def test_changes(tmp_path):
    cols = ["category", "gene", "chrom", "pos", "ref", "alt", "hgvs_c", "hgvs_p", "note"]
    p = tmp_path / "s.tsv"
    p.write_text("\n".join("\t".join(r) for r in [
        cols, ["carrier", "A", "1", "5", "C", "T", "c.1C>T", "", "x"],
        ["change_new", "A", "1", "5", "C", "T", "c.1C>T", "p.X", "tier 3; previous: not listed; now: carrier; why"],
        ["change_removed", "B", "2", "9", "", "", "", "", "tier 1; previous: y; now: z; w"]]) + "\n")
    assert ra.changes_of(str(p), "S") == [
        ["S", "3", "new", "A", "1:5 C>T", "p.X", "previous: not listed; now: carrier; why"],
        ["S", "1", "removed", "B", "2:9", "", "previous: y; now: z; w"]]


def test_wrong_input_is_refused():
    """Galaxy put another dataset into a slot than asked for: the report must not be used"""
    r = object.__new__(ra.Reanalysis)
    r.job = lambda j: {"inputs": {"vcf": {"id": "v"}, "gencc": {"id": "other"}}}
    r.check_inputs("j", {"vcf": "v", "gencc": "other"})
    for want in ({"vcf": "v", "gencc": "g"}, {"vcf": "v"}, {"vcf": "v", "gencc": "other", "bam": "b"}):
        with pytest.raises(SystemExit):
            r.check_inputs("j", want)


def test_deleted_input_stops_the_sample():
    """a deleted sample input would silently drop an analysis: the sample is refused, with the reason"""
    r = object.__new__(ra.Reanalysis)
    r.a = types.SimpleNamespace(force=False, dry_run=False)
    r.st = {}
    r.job = lambda j: {"tool_id": "wes_clinical_report", "state": "ok", "params": {}, "outputs": {"findings": {"id": "f"}},
                       "inputs": {"vcf": {"id": "v"}, "bam": {"id": "b"}}}
    r.clinvar_of = lambda v: None
    r.gi = types.SimpleNamespace(datasets=types.SimpleNamespace(
        show_dataset=lambda d: {"state": "ok", "purged": d == "b"}))
    r.submit = lambda *a: pytest.fail("nothing may run")
    r.start("S", "j", {}, {"clinvar": "c"}, ("t", "CLNSIG"))
    assert "bam" in r.st["S"]["problem"]


def test_same_release_is_skipped():
    r = object.__new__(ra.Reanalysis)
    r.a = types.SimpleNamespace(force=False, dry_run=False)
    r.st = {}
    r.job = lambda j: {"tool_id": "wes_clinical_report", "state": "ok", "params": {}, "outputs": {},
                       "inputs": {"vcf": {"id": "v"}, "gencc": {"id": "g"}}}
    r.clinvar_of = lambda v: "c"
    r.start("S", "j", {"gencc": "gencc"}, {"clinvar": "c", "gencc": "g"}, ("t", "CLNSIG"))
    assert r.st == {}


def test_clinvar_really_refreshed():
    """Galaxy ignored settings sent in the wrong form and copied the VCF with its old ClinVar: must be noticed.
    Old fields come off in a step of their own (together, bcftools loses their header lines)"""
    x, y = ra.clinvar_inputs("v", "c", "CLNSIG,CLNDN"), ra.remove_inputs("v", "INFO/CLNSIG")
    assert x["sec_annofile"]["annofile"]["annotations"]["id"] == "c" and not [k for k in x if "|" in k]
    assert "sec_annotate" not in x and "sec_annofile" not in y
    r = object.__new__(ra.Reanalysis)
    good = {"inputs": {"a": {"id": "v"}, "x|annotations": {"id": "unpacked"}},
            "params": {"sec_annofile": '{"columns": "CLNSIG,CLNDN"}'}}
    r.source = lambda d: {"unpacked": "c"}.get(d, d)
    r.job = lambda j: good
    r.check_step("j", {"v", "c"}, "CLNSIG,CLNDN")
    for bad in (dict(good, inputs={"a": {"id": "v"}}), dict(good, params={"sec_annofile": "{}"})):
        r.job = lambda j, bad=bad: bad
        with pytest.raises(SystemExit):
            r.check_step("j", {"v", "c"}, "CLNSIG,CLNDN")


def test_paused_job_ends_the_wait():
    """a report whose ClinVar step failed is paused by Galaxy, not failed: do not wait for ever"""
    r = object.__new__(ra.Reanalysis)
    r.st = {"S": {"running": "j", "clinvar_job": "c"}}
    r.gi = types.SimpleNamespace(jobs=types.SimpleNamespace(show_job=lambda j: {"state": "paused"}))
    r.job = lambda j: {"state": "error", "stderr": "no"}
    r.save = lambda: None
    r.finish("S")
    assert "ClinVar step error" in r.st["S"]["problem"] and "running" not in r.st["S"]


def test_source_of_an_unpacked_copy():
    r = object.__new__(ra.Reanalysis)
    r.gi = types.SimpleNamespace(datasets=types.SimpleNamespace(
        show_dataset=lambda d: {"creating_job": {"copy": "j1", "made": "j2"}.get(d)}))
    r.job = lambda j: {"j1": {"tool_id": "CONVERTER_gz_to_uncompressed", "inputs": {"i": {"id": "c"}}},
                       "j2": {"tool_id": "upload1", "inputs": {}}}[j]
    assert [r.source(x) for x in ("copy", "made", "up")] == ["c", "made", "up"]
