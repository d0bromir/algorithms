"""A panel's released rules stay in force while it prepares the next version (data/build_vcep.py)."""
import json
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "data"))
import build_vcep  # noqa: E402


def spec(d, sid, gene, **status):
    code = {"label": "PVS1", "evidenceStrengths": [{"label": "Strong", "applicability": "Applicable", "description": "x"}]}
    (d / f"{sid}.json").write_text(json.dumps({"@id": f"https://x/id/{sid}", "version": "1.0", "affiliation": {"label": "P"},
                                               "ruleSets": [{"genes": [{"label": gene}], "criteriaCodes": [code]}], **status}))


def test_released_rules_are_kept_while_the_next_version_is_prepared(tmp_path):
    spec(tmp_path, "GN1", "A", cspecStatus="Released", currentStatus="Released")
    spec(tmp_path, "GN2", "B", cspecStatus="Released", currentStatus="Pilot Rules Submitted")
    spec(tmp_path, "GN3", "C", cspecStatus="Released", currentStatus="Approved For Release")
    spec(tmp_path, "GN4", "D", cspecStatus="Pilot Rules In Prep", currentStatus="Pilot Rules In Prep")
    spec(tmp_path, "GN5", "E", currentStatus="Released")
    assert [r[0] for r in build_vcep.rules(str(tmp_path))] == ["A", "B", "C", "E"]
