#!/usr/bin/env python3
"""Reanalysis of exomes already reported, with the current knowledge release: what is new, changed or gone.

For each report the ClinVar fields of its annotated VCF are replaced by the current release's (bcftools annotate in
Galaxy, as in the workflow), and the report runs again with the current knowledge tables, the sample's own unchanged
inputs, and the earlier findings TSV as "Previous report". ClinVar filters nothing before the report, so a variant
that ClinVar classifies only now is still in the VCF. Reads, calls, CNVs and the other tools are not run again, and the
gnomAD, AlphaMissense, SpliceAI and SnpEff annotations stay as they were: a new release of those needs the workflow.

  reanalyse.py --reference-history "WES reference data release-2026-12-26" --work ~/run1 --out ~/run1/reanalysis
  reanalyse.py --reference-history ... --history "Patient 7 exome" --out ~/p7
  reanalyse.py --reference-history ... --report P7=<job id of its wes_clinical_report> --out ~/p7

--work is the working directory of run_dragen.py or run_fastq.py (its state.json; read, never changed). Reports whose
ClinVar and knowledge tables are already the current ones are skipped (--force runs them all the same, for example
after an update of the report tool). OUT gets NAME.html, NAME.tsv, NAME.txt, changes.tsv (all samples) and
reanalyse.json, which lets an interrupted run continue and makes the next one start from the newest report.
Runs on the Galaxy server, API key as for run_dragen.py. Nothing leaves the server.
"""
import argparse
import csv
import json
import os
import shutil
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import run_dragen as rd  # noqa: E402

REPORT = "wes_clinical_report"
ENDED = ("ok", "error", "deleted", "failed", "paused", "stopped")  # paused: a job it depends on failed
NOT_KNOWLEDGE = {"reference"}  # the genome the sample was analysed with
CHANGE_COLS = ["sample", "tier", "change", "gene", "variant", "hgvs", "what"]


def tool_name(tool_id):
    return tool_id.split("/")[-2] if "/" in tool_id else tool_id


def workflow_knowledge(path=os.path.join(HERE, "wes-tertiary-from-vcf.ga")):
    """({report input -> reference role}, ClinVar step's (tool id, columns)), read from the workflow itself"""
    steps = json.load(open(path, encoding="utf8"))["steps"]
    by = {s.get("label"): s for s in steps.values()}
    roles = {}
    for param, c in by["clinical_report"]["input_connections"].items():
        c = c[0] if isinstance(c, list) else c
        label = steps[str(c["id"])].get("label")
        if label in rd.WF_REF and param not in NOT_KNOWLEDGE:
            roles[param] = rd.WF_REF[label]
    st = by["clinvar_annotation"]
    ts = json.loads(st["tool_state"])
    sec = ts["sec_annofile"]
    sec = json.loads(sec) if isinstance(sec, str) else sec
    return roles, (st["tool_id"], sec["columns"])


def plain_params(params, inputs):
    """the report's settings (text, numbers, choices) of an earlier job"""
    out = {}
    for k, v in params.items():
        if k in inputs or k.startswith("__") or "|" in k or k in ("chromInfo", "dbkey"):
            continue
        try:
            v = json.loads(v) if isinstance(v, str) else v
        except ValueError:
            pass
        if v is not None and not isinstance(v, (dict, list)):
            out[k] = v
    return out


def plan(old, params, roles, refs):
    """inputs of the new report -> (dataset inputs without vcf and previous_tsv, settings). old: {input: dataset id} of the
    earlier job; refs: {role: dataset id}, None where the reference histories have none (the earlier one is kept)"""
    data = {k: v for k, v in old.items() if k not in ("vcf", "previous_tsv")}
    for param, role in roles.items():
        if refs.get(role):
            data[param] = refs[role]
    return data, plain_params(params, old)


def stale_fields(vcf, columns):
    """INFO fields of the ClinVar step that the file already declares"""
    want = [c for c in columns.split(",") if c]
    have = set()
    with open(vcf) as f:
        for line in f:
            if not line.startswith("##"):
                break
            if line.startswith("##INFO=<ID="):
                have.add(line[len("##INFO=<ID="):].split(",", 1)[0])
    return [c for c in want if c in have]


def remove_inputs(vcf, remove):
    """bcftools annotate that only takes the old ClinVar fields off. A step of its own: one call that removes and adds
    the same field writes its values but drops its header line, and bcftools refuses the file the next time"""
    return {"input_file": {"src": "hda", "id": vcf}, "sec_annotate": {"remove": remove}, "output_type": "v"}


def clinvar_inputs(vcf, clinvar, columns):
    """bcftools annotate as in the workflow, nested as Galaxy's input format 21.01 wants it: names it does not know
    ("sec_annofile|columns") are ignored without an error, and the VCF would get no ClinVar"""
    return {"input_file": {"src": "hda", "id": vcf}, "output_type": "v",
            "sec_annofile": {"annofile": {"anno_fmt": "vcf", "annotations": {"src": "hda", "id": clinvar}},
                             "columns": columns}}


def changes_of(path, sample):
    out = []
    with open(path) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if r["category"].startswith("change_"):
                tier, _, what = r["note"].partition("; ")
                out.append([sample, tier.replace("tier ", ""), r["category"][7:], r["gene"],
                            f"{r['chrom']}:{r['pos']} {r['ref']}>{r['alt']}" if r["ref"] else
                            f"{r['chrom']}:{r['pos']}" if r["pos"] else "", r["hgvs_p"] or r["hgvs_c"], what])
    return out


class Reanalysis:
    def __init__(self, a):
        self.a = a
        self.out = os.path.abspath(os.path.expanduser(a.out))
        os.makedirs(self.out, exist_ok=True)
        self.R = rd.Run(argparse.Namespace(galaxy=a.galaxy, work=os.path.join(self.out, "refs"), bin=None, ref={},
                                           reference_history=a.reference_history))
        self.gi = self.R.gi
        self.path = os.path.join(self.out, "reanalyse.json")
        self.st = json.load(open(self.path)) if os.path.exists(self.path) else {}

    def save(self):
        json.dump(self.st, open(self.path + ".tmp", "w"), indent=1)
        os.replace(self.path + ".tmp", self.path)

    def job(self, j):
        return self.gi.jobs.show_job(j, full_details=True)

    def reports(self):
        """{sample: job id of its earlier report}"""
        out = {}
        for x in self.a.report:
            n, _, j = x.partition("=")
            if not j:
                raise SystemExit(f"--report {x}: give NAME=JOB")
            out[n] = j
        if self.a.work:
            st = json.load(open(os.path.join(os.path.expanduser(self.a.work), "state.json")))
            for s in st["samples"].values():
                if s.get("report_job"):
                    out[s["name"]] = s["report_job"]
                else:
                    rd.log(s.get("name"), "has no report yet: left out")
        for h in self.a.history:
            hs = [x for x in self.gi.histories.get_histories(name=h) if not x.get("deleted")]
            if len(hs) != 1:
                raise SystemExit(f"{len(hs)} histories named {h!r}")
            js = [j for j in self.gi.jobs.get_jobs(history_id=hs[0]["id"], limit=1000)
                  if tool_name(j["tool_id"]) == REPORT and j["state"] == "ok"]
            if not js:
                raise SystemExit(f"no finished report in {h!r}")
            out[h.replace("/", "_")] = max(js, key=lambda j: j["create_time"])["id"]
        for n, s in self.st.items():  # an earlier reanalysis is newer than the report it started from
            if n in out and s.get("done"):
                out[n] = s["done"][-1]
        if self.a.samples:
            out = {n: j for n, j in out.items() if n in self.a.samples}
        return out

    def refs(self, roles):
        out = {}
        for role in sorted(set(roles.values()) | {"clinvar"}):
            try:
                out[role] = self.R.ref(role)
            except SystemExit as e:
                if role == "clinvar":
                    raise
                rd.log(str(e) + ": the earlier report's own is kept")
                out[role] = None
        return out

    def source(self, d):
        """the dataset that Galaxy unpacked to make d (a converter job), or d itself"""
        c = self.gi.datasets.show_dataset(d).get("creating_job")
        y = self.job(c) if c else {"tool_id": ""}
        if y["tool_id"].startswith("CONVERTER_") and len(y["inputs"]) == 1:
            return next(iter(y["inputs"].values()))["id"]
        return d

    def clinvar_of(self, vcf):
        """the ClinVar dataset a VCF was refreshed with, if this script made it"""
        c = self.gi.datasets.show_dataset(vcf).get("creating_job")
        y = self.job(c) if c else {"tool_id": ""}
        if tool_name(y["tool_id"]) != "bcftools_annotate":
            return None
        return next((self.source(v["id"]) for k, v in y["inputs"].items() if "annotations" in k), None)

    def submit(self, history, tool_id, inputs):
        r = self.gi.make_post_request(self.gi.url + "/tools", payload={"history_id": history, "tool_id": tool_id,
                                                                      "inputs": inputs, "input_format": "21.01"})
        return r["jobs"][0]["id"]

    def check_inputs(self, job, want):
        """Galaxy can fill a slot with another dataset than asked for: compare what the job really got"""
        got = {k: v["id"] for k, v in self.job(job)["inputs"].items()}
        bad = sorted(k for k in set(got) | set(want) if got.get(k) != want.get(k))
        if bad:
            raise SystemExit(f"job {job}: inputs {bad} are not the ones asked for")

    def check_step(self, job, want, setting):
        """a bcftools step must have got its files and its setting (columns to add, or fields to take off)"""
        y = self.job(job)
        got = {self.source(v["id"]) if "annotations" in k else v["id"] for k, v in y["inputs"].items()}
        text = json.dumps(y["params"])
        if got != set(want) or setting not in text:
            raise SystemExit(f"job {job}: ClinVar was not refreshed (inputs {sorted(got)}): nothing is reported")

    def start(self, name, job, roles, refs, step):
        y = self.job(job)
        if tool_name(y["tool_id"]) != REPORT or y["state"] != "ok":
            raise SystemExit(f"{name}: {job} is not a finished {REPORT} job")
        old = {k: v["id"] for k, v in y["inputs"].items()}
        data, params = plan(old, y["params"], roles, refs)
        if not self.a.force and self.clinvar_of(old["vcf"]) == refs["clinvar"] and \
                all(old.get(k) == v for k, v in data.items()):
            rd.log(name, "already on this release: skipped")
            return
        prev = y["outputs"]["findings"]["id"]
        gone = []
        for k, d in list(data.items()) + [("vcf", old["vcf"]), ("previous report", prev)]:
            x = self.gi.datasets.show_dataset(d)
            if x.get("purged") or x["state"] != "ok":
                gone.append(k)
        if gone:
            rd.log(name, "NOT reanalysed: these inputs were deleted from Galaxy:", ", ".join(gone))
            self.st.setdefault(name, {})["problem"] = "inputs deleted: " + ", ".join(gone)
            return
        if self.a.dry_run:
            rd.log(name, "would run;", sum(old.get(k) != v for k, v in data.items()), "knowledge tables differ")
            return
        hist = self.gi.jobs.show_job(job).get("history_id") or self.gi.datasets.show_dataset(prev)["history_id"]
        tool, columns = step
        path = self.gi.datasets.show_dataset(old["vcf"])["file_name"]
        remove = ",".join("INFO/" + c for c in stale_fields(path, columns))
        rm, base = None, old["vcf"]
        if remove:
            rm = self.submit(hist, tool, remove_inputs(base, remove))
            self.check_step(rm, {base}, remove)
            base = next(iter(self.R.outputs(rm).values()))
        cv = self.submit(hist, tool, clinvar_inputs(base, refs["clinvar"], columns))
        self.check_step(cv, {base, refs["clinvar"]}, columns)
        vcf = next(iter(self.R.outputs(cv).values()))
        want = dict(data, vcf=vcf, previous_tsv=prev)
        new = self.submit(hist, REPORT, dict(params, **{k: {"src": "hda", "id": v} for k, v in want.items()}))
        s = self.st.setdefault(name, {})
        s.pop("problem", None)
        s.update(running=new, remove_job=rm, clinvar_job=cv, columns=columns, vcf=vcf, previous=job, inputs=want, sample_inputs=sorted(
            k for k in data if k not in roles or old.get(k) == data[k]))
        self.save()
        rd.log(name, "started")

    def finish(self, name):
        s = self.st[name]
        while (state := self.gi.jobs.show_job(s["running"])["state"]) not in ENDED:
            time.sleep(5)
        if state != "ok":
            y = self.job(s["running"])
            cv = self.job(s["clinvar_job"])
            y = cv if cv["state"] != "ok" else y
            s["problem"] = f"report {state}" + (f", ClinVar step {cv['state']}" if cv["state"] != "ok" else "")
            rd.log(name, "report", state, (y.get("stderr") or "")[-400:])
            s.pop("running")
            self.save()
            return
        self.check_inputs(s["running"], s["inputs"])
        missing = set(s["columns"].split(",")) - set(stale_fields(self.R.file_of(s["vcf"]), s["columns"]))
        if missing:
            raise SystemExit(f"{name}: the refreshed VCF does not declare {sorted(missing)}: nothing is reported")
        o = self.R.outputs(s["running"])
        for k, ext in (("summary_txt", "txt"), ("findings", "tsv"), ("report", "html")):
            shutil.copyfile(self.R.file_of(o[k]), os.path.join(self.out, f"{name}.{ext}"))
        s.setdefault("done", []).append(s.pop("running"))
        self.save()

    def run(self):
        roles, step = workflow_knowledge()
        reports = self.reports()
        refs = self.refs(roles)
        for n, j in reports.items():
            if not self.st.get(n, {}).get("running"):
                self.start(n, j, roles, refs, step)
        self.save()
        ran = [n for n in reports if self.st.get(n, {}).get("running")]
        for n in ran:
            self.finish(n)
        rows = []
        for n in reports:
            p = os.path.join(self.out, n + ".tsv")
            if n in ran and os.path.exists(p) and not self.st[n].get("problem"):
                rows += changes_of(p, n)
        if ran:
            with open(os.path.join(self.out, "changes.tsv"), "w", newline="") as f:
                w = csv.writer(f, delimiter="\t", lineterminator="\n")
                w.writerow(CHANGE_COLS)
                w.writerows(rows)
        print("sample\tresults: new/changed/gone\tto review: new/changed/gone\tother")
        for n in reports:
            if self.st.get(n, {}).get("problem"):
                print(n, self.st[n]["problem"], sep="\t")
            elif n in ran:
                c = [(r[1], r[2]) for r in rows if r[0] == n]
                print(n, *("/".join(str(c.count((t, k))) for k in ("new", "changed", "removed")) for t in "32"),
                      sum(t == "1" for t, _ in c), sep="\t")
        return 1 if any(self.st.get(n, {}).get("problem") for n in reports) else 0


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0], epilog="\n".join(__doc__.splitlines()[1:]),
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--reference-history", action="append", required=True,
                    help="history with the new release's datasets (install.sh/update.sh --upload); repeat, newest first")
    ap.add_argument("--work", help="working directory of run_dragen.py or run_fastq.py: all its reports")
    ap.add_argument("--history", action="append", default=[], help="history of a single workflow run: its newest report")
    ap.add_argument("--report", action="append", default=[], metavar="NAME=JOB", help="one report by its Galaxy job id")
    ap.add_argument("--out", required=True, help="directory of the results")
    ap.add_argument("--samples", type=lambda x: x.split(","), default=[], help="only these (comma separated)")
    ap.add_argument("--force", action="store_true", help="also reports that are already on this release")
    ap.add_argument("--dry-run", action="store_true", help="show what would run")
    ap.add_argument("--galaxy", default="http://localhost")
    a = ap.parse_args(argv)
    if not (a.work or a.history or a.report):
        ap.error("give --work, --history or --report")
    return Reanalysis(a).run()


if __name__ == "__main__":
    sys.exit(main())
