#!/usr/bin/env python3
"""Run the exomes of a sequencing run from their FASTQ files through the FASTQ workflow in Galaxy, one at a time.

    run_fastq.py --fastq-dir /data/seqruns/<run>/Analysis/1/Data/fastq --name <run> --lab-work ~/runs/<run> \\
        --work ~/runs/<run>-fastq --reference-history ... [--samples 10,12] [--phenotypes pheno.tsv]

Runs on the Galaxy server like run_dragen.py, whose working directory (--lab-work) gives the other samples' genotype
fingerprints and, without --panel-dir, the laboratory references: for each sample the kit references, the mosaic panel
of normals, the artefact list and the CNV panel built WITHOUT that sample from the DRAGEN BAMs of the same run. With
--panel-dir they come from a directory built from earlier FASTQ runs instead (run_dragen.py --from-fastq
--save-panel), which suits this workflow's aligner and caller (README section 7, ROADMAP item 30).

The FASTQ files are linked, not copied. The workflow keeps every intermediate, about three times the size of the
FASTQ files, so this script
  * starts a sample only when the Galaxy disk has room for it (--factor x FASTQ + --index-gb + --reserve-gb),
  * deletes the trimmed reads once they are mapped and the first BAM once its duplicates are marked (both are made
    again by a rerun), and
  * cancels the workflow when less than --stop-gb is left, as the disk is shared.
Reports, findings and plain-language summaries go to WORK/results, the time of every step to WORK/<sample>.steps.tsv.

Families (--families TSV: child, mother, father, affected parents; "-" for a parent without reads): the parents run
before the child, both at a time when the disk has room, and the child's run gets their variant calls, aligned reads
and CNV ratios. Relatives are left out of each other's CNV panel, as a CNV they share would hide in it.

A kit without a run_dragen.py run: --kit-bed (Ensembl names) and, from at least 3 other exomes of the kit, --cnv-panel
(their mosdepth *.regions.bed) replace --lab-work. The kit references then stay empty, so the report leaves out the
gene-copy results that need them.
"""
import argparse
import filecmp
import glob
import json
import os
import re
import shutil
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from run_dragen import WF_PARAMS, WF_REF, Run, log, parents, read_families, relatives  # noqa: E402

WORKFLOW = "WES tertiary analysis from FASTQ (v1)"
KIT_REF = {
    "CYP2D6 kit reference (wes_cyp2d6)": "cyp2d6", "SMN kit reference (wes_smn)": "smn",
    "Alpha-globin kit reference (wes_hba)": "hba", "Paralog kit reference (wes_paralog)": "paralog",
    "PMS2 kit reference (wes_pms2)": "pms2", "STRC kit reference (wes_strc)": "strc",
    "NCF1 kit reference (wes_ncf1)": "ncf1", "SV kit reference (wes_sv)": "sv", "MEI kit reference (wes_mei)": "mei",
    "Repeat kit reference (wes_repeats)": "repeats", "Mosaic panel of normals (VCF)": "mosaic_pon",
    "Recurrent artefacts (VCF)": "artefacts",
}
EXTRA_REF = {
    "Segmental duplications (BED)": "segdups", "Mitochondrial frequencies (gnomAD chrM VCF)": "gnomad_mt",
    "HLA alleles (IPD-IMGT/HLA hla.dat)": "hla_dat", "KIR alleles (IPD-KIR kir.dat)": "kir_dat",
    "Reference genome (FASTA)": "fasta_masked", "Coding regions (BED)": "cds", "ClinVar (VCF)": "clinvar",
    "Population allele frequencies (VCF)": "gnomad", "SnpEff database": "snpeff",
}
PARENT_INPUTS = {  # workflow input of the child, without "Mother: " / "Father: " -> step and output of the parent's run
    "variant calls (VCF)": ("variant_calling", "output_vcf"), "aligned reads (BAM)": ("mark_duplicates", "outFile"),
    "CNV per-target ratios": ("cnv_calling", "targets"),
}
PANEL_FILES = {"mosaic_pon": ("mosaic_pon.vcf", "vcf"), "artefacts": ("artefacts.vcf.gz", "vcf_bgzip")}
# intermediate step -> the step after which nothing reads it any more
DROP = {"trimming": "mapping", "mapping": "mark_duplicates"}


def free_gb(path):
    return shutil.disk_usage(path).free / 1e9


def fastqs(d):
    """{sample: (R1, R2)} of bcl2fastq/BCL Convert names; several lanes per sample are refused"""
    out = {}
    for p in sorted(glob.glob(os.path.join(d, "*_R1_001.fastq.gz"))):
        m = re.match(r"(.+?)_S\d+(_L\d+)?_R1_001\.fastq\.gz$", os.path.basename(p))
        if not m or m.group(1) == "Undetermined":
            continue
        if m.group(1) in out:
            raise SystemExit(f"sample {m.group(1)} has several lanes: merge them first (cat, "
                             "R1 and R2 in the same lane order)")
        r2 = p.replace("_R1_001.fastq.gz", "_R2_001.fastq.gz")
        if not os.path.exists(r2):
            raise SystemExit(f"no R2 for {p}")
        out[m.group(1)] = (p, r2)
    return out


def batches(todo, families):
    """the samples to run, in groups that do not need each other's results: parents are added and come first"""
    out, done = [], set()

    def add(names, path=()):
        names = [x for x in names if x not in done]
        for x in names:
            if x in path:
                raise SystemExit(f"{x} is its own ancestor in the families file")
            add(parents(families, x), path + (x,))
        names = [x for x in dict.fromkeys(names) if x not in done]
        if names:
            out.append(names)
            done.update(names)
    for x in todo:
        add([x])
    return out


def library(R, name):
    gi = R.gi
    libs = [x for x in gi.libraries.get_libraries(name=name) if not x.get("deleted")]
    return libs[0]["id"] if libs else gi.libraries.create_library(name, "FASTQ files linked in place, not copied")["id"]


def collection(R, history, name, kind, elements):
    return R.gi.histories.create_dataset_collection(
        history, {"collection_type": kind, "name": name, "element_identifiers": elements})["id"]


def link_reference(R, path):
    """the FASTA linked into the run's shared history, used instead of the reference histories' one"""
    gi, sh = R.gi, R.st["shared"]
    if sh.get("fasta_path") != path:
        lib = library(R, f"{R.a.name} FASTQ (wes-tertiary)")
        ld = gi.libraries.upload_from_galaxy_filesystem(lib, path, file_type="fasta", dbkey="hg38",
                                                        link_data_only="link_to_files")[0]["id"]
        while gi.libraries.show_dataset(lib, ld)["state"] not in ("ok", "error", "failed_metadata"):
            time.sleep(5)
        d = gi.histories.upload_dataset_from_library(sh["history"], ld)["id"]
        if R.wait_ds(d) != "ok":
            raise SystemExit(f"{path} was not linked correctly")
        sh.update(fasta=d, fasta_path=path)
        R.save()
    R.ref("cds")  # reads the histories, so that the next line is not overwritten
    R._resolved["fasta_masked"] = sh["fasta"]


def link_reads(R, s, nm, pair):
    gi, lib = R.gi, library(R, f"{R.a.name} FASTQ (wes-tertiary)")
    ids = s.setdefault("fastq", {})
    for side, p in zip(("forward", "reverse"), pair):
        if side not in ids:
            ld = gi.libraries.upload_from_galaxy_filesystem(lib, p, file_type="fastqsanger.gz", dbkey="hg38",
                                                            link_data_only="link_to_files")[0]["id"]
            while gi.libraries.show_dataset(lib, ld)["state"] not in ("ok", "error", "failed_metadata"):
                time.sleep(5)
            ids[side] = gi.histories.upload_dataset_from_library(s["history"], ld)["id"]
            R.save()
            if R.wait_ds(ids[side]) != "ok" or R.gi.datasets.show_dataset(ids[side])["file_size"] != os.path.getsize(p):
                raise SystemExit(f"{nm}: {p} was not linked correctly")
    if "reads" not in s:
        s["reads"] = collection(R, s["history"], f"{nm} reads", "list:paired", [
            {"name": nm, "src": "new_collection", "collection_type": "paired",
             "element_identifiers": [{"name": k, "src": "hda", "id": ids[k]} for k in ("forward", "reverse")]}])
        R.save()


def panel_file(R, s, k):
    """one laboratory reference of --panel-dir, uploaded once into the sample's history"""
    fn, ft = PANEL_FILES.get(k, (f"{k}.tsv", "tabular"))
    up = s.setdefault("panel_uploads", {})
    if k not in up:
        up[k] = R.upload(os.path.join(R.a.panel_dir, fn), s["history"],
                         f"{k} laboratory reference ({os.path.basename(R.a.panel_dir.rstrip('/'))})", ft)
        R.save()
    return up[k]


def parent_inputs(R, families, nm, steps_of=None):
    """the child's inputs from its parents' finished runs"""
    steps_of = steps_of or (lambda inv: step_jobs(R.gi, inv))
    out, by_name = {}, {s["name"]: s for s in R.st["samples"].values()}
    for who in ("mother", "father"):
        p = families.get(nm, {}).get(who)
        if not p:
            continue
        s = by_name.get(p, {})
        if not s.get("report_job") or s.get("failed_steps") or "mark_duplicates" in s.get("dropped", []):
            raise SystemExit(f"{nm}: the run of the {who} {p} is not finished, or its reads were deleted")
        jobs = {}
        for label, j in steps_of(s["invocation"]):
            jobs.setdefault(label, []).append(j["id"])
        for label, (step, output) in PARENT_INPUTS.items():
            ids = [R.outputs(j).get(output) for j in jobs.get(step, [])]
            if len(ids) != 1 or not ids[0]:
                raise SystemExit(f"{nm}: {output} of step {step} not found once in the run of {p}")
            out[f"{who.capitalize()}: {label}"] = {"src": "hda", "id": ids[0]}
    if out:
        out["Affected parents"] = families[nm]["affected"]
    return out


def panel_relatives(pdir, kin):
    """the relatives among the exomes a laboratory reference directory was built from"""
    p = os.path.join(pdir or "", "panel.json")
    return sorted(kin & set(json.load(open(p))["exomes"])) if pdir and os.path.exists(p) else []


INDEX_FILES = (".amb", ".ann", ".bwt", ".pac", ".sa")


def shared_index(rows, fasta, wanted="auto"):
    """The entry of Galaxy's bwa_mem_indexes table (value, dbkey, name, path) whose index was built from the FASTA of this
    run: the same content, all index files present and none older than the FASTA. A masked and an unmasked assembly have the
    same names and lengths, so the content is compared. wanted: "auto", "none" or an entry's value -> (value or None, why)"""
    if wanted == "none":
        return None, "not asked for"
    why = "no index of this FASTA in Galaxy's bwa_mem_indexes table (install.sh bwa-index)"
    for value, _dbkey, _name, path in (r[:4] for r in rows):
        if wanted not in ("auto", value):
            continue
        if not os.path.exists(path) or not all(os.path.exists(path + e) for e in INDEX_FILES):
            bad = "its files are not all there"
        elif min(os.path.getmtime(path + e) for e in INDEX_FILES) < os.path.getmtime(path):
            bad = "it is older than its FASTA"
        elif not os.path.samefile(path, fasta) and (os.path.getsize(path) != os.path.getsize(fasta)
                                                    or not filecmp.cmp(path, fasta, shallow=False)):
            bad = "it was built from another FASTA"
        else:
            return value, path
        if wanted == value or bad != "it was built from another FASTA":
            why = f"index {value} is not used: {bad}"
    return None, why


def with_index(wf, value):
    """an exported workflow whose mapping step uses the server's index `value` instead of building one in the job"""
    wf = json.loads(json.dumps(wf))
    st = [x for x in wf["steps"].values() if x.get("label") == "mapping"]
    if len(st) != 1 or "/bwa_mem/" not in (st[0].get("tool_id") or ""):
        raise SystemExit("the workflow has no single BWA-MEM step called mapping")
    state = json.loads(st[0]["tool_state"])
    state["reference_source"] = {"reference_source_selector": "cached", "__current_case__": 0, "ref_file": value}
    st[0]["tool_state"] = json.dumps(state)
    st[0]["input_connections"].pop("reference_source|ref_file")
    wf["name"] = f"{wf['name']} (BWA index {value})"
    wf.pop("uuid", None)
    return wf


def workflow_id(R):
    """the workflow to run: the installed one, or its copy that uses the server's BWA index of this run's reference"""
    gi, a = R.gi, R.a
    wf = [w for w in gi.workflows.get_workflows() if w["name"] == WORKFLOW]
    if not wf:
        raise SystemExit(f"workflow {WORKFLOW!r} not found")
    if getattr(R, "index", None) is None:
        fasta = os.path.realpath(gi.datasets.show_dataset(R.ref("fasta_masked"))["file_name"])
        R.index = shared_index(gi.tool_data.show_data_table("bwa_mem_indexes")["fields"], fasta, a.bwa_index)
        if not R.index[0] and a.bwa_index not in ("auto", "none"):
            raise SystemExit(R.index[1])
        log("BWA index", f"{R.index[0]} ({R.index[1]})" if R.index[0] else f"built in every mapping job: {R.index[1]}")
    if not R.index[0]:
        return wf[0]["id"]
    full = gi.workflows.export_workflow_dict(wf[0]["id"])
    key = f"{wf[0]['id']} {full.get('uuid')} {R.index[0]}"
    ids = R.st.setdefault("index_workflow", {})
    if key not in ids:
        ids[key] = gi.workflows.import_workflow_dict(with_index(full, R.index[0]))["id"]
        R.save()
    return ids[key]


def start(R, lab, sid, pair, pheno, families):
    """history, inputs and invocation of one sample"""
    gi, a = R.gi, R.a
    old = lab["samples"][sid]
    nm = old["name"]
    s = R.st["samples"].setdefault(sid, {"name": nm})
    if "invocation" in s:
        return s
    if "history" not in s:
        s["history"] = gi.histories.create_history(f"{a.name} {nm} from FASTQ")["id"]
        R.save()
    link_reads(R, s, nm, pair)
    kin = relatives(families, nm)
    pdir = a.panel_dir or old.get("panel_dir")
    if "cnv_panel" not in s:
        files = [p for p in sorted(glob.glob(os.path.join(a.cnv_panel or os.path.join(pdir, "cnv"), "*.regions.bed")))
                 if os.path.basename(p)[:-len(".regions.bed")] not in kin | {nm}] if a.cnv_panel or pdir else []
        log(nm, f"CNV panel of {len(files)} exomes", f"(relatives left out: {', '.join(sorted(kin))})" if kin else "")
    if "cnv_panel" not in s and files:
        s["cnv_panel"] = collection(R, s["history"], f"CNV panel without {nm}", "list", [
            {"name": os.path.basename(p)[:-len(".regions.bed")], "src": "hda",
             "id": R.shared_upload(p, f"{os.path.basename(p)[:-len('.regions.bed')]} per-target depth")} for p in files])
        R.save()
    if "fingerprints" not in s:
        fp = {o["name"]: R.outputs(o["jobs"]["wes_identity"])["fingerprint"]
              for k, o in sorted(lab["samples"].items()) if k != sid and "jobs" in o}
        for k, o in sorted(R.st["samples"].items()):  # without a laboratory run: the samples this script has finished
            if k != sid and o["name"] not in fp and o.get("report_job"):
                fp.update({o["name"]: R.outputs(j["id"])["fingerprint"] for x, j in step_jobs(gi, o["invocation"])
                           if x == "sample_identity" and j["state"] == "ok"})
        if fp:
            s["fingerprints"] = collection(R, s["history"], f"Fingerprints without {nm}", "list", [
                {"name": k, "src": "hda", "id": v} for k, v in sorted(fp.items())])
            R.save()
    wf = workflow_id(R)
    steps = {v["label"]: k for k, v in gi.workflows.show_workflow(wf)["inputs"].items()}
    x = {"Paired-end reads": {"src": "hdca", "id": s["reads"]},
         "Exome target regions (BED)": {"src": "hda", "id": lab["shared"]["kit"]}}
    for label, k in (("CNV reference panel (per-target depth)", "cnv_panel"),
                     ("Fingerprints of other samples (wes_identity)", "fingerprints")):
        if k in s:
            x[label] = {"src": "hdca", "id": s[k]}
    for label, role in {**WF_REF, **EXTRA_REF}.items():
        if label in steps and R.has_ref(role):
            x[label] = {"src": "hda", "id": R.ref(role)}
    shared = panel_relatives(pdir, kin)
    for label, k in KIT_REF.items() if a.panel_dir or a.lab_work else ():
        if k == "artefacts" and shared:
            log(nm, f"WARNING: no artefact list: {pdir} was built with {', '.join(shared)}, a relative, whose rare "
                    "variants would count as artefacts (run_dragen.py --families leaves relatives out)")
            continue
        x[label] = {"src": "hda", "id": panel_file(R, s, k) if a.panel_dir else old["panel_uploads"][k]}
    for label, v in WF_PARAMS.items():
        if not label.startswith("Quality filter"):  # the workflow's own default, made for FreeBayes' QUAL
            x[label] = v
    x.update(parent_inputs(R, families, nm))
    hpo, pan = pheno.get(nm, ("", ""))
    if hpo:
        x["Patient phenotype (HPO terms)"] = hpo
    if pan:
        x["Panels to apply"] = pan
    missing = [k for k in x if k not in steps]
    if missing:
        raise SystemExit(f"the workflow in Galaxy has no input(s) {missing}")
    log(nm, "inputs left empty:", ", ".join(sorted(set(steps) - set(x))))
    s["inputs"] = x
    s["invocation"] = gi.workflows.invoke_workflow(wf, inputs={steps[k]: v for k, v in x.items()},
                                                   history_id=s["history"], inputs_by="step_index")["id"]
    s["started"] = time.time()
    R.save()
    log(nm, "workflow invoked", s["invocation"])
    return s


def step_jobs(gi, inv, prefix=""):
    """[(step label, job)] of an invocation and its subworkflows"""
    out = []
    for st in gi.invocations.show_invocation(inv)["steps"]:
        label = prefix + (st.get("workflow_step_label") or str(st.get("order_index")))
        if st.get("subworkflow_invocation_id"):
            out += step_jobs(gi, st["subworkflow_invocation_id"], label + "/")
        else:
            out += [(label, j) for j in gi.invocations.show_invocation_step(inv, st["id"]).get("jobs", [])]
    return out


def drop(R, s, label, jobs):
    """purge the datasets an intermediate step made"""
    for j in jobs:
        for k, v in R.gi.jobs.show_job(j["id"])["outputs"].items():
            d = R.gi.datasets.show_dataset(v["id"])
            if d["extension"].startswith("fastq") or d["extension"] == "bam":
                R.gi.histories.delete_dataset(s["history"], v["id"], purge=True)
                log(s["name"], f"deleted the {label} {k} ({d['file_size'] / 1e9:.1f} GB)")
    s.setdefault("dropped", []).append(label)
    R.save()


def lost_reads(raw, trimming):
    """what is wrong with the read counts of FastQC (the two raw files) and fastp (its JSON report), or None.
    fastp 1.4.0 stops without an error where a block-gzipped FASTQ goes on as an ordinary gzip file"""
    n = [int(m.group(1)) for m in (re.search(r"^Total Sequences\t(\d+)", x, re.M) for x in raw) if m]
    seen = json.loads(trimming)["summary"]["before_filtering"]["total_reads"]
    if len(n) != 2:
        return f"FastQC gave {len(n)} read counts instead of 2"
    if n[0] != n[1]:
        return f"R1 has {n[0]:,} reads, R2 {n[1]:,}"
    return None if seen == sum(n) else f"the FASTQ files hold {sum(n):,} reads, trimming read only {seen:,}"


def check_reads(R, s, by):
    """stop the sample when reads were lost between the FASTQ files and the trimming"""
    steps = by.get("fastqc_raw", []), by.get("trimming", [])
    if s.get("reads_checked") or len(steps[0]) < 2 or not steps[1] or any(j["state"] != "ok" for x in steps for j in x):
        return
    text = lambda j, k: open(R.file_of(R.outputs(j["id"])[k]), encoding="utf-8").read()
    bad = lost_reads([text(j, "text_file") for j in steps[0]], text(steps[1][0], "report_json"))
    if bad:
        cancel(R.gi, s["invocation"])
        raise SystemExit(f"{s['name']}: {bad}; workflow cancelled")
    s["reads_checked"] = True
    R.save()
    log(s["name"], "every read of the FASTQ files went into the trimming")


def cancel(gi, invocation):
    gi.invocations.cancel_invocation(invocation)
    for _l, j in step_jobs(gi, invocation):
        if j["state"] in ("new", "queued", "running"):
            gi.jobs.cancel_job(j["id"])


def follow(R, s):
    """wait for a sample's workflow; delete intermediates; stop when the disk runs low -> True when all jobs are ok"""
    gi, a, seen, low = R.gi, R.a, {}, free_gb(R.a.galaxy_files)
    while True:
        inv = gi.invocations.show_invocation(s["invocation"])["state"]
        sj = step_jobs(gi, s["invocation"])
        by = {}
        for label, j in sj:
            by.setdefault(label, []).append(j)
            if seen.get(j["id"]) != j["state"]:
                seen[j["id"]] = j["state"]
                if j["state"] in ("running", "ok", "error", "deleted", "paused"):
                    log(s["name"], label, j["state"], f"({free_gb(a.galaxy_files):.0f} GB free)")
        check_reads(R, s, by)
        for x, after in DROP.items():
            if x not in s.get("dropped", []) and by.get(after) and all(j["state"] == "ok" for j in by[after]):
                drop(R, s, x, by[x])
        free = free_gb(a.galaxy_files)
        low = min(low, free)
        if free < a.stop_gb:
            for x in R.st["samples"].values():  # a family's other parent may run at the same time
                if "invocation" in x and not x.get("report_job"):
                    cancel(gi, x["invocation"])
            raise SystemExit(f"{s['name']}: only {free:.1f} GB left, workflow cancelled")
        states = [j["state"] for _l, j in sj]
        if inv in ("scheduled", "completed", "failed", "cancelled") and not any(
                x in ("new", "queued", "running", "waiting", "upload", "resubmitted") for x in states):
            break
        time.sleep(60)
    s["min_free_gb"] = round(low, 1)
    bad = sorted({label for label, j in sj if j["state"] != "ok"})
    with open(os.path.join(R.work, f"{s['name']}.steps.tsv"), "w") as f:
        f.write("step\tstate\tseconds\tjob\n")
        for label, j in sj:
            m = {x["name"]: x["raw_value"] for x in gi.jobs.get_metrics(j["id"])}
            f.write(f"{label}\t{j['state']}\t{int(float(m.get('runtime_seconds', 0)))}\t{j['id']}\n")
    s["hours"] = round((time.time() - s["started"]) / 3600, 2)
    s["failed_steps"] = bad
    R.save()
    log(s["name"], "workflow", inv, f"{len(sj)} jobs, {s['hours']} h, lowest free disk {low:.0f} GB;",
        f"failed: {bad}" if bad else "all ok")
    return inv != "failed" and inv != "cancelled" and not bad


def collect(R, s):
    res = os.path.join(R.work, "results")
    os.makedirs(res, exist_ok=True)
    for label, j in step_jobs(R.gi, s["invocation"]):
        if label.endswith("clinical_report") and j["state"] == "ok":
            out = R.outputs(j["id"])
            for k, ext in (("summary_txt", "txt"), ("findings", "tsv"), ("report", "html")):
                shutil.copyfile(R.file_of(out[k]), os.path.join(res, f"{s['name']}.{ext}"))
            s["report_job"] = j["id"]
            R.save()
            log(s["name"], "report in", res)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0], formatter_class=argparse.RawDescriptionHelpFormatter,
                                 epilog="\n".join(__doc__.splitlines()[1:]))
    ap.add_argument("--fastq-dir", required=True)
    ap.add_argument("--name", required=True, help="name of the run in Galaxy")
    ap.add_argument("--lab-work", help="working directory of run_dragen.py for this run (its panels)")
    ap.add_argument("--kit-bed", help="without --lab-work: the kit's target BED, in the reference's chromosome names")
    ap.add_argument("--cnv-panel", help="directory with the per-target depth (<sample>.regions.bed) of at least 3 other "
                                        "exomes of the kit, instead of the laboratory references' one")
    ap.add_argument("--families", help="TSV: child, mother, father, affected parents (unknown, none, mother, father, "
                                       "both); the parents run first and the child's run gets their results")
    ap.add_argument("--panel-dir", help="laboratory references built from earlier FASTQ runs (run_dragen.py "
                                        "--from-fastq --save-panel) instead of the DRAGEN-based ones of --lab-work")
    ap.add_argument("--work", required=True)
    ap.add_argument("--reference-history", action="append", required=True)
    ap.add_argument("--fasta", help="reference FASTA (Ensembl names) linked from the server instead of the "
                                    "histories' *.masked.fa: the masked assembly of data/mask_reference.py")
    ap.add_argument("--samples", default="", help="only these samples, in this order (default: all, smallest first)")
    ap.add_argument("--phenotypes", help="TSV: sample name, HPO terms, panels to apply")
    ap.add_argument("--galaxy", default="http://localhost")
    ap.add_argument("--galaxy-files", default="/data/galaxy", help="a path on the disk where Galaxy writes")
    ap.add_argument("--factor", type=float, default=3.0, help="working space per GB of FASTQ (default 3)")
    ap.add_argument("--bwa-index", default="auto", help="entry of Galaxy's bwa_mem_indexes table for the mapping step; "
                    "auto: the one built from this run's FASTA, else the index is built in every mapping job; none: always build")
    ap.add_argument("--index-gb", type=float, default=6, help="BWA index built in the mapping job")
    ap.add_argument("--reserve-gb", type=float, default=5)
    ap.add_argument("--stop-gb", type=float, default=3)
    ap.add_argument("--wait", action="store_true", help="wait until a sample fits on the disk instead of skipping it")
    ap.add_argument("--drop-bam", action="store_true",
                    help="(reanalyse.py then cannot refresh the report) delete a sample's final BAM once its report is done (a rerun makes it again)")
    ap.add_argument("--dry-run", action="store_true", help="show which samples fit on the disk, start nothing")
    a = ap.parse_args(argv)
    a.bin, a.ref = None, {}
    if bool(a.lab_work) == bool(a.kit_bed):
        ap.error("give either --lab-work or --kit-bed")
    if a.panel_dir:
        a.panel_dir = os.path.abspath(os.path.expanduser(a.panel_dir))
        if not os.path.exists(os.path.join(a.panel_dir, "DONE")):
            ap.error(f"{a.panel_dir} is not a finished panel directory (no DONE)")
    R = Run(a)
    if a.lab_work:
        lab = json.load(open(os.path.join(os.path.expanduser(a.lab_work), "state.json")))
        if "shared" not in R.st:
            R.st["shared"] = {"history": lab["shared"]["history"]}
        fq = {k: v for k, v in fastqs(a.fastq_dir).items() if k in lab["samples"]}
    else:
        fq = fastqs(a.fastq_dir)
        sh = R.st.setdefault("shared", {})
        if not a.dry_run:
            if "history" not in sh:
                sh["history"] = R.gi.histories.create_history(f"{a.name}: shared inputs")["id"]
                R.save()
            if "kit" not in sh:
                sh["kit"] = R.upload(a.kit_bed, sh["history"], os.path.basename(a.kit_bed), "bed")
                R.save()
        lab = {"samples": {k: {"name": k} for k in fq}, "shared": sh}
    sid_of = {lab["samples"][k]["name"]: k for k in fq}
    families = read_families(a.families, sid_of) if a.families else {}
    size = {k: sum(os.path.getsize(p) for p in v) / 1e9 for k, v in fq.items()}
    todo = [x for x in a.samples.split(",") if x] or sorted(fq, key=size.get)
    pheno = {}
    if a.phenotypes:
        for line in open(a.phenotypes):
            t = line.rstrip("\n").split("\t") + ["", ""]
            if t[0] and not t[0].startswith("#"):
                pheno[t[0]] = (t[1], t[2])
    if a.fasta and not a.dry_run:
        link_reference(R, os.path.abspath(a.fasta))
    waiting = []

    def finish(sid):
        s = R.st["samples"][sid]
        ok = follow(R, s)
        collect(R, s)
        if not ok:
            raise SystemExit(f"{s['name']}: stopped, see {R.work}/{s['name']}.steps.tsv")
        for x in [s] + [R.st["samples"][sid_of[p]] for p in parents(families, s["name"])]:
            if a.drop_bam and x.get("report_job") and "mark_duplicates" not in x.get("dropped", []) and all(
                    R.st["samples"].get(sid_of[c], {}).get("report_job")  # a parent's reads until its children are done
                    for c in families if x["name"] in parents(families, c)):
                drop(R, x, "mark_duplicates", [j for y, j in step_jobs(R.gi, x["invocation"]) if y == "mark_duplicates"])

    for batch in batches([lab["samples"][x]["name"] for x in todo], families):
        running = []
        for nm in batch:
            sid = sid_of[nm]
            s = R.st["samples"].get(sid, {})
            if s.get("report_job"):
                log(nm, "done before")
                continue
            lacking = [p for p in parents(families, nm) if p in waiting]
            if lacking:
                log(nm, "not run: no result of", ", ".join(lacking))
                waiting.append(nm)
                continue
            need, free = a.factor * size[sid] + a.index_gb + a.reserve_gb, free_gb(a.galaxy_files)
            free -= sum(a.factor * size[x] + a.index_gb for x in running)  # what the runs started just now will take
            if running and need > free:  # the other parent alone first
                while running:
                    finish(running.pop(0))
                free = free_gb(a.galaxy_files)
            if a.wait and not a.dry_run and "invocation" not in s and need > free:
                log(nm, f"needs {need:.0f} GB, {free:.0f} GB free: waiting for space")
                while free_gb(a.galaxy_files) < need:
                    time.sleep(120)
                free = free_gb(a.galaxy_files)
            if a.dry_run or ("invocation" not in s and need > free):
                log(nm, f"{size[sid]:.1f} GB of FASTQ needs {need:.0f} GB, {free:.0f} GB free:",
                    "fits" if need <= free else "does NOT fit")
                waiting += [nm] * (need > free)
                continue
            start(R, lab, sid, fq[sid], pheno, families)
            running.append(sid)
        for sid in running:
            finish(sid)
    if waiting:
        log("not run for lack of disk space:", ", ".join(waiting))


if __name__ == "__main__":
    main()
