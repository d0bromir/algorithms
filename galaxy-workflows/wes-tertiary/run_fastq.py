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
"""
import argparse
import glob
import json
import os
import re
import shutil
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from run_dragen import WF_PARAMS, WF_REF, Run, log  # noqa: E402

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
            raise SystemExit(f"sample {m.group(1)} has several lanes: merge them first")
        r2 = p.replace("_R1_001.fastq.gz", "_R2_001.fastq.gz")
        if not os.path.exists(r2):
            raise SystemExit(f"no R2 for {p}")
        out[m.group(1)] = (p, r2)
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


def start(R, lab, sid, pair, pheno):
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
    pdir = a.panel_dir or old["panel_dir"]
    if "cnv_panel" not in s:
        files = [p for p in sorted(glob.glob(os.path.join(pdir, "cnv", "*.regions.bed")))
                 if os.path.basename(p) != f"{nm}.regions.bed"]
        s["cnv_panel"] = collection(R, s["history"], f"CNV panel without {nm}", "list", [
            {"name": os.path.basename(p)[:-len(".regions.bed")], "src": "hda",
             "id": R.shared_upload(p, f"{os.path.basename(p)[:-len('.regions.bed')]} per-target depth")} for p in files])
        R.save()
    if "fingerprints" not in s:
        s["fingerprints"] = collection(R, s["history"], f"Fingerprints without {nm}", "list", [
            {"name": o["name"], "src": "hda", "id": R.outputs(o["jobs"]["wes_identity"])["fingerprint"]}
            for k, o in sorted(lab["samples"].items()) if k != sid])
        R.save()
    wf = [w for w in gi.workflows.get_workflows() if w["name"] == WORKFLOW]
    if not wf:
        raise SystemExit(f"workflow {WORKFLOW!r} not found")
    steps = {v["label"]: k for k, v in gi.workflows.show_workflow(wf[0]["id"])["inputs"].items()}
    x = {"Paired-end reads": {"src": "hdca", "id": s["reads"]},
         "Exome target regions (BED)": {"src": "hda", "id": lab["shared"]["kit"]},
         "CNV reference panel (per-target depth)": {"src": "hdca", "id": s["cnv_panel"]},
         "Fingerprints of other samples (wes_identity)": {"src": "hdca", "id": s["fingerprints"]}}
    for label, role in {**WF_REF, **EXTRA_REF}.items():
        if label in steps:
            x[label] = {"src": "hda", "id": R.ref(role)}
    for label, k in KIT_REF.items():
        x[label] = {"src": "hda", "id": panel_file(R, s, k) if a.panel_dir else old["panel_uploads"][k]}
    for label, v in WF_PARAMS.items():
        if not label.startswith("Quality filter"):  # the workflow's own default, made for FreeBayes' QUAL
            x[label] = v
    hpo, pan = pheno.get(nm, ("", ""))
    if hpo:
        x["Patient phenotype (HPO terms)"] = hpo
    if pan:
        x["Panels to apply"] = pan
    missing = [k for k in x if k not in steps]
    if missing:
        raise SystemExit(f"the workflow in Galaxy has no input(s) {missing}")
    log(nm, "inputs left empty:", ", ".join(sorted(set(steps) - set(x))))
    s["invocation"] = gi.workflows.invoke_workflow(wf[0]["id"], inputs={steps[k]: v for k, v in x.items()},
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
        for x, after in DROP.items():
            if x not in s.get("dropped", []) and by.get(after) and all(j["state"] == "ok" for j in by[after]):
                drop(R, s, x, by[x])
        free = free_gb(a.galaxy_files)
        low = min(low, free)
        if free < a.stop_gb:
            gi.invocations.cancel_invocation(s["invocation"])
            for _l, j in sj:
                if j["state"] in ("new", "queued", "running"):
                    gi.jobs.cancel_job(j["id"])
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
    ap.add_argument("--lab-work", required=True, help="working directory of run_dragen.py for this run (its panels)")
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
    ap.add_argument("--index-gb", type=float, default=6, help="BWA index built in the mapping job")
    ap.add_argument("--reserve-gb", type=float, default=5)
    ap.add_argument("--stop-gb", type=float, default=3)
    ap.add_argument("--wait", action="store_true", help="wait until a sample fits on the disk instead of skipping it")
    ap.add_argument("--drop-bam", action="store_true",
                    help="delete a sample's final BAM once its report is done (a rerun makes it again)")
    ap.add_argument("--dry-run", action="store_true", help="show which samples fit on the disk, start nothing")
    a = ap.parse_args(argv)
    a.bin, a.ref = None, {}
    if a.panel_dir:
        a.panel_dir = os.path.abspath(os.path.expanduser(a.panel_dir))
        if not os.path.exists(os.path.join(a.panel_dir, "DONE")):
            ap.error(f"{a.panel_dir} is not a finished panel directory (no DONE)")
    R = Run(a)
    lab = json.load(open(os.path.join(os.path.expanduser(a.lab_work), "state.json")))
    if "shared" not in R.st:
        R.st["shared"] = {"history": lab["shared"]["history"]}
    fq = {k: v for k, v in fastqs(a.fastq_dir).items() if k in lab["samples"]}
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
    for sid in todo:
        nm = lab["samples"][sid]["name"]
        s = R.st["samples"].get(sid, {})
        if s.get("report_job"):
            log(nm, "done before")
            continue
        need, free = a.factor * size[sid] + a.index_gb + a.reserve_gb, free_gb(a.galaxy_files)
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
        s = start(R, lab, sid, fq[sid], pheno)
        ok = follow(R, s)
        collect(R, s)
        if ok and a.drop_bam and s.get("report_job"):
            drop(R, s, "mark_duplicates", [j for x, j in step_jobs(R.gi, s["invocation"]) if x == "mark_duplicates"])
        if not ok:
            raise SystemExit(f"{nm}: stopped, see {R.work}/{nm}.steps.tsv")
    if waiting:
        log("not run for lack of disk space:", ", ".join(waiting))


if __name__ == "__main__":
    main()
