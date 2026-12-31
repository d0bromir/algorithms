#!/usr/bin/env python3
"""Run the exomes of a DRAGEN sequencing run through the wes-tertiary tools and the VCF workflow in Galaxy.

    run_dragen.py --run-dir /data/seqruns/<run>/Analysis/1/Data --name <run> --kit-bed targets.bed \\
        --kit-name "Twist Exome 2.5" --reference-history "WES reference data release-2026-12-26" \\
        --reference-history "WES reference data release-2026-11" --reference-history "WES validation HG001 ..." \\
        --hs38dh /data/galaxy/wes-ref/hs38DH/GRCh38_full_analysis_set_plus_decoy_hla.fa \\
        --exclude 10 --prefix L --work ~/runs/<run> [prepare] [reads] [panels] [analyse] [collect]

Runs on the Galaxy server as a Galaxy admin (the API key is read from ~/.galaxy_admin_key or $GALAXY_API_KEY), with
bioblend (install.sh venv), samtools and bcftools on the PATH (or --bin), and ExpansionHunter (or --expansionhunter). Every step can be re-run: what is done is
recorded in WORK/state.json and skipped. Without steps, all are run in order. README section 3 describes the run.

prepare  The samples (DIR/<id>/enrich_seq/<id>.bam and <id>.hard-filtered.vcf.gz); each VCF restricted to the
         primary chromosomes, renamed to Ensembl names (1, MT) and its sample to PREFIX<id>; the kit BED in Ensembl
         names, and chr-named copies of it and of the coding exons for mosdepth. A Galaxy history per sample and one
         for the run's shared files; the BAMs linked into a data library, not copied (README section 3).
reads    The read-based tools that need no laboratory reference, on the DRAGEN BAMs as they are: mosdepth over the
         targets and the coding exons, wes_mito, wes_yhaplo, wes_hla then wes_kir, wes_identity, wes_manta and
         wes_bloodgroup and wes_ancestry (with the hs38DH reference the BAMs were aligned to) and a first wes_mei pass.
panels   The laboratory references: kit references of wes_cyp2d6, wes_smn, wes_hba, wes_paralog, wes_pms2, wes_strc,
         wes_ncf1, wes_sv, wes_mei and wes_repeats (the kit's noise at each repeat, from one ExpansionHunter run per
         exome), the CNV panel (per-target depths), the mosaic panel of normals (wes_mosaic --all scans, sites in >= 2
         exomes, plus the GIAB panel) and the recurrent-artefact list. With --panel-dir they are
         read from there (built from earlier runs with --save-panel); otherwise each sample gets panels built from
         the run's other exomes, leaving out --exclude samples (leave-one-out, as validated in README section 7).
analyse  The tools that need those references (the seven kit tools, wes_sv, wes_cnv, wes_mosaic, wes_mei,
         wes_repeats) and wes_traits (which reads the wes_cnv and wes_mosaic results), then the
         VCF workflow with every result, the reference data found by name in the --reference-history histories
         (newest history first), and --phenotypes (sample, HPO terms, panels) if given.
collect  Waits for the workflows and downloads each report (HTML), findings (TSV) and plain-language summary (text)
         into WORK/results.
"""
import argparse
import concurrent.futures
import csv
import glob
import gzip
import hashlib
import json
import os
import shutil
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
TOOLS = os.path.join(HERE, "tools")
PRIMARY = [str(c) for c in range(1, 23)] + ["X", "Y"]
MOSDEPTH = "toolshed.g2.bx.psu.edu/repos/iuc/mosdepth/mosdepth/0.3.14+galaxy0"
WORKFLOW = "WES tertiary analysis from VCF (v2)"
FROM_FASTQ = False  # set by --from-fastq
KIT_TOOLS = ("cyp2d6", "smn", "hba", "paralog", "pms2", "strc", "ncf1")
# reference datasets by their names in the reference histories: the file names install.sh 'upload' gives them, then
# older names; a name ending in '*' matches any name with that prefix (hla.dat and kir.dat may carry their release)
REF = {
    "fasta": ["GRCh38.ensembl115.primary_assembly.fa", "GRCh38.ensembl.primary_assembly.fa"],
    "fasta_masked": ["GRCh38.ensembl115.primary_assembly.masked.fa"],  # run_fastq.py: the reads are aligned to it
    "cds": ["canonical_cds.GRCh38.115.bed"], "clinvar": ["clinvar.GRCh38.vcf.gz"],
    "gnomad": ["gnomad.v4.1.joint.targets.GRCh38.bcf", "gnomad.v4.1.joint.exome_union.GRCh38.bcf"],
    "gnomad_mt": ["gnomad.v3.1.chrM.vcf.gz"], "segdups": ["GRCh38_segdups.bed"], "giab_pon": ["mosaic_pon.vcf"],
    "hla_dat": ["hla.dat", "hla.dat*"], "kir_dat": ["kir.dat", "kir.dat*"],
    "snpeff": ["SnpEff5.4 GRCh38.115 database"], "gencc": ["gencc-submissions.tsv"],
    "constraint": ["gnomad.v4.1.constraint_metrics.tsv"], "hpo_genes": ["phenotype_to_genes.txt"],
    "missense": ["insilico_scores.hg38.bcf", "missense_scores.hg38.bcf", "alphamissense.hg38.bcf"],
    "hpoa": ["phenotype.hpoa"], "clingen": ["ClinGen_gene_curation_list_GRCh38.tsv"],
    "clinvar_protein": ["clinvar_protein.tsv.gz", "clinvar_protein.tsv"],
    "clingen_regions": ["ClinGen_region_curation_list_GRCh38.tsv"], "mane": ["MANE.GRCh38.v1.5.summary.txt.gz"],
    "gene_disease": ["gene_disease.tsv"], "vcep": ["vcep_rules.tsv"], "erepo": ["erepo_variants.tsv"],
    "collins": ["Collins_rCNV_2022.dosage_sensitivity_scores.tsv.gz"], "mave": ["mave_evidence.tsv.gz"],
    "gnomad_cnv": ["gnomad.v4.1.cnv.all.vcf.gz"], "uniprot": ["uniprot_features.tsv.gz"],
    "gnomad_coverage": ["gnomad_exome_coverage.tsv"], "pext": ["gnomad_pext.tsv"], "utr_models": ["utr_models.tsv.gz"],
    "clinvar_splice": ["clinvar_splice.tsv.gz"], "clinvar_truncation": ["clinvar_truncation.tsv.gz"],
    "clinvar_sites": ["clinvar_sites.tsv.gz"], "manifest": ["MANIFEST.tsv"],
    "am_residues": ["am_residues.tsv.gz"], "panelapp": ["panelapp_panels.tsv"],
    "pubtator_variants": ["pubtator_variants.tsv.gz"], "pubtator_genes": ["pubtator_genes.tsv.gz"],
    "expression": ["gene_organ_expression.tsv.gz"], "hpo_organs": ["hpo_organs.tsv"],
    "carrier_genes": ["carrier_genes.tsv"],
}
WF_REF = {  # workflow input label -> REF role
    "Reference genome (FASTA)": "fasta", "SnpEff database": "snpeff", "ClinVar (VCF)": "clinvar",
    "Population allele frequencies (VCF)": "gnomad", "Gene-disease validity (GenCC TSV)": "gencc",
    "Gene constraint (gnomAD TSV)": "constraint", "HPO gene annotations (phenotype_to_genes.txt)": "hpo_genes",
    "Missense predictions (AlphaMissense BCF)": "missense", "HPO disease annotations (phenotype.hpoa)": "hpoa",
    "Dosage sensitivity (ClinGen TSV)": "clingen", "ClinVar missense by residue (TSV)": "clinvar_protein",
    "ClinGen dosage regions (TSV)": "clingen_regions", "MANE transcripts (summary)": "mane",
    "Curated gene-disease table": "gene_disease", "ClinGen expert-panel rules (VCEP)": "vcep",
    "ClinGen expert-panel classifications (ERepo)": "erepo", "Predicted dosage sensitivity (Collins TSV)": "collins",
    "Functional assays (MaveDB TSV)": "mave", "Population CNVs (gnomAD exome CNV VCF)": "gnomad_cnv",
    "Protein features (UniProt TSV)": "uniprot", "gnomAD exome coverage (runs)": "gnomad_coverage",
    "Exon expression, pext (runs)": "pext", "MANE transcript exons (TSV)": "utr_models",
    "ClinVar splice-site variants (TSV)": "clinvar_splice",
    "ClinVar truncations near the protein end (TSV)": "clinvar_truncation", "ClinVar known disease variants, positions (TSV)": "clinvar_sites",
    "Knowledge release (MANIFEST.tsv)": "manifest",
    "Residue tolerance (AlphaMissense TSV)": "am_residues",
    "Gene panels (PanelApp snapshot)": "panelapp",
    "Literature: variants (PubTator3 TSV)": "pubtator_variants", "Literature: genes (PubTator3 TSV)": "pubtator_genes",
    "Tissue expression (GTEx organs TSV)": "expression", "HPO terms to organs (TSV)": "hpo_organs",
    "Carrier gene table": "carrier_genes",
}
WF_PARAMS = {
    "Target padding (bp)": 50,
    # DRAGEN's QUAL is not on FreeBayes' scale: depth only (README section 3)
    "Quality filter (bcftools expression)": '(FILTER="PASS" || FILTER=".") && FMT/DP>=10',
    "Prioritization filter (SnpSift expression)":
        "(CLNSIG =~ 'athogenic') | (((ANN[*].IMPACT = 'HIGH') | (ANN[*].IMPACT = 'MODERATE')) & ((! exists gnomAD_AF) "
        "| (gnomAD_AF < 0.01)) & ((! exists gnomAD_FAF95) | (gnomAD_FAF95 < 0.01)))",
    "Affected parents": "unknown",
}


OPTIONAL_REF = {"manifest"}  # not in the histories of releases before 0.72: the report runs without it

AFFECTED = ("unknown", "none", "mother", "father", "both")


def read_families(path, known):
    """{child: {"mother": name or None, "father": ..., "affected": ...}} of a --families file; names must be known"""
    out = {}
    for n, line in enumerate(open(path), 1):
        t = [x.strip() for x in line.rstrip("\n").split("\t")]
        if not t[0] or t[0].startswith("#"):
            continue
        if len(t) < 3:
            raise SystemExit(f"{path} line {n}: child, mother and father expected, separated by tabs")
        child, mother, father = t[0], *(None if x in ("", "-") else x for x in t[1:3])
        affected = (t[3] if len(t) > 3 and t[3] else "unknown").lower()
        if affected not in AFFECTED:
            raise SystemExit(f"{path} line {n}: affected parents must be one of {', '.join(AFFECTED)}")
        members = [x for x in (child, mother, father) if x]
        if len(members) < 2 or len(set(members)) < len(members):
            raise SystemExit(f"{path} line {n}: a child and one or two other samples as parents expected")
        missing = [x for x in members if x not in known]
        if missing:
            raise SystemExit(f"{path} line {n}: no reads of {', '.join(missing)}")
        if child in out:
            raise SystemExit(f"{path} line {n}: {child} is listed twice")
        out[child] = {"mother": mother, "father": father, "affected": affected}
    return out


def parents(families, name):
    f = families.get(name, {})
    return [f[k] for k in ("mother", "father") if f.get(k)]


def relatives(families, name):
    """everyone connected to name through the families, without name"""
    seen, todo = {name}, [name]
    while todo:
        x = todo.pop()
        for c in families:
            fam = {c, *parents(families, c)}
            if x in fam:
                todo += fam - seen
                seen |= fam
    return seen - {name}


def log(*a):
    print(time.strftime("%H:%M:%S"), *a, flush=True)


class Run:
    def __init__(self, a):
        from bioblend.galaxy import GalaxyInstance
        key = os.environ.get("GALAXY_API_KEY") or "".join(open(os.path.expanduser("~/.galaxy_admin_key")).read().split())
        self.gi = GalaxyInstance(a.galaxy, key=key)
        self.gi.max_get_attempts, self.gi.get_retry_delay = 10, 30  # a busy Galaxy answers some polls with 500
        self.a = a
        self.work = os.path.abspath(os.path.expanduser(a.work))
        os.makedirs(self.work, exist_ok=True)
        self.state_path = os.path.join(self.work, "state.json")
        self.st = json.load(open(self.state_path)) if os.path.exists(self.state_path) else {"samples": {}}
        self.env = dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1")
        if a.bin:  # only samtools and bcftools from there: a conda env's own bash and coreutils break the scripts
            b = os.path.join(self.work, "bin")
            os.makedirs(b, exist_ok=True)
            for p in ("samtools", "bcftools"):
                if not os.path.lexists(os.path.join(b, p)):
                    os.symlink(os.path.join(os.path.abspath(a.bin), p), os.path.join(b, p))
            self.env["PATH"] = b + os.pathsep + self.env["PATH"]
        self._refs = None

    # -- bookkeeping ------------------------------------------------------------------------------------------
    def save(self):
        json.dump(self.st, open(self.state_path + ".tmp", "w"), indent=1)
        os.replace(self.state_path + ".tmp", self.state_path)

    def sh(self, cmd):
        subprocess.run(["bash", "-o", "pipefail", "-c", cmd], check=True, env=self.env)

    def py(self, *args, quiet=False):
        subprocess.run([sys.executable] + list(args), check=True, env=self.env,
                       stdout=subprocess.DEVNULL if quiet else None)

    def wait_ds(self, d):
        while True:
            s = self.gi.datasets.show_dataset(d)["state"]
            if s in ("ok", "error", "failed_metadata", "discarded", "deferred"):
                return s
            time.sleep(5)

    def wait_job(self, j):
        while True:
            s = self.gi.jobs.show_job(j)["state"]
            if s in ("ok", "error", "deleted", "failed"):
                return s
            time.sleep(15)

    def outputs(self, j):
        return {k: v["id"] for k, v in self.gi.jobs.show_job(j)["outputs"].items()}

    def upload(self, path, history, name, ftype):
        d = self.gi.tools.upload_file(path, history, file_name=name, file_type=ftype)["outputs"][0]["id"]
        if self.wait_ds(d) != "ok":
            raise SystemExit(f"upload of {path} failed")
        return d

    def shared_upload(self, path, name):
        """upload a file once per content into the run's shared history (Galaxy jobs read datasets of any history)"""
        h = hashlib.md5(open(path, "rb").read()).hexdigest()
        done = self.st["shared"].setdefault("uploads", {})
        if h not in done:
            done[h] = self.upload(path, self.st["shared"]["history"], name, "bed")
            self.save()
        return done[h]

    def file_of(self, d):
        return self.gi.datasets.show_dataset(d)["file_name"]

    def download(self, d, path):
        self.gi.datasets.download_dataset(d, file_path=path, use_default_filename=False)
        return path

    def tool(self, s, key, tool_id, inputs, after=None):
        """run a tool once per sample (recorded under key); inputs: name -> dataset id, list of ids, or value"""
        jobs = s.setdefault("jobs", {})
        if key in jobs:
            return jobs[key]
        x = {}
        for k, v in inputs.items():
            if v is None:
                continue
            if isinstance(v, D):
                x[k] = {"values": [{"src": "hda", "id": v.id}]}
            elif isinstance(v, list) and v and isinstance(v[0], D):
                x[k] = {"values": [{"src": "hda", "id": d.id} for d in v]}
            else:
                x[k] = v
        r = self.gi.make_post_request(self.gi.url + "/tools", payload={"history_id": s["history"], "tool_id": tool_id,
                                                                      "inputs": x})
        jobs[key] = r["jobs"][0]["id"]
        self.save()
        return jobs[key]

    # -- reference data ---------------------------------------------------------------------------------------
    def ref(self, role):
        """dataset id of a reference role: its first name (REF, or --ref) found in any history, the histories searched
        in the order given; a name that occurs twice in a history resolves to the newest copy. Every resolution is logged in references.tsv."""
        if self._refs is None:
            self._refs, self._resolved = [], {}
            for hname in self.a.reference_history:
                hs = [h for h in self.gi.histories.get_histories(name=hname) if not h.get("deleted")]
                if not hs:
                    hs = [h for h in self.gi.histories.get_histories() if h["id"] == hname]
                if not hs:
                    raise SystemExit(f"no history named {hname!r}")
                names = {}
                for d in self.gi.histories.show_history(hs[0]["id"], contents=True, deleted=False, visible=True):
                    if d.get("state") == "ok" and d["history_content_type"] == "dataset":
                        names[d["name"]] = d["id"]  # contents come oldest first: the newest copy wins
                self._refs.append((hs[0]["name"], names))
        if role in self._resolved:
            return self._resolved[role]
        names = self.a.ref.get(role, REF[role])
        for n in names:  # names in order of preference (the newer, fuller file first), then the histories in order
            for hname, r in self._refs:
                hit = sorted(x for x in r if x.startswith(n[:-1])) if n.endswith("*") else [n] * (n in r)
                if hit:
                    self._resolved[role] = r[hit[-1]]
                    with open(os.path.join(self.work, "references.tsv"), "a") as f:
                        f.write(f"{role}\t{hit[-1]}\t{hname}\t{r[hit[-1]]}\n")
                    return r[hit[-1]]
        raise SystemExit(f"reference dataset {role} ({' or '.join(names)}) not found in {self.a.reference_history}")

    def has_ref(self, role):
        """False, with a line in the log, for an optional reference file that the histories do not have"""
        if role not in OPTIONAL_REF:
            return True
        try:
            return bool(self.ref(role))
        except SystemExit as e:
            log(str(e) + ": left out")
            return False

    def local(self, role):
        """a reference dataset as a local file with the name and index the command-line tools expect (Galaxy keeps
        datasets as .dat files, indexes apart): a link in WORK/ref, indexed there"""
        d = self.gi.datasets.show_dataset(self.ref(role))
        ext = {"fasta": ".fa", "bcf": ".bcf", "vcf_bgzip": ".vcf.gz", "bed": ".bed", "vcf": ".vcf"}.get(d["extension"], "")
        os.makedirs(os.path.join(self.work, "ref"), exist_ok=True)
        p = os.path.join(self.work, "ref", role + ext)
        if not os.path.lexists(p):
            os.symlink(d["file_name"], p)
        if ext == ".fa" and not os.path.exists(p + ".fai"):
            self.sh(f"samtools faidx '{p}'")
        if ext in (".bcf", ".vcf.gz") and not (os.path.exists(p + ".csi") or os.path.exists(p + ".tbi")):
            self.sh(f"bcftools index '{p}'")
        return p

    # -- samples ----------------------------------------------------------------------------------------------
    def samples(self):
        return sorted(self.st["samples"], key=lambda x: (len(x), x))

    def members(self, sid):
        """exomes whose data may enter the panels of sample sid"""
        ex = set(self.a.exclude)
        kin = relatives(self.families(), self.st["samples"][sid]["name"]) if self.a.families else ()
        return [x for x in self.samples() if x != sid and x not in ex and self.st["samples"][x]["name"] not in kin]

    def families(self):
        """the --families file: relatives share rare variants and CNVs, so they stay out of each other's panels"""
        if not hasattr(self, "_families"):
            self._families = read_families(self.a.families, {s["name"] for s in self.st["samples"].values()})
        return self._families

    def selected(self):
        """the samples to analyse (--samples)"""
        return [x for x in self.samples() if not self.a.samples or x in self.a.samples]

    def needed(self):
        """the samples whose read-tool outputs are needed: those analysed and, for leave-one-out panels, the others"""
        sel = set(self.selected())
        if not self.a.panel_dir:
            sel |= {x for x in self.samples() if x not in self.a.exclude}
        return [x for x in self.samples() if x in sel]


class D(str):
    """a Galaxy dataset id (to tell datasets from parameter values)"""
    @property
    def id(self):
        return str(self)


def rename_bed(src, dst, chr_names, keep_mt=True):
    """BED -> primary chromosomes in Ensembl names (chr_names False) or chr names (True)"""
    op = gzip.open if open(src, "rb").read(2) == b"\x1f\x8b" else open
    n = 0
    with op(src, "rt") as f, open(dst, "w") as o:
        for ln in f:
            if ln.startswith(("#", "track", "browser")) or not ln.strip():
                continue
            c, rest = ln.split("\t", 1)
            e = "MT" if c in ("chrM", "MT") else c[3:] if c.startswith("chr") else c
            if e not in PRIMARY and not (keep_mt and e == "MT"):
                continue
            o.write(((("chrM" if e == "MT" else "chr" + e) if chr_names else e) + "\t" + rest))
            n += 1
    return n


def ensembl_text(src, dst):
    """a mosdepth BED (chr names) -> Ensembl names"""
    op = gzip.open if open(src, "rb").read(2) == b"\x1f\x8b" else open
    with op(src, "rt") as f, open(dst, "w") as o:
        for ln in f:
            if ln[0] == "#":
                o.write(ln)
                continue
            c, rest = ln.split("\t", 1)
            o.write(("MT" if c == "chrM" else c[3:] if c.startswith("chr") else c) + "\t" + rest)


# -- steps --------------------------------------------------------------------------------------------------------
def shared_inputs(R):
    """the kit BED in Ensembl names, chr-named copies of it and of the coding exons (mosdepth), and the run's
    shared history with them"""
    a, gi, st, W = R.a, R.gi, R.st, R.work
    # BEDs
    beds = {"kit": os.path.join(W, "kit.ensembl.bed"), "kit_chr": os.path.join(W, "kit.chr.bed"),
            "cds_chr": os.path.join(W, "cds.chr.bed")}
    if not os.path.exists(beds["cds_chr"]):
        n = rename_bed(a.kit_bed, beds["kit"], False, keep_mt=False)
        rename_bed(a.kit_bed, beds["kit_chr"], True, keep_mt=False)
        rename_bed(R.local("cds"), beds["cds_chr"], True)
        log("kit BED:", n, "targets on the primary chromosomes")
    # Galaxy: the run's shared history
    sh = st.setdefault("shared", {})
    if "history" not in sh:
        sh["history"] = gi.histories.create_history(f"{a.name}: shared inputs ({a.kit_name})")["id"]
        R.save()
    for k, nm in (("kit", f"{a.kit_name} targets (Ensembl names)"), ("kit_chr", f"{a.kit_name} targets (chr names, mosdepth)"),
                  ("cds_chr", "canonical coding exons (chr names, mosdepth)")):
        if k not in sh:
            sh[k] = R.upload(beds[k], sh["history"], nm, "bed")
            R.save()


def prepare(R):
    a, gi, st, W = R.a, R.gi, R.st, R.work
    found = sorted(glob.glob(os.path.join(a.run_dir, "*", "enrich_seq", "*.bam")))
    for bam in found:
        sid = os.path.basename(bam)[:-4]
        vcf = os.path.join(os.path.dirname(bam), sid + ".hard-filtered.vcf.gz")
        if os.path.exists(vcf):
            st["samples"].setdefault(sid, {"bam": bam, "vcf_dragen": vcf, "name": a.prefix + sid})
    if not st["samples"]:
        raise SystemExit(f"no DRAGEN samples (<id>/enrich_seq/<id>.bam and .hard-filtered.vcf.gz) in {a.run_dir}")
    log("samples:", " ".join(R.samples()), "excluded from panels:", " ".join(a.exclude) or "none")
    os.makedirs(os.path.join(W, "vcf"), exist_ok=True)
    # VCFs in Ensembl names, primary chromosomes, sample renamed
    names = os.path.join(W, "chr2ensembl.txt")
    with open(names, "w") as f:
        f.writelines(f"chr{c}\t{c}\n" for c in PRIMARY)
        f.write("chrM\tMT\n")
    regions = ",".join(PRIMARY + ["MT"])
    for sid in R.samples():
        s = st["samples"][sid]
        out = os.path.join(W, "vcf", s["name"] + ".vcf.gz")
        if os.path.exists(out + ".tbi"):
            continue
        hdr = os.path.join(W, "vcf", s["name"] + ".hdr")
        R.sh(f"bcftools annotate --no-version --rename-chrs {names} -Ou '{s['vcf_dragen']}' "
             f"| bcftools view --no-version -t {regions} -Ov | grep '^#' > '{hdr}.full' || true")
        with open(hdr + ".full") as f, open(hdr, "w") as o:
            for ln in f:
                if ln.startswith("##contig=<ID="):
                    cid = ln[len("##contig=<ID="):].split(",")[0].split(">")[0]
                    if cid not in PRIMARY + ["MT"]:
                        continue
                if ln.startswith("#CHROM"):
                    t = ln.rstrip("\n").split("\t")
                    ln = "\t".join(t[:9] + [s["name"]]) + "\n"
                o.write(ln)
        R.sh(f"bcftools annotate --no-version --rename-chrs {names} -Ou '{s['vcf_dragen']}' "
             f"| bcftools view --no-version -t {regions} -Ov | grep -v '^#' | cat '{hdr}' - "
             f"| bcftools view --no-version -Oz -o '{out}' && bcftools index -t '{out}'")
        os.remove(hdr + ".full")
        os.remove(hdr)
        log(s["name"], "VCF:", out)
    shared_inputs(R)
    sh = st["shared"]
    # Galaxy: the BAM library and the reference for Manta
    libs = [x for x in gi.libraries.get_libraries(name=f"{a.name} (wes-tertiary)") if not x.get("deleted")]
    lib = libs[0]["id"] if libs else gi.libraries.create_library(f"{a.name} (wes-tertiary)",
                                                                  "DRAGEN BAMs linked in place, not copied")["id"]
    if "hs38dh_ldda" not in sh:
        sh["hs38dh_ldda"] = gi.libraries.upload_from_galaxy_filesystem(
            lib, a.hs38dh, file_type="fasta", dbkey="hg38", link_data_only="link_to_files")[0]["id"]
        R.save()
    for sid in R.samples():
        s = st["samples"][sid]
        if "history" not in s:
            s["history"] = gi.histories.create_history(f"{a.name} {s['name']} ({a.kit_name})")["id"]
            R.save()
        if "vcf" not in s:
            s["vcf"] = R.upload(os.path.join(W, "vcf", s["name"] + ".vcf.gz"), s["history"],
                                f"{s['name']} DRAGEN hard-filtered VCF (Ensembl names)", "vcf_bgzip")
            R.save()
        if "bam_ldda" not in s:
            s["bam_ldda"] = gi.libraries.upload_from_galaxy_filesystem(
                lib, s["bam"], file_type="bam", dbkey="hg38", link_data_only="link_to_files")[0]["id"]
            R.save()
    for sid in R.samples():
        s = st["samples"][sid]
        for k, ld, nm in (("dragen_bam", s["bam_ldda"], f"{s['name']} DRAGEN BAM (chr names)"),
                          ("hs38dh", sh["hs38dh_ldda"], "hs38DH reference (the DRAGEN BAMs' contigs; Manta)")):
            if k not in s:
                while gi.libraries.show_dataset(lib, ld)["state"] not in ("ok", "error", "failed_metadata"):
                    time.sleep(10)
                s[k] = gi.histories.upload_dataset_from_library(s["history"], ld)["id"]
                gi.histories.update_dataset(s["history"], s[k], name=nm)
                R.save()
    log("prepared", len(R.samples()), "samples")


# the FASTQ workflow's steps whose outputs stand for the DRAGEN-based read tools of 'reads' (--from-fastq)
FASTQ_STEPS = {"target_coverage": "mosdepth_targets", "coding_coverage": "mosdepth_exons", "mito_calling": "wes_mito",
               "y_haplogroup": "wes_yhaplo", "hla_typing": "wes_hla", "kir_typing": "wes_kir",
               "sample_identity": "wes_identity", "sv_manta": "wes_manta", "blood_groups": "wes_bloodgroup",
               "genetic_ancestry": "wes_ancestry", "mei_calls": "wes_mei_pass1"}


def adopt(R):
    """--from-fastq, in place of prepare and reads: the samples of run_fastq.py runs whose workflow ended with every
    step ok, with their BAM (duplicates marked), FreeBayes calls and read-tool outputs, all from Galaxy as they are.
    The reads are aligned to the masked reference, which is therefore the reference of every later step."""
    from run_fastq import step_jobs
    a, gi, st, W = R.a, R.gi, R.st, R.work
    linked = None
    for wd in a.from_fastq:
        fs = json.load(open(os.path.join(os.path.expanduser(wd), "state.json")))
        linked = fs.get("shared", {}).get("fasta") or linked  # run_fastq.py --fasta: linked into its shared history
        for sid, f in fs["samples"].items():
            if "invocation" not in f or f.get("failed_steps") != [] or not f.get("report_job"):
                log(f["name"], "in", wd, "is not complete: not used")
                continue
            s = st["samples"].setdefault(sid, {"name": f["name"]})
            if s.get("fastq_invocation", f["invocation"]) != f["invocation"]:
                if "invocation" in s:  # analysed with the outputs of another run: keep them
                    log(f["name"], "keeps the FASTQ run", s["fastq_invocation"], "(analysed with it)")
                    continue
                for k in ("fastq_invocation", "dragen_bam", "vcf", "bam"):
                    s.pop(k, None)
                s["jobs"] = {}
            s["fastq_invocation"] = f["invocation"]  # a later --from-fastq directory wins
    if not st["samples"]:
        raise SystemExit(f"no complete FASTQ runs in {a.from_fastq}")
    log("samples:", " ".join(st["samples"][x]["name"] for x in R.samples()),
        "excluded from panels:", " ".join(a.exclude) or "none")
    if linked and "fasta" not in R.a.ref_given:
        R.ref("cds")  # reads the reference histories first, so that the next line is kept
        R._resolved["fasta"] = linked
    shared_inputs(R)
    fa = R.ref("fasta")
    os.makedirs(os.path.join(W, "vcf"), exist_ok=True)
    for sid in R.samples():
        s, nm = st["samples"][sid], st["samples"][sid]["name"]
        if "history" not in s:
            s["history"] = gi.histories.create_history(f"{a.name} {nm} from FASTQ, laboratory references from FASTQ "
                                                       f"runs ({a.kit_name})")["id"]
        jobs = s.setdefault("jobs", {})
        for label, j in step_jobs(gi, s["fastq_invocation"]):
            if label == "mark_duplicates":
                s["dragen_bam"] = R.outputs(j["id"])["outFile"]  # the name of the BAM role in this script
            elif label == "variant_calling":
                s["vcf"] = R.outputs(j["id"])["output_vcf"]
            elif label in FASTQ_STEPS:
                jobs.setdefault(FASTQ_STEPS[label], j["id"])
        miss = [k for k in ("dragen_bam", "vcf") if k not in s] + sorted(set(FASTQ_STEPS.values()) - set(jobs))
        if miss:
            raise SystemExit(f"{nm}: the FASTQ run {s['fastq_invocation']} lacks {miss}")
        s["hs38dh"] = fa  # the reference the BAM is aligned to (Manta, blood groups, ancestry, traits)
        d = os.path.join(W, "local", nm)
        os.makedirs(d, exist_ok=True)
        bam = os.path.join(d, nm + ".bam")
        if not os.path.exists(bam + ".bai"):
            info = gi.datasets.show_dataset(s["dragen_bam"])
            if info.get("deleted") or info.get("purged"):
                raise SystemExit(f"{nm}: the BAM of the FASTQ run was deleted; run the sample again (run_fastq.py)")
            if os.path.lexists(bam):
                os.remove(bam)
            os.symlink(info["file_name"], bam)
            R.sh(f"samtools index -@ 8 '{bam}'")
        s["bam"] = bam
        vcf = os.path.join(W, "vcf", nm + ".vcf.gz")
        if not os.path.exists(vcf + ".tbi"):
            R.sh(f"bcftools view --no-version -Oz -o '{vcf}' '{R.file_of(s['vcf'])}' && bcftools index -t '{vcf}'")
        R.save()
        log(nm, "FASTQ run", s["fastq_invocation"], "adopted")


def skip_reads(R):
    log("the read tools ran in the FASTQ workflow (--from-fastq)")


def quality_filter():
    """the quality filter of the DRAGEN calls; FASTQ runs keep the workflows' default, made for FreeBayes' QUAL"""
    return None if FROM_FASTQ else WF_PARAMS["Quality filter (bcftools expression)"]


def reads(R):
    st = R.st
    sh = st["shared"]
    fa, cds = D(R.ref("fasta")), D(R.ref("cds"))
    for sid in R.needed():
        s = st["samples"][sid]
        b = D(s["dragen_bam"])
        for key, bed in (("mosdepth_targets", sh["kit_chr"]), ("mosdepth_exons", sh["cds_chr"])):
            R.tool(s, key, MOSDEPTH, {"input_alignment": b, "window|window_mode": "bed", "window|region_file": D(bed),
                                      "per_base_coverage": "false", "advanced|options": "yes", "advanced|mapq": "20",
                                      "advanced|exclude_flag": "1796", "advanced|thresholds": "1,10,20,30,50"})
        R.tool(s, "wes_mito", "wes_mito", {"bam": b, "reference": fa, "gnomad_mt": D(R.ref("gnomad_mt")),
                                            "clinvar": D(R.ref("clinvar")), "haplogroup": "true"})
        R.tool(s, "wes_yhaplo", "wes_yhaplo", {"bam": b, "reference": fa})
        R.tool(s, "wes_hla", "wes_hla", {"bam": b, "hla_dat": D(R.ref("hla_dat"))})
        R.tool(s, "wes_identity", "wes_identity", {"bam": b, "sample": s["name"]})
        R.tool(s, "wes_manta", "wes_manta", {"bam": b, "reference": D(s["hs38dh"])})
        R.tool(s, "wes_bloodgroup", "wes_bloodgroup", {"bam": b, "reference": D(s["hs38dh"])})
        R.tool(s, "wes_ancestry", "wes_ancestry", {"bam": b, "reference": D(s["hs38dh"])})
        R.tool(s, "wes_mei_pass1", "wes_mei", {"bam": b, "reference": fa, "targets": D(sh["kit"]), "exons": cds})
    for sid in R.needed():
        s = st["samples"][sid]
        if R.wait_job(s["jobs"]["wes_hla"]) == "ok":
            R.tool(s, "wes_kir", "wes_kir", {"bam": D(s["dragen_bam"]), "kir_dat": D(R.ref("kir_dat")),
                                             "hla": D(R.outputs(s["jobs"]["wes_hla"])["summary"])})
    bad = {}
    for sid in R.needed():
        s = st["samples"][sid]
        states = {k: R.wait_job(j) for k, j in s["jobs"].items()}
        bad.update({f"{s['name']} {k}": v for k, v in states.items() if v != "ok"})
        log(s["name"], "read tools:", "all ok" if all(v == "ok" for v in states.values()) else states)
    if bad:
        raise SystemExit(f"failed jobs: {bad}")


def local_inputs(R, sid):
    """files on the server of one sample's read-tool outputs, Ensembl-named where the panels need it"""
    s = R.st["samples"][sid]
    d = os.path.join(R.work, "local", s["name"])
    os.makedirs(d, exist_ok=True)
    o = {k: R.outputs(j) for k, j in s["jobs"].items()}
    files = {}
    p = os.path.join(d, "regions.bed")
    if not os.path.exists(p):
        R.download(o["mosdepth_targets"]["output_regions_bed"], p + ".chr")
        ensembl_text(p + ".chr", p)
        os.remove(p + ".chr")
    files["regions"] = p
    files["manta"] = R.file_of(o["wes_manta"]["diploid"])
    files["mei"] = R.file_of(o["wes_mei_pass1"]["calls"])
    files["vcf"] = os.path.join(R.work, "vcf", s["name"] + ".vcf.gz")
    files["bam"] = s["bam"]
    scan = os.path.join(d, "mosaic_scan.tsv")
    files["scan"] = scan
    files["eh"] = os.path.join(d, "expansionhunter.json")
    return files


def mosaic_scans(R, sids):
    """wes_mosaic --all (no panel) on each exome, 4 at a time; the scans make the mosaic panel of normals"""
    todo = []
    for sid in sids:
        f = local_inputs(R, sid)
        if not os.path.exists(f["scan"]):
            todo.append((sid, f))
    procs = []
    for sid, f in todo:
        while sum(p.poll() is None for p, _ in procs) >= 4:
            time.sleep(10)
        cmd = [sys.executable, os.path.join(TOOLS, "wes_mosaic", "wes_mosaic.py"), "--bam", f["bam"],
               "--reference", R.local("fasta"), "--regions", R.local("cds"),
               "--germline", f["vcf"], "--gnomad", R.local("gnomad"),
               "--segdups", R.local("segdups"), "--threads", "8", "--all",
               "--tsv", f["scan"] + ".part", "--json", f["scan"][:-4] + ".json"]
        log("mosaic scan", R.st["samples"][sid]["name"])
        procs.append((subprocess.Popen(cmd, env=R.env, stdout=subprocess.DEVNULL), f["scan"]))
    for p, x in procs:
        if p.wait() != 0:
            raise SystemExit(f"mosaic scan failed: {x}")
        os.replace(x + ".part", x)


def repeat_scans(R, sids):
    """ExpansionHunter once per exome (wes_repeats --eh-json): the repeat kit references are built from these"""
    for sid in sids:
        f = local_inputs(R, sid)
        if os.path.exists(f["eh"]):
            continue
        log("repeat scan", R.st["samples"][sid]["name"])
        d = os.path.dirname(f["eh"])
        subprocess.run([sys.executable, os.path.join(TOOLS, "wes_repeats", "wes_repeats.py"), "--bam", f["bam"],
                        "--reference", R.local("fasta"), "--threads", "4", "--expansionhunter", R.a.expansionhunter,
                        "--tsv", os.path.join(d, "repeats.tsv"),
                        "--json", os.path.join(d, "repeats.json"), "--eh-json", f["eh"] + ".part"],
                       check=True, env=R.env, stdout=subprocess.DEVNULL)
        os.replace(f["eh"] + ".part", f["eh"])


def repeats_job(R, f, members, out):
    return [sys.executable, os.path.join(TOOLS, "wes_repeats", "wes_repeats.py"), "--build-reference",
            os.path.join(out, "repeats.tsv"), "--reference", R.local("fasta")] + [f[m]["eh"] for m in members]


def artefact_job(R, f, members, out):
    return ["bash", os.path.join(HERE, "data", "build_artefact_list.sh"), R.local("fasta"), R.local("gnomad"),
            os.path.join(out, "artefacts.vcf.gz")] + [f[m]["vcf"] for m in members]


def has_noisy_sites(path):
    """does an artefact list carry the noisy-site records (build_artefact_list.sh from release 0.41)?"""
    with gzip.open(path, "rt") as fh:
        for line in fh:
            if not line.startswith("##"):
                return False
            if line.startswith("##ALT=<ID=NOISY"):
                return True
    return False


def quality_env(R):
    q = quality_filter()
    return dict(R.env, QUALITY=q) if q else R.env


def panel_outdated(d):
    """a panel of an earlier release that build_panel completes: no repeat kit reference (0.39), an artefact list
    without noisy sites (0.40)"""
    return (not os.path.exists(os.path.join(d, "repeats.tsv"))
            or not has_noisy_sites(os.path.join(d, "artefacts.vcf.gz")))


def build_panel(R, members, out):
    """every laboratory reference from the exomes in members -> directory out (the layout of --panel-dir)"""
    done = os.path.join(out, "DONE")
    if os.path.exists(done):
        if not os.path.exists(os.path.join(out, "repeats.tsv")):  # a panel of release 0.39: add the repeats
            subprocess.run(repeats_job(R, {m: local_inputs(R, m) for m in members}, members, out), check=True,
                           env=R.env, stdout=subprocess.DEVNULL)
        if not has_noisy_sites(os.path.join(out, "artefacts.vcf.gz")):  # before release 0.41: add the noisy sites
            subprocess.run(artefact_job(R, {m: local_inputs(R, m) for m in members}, members, out), check=True,
                           env=quality_env(R),
                           stdout=subprocess.DEVNULL)
        return out
    os.makedirs(out, exist_ok=True)
    f = {m: local_inputs(R, m) for m in members}
    fa = R.local("fasta")
    jobs = [repeats_job(R, f, members, out)]
    for t in KIT_TOOLS:
        jobs.append([sys.executable, os.path.join(TOOLS, f"wes_{t}", f"wes_{t}.py"), "--build-reference",
                     os.path.join(out, f"{t}.tsv"), "--reference", fa] + [f[m]["bam"] for m in members])
    jobs.append([sys.executable, os.path.join(TOOLS, "wes_sv", "wes_sv.py"), "--build-reference",
                 os.path.join(out, "sv.tsv")] + [f[m]["manta"] for m in members])
    jobs.append([sys.executable, os.path.join(TOOLS, "wes_mei", "wes_mei.py"), "--build-reference",
                 os.path.join(out, "mei.tsv")] + [f[m]["mei"] for m in members])
    jobs.append([sys.executable, os.path.join(HERE, "data", "build_mosaic_pon.py"), "--min-samples", "2",
                 "--add", R.local("giab_pon"), os.path.join(out, "mosaic_pon.vcf")]
                + [f[m]["scan"] for m in members])
    jobs.append(artefact_job(R, f, members, out))
    # the artefact list counts the calls the report sees: the run's quality filter, not the FreeBayes default
    env = quality_env(R)
    procs = [subprocess.Popen(j, env=env, stdout=subprocess.DEVNULL, stderr=subprocess.PIPE) for j in jobs]
    for j, p in zip(jobs, procs):
        err = p.communicate()[1]
        if p.returncode:
            raise SystemExit(f"{' '.join(j[:3])} failed: {err.decode()[-500:]}")
    os.makedirs(os.path.join(out, "cnv"), exist_ok=True)
    for m in members:
        dst = os.path.join(out, "cnv", R.st["samples"][m]["name"] + ".regions.bed")
        try:
            os.link(f[m]["regions"], dst)  # the same file in every panel: a hard link, not a copy
        except OSError:
            shutil.copy(f[m]["regions"], dst)
    json.dump({"exomes": [R.st["samples"][m]["name"] for m in members], "run": R.a.name, "date": time.strftime("%F")},
              open(os.path.join(out, "panel.json"), "w"), indent=1)
    open(done, "w").close()
    return out


def panels(R):
    a, st = R.a, R.st
    if a.panel_dir:
        log("panels from", a.panel_dir)
        for sid in R.selected():
            st["samples"][sid]["panel_dir"] = os.path.abspath(a.panel_dir)
        R.save()
        return
    everyone = [x for x in R.samples() if x not in a.exclude]
    for sid in R.selected() if a.families else ():
        s = st["samples"][sid]
        p = os.path.join(s.get("panel_dir", ""), "panel.json")
        kin = relatives(R.families(), s["name"]) & set(json.load(open(p))["exomes"]) if os.path.exists(p) else ()
        if kin:
            raise SystemExit(f"{s['name']}: its panels were built with {', '.join(sorted(kin))}, a relative: "
                             "use a new --work directory with --families")
    mosaic_scans(R, everyone)
    repeat_scans(R, everyone)
    for role in ("fasta", "gnomad", "giab_pon"):  # resolved and indexed once, before the builds run in parallel
        R.local(role)
    for m in everyone:
        local_inputs(R, m)
    own = os.path.join(R.work, "panels")
    todo = [sid for sid in R.selected() if "panel_dir" not in st["samples"][sid]
            or (st["samples"][sid]["panel_dir"].startswith(own)  # built by an earlier release: add what is missing
                and panel_outdated(st["samples"][sid]["panel_dir"]))]

    def one(sid):
        t0 = time.time()
        d = build_panel(R, R.members(sid), os.path.join(R.work, "panels", "without_" + st["samples"][sid]["name"]))
        log(st["samples"][sid]["name"], "leave-one-out panels:", len(R.members(sid)), "exomes,",
            round(time.time() - t0), "s")
        return sid, d

    # the builders are single-threaded and mostly wait on samtools: several samples' panels at once (--jobs)
    with concurrent.futures.ThreadPoolExecutor(max_workers=a.jobs) as ex:
        for sid, d in ex.map(one, todo):
            st["samples"][sid]["panel_dir"] = d
            R.save()
    if a.save_panel:
        build_panel(R, everyone, os.path.abspath(a.save_panel))
        log("panel of all", len(everyone), "exomes saved to", a.save_panel)


def analyse(R):
    gi, st, a = R.gi, R.st, R.a
    sh = st["shared"]
    fa, cds = D(R.ref("fasta")), D(R.ref("cds"))
    wfs = [w for w in gi.workflows.get_workflows(name=WORKFLOW)]
    if not wfs:
        raise SystemExit(f"workflow {WORKFLOW!r} not found")
    wid = wfs[0]["id"]
    label_step = {v["label"]: k for k, v in gi.workflows.show_workflow(wid)["inputs"].items()}
    pheno = {}
    if a.phenotypes:
        for r in csv.reader(open(a.phenotypes), delimiter="\t"):
            if r and not r[0].startswith("#"):
                pheno[r[0]] = (r[1] if len(r) > 1 else "", r[2] if len(r) > 2 else "")
    for sid in R.selected():
        s = st["samples"][sid]
        h, nm, pd = s["history"], s["name"], s["panel_dir"]
        tag = os.path.basename(pd.rstrip("/"))
        up = s.setdefault("panel_uploads", {})
        for k, fn, ft in [(t, f"{t}.tsv", "tabular") for t in KIT_TOOLS + ("sv", "mei", "repeats")] + [
                ("mosaic_pon", "mosaic_pon.vcf", "vcf"), ("artefacts", "artefacts.vcf.gz", "vcf_bgzip")]:
            if k == "repeats" and not os.path.exists(os.path.join(pd, fn)):
                log(nm, "no repeat kit reference in", pd, "(a panel of release 0.39): wes_repeats without one")
                continue
            sig = s.setdefault("panel_sigs", {})
            p = os.path.join(pd, fn)
            now = f"{os.path.getsize(p)}:{int(os.path.getmtime(p))}"
            if k not in up or sig.get(k) != now:  # new, or the panel file was rebuilt since (an upgrade path)
                up[k] = R.upload(p, h, f"{k} laboratory reference ({tag})", ft)
                sig[k] = now
                R.save()
        if "cnv_sample" not in up:
            # per-target depths are uploaded once, into the run's shared history, and used from there by every
            # sample's wes_cnv (120 copies of 13 MB for 12 exomes otherwise)
            up["cnv_sample"] = R.shared_upload(local_inputs(R, sid)["regions"], f"{nm} per-target depth (Ensembl names)")
            up["cnv_panel"] = [R.shared_upload(p, f"{os.path.basename(p)[:-len('.regions.bed')]} per-target depth "
                                                  f"(Ensembl names, {tag})")
                               for p in sorted(glob.glob(os.path.join(pd, "cnv", "*.regions.bed")))
                               if os.path.basename(p) != f"{nm}.regions.bed"]
            R.save()
        o = {k: R.outputs(j) for k, j in s["jobs"].items()}
        # mosdepth outputs the report reads, in Ensembl names
        for k, (job, out) in {"thr_targets": ("mosdepth_targets", "output_thresholds_bed"),
                              "thr_exons": ("mosdepth_exons", "output_thresholds_bed")}.items():
            if k not in up:
                p = os.path.join(R.work, "local", nm, k + ".bed")
                R.download(o[job][out], p + ".chr")
                ensembl_text(p + ".chr", p)
                os.remove(p + ".chr")
                up[k] = R.upload(p, h, f"{nm} {k.replace('_', ' ')} (mosdepth, Ensembl names)", "bed")
                R.save()
        b = D(s["dragen_bam"])
        for t in KIT_TOOLS:
            x = {"bam": b, "kit": D(up[t])}
            if t == "pms2":
                x["clinvar"] = D(R.ref("clinvar"))
            R.tool(s, f"wes_{t}", f"wes_{t}", x)
        R.tool(s, "wes_sv", "wes_sv", {"vcf": D(o["wes_manta"]["diploid"]), "targets": D(sh["kit"]), "exons": cds,
                                        "kit": D(up["sv"])})
        R.tool(s, "wes_cnv", "wes_cnv", {"sample": D(up["cnv_sample"]), "panel": [D(x) for x in up["cnv_panel"]],
                                          "reference": fa, "genes": cds})
        R.tool(s, "wes_mosaic", "wes_mosaic", {"bam": b, "reference": fa, "regions": cds, "germline": D(s["vcf"]),
                                                "gnomad": D(R.ref("gnomad")), "segdups": D(R.ref("segdups")),
                                                "pon": D(up["mosaic_pon"]), "clinvar": D(R.ref("clinvar")),
                                                "missense": D(R.ref("missense"))})
        mos, cnv = (R.outputs(s["jobs"][t]) for t in ("wes_mosaic", "wes_cnv"))
        R.tool(s, "wes_traits", "wes_traits", {"bam": b, "reference": D(s["hs38dh"]), "cnv": D(cnv["summary"]),
                                                "mosaic": D(mos["calls"])})
        R.tool(s, "wes_mei", "wes_mei", {"bam": b, "reference": fa, "targets": D(sh["kit"]), "exons": cds,
                                          "kit": D(up["mei"])})
        R.tool(s, "wes_repeats", "wes_repeats", dict({"bam": b, "reference": fa},
                                                     **({"kit_reference": D(up["repeats"])} if "repeats" in up else {})))
    for sid in R.selected():
        s = st["samples"][sid]
        if "invocation" in s:
            continue
        states = {k: R.wait_job(j) for k, j in s["jobs"].items()}
        if any(v != "ok" for v in states.values()):
            raise SystemExit(f"{s['name']}: failed jobs {states}")
        o = {k: R.outputs(j) for k, j in s["jobs"].items()}
        up = s["panel_uploads"]
        lab = {
            "Variant calls (VCF)": D(s["vcf"]), "Exome target regions (BED)": D(sh["kit"]), "Aligned reads (BAM)": D(s["dragen_bam"]),
            "Recurrent artefacts (VCF)": D(up["artefacts"]),
            "Per-target coverage (mosdepth thresholds)": D(up["thr_targets"]),
            "Coverage summary (mosdepth)": D(o["mosdepth_targets"]["output_summary"]),
            "Coding-exon coverage (mosdepth thresholds)": D(up["thr_exons"]),
            "Copy-number calls (wes_cnv TSV)": D(o["wes_cnv"]["calls"]), "Copy-number summary (wes_cnv JSON)": D(o["wes_cnv"]["summary"]),
            "Mitochondrial calls (wes_mito TSV)": D(o["wes_mito"]["calls"]),
            "Mitochondrial summary (wes_mito JSON)": D(o["wes_mito"]["summary"]),
            "HLA types (wes_hla summary)": D(o["wes_hla"]["summary"]),
            "HLA outside calls (PharmCAT TSV)": D(o["wes_hla"]["outside_calls"]),
            "Y haplogroup (wes_yhaplo summary)": D(o["wes_yhaplo"]["summary"]),
            "KIR genes (wes_kir summary)": D(o["wes_kir"]["summary"]),
            "Blood groups (wes_bloodgroup summary)": D(o["wes_bloodgroup"]["summary"]),
            "Genetic ancestry (wes_ancestry summary)": D(o["wes_ancestry"]["summary"]),
            "Biological traits (wes_traits summary)": D(o["wes_traits"]["summary"]),
            "CYP2D6 copy number (wes_cyp2d6 JSON)": D(o["wes_cyp2d6"]["summary"]),
            "Mosaic calls (wes_mosaic TSV)": D(o["wes_mosaic"]["calls"]), "Mosaic summary (wes_mosaic JSON)": D(o["wes_mosaic"]["summary"]),
            "Sample identity (wes_identity JSON)": D(o["wes_identity"]["summary"]),
            "Repeat sizes (wes_repeats TSV)": D(o["wes_repeats"]["repeats"]),
            "Repeat summary (wes_repeats JSON)": D(o["wes_repeats"]["summary"]),
            "SMN1/SMN2 copy number (wes_smn JSON)": D(o["wes_smn"]["summary"]),
            "Alpha-globin genes (wes_hba JSON)": D(o["wes_hba"]["summary"]),
            "Pseudogene-derived alleles (wes_paralog JSON)": D(o["wes_paralog"]["summary"]),
            "PMS2 exons 11-15 (wes_pms2 JSON)": D(o["wes_pms2"]["summary"]),
            "STRC copy number (wes_strc JSON)": D(o["wes_strc"]["summary"]),
            "NCF1 c.75_76delGT (wes_ncf1 JSON)": D(o["wes_ncf1"]["summary"]),
            "Structural variants (wes_sv JSON)": D(o["wes_sv"]["summary"]),
            "Mobile-element insertions (wes_mei JSON)": D(o["wes_mei"]["summary"]),
        }
        inputs = {}
        for label, role in WF_REF.items():
            if R.has_ref(role):
                inputs[label_step[label]] = {"src": "hda", "id": R.ref(role)}
        for label, v in list(WF_PARAMS.items()) + list(lab.items()):
            if label.startswith("Quality filter") and not quality_filter():
                continue  # FASTQ runs: the workflow's default
            inputs[label_step[label]] = {"src": "hda", "id": v.id} if isinstance(v, D) else v
        hpo, pan = pheno.get(s["name"], pheno.get(sid, ("", "")))
        if hpo:
            inputs[label_step["Patient phenotype (HPO terms)"]] = hpo
        if pan:
            inputs[label_step["Panels to apply"]] = pan
        inv = gi.workflows.invoke_workflow(wid, inputs=inputs, history_id=s["history"], inputs_by="step_index")
        s["invocation"] = inv["id"]
        R.save()
        log(s["name"], "workflow invoked", inv["id"])


def collect(R):
    gi, st = R.gi, R.st
    res = os.path.join(R.work, "results")
    os.makedirs(res, exist_ok=True)
    for sid in R.selected():
        s = st["samples"][sid]
        if "invocation" not in s:
            continue
        while True:
            inv = gi.invocations.show_invocation(s["invocation"])
            if inv["state"] in ("scheduled", "completed", "failed", "cancelled"):
                break
            time.sleep(30)
        step = [x for x in inv["steps"] if x.get("workflow_step_label") == "clinical_report"]
        if not step:
            log(s["name"], "no report step:", inv["state"])
            continue
        job = gi.invocations.show_invocation_step(inv["id"], step[0]["id"])["jobs"][0]["id"]
        state = R.wait_job(job)
        out = R.outputs(job)
        log(s["name"], "report", state)
        if state != "ok":
            continue
        for k, ext in (("summary_txt", "txt"), ("findings", "tsv"), ("report", "html")):
            # the dataset files themselves (the script runs on the server): the API's download of an HTML dataset
            # is a zip archive of its page
            shutil.copyfile(R.file_of(out[k]), os.path.join(res, f"{s['name']}.{ext}"))
        s["report_job"] = job
        bjob = s.get("jobs", {}).get("wes_bloodgroup")
        if bjob and R.wait_job(bjob) == "ok":  # release 0.43: the blood group table
            shutil.copyfile(R.file_of(R.outputs(bjob)["systems"]), os.path.join(res, f"{s['name']}.bloodgroups.tsv"))
        pstep = [x for x in inv["steps"] if x.get("workflow_step_label") == "confirmation_primers"]
        if pstep:  # release 0.42: Sanger primers for the variants to confirm
            pjobs = gi.invocations.show_invocation_step(inv["id"], pstep[0]["id"])["jobs"]
            if pjobs and R.wait_job(pjobs[0]["id"]) == "ok":
                pout = R.outputs(pjobs[0]["id"])
                for k, ext in (("primers", "primers.tsv"), ("report", "primers.html")):
                    shutil.copyfile(R.file_of(pout[k]), os.path.join(res, f"{s['name']}.{ext}"))
                s["primers_job"] = pjobs[0]["id"]
            else:
                log(s["name"], "primers", pjobs and R.wait_job(pjobs[0]["id"]))
        R.save()
    log("results in", res)


STEPS = {"prepare": prepare, "reads": reads, "panels": panels, "analyse": analyse, "collect": collect}


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0], formatter_class=argparse.RawDescriptionHelpFormatter,
                                 epilog="\n".join(__doc__.splitlines()[1:]))
    ap.add_argument("steps", nargs="*", help="steps to run: " + ", ".join(STEPS) + " (default: all, in this order)")
    ap.add_argument("--run-dir", help="DRAGEN output folder with one folder per sample")
    ap.add_argument("--from-fastq", action="append", default=[], metavar="WORK",
                    help="instead of --run-dir: the working directory of run_fastq.py runs (repeat; a later one wins "
                         "for a sample in both); their BAMs, calls and read-tool outputs stand for DRAGEN's")
    ap.add_argument("--name", required=True, help="name of the run in Galaxy (histories, library)")
    ap.add_argument("--kit-bed", required=True, help="capture targets (BED, chr or Ensembl names)")
    ap.add_argument("--kit-name", required=True)
    ap.add_argument("--reference-history", action="append", required=True,
                    help="history with reference datasets, by the names install.sh gives them; repeat, newest first")
    ap.add_argument("--hs38dh", help="the hg38 analysis set FASTA the DRAGEN BAMs are aligned to (Manta)")
    ap.add_argument("--work", required=True, help="working directory (state, renamed VCFs, panels, results)")
    ap.add_argument("--prefix", default="", help="prefix of the sample names in the reports (e.g. L: sample 3 -> L3)")
    ap.add_argument("--families", help="TSV: child, mother, father (sample names as in the reports): relatives are left "
                                       "out of each other's leave-one-out panels; not for --panel-dir")
    ap.add_argument("--exclude", default="", help="samples (DRAGEN ids, comma separated) kept out of every panel "
                                                  "(failed QC, relatives of others); they are still analysed")
    ap.add_argument("--samples", default="", help="analyse only these samples (comma separated)")
    ap.add_argument("--panel-dir", help="laboratory references built from earlier runs (--save-panel); default: "
                                        "leave-one-out panels from this run")
    ap.add_argument("--save-panel", help="also build the panels of all this run's exomes into this directory")
    ap.add_argument("--phenotypes", help="TSV: sample name, HPO terms, panels to apply")
    ap.add_argument("--jobs", type=int, default=4, help="samples whose panels are built at the same time (default 4; "
                                                        "each runs about 10 single-threaded builders)")
    ap.add_argument("--galaxy", default="http://localhost")
    ap.add_argument("--bin", help="directory with samtools and bcftools (default: the PATH)")
    ap.add_argument("--expansionhunter", default="ExpansionHunter",
                    help="ExpansionHunter 5 for the repeat kit references (default: the PATH; e.g. the bin directory "
                         "of the Conda environment Galaxy made for wes_repeats)")
    ap.add_argument("--ref", action="append", default=[], metavar="ROLE=NAME",
                    help="dataset name for a reference role instead of the default names (roles: " + ", ".join(REF) + ")")
    a = ap.parse_args(argv)
    global FROM_FASTQ
    FROM_FASTQ = bool(a.from_fastq)
    if FROM_FASTQ == bool(a.run_dir) or (a.run_dir and not a.hs38dh):
        ap.error("give either --run-dir and --hs38dh (DRAGEN) or --from-fastq (run_fastq.py runs)")
    bad = [s for s in a.steps if s not in STEPS]
    if bad:
        ap.error(f"unknown step(s) {bad}; steps are {list(STEPS)}")
    a.exclude = [x for x in a.exclude.split(",") if x]
    a.samples = [x for x in a.samples.split(",") if x]
    a.ref = {k: [v] for k, v in (x.split("=", 1) for x in a.ref)}
    a.ref_given = set(a.ref)
    if set(a.ref) - set(REF):
        ap.error(f"unknown reference role(s) {sorted(set(a.ref) - set(REF))}")
    if FROM_FASTQ:  # the reads were aligned to the masked reference: every step uses it
        a.ref.setdefault("fasta", REF["fasta_masked"])
        STEPS.update(prepare=adopt, reads=skip_reads)
    R = Run(a)
    for p in ("samtools", "bcftools"):
        if not shutil.which(p, path=R.env["PATH"]):
            raise SystemExit(f"{p} not found (use --bin)")
    for step in a.steps or list(STEPS):
        log("==", step)
        STEPS[step](R)


if __name__ == "__main__":
    main()
