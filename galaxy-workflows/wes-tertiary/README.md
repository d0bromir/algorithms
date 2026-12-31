# Whole exome sequencing (WES): tertiary analysis workflows for Galaxy

Two Galaxy workflows for germline whole exome sequencing. Import the `.ga` files.

| File | Version | Starts from | What it does |
|---|---|---|---|
| [`wes-tertiary-from-fastq.ga`](wes-tertiary-from-fastq.ga) | **v1** | paired-end FASTQ (`list:paired` collection, one element per sample) | Read QC and trimming, alignment, duplicate marking, capture/coverage QC, variant calling, then the full v2 tertiary analysis, plus one MultiQC report for all samples |
| [`wes-tertiary-from-vcf.ga`](wes-tertiary-from-vcf.ga) | **v2** | a germline VCF/BCF from any caller (FreeBayes, GATK, DeepVariant, DRAGEN, …) | Normalisation, restriction to the exome targets, quality filtering, ClinVar, gnomAD and SnpEff annotation, prioritisation, tables, runs of homozygosity and a **clinical interpretation report** |

Both end in a human-readable HTML report of the medically significant findings (section 4a): diagnostic
findings, candidate variants, copy-number variants and chromosome dosage, ACMG secondary findings, carrier status, pharmacogenomics, risk alleles,
runs of homozygosity, coverage of clinically relevant genes, and what the analysis cannot detect.

v1 embeds v2 as a subworkflow, so both workflows apply exactly the same tertiary logic.

```mermaid
flowchart LR
  subgraph v1["v1: from FASTQ (per sample)"]
    fq[FASTQ pairs] --> fastqc[FastQC] & fastp[fastp trimming]
    fastp --> bwa[BWA-MEM] --> md[Picard MarkDuplicates]
    md --> stats[samtools stats] & hs[Picard CollectHsMetrics] & mos[mosdepth per-target coverage] & cds[mosdepth coding-exon coverage]
    md --> fb[FreeBayes]
    mos --> cnv[wes_cnv<br/>CNVs vs the other samples]
  end
  subgraph v2["v2: from VCF (tertiary analysis)"]
    vcf[VCF] --> norm[bcftools norm<br/>split multiallelics, atomize complex alleles,<br/>left-align, REF check]
    norm --> filt[bcftools filter<br/>padded exome targets + quality]
    filt --> clin[bcftools annotate<br/>ClinVar] --> gnomad[bcftools annotate<br/>gnomAD v4.1 AF, grpmax, FAF95,<br/>homozygotes as gnomAD_*]
    gnomad --> am[bcftools annotate<br/>AlphaMissense AM_score] --> sai[SpliceAI<br/>rare variants]
    sai --> eff[SnpEff<br/>consequence, HGVS, LOF/NMD]
    eff --> prio[SnpSift filter<br/>prioritisation] --> ctab[candidate table]
    eff --> atab[annotated table] & bstats[bcftools stats] & roh[bcftools roh]
    vcf --> pcat[PharmCAT<br/>diplotypes, CPIC/DPWG report]
    eff & roh & pcat --> rep[clinical report<br/>HTML + findings TSV]
  end
  fb --> vcf
  md & mos & cds & cnv -.-> rep
  fastqc & fastp & md & stats & hs & bstats & eff --> mqc[MultiQC]
```

## 1. Install the tools and import the workflows

**Quick install.** [`install.sh`](install.sh) runs every step of this section and section 2 on the Galaxy server.
It installs the command-line programs, the Tool Shed and local tools with their dependencies, and the workflows.
It also downloads and builds the reference and knowledge files and uploads them into a history.
[`COMPONENTS.md`](COMPONENTS.md) lists everything it installs (programs, Galaxy tools, data files) with versions,
licences and the release that added it; [`ROADMAP.md`](ROADMAP.md) lists what is planned next and the rules every
addition follows:
```bash
./install.sh check
```
```bash
./install.sh all --regions kit.bed
```
| Stage | What it does |
|---|---|
| `check` | Reports what is installed and what is missing; changes nothing |
| `system` | Installs bcftools, bedtools, samtools, tabix, minimap2, bwa, curl, gawk and python3-venv with apt (`--conda`: into a conda environment instead) |
| `venv` | Creates a Python environment with Ephemeris and BioBlend (`$VENV`, default `~/wes-venv`) |
| `tools` | Installs the [`tools.yml`](tools.yml) repositories with Ephemeris; already-installed repositories are skipped |
| `local-tools` | Copies the 23 local tools to the local tool directory and checks `local_tool_conf.xml`, `galaxy.yml` and the HTML allowlist. Then Galaxy installs the tools' Conda dependencies |
| `workflows` | Imports both `.ga` files; with `--update`, adds a new version to workflows already present |
| `data` | Downloads and builds the section 2 files into `--data-dir`, with a `MANIFEST.tsv` (source, date, size, number of lines; for tables made from ClinVar also ClinVar's date) |
| `upload` | Uploads the `MANIFEST.tsv` files into a new history and runs *SnpEff download* there |
| `bwa-index` | Builds the BWA indexes of the reference FASTA and of the masked one (about 1 h and 5.5 GB each; skipped when Galaxy already has one of the same FASTA; `--index-dir` puts them on another disk) and registers them in Galaxy's `bwa_mem_indexes` table (the BWA tool's `bwa_mem_index.loc` that Galaxy reads, or the one in `--tool-data`), and checks that Galaxy lists them; `wes_primers` checks primer specificity against the first (section 4w), `run_fastq.py` aligns to the second. Not part of `all` |

- **API key:** read from `$GALAXY_API_KEY` or `~/.galaxy_admin_key`, and passed to the Python helper ([`install/galaxy_setup.py`](install/galaxy_setup.py)) in its environment, not on a command line.
- **Galaxy configuration:** changed only with `--configure`, which writes a missing `local_tool_conf.xml` and adds the report tools to the allowlist. Otherwise the script prints what to add, since Galaxy servers managed by Ansible should change it in their templates.
- **gnomAD extract:** built only with `--regions` (the capture kit BEDs), because it reads about 2 hours from the gnomAD bucket. The capture kit BED itself is the laboratory's own and is not downloaded.
- **Re-running:** every stage can be run again; what is already in place is left alone. On the test server (November 2026 releases), the `data` stage without gnomAD took 16 min, most of it the Ensembl FASTA at 1.5 MB/s. It wrote 3.8 GB, with a peak memory of 2.1 GB (the AlphaMissense build).
- **Everything stays on the server:** the files are downloaded once per release; the workflows and tools then run without network access and send no sample data anywhere.

**Keeping the data current.** [`update.sh`](update.sh) builds a new dated release next to the current one and is
meant to run unattended:
```bash
./update.sh --regions kit.bed --upload --keep 4
```
- It hard-links every file of the current release into `release-YYYY-MM-DD` (no extra disk space), deletes the
  files of the sources that change (ClinVar, GenCC, HPO, ClinGen dosage/validity/expert panels, G2P/Orphanet,
  UniProt, IPD-IMGT/HLA, IPD-KIR, PanelApp and the tables built from them) and lets the `data` stage download and rebuild
  only those. Version-pinned files (genome, gnomAD, MANE, AlphaMissense, REVEL, Collins, MaveDB) stay as they are;
  they change only with a new `install.sh data` release.
- It compares the refreshed files with the current release by content. Nothing changed: the new release is removed.
  Otherwise `CHANGES.tsv` lists each changed file with its old and new date, size and source, `current` points to
  the new release, and with `--upload` a new Galaxy history *WES reference data release-YYYY-MM-DD* is made, where
  unchanged files are copied from the previous release's history (shared storage) and only the changed ones uploaded.
- **All ClinVar files of one release.** Give `--regions` (or keep the release's `regions.bed`): without it the carrier, splice and
  truncation tables cannot be rebuilt, stay old, and the run says so. `install.sh data` warns when the ClinVar files of a release
  are more than 14 days apart.
- **A source that cannot be read** (server down, access refused) does not stop the update: its file of the current release is kept, with a
  warning. Only ClinVar must be there.
- **A source that changes its format** can lose its rows without an error. A refreshed file with more than a tenth fewer lines is
  not used: the previous one is kept, with a warning. The gene-disease table is not built when one of its three sources gives no rows.
- A lock prevents two runs at once; a failed run removes its partial release and leaves the current one untouched
  (exit status 1). The log is `logs/update-YYYY-MM-DD.log` under the data directory. `--keep N` keeps the N newest
  releases; `--dry-run` lists what would be refreshed.
- **Measured** on the test server (22 November 2026): the first update found GenCC, the ClinGen gene list, the
  gene-disease table, the expert-panel classifications and UniProt changed; it took 20 min (most of it the ClinGen
  specification registry and UniProt) with a peak memory of 214 MB; refreshed files that did not change are linked back to the previous release, so a
  release takes only the space of its changed files (about 35 MB here), and the
  Galaxy history copied 17 datasets and uploaded 9 (10 s). Builders write sorted output, and comment lines (download
  dates, source hashes) are ignored in the comparison, so a run on unchanged sources makes no release: two downloads
  of the expert-panel repository taken seconds apart differ in row and code order but build identical tables, and a
  second update run on the same day reported "nothing changed" and made no release.
- **Schedule** with the systemd units in [`install/systemd/`](install/systemd/) (weekly, Tuesday 02:30, after ClinVar's
  Monday release; `Persistent=true` catches up after downtime):
  ```bash
  sudo cp install/systemd/wes-data-update.* /etc/systemd/system/   # set User= and the paths in the .service first
  ```
  ```bash
  sudo systemctl daemon-reload && sudo systemctl enable --now wes-data-update.timer
  ```
  or with cron (`crontab -e` as the user who owns the data directory):
  ```
  30 2 * * 2  /opt/wes-tertiary/update.sh --regions /data/galaxy/wes-ref/kits.bed --upload --keep 4
  ```
- **After an update** new analyses should use the datasets of the new history. For patients analysed before,
  [`reanalyse.py`](reanalyse.py) refreshes their reports and lists what is new, changed or no longer reported:
  ```bash
  ~/wes-venv/bin/python reanalyse.py --reference-history "WES reference data release-2026-12-26" --work ~/run1 --out ~/run1/reanalysis
  ```
  `--work` takes all reports of a `run_dragen.py` or `run_fastq.py` run (for FASTQ runs the directory whose `state.json` has the reports); `--history NAME` or
  `--report NAME=JOB` takes a single one. It works for any exome whose report is in this Galaxy. Reports already on the
  release are skipped. `changes.tsv` lists the changes of all samples, and each plain-language summary names them.
  Only knowledge is refreshed (ClinVar, gene-disease, dosage, panels, literature); reads and calls are not analysed again, and
  gnomAD, AlphaMissense, SpliceAI and SnpEff stay as they were.

The manual steps follow.

1. **Tools**: as a Galaxy admin, install the repositories listed in [`tools.yml`](tools.yml). You can use
   *Admin → Install and Uninstall*, or [Ephemeris](https://ephemeris.readthedocs.io). Install Ephemeris into a
   virtual environment; Debian/Ubuntu refuse a system-wide `pip install` with "externally-managed-environment":
   ```bash
   python3 -m venv ~/ephemeris-venv && ~/ephemeris-venv/bin/pip install ephemeris
   ```
   ```bash
   ~/ephemeris-venv/bin/shed-tools install -g http://192.168.191.12 -a <ADMIN_API_KEY> -t tools.yml
   ```
   If `python3 -m venv` reports that `ensurepip` is not available, install `python3-venv` (or `python3-full`)
   with `apt` first. The API key belongs to a Galaxy admin user (*User → Preferences → Manage API Key*).
2. **Local tools** (not in the Tool Shed): copy [`tools/wes_clinical_report`](tools/wes_clinical_report),
   [`tools/spliceai_score`](tools/spliceai_score), [`tools/pharmcat_pgx`](tools/pharmcat_pgx) and
   [`tools/wes_cnv`](tools/wes_cnv) to the server,
   list them in a local tool config, and let Galaxy show the report HTML unsanitised:
   ```xml
   <!-- /etc/galaxy/local_tool_conf.xml -->
   <toolbox tool_path="/srv/galaxy/local_tools">
       <section id="wes_analysis_local" name="WES analysis">
           <tool file="wes_clinical_report/wes_clinical_report.xml"/>
           <tool file="spliceai_score/spliceai_score.xml"/>
           <tool file="pharmcat_pgx/pharmcat_pgx.xml"/>
           <tool file="wes_cnv/wes_cnv.xml"/>
       </section>
   </toolbox>
   ```
   Add that file to `tool_config_file` in `galaxy.yml`, set `sanitize_allowlist_file` to a file containing the
   line `wes_clinical_report` (or use *Admin → Manage Allowlist*), restart Galaxy, and install the tools'
   dependencies from *Admin → Manage Dependencies*: Python 3.12 and samtools 1.22 (report), SpliceAI 1.3.1 with
   setuptools 80.9.0 and bcftools 1.24 in one environment (TensorFlow 2.19 CPU, about 2 GB; setuptools < 81 is
   needed because SpliceAI imports `pkg_resources`), PharmCAT 3.4.0 (`pharmcat3`; on its first run it downloads its
   GRCh38 reference, 0.9 GB, into its environment), Python 3.12, numpy 2.2.6 and samtools 1.22 (CNV calls). Without the allowlist entry the report still opens, but
   without its styling; the same applies to the PharmCAT report (`pharmcat_pgx`).
3. **Workflows**: *Workflows → Import*, then upload `wes-tertiary-from-vcf.ga` and `wes-tertiary-from-fastq.ga`
   (or paste the raw GitHub URL of each file).

**Galaxy version.** The workflows pin the current wrapper versions (bcftools 1.24, SnpEff 5.4, SnpSift 5.4.0c,
FreeBayes 1.3.10, BWA 0.7.19, MultiQC 1.35). The SnpSift and MultiQC wrappers declare Galaxy profile 25.0, so the
pinned versions need **Galaxy ≥ 25.0**. On older servers, install older revisions of those repositories. Galaxy
then uses the installed version when it opens the workflow and shows a "tool version changed" notice. The
parameters used here are present in older versions too, but check those steps in the editor.

The `.ga` files are prebuilt; nothing needs to be compiled to use them. The `.gxwf.yml` files in [`src/`](src)
are the human-readable sources (Galaxy Format 2). Rebuild only after editing them, which needs Python ≥ 3.10 and
`gxformat2` (a virtual environment avoids the "externally managed environment" error of system pip):
```bash
python3 -m venv .venv && .venv/bin/pip install "gxformat2>=0.29"
```
```bash
.venv/bin/python build.py
```
Import the `.ga` files, not the sources: the v1 source references v2 with `@import`, which only `build.py`
resolves.

**Complete tool states.** The sources set only the parameters that matter. Galaxy would fill every other
parameter with its default when loading a step, and then mark the workflow with "may contain tools which have
changed". To avoid that notice, `build.py` takes each tool step's complete state from
[`src/galaxy-tool-states.json`](src/galaxy-tool-states.json), which holds the states Galaxy computed for these
exact steps. A recorded state is used only if the tool version is the same and the state agrees with every value
the source sets. Otherwise `build.py` keeps the source state and prints a warning. After changing a source or a
tool version, refresh the file:
1. Run `build.py`.
2. Import both `.ga` files into a Galaxy that has the tools installed.
3. Run `python tests/refresh_tool_states.py --galaxy http://192.168.191.12`. It reads the API key from
   `$GALAXY_API_KEY` or `~/.galaxy_admin_key`.
4. Run `build.py` again.

## 2. Reference data (prepare once, keep in a shared history or data library)

Every reference must use **the same genome build and the same chromosome naming** (`chr1` vs `1`) as the reads
and VCFs. A naming mismatch does not raise an error. ClinVar/gnomAD annotations are simply missing.

| Workflow input | What to use | Notes |
|---|---|---|
| **Reference genome (FASTA)** | GRCh38 without ALT contigs, e.g. the *GRCh38 no-alt analysis set* (UCSC naming `chr1…`) | Upload as datatype `fasta` (uncompressed). For VCF input (v2) it must be the genome the variants were called on. For FASTQ input (v1) use a genome with the Y pseudoautosomal copies and the false duplications masked: `GRCh38.ensembl115.primary_assembly.masked.fa` of `install.sh data`. On the plain Ensembl file, reads of CBS, CRYAA, U2AF1, SHOX, CSF2RA, CRLF2 and their neighbours map twice and the genes are lost (section 7). |
| **Exome target regions (BED)** | The capture kit's target (or "covered") BED for the same build, from Twist, IDT, Agilent, etc. | No `track`/`browser` header lines. v1 uses it unpadded for coverage QC. The workflows pad it themselves for variant restriction. |
| **Target padding (bp)** | Default `50` | Keeps canonical and extended splice-site variants just outside the targets. |
| **SnpEff database** | Run the **SnpEff download** tool once, e.g. an Ensembl database such as `GRCh38.115` or a RefSeq/MANE one such as `GRCh38.mane.1.2.refseq` | The **SnpEff databases** tool lists the exact names available for SnpEff 5.4. MANE Select databases give clinically conventional NM_ HGVS. SnpEff itself tolerates `chr1` vs `1`. The default Java heap is 8 GB (`GALAXY_MEMORY_MB`). |
| **ClinVar (VCF)** | `clinvar.vcf.gz` from https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/ | ClinVar uses `1, 2, …, MT`. For a `chr`-named reference, run **bcftools annotate** on it once with *Rename chromosomes* = [`data/ncbi_to_ucsc_chromosomes.tsv`](data/ncbi_to_ucsc_chromosomes.tsv) and output type *compressed BCF*. |
| **Coding regions (BED)** (v1) | Coding exons of one transcript per gene, gene symbol in column 4 (recipe below) | Per-gene coverage in the report: which clinically relevant genes have gaps. |
| **Gene-disease validity (GenCC TSV)** (optional) | [GenCC submissions export](https://search.thegencc.org/download), TSV in the current format (`https://search.thegencc.org/download/action/submissions-export-tsv?format=new`, keyed on `sgc_id`; CC0). The legacy `uuid` format, retired after 30 Sep 2026, is read too | Diseases and mode of inheritance per gene; decides diagnostic vs carrier vs review. |
| **Gene constraint (gnomAD TSV)** (optional) | `gnomad.v4.1.constraint_metrics.tsv` from the gnomAD downloads page | LOEUF/pLI for loss-of-function intolerance (PVS1 applicability). |
| **HPO gene annotations** (optional) | `phenotype_to_genes.txt` from the latest [HPO release](https://github.com/obophenotype/human-phenotype-ontology/releases) | With *Patient phenotype (HPO terms)*, ranks candidates by phenotype match, and gives each term's information content for the disease-level match. |
| **HPO disease annotations (phenotype.hpoa)** (optional) | `phenotype.hpoa` from the same HPO release (35 MB) | Disease names, age of onset, clinical course and inheritance next to each gene; with HPO terms, the disease that best explains the phenotype. |
| **Dosage sensitivity (ClinGen TSV)** (optional) | [`ClinGen_gene_curation_list_GRCh38.tsv`](https://ftp.clinicalgenome.org/ClinGen_gene_curation_list_GRCh38.tsv) (250 kB) | Haploinsufficiency/triplosensitivity scores: decides whether loss of function is a disease mechanism (PVS1, LoF candidates in dominant genes). |
| **ClinVar missense by residue (TSV)** (optional) | Built from ClinVar's `variant_summary.txt.gz` with [`data/build_clinvar_protein.py`](data/build_clinvar_protein.py) (below; 4 MB) | ACMG PS1 (same amino-acid change pathogenic) and PM5 (another pathogenic missense at the residue); rare missense variants with either become candidates. |
| **Mother / Father: variant calls (VCF)** (optional) | Each parent's calls on the same reference, e.g. the *Raw variant calls* (or *Normalised variants*) of the FASTQ workflow run on the parent's reads | Trio analysis (section 4a): de novo variants, parental origin of every finding, compound heterozygotes phased by origin, parentage check. Raw (unfiltered) calls are best: a parental call missing because of a filter would look like a de novo variant. |
| **Mother / Father: aligned reads (BAM)** (optional) | The parents' *Aligned reads (duplicates marked)* | Reads at the proband's variants that a parent's calls lack: a de novo variant is *confirmed* only when both parents have ≥ 15 reads and at most one alt read. |
| **Affected parents** | `unknown` (default), `none`, `mother`, `father` or `both` | A dominant candidate inherited from a parent marked unaffected does not count as fitting the inheritance; one inherited from an affected parent is marked as segregating. |
| **CNV reference panel (per-target depth)** (v1, optional) | A list collection of the *Per-target mean depth (mosdepth)* outputs of earlier samples of the same kit, sequencer and pipeline | Copy-number calls use the other samples of the run plus this panel; at least 3 are needed. Keep a growing collection of unrelated samples: more samples, and samples of the same batch, give better calls (section 7). |
| **Segmental duplications (BED)** (v1, optional) | GIAB `GRCh38_segdups.bed.gz` (genome stratifications v3.6), `chr` removed for Ensembl names (`install.sh data` does this) | CNV calls mostly inside segmental duplications are marked low confidence. Public domain. |
| **ClinGen dosage regions (TSV)** (optional) | [`ClinGen_region_curation_list_GRCh38.tsv`](https://ftp.clinicalgenome.org/ClinGen_region_curation_list_GRCh38.tsv) (100 kB) | Recurrent CNV regions (22q11.2, 7q11.23, 15q11-q13 ...) for CNV point 2A, and 359 population regions scored *dosage sensitivity unlikely* for 2F (benign). |
| **Mother / Father: CNV per-target ratios** (optional) | The parents' *CNV per-target ratios* from v1 | The parents' read depth at each of the proband's CNVs: inherited (present in a parent), de novo (both parents normal) or unclear. |
| **Recurrent artefacts (VCF)** (optional) | The laboratory's own list, built with [`data/build_artefact_list.sh`](data/build_artefact_list.sh) from earlier samples (below) | Alleles called in many of the laboratory's samples but rare or absent in gnomAD: systematic errors of the assay. The report marks matching calls low confidence. |
| **Population allele frequencies (VCF)** | gnomAD v4.1 joint (exome + genome) frequencies reduced to the padded targets, as an indexed **BCF** built with [`data/build_gnomad_extract.sh`](data/build_gnomad_extract.sh) (below) | Transferred fields: `gnomAD_AF`, `_AN`, `_nhomalt` (homozygotes), `_grpmax` / `_grpmax_AF` / `_grpmax_AN` (genetic ancestry group with the highest AF), `_FAF95` / `_FAF95_grp` (highest filtering allele frequency, the statistic of the ACMG BA1/BS1 rules), `_filter` (gnomAD PASS / EXOMES_FILTERED / GENOMES_FILTERED / BOTH_FILTERED) and `_discordance_p` (exome vs genome frequency test). The caller's own `INFO/AF` is untouched. A file without these fields (e.g. an AF-only one) stops the annotation step with "tag not defined". |
| **Missense predictions (AlphaMissense BCF)** | AlphaMissense hg38 predictions as an indexed **BCF** with `INFO/AM_score`, built with [`data/build_alphamissense.sh`](data/build_alphamissense.sh) (below); preferably `insilico_scores.hg38.bcf` (`install.sh data`), which adds REVEL (`INFO/REVEL`) and CADD v1.7 (`INFO/CADD`, coding exons ± 50 bp, [`data/build_cadd.sh`](data/build_cadd.sh), [`data/build_insilico.sh`](data/build_insilico.sh)) | Missense PP3/BP4 at the ClinGen-calibrated strengths (REVEL, then AlphaMissense, then CADD); CADD is shown for every variant. AlphaMissense CC BY 4.0; REVEL and CADD free for non-commercial use. |
| **MANE transcripts (summary)** (optional) | [`MANE.GRCh38.v1.5.summary.txt.gz`](https://ftp.ncbi.nlm.nih.gov/refseq/MANE/MANE_human/release_1.5/) (1.1 MB, public domain) | MANE Select naming and classification, RefSeq names. |
| **Curated gene-disease table** (optional) | Built with [`data/build_gene_disease.py`](data/build_gene_disease.py) from ClinGen validity, G2P and Orphanet (below; 3 MB) | Disease context section, curated inheritance and mechanism. |
| **ClinGen expert-panel rules (VCEP)** / **classifications (ERepo)** (optional) | Built with [`data/build_vcep.py`](data/build_vcep.py) from the ClinGen CSpec registry and Evidence Repository (below; 1 MB and 4 MB) | Gene-specific ACMG rules; expert classifications next to ClinVar. |
| **Predicted dosage sensitivity (Collins TSV)** (optional) | [`Collins_rCNV_2022.dosage_sensitivity_scores.tsv.gz`](https://zenodo.org/records/6347673) (0.4 MB, CC BY 4.0) | pHaplo/pTriplo of the genes in a CNV (≥ 0.86 / ≥ 0.94); 2H for a deletion of a predicted haploinsufficient gene. |
| **Functional assays (MaveDB TSV)** (optional) | Built with [`data/build_mavedb.py`](data/build_mavedb.py) from the [MaveDB bulk download](https://zenodo.org/records/20840937) (CC0; 1.9 GB in, 3.5 MB out) | PS3/BS3 at the calibrated strength for variants a calibrated multiplexed assay measured (73 score sets; clinical calibrations in 10 genes, research-only ones shown but not scored). |
| **Population CNVs (gnomAD exome CNV VCF)** (optional) | [`gnomad.v4.1.cnv.all.vcf.gz`](https://gnomad.broadinstitute.org/downloads) (9 MB, CC0; rare CNVs of 464,297 exomes) | The frequency of a gnomAD CNV of the same type with ≥ 50 % reciprocal overlap next to each CNV call; 4O (−1) when an ancestry group (≥ 1,000 exomes) has it at ≥ 1 %. |
| **Protein features (UniProt TSV)** (optional) | Built with [`data/build_uniprot_features.py`](data/build_uniprot_features.py) from the reviewed human UniProt entries (REST API; 15 MB in, 2.2 MB out, CC BY 4.0) | The domain, region, motif or site at each variant's residue, on the MANE transcripts that encode UniProt's canonical isoform (12,926 of 19,438). Shown for review (PM1 needs a gene-specific definition), not scored. |
| **gnomAD exome coverage (runs)** (optional) | Built with [`data/build_gnomad_sites.py`](data/build_gnomad_sites.py) `coverage` from the gnomAD v4.0 exome coverage summary (4 GB streamed, 75 MB out, CC0; `install.sh data` with `--regions`) | An allele absent from gnomAD gets PM2 only where ≥ 50 % of gnomAD exomes reached 20× (`COVERAGE_MIN_OVER20`); the depth is shown next to absent alleles. |
| **Exon expression, pext (runs)** (optional) | Built with `data/build_gnomad_sites.py pext` from gnomAD's GTEx v10 base-level pext (198 MB streamed, 33 MB out, CC0) | The share of the gene's expression that includes the base (mean over tissues and the highest tissue) next to loss-of-function variants. Not scored (`PEXT_LOW = None`; see section 7). |
| **MANE transcript exons (TSV)** (optional) | Built with `data/build_utr_models.py` from Ensembl 115's GFF3 (84 MB) and MANE v1.5 (1.8 MB out) | 5′UTR variants that create or remove an upstream ATG reading into the protein's start are marked (section 4cc); the predicted exon skip of canonical splice-site variants (shown, not scored) |
| **ClinVar splice-site variants (TSV)** (optional) | Built with `data/build_clinvar_splice.py` from ClinVar and SpliceAI (43,476 rows, 0.7 MB; `install.sh data` runs it, over an hour on 128 cores the first time, afterwards only new ClinVar variants are scored) | A variant near a splice site with the same predicted effect as a known pathogenic one at that site gets a note (shown, not scored; needs the MANE transcript exons) |
| **ClinVar truncations near the protein end (TSV)** (optional) | Built with `data/build_clinvar_truncation.py` from ClinVar and the MANE transcript exons (22,757 variants, 0.4 MB; `install.sh data` runs it, 20 s) | A stop near the end of a gene leaves a shortened protein: whether truncations further along are known to be pathogenic (more evidence) or ones that remove more to be benign (no PVS1). Since 0.66 also 1,699 changes of start codons. Needs the MANE transcript exons |
| **ClinVar known disease variants, positions (TSV)** (optional) | Built with `data/build_clinvar_sites.py` from ClinVar's `variant_summary.txt.gz` (338,119 variants, 5 MB; `install.sh data` runs it, 33 s) | Names the known disease variants that the aligned reads do not cover, and those a few reads show although they were not called (needs the BAM) |
| **Knowledge release (MANIFEST.tsv)** (optional, since 0.72) | Written by `install.sh data` and `update.sh`, uploaded with the other files | The report lists source and date of its knowledge files, and warns when ClinVar is more than 90 days old or its files are of different dates (section 7) |
| **Residue tolerance (AlphaMissense TSV)** (optional) | Built with `data/build_am_residues.py` from the AlphaMissense BCF and the MANE transcript exons (8.5 MB, CC BY 4.0; `install.sh data` runs it, 8 s) | An in-frame insertion or deletion gets PM4 only where the affected residues do not tolerate change (mean score ≥ 0.4). Without the table every in-frame change outside a repeat gets PM4. |
| **Mitochondrial frequencies (gnomAD chrM VCF)** (FASTQ workflow, optional) | `gnomad.genomes.v3.1.sites.chrM.vcf.bgz` (5 MB, CC0) with `chrM` renamed to the reference's name (`install.sh data` does it) | mtDNA frequencies, haplogroup-defining flags and tRNA predictions for `wes_mito`. |
| **HLA alleles (IPD-IMGT/HLA hla.dat)** (FASTQ workflow, optional) | [`hla.dat`](https://ftp.ebi.ac.uk/pub/databases/ipd/imgt/hla/) of the current IPD-IMGT/HLA release (350 MB, CC BY-ND 4.0; `install.sh data` downloads it and records the release) | HLA typing of the reads with T1K (`wes_hla`, section 4c). Without it the HLA genes are not typed. |
| **KIR alleles (IPD-KIR kir.dat)** (FASTQ workflow, optional) | [`kir.dat`](https://ftp.ebi.ac.uk/pub/databases/ipd/kir/) of the current IPD-KIR release (37 MB, CC BY-ND 4.0; `install.sh data` downloads it and records the release) | KIR gene content of the reads with T1K (`wes_kir`, section 4e). Without it the KIR genes are not typed. |
| **Gene panels (PanelApp snapshot)** (optional) | `panelapp_panels.tsv`, built by [`data/build_panelapp.py`](data/build_panelapp.py) (`install.sh data`, refreshed by `update.sh`): the 691 panels of Genomics England PanelApp and PanelApp Australia with each gene's rating and mode of inheritance (20 MB; non-commercial use, with acknowledgement) | Panels applied to the report and panels suggested from the HPO terms (section 4f) |
| **Panels to apply** (optional text) | A Genomics England test code (e.g. `R169`), `ge:ID` / `au:ID`, or an exact panel name; comma separated | Which panels the report applies |
| **Mosaic panel of normals (VCF)** (FASTQ workflow, optional) | Sites where low allele-fraction candidates recur in the laboratory's own exomes: `data/build_mosaic_pon.py --min-samples 2 pon.vcf scan1.tsv scan2.tsv …` on `wes_mosaic --all` scans of unrelated exomes of the same kit, merged with the GIAB panel (section 7, *Laboratory panel of normals*) | Mosaic calls at these sites are dropped (section 4g). Without it more artefacts remain: with the GIAB panel alone 20-150 calls per Twist exome of the laboratory, with the laboratory's panel 8-56. |
| **Mosaic calls and summary (wes_mosaic)** (VCF workflow, optional) | The *Mosaic calls* (TSV) and *Mosaic summary* (JSON) of `wes_mosaic` (the FASTQ workflow connects them) | The report's mosaic section. |
| **Blood groups (wes_bloodgroup summary)** (VCF workflow, optional) | The *Blood groups* summary of `wes_bloodgroup` on the sample's reads (the FASTQ workflow connects it) | ABO, RhD, Rh C/c and E/e, Kell, Duffy, Kidd and S/s with transfusion and pregnancy notes in the report (section 4x). |
| **Genetic ancestry (wes_ancestry summary)** (VCF workflow, optional) | The *Genetic ancestry* summary of `wes_ancestry` on the sample's reads (the FASTQ workflow passes it by itself) | Section 4y. |
| **Biological traits (wes_traits summary)** (VCF workflow, optional) | The *Biological traits* summary of `wes_traits` on the sample's reads (the FASTQ workflow passes it by itself) | Section 4z. |
| **KIR genes (wes_kir summary)** (VCF workflow, optional) | The *KIR summary* of `wes_kir` on the sample's reads (the FASTQ workflow connects it) | KIR genes, A/B genotype, B content and KIR-HLA ligand pairs in the report. |
| **HLA types (wes_hla summary)**, **HLA outside calls (PharmCAT TSV)** (VCF workflow, optional) | The *HLA summary* and *HLA outside calls (PharmCAT)* of `wes_hla` on the sample's reads (the FASTQ workflow connects them) | HLA alleles and associations in the report; HLA-A/B drug recommendations in PharmCAT. |

The gnomAD file is built once with [`data/build_gnomad_extract.sh`](data/build_gnomad_extract.sh) on any Linux
machine with `bcftools` (≥ 1.17) and `bedtools`. It reads only the indexed blocks of the public gnomAD v4.1 joint
VCFs (877 GB in all) that overlap the regions, over plain HTTP from Google Cloud Storage. `regions.bed` uses Ensembl
names and should cover every capture kit you use plus the coding exons (the coding-region BED below), and the
reference is the workflow's FASTA with its `.fai`:
```bash
cat kit1.bed kit2.bed canonical_cds.GRCh38.115.bed | cut -f1-3 > regions.bed
```
```bash
build_gnomad_extract.sh regions.bed GRCh38.fa gnomad.v4.1.joint.targets.GRCh38.bcf 64
```
For two exome kits plus all coding exons (110 Mb with 100 bp padding) this took 1 h 51 min with 64
parallel readers (about 116 MB/s from the bucket) and produced a BCF of 1.6 GB with 65.0 M allele records (the
padding and the gnomAD genomes add many intronic and rare alleles). gnomAD data are CC0. The joint VCF carries no CADD or
SpliceAI scores, so the extract has no non-commercial terms.
Upload the resulting `.bcf` with datatype `bcf`.

The AlphaMissense file is built once with [`data/build_alphamissense.sh`](data/build_alphamissense.sh), which
streams the public 643 MB table (Zenodo record 10813168, CC BY 4.0) into a BCF with Ensembl chromosome names:
```bash
build_alphamissense.sh GRCh38.fa alphamissense.hg38.bcf
```
It took 3.5 min and 2.1 GB of memory and produced 71.7 M alleles in 466 MB. Upload it with datatype `bcf`.
SpliceAI needs no data file: its models and GENCODE annotation come with the tool. Its code (PolyForm Strict) and
models (CC BY-NC 4.0) are for non-commercial use; Illumina's precomputed scores need a BaseSpace account, so the
workflow scores the rare variants itself.

Recipe for the coding-region BED (Ensembl canonical transcripts; use the Ensembl release of the SnpEff database).
For a `chr`-named reference, prefix column 1 with `chr`:
```bash
curl -sL https://ftp.ensembl.org/pub/release-115/gtf/homo_sapiens/Homo_sapiens.GRCh38.115.gtf.gz | zcat |
  awk -F'\t' '$3=="CDS" && $9 ~ /tag "Ensembl_canonical"/ && $9 ~ /gene_biotype "protein_coding"/ {
    match($9, /gene_name "[^"]+"/); g = substr($9, RSTART+11, RLENGTH-12); print $1"\t"$4-1"\t"$5"\t"g }' |
  sort -k1,1 -k2,2n -u > canonical_cds.GRCh38.115.bed
```

The `bcftools norm -m -any -f` step is required for any population or ClinVar file: split multiallelic records and
left-align/trim indels against the same reference the reads are aligned to. The workflow normalises the calls, and
annotations are transferred only on an exact `CHROM/POS/REF/ALT` match. If a source keeps multiallelic or padded
records, common indels look absent and pass the rarity filter. In the HG001 test run, before normalising the
population file, homozygous deletions with gnomAD AF 0.94 were reported as rare loss-of-function variants.

The ClinVar residue table is built from the same ClinVar release as the ClinVar VCF (ClinVar is public domain):
```bash
curl -sLO https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/variant_summary.txt.gz
python3 data/build_clinvar_protein.py variant_summary.txt.gz clinvar_protein.tsv.gz
python3 data/build_clinvar_sites.py variant_summary.txt.gz clinvar_sites.tsv.gz
```
It keeps the GRCh38 single-nucleotide missense variants classified pathogenic/likely pathogenic or benign/likely
benign (219,540 in the November 2026 release, 49 s, 4.3 MB) with their residue on ClinVar's RefSeq transcript. Upload
it with datatype `tabular`. The HPO and ClinGen files are used as downloaded (HPO: free with attribution; ClinGen:
free to use with attribution).

The MANE summary is used as downloaded (`MANE.GRCh38.v1.5.summary.txt.gz`, 1.1 MB, public domain). The curated
gene-disease table merges ClinGen gene-disease validity, Gene2Phenotype (all panels) and Orphanet (CC BY 4.0):
```bash
curl -sL -o clingen_gene_validity.csv https://search.clinicalgenome.org/kb/gene-validity/download
curl -sLO https://ftp.ebi.ac.uk/pub/databases/gene2phenotype/G2P_data_downloads/2026_10_28/allG2P_2026-10-28.csv.gz
curl -sLO https://www.orphadata.com/data/xml/en_product6.xml
curl -sLO https://www.orphadata.com/data/xml/en_product9_ages.xml
python3 data/build_gene_disease.py clingen_gene_validity.csv allG2P_2026-10-28.csv.gz en_product6.xml \
    en_product9_ages.xml gene_disease.tsv
```
In November 2026: 15,530 associations of 5,272 genes (ClinGen 3,736, G2P 3,856, Orphanet 7,938), 1.3 s, 3.0 MB;
the file header records the SHA-256 of each source. `install.sh data` does both.

The ClinGen expert-panel files come from the CSpec registry (one JSON per criteria specification) and the Evidence
Repository:
```bash
curl -sL -o erepo.tsv "https://erepo.clinicalgenome.org/evrepo/api/classifications/all?format=tabbed"
python3 data/build_vcep.py --fetch cspec erepo.tsv vcep_rules.tsv erepo_variants.tsv
```
Of 214 specifications, 117 are released (129 genes). For each gene and criterion the rules table lists the strengths
the panel allows and, for BA1, BS1 and PM2, the allele-frequency cut-off taken from the panel's text: the first
number after a comparison ("≥0.001", "greater than 0.0163", "1.11 x 10<sup>-5</sup>"), never a bare number (those
are prevalences, penetrances, confidence levels). Cut-offs that contradict each other within a specification (BS1 ≥
BA1, PM2 ≥ BS1) are dropped: 8 in November 2026. The cut-offs of the 129 genes were checked by hand against the
panels' text. The Evidence Repository gave 13,385 classifications with a GRCh38 genomic HGVS name, which the report
matches with its own 3'-shifted names.

REVEL is joined to the AlphaMissense file with [`data/build_revel.sh`](data/build_revel.sh) (REVEL v1.3, Zenodo
7072866, free for non-commercial use); upload the result as the *Missense predictions* input:
```bash
build_revel.sh GRCh38.fa alphamissense.hg38.bcf missense_scores.hg38.bcf
```

The recurrent-artefact list is built from the called VCFs of earlier samples sequenced with the same kit, sequencer
and pipeline (the *Raw variant calls* of the FASTQ workflow), with the gnomAD extract above:
```bash
build_artefact_list.sh GRCh38.fa gnomad.v4.1.joint.targets.GRCh38.bcf artefacts.vcf.gz run*/calls.vcf.gz
```
Calls are normalised as in the workflow and must pass its default quality filter. An allele is listed when it is
called in at least 2 samples and in at least 10 % of them (`MIN_SAMPLES`, `MIN_FRACTION`) while its gnomAD AF and
FAF95 are below 0.1 % (`MAX_GNOMAD`) or absent: a real allele carried by one in ten unrelated people cannot be that
rare in gnomAD. Use unrelated individuals only; relatives and a cohort from one founder population share real rare
alleles. Rebuild the list as samples accumulate (three samples took 33 s and 51 MB) and upload it with datatype
`vcf_bgzip`.

Since release 0.41 the list also holds **noisy sites** (`<NOISY>` records with `END`, `NOISY_N` and
`NOISY_ALLELES`): stretches of at most 50 bp (`NOISY_SPAN`, calls at most 5 bp apart, `NOISY_GAP`) where at least 30 %
of the samples (`NOISY_FRACTION`, and at least `MIN_SAMPLES`) have a call of any quality, the calls carry at least 3
different alleles (`NOISY_ALLELES`) and their median QUAL is below 30 (`NOISY_QUAL`). These are unstable
homopolymers and repeats, where every sample gets a different low-quality insertion or deletion, so that no single
allele recurs and the allele list above misses them (MSH2's poly(A) at 2:47414419 in all 12 laboratory exomes of run
261008). The report marks a rare call inside a noisy site as a recurrent artefact and moves an ACMG secondary finding
there to *review*, to be confirmed (e.g. by Sanger) before it is reported.

**The QUAL bound is on DRAGEN's scale.** FreeBayes gives the same unstable-homopolymer calls QUAL 34-227 (MSH2's
poly(A) in run 261008), so a list built from FreeBayes calls, such as the FASTQ workflow's, misses such sites. Build
the noisy sites from DRAGEN (or another caller with DRAGEN-like QUAL) where you can. Two caller-independent rules can be
chosen with `NOISY_RULE`, but neither passed its test (section 7, *Noisy sites for any caller*):
- `repeat`: no QUAL bound; the site must overlap a reference homopolymer of >= 8 bp (`NOISY_HOMOPOLYMER`) or a tandem
  repeat spanning >= 12 bp (`NOISY_TANDEM`).
- `percentile`: the 10th percentile of the input calls' QUAL (`NOISY_PERCENTILE`).

The default stays `qual`.

## 3. Running

**v1 (FASTQ).** Upload the FASTQ files (`fastqsanger.gz`) and build a *List of Dataset Pairs*. Name each pair
with the sample ID: the element identifier becomes the read-group sample (`SM`) and the VCF sample name. Use
identifiers that end in a letter or digit other than `a f g q s t z` (e.g. `S01`, `NA12878`). The BWA wrapper
strips trailing characters from that set while removing `.gz`/`.fastq` suffixes, so `Patient_tag` would become
`Patient_`. One sample is simply a list with one pair. Samples are processed independently, and the result
collections are keyed by sample.

**Trios.** Run the FASTQ workflow on the parents' reads too (or call them with any caller), then run v2 on the
proband's VCF with the parents' *Raw variant calls* (or *Normalised variants*) and *Aligned reads (duplicates marked)* as the *Mother/Father* inputs and set *Affected
parents*. The FASTQ workflow passes the same inputs to its embedded v2 run.

**v2 (VCF).** Select a VCF/BCF, or select a list collection of VCFs to process a batch. Multi-sample VCFs work.
The tables show the genotype columns of the first sample (`GEN[0]`); change them to `GEN[*]` for all samples.

**Compute notes for v1.**
- BWA-MEM builds the GRCh38 index inside each mapping job: about 1 h and 5–6 GB RAM per sample. `run_fastq.py` avoids
  this when `install.sh bwa-index` has registered an index of the same FASTA: it runs a copy of the workflow whose
  *mapping* step uses that index (`--bwa-index`; an index of another FASTA or an outdated one is refused). When you
  start the workflow by hand, open the *mapping* step and switch *Reference genome* to the built-in index of exactly the
  FASTA you give as *Reference genome (FASTA)*.
- FreeBayes runs in parallel per chromosome using the job's `GALAXY_SLOTS`.

### Sequencing runs on the laboratory's data disk (DRAGEN output)

The sequencer's data disk (exFAT, label `data`) is mounted at `/home/mpiuser/data` and bound read-only at
`/data/seqruns` (both in `/etc/fstab`, `nofail`). Galaxy's `library_import_dir` is `/data/seqruns`, and
`allow_library_path_paste` is on (admins only). Each run folder holds the FASTQs and, for each sample, DRAGEN's
outputs: BAM with `.bai`, hard-filtered VCF and gVCF, SV VCF and QC metrics.

- **Reads (BAM).** An admin imports the BAMs into a Data Library *linked*, not copied (*Add datasets → from import
  directory*, "link to files"; or the fetch API with `link_data_only: true`).
  - A 13 GB BAM takes about 12 min, because Galaxy reads it once, and no space is used on the system disk.
  - Galaxy keeps no index for such a BAM, so the read-based tools (+galaxy1) use the `.bai` beside it, or index the
    BAM in the job if there is none.
  - DRAGEN BAMs name chromosomes `chr1`…`chrM` and carry the full hg38 analysis set (3,366 contigs: alternative
    haplotypes, decoys, HLA alleles); duplicates are marked, not removed, as in the workflow's own BAMs. Every
    read-based tool reads them as they are (README section 7, *Read-based tools on DRAGEN BAMs*): wes_mito (0.2.1),
    wes_yhaplo, wes_hla, wes_kir, wes_identity, wes_repeats, wes_smn, wes_hba, wes_cyp2d6, wes_paralog, wes_pms2,
    wes_strc, wes_ncf1 and wes_mosaic (0.3.0), with the workflow's Ensembl-named reference and BEDs.
  - **mosdepth** (a Tool Shed tool) matches region names literally: give it `chr`-named copies of the target and
    coding-exon BEDs (`awk 'BEGIN{OFS="\t"} {$1 = ($1 == "MT" ? "chrM" : "chr" $1); print}'`).
  - **Manta** needs a reference with every contig of the BAM: for DRAGEN hg38 BAMs that is the 1000 Genomes
    analysis set with decoys and HLA (`GRCh38_full_analysis_set_plus_decoy_hla.fa`, 3.3 GB; `install.sh data
    --dragen-reference`). Link it into a data library (*link to files*) rather than uploading a copy, and give it
    to wes_manta as the reference. wes_sv reads Manta's `chr` names as Ensembl names.
- **Variants (VCF).** The VCF workflow uses Ensembl names (`1`, `MT`), so rename DRAGEN's VCF and the kit's target
  BED first, keeping the primary chromosomes:
  ```
  bcftools view -r chr1,…,chrY,chrM 1.hard-filtered.vcf.gz | bcftools annotate --rename-chrs chr2ensembl.txt -Oz -o 1.vcf.gz
  ```
  Then drop the `##contig` lines of the other contigs (`bcftools reheader`). A sample of run 261008 (Twist Exome
  2.5) ran through the VCF workflow 0.29 with its linked BAM in Galaxy.
- **Copy numbers.** SMN1, alpha-globin and CYP2D6 copies need a kit reference built from at least 30 exomes of the
  same capture kit (sections 4j, 4o, 4p). Until a Twist Exome 2.5 reference exists, they are reported as not counted
  (CYP2D6 as uncalibrated).

**One command for a whole run: [`run_dragen.py`](run_dragen.py)** (release 0.39). It does all of the above for every
exome of a DRAGEN run folder. It runs on the Galaxy server as a Galaxy admin: the API key comes from
`~/.galaxy_admin_key` or `$GALAXY_API_KEY`. It needs the `install.sh` venv (BioBlend) and samtools, bcftools
(>= 1.17) and minimap2 on the PATH, and ExpansionHunter 5 (on the PATH, or `--expansionhunter PATH`, e.g. in the
Conda environment Galaxy made for `wes_repeats`; `install.sh system --conda` installs it).

```
~/wes-venv/bin/python run_dragen.py --run-dir /data/seqruns/<run>/Analysis/1/Data --name <run> \
    --kit-bed twist_exome_2.5.bed --kit-name "Twist Exome 2.5" \
    --reference-history "WES reference data release-2026-12-26" --reference-history "WES reference data release-2026-11" \
    --hs38dh /data/galaxy/wes-ref/hs38DH/GRCh38_full_analysis_set_plus_decoy_hla.fa \
    --prefix L --exclude 10 --work ~/runs/<run> [--phenotypes hpo.tsv] [--panel-dir DIR | --save-panel DIR]
```

It runs five steps; without arguments it runs all of them in order:

- `prepare`: finds the samples (`<id>/enrich_seq/<id>.bam` with `<id>.hard-filtered.vcf.gz`).
  - Renames each VCF to Ensembl names, keeps the primary chromosomes and their `##contig` lines, and renames its
    sample to `<prefix><id>`.
  - Writes the kit BED in Ensembl names, plus `chr`-named copies of it and of the coding exons for mosdepth.
  - Makes one Galaxy history per sample and links the BAMs and hs38DH into a data library.
- `reads`: the tools that need no laboratory reference:
  - mosdepth over the targets and over the coding exons;
  - `wes_mito`, `wes_yhaplo`, `wes_hla`, then `wes_kir`;
  - `wes_identity`;
  - `wes_manta` with hs38DH;
  - a first `wes_mei` pass.
- `panels`: the laboratory references, built on the server with the tools' own builders:
  - the seven kit references (`wes_cyp2d6`, `wes_smn`, `wes_hba`, `wes_paralog`, `wes_pms2`, `wes_strc`, `wes_ncf1`);
  - the SV and MEI kit references;
  - the repeat kit reference (`wes_repeats --build-reference`, from one ExpansionHunter run per exome, kept as
    `local/<sample>/expansionhunter.json`); panels of release 0.39 get it added when the step runs again;
  - the CNV panel (per-target depths);
  - the mosaic panel of normals: `wes_mosaic --all` scans, sites in >= 2 exomes, merged with the GIAB panel;
  - the recurrent-artefact list, counted with the run's quality filter.

  By default each sample gets panels built from the run's other exomes, leaving out `--exclude` samples
  (leave-one-out, as validated in section 7) and, with `--families FILE`, its relatives. Use `--save-panel DIR` to build the panels from all of the run's
  exomes, and `--panel-dir DIR` to use them for later runs of the same kit.
- `analyse`: the kit tools, `wes_sv`, `wes_cnv`, `wes_mosaic`, `wes_mei` and `wes_repeats` with those references
  (a `--panel-dir` without a repeat kit reference: `wes_repeats` without one), then the VCF
  workflow with every result. The workflow's reference data are found by dataset name in the `--reference-history`
  histories:
  - Each input has a list of names in order of preference: the name `install.sh upload` gives the file, then older
    names (for the missense scores `insilico_scores.hg38.bcf` with AlphaMissense, REVEL and CADD before
    `alphamissense.hg38.bcf`).
  - The first name found in any history is used; for that name, the histories are searched in the order given.
  - `--ref ROLE=NAME` overrides a name.
  - Each choice is logged in `WORK/references.tsv`.
- `collect`: waits for the reports and downloads each report (HTML), its findings (TSV) and the plain-language
  summary (text) into `WORK/results`, with the confirmation primers (`NAME.primers.tsv`, `NAME.primers.html`; since
  0.42) and the blood group table (`NAME.bloodgroups.tsv`; since 0.43).

Every Galaxy job and upload is recorded in `WORK/state.json`, so a step that stops can be run again: what is done
is skipped. `--samples` analyses only some samples. The quality filter is depth only, `FMT/DP >= 10`, because
DRAGEN's QUAL is not on FreeBayes' scale. Validation on run 261008: section 7, *One command for a DRAGEN run*.

### The same run from its FASTQ files (run_fastq.py, run_dragen.py --from-fastq)

[`run_fastq.py`](run_fastq.py) runs each exome of a run from its FASTQ files through the FASTQ workflow (BWA-MEM,
FreeBayes, the masked reference of section 7), one exome at a time. It needs the working directory of a
`run_dragen.py` run of the same sequencing run (`--lab-work`), for the other samples' genotype fingerprints and,
without `--panel-dir`, for the laboratory references.

```
~/wes-venv/bin/python run_fastq.py --fastq-dir /data/seqruns/<run>/Analysis/1/Data/fastq --name <run> \
    --lab-work ~/runs/<run> --work /data/mybook/scratch/<run>-fastq --galaxy-files /data/mybook/galaxy/datasets \
    --fasta /data/galaxy/wes-ref/current/GRCh38.ensembl115.primary_assembly.masked.fa \
    --reference-history "WES reference data release-2026-12-26" --reference-history "WES reference data release-2026-11" \
    [--wait] [--samples 10,12] [--panel-dir DIR]
```

- The FASTQ files are linked, not copied. The workflow keeps every intermediate (about three times the FASTQ size),
  so an exome starts only when the disk named by `--galaxy-files` has room (`--factor`, `--index-gb`, `--reserve-gb`;
  `--wait` waits for room instead of skipping), the trimmed reads and the first BAM are deleted once read, and a
  workflow is cancelled below `--stop-gb`.
- Reports, findings and summaries go to `WORK/results`, the time of every step to `WORK/<sample>.steps.tsv`.
- **Lost reads stop the run.** FastQC and fastp count the reads of the FASTQ files separately, and a run whose counts
  differ is cancelled. The reason: fastp 1.4.0 stops, without an error, where a block-gzipped file (as samtools and bgzip
  write) goes on as an ordinary gzip file; the reads after that point would be missing from every result. The
  laboratory's files are ordinary gzip throughout and were read in full (L10 and L12 counted directly).
- Several lanes of a sample have to be joined first: `cat` the R1 files, and the R2 files in the same order. Files made by
  the same program can be joined this way; for mixed ones, decompress and compress again (`zcat ... | bgzip`).

**Families.** `--families FILE` runs a child together with one or both parents (the table is tab-separated, "-" for a
parent who was not sequenced):

```
#child	mother	father	affected
L1	L2	L3	none
```

- The parents run first, both at a time when the disk has room. The child's run then gets their variant calls, aligned
  reads and CNV ratios as the *Mother/Father* inputs, and *Affected parents* from the last column (`unknown`, `none`,
  `mother`, `father` or `both`). Phenotype terms and panels come from `--phenotypes`, as for single exomes.
- Relatives are left out of each other's CNV panel, where a shared deletion would hide itself. The same holds for the
  artefact list: a rare disease variant both parents carry would count as a recurrent artefact in their child. Give the
  same file to `run_dragen.py --families`, so that the laboratory references are built without relatives; `run_fastq.py`
  leaves the artefact list out, with a warning, when it was built with a relative.
- `--drop-bam` keeps a parent's reads until every child of that parent is done.
- Who is whose parent has to be stated. The identity tool finds first-degree relatives in a run, but cannot tell a
  parent from a sibling, and the report warns when stated parents do not fit the child.

**A kit without a laboratory run.** Without `--lab-work`, `--kit-bed BED` (reference chromosome names) gives the targets
and `--cnv-panel DIR` the per-target depth (`<sample>.regions.bed`, mosdepth) of at least three other exomes of the kit.
The kit references stay empty: gene copies of SMN1, HBA, CYP2D6, STRC and others are then not reported or only in part.

**Laboratory references from the FASTQ runs.** The references of `run_dragen.py` come from DRAGEN BAMs and calls.
`run_dragen.py --from-fastq DIR` builds them from the `run_fastq.py` runs in `DIR` instead (several `--from-fastq`
directories may be given; a later one wins for a sample) and analyses those runs again with them:

```
~/wes-venv/bin/python run_dragen.py --from-fastq /data/mybook/scratch/<run>-fastq --name <run> \
    --kit-bed twist_exome_2.5.bed --kit-name "Twist Exome 2.5" --reference-history ... \
    --prefix L --exclude 10 --work /data/mybook/scratch/<run>-fastq-panels [--save-panel DIR]
```

- It takes each exome's duplicate-marked BAM, its VCF and the outputs of its read-based tools from the FASTQ run, so
  the `reads` step is not run again; only exomes whose run finished with no failed step are used.
- The reference is the masked FASTA the FASTQ runs used, and the artefact list is counted with the FASTQ workflow's
  own quality filter.
- `panels`, `analyse` and `collect` then run as for a DRAGEN run, leave-one-out by default.
- `--save-panel DIR` keeps panels built from all the exomes; `run_fastq.py --panel-dir DIR` uses them for later runs
  of the same kit.

**Tested, not adopted** (section 7, *Laboratory references from FASTQ runs*): they cut the false low-confidence CNVs
of a FASTQ run tenfold, but lost four high-confidence CNVs and missed MSH2's noisy poly(A) site, so a known artefact
came out as a reportable secondary finding. Without `--panel-dir`, `run_fastq.py` keeps the DRAGEN-based references;
for CNVs read the DRAGEN-based report.

## 4. Outputs

| Output | v1 | v2 | Content |
|---|:-:|:-:|---|
| `candidate_table` | ✔ | ✔ | **Prioritised candidates**, one row per variant: genotype, depth, allelic depths, gene, transcript, consequence, impact, HGVS c./p., LOF/NMD, gnomAD AF, ClinVar significance, review status and disease |
| `candidate_vcf` | ✔ | ✔ | The same candidates as a fully annotated VCF |
| `annotated_table` / `annotated_vcf` | ✔ | ✔ | All on-target, QC-passed variants with the same annotation, for browsing or for custom filters |
| `snpeff_summary`, `variant_stats` | ✔ | ✔ | SnpEff HTML summary and `bcftools stats` |
| `multiqc_report`, `multiqc_stats` | ✔ | | One report covering FastQC, fastp, Picard duplicates and HsMetrics, samtools, bcftools and SnpEff |
| `hs_metrics` | ✔ | | Capture QC: on-target rate, fold-80, `PCT_TARGET_BASES_20X` and others |
| `target_coverage_summary`, `target_coverage_thresholds` | ✔ | | mosdepth summary, and bases covered at 1/10/20/30/50× **per target**, for finding poorly covered exons |
| `deduplicated_bam`, `raw_vcf` | ✔ | | Alignments (duplicates marked) and unfiltered FreeBayes calls |
| `clinical_report` | ✔ | ✔ | **Human-readable HTML report** of the medically significant findings (section 4a), with the ranked candidate genes (section 4i) |
| `clinical_findings` | ✔ | ✔ | Every finding of the report as a table: category, gene, variant, genotype, depth, allele fraction, HGVS, gnomAD AF, ClinVar, QC flags, evidence |
| `plain_summary` | ✔ | ✔ | **What this exome shows, in plain language**: every result with a clinical or biological meaning in words, with its confidence and the confirmation it needs (section 4h; also section 14 of the report) |
| `confirmation_primers`, `primer_sheet` | ✔ | ✔ | **Sanger primer pairs** for every variant the report asks to confirm, checked for specificity in the whole genome, as a table and a printable sheet (section 4w) |
| `runs_of_homozygosity` | ✔ | ✔ | bcftools roh regions, autosomes 1-22 only (since 0.35.1: bcftools 1.24 crashed on the haploid chrX/chrY genotypes that DRAGEN and GATK write for males; ROH on X or Y in a male carries no meaning) |
| `coding_coverage_thresholds` | ✔ | | Bases covered at 1/10/20/30/50× per coding exon |
| `target_mean_depth` | ✔ | | Mean depth per target (mosdepth regions): the input of the CNV calls; collect these as the laboratory's CNV reference panel |
| `hla_types`, `hla_summary` | ✔ | | HLA class I and II alleles (two fields, quality, G-group equivalents), CPIC pharmacogenomic HLA alleles, HLA disease associations (section 4c) |
| `mito_calls`, `mito_summary` | ✔ | | mtDNA variants and heteroplasmy; the summary also holds the **mtDNA haplogroup** (HaploGrep3, section 4d) |
| `repeats_tsv`, `repeats_summary` | ✔ | | **Repeat expansions** at the disease repeats an exome can size, with those it cannot (section 4m) |
| `identity_summary`, `identity_fingerprint` | ✔ | | **DNA contamination**, duplicates and relatives among the laboratory's samples; the fingerprint to keep (section 4l) |
| `cyp2d6_summary`, `cyp2d6_sites` | ✔ | | **CYP2D6 copy number**: deletion (*5), duplications, *68 hybrid (section 4j) |
| `bloodgroup_summary`, `bloodgroup_systems` | ✔ | | **Blood groups**: ABO, RhD (with the RHD gene deletion), Rh C/c (from read depth) and E/e, Kell, Duffy, Kidd, S/s and the other ISBT systems predicted from the reads, with transfusion and pregnancy notes (section 4x) |
| `ancestry_summary` | ✔ | | **Genetic ancestry**: closest gnomAD v4.1 group and the shares of the eight groups (section 4y) |
| `traits_summary` | ✔ | | **Biological traits** and the changes blood gathers with age (section 4z) |
| `kir_genes`, `kir_summary` | ✔ | | **KIR genes**: presence, alleles (three digits), A/B genotype, centromeric/telomeric motifs, B-content group, KIR-HLA ligand pairs (section 4e) |
| `yhaplo_summary`, `yhaplo_lineage` | ✔ | | **Y-chromosome haplogroup** (Yleaf: YFull and ISOGG names, markers, QC) and the derived nodes from the root (section 4d) |
| `cnv_calls`, `cnv_targets`, `cnv_summary` | ✔ | | Copy-number calls (deletions, duplications with genes, confidence), per-target ratios (for plots and as a parent's input) and a JSON summary (noise, chromosome and arm dosage, sex chromosomes) |

## 4a. The clinical report

The report is produced by explicit, versioned rules from public knowledge bases; there is no statistical or
language model in it, so every statement can be traced to its source (ClinVar record and review status,
GenCC classification, gnomAD frequency, CPIC allele function). It is **decision support for a qualified
reviewer**: every finding that may be acted on must be confirmed by an orthogonal method in an accredited
laboratory.

| Section | Rule |
|---|---|
| Sample and data quality | Ts/Tv, het/hom, het allele-fraction distribution (contamination hint), genetic sex from chrX heterozygosity and chrY coverage, target coverage at 10/20/30×; with `wes_mito` 0.2 and `wes_yhaplo`, the mtDNA (maternal) and Y (paternal) haplogroups, and a warning when a Y haplogroup is called in a genetically female sample or none in a male |
| Diagnostic findings | ClinVar pathogenic/likely pathogenic (not conflicting) **and** a genotype that fits the gene's mode of inheritance in GenCC: one allele for dominant genes, hemizygous for X-linked genes in males, two alleles for recessive genes. Genes with both dominant and recessive disorders, X-linked heterozygous females and genes without a GenCC entry go to a *review* table. A gene's mode of inheritance is the set of GenCC modes, less a minority mode that has neither a Strong/Definitive submission nor two submitters at Moderate or above when another mode has a Strong/Definitive one (since 0.41: one Ambry Moderate AD entry made NARS2 "dominant"); an Orphanet entry for a group of diseases with several modes does not count as evidence for one of them (since 0.74, section 7); X-linked genes are never counted as dominant |
| ClinVar conflicts that lean pathogenic (since 0.62) | ClinVar lists the variant as conflicting, more submissions say pathogenic or likely pathogenic than uncertain, none says benign or likely benign, and the gnomAD frequency is below the cut-off: own table with the counts and the genotype's fit, TSV category `clinvar_leans_pathogenic`, a line in the plain-language summary. Never a diagnostic finding, no ACMG points, not in the gene ranking (section 7) |
| Candidate variants | Not classified in ClinVar (or VUS/conflicting), gnomAD frequency below the cut-off (default 1 %), in a GenCC gene: predicted loss-of-function; missense with AlphaMissense (and REVEL, when the predictions file has it) ≥ 0.906 (PP3_Moderate or stronger); missense at a residue with a pathogenic ClinVar missense variant (PS1/PM5); predicted splice-altering outside the canonical sites (SpliceAI ≥ 0.5, or ≥ 0.2 in genes matching the HPO terms); missense/in-frame variants in genes matching the HPO terms. An automated ACMG/AMP class (next row), inheritance fit (incl. compound heterozygotes, phased from the reads where possible) and ranking by phenotype match, disease-level phenotype match and evidence |
| Phenotype match by disease | With HPO terms: for every gene with a finding, the HPO-annotated disease that explains the largest share of the patient's terms, each term weighted by its information content; which terms it explains and which it does not, with the disease's onset, course and inheritance |
| Automated ACMG/AMP class | For every candidate and de novo variant, and beside the ClinVar class of every P/LP finding (flagged when the automated class is benign): the evidence codes a VCF supports, combined by the Bayesian point system (Tavtigian et al. 2018, 2020; Supporting 1, Moderate 2, Strong 4, Very strong 8 points; pathogenic ≥ 10, likely pathogenic 6–9, uncertain 0–5, likely benign −1 to −6, benign ≤ −7; BA1 alone is benign). **PVS1** by the ClinGen SVI decision tree as far as SnpEff supports it, on the principal transcript (the longest protein the variant hits; SnpEff lists minor isoforms first) (nonsense/frameshift before the penultimate exon or SnpEff-predicted NMD, canonical splice site outside UTR introns, exon loss: Very strong; NMD-escaping truncation removing > 10 % of the protein: Strong, else Moderate; start loss: Moderate), only where loss of function is a disease mechanism. **PM2_Supporting**, **BA1** (> 5 %, except the ClinGen BA1 exception list), **BS1** (above the rare-variant cut-off; 0.1 % for genes with only dominant disorders), **BS2_Supporting** (≥ 2 gnomAD homozygotes, recessive-only autosomal gene). **PS1**, **PM5** and **PM1** (Moderate, Supporting where the gene's expert panel allows no more; ≥ 3 pathogenic and no benign ClinVar missense variants at other residues within 5; PM1 + PP3 ≤ 4 points) from the ClinVar residue table. **PM4** (in-frame indel or stop loss outside a repeat; with the residue table an in-frame indel only where the affected residues do not tolerate change, mean AlphaMissense ≥ 0.4) / **BP3** (in a repeat). **PP2** (missense in a gene with ≥ 3 P/LP ClinVar missense variants that make up ≥ 40 % of its classified ones; without the residue table, missense Z > 3.09). **PP3/BP4** (AlphaMissense, SpliceAI; calibrated strengths) and **BP7** (synonymous, SpliceAI ≤ 0.1). With HPO terms matching the gene: **PP4**, **PM3** (ClinGen SVI points: in trans, phase unknown or homozygous with a ClinVar P/LP variant) and **PS2/PM6** (trio). Not used: functional data, case counts, segregation, VCEP gene-specific rules, literature. A draft for the analyst, validated against ClinVar in section 7 |
| Gene knowledge | Next to every gene: GenCC diseases, GenCC disputed/refuted/no-known-relationship assertions, ClinGen haploinsufficiency and triplosensitivity, and (HPO) onset, course and inheritance of its diseases |
| Transcripts and names (with *MANE transcripts*) | Every variant is named and classified on the MANE Select transcript of its gene (MANE Plus Clinical where that is the only MANE transcript hit, or where the variant does little on Select and more on Plus Clinical, such as in an exon only Plus Clinical has; the variant is then flagged with its effect on Select), with the paired RefSeq `NM_`/`NP_` name (identical sequence, so the same c./p. numbering; flagged if SnpEff's transcript version differs) and the genomic name on the RefSeq chromosome (`NC_…:g.`, indels 3'-shifted on the reference as HGVS requires). A variant that truncates only a non-MANE isoform is flagged and gets no PVS1 |
| Disease context (with the *Curated gene-disease table*) | For every gene with a finding, each disease that ClinGen, Gene2Phenotype or Orphanet links to it: MONDO/ORPHA id, the curators' validity, inheritance, disease mechanism (loss/gain of function, dominant negative), onset, the patient's HPO terms annotated to that disease, and whether the patient's genotype fits that disease's inheritance (zygosity, sex, a second allele and its phase). Curated inheritance adds to GenCC's; where the curated diseases name only gain-of-function or dominant-negative mechanisms, loss of function gets no PVS1 |
| ClinGen expert-panel rules (with *ClinGen expert-panel rules (VCEP)*) | For the 129 genes with a released ClinGen VCEP specification: the panel's allele-frequency cut-offs replace the default BA1/BS1/PM2 rules, codes the panel does not use for the gene are removed (e.g. PVS1 for gain-of-function genes, PP2) and codes stronger than the panel allows are reduced; the automated class says what the panel's rules changed. With *ClinGen expert-panel classifications (ERepo)*, the panel's own classification of the variant and its met criteria are shown next to ClinVar |
| Age of the knowledge | With *Knowledge release (MANIFEST.tsv)*: source and date of every knowledge file (section 13), ClinVar's date in the TSV, and a warning, also in the plain-language summary, when ClinVar is old or its files are of different dates |
| Input provenance | SHA-256 of every input file and a fingerprint over the script and all inputs and parameters, in the report and the TSV (`report_meta` row `fingerprint`): two reports with the same fingerprint were made from the same data by the same rules. The report prints cleanly to PDF (A4, page numbers) from the browser |
| ACMG SF v3.3 | 84 genes (v3.2 plus ABCD1, CYP27A1, PLN; Genet Med 2025;27:101454); biallelic only for MUTYH, ATP7B, BTD, GAA, RPE65, CYP27A1; ABCD1 hemizygous, homozygous or two heterozygous variants (not a single heterozygous variant in a female); HFE p.Cys282Tyr homozygotes only; TTN truncating only. Rare loss-of-function variants not in ClinVar are listed as *review* |
| Carrier status | One P/LP allele in a recessive gene; two P/LP variants shown by the parents or the reads to be in cis count as one allele. A ClinVar P/LP allele with a second allele in the same recessive gene that only the automated rules rate P/LP (not in ClinVar), not shown to be in cis, is not listed as a carrier but for review as **possibly two disease-causing alleles** (report 0.35.0). **The other copy of these genes** (report 0.61.0): beside every single pathogenic recessive allele, the gene's other rare variants that could affect the protein and the share of its coding bases read fewer than 20 times |
| Trio (with the parents' calls) | Parental origin of every finding (inherited from the mother or father, both parents, de novo, possibly de novo, only one parent for a homozygote); compound heterozygotes phased by origin first, then from the reads; a dominant candidate inherited from a parent marked unaffected does not fit the inheritance; a **de novo table**: rare (gnomAD < 0.01 %) protein-altering or splice-altering variants of good quality absent from both parents' calls, confirmed in both parents' reads (≥ 15 reads, ≤ 1 alt read) or marked *possibly de novo*; three or more parent-absent changes within 10 bp (reads of a paralogous copy) and heterozygous calls without reference reads (repeat or complex loci the parents' calls write differently) stay *possibly de novo* without de novo points; a confirmed de novo variant with an alt fraction well below 0.5 (binomial p < 0.001) is noted as possibly post-zygotic (mosaic); PS2_Moderate (confirmed) / PM6_Supporting (assumed) in phenotype-matched genes after the ClinGen SVI de novo points; a **parentage check** on common SNVs (each parent must carry the proband's homozygous alleles), which withholds PS2/PM6 and puts a warning over the de novo table when it fails |
| Copy-number variants (with the CNV calls) | Deletions and duplications from target read depth (`wes_cnv`), **high confidence** with ≥ 3 targets, mostly outside segmental duplications, not seen in the panel and log10 Bayes factor ≥ 5. Each CNV gets its genes (coding exons covered / of the gene), ClinGen dosage and GenCC diseases, and the ACMG/ClinGen CNV points read depth can support (Riggs et al. 2020): **2A** all coding exons of a ClinGen haploinsufficient (loss) or triplosensitive (gain) gene, or ≥ 80 % of a ClinGen HI/TS-3 region (+1.0); **2E** part of a haploinsufficient gene (+0.45); **2I** intragenic duplication in a haploinsufficient gene (+0.45); **2H** LOEUF < 0.35 (+0.15); **2F** inside a ClinGen population region with dosage sensitivity unlikely (−1.0); **3B/3C** 25/35 genes for losses, 35/50 for gains (+0.45/+0.9); **5A** de novo (+0.15, +0.45 with a phenotype match); **5B** inherited from an unaffected parent (−0.3); ≥ 0.99 pathogenic, 0.90–0.98 likely pathogenic. Inheritance fit: heterozygous loss of a dominant gene where loss of function causes disease; homozygous loss in a recessive gene, hemizygous on a male X; a heterozygous deletion in a recessive gene plus a P/LP or candidate small variant (compound heterozygote; the small variant is hemizygous, so in trans, when it lies inside the deletion and looks homozygous); a carrier otherwise; duplication of a triplosensitive dominant gene. The parents' read depth decides inherited (2 consecutive targets shifted by ≥ 0.2, or the mean by ≥ 0.25) vs de novo (both parents normal, and a strong call: log10 BF ≥ 10, ≥ 5 targets). Immunoglobulin and T-cell receptor loci are marked low confidence (somatic V(D)J deletions in blood and cell lines). **Chromosome dosage**: median ratio per chromosome and per chromosome arm (a whole chromosome deviating by ≥ 0.024, an arm by ≥ 0.0273, or by 4 × the exome's own spread of medians where larger; ≥ 1.35 trisomy, below it a mosaic gain in the share of cells it implies or a large duplication, and the losses likewise; since 0.45.0 arm changes and the share of cells, section 7) and the sex-chromosome complement (XX, XY, XXY, 45,X, XXX, XYY), named (Down, Edwards, Patau, Klinefelter, Turner syndromes) |
| Pharmacogenomics | CYP2C19, CYP2C9, VKORC1, CYP4F2, SLCO1B1, DPYD, TPMT, NUDT15, CYP3A5, CYP2B6, UGT1A1 at fixed GRCh38 positions (checked against ClinVar and the reference). A missing variant counts as the reference allele only with ≥ 15 reads at the position (BAM in v1); otherwise the gene is *indeterminate*. CPIC phenotypes, ClinVar drug-response variants (≥ 1 star). Next to it, the PharmCAT 3.4.0 diplotypes and phenotypes (all defining positions of each star allele, with the positions missing from the VCF listed); PharmCAT's own HTML report carries the CPIC, DPWG and FDA recommendations |
| Risk alleles | Factor V Leiden, prothrombin G20210A, HFE p.Cys282Tyr/p.His63Asp, APOE (flagged: disclose only with counselling and consent), ClinVar risk/association variants (≥ 1 star) |
| Runs of homozygosity and uniparental disomy | Total length of runs ≥ 1 Mb (consanguinity), runs concentrated on one chromosome, homozygous findings inside runs. With both parents: **uniparental disomy** (whole chromosome or segment, maternal or paternal, isodisomy or heterodisomy) from common SNVs where the proband lacks one parent's alleles, with the imprinting disorder (chromosomes 6, 7, 11, 14, 15, 16, 20), a CNV deletion that would explain it, and homozygous findings that only one parent carries. The **parent of origin** of a chromosome gain and of the X chromosomes in a sex-chromosome aneuploidy appears beside the chromosome dosage (section 4) |
| Mitochondrial DNA (with the *Mitochondrial calls/summary* of `wes_mito`) | Homoplasmic (≥ 90 % of ≥ 5 reads) and heteroplasmic (≥ 10 % of ≥ 20 reads, ≥ 3 reads) mtDNA variants from the exome's off-target chrM reads: chrM coverage and the heteroplasmy detectable at the median depth; ClinVar pathogenic/likely pathogenic variants with their level; rare tRNA variants predicted pathogenic by MitoTIP or PON-mt-tRNA; gnomAD v3.1 homoplasmic/heteroplasmic frequencies; MT-RNR1 m.1555A>G, m.1494C>T, m.1095T>C for aminoglycosides (CPIC), with the read depth so that *not carried* is told apart from *not covered*; a mixture check (heteroplasmy at ≥ 3 common variants of other haplogroups: contamination or nuclear mitochondrial segments); with `wes_mito` 0.2 the haplogroup with its quality, coverage, the next best haplogroups, the expected variants not found and the private variants |
| HLA (with the *HLA summary* of `wes_hla`), in the pharmacogenomics section | The two alleles of HLA-A, -B, -C, -DRB1, -DRB3/4/5, -DQA1, -DQB1, -DPA1, -DPB1 with confidence; the CPIC pharmacogenomic alleles HLA-B\*57:01 (abacavir), HLA-B\*15:02 (carbamazepine, oxcarbazepine, phenytoin), HLA-A\*31:01 (carbamazepine), HLA-B\*58:01 (allopurinol); disease associations HLA-B\*27, HLA-B\*51, HLA-DQB1\*06:02 and the celiac-disease heterodimers DQ2.5/DQ2.2/DQ8 (their absence makes celiac disease very unlikely). With the *HLA outside calls*, PharmCAT adds the CPIC/DPWG/FDA recommendations for these drugs |
| Gene panels (with the *PanelApp snapshot*) | The applied panels (version, signed-off version, green/amber/red gene counts) and how many of their green genes reach 95 % of coding bases at 20× (the genes below listed); the findings in panel genes; every variant marked *panel: green / amber / red* or *not in panel*, and a `panel` column in the findings TSV; with *restrict*, diagnostic, candidate and de novo findings only in green or amber panel genes (the genes left out are named; secondary findings, carrier status and PGx are not restricted); with HPO terms, suggested panels (section 4f) |
| Blood groups (with the *Blood groups* summary of `wes_bloodgroup`), in section 8 | ABO, RhD (RHD copies), Rh C/c and E/e, Kell, Duffy, Kidd and S/s with their alleles and notes, the clinical notes (RhD negative or variant, c negative, K positive, Duffy-null, Kidd-null), the other systems with a null or weak allele; one statement in the plain-language summary |
| Genetic ancestry (with the summary of `wes_ancestry`), in section 1 | Closest gnomAD group, shares with standard errors; similarity to reference groups, not ethnicity |
| Biological traits (with the summary of `wes_traits`), in section 8 | Thirteen traits with the result, its meaning, the evidence, genotypes and source; age: not determinable, with the age-related blood changes found or not |
| KIR (with the *KIR summary* of `wes_kir`), in section 8 | The KIR genes present and absent, alleles at three digits, the A/B genotype, centromeric/telomeric motifs and the B-content group (Cooley et al. 2010: Best / Better / Neutral, for unrelated-donor selection in acute myeloid leukaemia), and the KIR-HLA ligand pairs (KIR2DL1-C2, KIR2DL2/3-C1, KIR3DL1-Bw4, KIR2DS1-C2, KIR3DS1-Bw4-80I) with the ligand groups that `wes_hla` 0.2 reads from each HLA-A/B/C allele's exon 2 |
| Changes since the previous report | With the findings TSV of an earlier report of the same sample (*Previous report: findings (TSV)*): the results that are **new**, **changed** or **no longer reported**, matched by variant, by gene for gene-level results (pharmacogenomics, APOE) and by ≥ 50 % reciprocal overlap for CNVs and UPD. Each change shows what both reports said and the evidence that differs: category, ClinVar classification and review status, automated ACMG class, genotype, gnomAD frequency, QC flags, or a variant no longer called. Results and findings to review (diagnostic, secondary findings, de novo, UPD, pathogenic CNVs; candidates, carrier status, pharmacogenomics) come first, other listed variants after. The TSV records the report version and the HPO, GenCC, ClinGen and SnpEff releases (`report_meta` rows), shown beside the previous report's. A **same-person check**: if < 65 % of the previous report's listed variants have the same genotype in the current calls, the section warns that the previous report is probably of another sample |
| Coverage | Per-gene coding coverage at 10/20×; clinically relevant genes below 95 % at 20× are listed, because a negative result there is not reliable. **Known disease variants in the reads that were not called** (report 0.63.0; with the aligned reads): exact ClinVar changes that a few reads show, as hints to confirm (section 7). **Known disease variants this exome could not read** (report 0.62.0; with the aligned reads and the table): how many ClinVar P/LP variants lie at positions with fewer than 10 usable reads, by gene, with the best established ones |
| Limits | Lists what an exome pipeline cannot detect (small CNVs, SVs, repeat expansions, mtDNA deletions, CYP2D6, HLA, pseudogene regions, mosaicism…) |

**Population frequency.** Every frequency rule (BA1 > 5 %, BS1 above the cut-off, PM2_supporting below 0.01 %
for dominant and 0.1 % for recessive genes, "too common for a penetrant disorder", the candidate cut-off) uses the
higher of the overall gnomAD AF and the highest group filtering AF (FAF95: the lower 95 % confidence bound of the AF
in the most frequent non-bottlenecked group; Whiffin et al. 2017). The FAF stops a variant that is rare overall but
common in one ancestry group from passing as rare, and the overall AF still catches founder variants of the
Ashkenazi or Finnish groups, which FAF excludes. A homozygous candidate in a recessive gene seen homozygous in two or
more gnomAD individuals does not count as fitting the inheritance. Frequencies from sites that failed gnomAD's own
filters, or whose exome and genome frequencies disagree (p < 10⁻⁴), are flagged.

**In-silico predictors.** Following ClinGen SVI, one calibrated tool per mechanism, chosen in advance:

| Evidence | Tool | Rule (strength) |
|---|---|---|
| Missense PP3 | AlphaMissense | ≥ 0.792 Supporting, ≥ 0.906 Moderate, ≥ 0.990 Strong (Bergquist et al., Genet Med 2025; the 0.972–0.989 "+3" interval is reported as Moderate) |
| Missense BP4 | AlphaMissense | ≤ 0.169 Supporting, ≤ 0.099 Moderate, only if SpliceAI ≤ 0.1 or unscored |
| Splicing PP3 / BP4 | SpliceAI 1.3.1, raw, max delta, ±50 bp | ≥ 0.2 PP3, ≤ 0.1 BP4, Supporting only, outside the canonical ±1,2 positions (those go to PVS1; Walker et al., AJHG 2023) |

**Other automated evidence.**

| Evidence | Source | Rule |
|---|---|---|
| PVS1 (applicability) | GenCC, ClinGen dosage, gnomAD LOEUF | Loss of function is a disease mechanism if the gene is recessive or X-linked, has ClinGen haploinsufficiency score 3 or 2, or has LOEUF < 0.6 unless ClinGen scores haploinsufficiency unlikely (40) (Abou Tayoun et al. 2018; Riggs et al. 2020). Full strength only where the gene's disease is established; two levels lower where the evidence is moderate or unclassified, none where it is weak (since 0.75, section 7) |
| PS1 | ClinVar residue table | Same amino-acid change, by a different nucleotide change, pathogenic/likely pathogenic with ≥ 1 star, and SpliceAI < 0.2 for this variant |
| PM5 | ClinVar residue table | A different missense change at the same residue pathogenic/likely pathogenic with ≥ 1 star; PM5_Strong when at least two different ones are (then no PM1; Moderate beside PS1; only where the gene's expert panel allows Strong for missense variants) |
| (shown, not scored) | ClinVar residue table | Pathogenic and benign missense variants within ±5 residues; the same change classified benign |

Residues are compared only where the reference amino acid of SnpEff's transcript and ClinVar's RefSeq transcript
agree (98.7 % of HG001's missense variants at a ClinVar residue). A gene-specific PM1 hotspot needs a VCEP
definition, so the ClinVar density is only displayed.

**Read-backed phase.** With the BAM, two heterozygous variants in a recessive gene are phased from the reads or read
pairs that cover both (within 1 kb, MAPQ ≥ 20, duplicates excluded, ≥ 4 informative reads with ≥ 90 % agreeing).
Variants in *cis* are one allele: the patient is a carrier, not affected. Otherwise the phase is reported as unknown
and parental testing decides.

The missense and splicing PP3 are never summed (the stronger one is used), and PP3 is not combined with PVS1.
AlphaMissense's own "likely pathogenic" cut-off (0.564) is inside the calibrated indeterminate range, so it is
not used. Variant-specific VCEP rules (ClinGen CSpec) override these defaults and are not applied automatically.

Each reported variant carries QC flags: low depth, allele imbalance, low QUAL, indel, homopolymer or tandem
repeat context (from the reference), difficult/polymorphic region (HLA, KIR, mucins), segmental duplication / pseudogene genes, recurrent artefact of the laboratory. A call is marked **low confidence** when it has a het alt fraction < 0.25, QUAL < 30, an indel in a homopolymer or tandem repeat of ≥ 8, lies in a paralogous/hypervariable gene, or is on the laboratory's recurrent-artefact list (an allele listed there, or, since 0.41, a rare call inside one of its noisy sites; an ACMG secondary finding there goes to *review*, to be confirmed by an independent method); low-confidence findings stay listed, after the confident ones. In the GIAB validation below every false-positive finding was low confidence and no confirmed finding was.

Intermediate datasets are hidden in the history. Use *show hidden* to inspect them.

## 4b. Couple carrier screening

The **Couple carrier screening** tool (`tools/wes_couple`) compares the *Clinical findings (table)* of two partners'
reports (report 0.13.0 or later, which records the genetic sex) for reproductive risk:

| Result | Rule |
|---|---|
| Both partners carriers | A pathogenic or likely pathogenic allele in the same autosomal recessive gene in each: 1 in 4 risk per pregnancy (1 in 2 when a partner already has two alleles) |
| X-linked | The female partner carries one: 1 in 2 sons affected, 1 in 2 daughters carriers; a hemizygous male partner passes it to all daughters |
| One partner a carrier | The other partner's residual chance of being an undetected carrier: the gene's carrier frequency (gnomAD v4.1, in that partner's own ancestry group when the report knows it, otherwise in the most affected group; section 4aa) × the share of carriers an exome misses (default 10 %), and the couple's risk (× 1/4); genes with a carrier frequency ≥ 1/200 (ACMG 2021 tier 3) are marked |
| Treatable | The condition is on the US newborn screening panel (RUSP), or ClinGen's pediatric actionability curation scores the effectiveness of intervention 2 or 3 of 3 |

Carrier alleles are ClinVar pathogenic/likely pathogenic (not conflicting, not labelled low penetrance or risk factor)
or the report's automated P/LP class, plus high-confidence CNV deletions of a recessive gene. Low-confidence calls
are kept and marked *confirm*: dropping them would hide carriers in paralogous genes such as HBA2, VWF, CHEK2 and NEB.
Since 0.4.0 (release 0.63) an allele that ClinVar lists as conflicting but most laboratories call pathogenic (the report's
`clinvar_leans_pathogenic` rows, report 0.56.0 or later) counts too, marked *confirm*: a couple risk that rests on it is listed *to confirm before
counselling* (TSV `both_carriers_confirm`, `x_linked_confirm`), never as a firm risk, and it does not change a risk that is firm without it.
The genes come from the **carrier gene table**, built with [`data/build_carrier_genes.py`](data/build_carrier_genes.py)
(`install.sh data` builds it): 3,025 recessive or X-linked genes (ClinGen, G2P and Orphanet, moderate or stronger),
each with its carrier frequency computed from the ClinVar P/LP alleles (≥ 1 star) and their gnomAD v4.1 frequencies
(overall, in each gnomAD ancestry group and in the most affected one), RUSP and ClinGen pediatric actionability. Alleles
at gnomAD-filtered sites, alleles labelled low penetrance or risk factor (HFE p.Cys282Tyr, SERPINA1 S and Z), and
alleles above 2 % without an expert-panel or practice-guideline classification (CFTR poly-T 5T) are not counted; the
CFTR estimate still includes other TG/T-tract alleles and is high (5.8 % overall). 292 genes reach 1/200 in some
group, 44 are newborn-screened and 56 have a pediatric actionability curation.

**Spinal muscular atrophy and alpha-thalassaemia (wes_couple 0.2.0).** The couple screen also reads each report's
SMN1 copies (wes_smn, section 4o) and alpha-globin gene count (wes_hba, section 4p). Each partner's copies are split
into the two chromosomes they can pass on, and the child's chance of each combination is counted:

| Gene | How the copies are split | Couple results |
|---|---|---|
| SMN1 | 0 → 0+0, 1 → 1+0, 2 → 1+1, 3 → 2+1 (a '2+0' silent carrier looks like 1+1) | Risk of SMA (no SMN1 in the child): 1 in 4 when both have one copy. One carrier with a partner of two copies: the partner's residual carrier chance from Sugarman et al. 2012 (table 3, 68,471 people), 1 in 130 (African American) to 1 in 834 (Caucasian); three or more copies, about 1 in 4,200 to 1 in 5,600 |
| HBA1 + HBA2 | 4 → aa/aa, 3 → -a/aa, 2 → --/aa if HBQ1 is deleted too (cis), otherwise -a/-a, 1 → --/-a, 5 → aaa/aa | Risk of Hb Bart's hydrops fetalis (no alpha gene in the child) and of HbH disease (one gene). Where a partner's two genes were read as -a/-a and a cis --/aa would raise the risk, the couple is listed *to confirm* (gap-PCR or MLPA) |

Where a report did not count these genes (no kit reference, too few reads), the couple screen says so and asks for a
dedicated test when the other partner is a carrier. Validation: section 7.

Not detected by the couple screen, and listed in the report: FMR1 repeats (fragile X), CYP21A2 and other
pseudogene-rich genes, deep-intronic variants, SMN1 '2+0' carriers.

## 4c. HLA typing

The **HLA typing** tool (`tools/wes_hla`, in the FASTQ workflow) types the HLA genes from the exome reads with
[T1K](https://github.com/mourisl/T1K) 1.0.10 (Song et al., Genome Research 2023; MIT) against the IPD-IMGT/HLA
database. In each job it builds T1K's allele reference from `hla.dat` (about 15 s) and the positions of the HLA genes
on GRCh38 (Ensembl 115, named like the BAM's chromosomes); T1K takes the reads aligned to the HLA genes and the
unmapped reads and picks the two alleles per gene that explain them best.

| Output | Content |
|---|---|
| *HLA types* | Per classical gene the two alleles at two-field (protein) resolution, T1K's quality (0-60), the equally good candidates, and a confidence: **high**, **low** (quality < 20, or candidates that differ in the antigen-recognition exons) or **none** (not typed) |
| *HLA summary* (JSON) | The same for the report's pharmacogenomics section, with the associations |
| *HLA outside calls (PharmCAT)* | HLA-A and HLA-B diplotypes of high confidence, for PharmCAT's outside-call input |

**G groups.** An exome sequences the exons that define two-field alleles: exons 2-3 of class I and exon 2 of class II
(the antigen-recognition site). Alleles with identical sequence there form a *G group* and cannot be told apart by
exome reads (nor by the clinical typing of most laboratories). When T1K's candidates all share these exons, the call
is the lowest-numbered expressed allele of the group and the others are listed; null and other expression-variant
alleles (suffix N, L, S, Q) are called only when no expressed allele fits. Candidates that differ in these exons make
the call low confidence.

**PharmCAT.** PharmCAT's pipeline command has no outside-call option, so with outside calls the `pharmcat_pgx` tool
re-runs PharmCAT's phenotyper and reporter on the preprocessed VCF with the HLA-A/B diplotypes. PharmCAT then lists
the CPIC, DPWG and FDA recommendations for abacavir, allopurinol, carbamazepine, oxcarbazepine, phenytoin and
fosphenytoin in its own report.

## 4d. mtDNA and Y haplogroups

Two tools of the FASTQ workflow assign the maternal and paternal lineages from the exome reads. The report shows them
with the genetic sex (section 1) and the mtDNA details in its mitochondrial section. Haplogroups describe one maternal
and one paternal line only, not a person's ancestry; the report uses them for sample checks, not for interpretation.

* **mtDNA** (`wes_mito` 0.2.0): the majority allele of every chrM position with ≥ 5 reads is classified by
  [HaploGrep3](https://github.com/genepi/haplogrep3) 3.2.2 (MIT) against PhyloTree 17 Forensic Update 1.2.
  Exomes cover the mtDNA unevenly (from under 5 % to 100 % in the panels of section 7), so HaploGrep3 receives the
  covered ranges in its HSD format: an uncovered position is unknown, not the reference base (a VCF would make it the
  rCRS base and pull the call towards H2a2a1). HaploGrep3's quality counts the covered positions only, so the
  confidence also needs coverage: **high** = ≥ 40 % of the mtDNA covered and quality ≥ 0.9, **medium** = quality
  0.8-0.9, **low** otherwise (the 40 % was set on one half of the 1000 Genomes panel, section 7). The summary lists the
  best three haplogroups, the expected variants not found and the private variants (hotspots marked).
* **Y** (`wes_yhaplo` 0.1.0): [Yleaf](https://github.com/genid/Yleaf) 4.1.7 (GPL-3.0) piles up the reads at the
  SNPs of the YFull tree (v14) and walks the tree to the most derived haplogroup with support (≥ 10 reads, ≥ 90 % of
  them derived), and gives the legacy ISOGG name. A sample is typed only when the Y/X ratio of mapped reads is ≥ 0.05
  (about 0.01 in female exomes, from reads mismapped to Y; 0.18-0.29 in the GIAB male exomes). Exome calls are often **less
  resolved** than a genome's: a paragroup such as `I1*` means that none of the subclades had enough reads.

| Output | Content |
|---|---|
| *Mitochondrial summary* (`haplogroup`) | Haplogroup, quality, confidence, covered positions, next best haplogroups, expected variants not found, private variants |
| *Y haplogroup summary* (JSON) | Y/X read ratio, YFull haplogroup and markers, ISOGG name, informative markers, Yleaf QC scores, confidence, lineage |
| *Y haplogroup lineage* | The derived nodes from the root to the call, with one marker each |

## 4e. KIR genes

The **KIR** tool (`tools/wes_kir`, in the FASTQ workflow) types the 17 killer-cell immunoglobulin-like receptor genes
from the exome reads with T1K 1.0.10 (its `kir-wes` preset) against the IPD-KIR database. In each job it builds T1K's
allele reference from `kir.dat` (about 2 s), takes the reads of the KIR region (chromosome 19, 54.6-55.0 Mb) and the
unmapped reads, and assigns them to the alleles of all KIR genes. A KIR haplotype carries 4 to 14 genes and the
reference genome only one haplotype, so the reads of the other genes map to their paralogues or stay unmapped.

* **Gene content**: a gene is present when its best allele reaches the minimum T1K quality and an abundance of a
  minimum fraction of the framework genes' mean (KIR3DL3, KIR3DP1, KIR2DL4, KIR3DL2, present on nearly every
  haplotype); both cut-offs were set on half of a 1000 Genomes panel and checked on the other half (section 7).
  Copy number is not determined; alleles are given at three digits (protein).
* **Genotype**: AA (only the genes of the A haplotype) or Bx; centromeric (KIR2DL3 = A; KIR2DL2, KIR2DS2 = B) and
  telomeric (KIR3DL1, KIR2DS4 = A; KIR3DS1, KIR2DS1 = B) motifs from the gene content; the **B-content group** of
  Cooley et al. (Blood 2010): Best = Cen-B/B, Better = two or more B motifs, Neutral otherwise.
* **KIR-HLA ligands**: with the HLA summary, the pairs of an inhibitory or activating KIR with its HLA ligand.
  `wes_hla` 0.2.0 reads the ligand group of each HLA-A, -B and -C allele from its exon 2: HLA-C residue 80 (Asn = C1,
  Lys = C2); HLA-A/B residues 82-83 (Leu-Arg = Bw4, with residue 80 Ile or Thr; Arg-Gly = Bw6); HLA-B\*46/B\*73
  (Val76, Asn80) = C1. On 28 well-known alleles the rule gave the published group for all 28.

| Output | Content |
|---|---|
| *KIR genes* | The 17 genes: present, alleles, T1K quality, abundance relative to the framework genes, note |
| *KIR summary* (JSON) | The same, the genotype, motifs, B-content group and the KIR-HLA ligand pairs, for the report |

## 4f. Gene panels

Clinical laboratories usually analyse an exome through a virtual gene panel chosen for the referral. The report can
apply the panels of [Genomics England PanelApp](https://panelapp.genomicsengland.co.uk) and
[PanelApp Australia](https://panelapp-aus.org) from a snapshot kept on the server (`panelapp_panels.tsv`): the
data stage reads each public panel once (panel numbers only, about 20 min at one request per second, which PanelApp
asks for) and `update.sh` refreshes it with the other sources. The snapshot keeps the panel, its version and test
codes, and each gene with its rating and mode of inheritance; phenotype text is left out (part of it comes from
OMIM). PanelApp's terms allow non-commercial use with acknowledgement.

* **Applying panels**: *Panels to apply* takes test codes where PanelApp lists them (`R169` selects the Genomics
  England panels that list it), `ge:ID` / `au:ID`, or an exact panel or disorder name (e.g. *Early onset or
  syndromic epilepsy*). Every variant in the report shows the gene's rating; the *Gene panels* section
  gives the coverage of each panel's green genes (from the coding-exon coverage) and the findings in panel genes.
* **Scope**: *flag* (default) keeps all findings and marks them; *restrict* lists diagnostic, candidate and de novo
  findings only in green or amber panel genes, as a panel test would, and names the genes that were left out.
* **Suggestions**: with the patient's HPO terms the report lists the five panels whose best green gene explains the
  largest share of the phenotype (terms weighted by information content, as for the disease match; ties broken by
  the sum over their green genes). Superpanels (PanelApp type *Super Panel*, or more than 1,000 green genes, such as
  Paediatric disorders or Mendeliome) would always rank first and are not suggested, nor are screening and research
  lists; all can still be applied. Suggestions do not change the analysis.

## 4g. Mosaic variants

The **mosaic** tool (`tools/wes_mosaic`, in the FASTQ workflow) looks for SNVs carried by only a fraction of the
cells, which the germline caller (FreeBayes, diploid) reports as reference or drops on quality. It piles up the reads
of the coding exons (bcftools mpileup, mapping and base quality ≥ 20, per chromosome in parallel) and calls an
allele at 1–25 % with ≥ 6 reads on both strands that a binomial test (error 0.2 %, p ≤ 1e-6) separates from
sequencing errors. It drops alleles that are germline calls of the sample, common in gnomAD (AF ≥ 0.001), in a
homopolymer of ≥ 6 bases, in a segmental duplication, or at a site of the **panel of normals**: the sites where
candidates recur in the laboratory's own exomes, built with [`data/build_mosaic_pon.py`](data/build_mosaic_pon.py)
from `wes_mosaic --all` scans of a few unrelated exomes of the same kit (optional input *Mosaic panel of normals*).
For the laboratory's Twist exomes the panel holds the sites with candidates in at least 2 of its 11 unrelated exomes
plus the GIAB panel (50,025 sites); it cut the calls of a held-out exome 2-5 fold against the GIAB panel alone and
lost no variant found in read mixtures (section 7). The BAM may name chromosomes `chr1`/`chrM` (DRAGEN) or `1`/`MT`:
the tool reads it under its own names and reports Ensembl names. bcftools links OpenBLAS, which starts one thread per
core in every process although mosaic calling uses none of it; the tool sets `OPENBLAS_NUM_THREADS=1`, without which
several scans in parallel reached the host's limit of 4,096 processes per user.
Since 0.3.0 each call also carries its ClinVar classification and review status at the same allele and its
AlphaMissense and REVEL scores (optional inputs *ClinVar* and *Missense scores*, the workflow's own files).
The report lists the calls after the candidate variants with the allele fraction detectable at the sample's depth.
Since report 0.46.0 it works out each call's effect on the MANE Select transcript of its gene (synonymous, missense
with the amino-acid change, stop gained or lost, start lost, splice donor, acceptor or region, UTR, intron;
[`effect.py`](tools/wes_clinical_report/effect.py), section 7), and orders the calls:
1. pathogenic or likely pathogenic in ClinVar;
2. loss of function (stop gained, start lost, splice donor or acceptor);
3. other protein changes;
4. the rest;
within each, disease genes come first and clustered calls last. Only calls in disease genes that change the protein or
a splice site, or are pathogenic in ClinVar, become findings and reach the plain-language summary, with their effect.
Every call needs confirmation by an orthogonal method.

| Output | Content |
|---|---|
| *Mosaic calls* | Position, gene, depth, alternative reads by strand, allele fraction, error probability, gnomAD frequency, sequence context, notes; ClinVar classification and review status, AlphaMissense, REVEL (0.3.0) |
| *Mosaic summary* (JSON) | Candidates, calls, what each filter removed, settings, allele fraction detectable at the median depth |

## 4h. Plain-language summary

The report ends with **what this exome shows, in plain language** (section 14), also written as a text file
(`plain_summary`). It turns every finding row of the report into a sentence, with the confidence of the result and
the confirmation it needs, under these headings:

| Heading | What it states |
|---|---|
| About this test | Sample, genetic sex, coverage, quality warnings, the phenotype terms and gene panels used, the parents' data |
| Possible explanation of the condition | Diagnostic and review variants, de novo variants, candidates (the automated likely pathogenic/pathogenic ones first, the rest counted), the best-matching diseases, CNVs, chromosome number, uniparental disomy, mtDNA variants, mosaic variants; or that none was found, and why that does not rule out a genetic cause |
| Findings unrelated to the reason for testing | ACMG secondary findings (to report only with the person's opt-in) |
| Carrier status | Recessive carrier results and what they mean for children |
| Medicines | Non-standard pharmacogenomic genotypes with the affected drugs, PharmCAT diplotypes, HLA drug alleles, MT-RNR1, what was not assessed |
| Risk alleles and associations | Risk alleles, HLA disease associations, ClinVar associations (counted), runs of homozygosity and what their total suggests |
| Immune genes and ancestral lines | HLA types, KIR genotype, mtDNA and Y haplogroups |
| What this test could not see | Analyses without input in this run, the kinds of change an exome misses, clinically relevant genes with poor coverage, changes since a previous report |

A variant found by several analyses (for example a diagnostic variant that is also de novo and on the ACMG list) is
described once and referred to afterwards. The **APOE genotype is not stated**: the summary says it was determined
and that it is disclosed only after counselling and consent (it is in section 8). Long lists (candidates, de novo
and mosaic variants) state the first five and count the rest. The report checks its own summary: the TSV records in
`report_meta` / `plain_summary` how many finding rows the summary states and lists any category it does not, and
any finding statement without a row behind it (both empty by design; `tests/test_clinical_report.py` fails
otherwise). The wording is fixed text from rules, not a language model.

## 4i. Ranked candidate genes

Right after the summary, the report ranks every gene with a diagnostic, review, candidate, de novo, carrier or
secondary-finding variant: **most likely diagnoses**. Each variant gets a probability of pathogenicity from its ACMG
points, by the Bayesian framework the point system rests on (Tavtigian et al. 2018/2020: odds 350^(points/8),
prior 0.1), or from its ClinVar class where that is higher (pathogenic 0.99, likely pathogenic 0.90). A gene's
variant score is its best variant (for a recessive gene with two heterozygous variants, the geometric mean of the
two), multiplied by 0.3 when the genotype does not fit the gene's inheritance. Since report 0.35.0 a
low-confidence call (section 4a: QUAL < 30, alt fraction < 0.25, an indel in a repeat, a paralogous gene or a
recurrent artefact) counts its probability times 0.3, and the table says so. The gene score is
log(variant score) + 4 × log(phenotype match + 0.05), where the phenotype match is the share of the patient's
phenotype information that the gene's best disease explains; without HPO terms the ranking uses the variants alone.
The weights (`RANK` in the script) were chosen on half of the diseases of published patients (section 7). The table
shows the first 10 genes; the TSV has all of them (category `ranked_gene`), and the plain-language summary names
the first three.

Since release 0.21 a gene counts as a disease gene for the candidates when GenCC, the ACMG SF list, the curated
gene-disease table **or the HPO annotations** (an OMIM or Orphanet disease) link it to a disease; its inheritance
comes from the HPO disease when GenCC and the curated table give none. Genes described after GenCC's last curation
were missed before (73 of the 773 diseases of the benchmark).

## 4j. CYP2D6 copy number

The **CYP2D6** tool (`tools/wes_cyp2d6`, in the FASTQ workflow) counts the copies of CYP2D6: a deletion of the whole
gene (*5), duplications (*1x2, *2x2, *4x2 ...) and the *68 hybrid (CYP2D6 exon 1 on a CYP2D7 body, usually *68+*4).
CYP2D6 and its pseudogene CYP2D7 are about 97 % identical and many exome reads there have mapping quality 0, so the
tool reads the BAM itself with all mapping qualities. At 117 sites where the genes differ (the paralogous sites of
Cyrius, Illumina, Apache-2.0) it counts the reads of each gene at both genes' positions, so that a read counts for
the gene it came from wherever the aligner placed it. Exome baits prefer CYP2D6 over CYP2D7 fragments, so the
CYP2D6/CYP2D7 read odds are compared with a **kit reference**: the median odds at each site, and the median
CYP2D6 + CYP2D7 exon depth against the coding exons of chr22:40.7-43.5 Mb, of the laboratory's exomes of the same
capture kit (assumed two copies of each gene; the median tolerates the minority with other copy numbers). Build it
once, from at least 15 exomes of that kit (30 or more is slightly better; a reference that mixes kits fails,
section 7):

```
python3 tools/wes_cyp2d6/wes_cyp2d6.py --build-reference cyp2d6_kit.tsv exome1.bam exome2.bam ...
```

and give it to the FASTQ workflow (input *CYP2D6 kit reference*). The copies are the mean of the read-odds and the
depth estimates, a *68 is inferred where exon 1 carries more CYP2D6 than the gene body, and the cut-offs between
copy numbers were set on half of a 1000 Genomes panel. Without the kit reference the call is marked uncalibrated
and the report does not state a copy number. The report (section 7) states the copies and what they mean for the
metaboliser status (no copy: poor metaboliser; one: intermediate or poor; three or more: possibly ultrarapid),
with the CPIC drugs; star alleles defined by small variants (*4, *10, *41 ...) are not determined.

| Output | Content |
|---|---|
| *CYP2D6 copy number* (JSON) | Copies, estimate, read-odds and depth estimates, *68 hybrid count, per-region copies, sites used |
| *CYP2D6 paralogous sites* | Reads of each gene at each site, CYP2D6 fraction, copies |

## 4k. Literature

With the two PubTator3 tables (`data/build_pubtator.py`; `install.sh data` builds them and `update.sh` refreshes them
monthly), each reported variant shows the number of articles that mention it and links to the three newest
(PubMed IDs), and each ranked gene the number of articles that mention the gene and the diseases the literature most
often relates to it. A variant is matched by its rsID (as PubTator3's tmVar3 normalised the mention) and by its gene
with the protein or cDNA change (tmVar3's one-letter form: p.V600E, p.Q435X, p.Q414VfsX25). The tables are built
from the bulk files of PubTator3 (NCBI, public domain): variant mentions (tmVar3), gene mentions (GNorm2) and
gene-disease relations (BioREx), with the disease names of MeSH 2025 (NLM; for newer MeSH IDs the most frequent
mention); only the counts and the ten newest
PMIDs are kept (variants about 20 MB, genes 0.7 MB); articles that mention more than 500 variants (catalogues)
are not counted. Nothing is queried at run time. An article is context, not evidence:
the report does not use it for the ACMG classification or the ranking.

## 4l. Sample identity and contamination

The **identity** tool (`tools/wes_identity`, in the FASTQ workflow) reads the sample at 5,341 common coding SNVs
(`tools/wes_identity/data/identity_sites.tsv`: gnomAD v4.1 allele frequency 0.2-0.8, PASS, autosomal, in canonical
coding exons, outside segmental duplications, at least 100 kb apart) and gives:

* the **DNA contamination**: the share of reads from another person, by maximum likelihood (at each site the
  sample's and the contaminant's genotypes are hidden, each with its Hardy-Weinberg prior from the gnomAD frequency;
  VerifyBamID's model without ancestry). From 2 % the report warns that allele fractions, heterozygous calls and
  mosaic variants are unreliable;
* a **genotype fingerprint** (TSV), and the **kinship** with the fingerprints of other samples given (input
  *Fingerprints of other samples*, a list of this tool's fingerprint outputs from the laboratory's runs): KING-robust
  kinship over the sites both called, about 0.5 for the same person (duplicate or sample swap), 0.25 for
  first-degree relatives. Keep each sample's fingerprint; giving the earlier ones with every run checks each new
  sample against all of them.

The report states the contamination and any duplicate or relative in section 1 and in the plain-language summary;
the trio's parentage check (parents' VCFs) stays as before. Time: 2 s per exome (pileup of the sites), 16 MB.

## 4m. Repeat expansions

The **repeat** tool (`tools/wes_repeats`, in the FASTQ workflow) sizes the disease repeats with ExpansionHunter 5
(Illumina, Apache-2.0): the 86 repeats as gnomAD v3.1.3 defines them (`data/repeat_catalog.grch38.json`; gnomAD
published their genotypes for 18,511 genomes, CC0), with the normal and pathogenic ranges of STRchive (Dashnow lab,
MIT) where STRchive defines the repeat over the same region (both ends within 6 bp). `data/build_repeat_loci.py`
builds the two data files; `tools/wes_repeats/data/repeat_loci.tsv` states each repeat's status (section 7):

* **screened** (19): ARX (PRTS), ATN1, ATXN1, ATXN2, COMP, DMPK, FOXL2, HOXD13, HTT, JPH3, NAXE,
  NUTM2B-AS1, PPP2R2B, TBP, TBX1, THAP11, ZFHX3, ZIC2, ZIC3. Each genotype is *normal*, a *possible expansion* (an
  allele above the normal maximum or gnomAD's 99.5th percentile, whichever is higher, so that at most 0.5 % of
  healthy alleles are flagged) or in the *pathogenic range*;
* **sizes only** (20, among them AR, ATXN3, ATXN7, CACNA1A, PABPN1, SOX3, NOTCH2NLC): sized reliably, without a
  classification (the ranges do not fit the counts or simulated expansions were missed);
* **not assessable** (49, among them FMR1, C9orf72, FXN, RFC1, CNBP, NOP56's large expansions): an exome does not
  cover the repeat; the report names them so that a negative result is not read as an exclusion.

Reads entirely inside a repeat mean an allele longer than the reads, whose size is an estimate. A possible
expansion needs a targeted test (repeat-primed PCR); a normal result does not exclude a long expansion. The report
shows the table and a box for any possible expansion; the plain-language summary states it. Time: about 2.5 s and
55 MB per exome (IDT exomes in the FASTQ workflow), 6-23 s and 165-210 MB on a laboratory DRAGEN exome.

**Kit reference** (release 0.40, optional; input *Repeat kit reference (wes_repeats)* of the FASTQ workflow,
`run_dragen.py` builds it per sample). At some repeats a kit's reads carry noise longer than the normal size in
every exome: at ARX's second alanine repeat (normal 12 units) 10-21 % of the reads of 11 of the laboratory's 12
DRAGEN exomes are longer than 14 units, and ExpansionHunter called an allele in the pathogenic range from that noise
in 2 of them (the hand run of release 0.37 had another). A true expansion gives no
more reads than that noise: the simulated ones that were flagged had 1-50 % of their reads above the flagged size,
and those longer than a read were often supported by only 1-3 reads. Read counts therefore cannot tell them apart; the kit's own exomes can. Built once from at least 3
exomes of the same kit and pipeline:

```
python3 tools/wes_repeats/wes_repeats.py --build-reference repeat_kit.tsv --reference ref.fa L1.bam L2.bam ...
```

it records, per screened repeat, the per mille of each exome's reads (spanning, flanking and in-repeat) above the
size flagged. Where the median exome has 50 per mille or more (the weakest tenth of simulated true expansions,
section 7), the repeat is reported as *kit background*: not classified, with the kit's noise in the note and the
advice to test by repeat-primed PCR if an expansion is suspected; the report's limitations and the plain-language
summary name it among the expansions not detected. With the GIAB IDT exomes no repeat is kit background; with the
laboratory's Twist DRAGEN exomes only ARX is. `--eh-json` keeps ExpansionHunter's result, which `--build-reference`
also takes in place of a BAM (each exome sized once for many leave-one-out references).

| Output | Content |
|---|---|
| *Repeat sizes* | Per repeat: gene, disease, inheritance, status, genotype and confidence interval, ranges, result, reads (spanning, flanking, in repeat), per mille of reads above the size flagged (the sample's and the kit's median) |
| *Repeat summary* (JSON) | Sex used, repeats assessed and called, possible expansions, repeats in the pathogenic range, kit background, repeats not assessable |

## 4n. Tissue expression

The ranked candidate genes (section 4i) show each gene's expression in the organs of the patient's phenotype:
GTEx v10 median TPM (GTEx Portal, open access), the highest of each organ's tissues (`data/build_expression.py`
builds `gene_organ_expression.tsv.gz`; `install.sh data` downloads the 9 MB median file). The organs come from the
patient's HPO terms: `hpo_organs.tsv` maps every term under an organ system of `hp.obo` to GTEx organs (nervous
system to brain and nerve, cardiovascular to heart and artery, musculature to skeletal muscle, and so on); eye,
ear, skeleton, growth and other systems GTEx does not sample give no organ, and the column then shows the gene's
highest organ. Below 1 TPM a gene is marked **low**, and the plain-language summary says so for the first three
genes, adding that this does not exclude it: GTEx samples adult tissues, and a gene active only during development
can still cause the condition. Expression is context and does not change the rank: as a ranking penalty it did
not help (section 7).

## 4o. SMN1 and SMN2 copy number (spinal muscular atrophy)

The **SMN** tool (`tools/wes_smn`, in the FASTQ workflow) counts the copies of SMN1 and SMN2. No SMN1 (both
chromosomes without it, usually by deletion of exon 7) causes most spinal muscular atrophy (SMA); one SMN1 copy makes
a carrier (about 1 in 40-60 people). The genes differ at c.840C>T in exon 7 (SMN1 C, SMN2 T) and a few nearby bases
(SMNCopyNumberCaller, Illumina, Apache-2.0: `tools/wes_smn/data/smn_sites.tsv`, built with `data/build_smn_data.py`).
Many reads there have mapping quality 0, so the tool counts every read at both genes' positions: the SMN1 share of
the reads at c.840 needs no calibration, and a share near 0 means no SMN1 whatever the depth. The total copies come
from the depth of SMN exon 7 (both genes) against the coding exons of chr5 outside the SMA region, compared with a
**kit reference** built once from at least 30 of the laboratory's exomes of the same capture kit (most people have
two SMN1 copies, so each reference exome gives the depth of one copy as its depth times its SMN1 share over 2; the
median over the exomes tolerates the others):

```
python3 tools/wes_smn/wes_smn.py --build-reference smn_kit.tsv exome1.bam exome2.bam ...
```

Give it to the FASTQ workflow (input *SMN kit reference*). Copies are stated only with at least 100 reads at c.840:
with fewer, one copy (carrier) cannot be told from two reliably (section 7), so the report says the copies were not
called and only the absence of SMN1 is reported. Without the kit reference, too, only the absence of SMN1 is
reported. The report shows the result in section 6 (carrier status), with an alert box when no SMN1 is found, and
the plain-language summary states it (no SMN1: consistent with SMA; one: carrier; two or more: not a carrier of an
SMN1 deletion). Not detected: an SMN1 duplicated on one chromosome with none on the other ("2+0", a silent carrier,
seen as two copies) and SMN1 point mutations other than c.840 (those are in the variant calls). Confirm by MLPA or
qPCR.

| Output | Content |
|---|---|
| *SMN1/SMN2 copy number* (JSON) | SMN1 and SMN2 copies, estimates, SMN1 share and reads at c.840, the call |
| *SMN1/SMN2 sites* | Reads of each gene at each differing site |

## 4p. Alpha-globin genes (alpha-thalassaemia)

The **alpha-globin** tool (`tools/wes_hba`, in the FASTQ workflow) counts the HBA2 and HBA1 genes. Most people have
four, two on each chromosome 16. The common deletions remove one gene (-α3.7, -α4.2: a silent carrier, three genes)
or both genes of one chromosome (--SEA, --MED, --FIL and others: two genes in cis); two genes can also be missing one
on each chromosome (-α/-α, trans). One gene left is HbH disease; none is Hb Bart's hydrops fetalis. Two cis carriers
can have a child with Hb Bart's, which is why couple screening asks for these deletions. Five genes (a triplication,
ααα/αα) make a beta-thalassaemia worse. The variant caller sees none of this: the two genes are near identical, and
their reads often have mapping quality 0.

The tool counts every read (no duplicates, secondary or failed reads) over the coding exons of both genes together,
against coding exons of chromosome 16 at 0.2-1.5 Mb (GC-rich like the cluster, outside segmental duplications;
`tools/wes_hba/data`, built with `data/build_hba_data.py`). The result is compared with a **kit reference**, built once
from at least 30 of the laboratory's exomes of the same capture kit. Most people have four genes, so the median over
those exomes gives the depth of one gene per exon:

```
python3 tools/wes_hba/wes_hba.py --build-reference hba_kit.tsv exome1.bam exome2.bam ...
```

Give it to the FASTQ workflow (input *Alpha-globin kit reference*). No genes are counted, and the report says why,
in three cases: without the kit reference; with fewer than 600 reads over the HBA exons (estimates run low below that,
section 7); and with an estimate between 5.25 and 5.45 (between four and five genes). The exons are pooled (the sum
of their depth ratios over the sum of the kit's ratios per copy). HBQ1, next to HBA1, is deleted by --SEA and --MED
but not by -α/-α: with two alpha genes, one HBQ1 copy points to the cis form. Without it, the report says that cis
and trans cannot be told apart. The report shows the count in section 6 (carrier status), with an alert box for one
or no gene. The plain-language summary states it: trait, silent carrier, or no deletion; each comes with what it
means for children and the advice to confirm by gap-PCR or MLPA. Not detected: point variants (e.g. Hb Constant
Spring, in the variant calls) and deletions of the HS-40 enhancer alone.

| Output | Content |
|---|---|
| *Alpha-globin gene copies* (JSON) | alpha-gene count and estimate, HBQ1/HBM/HBZ estimates, reads over the HBA exons, the call |
| *Alpha-globin exon depths* | Each exon's depth ratio, the kit's ratio per copy and the copies |

## 4q. CYP21A2 and GBA1: disease alleles copied from the pseudogene

CYP21A2 (21-hydroxylase; congenital adrenal hyperplasia) and its pseudogene CYP21A1P are about 98 % identical, and
so are GBA1 (Gaucher disease; one copy raises the risk of Parkinson disease) and GBAP1. Most CYP21A2 disease alleles
are pieces of the pseudogene copied into the gene (gene conversions: c.293-13C>G, p.Ile173Asn, the exon 6 cluster,
p.Val282Leu, p.Gln319Ter, p.Arg357Trp ...) or a CYP21A1P/CYP21A2 fusion gene (the "30-kb deletion"); GBA1 has
recombinant alleles such as p.Leu483Pro (the old L444P). Their reads look like the pseudogene's, are placed there or
get mapping quality 0, and the variant caller misses them.

The **pseudogene alleles** tool (`tools/wes_paralog`, in the FASTQ workflow) works on the aligned reads:
- **Sites** (`data/paralog_sites.tsv`, built with `build_sites.py` from GRCh38 and ClinVar): every place where gene and
  pseudogene differ (32 for CYP21A2, 98 for GBA1), and which of them carry a ClinVar pathogenic allele that is the
  pseudogene's sequence (11 and 12).
- **Counts.** At each site the read pairs whose sequence between the site's identical anchor bases is the gene's
  (healthy) or the pseudogene's are counted, wherever the aligner put them and at any mapping quality (no duplicate,
  secondary or failed reads). A third sequence (a common variant) counts as healthy.
- **Healthy copies at a disease site**, the mean of two estimates. *Share*: 2 × the site's healthy share / the
  person's median share over all the gene's sites / the kit's usual ratio of the two at that site (capture favours one
  copy at some sites); a conversion halves it. *Depth*: the healthy read pairs / the median depth of control exons
  (coding exons of the same chromosome outside segmental duplications) / the kit's depth per healthy copy; it also
  drops when a gene copy is deleted. Two is normal, one a carrier, none affected; neighbouring sites down together
  point to a fusion, a long conversion or a deletion.

It needs a **kit reference**, built once from at least 20 of the laboratory's exomes of the same capture kit:

```
python3 tools/wes_paralog/wes_paralog.py --build-reference paralog_kit.tsv exome1.bam exome2.bam ...
```

Give it to the FASTQ workflow (input *Paralog kit reference*); the VCF workflow takes the tool's JSON (input
*Pseudogene-derived alleles*). A disease site is assessed only with at least 40 read pairs and a kit value for it.
The report shows the result in section 6 (carrier status), with an alert box when both chromosomes are affected, and
the plain-language summary states it with its low confidence and the confirmation needed (long-range PCR with
sequencing; MLPA for CYP21A2 deletions and fusions). **Not detected:** which chromosome carries what when two sites
are down (the parents tell); a disease allele on a chromosome that also carries a healthy duplicated copy (harmless,
but looks like a carrier); disease sites with fewer than 40 read pairs (most CYP21A2 promoter sites in most kits);
PMS2 exons 11-15 (section 4r). This is a **screen**: held out, it found about half of simulated one-copy CYP21A2
conversions, 70 % of GBA1 ones and a third of deletions and fusions (section 7), so "none found" does not rule a
carrier out.

| Output | Content |
|---|---|
| *Pseudogene-derived alleles* (JSON) | per gene: the status, sites assessed, the disease alleles found with their healthy-copy estimates |
| *Pseudogene-derived allele sites* | every site: healthy, pseudogene and other read pairs, the healthy share, the estimates |

## 4r. PMS2 exons 11-15, read together with PMS2CL

PMS2 (Lynch syndrome; on the ACMG secondary-finding list) has a copy of its last 19 kb, PMS2CL, 0.7 Mb away on
chromosome 7 (inverted; 98 % identical, 99-100 % in exons 12-15). Most exome reads of exons 12-15 get mapping
quality 0 or are placed on PMS2CL, so the workflow's variant caller (FreeBayes, mapping quality >= 30) misses
variants there, and puts some PMS2CL variants on PMS2.

The **PMS2 exons 11-15** tool (`tools/wes_pms2`, in the FASTQ workflow) works on the aligned reads:
- **Pooling.** Every read of both loci (all mapping qualities; no duplicate, secondary, supplementary or failed reads)
  is realigned with minimap2 to the PMS2 block alone (`data/pms2_block.fa`, GRCh38 chr7:5,970,001-5,990,000), so the
  reads of the four copies (PMS2 and PMS2CL, both chromosomes) pile up on PMS2's coordinates. Bases of quality >= 20
  and indels (left-aligned) are counted per read pair over the coding exons 11-15 +- 20 bp. The 267 places where
  PMS2CL's own sequence differs (`data/pms2_psv.tsv`, built with `build_data.py`; 28 of them in the targets, all but
  two in exon 11) are not variants.
- **Variants.** A variant of one copy is in about a quarter of the read pairs; it is called at >= 10 % of the pairs
  and >= 2 pairs, and annotated with ClinVar. **Which copy carries it is not known**: the share of its reads the
  aligner had placed on PMS2 is shown as a hint only. Variants seen in >= 5 % of the kit's exomes are marked common
  (mostly PMS2CL polymorphisms).
- **Exon copies** (with a kit reference): read pairs per exon / the median depth of control exons / the kit's value,
  x 4, summed over runs of neighbouring exons (15; 14-15; ...; 11-15). The run lowest against the kit's spread is
  called lost when it is below 3.4 copies and at least 3.5 of the kit's robust standard deviations below 4: an exon
  lost on one chromosome of PMS2 (Lynch syndrome) or of PMS2CL (harmless), not told apart.

The kit reference is built once from at least 20 of the laboratory's exomes of the same capture kit:

```
python3 tools/wes_pms2/wes_pms2.py --build-reference pms2_kit.tsv exome1.bam exome2.bam ...
```

Give it to the FASTQ workflow (input *PMS2 kit reference*); the VCF workflow takes the tool's JSON (input *PMS2
exons 11-15*). Without a kit reference, or with fewer than 20 exomes in it, only variants are called; the report
says exon losses were not assessed. The report shows the result in section 5 (secondary findings): a table of the
variants with their ClinVar class, an alert box for a ClinVar pathogenic one and a warning box for an exon loss. The
plain-language summary states it with low confidence and the confirmation needed (long-range PCR of PMS2 with
sequencing; MLPA for exon deletions), to be reported only if the person opted in to secondary findings. **Not
detected:** which copy carries a variant; gene conversions that copy PMS2CL sequence into PMS2 (they look like
PMS2CL's own sequence); exons 1-10 (the workflow's variant calls); low-level mosaic variants. Held out it found every
real variant of the four copies and nearly all simulated one-copy SNVs, but only two thirds of simulated losses of
exon 15 alone (section 7): it is a **screen**.

| Output | Content |
|---|---|
| *PMS2 exons 11-15* (JSON) | the status, the variants (pairs, allele fraction, share placed on PMS2, ClinVar, kit frequency), exon copies, exon losses, settings |
| *PMS2 exons 11-15 calls* | one row per variant |

## 4s. STRC copy number (hearing loss DFNB16), read together with STRCP1

STRC (stereocilin) and its neighbour CATSPER2 lie in a 60-kb block that a pseudogene copy (STRCP1 and CATSPER2P1)
repeats 90 kb away on chromosome 15, in the same orientation and 99-100 % identical in most coding exons.
Recombination between the two copies deletes STRC, often with CATSPER2. Biallelic loss of STRC is, after GJB2, the
commonest genetic cause of mild-to-moderate hearing loss; losing CATSPER2 as well (deafness-infertility syndrome)
adds male infertility. Most exome reads there get mapping quality 0, so neither the variant caller nor the
read-depth CNV calling sees these deletions.

The **STRC copy number** tool (`tools/wes_strc`, in the FASTQ workflow) works on the aligned reads:
- **Pooling.** Every read of both copies (all mapping qualities; no duplicate, secondary, supplementary or failed
  reads) is realigned with minimap2 to the gene block alone (`data/strc_block.fa`, GRCh38 chr15:43,590,001-43,650,000).
- **Differing sites.** At each single base in the coding exons +- 20 bp where the pseudogene's reference sequence
  differs (`data/strc_psv.tsv`, built with `build_data.py`: 37 in STRC, mostly exons 23-26; 51 in CATSPER2) the read
  pairs with the gene's base and with the pseudogene's are counted.
- **Gene copies** (with a kit reference): 2 x the gene-base read pairs / the median depth of control exons / the
  kit's value. A deletion of one copy and a conversion of one copy to the pseudogene's sequence both halve it. A gene
  is called with one copy below 1.6, none below 0.5, three or more above 2.5, and needs at least 20 read pairs at its
  differing sites. Three or more usually means the pseudogene carries the gene's sequence at these sites (13 of 462
  assembly haplotypes): not a loss.

It needs a **kit reference**, built once from at least 20 of the laboratory's exomes of the same capture kit:

```
python3 tools/wes_strc/wes_strc.py --build-reference strc_kit.tsv exome1.bam exome2.bam ...
```

Give it to the FASTQ workflow (input *STRC kit reference*); the VCF workflow takes the tool's JSON (input *STRC copy
number*). Without a kit reference, or with fewer than 20 exomes in it, no copies are called (the read counts are
still given) and the report says so. The report shows the result in section 6 (carrier status) with an alert box when
no STRC copy is found, and the plain-language summary states it with its confidence and the confirmation needed
(MLPA or quantitative PCR). **Not detected:** STRC point variants and small indels (the variant calls, which miss
many in these exons); which chromosome carries a deletion; a deletion on one chromosome with an extra gene-like copy
on the other (looks like two copies).

| Output | Content |
|---|---|
| *STRC copy number* (JSON) | per gene: read pairs, gene-base share, the depth, share, mean and total estimates, the call and its status |
| *STRC differing sites* | every differing site: gene, exon, gene-base, pseudogene-base and other read pairs |

## 4t. NCF1 c.75_76delGT (chronic granulomatous disease), read together with NCF1B and NCF1C

NCF1 (p47-phox) and its two pseudogenes NCF1B and NCF1C lie in the Williams-Beuren repeats of chromosome 7 (NCF1C
1.5 Mb to the left, NCF1B 0.4 Mb to the right), 98-99 % identical over the gene. The pseudogenes lack a GT at the
start of exon 2 (c.75_76delGT, p.Tyr26fs). Most autosomal recessive chronic granulomatous disease (CGD; recurrent bacterial and fungal infections,
about a quarter of all CGD) is that deletion in NCF1 on both chromosomes, put there by recombination with a
pseudogene. Normally 2 of the 6 NCF1-like copies carry the GT (NCF1 on both chromosomes); a carrier has 1, an affected
person none. Exome reads there get mapping quality 0, so the variant caller does not see the deletion.

The **NCF1 c.75_76delGT** tool (`tools/wes_ncf1`, in the FASTQ workflow) works on the aligned reads:
- **Pooling.** Every read of the three copies (all mapping qualities; no duplicate, secondary, supplementary or
  failed reads) is realigned with minimap2 to NCF1 alone (`data/ncf1_block.fa`, GRCh38 chr7:74,770,001-74,792,000).
- **Differing sites.** At each place in the coding exons +- 20 bp where a pseudogene's reference sequence differs
  (`data/ncf1_sites.tsv`, built with `build_data.py`: 13 sites) the read pairs with NCF1's sequence and with a
  pseudogene's are counted. A site is the sequence between two anchor bases identical in all three copies; the GT
  deletion is widened over its GTGT repeat (NCF1 GTGT, pseudogenes GT), so a read counts the same wherever its
  aligner put the gap.
- **GT copies** (with a kit reference): the depth estimate (2 x the GT read pairs / the median depth of control exons
  / the kit's value), the share estimate (2 x the share of GT read pairs / the kit's share, used) or their mean.
  Called one below 1.4 (chosen on the tuning half; section 7), none below 0.5, three or more above 2.5. A call needs
  enough read pairs at the site that binomial noise puts a person with two GT copies, and a carrier, on the wrong
  side of 1.4 with under 1 % probability: about 120 at a kit share of 0.44, 170 at 1/3 (`needed_pairs`). Three or
  more usually means a pseudogene carries the GT (19 of 360 assembly haplotypes): not a carrier sign.

It needs a **kit reference**, built once from at least 20 of the laboratory's exomes of the same capture kit:

```
python3 tools/wes_ncf1/wes_ncf1.py --build-reference ncf1_kit.tsv exome1.bam exome2.bam ...
```

Give it to the FASTQ workflow (input *NCF1 kit reference*); the VCF workflow takes the tool's JSON (input *NCF1
c.75_76delGT*). Without a kit reference, or with fewer than 20 exomes in it, nothing is called (the read counts are
still given) and the report says so. The report shows the result in section 6 (carrier status) with an alert box when
no GT copy is found, and the plain-language summary states it with its confidence and the confirmation needed (a
gene-specific test of the GT ratio, and a neutrophil function test). **Not detected:** other NCF1 variants (the
variant calls, which miss many of them); which locus carries a GT: a pseudogene carrying the GT counts as a GT copy,
so a person with the deletion on both NCF1 copies and such a pseudogene looks like a carrier; deletions of the whole
Williams-Beuren region.

| Output | Content |
|---|---|
| *NCF1 c.75_76delGT* (JSON) | read pairs at the site and with the GT, GT share, the depth, share and mean estimates, the call and its status |
| *NCF1 differing sites* | every site: exon, anchors, NCF1 and pseudogene sequences, read pairs with each and other |

## 4u. Structural variants from split and discordant reads

Deletions, duplications, insertions, inversions and translocations of 50 bp or more are invisible to the variant
caller (it sees up to about 50 bp) and, below a few exons, to read depth (section 4 of the report, `wes_cnv`). Reads
that span a breakpoint show them: a read split between the two sides, or a pair whose mates map too far apart, in the
wrong orientation or on two chromosomes. Two tools in the FASTQ workflow use them:

- **`wes_manta`** (`tools/wes_manta`) runs Manta 1.6.0 in exome mode (`configManta.py --exome`: no depth filters) on
  the whole BAM and returns its diploid calls. No call regions are given (Manta needs them bgzipped, and its Python 2.7
  environment cannot hold htslib); the reference index is made in the job by `faidx.py`.
- **`wes_sv`** (`tools/wes_sv`, Python standard library only) keeps the calls with a breakpoint within 150 bp of a
  capture target, Manta's filter PASS, Manta quality at least 50 and at least 2 supporting read pairs and split reads
  (both chosen on HG002, section 7), and annotates each:
  - **Genes**: the coding exons deleted or duplicated (k of the gene's n, from the canonical coding-exon BED; the BED
    has no strand, so exons are counted, not numbered), or the exon or intron a breakpoint falls in.
  - **gnomAD-SV v4.1** allele frequency (a site of the same kind with breakpoints within 200 bp and a size within a
    factor 2), from `data/gnomad_sv_coding.tsv.gz`: the 278,667 of 2,154,486 sites within 1 kb of a canonical coding
    exon.
  - **Tandem repeats and segmental duplications** at a breakpoint (GIAB genome stratifications v3.6, the intervals
    within 1 kb of a coding exon: `data/tandem_repeats_coding.bed.gz`, `data/segdups_coding.bed.gz`).
  - **Confidence**: low in a segmental duplication, for imprecise calls and for deletions or duplications over 1 Mb.
  - **Kit reference** (optional): the number of the laboratory's other exomes of the kit with the same call.
  - **Retrocopies**: a deletion whose two ends are exon edges of one gene (to 10 bp) is not a deletion. The person
    carries a processed copy of that gene's mRNA elsewhere in the genome (a retrocopy, a common polymorphism), whose
    reads align across the gene's introns. Such genes are listed as retrocopies, and every other call inside them, or
    a breakpoint joining them to elsewhere (the copy's insertion site), goes with them.

Each kept call falls in one category: **of interest** (touches a coding exon, high confidence, gnomAD-SV below 1 %,
called in fewer than 2 exomes of the kit reference, outside tandem repeats), or for review: *low confidence*,
*common*, *recurrent in the kit* or *tandem repeat* (in that order); calls touching no coding exon are counted only.

The kit reference is built once from Manta calls (wes_manta) of at least 3 of the laboratory's other exomes of the
same capture kit (not relatives of the patients it will be used for):

```
python3 tools/wes_sv/wes_sv.py --build-reference sv_kit.tsv exome1.manta.vcf.gz exome2.manta.vcf.gz ...
```

Give it to the FASTQ workflow (input *SV kit reference*); the VCF workflow takes the tool's JSON (input *Structural
variants*). The report shows the calls in section 4 after the CNVs (of interest; other calls touching coding exons;
retrocopies), and the plain-language summary states them with their confidence and the confirmation needed (PCR
across the breakpoints, long reads, MLPA or a microarray). The data files are rebuilt with
`python3 tools/wes_sv/build_data.py --cds canonical_cds.bed` (streams the three sources once, 94 s).

**Not detected:** most structural variants near the exons (section 7: about 1 in 7 found), above all tandem-repeat
length changes and insertions over 100 bp; deletions of whole exons whose breakpoints lie far from the targets (read
depth, `wes_cnv`, sees those); SVs in segmental duplications (called, but low confidence); mobile-element insertions
as such (`wes_mei`, section 4v).

| Output | Content |
|---|---|
| *Manta structural variants* (VCF) | Manta's diploid calls of the whole BAM |
| *Structural variants (summary)* (JSON) | counts, the calls of interest, the other coding calls with their category, retrocopies, the data used |
| *Structural variants (calls)* | every call near a target: position, type, length, genotype, read support, quality, filter, kept or why not, genes and coding exons, effect, gnomAD-SV frequency, segmental duplication, tandem repeat, kit exomes with the call, confidence, category |

## 4v. Mobile-element insertions

A new copy of a mobile element still active in humans (Alu, LINE-1, SVA, HERV-K) inserted in or next to a coding
exon can disrupt the gene; such insertions cause a small share of Mendelian disease (diagnostic in 0.03 % of
38,871 clinical exome cases, 0.15 % of those with a molecular diagnosis; Torene et al. 2020). The variant caller does not see them (an insertion of 300 bp
to 6 kb), and Manta rarely assembles them. **`wes_mei`** (`tools/wes_mei`, Python with samtools) looks for them in the
aligned reads of the FASTQ workflow:

1. **Clipped reads.** Reads within 300 bp of a target with a soft clip of at least 20 bp (mapping quality at least
   20) are grouped by position and side (within 5 bp). The clipped part of a read crossing a junction is element
   sequence, its poly(A) tail, or both.
2. **Naming.** Each clip is named by 13-mers of the Dfam 4.0 curated consensus sequences of the active families
   (`data/mei_consensus.fa`, 60 families, CC0; k-mers shared between groups count for none): Alu, L1, SVA or HERVK.
   A poly(A/T) run next to the junction counts as tail support and the rest of the clip is named. With the
   reference, clips that are reference sequence (mismatch below 0.2 to the next reference bases) and clips whose
   first 40 bp lie within 3 kb on either strand (local rearrangements, deletions) are dropped.
3. **Junctions and mates.** A left and a right junction up to 40 bp apart are one insertion (the target-site
   duplication between them). At each site the tool counts the reads spanning it unclipped, and the anchored reads
   pointing at it whose mates map far away or not at all: the mates' sequences, wherever they map (often one of the
   genome's many reference copies), are named the same way.
4. **Call.** At least 3 supporting reads (clips naming the element, mates naming it, poly(A) clips), 2 of them naming
   the element, and an alt fraction (support / (support + spanning reads)) of at least 0.3. High confidence: both
   junctions, or at least 5 reads naming the element.

Each call gets the coding exons it lies in or within 50 bp of (canonical coding-exon BED), the gnomAD-SV v4.1
frequency of mobile-element insertions of the same group within 100 bp (`data/gnomad_sv_mei.tsv.gz`: the 21,701
INS:ME sites near canonical coding exons), and the number of the laboratory's other exomes of the kit with the same
call (optional kit reference). Categories: **of interest** (in or within 50 bp of a coding exon, high confidence,
gnomAD-SV below 1 %, called in fewer than 2 exomes of the kit), or for review: *low confidence*, *common*,
*recurrent in the kit* (in that order); calls away from coding exons are listed in the table only.

The kit reference is built once from wes_mei calls of at least 3 of the laboratory's other exomes of the same kit:

```
python3 tools/wes_mei/wes_mei.py --build-reference mei_kit.tsv exome1.mei.tsv exome2.mei.tsv ...
```

Give it to the FASTQ workflow (input *MEI kit reference (wes_mei)*); the VCF workflow takes the tool's JSON (input
*Mobile-element insertions (wes_mei JSON)*). The report shows the calls in section 4 after the structural variants,
and the plain-language summary states them with the confirmation needed (PCR across the insertion, which also gives
its length, or long reads). The consensus file is rebuilt with `tools/wes_mei/build_consensus.py` from Dfam's
curated EMBL release.

**Not detected:** most mobile-element insertions (section 7: about 2 in 5 near the targets are found, Alu about 1 in
2, SVA and HERV-K not in validation). The inserted allele is under-represented in capture, and reads that lie mostly
in the element map elsewhere, so most reads at an insertion span it unclipped on the other allele. Insertion length,
orientation and whether the element is full-length are not known. Processed copies of genes (retrocopies) are found
by `wes_sv` (section 4u).

| Output | Content |
|---|---|
| *Mobile-element insertions (summary)* (JSON) | counts, the calls of interest, every call near a coding exon with its category, the data used |
| *Mobile-element insertions (calls)* | every call near a target: position, element group, junctions, target-site duplication, reads naming the element (clipped, mates), poly(A) reads, support, spanning reads, alt fraction, genotype, discordant reads, location, genes, gnomAD-SV frequency, kit exomes with the call, confidence, category |

## 4w. Confirmation primers

Since release 0.42 the workflows end with `wes_primers`, which designs a Sanger sequencing primer pair for every
variant the report asks to confirm: diagnostic findings, secondary findings (reportable and for review), de novo,
pathogenic-for-review, carrier, candidate and mosaic variants. The laboratory can order them without designing them
by hand.

- **Design**: Primer3 2.6 (18-27 nt, Tm 57-63 °C, pair Tm within 3 °C, GC 30-70 %, no run of more than 4 of one
  base; products 250-500 bp preferred, up to 700 bp) on 500 bp either side of the variant, with the variant at least
  60 bp from each primer's 3' end, in the readable part of both Sanger reads.
- **Kept out of the primers**: genome-wide repeats (stretches whose 18-mers occur 5 or more times in GRCh38; the
  Ensembl FASTA is not repeat-masked), common SNPs (gnomAD v4.1 group-maximum frequency of 1 % or more; only within
  the gnomAD extract's regions) and the sample's other variants (a heterozygous variant under a primer can make one
  allele drop out of the PCR, a known cause of false-negative Sanger results).
- **Specificity**: every primer is searched in the whole genome with up to 3 mismatches (`bwa aln -N`, exhaustive,
  against the server's cached BWA index: `install.sh bwa-index`). A site counts as a priming site unless it has at
  least 2 mismatches in all and at least 2 in the primer's last 5 bases at the 3' end (Primer-BLAST's default rule).
  The first pair in Primer3's order whose only PCR product up to 4 kb is the intended amplicon is chosen.
- **Not designed**: variants no pair reaches uniquely (paralogous genes and segmental duplications; the method to use
  instead is named, the report's gene-specific test for PMS2, SMN1, CYP21A2, GBA1, STRC, NCF1 and others),
  changes longer than 200 bp (breakpoint PCR or MLPA) and mitochondrial variants.
- **Notes**: a homopolymer of 10 or more in the amplicon (sequence from both primers: the read can slip after it, as
  at MSH2's poly(A) in run 261008), an allele fraction below 20 % (below Sanger's sensitivity: deep amplicon
  sequencing), a gene with a near-identical copy where a unique pair was found (gene conversions are missed).

The primers are a starting point: check them before ordering and validate each assay in the laboratory. Validation
in section 7.

| Output | Content |
|---|---|
| *Confirmation primers (table)* | one row per variant: gene, variant, categories, status (designed, no unique pair, no pair, not designed), forward and reverse primer, Tm, product size, amplicon, distance of the variant from each primer, sites kept out, repeat bases masked, note |
| *Confirmation primers (sheet)* | the same as a printable page |

## 4x. Blood groups

Since release 0.43 the FASTQ workflow runs `wes_bloodgroup` on the aligned reads, and the report shows the predicted
red-cell blood groups in section 8 and in the plain-language summary (the VCF workflow takes its summary as an
optional input; `run_dragen.py` runs it on the DRAGEN BAMs).

- **Alleles**: the ISBT allele tables as bloodAGENT (Kiel University, BSD-2) packages them for DRAGEN calls:
  1,378 alleles of 40 systems defined by 1,230 variants, with hg38 VCF records (`tools/wes_bloodgroup/data`).
  Where GRCh38 itself carries the named change (ABO c.261delG, the O allele's deletion; RHD c.1136, the DAU0 base;
  11 variants, found by comparing each VCF record with the change's name), the dosage is inverted.
- **Genotypes**: every defining site is genotyped from the reads with bcftools (mapping quality 20, base quality 13,
  at least 8 reads; heterozygous at 15-85 % alternate reads). Sites with fewer reads are counted as not covered.
- **Alleles from genotypes**: for each system, the pair of alleles that explains the genotypes with the fewest
  differences, then with the fewest defining variants at sites without reads, then the most frequent. Pairs that fit
  as well, with another phenotype and at least 10 % of the best pair's frequency, are named ("also fits"; "if the
  sites without reads carry its variants" when only unread sites separate them).
- **RhD**: most RhD-negative people lack the whole RHD gene, which leaves no variant to see. The read depth of the
  RHD exons against the RHCE exons (mapping quality 20) gives the RHD copies: 0 below 0.25, 1 below 0.75, otherwise
  2 (the same cut-offs fit the 1000 Genomes kits and the laboratory's Twist exomes). With 0 copies the person is
  RhD negative; with 1, the other copy is typed from the variants.
- **Rh C/c** (since 0.44): the C allele's exon 2 is RHD's, so its reads align to RHD as often as to RHCE and no
  variant call shows it. At the five exon 2 sites where C and c differ, the share of reads of both genes with the
  RHD-like base is (RHD copies + C alleles) / (RHD copies + 2), which gives the C alleles (0, 1, 2; at least 40 reads).
- **Phenotypes**: antigen level (A, B, O; RhD positive, negative, weak D, DEL or variant; C/c and E/e; K/k; Fy a/b;
  Jk a/b; S/s). A weak allele counts as antigen positive with a note. Other systems are given as their alleles.
- **Not assessable from an exome**: M/N (GYPA exon 2 is shared with GYPB and GYPE) and P1/P2 (an intronic
  variant).
- **Clinical notes**: RhD negative (RhD-negative blood; anti-D prophylaxis in pregnancy), RhD variant (managed as
  RhD negative until a blood bank has typed it), weak D, DEL, c negative (anti-c, haemolytic disease of the newborn),
  K positive (a K-negative partner's pregnancy; K-negative blood), Duffy-null (Plasmodium vivax resistance; Duffy-null associated neutrophil count, benign) and Kidd-null.

This is a genotype prediction, not a serological typing: transfusion and pregnancy decisions need a blood bank
typing. Validation in section 7.

| Output | Content |
|---|---|
| *Blood groups* (`bloodgroup_summary`) | JSON: the phenotype of each main system, the clinical notes, the RHD copies and their depth ratio, every system's alleles |
| *Blood group systems* (`bloodgroup_systems`) | one row per system: alleles, phenotype, differences, sites typed and not covered, ambiguous, note |

## 4y. Genetic ancestry

Since release 0.45 the FASTQ workflow runs `wes_ancestry` on the aligned reads; the report shows the closest gnomAD
genetic ancestry group and the shares in section 1 and in the plain-language summary (the VCF workflow takes the
summary as an optional input; `run_dragen.py` runs it on the DRAGEN BAMs).

- **Sites**: 65,921 common coding SNVs with the gnomAD v4.1 joint frequencies of eight groups (African, Admixed
  American, Ashkenazi, East Asian, Finnish, Middle Eastern, non-Finnish European, South Asian), bundled with the tool
  and built by `data/build_ancestry_sites.py`; one per 100 kb is used (9,059).
- **Model**: genotype likelihoods from the reads (mapping and base quality 20), the genome as a mixture of the groups
  with their frequencies fixed (supervised admixture, as in fastNGSadmix), bootstrap standard errors.
- **Group**: the largest share from 50 %. The Ashkenazi, Finnish, Middle Eastern and non-Finnish European groups share
  much of their ancestry and the model cannot separate them well, so when they together reach 90 % the largest is
  named; below 50 % the report then says "closely related groups; closest: ...", with moderate confidence. Otherwise
  "admixed". Fewer than 1,000 sites with reads: not assessed.

This is genetic similarity to reference groups, not ethnicity or nationality. It is shown, not yet used: the frequency
filter keeps the highest group frequency. Validation in section 7.

## 4z. Biological traits, and what an exome can say about age

Since release 0.46 the FASTQ workflow runs `wes_traits` on the aligned reads; the report shows the result in section 8
and in the plain-language summary (the VCF workflow takes the summary as an optional input; `run_dragen.py` runs it on
the DRAGEN BAMs). It reads 26 variants by position from the reads and applies fixed published rules. Only traits that one
or a few variants largely decide, and whose variant the exome covers, are included:

| Trait | Gene (variant) | Evidence for genotype to trait | Source |
|---|---|---|---|
| Eye colour (brown / between / light) | HERC2-OCA2 (rs12913832) | high for light, moderate for brown, low for between | Sturm 2008; Eiberg 2008 |
| Red hair, sun sensitivity | MC1R (8 strong variants) | high when none, moderate otherwise | Morgan 2018 |
| Light skin (no other shade is predicted) | SLC24A5, SLC45A2 | moderate | Lamason 2005; Graf 2005 |
| Thick, straight hair | EDAR p.Val370Ala | moderate | Fujimoto 2008 |
| Earwax type, body odour | ABCC11 p.Gly180Arg | high | Yoshiura 2006 |
| Lactose digestion | MCM6/LCT (3 variants) | high when present, moderate when absent | Enattah 2002; Tishkoff 2007 |
| Alcohol flush, alcohol breakdown | ALDH2, ADH1B | high | Brooks 2009; Edenberg 2007 |
| Bitter taste (PTC, PROP) | TAS2R38 p.Ala49Pro | moderate | Kim 2003 |
| Smell of violets (beta-ionone) | OR5A1 p.Asp183Asn | high | Jaeger 2013 |
| Smell of androstenone | OR7D4 (2 variants) | low | Keller 2007 |
| Alpha-actinin-3 in fast muscle | ACTN3 p.Arg577Ter | high (no advice on sport) | North 1999 |
| Secretor status, norovirus | FUT2 (2 variants) | high, moderate for the East Asian variant | Kelly 1995; Lindesmith 2003 |
| HIV entry | CCR5-delta32 | high | Samson 1996; Liu 1996 |

A site with fewer than 10 reads is *not readable*, and no result is guessed from the other sites. The CCR5 deletion is
counted from the reads' sequence, because aligners clip most reads that carry it.

**Age.** An exome cannot give an age in years: the tests that do (error of a few years) read DNA methylation, which exome
sequencing does not measure. The report says so and shows two changes that blood gathers with age, when they are there:

- **Loss of chromosome Y** in part of a man's blood cells, from the chromosome Y depth of `wes_cnv` (below 85 % of the
  laboratory's other men). In the UK Biobank 2.5 % of men have it at 40 and 44 % at 70.
- **Mosaic variants in the genes of clonal haematopoiesis** (DNMT3A, TET2, ASXL1, ... ; unflagged `wes_mosaic` calls, so
  single-base changes only; small clones and those of a sample with few reads are missed).
  Rare before 40, in about 10 % of people over 70 (Jaiswal 2014).

Either makes a higher age likelier; many older people have neither, so their absence does not mean a young age.

**Not included**: height, weight, baldness outside the AR gene, abilities and character (thousands of variants, or no
reliable link), and traits whose variant this exome does not cover (asparagus smell, cilantro taste, photic sneeze). The IrisPlex / HIrisPlex-S colour models
are not used: their terms do not allow copying them into another tool, and several of their variants are not covered.
Validation in section 7.

## 4aa. Ancestry-aware carrier risks

How common carriers are depends strongly on ancestry (Tay-Sachs in Ashkenazi Jewish people, cystic fibrosis in
Europeans, thalassaemia around the Mediterranean and in Asia). Since release 0.47 the **carrier gene table** holds, for every
recessive or X-linked gene, the carrier frequency in each of gnomAD v4.1's eight genetic ancestry groups (column
`group_carrier_freq`, for example `asj:0.033;eas:<0.0012`). `install.sh data` reads gnomAD's allele counts for it once, at
the ClinVar P/LP alleles only ([`data/build_group_freq.sh`](data/build_group_freq.sh)); nothing is looked up during a run.

| Where | What it shows |
|---|---|
| Report, section 6 and the plain-language summary | For every recessive carrier finding, the chance that a partner carries a variant in the same gene: in this person's own closest group (section 4y), and at most in any group. The partner's own ancestry is what counts; the person's group is the best guess only when nothing is known |
| Couple screen (0.3.0), section 3 | The partner in whom no variant was found gets the carrier frequency of their own group, read from their report (`report_meta` row `ancestry_groups`); the overall and the highest frequency stay beside it |

Rules:

- **Sure ancestry call:** that group's frequency. **Mixed or unsure call:** the highest frequency among the groups with a
  share of 5 % or more. **Not assessed:** the most affected group, as before.
- **Few carriers seen:** with fewer than five carrier alleles in a group the table gives the upper 95 % Poisson bound, marked
  `<`. A small group in which none was seen is no proof that there are none.
- **No figure rather than a false low one:** where a gene's usual carrier alleles are not in the data (deletions and gene
  conversions in *SMN1*, *HBA1/2*, *CYP21A2*, *STRC* and others; alleles at sites gnomAD filters, or labelled risk factor, as
  *GBA1* p.Asn409Ser), the table says so in `undercounted`, and the report and couple screen give no chance: test the partner.
- **Only known alleles count** (ClinVar P/LP, at least one star, present in gnomAD). The true chance is somewhat higher.
- **Pharmacogenomic notes do not depend on ancestry.** Which genes to test, and how to dose, rests on the person's alleles; an
  ancestry-based note could wrongly reassure (G6PD, DPYD and HLA-B risk alleles occur in every group).

**Not adopted: the own group in the rare-variant filter.** The filter keeps the overall frequency and gnomAD's highest-group
FAF95, which already covers a person of any of the groups in it. Adding the own group changes something only for Ashkenazi and
Finnish people, and would remove known disease-causing variants in the first (section 7).

Validation in section 7.

## 4bb. Changes read together

Annotation programs such as SnpEff read one variant at a time. Two neighbouring changes on the same chromosome copy can mean
something else: two changes of one codon give another amino acid than either alone (a stop codon nobody reports, or a
"stop" that does not exist), and a second small indel can restore the reading frame the first one shifted. An exome has
about 170 such codons and 26 such indel pairs. Since release 0.48 (report 0.43.0) the report reads them together:

| Step | Rule |
|---|---|
| Find | Two or more single-base changes of one codon; two indels at neighbouring indel sites, at most 100 bp apart, that together keep the frame; per transcript |
| Same copy? | Both homozygous, or shown by the read pairs (at least 4, 90 % agreeing). Two alleles of one site are on different copies |
| Combine | The codon is rebuilt from the reference, and used only if it gives SnpEff's own amino acids for each change alone |
| Use | When at least 4 read pairs carry all the changes, the combined protein change replaces the single ones everywhere: loss of function, ACMG codes, candidates. AlphaMissense, REVEL and CADD are removed, as they describe the single change. Otherwise it is only noted at the variant |
| Show | Section 3, *Changes read together* (rare or ClinVar pathogenic members in a disease gene), findings category `read_together`, and the plain-language summary for a gained or avoided stop and a restored frame |

Limits: the population frequency shown is that of each change, not of the pair; codons split by an intron are left out; after a
restored frame the amino acids between the two indels still differ; in repeats the reads often cannot show both indels.
Without a BAM only homozygous pairs are read together. The same release counts an allele listed twice, once per copy (`1/0` and `0/1`, from a
site called with two longer alleles), as homozygous.

## 4cc. Start signals before the protein

SnpEff calls every change in the part of the message before the protein (the 5′UTR) a `5_prime_UTR_variant`. Some of them
matter: a new ATG upstream that reads out of frame past the protein's start (or the loss of the stop of such an upstream
reading frame) takes ribosomes away from the real start, and less protein is made. Known examples are *HAMP* c.-25G>A (iron
overload), *IRF6* (Van der Woude syndrome) and *HBB* (β-thalassaemia). Since release 0.49 (report 0.44.0) the report checks
every 5′UTR variant of a MANE Select transcript ([`utr.py`](tools/wes_clinical_report/utr.py), classes of UTRannotator):

| Upstream ATG after the change | Marked? |
|---|---|
| New, or no longer stopped, and reading **out of frame past the protein's start** (or out of frame with no stop at all) | yes |
| Such an ATG removed | yes |
| In frame with the protein, no stop before it (a longer protein) | no, described only |
| Stopped before the protein's start (a short upstream reading frame) | no, described only |

A rare marked variant in a gene where loss of function causes disease (the report's usual rule: recessive or X-linked, ClinGen
haploinsufficiency, or LOEUF < 0.6) becomes a **candidate**, with the change in words at the variant (for example "creates an
upstream ATG 25 nt before the protein's start that runs out of frame to the end (strong Kozak)"). It gets no ACMG code: none is
defined for this. Section 3 counts the variants checked and marked. Input: **MANE transcript exons (TSV)**, built by
`install.sh data` from Ensembl's GFF3 (`data/build_utr_models.py`).

Limits: only the MANE Select transcript; 136 of the 19,363 MANE Select transcripts are missing from Ensembl 115's GFF3; how strongly an upstream ATG
is used (its Kozak context, the length of the upstream frame) is described but not scored; exome kits cover only part of the 5′UTRs.

## 5. Filters and how to change them

Both filters are workflow parameters, so you can change them on the run form without editing the workflow.

**Quality filter** (bcftools `--include`, applied to calls inside the padded targets):
```
(FILTER="PASS" || FILTER=".") && QUAL>=20 && FMT/DP>=10
```

**Prioritisation filter** (SnpSift):
```
(CLNSIG =~ 'athogenic') | (((ANN[*].IMPACT = 'HIGH') | (ANN[*].IMPACT = 'MODERATE')) & ((! exists gnomAD_AF) | (gnomAD_AF < 0.01)) & ((! exists gnomAD_FAF95) | (gnomAD_FAF95 < 0.01)))
```
This keeps:
- ClinVar *Pathogenic*, *Likely pathogenic* or *Conflicting classifications of pathogenicity*, at any frequency;
- rare (gnomAD AF and highest group FAF95 < 1 %, or absent) variants with HIGH (stop-gain, frameshift, canonical splice, start-loss, …) or
  MODERATE (missense, in-frame indel) impact in any transcript.

Variations:
- Stricter frequency for dominant disorders: replace both `0.01` with `0.001`.
- Only homozygous / hemizygous candidates (recessive model): wrap the expression in parentheses and append the
  genotype test: `(<default expression>) & (GEN[0].GT = '1/1')`.
- Also report LOW-impact splice-region variants: add `| (ANN[*].EFFECT has 'splice_region_variant')` inside the
  impact group.
- **Virtual gene panel**: run **SnpSift Filter** on `candidate_vcf` with *Filter type* = complex,
  expression `ANN[*].GENE in SET[0]`, and a text file of gene symbols (one per line) as the set. Then run
  **SnpSift Extract Fields** with the same field list as the `candidate_table` step.

To add columns, edit the *Fields to extract* of the `candidate_table` / `annotated_table` steps. For example, add
`CLNSIGCONF` and `ALLELEID` (already in the VCF), or `ANN[*].GENE` with one-effect-per-line.

## 6. Design notes

- **Normalise before annotating.** Multiallelic records are split and indels left-aligned against the reference,
  so ClinVar and gnomAD are matched on exact `CHROM/POS/REF/ALT`. Records whose REF does not match the reference
  (a wrong build) are dropped.
- **`gnomAD_*` names.** The population frequencies carry their own prefix, so the caller's `INFO/AF` (genotype
  allele frequency) is not overwritten.
- **Target restriction after calling.** The FreeBayes wrapper starts one FreeBayes process per BED line, which is
  impractical for ~200 000 exome targets. The workflow calls per chromosome and then keeps calls inside the
  padded targets (`bcftools filter -R`, overlapping records included).
- **BWA-MEM instead of BWA-MEM2.** Indexing GRCh38 with BWA-MEM2 needs ~85 GB RAM, so the classic aligner is used
  because it runs on modest servers. Swap in BWA-MEM2 (same read-group options) if you have a prebuilt index.
- **Duplicates are marked, not removed.** FreeBayes ignores reads flagged as duplicates.

## 7. Validation

The workflows were first checked offline:

- **Structure and tool parameters**: [`tests/validate_workflows.py`](tests/validate_workflows.py) checks every
  step of both `.ga` files, including the embedded subworkflow, against the actual wrapper XML from
  [galaxyproject/tools-iuc](https://github.com/galaxyproject/tools-iuc). It uses Galaxy's own parameter models
  (`galaxy-tool-util`) and datatype registry (`galaxy-data`): tool ids and versions, every parameter value and
  conditional case, every connection target and source output, and datatype compatibility (including implicit
  conversions). Result: 0 errors. `--self-test` injects 6 kinds of faults and confirms each is reported.
- **Annotation and filter logic**: [`tests/test_annotation_logic.py`](tests/test_annotation_logic.py) rebuilds the
  bcftools and SnpSift command lines from the parameters stored in `wes-tertiary-from-vcf.ga`. It runs them on
  synthetic data covering:
  - the quality, depth, FILTER, on/off-target, padding and REF-mismatch rules;
  - multiallelic splitting;
  - allele-specific ClinVar/gnomAD matching;
  - 14 prioritisation cases, including the exact 1 % boundary;
  - the candidate table with every field the workflow extracts.

  All pass (run with every release since 0.61; before that its table step had not kept up with the AlphaMissense and SpliceAI fields).

```bash
pip install -r tests/requirements.txt
```
```bash
git clone --depth 1 https://github.com/galaxyproject/tools-iuc.git /tmp/tools-iuc
```
```bash
python tests/validate_workflows.py --tools-iuc /tmp/tools-iuc --self-test
```
```bash
python tests/test_annotation_logic.py --snpsift-jar /path/to/SnpSift.jar
```

### End-to-end run in Galaxy (HG001)

v1 was run once in Galaxy 26.2 (aarch64 server) on a GIAB HG001/NA12878 exome. All 23 jobs finished. Inputs:
- **Reads:** GIAB Garvan HiSeq 2500 exome, library NIST7035, lane 1 only (38.2 M reads). The full sample has two
  libraries × two lanes; one lane is a deliberately thin, quick test.
- **Targets:** Illumina Nextera Rapid Capture Expanded Exome BED, lifted from hg19 to GRCh38 with CrossMap
  (201,442 targets, 62.1 Mb).
- **Reference and annotation:** Ensembl GRCh38 primary assembly (`1, 2, …` naming), SnpEff `GRCh38.115`, ClinVar
  (NCBI), and population AF from GATK's `af-only-gnomad.hg38` (gnomAD v2) reduced to the padded targets (since
  replaced by the gnomAD v4.1 extract; the GIAB validation below was rerun with it).

Capture QC (Picard HsMetrics): mean target coverage 23×, median 20×, 77 % of target bases ≥ 10×, 50 % ≥ 20×,
fold-80 2.88, 6.1 % duplicates.

Accuracy against the GIAB v4.2.1 benchmark, inside targets ∩ benchmark regions (56.9 Mb). Calls and truth were
normalised with `bcftools norm` and matched on exact alleles (stricter than hap.py for complex indels):

| Call set | Type | Recall | Precision | F1 | Genotype match |
|---|---|--:|--:|--:|--:|
| `annotated_vcf`, all evaluated targets | SNV | 0.728 | 0.993 | 0.840 | 0.996 |
| `annotated_vcf`, all evaluated targets | indel | 0.504 | 0.828 | 0.627 | 0.925 |
| `annotated_vcf`, targets fully ≥ 10× (13.8 Mb) | SNV | 0.956 | 0.990 | 0.973 | 0.997 |
| `annotated_vcf`, targets fully ≥ 10× (13.8 Mb) | indel | 0.889 | 0.707 | 0.787 | 0.960 |

The low overall recall comes from coverage: with one lane, 23 % of the target bases stay below the `FMT/DP>=10`
quality filter. On well-covered targets SNV recall is 95.6 %. 85 % of the 55,655 reported variants received a
gnomAD AF and 21 % a ClinVar record. The candidate table had 1,357 variants, 104 of them ClinVar (likely)
pathogenic or with conflicting classifications.

Lessons from the run, reflected in section 2:
- Fetch inputs into Galaxy by `https://` URLs. The same NCBI files fetched by `ftp://` URL arrived corrupted.
- SnpEff 5.4 has no `GRCh38.105`; use a name that the **SnpEff databases** tool lists, such as `GRCh38.115`.

### Clinical report on HG001

The same run with the clinical report (26 jobs, all finished). Every non-pharmacogenomic finding in the report
was checked against the GIAB v4.2.1 truth set for HG001:

| Report finding | Report section | QC flags in the report | GIAB v4.2.1 |
|---|---|---|---|
| *PAH* c.1241A>G p.Tyr414Cys het (ClinVar P, expert panel) | Carrier | none | confirmed (0/1) |
| *TPP1* c.509-1G>A het (ClinVar P) | Carrier | low depth (10×) | confirmed (0/1) |
| *PLG* c.112A>G p.Lys38Glu het (ClinVar P/LP) | Review: gene with dominant and recessive disorders | none | confirmed (0/1) |
| *MNS1* c.605delA het (ClinVar LP, 1 star) | Carrier | homopolymer (T×10) | **false positive** (inside benchmark, no variant) |
| *PRSS1* p.Ala16Val het (ClinVar P/LP, gnomAD AF 0.26) | Review: too common for a penetrant disorder | segmental duplication | outside benchmark |
| *PIGQ* c.1680delT hom (not in ClinVar) | Candidate (recessive model) | indel | outside benchmark; GIAB has a nearby SNV only |
| *PRPF3* c.-48-4_-48-3dupTT het | Candidate | low depth, allele balance, homopolymer (T×12) | wrong allele (truth: hom 4-bp insertion) |

All three findings inside the benchmark without a QC flag were confirmed; the false positive and the wrong
allele carry repeat flags. Pharmacogenomics (read depth from the BAM): CYP2C9 \*1/\*2 (intermediate
metabolizer), SLCO1B1 c.521TC (decreased function), CYP2C19 \*2 heterozygous (indeterminate: \*17 position not
covered), CYP4F2, NUDT15, CYP2B6 normal; DPYD, TPMT, VKORC1, CYP3A5 and UGT1A1 indeterminate (a defining position
below 15 reads or off-target). These agree with the CDC GeT-RM consensus for NA12878 (CYP2C9 \*1/\*2 or \*2/\*61,
CYP2C19 \*1/\*2, SLCO1B1 \*1/\*15, which carries c.521T>C). Genetic sex: female; runs of homozygosity 18 Mb.

| Step | Wall time | Peak memory |
|---|--:|--:|
| Clinical report (HG001, all inputs incl. BAM and reference) | 9 s | 1.3 GB |
| bcftools roh | 0.4 s | 14 MB |
| mosdepth over 193,535 coding exons | 41 s | not recorded |

The coverage of this one-lane test (59 % of target bases ≥ 20×) is far below a clinical exome; the report says
so and lists the 79 ACMG SF genes below 95 % at 20×.

### Validation on recent GIAB exomes (NovaSeq 6000, IDT capture)

Recently sequenced exomes of the GIAB reference samples from
[PRJNA734598](https://www.ebi.ac.uk/ena/browser/view/PRJNA734598) (Baid et al., 2021; NovaSeq 6000, IDT
capture, 2×151 bp, about 18.5 M read pairs each), each run through v1 in Galaxy with the IDT target BED of
[DeepVariant's exome case study](https://storage.googleapis.com/deepvariant/exome-case-study-testdata/idt_capture_novogene.grch38.bed).
Truth: NIST GIAB v4.2.1 benchmark (an independent, multi-technology consensus) and, for HG001/NA12878, the CDC
GeT-RM consensus pharmacogenetic genotypes (inter-laboratory testing of Coriell reference DNA).

**Clinical concordance.** The same v2 workflow was also run on each sample's GIAB truth VCF (restricted to the
IDT targets × benchmark regions, quality filter disabled). The findings of the two reports were then matched
variant by variant inside those regions with [`tests/compare_findings.py`](tests/compare_findings.py) (CHROM/POS/REF/ALT). A finding "missed"
is one the truth genotypes support but the sequenced sample's report lacks; an "extra" one is reported from the
sequenced sample but absent from the truth.

**Coverage, accuracy and cost.** Accuracy is allele-exact after normalisation (`bcftools isec`; rtg/hap.py do
not run on this aarch64 server, so complex indels are judged more strictly than with haplotype matching).
Runtime is the sum of the 26 job runtimes; BWA-MEM takes about 61 min per sample, of which roughly 50 min are
spent building the GRCh38 index inside the job (a cached index removes that). Peak memory per job was not
recorded by this Galaxy's job metrics.

| Sample (run) | Mean target cov. / ≥20× | Region | SNV recall / precision | Indel recall / precision | Job runtime | Peak memory |
|---|---|---|--:|--:|--:|--:|
| HG001 (SRR14724473) | 54.6× / 93.0 % | IDT ∩ benchmark, 35.5 Mb | 0.981 / 0.988 | 0.900 / 0.885 | 1.5 h | not recorded |
| | | targets fully ≥ 20×, 32.0 Mb | 0.995 / 0.988 | 0.948 / 0.886 | | |
| HG002 (SRR14724472) | 54.2× / 92.1 % | IDT ∩ benchmark, 36.1 Mb | 0.979 / 0.984 | 0.900 / 0.878 | 1.5 h | not recorded |
| | | targets fully ≥ 20×, 32.5 Mb | 0.994 / 0.984 | 0.946 / 0.880 | | |
| HG005 (SRR14724469) | 53.4× / 91.9 % | IDT ∩ benchmark, 35.6 Mb | 0.979 / 0.989 | 0.918 / 0.916 | 1.5 h | not recorded |
| | | targets fully ≥ 20×, 32.1 Mb | 0.995 / 0.989 | 0.945 / 0.913 | | |

Genotype agreement among matched variants: 99.6–99.7 % for SNVs, 92–94 % for indels. Missed SNVs are mostly
in targets with stretches below 20×.

**Clinical concordance** with report 0.2.0 (ACMG SF v3.3, gnomAD v4.1 joint extract), matched / in truth report;
extra findings in brackets:

| Finding group | HG001 | HG002 | HG005 |
|---|---|---|---|
| ClinVar pathogenic / likely pathogenic | 2/2 (0) | 1/1 (+2) | 4/4 (0) |
| ACMG SF v3.3 (reportable or review) | 0/0 (0) | 0/0 (0) | 1/1 (0) |
| Candidate rare loss-of-function (report 0.2.0; with the predictors of 0.4.0: 6/6, 5/6, 5/5, below) | 1/1 (0) | 1/1 (0) | 3/3 (0) |
| ClinVar drug response | 26/26 (0) | 24/24 (+1) | 20/20 (0) |
| ClinVar risk factor / association | 27/27 (0) | 30/30 (0) | 28/28 (0) |
| Pharmacogenomic genotypes (8 assessable genes + APOE; first run, with the BAM) | all equal | all equal | all equal |

No finding supported by the truth genotypes was missed. All three extra findings, all in HG002 (*MNS1*
c.605delA, alt fraction 0.17 in a T×10 homopolymer; *CNGA1* p.Glu117\*, alt fraction 0.24, QUAL 20; *CYP2D6*
c.941G>A drug-response variant, alt fraction 0.16 in the CYP2D6/CYP2D7 paralog region), are marked **low
confidence** by the report (section 4a), so precision of the high-confidence findings was 100 % in all three
samples. *MNS1* and *CNGA1* now also carry gnomAD's own warnings (site filtered, exome/genome frequencies
discordant). The fourth extra finding of the gnomAD v2 run, *PRSS1* p.Gly177\* in the PRSS1/PRSS2 segmental
duplication, is gone: gnomAD v4.1 has it at AF 0.24 (FAF95 0.39 in African-ancestry samples, filtered in both
exomes and genomes). Findings in the samples' reports that the truth
confirms include *PAH* p.Tyr414Cys and *TPP1* c.509-1G>A (HG001 carrier), *F11* p.Glu135\* (HG002, the
Ashkenazi factor XI deficiency allele), *BBS5* p.Arg89\* (HG005 carrier) and a rare *RYR2* frameshift (HG005,
ACMG SF review), and NUDT15 \*1/\*3 (HG005, intermediate metabolizer for thiopurines).

**gnomAD v2 → v4.1.** The VCF workflow was rerun on each sample's called VCF and truth VCF with the v4.1 extract
and report 0.2.0 (same calls, so the accuracy above is unchanged). The candidate table lost 36–48 % of its rows,
nearly all of them alleles the gnomAD v2 AF-only file had as rare or absent but that are ≥ 1 % overall or in one
genetic ancestry group in v4.1. The only report findings that changed were in the "inheritance not met" group:
*MYO5A*, *IFIH1*, *VPS13B*, *PITRM1*, *HOXD12*, *IFNAR2* and *PRSS1* alleles left (v4.1 AF or FAF95 1.1–24 %),
and an *HLA-DRB1* allele (v4.1 AF 0.14 %, flagged discordant and difficult region) entered.

| Sample | Candidate table rows, called VCF (v2 → v4.1) | Report findings, called VCF (v2 → v4.1) | Clinical concordance (above) | VCF workflow, 13 jobs (called VCF) | gnomAD annotation step | Peak memory, gnomAD annotation |
|---|--:|--:|---|--:|--:|--:|
| HG001 | 1,151 → 722 | 88 → 84 | no finding missed | 5.6 min | 22 s (v2: 8 s) | 18 MB |
| HG002 | 1,298 → 797 | 83 → 81 | no finding missed | 5.5 min | 22 s (v2: 7 s) | not measured |
| HG005 | 1,542 → 797 | 79 → 78 | no finding missed | 5.5 min | 22 s (v2: 8 s) | not measured |

98.9 % of HG001's 54,975 reported variants received a gnomAD v4.1 record. Peak memory was measured outside Galaxy
(`/usr/bin/time`, same input), as this Galaxy does not record job memory.

**Pharmacogenomics against the CDC GeT-RM consensus (HG001 = NA12878).** HG002 and HG005 are not GeT-RM samples.

| Gene | GeT-RM consensus | Report (HG001, SRR14724473) | |
|---|---|---|---|
| CYP2C9 | \*1/\*2 | \*1/\*2, intermediate metabolizer | agrees |
| SLCO1B1 | \*1/\*15 (\*15 carries c.521T>C) | c.521TC, decreased function | agrees |
| CYP3A5 | \*3/\*3 | \*3/\*3, poor metabolizer | agrees |
| CYP4F2 | \*1/\*1 | \*1/\*1 | agrees |
| TPMT | \*1/\*1 | \*1/\*1 | agrees |
| CYP2B6 | \*1/\*1 | c.516GG | agrees |
| DPYD | \*1/(\*4) (\*4 = normal function) | activity score 2, normal | agrees |
| CYP2C19 | \*1/\*2 | \*2 heterozygous; indeterminate (\*17 position off-target) | not assessable |
| VKORC1 | −1639 GA | indeterminate (promoter, off-target) | not assessable |
| UGT1A1 | \*60/\*28 | indeterminate (\*80 promoter proxy off-target) | not assessable |

Seven genes agree, none disagree, three are reported as not assessable rather than guessed.

**Recurrent artefacts.** *PIGQ* c.1680delT (16:582232 CT>C) is called homozygous in all three samples at 11–22×
in a GC-rich target (> 65 % GC). It is in neither GIAB truth set nor gnomAD v4.1 and lies outside the GIAB
benchmark. Without an artefact list it was reported as a high-confidence candidate. The GIAB difficult-region BEDs
do not help: only the broad "all difficult regions" union (625 Mb, 20 % of the genome) covers it, and the narrower
low-mappability/segmental-duplication union also covers confirmed findings (*PLG* p.Lys38Glu, CYP2C19 and UGT2B7
drug-response alleles), so neither can mark calls low confidence.

The recurrent-artefact list was tested leave-one-out: for each sample, the list was built from the other two
samples' calls (`MIN_SAMPLES=2`) and given to the VCF workflow with the sample's own calls.

| Sample | List built from | Alleles on the list | Calls of the sample on the list | … inside IDT ∩ benchmark: false / real | Report findings changed | Clinical concordance | Build time, peak memory (3 samples) | Report step |
|---|---|--:|--:|---|---|---|--:|--:|
| HG001 | HG002, HG005 | 13,925 | 243 | 20 / 6 | *PIGQ* candidate → low confidence | unchanged, no finding missed | 33 s, 51 MB | 22 s |
| HG002 | HG001, HG005 | 14,205 | 243 | 21 / 6 | *PIGQ* candidate → low confidence | unchanged, no finding missed | | 21 s |
| HG005 | HG001, HG002 | 15,263 | 251 | 16 / 6 | *PIGQ* candidate → low confidence | unchanged, no finding missed | | 22 s |

Every listed call outside HLA was a false call (57 of 57 in the benchmark regions, 4–5 % of each sample's false
calls there). The six real alleles on the list are in *HLA-C* and *HLA-B*, whose alleles gnomAD undercounts; the report
already marks the HLA genes low confidence. No other finding changed category or confidence. With only two
samples behind each list this is a lower bound: the list catches more as a laboratory's samples accumulate.

**In-silico predictors and PharmCAT (release 0.4, report 0.4.0).** The VCF workflow was rerun on each sample's
called VCF (with its leave-one-out artefact list) and on its truth VCF, now with AlphaMissense, SpliceAI and PharmCAT.

| Sample | Candidates (inheritance-consistent), 0.3 → 0.4 | of them via AlphaMissense PP3 ≥ Moderate / SpliceAI PP3 | Candidates in IDT ∩ benchmark: matched / in truth report (extra) | Workflow, 16 jobs (called VCF) | SpliceAI step | PharmCAT step | Peak memory |
|---|--:|--:|---|--:|--:|--:|---|
| HG001 | 4 (1) → 15 (4) | 5 / 6 | 6/6 (0) | 20.1 min | 13.9 min (2,464 variants) | 14 s | SpliceAI about 0.7 GB per process × 32; PharmCAT 1.5 GB |
| HG002 | 8 (3) → 15 (5) | 3 / 3 | 5/6 (0) | 20.1 min | 13.8 min | 28 s | as HG001 |
| HG005 | 9 (3) → 15 (3) | 2 / 3 | 5/5 (0) | 16.6 min | 10.4 min | 27 s | as HG001 |

The six runs shared the server, so the SpliceAI times are upper bounds; alone, 32 processes scored HG001's 2,464 rare
variants in 6.2 min. The one candidate missed in HG002 is an 18-bp in-frame duplication in *NBEAL2* that FreeBayes
did not call, not a report rule. All other findings groups were unchanged (ClinVar P/LP, SF, drug response, risk:
as above). New candidates include rare missense variants at PP3_Strong (*DNMT3A* in HG002, AlphaMissense 0.993;
*PKP1* and *PRKRA* in HG005) and splice-region or deep intronic variants with SpliceAI 0.5–0.99 (e.g. *TECPR2*, *GALC*,
*CLCNKB*). Where AlphaMissense is benign but SpliceAI is high (*CR2*, 0.125 / 0.72) the splice PP3 is used. No
reported variant met the BP4 conditions, because rare missense variants with AlphaMissense ≤ 0.169 are not
candidates themselves.

PharmCAT 3.4.0 gave the same diplotype from the sequenced calls as from the GIAB truth VCF for 19 of the 20 genes
both call in the three samples; for HG001 CYP2C19 the exome call adds \*2/\*38 as an alternative to \*1/\*2 because
of positions missing from the exome VCF. From the sequenced exome it also calls HG001's UGT1A1 \*28 (promoter
TA repeat) and CYP4F2, which the truth VCF lacks. Against the GeT-RM consensus for HG001 it agrees for CYP2C19
(\*1/\*2; the built-in genotyper said *indeterminate*), CYP2C9 (\*1/\*2 among PharmCAT's ambiguous set), SLCO1B1 (\*1/\*15
among its set), CYP3A5 \*3/\*3 and DPYD (\*4; c.1627A>G is a normal-function variant), and calls UGT1A1 \*1/\*28 where
GeT-RM has \*60/\*28. For HG005 it calls NUDT15 \*3/\*6, where the built-in table tests only \*3.

**Clinical knowledge (report 0.5.0).** ClinGen dosage sensitivity, the ClinVar residue table (PS1/PM5), HPO
disease annotations and read-backed phase were added. On the three GIAB exomes (rerun of the report on each sample's
release-0.4 annotated VCF, and the full VCF workflow for HG001) every finding kept its category, evidence codes and
confidence: these healthy individuals carry no rare missense variant at a pathogenic ClinVar residue and no pair of
variants in a recessive gene, and no PVS1 changed. The workflow run gave the same findings as the standalone report.
The additions were therefore measured where they act:

*Candidate ranking (spike-in).* One ClinVar pathogenic missense variant (≥ 2 stars, SNV) of a dominant disease gene
was inserted into the HG001 exome as an unclassified variant (no ClinVar fields, absent from gnomAD), with phenotype
terms of an HPO-annotated disease of that gene, 300 cases with one gene each. For PS1/PM5 the variant's own ClinVar
entry was left out. Rank of the inserted variant among all candidates:

| Phenotype given | Report | Rank 1 | Top 5 | Top 10 | Median rank | Time per report (median) | Peak memory |
|---|---|--:|--:|--:|--:|--:|--:|
| 5 disease terms + 1 random term | 0.4.0 | 32/300 | 182/300 | 272/300 | 4.5 | 3.4 s | 0.42 GiB |
| | 0.5.0 without ClinVar residues | 110/300 | 299/300 | 299/300 | 2 | 4.4 s | 0.43 GiB |
| | 0.5.0 | **162/300** | **299/300** | **299/300** | **1** | 5.6 s | 0.55 GiB |
| 3 disease terms + 3 random terms | 0.4.0 | 45/300 | 206/300 | 284/300 | 4 | 3.1 s | |
| | 0.5.0 without ClinVar residues | 56/300 | 215/300 | 286/300 | 3 | 4.1 s | |
| | 0.5.0 | **110/300** | **244/300** | **291/300** | **2** | 5.1 s | |

The inserted variant got PM5 in 110 and 116 of the 300 cases and PS1 in 8 and 19. The reports ran on the rare and
ClinVar-annotated part of the HG001 VCF, 16 in parallel; peak memory was measured on one case (the same for both
phenotype settings), most of the 0.5.0 increase being the ClinVar residue table. Disease-level matching helps most when the phenotype is precise; ClinVar residue evidence helps
regardless of the phenotype.

*PS1/PM5 specificity (ClinVar, leave-one-out).* Each GRCh38 missense SNV with ≥ 2 stars tested against all other
ClinVar entries (≥ 1 star) at its residue:

| ClinVar classification | Variants | PS1 | PM5 | PS1 or PM5 | Time, memory (build of the table) |
|---|--:|--:|--:|--:|---|
| Pathogenic / likely pathogenic | 26,023 | 1,269 (4.9 %) | 14,193 (54.5 %) | 14,650 (56.3 %) | 49 s, < 0.1 GiB |
| Benign / likely benign | 41,609 | 1 (0.0 %) | 126 (0.3 %) | 127 (0.3 %) | |

*Read-backed phase (HG002).* Every pair of heterozygous calls within 1 kb in the HG002 exome
(SRR14724472, realigned with BWA-MEM) whose phase the assembly-based GIAB v5.0q truth gives, 3,000 pairs sampled:

| Distance between the variants | Pairs | Phased (cis or trans) | Wrong phase | Time per pair | Peak memory |
|---|--:|--:|--:|--:|--:|
| ≤ 150 bp | 1,271 | 95.2 % | 0 | 29 ms | 1.09 GiB (the whole check, mostly the VCF) |
| 151–400 bp | 781 | 73.5 % | 0 | | |
| 401–1,000 bp | 948 | 0.9 % | 0 | | |
| SNV pairs / pairs with an indel | 2,629 / 371 | 62.6 % / 39.6 % | 0 / 0 | | |
| **All** | **3,000** | **59.8 % (1,793)** | **0** | | |

All 1,793 phase calls agreed with the truth (1,444 cis, 349 trans); the rest were reported as unknown. Beyond the
read-pair span (about 400 bp for this library) phase stays unknown, so most compound heterozygotes in different
exons still need parental testing.

*Full report on HG001* (all inputs, BAM and reference, median of 3 runs on 4 cores): 0.4.0 7.3 s and 1.09 GiB, 0.5.0
9.2 s and 1.22 GiB.


### Trio analysis (report 0.6.0, GIAB trios)

The parents' IDT exomes from the same NovaSeq 6000 study (HG003 SRR14724471, HG004 SRR14724470, HG006
SRR14724468, HG007 SRR14724467, NA12891 SRR14724466, NA12892 SRR14724464) were run through the FASTQ workflow; the
report was given the proband's release-0.4 annotated VCF, the parents' *Normalised variants* and *Aligned reads
(duplicates marked)*, and *Affected parents* `none`. Parental origin and de novo status were scored against the
GIAB v4.2.1 truth of all three members (HG002's parents with the `noinconsistent` benchmark regions); the
Utah/CEPH parents of HG001 have no GIAB truth.

*Parentage check* (common SNVs, gnomAD AF ≥ 5 %: share of the proband's homozygous sites where the parent carries
the allele, and of its heterozygous sites where at least one parent does; fails below 0.9):

| Proband | Mother given | Father given | Mother | Father | Het sites | Result | Time | Memory |
|---|---|---|--:|--:|--:|---|--:|--:|
| HG002 | HG004 | HG003 | 0.999 | 0.999 | 0.999 | pass | 8 s | in the report |
| HG005 | HG007 | HG006 | 0.999 | 0.999 | 0.998 | pass | 8 s | |
| HG001 | NA12892 | NA12891 | 0.999 | 0.998 | 0.998 | pass | 8 s | |
| HG002 | HG006 (unrelated) | NA12892 (unrelated) | 0.815 | 0.851 | 0.756 | **fail** | 8 s | |
| HG001 | HG006 (unrelated) | NA12892 (the true mother) | 0.805 | 0.999 | 0.835 | **fail** | 8 s | |

16,000–17,500 homozygous and 21,000–25,000 heterozygous sites per proband. With the swapped parents the report
listed 87 "de novo" variants under a parentage warning and applied no PS2/PM6.

*Parental origin* of the proband's true heterozygous autosomal calls inside all three benchmarks (rare = gnomAD
< 1 %, checked in the parents' reads; common variants from the parents' calls only):

| Proband | Variants | Origin assigned | Wrong origin | Truth de novo labelled de novo | Time (rare, with reads) | Memory |
|---|--:|--:|--:|--:|--:|--:|
| HG002, rare | 954 | 954 (100 %) | 1 (0.10 %) | 13 / 13 | 26 s | in the report |
| HG002, all | 15,598 | 15,592 | 29 (0.19 %) | 13 / 13 | | |
| HG005, rare | 1,738 | 1,738 (100 %) | 1 (0.06 %) | 1 / 1 | 44 s | |
| HG005, all | 14,486 | 14,485 | 16 (0.11 %) | 1 / 1 | | |

The wrong origins are mostly "both" for a variant only one parent carries, or a single parent for one both carry
(a parental call present in one family member's call set and not the other's); 7 inherited common variants
missed in a parent's calls (6 in HG002, 1 in HG005) came out as *possibly de novo*. For HG001 the 1,288 rare true heterozygous calls were
assigned maternal 599, paternal 551, both 133 and de novo 5.

*De novo table* (protein- or splice-altering variants; each row checked in the truth of all three members):

| Proband | Truth de novo in the benchmarks | Listed as confirmed de novo | of which true | Listed as possibly de novo | Report time | Memory |
|---|--:|--:|--:|--:|--:|--:|
| HG002 | 13 (11 protein-altering) | 11 | **11** | 2 (no reference reads: TBP CAG repeat, NAALADL2; both outside the benchmarks) | 10.3 s | 1.23 GiB |
| HG005 | 1 (RYR2 frameshift) | 1 | **1** | 6 (two clusters of 3 changes in ANKRD36 / ANKRD36C, outside the benchmarks) | 10.4 s | 1.23 GiB |
| HG001 | no parental truth | 12 | 11 outside HG001's benchmark, 1 inside and absent from its truth | 7 (6 ANKRD36 / ANKRD36C cluster changes) | 11.0 s | 1.24 GiB |
| Without parents | | | | | 5.7–5.9 s | 1.09 GiB |

Every confirmed row in HG002 and HG005 was a true de novo variant, and the true de novo variants not listed were a
synonymous change and a non-coding splice-region change. Before the paralogue-cluster and no-reference rules seven
of these eight artefacts were listed as confirmed de novo. HG002's 13 coding-region de novo variants are more than the
1–2 germline variants expected per exome; DNMT3A p.Cys911Tyr at an alt fraction of 0.27 (marked possibly
mosaic) is the kind acquired in blood or cell culture. HG001's confirmed rows have alt fractions of 0.26–0.38
(4 marked possibly mosaic); without parental truth they cannot be told apart from variants acquired by the cell
line and missing from the GIAB truth. Times are the whole report (GenCC only, 4 cores) including the parents'
read checks.

*End-to-end run in Galaxy:* the VCF workflow (release 0.6) on HG005 with both parents' calls and reads gave the
same de novo result (RYR2 confirmed from 27 and 44 reference reads, the ANKRD36 cluster as possibly de novo) and
passed the parentage check at 99.9 %.

### Copy-number variants (wes_cnv 0.1.0, report 0.7.0, GIAB IDT exomes)

The 9 GIAB exomes of the validation above (IDT capture, NovaSeq 6000, 203,135 targets, median target depth
49–53×) were called against panels of the 6 unrelated samples (relatives left out). The 9 form two library batches
({HG001–HG005}, {HG006, HG007, NA12891, NA12892}; depth profiles correlate within a batch and anti-correlate between
them), which one removed principal component of the panel accounts for. Settings were chosen on HG002 only.

**Simulated CNVs** (HG001, HG002, HG005, two runs of 200 events each; observed reads thinned or added binomially at
random runs of targets outside segmental duplications; no extra false calls in any run):

| Event | 1 target | 2 targets | 3 targets | 5 targets | 10 targets |
|---|---|---|---|---|---|
| Heterozygous deletion | 1 / 89 (1 %) | 8 / 96 (8 %) | 28 / 101 (28 %) | 75 / 90 (83 %) | 81 / 81 (100 %) |
| Homozygous deletion | 7 / 38 (18 %) | 39 / 52 (75 %) | 60 / 62 (97 %) | 54 / 54 (100 %) | 45 / 45 (100 %) |
| Duplication | 3 / 101 (3 %) | 13 / 99 (13 %) | 30 / 86 (35 %) | 70 / 95 (74 %) | 103 / 111 (93 %) |

**HG002 against the GIAB v5.0q structural-variant benchmark** (deletions removing ≥ 50 % of at least one used
target, inside the benchmark regions):

| Truth deletions | Found | High-confidence deletion calls | True |
|---|---|---|---|
| 1–2 targets: 18 | 0 | | |
| 3–5 targets: 5 | 3 | | |
| ≥ 6 targets: 2 | 2 (CFHR3–CFHR1 in a segmental duplication: low confidence) | | |
| **25** | **5** | **3** (PCDHA8–10, ZAN, PIP/TAS2R39) | **3** |

Outside segmental duplications every deletion call was true (3 of 3). Inside them 2 of 8 were. These are the KRTAP,
PCDHB, NPIP, FOXD4L and similar gene families, which differ in copy number between people and between
assemblies, so the report lists them as low confidence. Most truth deletions are single-target: a heterozygous
one-exon deletion is beyond 50× exome depth.

**Trios** (report with the parents' per-target ratios): of the 12 high-confidence CNVs of HG002, HG005 and HG001,
11 were present in a parent's read depth and 1 was unclear. None was labelled de novo; true de novo exonic CNVs
are rare. In the Galaxy run the 9 samples were called together, so each panel included the sample's relatives. There,
7 high-confidence CNVs were called: 4 inherited and 1 unclear. Two weak calls in HG001 (log10 BF 6–7, absent from
both parents) were not labelled de novo; they did not appear with the unrelated panel. A parent counts as carrying
a CNV when 2 consecutive targets move the same way by ≥ 0.2: a parent's CNV can be shorter than the child's call,
as the mother's DNAH6 duplication is. "De novo" needs log10 BF ≥ 10 and ≥ 5 targets. Using the parents' depth
instead of their calls mattered:
- **DNAH6 duplication (HG002):** missed by the parents' own calls, but present in a parent's depth.
- **DMBT1 homozygous deletion (HG005):** both parents at ratio 0.3–0.8, so each carries a deletion; it is
  Mendelian-consistent.
- **HG001's 650 kb deletion at 22q11.22:** absent from both parents. It is the immunoglobulin-lambda locus,
  rearranged in the B-cell line, and the report flags it.
- **HG001's PRKRA deletion:** listed as a carrier finding (recessive gene).

**Chromosome dosage**:
- **Real samples:** all 9 got the correct sex chromosomes (XY 0.93–1.13 of a male's Y depth, XX 0). No false
  aneuploidy: the median ratio per chromosome stayed within 0.97–1.03.
- **Simulations, all detected:** trisomy 21 (ratio 1.48), XXY, 45,X, and a 30 % mosaic trisomy 18 (ratio 1.13,
  "partial gain").

| Step | Time | Memory |
|---|---|---|
| CNV calls, one sample, 6-sample panel (command line) | 11 s | 0.50 GiB |
| CNV calls in Galaxy, 9 samples mapped over one collection (panel = the other 8) | 25–27 s per job (with `samtools faidx`), 93 s wall | — |
| Clinical report with the CNV inputs (HG002) | 7.2 s (6.6 s without) | 1.22 GiB (1.16 without) |
| VCF workflow (release 0.7) on HG002 in Galaxy with the CNV outputs and both parents' ratios | all 16 steps ok; the report has 17 CNV rows | — |

The settings (`p_cnv` 1e-4, Student-t df 10, one principal component) favour precision. A higher `p_cnv` (1e-3)
found 3-target heterozygous deletions about twice as often but added 25 non-inherited 1–2-target deletions in
HG001.

### CNVs of one or two exons (wes_cnv 0.3.0, report 0.34.0; tested, not adopted)

ROADMAP item 16. `wes_cnv` 0.2 almost never calls a CNV of one or two targets. Its hidden Markov model charges an
entry penalty made for runs of targets (`p_cnv` 1e-4), and one or two targets rarely outweigh it. Two changes were
tried, as command-line options of `wes_cnv.py` (not in the Galaxy form):
- **`--short-bf B`:** a second pass over every window of 1 or 2 targets that the model left normal. Two targets
  must be ≤ 20 kb apart and both must point the same way. The window is called on its own when its log10 Bayes
  factor against the normal copy number is ≥ B; overlapping windows are taken greedily. Such a call is high
  confidence only with log10 BF ≥ `--short-high`, outside segmental duplications, without missing-copy evidence
  and absent from the panel.
- **`--ref-select best`:** a reference set matched to the sample, as ExomeDepth does. These are the panel samples
  whose normalised depth correlates best with the sample's, as many as minimise the spread of its ratios (at least
  3).

Scripts: [`tests/cnv_small_eval.py`](tests/cnv_small_eval.py).
- **Simulations:** 200 events of 1 or 2 usable targets per run (autosomal, panel depth ≥ 30, outside segmental
  duplications), cycling heterozygous deletion, homozygous deletion and duplication, with reads thinned or added as
  in the section above.
- **Truth:** GIAB v5.0q deletions (HG002) or assembly deletions (HG005's HPRC assembly, `tests/sv_truth.py`) that
  remove ≥ 50 % of a target inside the benchmark (callable) region.
- **Depths:** the 9 GIAB IDT exomes at **100×** (Google Brain's 100× FASTQs; bwa mem 0.7.19,
  `samtools fixmate`/`sort`/`markdup`, mosdepth Q20 over the 203,135 targets). Each is evaluated against a panel
  of 6 samples, relatives left out.

**Selection rule**, written down before any 100× score was seen:
1. **Scan threshold:** the smallest `--short-bf` whose 1–2-target deletion calls inside HG002's benchmark are
   ≥ 50 % true (≥ 10 calls). If none qualifies, the scan stays off.
2. **High confidence:** the smallest `--short-high` whose high-confidence short calls are ≥ 80 % true (≥ 5 calls).
   If none qualifies, no short call is ever high confidence.
3. **Reference set:** `best` only if it keeps rule 1's precision and lowers the number of calls.

Held out, scored once: HG005 (assembly truth) and simulations in HG001 and HG005.

**Tuning: HG002 at 100×** (24 truth deletions of 1–2 targets; simulations: two runs, 75 heterozygous and 75
homozygous single-target deletions, 72 single-target duplications):

| Setting | Truth 1–2 targets found | 1–2-target deletion calls true | Het. del. 1 target | Het. del. 2 targets | Hom. del. 1 target | Dup. 1 target | Calls (1–2 targets) | Time | Memory |
|---|---|---|---|---|---|---|---|---|---|
| **0.2 / 0.3 default (no scan)** | 0 / 24 | 2 / 6 | 2 / 75 (3 %) | 21 / 59 | 28 / 75 | 4 / 72 | 60 (20) | 9.3 s | 0.46 GiB |
| scan, B = 3 | 3 / 24 | 7 / 75 (9 %) | 22 / 75 | 48 / 59 | 57 / 75 | 21 / 72 | 196 (156) | 14.9 s | 0.46 GiB |
| scan, B = 4 | 2 / 24 | 4 / 23 (17 %) | 10 / 75 | 36 / 59 | 48 / 75 | 9 / 72 | 98 (58) | 14.9 s | 0.46 GiB |
| scan, B = 5 | 0 / 24 | 2 / 8 (25 %) | 5 / 75 | 25 / 59 | 38 / 75 | 4 / 72 | 67 (27) | 14.9 s | 0.46 GiB |
| `best`, no scan | 0 / 24 | 1 / 7 | 2 / 75 | 22 / 59 | 27 / 75 | 4 / 72 | 74 (26) | 9 s | 0.46 GiB |
| `best`, scan B = 5 | 1 / 24 | 3 / 12 (25 %) | | | | | 84 (36) | 15 s | 0.46 GiB |

No threshold reached 50 % (rule 1), no short call was high confidence in more than 2 cases (rule 2), and `best`
added calls (rule 3). **The defaults are unchanged.** The simulated events added at most 1 call elsewhere (3 in
HG001 with the scan); the scan's false calls are the real data's own outlying targets.

**Held out at 100×**, with the chosen setting and, for comparison only, the scan at B = 4:

| Sample | Setting | Truth 1–2 targets found | 1–2-target deletion calls true | Het. del. 1 target | Het. del. 2 targets | Dup. 1 target | Calls (1–2 targets) |
|---|---|---|---|---|---|---|---|
| HG005 | default | 0 / 3 | 0 / 3 | 4 / 77 (5 %) | 18 / 57 | 1 / 79 | 61 (16) |
| HG005 | scan, B = 4 | 1 / 3 | 1 / 14 | 14 / 77 | 35 / 57 | 7 / 79 | 99 (54) |
| HG001 | default | | | 3 / 83 (4 %) | 21 / 51 | 3 / 67 | 110 (60) |
| HG001 | scan, B = 4 | | | 10 / 83 | 35 / 51 | 10 / 67 | 274 (224) |

**Why.** The 24 HG002 deletions are mostly not the clean single-exon events a clinic looks for:
- Several are common polymorphisms (GBP3, LCE3B/LCE3C, OR51A2/OR51A4, KRT77). Panel samples carry them too, so the
  panel's spread there is wide or its median falls below the minimum depth, and the target is dropped.
- Others are hemizygous on a male X, lie in segmental duplications (ANKRD36/ANKRD36B, SPDYE3, TUBA3C, the
  Williams region), or remove
  targets of 3–30 bp.
- The one heterozygous deletion of a long (939 bp) target, ERVV-1 on chr19, is found (ratio 0.51).

At 100× the per-target noise is about 0.10 in ratio. A heterozygous single-target loss is 5 standard deviations
deep, which the Student-t tails (df 10) turn into about log10 BF 3. Real outlying targets reach the same, so
precision stays at 10–25 % whatever the threshold.

**Other data.**
- **GIAB at 50×** (HG002, panel of 6): the default found 0 / 67 single-target heterozygous deletions and 0 / 24
  truth deletions. The scan at B = 3 found 8 / 67, and 7 / 65 of its 1–2-target deletion calls were true.
- **The laboratory's Twist exomes** (L1, L2 of the 12; 112–157×; panel of the other 11; one simulation run):
  - Default: 11 / 39 and 2 / 38 single-target heterozygous deletions found.
  - Scan, B = 4: 23 / 39 and 16 / 38, but 100 and 118 calls instead of 62 and 52.
  - Without truth their precision cannot be measured.

**Disclosed.**
- The plan (ROADMAP) was tuning on HG002 at 50×. The 50× grid and the two lab exomes were run first and seen
  before the rule was written; the 100× evaluation and the rule came after them.
- Only 2 of the 12 lab exomes were scored, since the scan was not adopted.
- Duplicates were marked with `samtools markdup` instead of Picard for the 100× depths.

**Cost of the 100× depths:** bwa mem + markdup 7–9 min and 33–37 GB per exome (48 threads); mosdepth 52 s and
2.1–2.9 GB.

In the report (0.34.0), the CNV section, the methods and the plain-language "not detected" list now give these
figures: deletions of one or two exons are not detected, and none of 24 known ones were found at 100×.

**In Galaxy** (release 0.35):
- **Tool test:** wes_cnv 0.3.0 passes its own test (5 s).
- **HG001 at 50×** (panel HG002-HG007): 23 s; 51 calls, 27 of them high confidence. This is identical to 0.2 on the
  command line.
- **VCF workflow:** with these calls, all 16 jobs ok in 822 s (report 40 s).
- **Report:** the CNV section and the methods state the limit, and the plain-language summary states 404 of 404
  finding rows.

### Automated ACMG/AMP classification (report 0.8.0, ClinVar ≥ 2 stars)

**Test set.** 30,000 ClinVar (2026-11) SNVs and indels ≤ 50 bp on 1–22 and X, with review status ≥ 2 stars:
- 15,000 pathogenic/likely pathogenic and 15,000 benign/likely benign;
- up to 5,000 of each side from expert panels or practice guidelines (3–4 stars).

**Method.** The variants were written as one heterozygous pseudo-sample and run through the VCF workflow (release
0.8: SnpEff, gnomAD, AlphaMissense, SpliceAI).
- 27,393 remained after the workflow's target and quality filters.
- They were classified without phenotype terms, so PP4, PM3 and PS2/PM6 are unused.
- The classifier never sees the variant's own ClinVar class. PS1, PM5 and PM1 do use other ClinVar records at the
  same or nearby residues, as in a real run.
- Odd chromosomes and X were used for tuning; even chromosomes were held out.

Scripts: [`tests/acmg_clinvar_set.py`](tests/acmg_clinvar_set.py), [`tests/acmg_clinvar_eval.py`](tests/acmg_clinvar_eval.py).

| Variants | ClinVar P/LP (n) | → P/LP | → VUS | → LB/B | ClinVar B/LB (n) | → LB/B | → VUS | → P/LP | Time | Memory |
|---|---|---|---|---|---|---|---|---|---|---|
| Tuning half (odd, X) | 9,721 | 72.7 % | 27.2 % | 0.1 % | 8,081 | 37.1 % | 62.8 % | 0.1 % | 5 s | 0.80 GiB |
| **Held-out half (even)** | 5,021 | **71.8 %** | 28.1 % | 0.1 % | 4,570 | **43.2 %** | 56.7 % | **0.1 %** | 5 s | 0.80 GiB |
| Held out, 3–4 stars | 1,080 | 60.5 % | 39.4 % | 0.2 % | 704 | 57.1 % | 42.8 % | 0.1 % | | |
| All | 14,742 | 72.4 % | 27.5 % | 0.1 % | 12,651 | 39.3 % | 60.6 % | 0.1 % | 5 s | 0.80 GiB |

Time and memory cover classifying the whole set on one core, including loading GenCC, constraint, dosage and
the ClinVar residue table.

**By consequence.** Held-out variants with gnomAD < 1 % or absent; the cells give the share called on the correct
side and, after the slash, the wrong side:

| Consequence | ClinVar P/LP | → P/LP / → LB/B | ClinVar B/LB | → LB/B / → P/LP |
|---|---|---|---|---|
| Loss of function | 3,570 | 88.2 % / 0 % | 17 | 17.6 % / 17.6 % |
| Missense | 1,292 | 35.1 % / 0.5 % | 633 | 50.1 % / 0.2 % |
| In-frame indel, stop loss | 51 | 0 % / 0 % | 30 | 30.0 % / 0 % |
| Synonymous | 11 | 0 % / 0 % | 2,160 | 19.4 % / 0 % |
| Intronic, splice region | 81 | 0 % / 0 % | 657 | 28.2 % / 0 % |
| UTR, non-coding | 14 | 0 % / 0 % | 28 | 39.3 % / 0 % |

Common benign variants (gnomAD ≥ 1 %) were called LB/B by BA1 or BS1: 98 % of the 1,045 held-out ones.

**Evidence codes on the held-out half.** Each code's likelihood ratio is its share of P/LP divided by its share of
B/LB. Tavtigian's scale expects about 2.1 for Supporting, 4.3 Moderate, 19 Strong and 350 Very strong.

| Group | Likelihood ratios |
|---|---|
| Pathogenic, at or above their strength | PVS1 478; PVS1_Strong 196; PVS1_Moderate 34; PP3_Strong 350; PP3_Moderate 15; PP3_Supporting 3.7; PM5 59; PM1_Supporting 73; PS1 (no B/LB) |
| Pathogenic, weaker than their strength | PM2_Supporting 1.9; PM4 1.5; PP2 1.4 |
| Benign | BP4_Supporting 0.05; BP4_Moderate 0.03; BS2_Supporting 0.01; BP7, BS1 and BA1 0 (no P/LP) |

(Since release 0.58 PM1 is given at Moderate, since 0.57 PP2 depends on the gene's ClinVar missense variants and since 0.56 PM4 of in-frame changes depends on the affected residues; see below.) PM4 was weak mainly because of two benign regions that gene-specific rules exclude: the MECP2 C-terminal in-frame
deletions and RPGR exon ORF15. PM4 and PP2 cannot make a variant LP without other evidence.

**Tuning: the transcript for PVS1.** At first the classifier used SnpEff's first annotation, which is often a minor
isoform. It also relied on SnpEff's INFO/NMD, which is rarely written. The classifier now:
- takes the principal transcript (the longest protein the variant hits);
- predicts NMD for stops before the penultimate exon;
- skips splice sites of UTR introns.

On the tuning half this raised P/LP called P/LP from 41.6 % to 72.7 %. B/LB called P/LP fell from 0.2 % to 0.1 %.

**Remaining errors.** Most benign LoF variants that still reach LP are known PVS1 exceptions, which need gene-specific
VCEP rules or RNA evidence:
- BRCA1 c.594-2A>C: exon 10 is skipped in frame;
- a NOTCH2 exon 1 frameshift;
- a frameshift near the end of RYR1.

Pathogenic missense variants mostly stay VUS: the evidence that would lift them (functional assays, case counts,
segregation) is not in a VCF.

| Step | Time | Memory |
|---|---|---|
| Annotating the 30,000 variants in Galaxy | SpliceAI 4,970 s on CPU (16 slots; GPUs busy); SnpEff 137 s; bcftools 38 s | — |
| Clinical report on HG002, all inputs (median of 3) | 0.8.0: 12.0 s; 0.7.0: 11.8 s | 1.55 GiB, both |
| Report 0.8.0 on HG002 in Galaxy | 26 s | — |

In the HG002 Galaxy report, the automated class and its codes appear for every candidate, review and carrier
finding: 6 LP, 12 VUS.

### Uniparental disomy and parental origin (report 0.9.0, GIAB trios)

**Method.** UPD leaves the proband without one parent's alleles over a chromosome or segment. The report counts
the common SNVs (gnomAD ≥ 1 %, QUAL ≥ 30, depth ≥ 20) where the proband lacks a parent's allele:
- the proband is homozygous for an allele that parent lacks; or
- in targets the proband covers at ≥ 20×, the parent is homozygous for an allele the proband lacks.

A maximum-scoring run per chromosome and parent is tested against the trio's genome-wide Mendelian-error rate. The
exclusion rate is 30 % for isodisomy and 10 % for heterodisomy, and the better of the two is kept. A run is
reported when it has log10 LR ≥ 10, ≥ 5 excluding sites and spans ≥ 2 Mb.

**Data.** The three GIAB trios of the trio validation (HG002, HG005, HG001), with the children's annotated VCFs and
the parents' FreeBayes calls. Simulations replaced the proband's genotypes, inside the proband's ≥ 20× targets,
with genotypes drawn from the parents' real calls:
- **isodisomy:** homozygous for a random allele of the donor parent at each site;
- **heterodisomy:** the donor parent's genotype;
- **trisomy:** both donor alleles plus one allele of the other parent, with the read fraction drawn at depth 40.

Odd chromosomes and X were used for tuning and even chromosomes held out. Scripts:
[`tests/upd_trio_sim.py`](tests/upd_trio_sim.py), [`tests/upd_sim_vcf.py`](tests/upd_sim_vcf.py).

| Simulated event (2 donors × 3 trios) | Tuning half | Held-out half |
|---|---|---|
| Whole-chromosome isodisomy (tuning: 1, 7, 11, 15; held out: 2, 6, 14, 16, 20, 22) | 24 / 24 | **36 / 36** |
| Whole-chromosome heterodisomy | 24 / 24 | **36 / 36** |
| Isodisomic segment, 8–31 Mb (11p15, 15q11–q13; 6q24, 14q32, 20q13) | 12 / 12 | **18 / 18** |
| Heterodisomic segment, 8–31 Mb | 4 / 12 | 3 / 18 |
| Trisomy, parent of the extra copy (tuning: 13, 15, 21; held out: 16, 18, 22) | 18 / 18 | **18 / 18** |
| Calls on other chromosomes during the simulations | 0 | 0 |
| **Real trios: UPD calls** (highest background log10 LR 3.9; threshold 10) | 0 of 3 | |

- **Trisomy origin:** the proband's read fraction of the mother's allele was 0.65–0.70 for an extra maternal copy
  and 0.32–0.35 for an extra paternal one. Unchanged chromosomes gave 0.48–0.52, reported as "unclear".
- **X origin:** both males (HG002, HG005) carry an X only from the mother (97–100 % of informative sites, 0 % for the
  father); HG001 carries one from each parent (100 %, 99 %).
- **Short heterodisomic segments** are the limit: inside them a parent's allele is missing at only ~10 % of
  informative sites.

**Tuning.** Before tuning, the real HG002 trio gave 5 false UPD runs (log10 LR 10–43). All were dense clusters of
Mendelian errors at a single locus: HLA-DRB at 6p21, IGH at 14q32, protocadherins at 5q31, and inherited deletion
polymorphisms, each spanning 0–0.7 Mb. Two changes removed them:
- excluding sites within 100 kb of the previous one now count once;
- a run must span ≥ 2 Mb.

That costs no detection of whole chromosomes or of isodisomic segments. A second model at a 10 % exclusion rate was
then added for heterodisomy. In HG002's tuning run it had missed whole-chromosome maternal heterodisomy 15; with the
second model no whole-chromosome event was missed.

**End-to-end.** The report CLI was run on HG002's VCF with maternal isodisomy 15 imposed from HG004's calls, with
both parents' VCFs and BAMs, CNV calls and ROH. The summary, section 9 and the TSV reported
"maternal isodisomy of chromosome 15, 20.5–101.7 Mb (Prader-Willi syndrome)", log10 LR 127, and nothing else. On
the real HG002 trio the report says "No uniparental disomy found".

| Step | Time | Memory |
|---|---|---|
| UPD scan, one trio (after the VCFs are loaded) | 0.3 s | — |
| Loading the trio and the coverage for the scan | 8.3–8.9 s | 1.25 GiB |
| Clinical report on the HG002 trio (parents' VCFs and BAMs, CNV, ROH; median of 3) | 0.9.0: 15.3 s; 0.8.0: 15.2 s | 1.70 GiB; 1.68 GiB |
| Report 0.9.0 on the HG002 trio in Galaxy (workflows release 0.9, 0 upgrade messages on import) | 29 s; "No uniparental disomy found" | — |

### Reanalysis: changes since a previous report (report 0.10.0, GIAB exomes)

**Data.** The nine GIAB IDT exomes (HG001–HG007, NA12891, NA12892), with the inputs of each sample's last report
job.
- **Controlled test:** each annotated VCF was re-annotated with the ClinVar release of 2024-11-03 (bcftools: the
  CLN* fields removed, then annotated from the archived release), and the report run on it. Then 0.10.0 ran on
  the current VCF (ClinVar 2026-11-15) with that report as the previous one. Only ClinVar differs between the two
  runs, so every change has a known cause.
- **Real history:** reports from earlier pipeline and report versions in the Galaxy histories.

[`tests/reanalysis_eval.py`](tests/reanalysis_eval.py) checks each diff independently of the tool's code. It
expects:
- every variant either report lists whose CLNSIG differs between the two VCFs;
- every finding whose categories differ between the two reports.

Every "ClinVar X (was Y)" reason must quote the two VCFs.

| ClinVar 2024-11 → 2026-11, 9 exomes | Result |
|---|---|
| Expected changes found | **167 / 167** (0 missed, 0 not expected) |
| ClinVar reasons matching both VCFs | **102 / 102** |
| Same report given as the previous one: changes listed | **0** in 9 / 9 |
| Changes to reported results (diagnostic, SF, de novo, UPD, P/LP CNV) | 5 (2 new diagnostic findings) |
| Changes to findings to review | 38 |
| Changes to other listed variants (associations, drug response, candidates not fitting the inheritance) | 124 |

What two years of ClinVar changed:
- **New diagnostic findings:** in NA12891, *GABRB3* p.Met136Val and *SPEN* p.Arg758* went from candidates to
  diagnostic findings, as ClinVar classified them pathogenic.
- **Dropped findings:** common variants with old pathogenic submissions without assertion criteria (*PERM1*
  1:976215 in all nine exomes, *CDCA8*, *GBP1*, *ITPKB*) left the review tables, now benign or conflicting.
- **Other changes:** classifications on HG002's de novo variants (*DNMT3A*, *STAB1*: now VUS). Each change states
  its ClinVar values before and after.
- **Variants ClinVar did not list in 2024:** 65 of the changes are new to ClinVar, mostly drug-response and
  association records. They show as "not in the previous report", since a TSV holds only what a report listed.

**Same-person check.** A previous report's listed variants were compared with the current calls, at the same
genotype. There are 414 pairs (46 TSVs × 9 VCFs): 46 of the same person, including reports from earlier pipeline
versions and an older HiSeq exome of HG001 (NIST7035), and 368 of other people. The threshold was set on the
HG002 and HG005 families and tested on the HG001 family:

| Pairs | Tuning (HG002, HG005 families) | Held out (HG001 family) |
|---|---|---|
| Same person: share with the same genotype | 0.72–1.00; 30 / 30 pass at ≥ 0.65 | 0.82–1.00; **16 / 16** pass |
| Parent, child or unrelated | ≤ 0.58 (parent/child), ≤ 0.40 (unrelated); 240 / 240 flagged | ≤ 0.54; **128 / 128** flagged |

Rare variants alone do not work: a report lists only 4–20, and a parent or child shares up to 75 % of them.

**Real history.** The single-sample reports of 2026-11-14 and 2026-11-15 (earlier pipeline and report versions) as the previous report of today's reports:

| Previous report | Results or findings to review: new / changed / dropped | Other changes | Same person |
|---|---|---|---|
| HG002, 2026-11-15 | 24 / 7 / 0 (the de novo and trio analysis, ACMG classes and PharmCAT came later) | 32 | 96 % |
| HG005, 2026-11-15 | 13 / 10 / 0 | 71 | 75 % |
| HG001, 2026-11-15 | 12 / 6 / 0 | 15 | 100 % |
| HG001, NIST7035 HiSeq exome (2026-11-14) | 13 / 9 / 2 | 47 | 82 % |
| HG005's report given for HG002 | warning: "probably of another sample" | — | 31 % |

| Step | Time | Memory |
|---|---|---|
| Report on the HG002 trio, 0.9.0 → 0.10.0 → 0.10.0 with a previous report (mean of 2; host shared with a mapping job) | 18.9 s → 19.1 s → 19.3 s | 1.70 → 1.70 → 1.71 GiB |
| Report 0.10.0 in Galaxy on HG002 with its 2026-11-15 report (workflows release 0.10, 0 upgrade messages on import) | 34 s; 24 new, 7 changed, 0 dropped | — |

### Knowledge sources and ACMG classification (report 0.11.0, ClinVar ≥ 2 stars)

Report 0.11 adds MANE transcripts, curated gene-disease associations (ClinGen, G2P, Orphanet), the ClinGen expert
panels' rules (CSpec) and classifications (ERepo), REVEL, MaveDB functional assays, Collins dosage scores, gnomAD
exome CNVs and UniProt features. Each one was added in turn on the ClinVar benchmark of section 7 (report 0.8.0),
rebuilt from the 2026-11 ClinVar release: 30,000 ≥ 2-star SNVs and indels, run through the VCF workflow release 0.10;
17,802 tuning (odd chromosomes and X) and 9,591 held-out (even) variants passed its filters. REVEL was added to the
annotated VCF with `bcftools annotate`. Two choices were made on the tuning half only: how to combine AlphaMissense
and REVEL, and which VCEP strength caps to apply (below).

Held-out half; each cell is the share called on the correct side / the wrong side (P/LP called LB/B, or B/LB called
LP/P):

| Step (cumulative) | ClinVar P/LP (5,021) | ClinVar B/LB (4,570) | Expert panel P/LP (1,080) | Expert panel B/LB (704) | Time | Memory |
|---|---|---|---|---|---|---|
| Report 0.10 rules (AlphaMissense) | 71.8 % / 0.1 % | 43.2 % / 0.1 % | 60.5 % / 0.2 % | 57.1 % / 0.1 % | 4 s | 0.81 GiB |
| + MANE transcripts | 72.3 % / 0.1 % | 43.3 % / 0.0 % | 61.0 % / 0.2 % | 57.1 % / 0.1 % | 4 s | 0.82 GiB |
| + curated gene-disease | 72.2 % / 0.1 % | 43.2 % / 0.0 % | 61.0 % / 0.2 % | 57.1 % / 0.1 % | 5 s | 0.84 GiB |
| + VCEP rules | 71.5 % / 0.1 % | 46.2 % / 0.0 % | 59.8 % / 0.2 % | 71.4 % / 0.0 % | 5 s | 0.84 GiB |
| + REVEL first | 73.2 % / 0.1 % | 46.0 % / 0.0 % | 66.5 % / 0.3 % | 68.3 % / 0.1 % | 4 s | 0.84 GiB |
| **+ MaveDB (report 0.11)** | **73.4 % / 0.2 %** | **46.3 % / 0.0 %** | **67.4 % / 0.6 %** | **70.3 % / 0.1 %** | 6 s | 0.84 GiB |

Tuning half, same steps: P/LP 72.7 → 74.9 %, B/LB 37.1 → 43.6 %, wrong side 0.1-0.2 % throughout. Time and memory:
classifying one half on one core, with loading.

- **MANE.** Several loss-of-function calls were on minor isoforms and are intronic on the MANE transcript. In the
  GIAB exomes this removed PVS1 from five variants (PIGQ, PTPN4, AP1S1, CLPB, SPINK2), two of them LP before. They
  are now flagged "loss of function only on other transcripts".
- **REVEL and AlphaMissense.** Three ways to combine the two calibrated predictors were compared on the tuning half,
  with MANE, the curated diseases and all VCEP caps (one predictor per variant, as ClinGen requires): AlphaMissense
  only gave 69.3 % P/LP and 42.9 % B/LB on the correct side; both must agree, 68.4 % and 41.6 %; REVEL first, with
  AlphaMissense where REVEL has no score, 70.4 % and 41.7 %. REVEL first was chosen.
- **VCEP strength caps.** Applying every cap of the 129 genes' specifications lost 4.5 points of pathogenic recall on
  the tuning half. 351 variants dropped from P/LP, mainly in GCK, FBN1 and LDLR, because many specifications allow
  PP3 only at Supporting (written before the 2022 calibration of REVEL and other predictors) and define PM1 by their
  own domains. On the tuning half, keeping the calibrated PP3/BP4 strengths and the report's own PM1_Supporting, but
  applying the panels' frequency cut-offs and code removals, kept 73.9 % of P/LP (74.9 % without any VCEP rules) and
  42.1 % of B/LB (35.2 % without). This mode is the default (`VCEP_KEEP_STRENGTH`).
- **MaveDB.** Clinically calibrated assays gave PS3 or BS3 to 55 held-out variants; 49 agreed with ClinVar's side.
  Most calibrations are built from ClinVar classifications, so this agreement is an upper bound.
- **Genomic HGVS names.** The report's 3'-shifted genomic names were compared with the ClinGen Evidence Repository's
  for its 11,868 classified variants with a ClinVar record: identical for 11,865 (10,410 SNVs, 958 of 961 deletions,
  427 insertions/duplications, 70 delins). Two of the three differences are ERepo naming a deletion at its 5'
  position; the report also looks that name up.

On the three GIAB exomes (0.10 against 0.11 with all inputs):
- REVEL now also selects missense candidates (REVEL ≥ 0.773, PP3_Moderate, like AlphaMissense ≥ 0.906): HG002
  gained 4 candidates and lost 1, HG005 gained 5 and lost 1, HG001 gained 2 and lost 2;
- 10 automated classes changed: 7 de novo or possibly de novo missense variants moved between VUS and LB with REVEL's
  BP4 (6 to LB, 1 to VUS); AP1S1 and CLPB went from LP to VUS (PVS1 on a minor isoform only, MANE); PLG p.Lys38Glu
  in HG001 went from LB to VUS (REVEL gives no BP4);
- CFAP74 p.Arg218Trp in HG005 moved from *ClinVar P/LP to review* to *carrier*: the curated diseases of CFAP74 are
  recessive only;
- none of the GIAB variants has an ERepo classification or MaveDB data.

| Clinical report, all inputs (median of 3) | 0.10.0 | 0.11.0 |
|---|---|---|
| HG002 | 16.2 s, 1.70 GiB | 24.1 s, 1.88 GiB |
| HG005 | 15.7 s, 1.52 GiB | 24.7 s, 1.70 GiB |
| HG001 | 13.0 s, 1.50 GiB | 21.1 s, 1.68 GiB |

### Mosaic variants (wes_mosaic 0.1.0, report 0.19.0)

**Truth by mixing** (`tests/mosaic_eval.py`): the coding-exon reads of one GIAB parent plus a subsample of the other
parent's reads at 5, 10, 20 and 40 % of the total. The minor parent's SNVs that the major one lacks, inside both
GIAB v4.2.1 benchmark regions (48 Mb) and rare in gnomAD (AF < 0.001, like real mosaic variants), are the truth:
heterozygous ones at about half the fraction. The pure major exome gives the calls of a sample without mosaicism.
Tuning: HG003 + HG004 (674 rare heterozygous SNVs); held out: HG006 + HG007 (1,344). The panel of normals: sites with
candidates in ≥ 2 of three unrelated exomes (HG001, NA12891, NA12892; 9,967 sites).

How the settings came about: the first criterion (most variants found at about 5 % with at most 5 calls in the pure
exome) could not be met. At the exomes' median depth of about 60 reads at these sites a 5 % allele has 3 reads,
and no combination got the pure exome below 8 calls. After seeing the trade-off below, the criterion was changed to
the most variants found at about 10 % (20 % mixture) with at most 20 calls in the pure exome (a review budget per
exome), the truth was restricted to rare variants (the gnomAD filter removes common ones by design) and the panel of
normals was added. The tuning chose ≥ 6 reads, error 0.2 %, p ≤ 1e-6, 1–25 %, both strands, segmental duplications
and the panel of normals dropped, clusters kept (dropping them lost true variants).

| Held-out pair (HG006 + HG007) | Rare heterozygous variants found | Precision | Pure exome (HG006) | Time per exome | Memory |
|---|---|---|---|---|---|
| ~2.5 % allele fraction (5 % mixture) | 9/1,344 (0.7 %) | 43 % | 12 calls (0.25 per Mb) | 150 s median scan; 287 s for 53 Mb with all filters | 0.64 GB |
| ~5 % (10 % mixture) | 113/1,344 (8.4 %) | 89 % | | | |
| ~10 % (20 % mixture) | 547/1,344 (40.7 %) | 97.7 % | | | |
| ~20 % (40 % mixture) | 978/1,344 (72.8 %) | 96.4 % | | | |

Tuning pair (HG003 + HG004): 37.1 % at about 10 % and 66.5 % at about 20 %, 20 calls in the pure exome (0.42 per
Mb). The production run with the panel-of-normals file reproduced the held-out 40 % result exactly (978 of 1,344;
36 calls outside the truth). The trade-off on the tuning pair (pure-exome calls → variants found at ~5 / 10 / 20 %):
8 calls → 3 / 70 / 368; 17 calls → 29 / 225 / 435. A larger panel of normals removes more artefacts; deeper
sequencing lowers the reachable allele fraction.

**Galaxy**: `wes_mosaic` 0.1.0 on the HG001 exome (all coding exons, 33.7 Mb; germline calls, gnomAD, segmental
duplications and the panel of normals given) took 69 s and gave 29 calls (median depth 102, detectable from about
6 % allele fraction). HG001 is one of the three panel-of-normals exomes, so the count is optimistic. Fourteen of
the calls were clustered alleles in highly polymorphic genes outside the benchmark regions (HLA-C 6, MUC6 4,
MUC19, MUC21, SSC5D, DSPP), which the evaluation did not cover: read clusters there are mapping artefacts or
unresolved alleles more often than mosaicism. The VCF workflow 0.19 on HG001 with these outputs ran 16/16 jobs ok
(835 s); the report lists the 29 calls (8 in GenCC disease genes, clustered ones last) and puts the 7 unclustered
disease-gene calls into the findings table.

### Laboratory panel of normals for mosaic calls (wes_mosaic 0.2.0, Twist Exome 2.5)

With the GIAB panel (three IDT exomes) the laboratory's good Twist exomes of run 261008 gave 20-150 possible
mosaic calls each, most of them sites that recur across the kit's exomes. The panel was rebuilt from the
laboratory's own exomes. **Data**: the 11 good exomes (L10, an 8× exome, left out; all 55 pairs unrelated by
`wes_identity`), each scanned once with `wes_mosaic --all` and no panel on its DRAGEN BAM
([`tests/mosaic_pon_scan.sh`](tests/mosaic_pon_scan.sh)). The panels were then applied in
[`tests/mosaic_pon_eval.py`](tests/mosaic_pon_eval.py). Tuning exomes: L1-L6; held out: L7, L8, L9, L11, L12.
Every panel used on an exome was built without that exome (leave-one-out; for a mixture, without both exomes).

- **Pure exomes**: the calls of an exome without known mosaicism, nearly all of them artefacts to review.
- **Truth inside the panel**: for every ordered pair of exomes in the same group, the minor exome's PASS heterozygous
  SNVs that the major exome lacks, inside the coding regions and rare in gnomAD (AF < 0.001), are the variants a
  mixture would carry at a low fraction. The share of them at panel sites bounds the recall a panel can cost.
- **Read mixtures** ([`tests/mosaic_pon_mix.sh`](tests/mosaic_pon_mix.sh)): the coding-exon reads (CDS ± 50 bp) of
  two exomes merged so that the minor one makes up 20 % or 40 % of the reads (samtools subsample, seed 7), on
  chromosomes 1-6 only, because the system disk could not hold whole-exome slices. Truth as above, on chromosomes
  1-6. Tuning: L4 + 20/40 % L2 (117 truth variants); held out: L7 + 20/40 % L12 (190).

**Rule fixed before scoring, and the change made after seeing the mixtures.** The rule was: among panels of sites
with candidates in at least 2, 3, 4 or 5 of the other exomes, take the one with the fewest median calls on the
tuning exomes, provided at most 2 % of the tuning truth falls inside it. Only 5 met the bound (1.59 %; 4 gave 2.08 %),
and the GIAB panel already in use would fail it too (2.82 %). The mixtures then showed that the bound measures
the wrong thing. Truth variants at panel sites were never callable in the first place: in all four mixtures, no
Twist panel removed a single variant that was found without it, while ≥ 2 left 2-3 times fewer other calls than
≥ 5. The laboratory panel therefore uses **≥ 2**, chosen after seeing the mixtures, including the held-out pair,
and the held-out pure exomes. This is disclosed as a change after results, so the ≥ 2 numbers below are not a
clean held-out estimate.

| Pure exome (group) | No panel | GIAB panel | GIAB + lab ≥ 5 | GIAB + lab ≥ 2 | Scan time (no panel) | Peak memory |
|---|---|---|---|---|---|---|
| L1 (tuning) | 203 | 115 | 75 | 28 | 806 s | 0.28 GB |
| L2 (tuning) | 169 | 63 | 40 | 11 | 535 s | 0.28 GB |
| L3 (tuning) | 222 | 95 | 71 | 18 | 977 s | 0.28 GB |
| L4 (tuning) | 123 | 48 | 31 | 13 | 421 s | 0.28 GB |
| L5 (tuning) | 258 | 150 | 107 | 37 | 1,124 s | 0.28 GB |
| L6 (tuning) | 215 | 116 | 73 | 15 | 1,014 s | 0.28 GB |
| L7 (held out) | 120 | 47 | 36 | 9 | 110 s | 0.28 GB |
| L8 (held out) | 223 | 116 | 80 | 56 | 989 s | 0.28 GB |
| L9 (held out) | 81 | 20 | 12 | 8 | 128 s | 0.28 GB |
| L11 (held out) | 171 | 70 | 47 | 13 | 329 s | 0.28 GB |
| L12 (held out) | 82 | 36 | 29 | 10 | 74 s | 0.28 GB |

The leave-one-out panels held 33-40 thousand sites at ≥ 2 and 4.5-5.2 thousand at ≥ 5, before the GIAB sites were
added. Scans ran 4 at a time with 16 threads each on the galaxy host, on the full DRAGEN BAMs (memory: maximum
resident size of the scan and its pipes, 283-286 MB). Times vary with how busy the host was, not only with BAM size.

| Truth inside the panel | GIAB | Lab ≥ 2 | Lab ≥ 3 | Lab ≥ 4 | Lab ≥ 5 |
|---|---|---|---|---|---|
| Tuning pairs (12,725 truth variants) | 2.82 % | 3.92 % | 2.90 % | 2.08 % | 1.59 % |
| Held-out pairs (8,610) | 2.87 % | 5.11 % | 4.26 % | 3.46 % | 2.60 % |

| Mixture (chromosomes 1-6) | Truth | No panel: found / other calls | GIAB | GIAB + lab ≥ 5 | GIAB + lab ≥ 2 | Scan time, memory |
|---|---|---|---|---|---|---|
| L4 + 20 % L2 (tuning) | 117 | 41 / 49 | 41 / 31 | 41 / 23 | 41 / 8 | 76-129 s, 0.28 GB |
| L4 + 40 % L2 (tuning) | 117 | 76 / 79 | 76 / 50 | 76 / 39 | 76 / 12 | |
| L7 + 20 % L12 (held out) | 190 | 69 / 69 | 69 / 36 | 69 / 30 | 69 / 11 | |
| L7 + 40 % L12 (held out) | 190 | 127 / 81 | 126 / 45 | 126 / 38 | 126 / 16 | |

At 20 % of the reads, the minor exome's heterozygous variants sit at about 10 % allele fraction, so 35-36 % of them
were found. At 40 % (about 20 % allele fraction) 65-67 % were found, close to the GIAB validation above (41 % and 73 %).
The one variant lost in the held-out 40 % mixture was removed by the GIAB panel, not by the laboratory's. The Twist
panels alone, without the GIAB sites, also kept every found variant. The evaluation itself took 85 s and
0.26 GB. The production panel holds the sites with candidates in ≥ 2 of all 11 exomes (41,739), plus the GIAB
panel's 8,286 other sites, so 50,025 sites in total:

    build_mosaic_pon.py --min-samples 2 --add giab_mosaic_pon.vcf mosaic_pon_twist_lab.vcf scan/L{1..9,11,12}.tsv

**Limits.**
- The panels were built from exomes of the same sequencing run they were tested on. Exomes of later runs may carry
  run-specific artefacts that no panel built from this run removes.
- Up to 5 % of true mosaic sites lie at panel sites. Such a site could be called only if it were callable in the
  sample, and the mixtures found none, but a real mosaic variant there would be dropped.
- A patient's own exome must never be in the panel used on it. The laboratory's 11 exomes are reanalysed with their
  leave-one-out panels.

**Reading DRAGEN BAMs.** `wes_mosaic` 0.2.0 reads BAMs that name chromosomes `chr1`…`chrM` directly. For each
chromosome it pipes the reads of the regions through `samtools reheader` with Ensembl names into
`bcftools mpileup`, so the regions, reference, germline calls, gnomAD and panel keep Ensembl names. On L3 it gave
the same 95 calls as 0.1.0 on a copy of the BAM with renamed chromosomes (625 s, 290 MB). bcftools links OpenBLAS
through GSL. OpenBLAS starts one thread per core (128 on the host) in every bcftools process, although mosaic
calling never uses it. Four scans in parallel, each running 16 chromosomes at a time, reached the host's limit of
4,096 processes per user. The tool now sets `OPENBLAS_NUM_THREADS=1`.

**In Galaxy** (release 0.37):
- Tool tests and workflow: both `wes_mosaic` 0.2.0 tests pass, including the new `chr`-named BAM, and the FASTQ
  workflow now runs 0.2.0.
- Mosaic reruns: on all 12 laboratory histories it ran on the linked DRAGEN BAM with the exome's leave-one-out
  panel; L10 got the panel of all 11 exomes. All 12 jobs finished ok in 22-1,059 s; Galaxy records no peak memory,
  so see the scan above, 0.28 GB. Each of the 11 good exomes gave exactly the evaluation's count (28, 11, 18, 13, 37,
  15, 9, 56, 8, 13, 10), and L10 gave 1.
- Report reruns: report 0.36.0 was rerun with only the mosaic inputs changed (checked job by job). Calls in
  disease genes that the report puts in the findings table fell from 90 to 27 across the 12 exomes. Every other
  finding row is unchanged, and the plain-language summary states every row.
- Calls that remain: some disease-gene calls sit at the same positions in two exomes. In the three genes concerned, 22 of the 25 calls are at sites with
  candidates in exactly 2 of the 11 exomes, so the leave-one-out panel built from the other 10 cannot drop them.
  The production panel, built from all 11, drops these sites for later patients. The other 3 are at sites seen in
  1 exome only.

### Read-based tools on DRAGEN BAMs (wes_mito 0.2.1, release 0.38)

**Why**: the laboratory's first run gave the read-based tools copies of the DRAGEN BAMs with Ensembl chromosome
names. To make those copies, duplicates were removed and only the primary chromosomes kept. The copies were then
deleted for disk space. **Test**: every read-based job of laboratory exome L3 (Twist Exome 2.5, about 120× on the
targets) was rerun in Galaxy on the linked DRAGEN BAM as it is, with the same tool versions and inputs. Each output
was compared with the earlier run's, after mapping `chr1` to `1` and `chrM` to `MT` and ignoring run times, paths
and the dataset name. Galaxy on this server records run time but not memory.

| Tool | Result on the DRAGEN BAM | Time: renamed copy → DRAGEN BAM |
|---|---|---|
| wes_cyp2d6, wes_smn, wes_hba, wes_pms2, wes_strc, wes_ncf1 | identical | 5-34 s → 6-112 s |
| wes_paralog | identical (run time only) | 7 → 10 s |
| wes_identity | identical fingerprint and estimates | 10 → 18 s |
| wes_mito 0.2.0 | **hung**; fixed in 0.2.1 (below) | 24 s → stopped after 7.5 h |
| wes_mito 0.2.1 | identical calls and summary | 24 → 24 s |
| wes_yhaplo | same Y lineage; Y/X read ratio 0.27 → 0.20 (duplicates and the extra contigs counted) | 15 → 15 s |
| wes_hla | the same alleles at all 11 loci; read support of 3 genes higher (DQA1, DQB1; DRB1 from 22-23 to 60, low to high confidence) | 245 → 772 s |
| wes_kir | the same 7 genes present and 10 absent, the same alleles; read support of 4 genes higher (KIR2DL1 22 → 60, KIR2DS4 35 → 60) | 10 → 19 s |
| wes_repeats | JPH3 15/16 → 16/16 and TBP 29/36 → 29/34 (screened, all normal), GLS 14/15 → 15/15 (sizes only); 7 loci the report lists as not assessable changed | 14 → 18 s |
| mosdepth (targets, coding exons) | with `chr`-named BEDs: per-target and per-exon depth and thresholds identical; total and X/Y region means identical (the report's inputs); the whole-genome total now includes the alternative contigs | 47 → 69-72 s |
| Manta with the workflow's reference | fails: the reference lacks the BAM's `chr1` and the 3,340 other non-primary contigs | 79 s → error |
| Manta with the hs38DH reference, then wes_sv | all 176 calls near targets found again at the same positions, all 112 kept calls kept, the same 2 of interest; 9 new calls, none of interest (below) | Manta 79 → 122 s; wes_sv 7 s |

The differences in wes_hla, wes_kir, wes_repeats and wes_yhaplo come from the reads, not the names. The renamed
copies had duplicates removed (69 % of the reads on chr21 are marked duplicates), while the DRAGEN BAM keeps them
marked, like the workflow's own BAMs, on which these tools were validated. No reported genotype, lineage or copy
number changed.

**Manta on the DRAGEN BAM.** DRAGEN's reference is the 1000 Genomes hs38DH analysis set: its 3,366 contigs match
the BAM header exactly (names, lengths and order). It was downloaded from the project's S3 mirror (the EBI FTP
gave 150 KB/s), checked against the published index, and linked into Galaxy without a copy. Manta then found 242
calls in place of 230. The 9 new calls near the targets:
- 4 are breakends whose mate is a decoy contig, which the renamed copy did not have. All are classed as no coding
  exon, and one was not kept.
- 5 are 96-200 bp insertions and deletions at FOXO6, GATD1, ESPL1, KRTAP4-7 and one place without a gene. They are
  classed as common, low confidence or no coding exon, and the duplicate reads add support to them.

The calls the report shows as of interest did not change. DRAGEN's own SV caller was not used instead: on L3 it gave
171 calls near the targets and 7 of interest against Manta's 176 and 2, and it was never validated here.

**wes_mito 0.2.1**: with a BAM naming the mitochondrial genome `chrM` and a reference naming it `MT`, samtools
wrote a warning for every position to its error stream. wes_mito read only the output stream, so the pipe filled
and both processes waited on each other forever. Two changes fix it:
- The tool writes the reference's mitochondrial sequence under the BAM's name (16.6 kb, in the job's directory).
- samtools' error stream goes to a file instead of a pipe.

A Galaxy test runs the tool on the test reads with the contig renamed to `chrM`.

### One command for a DRAGEN run (run_dragen.py, release 0.39)

**Test**: run 261008 (12 Twist Exome 2.5 exomes, DRAGEN 4.2.11) was run again from its folder with `run_dragen.py`
into new histories. L10, the 8× exome, was kept out of every panel, as before. Everything was compared with the
hand-run release 0.37 results of the same exomes (`~/lab`, made step by step with unversioned scripts):
- every panel;
- every tool output, after mapping the chromosome names and ignoring run times;
- every report's findings table.

The reference data were the hand run's, from the same three histories. The FASTA and the ClinVar residue table
were pinned to the hand run's copies with `--ref`.

| Compared | Result |
|---|---|
| Renamed VCFs (12) | identical records and headers |
| Kit references of `wes_cyp2d6`, `wes_smn`, `wes_hba`, `wes_paralog`, `wes_pms2`, `wes_strc`, `wes_ncf1`; mosaic panel of normals; artefact list (leave-one-out, checked for L1, L3, L10) | identical |
| `wes_mito`, `wes_mosaic` calls; kit-tool summaries | identical (kit tools: run time only) |
| mosdepth | identical but for the `chr` names and the genome total, which now counts the BAM's 3,366 contigs; target mean identical (L3 119.60×) |
| `wes_hla`, `wes_kir`, `wes_yhaplo`, `wes_repeats`, `wes_sv` | differ as in release 0.38: duplicates marked instead of removed, Manta with hs38DH |
| `wes_cnv` | differs: the hand run took its per-target depths from mosdepth outside Galaxy without fast mode. `run_dragen.py` uses the workflow's mosdepth (fast mode, which counts overlapping mates twice), like the FASTQ workflow and the GIAB CNV validation (L3 first target 0.16 → 0.21×) |
| Reports, findings tables | 6-33 of 116-406 rows differ per exome, all of them CNV, SV and the 3 rows below. Given the hand run's CNV calls, only 1-6 rows differ per exome: SV review rows, and the rows below |

The rows that differ besides CNVs and SVs come from the reads:
- **A repeat (ARX_2) in one exome.** The hand run put it in the pathogenic range from one
  read inside the repeat with duplicates removed. On the DRAGEN BAM it is normal, from several hundred spanning reads.
- **HLA in two exomes.** Some genes are now typed with high confidence, with the same alleles, so one risk
  haplotype is reported instead of not determined.
- **A breakend in one exome,** of interest in the hand run, is found in 6 of the other 10
  exomes by the new SV kit reference (Manta with hs38DH) and is now marked recurrent in the kit.

**Faults found and fixed while testing**:
- **Missense scores.** The first version searched the histories before the names. In the HG001 history it took
  `alphamissense.hg38.bcf`, which lacks CADD and REVEL, ahead of release-2026-11-28's `insilico_scores.hg38.bcf`.
  That changed 1-8 candidate variants per exome. Names now come first (`tests/test_run_dragen.py`), and the
  workflows were run again.
- **Server disk.** The run filled the server's disk, PostgreSQL stopped and Slurm drained its node. The causes:
  - Each sample's history got its own copy of the other exomes' per-target depths: 121 uploads of 13 MB. Now each
    is uploaded once, into the run's history.
  - Every upload left a staging copy in Galaxy's temporary directory: 280 files, 1.3 GB.
  - The panels held copies instead of hard links.
- **Report download.** The API serves an HTML dataset as a zip archive; the dataset files are now copied instead.

Time on the server (128 cores; Galaxy records no memory; the driver's own peak was 55 MB):

| Step | Wall time | Note |
|---|---|---|
| prepare | 41 min | almost all Galaxy reading the 12 linked BAMs (12 × 5-20 GB) |
| reads | 1 h 25 min | 9 Galaxy tools × 12 exomes |
| panels | 4 h 22 min | mosaic scans 33 min (4 at a time); then 12 leave-one-out panels one after another, 17-21 min each, of which `wes_smn --build-reference` takes 18 min. Since then `--jobs` (default 4) builds several samples' panels at once: L1's and L2's together took 21 min instead of 39, were identical, and peaked at 133 MB, so 12 panels should take about 1 h (not measured for 12) |
| analyse + collect | 1 h 44 min | 12 workflows; SpliceAI and SnpEff ask for 64 GB each, so 3 run at a time |

### CYP21A2 and GBA1 pseudogene alleles (wes_paralog 0.1.0, report 0.29.0)

**Truth**: the 231 people of the HPRC release 2 phased assemblies, read remotely from their GRCh38 alignments
(`tests/paralog_truth.py`). For each haplotype the contig over the gene's region was cut out (split alignments
stitched through the contig's own coordinates), and the gene ± 200 bp was aligned to it (minimap2 asm20) to find
every gene-like copy. At each disease site, a copy with the gene's sequence or a third one is healthy; a copy with
the pseudogene's carries the disease allele. All 462 haplotypes had truth for both genes. CYP21A2 copies per
haplotype: 2 (370), 1 (47), 3 (42), 4 (3).

**Exomes**: the 104 of those people who also have a 1000 Genomes exome (several capture kits and centres, 76-101 bp
reads), split into a tuning and a held-out half (52 each), and 300 further 1000 Genomes exomes without truth that,
with the tuning half, form the pool the kit references are drawn from. Each exome was sliced remotely over the two
genes, their pseudogenes and the control exons (`tests/paralog_eval.py`). Each was calibrated against the K pool
exomes with the most similar control-exon depth profile (never itself). Settings (method, K, cut-off, read pairs)
were chosen on the tuning half by a rule fixed before scoring: at most 2 % of people falsely called, then the most
simulated carriers found, then the fewest false sites. Chosen: the mean of share and depth, K 20, cut-off 1.1
healthy copies, 40 read pairs.

Real disease alleles are few: in the held-out half, three people carry a CYP21A2 disease allele and none a GBA1 one.
Carriers were therefore also **simulated** in the people without one: at one disease site, half of the healthy read
pairs turned into pseudogene ones (a conversion); all healthy pairs of the gene halved (a deletion); healthy pairs
halved upstream of the CYP21A2 30-kb deletion junction and pseudogene pairs halved downstream (a fusion).

| Held out (52 people) | CYP21A2 | GBA1 |
|---|---|---|
| Disease sites assessed (at least 40 read pairs and a kit value) | 211 of 391 sites | 598 of 611 |
| Real carriers found | 1 of 1 with a copy missing (HG00232, c.293-13C>G, estimate 0.8) | none to find |
| Real disease allele beside a second, healthy copy (truth: no copy missing) | 2, not called (correct) | none |
| People falsely called | 3 of 49 (estimates 0.99-1.02) | 1 of 52 (1.08) |
| False disease sites | 3 of 391 (0.8 %) | 1 of 611 (0.2 %) |
| Simulated one-copy conversions found | 205 of 368 (56 %) | 418 of 577 (72 %) |
| Simulated deletions found | 8 of 49 (16 %) | 18 of 49 (37 %) |
| Simulated fusions found | 18 of 49 (37 %) | — |
| Time; memory | remote slice 96 s (median), measurement 2.75 s; under 36 MB | same run |

The tuning half gave 1 of 52 people falsely called (NA20503, c.293-13C>G, estimate 0.96), 55 % and 71 % of
conversions, 33 % and 35 % of deletions and 39 % of fusions found. Its one real carrier with a missing copy, HG00146
(the 30-kb deletion), had too few read pairs at the 5' disease sites (5-14) to be assessed.

The three methods at the chosen K, cut-off and read pairs (tuning half):

| Method | People falsely called | Conversions found (CYP21A2; GBA1) | Deletions found (CYP21A2; GBA1) | Fusions found |
|---|---|---|---|---|
| Share | 3/52 | 207/347; 419/562 | 2/49; 3/49 | 18/49 |
| Depth | 4/52 | 199/351; 388/562 | 45/49; 49/49 | 24/49 |
| Mean of the two (chosen) | 1/52 | 192/347; 398/562 | 16/49; 17/49 | 19/49 |

Depth alone finds nearly every deletion but calls more healthy people carriers; the share alone sees no deletion.

**How the design came about.**
- **First scoring.** Depth against control exons and a self-normalised estimate did poorly on the mixed-kit exomes.
  The share and the mean of the two were added after seeing that, and gridded on the tuning half.
- **Healthy redefined.** At first only the reference sequence counted as healthy. Truth and tool then called people
  carriers who have the common c.293-13A allele at the intron 2 site; a third sequence now counts as healthy in both.
- **Fallback removed.** With a kit, sites without a kit value fell back to the person's own share, which gave false
  calls at the CYP21A2 promoter. They are now not assessed.
- **Re-scored on the full pool.** The rule first chose the share at cut-off 1.0 when 170 of the 404 exomes were
  measured (kit pool 118). With all 404 (pool 352) the same rule chose the mean at 1.1; the numbers above are from
  that second choice.
- **Simulations thin real counts.** They do not realign reads, and they assume a carrier's pairs split half and half.
- **The 1000 Genomes exomes are harder than a laboratory's own kit.** Healthy people's estimates at disease sites
  spread from about 1 to 3, across many centres and chemistries; hence low confidence and a screen, not a diagnosis.

**The workflow's kit** (GIAB IDT exomes, leave-one-out kit references from the other six): no disease allele found in
any of the seven. CYP21A2 had 1-5 of 11 disease sites assessed, GBA1 11-12 of 12; estimates 1.1-4.0 (CYP21A2) and
1.6-2.7 (GBA1); 0.9 s and 15 MB per slice. In Galaxy (release 0.30), on the whole HG001 BAM: the tool job 6 s; the VCF
workflow given its JSON ran 16 jobs in 821 s (report 39 s); section 6 and the plain-language summary state both genes
(none found, 4 and 12 disease sites assessed, with the screen's sensitivity), and all 342 finding rows are stated.

### PMS2 exons 11-15 (wes_pms2 0.1.0, report 0.30.0)

**Truth**: the same HPRC release 2 phased assemblies (`tests/pms2_truth.py`). For each haplotype the contig over
the PMS2 window (GRCh38 chr7:5,962,000-5,996,000) and over the PMS2CL window (6,728,000-6,762,000) was cut out, and
the PMS2 block was aligned to it (minimap2) to find every copy, the exons each copy spans whole, and its variants
against the block. PMS2CL's own differences (`data/pms2_psv.tsv`) are removed. All 462 haplotypes had one PMS2 and
one PMS2CL copy; no PMS2 copy lacked an exon, six PMS2CL copies did not span exon 13 whole. PMS2CL's exon 11 has a
2-bp deletion against PMS2, so it never spans exon 11 whole: the truth counts exon 11 on PMS2 only (2 copies
expected), exons 12-15 on both (4).

**Exomes**: the 82 of the 104 people of section 7's pseudogene panel whose two haplotypes resolve both windows, split
by sorted position into a tuning and a held-out half (41 each), and 300 further 1000 Genomes exomes without truth.
Each exome was sliced remotely over PMS2, PMS2CL and the control exons (`tests/pms2_eval.py`). For exon copies each
person was calibrated against the 20 pool exomes (the tuning half and the 300; never itself, never a held-out
exome) with the most similar control-exon depth profile. **Simulated variants**: 40 of the 138 ClinVar SNVs of the targets
were spiked into each person (random, in batches at least 700 bp apart): a read pair gets one with
probability 1/2 when one of its reads was placed on PMS2 at mapping quality >= 30, never when placed on PMS2CL at
>= 30, else 1/4; the tool and the workflow's FreeBayes step (`-m 30 -q 20`, then QUAL >= 20 and DP >= 10) were run
on each spiked slice. **Simulated exon losses** (exon 15; 14-15; 13-15; 12-15; 11-15): over the lost exons the read
pairs placed on PMS2 at mapping quality >= 30 were halved and the others reduced by a quarter. Settings were chosen
on the tuning half by a rule fixed before scoring: for variants at most 0.1 calls per person that no copy carries,
then the most simulated variants found, then the most real ones; for exons at most 2 % of people without a loss
called, then the most simulated losses found. Chosen: >= 10 % of pairs and >= 2 pairs; below 3.4 copies and 3.5
standard deviations.

| Held out (41 people) | wes_pms2 | FreeBayes (workflow) |
|---|---|---|
| Real variants carried by a PMS2 copy (truth) | **113 of 113** | 81 of 113 |
| Real variants carried only by PMS2CL | 49 of 50 found (reported as PMS2 or PMS2CL) | 11 of 50 placed on PMS2 |
| Calls that no copy carries | **0** | 40 (1.0 per person) |
| Simulated one-copy ClinVar SNVs, all | **1,639 of 1,640** | 1,414 of 1,640 (86 %) |
| exon 11 / 12 / 13 / 14 / 15 | 100 / 100 / 100 / 100 / 100 % | 99 / 77 / 77 / 63 / 75 % |
| Simulated exon losses: 15 / 14-15 / 13-15 / 12-15 / 11-15 | 28 / 37 / 40 / 40 / 40 of 41 | not called |
| People falsely called with an exon loss | **0 of 41** | — |
| Time; memory | remote slice 52 s (median); tool 2.6 s; under 1 GB per evaluation worker, 29 MB for the tool on a 60x slice | FreeBayes 2.9 s |

The tuning half gave the same picture: 94 of 94 real PMS2-copy variants (FreeBayes 70, with 41 false calls; it put
13 of 67 PMS2CL-only variants on PMS2), 1,640 of 1,640 simulated SNVs (FreeBayes 1,435), exon losses 21 / 33 / 35 /
37 / 38 of 38 and no person falsely called. Its three real "losses" (HG02583, HG03225, NA19700: a PMS2CL copy that
does not span exon 13 whole) were not found; their exon 13 estimates were 4.1-5.6 copies, so their PMS2CL copies most
likely carry a small indel there rather than lack the exon. They stay counted as missed: the truth rule was not
changed after seeing them. The held-out half had none.

**The workflow's kit** (GIAB IDT exomes, 60x): each of the 138 ClinVar SNVs of the targets spiked into each of the seven
slices: the tool found 963 of 966 (exon 15: 77 of 77; exon 14: 118 of 119), FreeBayes 872 (exon 15: 42; exon 14:
87). At the chosen settings the seven exomes gave 1-4 calls each, all with 12-67 read pairs; the family members
agree (HG003 and HG004 share 5987357 G>A, HG006 and HG007 share 5986753 C>T and 5987311 G>T). The tool took 1.0-3.5 s
and 29 MB per slice. In Galaxy (release 0.31), on the whole HG001 BAM with the demonstration kit of the six other GIAB
exomes: the tool job 9 s (4.3 s in the tool); one call, 5973418 C>G in exon 15 (ClinVar benign, in 4 of the 6 kit exomes,
so common), exon copies 3.2-3.9 shown but no loss called (kit under 20 exomes). The VCF workflow given its JSON ran 16
jobs in 822 s (report 39 s); section 5 and the plain-language summary state the screen with its sensitivity, and all 343
finding rows are stated.

**Disclosed changes.**
- **Exon runs.** The first design called single exons against the kit's value. On the GIAB slices (seen before the
  panel was scored) that gave false losses; the calls were moved to runs of neighbouring exons with the kit's own
  spread (z) and the z cut-off was added to the grid.
- **Small kits.** A kit reference of fewer than 20 exomes was at first refused; it now calls variants and marks
  their kit frequency but calls no exon loss (the GIAB demonstration kit has 6).
- **Ties.** Several variant settings tied on the tuning half (0.10-0.12 with 2-6 pairs); the rule takes the first in
  grid order, the lowest fraction and pairs.
- **Partial scoring.** The scoring code was debugged on the first ~35 measured exomes; with all of them the same
  rule moved the exon z from 2.5 to 3.5. The numbers above are from the full run.
- **Simulations.** Spikes are SNVs only (no indels) and assume the stated split between copies; losses thin real
  counts and do not realign reads. 1000 Genomes exomes come from many kits and centres; a laboratory's own kit is
  more uniform.

### STRC copy number (wes_strc 0.1.0, report 0.31.0)

**Truth**: the HPRC release 2 phased assemblies again (`tests/strc_truth.py`). For each haplotype the contig from
unique sequence left of STRC to unique sequence right of STRCP1 (GRCh38 chr15:43,560,000-43,780,000) was cut out, so
a deletion between the two copies stays inside it, and the gene block was aligned to it (minimap2 asm20) to find
every copy and its base at each differing site. A copy is an intact STRC (CATSPER2) copy when its alignment spans the
gene's coding region and it has the gene's base at more than half of the gene's differing sites. All 462 haplotypes
had truth. Intact STRC copies per haplotype: 1 (439), 0 (7, the block deleted between the two copies), 2 (14, a
pseudogene copy carrying STRC's sequence at these sites); CATSPER2 0 in 9 haplotypes.

**Exomes**: the 104 people of the pseudogene panel (all have truth), split by sorted position into a tuning and a
held-out half (52 each), and 300 further 1000 Genomes exomes without truth; each person was calibrated against the 20
pool exomes (the tuning half and the 300; never itself, never a held-out exome) with the most similar control-exon
depth profile (`tests/strc_eval.py`). **Simulated carriers**, in people with two intact copies of both genes: one STRC
copy deleted (half of the gene-base pairs at STRC's sites removed, a quarter of STRC's exon pairs); one STRC and
CATSPER2 copy deleted (the common deletion); one STRC copy converted (half of the gene-base pairs turned into
pseudogene-base pairs). Settings were chosen on the tuning half by a rule fixed before scoring: at most 2 % of people
with two copies called carriers, then the most simulated carriers found, then the most people assessed. Chosen: the
depth estimate, one copy below 1.6, at least 20 read pairs (the cut-offs for none, 0.5, and for three or more, 2.5,
were fixed, not tuned).

| Held out (52 people) | wes_strc | Workflow before (variant caller, read-depth CNVs) |
|---|---|---|
| People assessed | 52 of 52 | — (STRC listed as not detected) |
| STRC copies exact (1 / 2 / 3+) | **52 of 52** (1 / 50 / 1) | — |
| Real deletion carriers found | **1 of 1** (NA19443, estimate 1.23; CATSPER2 also called 1) | none |
| People with two copies called carriers | **0 of 51** | — |
| CATSPER2 copies exact | 51 of 52 | — |
| Simulated one-copy STRC deletions / STRC and CATSPER2 deletions / conversions | **50 / 50 / 50 of 50** | — |
| Time; memory | remote slice 27 s (median); tool 3.6 s; under 250 MB per evaluation worker, 53 MB for the tool on a 60x slice | — |

The tuning half: 47 of 52 exact, both deletion carriers found (NA19240 1.11, NA20282 0.97), 1 of 50 with two copies
called a carrier (HG02965, estimate 1.59, only 1,902 read pairs), simulated carriers 127 of 129 found. Four people
with two copies were called three or more (estimates 2.54-3.19; one of them, HG00235, has an extra copy of the block and of
CATSPER2).

The three estimates at the chosen cut-off and read pairs (tuning half):

| Estimate | People with two copies called carriers | Simulated carriers found | Real carriers found |
|---|---|---|---|
| Depth (chosen) | 1/50 | 127/129 | 2/2 |
| Share | 1/50 | 119/129 | 2/2 |
| Mean of the two | 1/50 | 125/129 | 2/2 |

**The workflow's kit** (GIAB IDT exomes, leave-one-out kit references from the other six): STRC estimates 1.82-2.03
in six and 3.0 in HG007; CATSPER2 1.66-2.24; 3,020-3,630 read pairs at STRC's sites; 1.0-1.1 s and 53 MB per slice.
A kit of six is below the 20 needed, so in the workflow these exomes show counts but no call. In Galaxy (release 0.32),
on the whole HG001 BAM with that demonstration kit: the tool job 6 s, STRC depth estimate 2.09 from the read counts,
no call (kit under 20 exomes); the VCF workflow given its JSON ran 16 jobs in 837 s (report 39 s), section 6 states
that STRC was not assessed and why, STRC stays in the "not detected" list of the report and of the plain-language
summary, and all 343 finding rows are stated.

**Disclosed changes.**
- **Truth rule.** The first rule also required every coding exon to align base by base. It counted five STRC copies
  as lost that are complete genes with a small in-frame deletion (a 12-bp one at the edge of STRC exon 6 in four
  East Asian people, a 3-bp one in exon 1 in one); the exomes read two copies in all five. The rule was changed to
  span the coding region after seeing this, and the settings were chosen again with it (first choice: depth, cut-off
  1.4, 20 read pairs; held out then 1 of 5 "carriers" found, all four missed being these indel carriers).
- **Simulations** thin real counts and do not realign reads; a conversion is modelled over all STRC sites, while real
  conversions can cover a few exons only.
- **Few real carriers.** Only three people of 104 carry a deletion (one held out), so the sensitivity rests mostly on
  simulated carriers. 1000 Genomes exomes come from several kits and centres; a laboratory's own kit is more uniform.

### NCF1 c.75_76delGT (wes_ncf1 0.1.0, report 0.32.0)

**Truth**: the HPRC release 2 phased assemblies again (`tests/ncf1_truth.py`). NCF1 and its pseudogenes lie in the
Williams-Beuren repeats, which invert between haplotypes, so for each haplotype the contig spanning GRCh38
chr7:73,100,000-75,260,000 (all three copies) was cut out; where no contig spans it (the assemblies often break in
these repeats), three windows were used instead, each copy +- 30 kb, and the haplotype counted only if a contig spans
all three. The NCF1 block was aligned to the piece (minimap2 asm20) to find every NCF1-like copy and its sequence at
the c.75_76 site. 360 of 462 haplotypes had truth (208 from one contig, 152 from three windows). Copies with the GT
per haplotype: 1 (341), 2 (19, a pseudogene carrying the GT); none had 0, so no real deletion carrier is in the panel.
Two haplotypes have a third copy with GC instead of GT (counted as neither), one has four NCF1-like copies.

**Exomes**: the people of the pseudogene panel with truth on both haplotypes (72), split by sorted position into a
tuning and a held-out half (36 each), and the other exomes of the panel as kit pool (368 in all); each person was
calibrated against the 20 pool exomes (never itself, never a held-out exome) with the most similar control-exon depth
profile (`tests/ncf1_eval.py`). **Simulated alleles**, in people with two GT copies: a carrier (half of the GT read
pairs at the site turned into pseudogene pairs: one NCF1 copy converted) and an affected person (all of them turned).
Settings were chosen on the tuning half by a rule fixed before scoring: no person with two copies called a carrier
(at most 2 %), then the most simulated carriers and affected people found (an exome not called counts as not
found), then the most people called. Chosen: the share estimate, one copy below 1.4, with the read-pair floor below.

| Held out (36 people) | wes_ncf1 | Workflow before (variant caller) |
|---|---|---|
| People called (enough read pairs) | 28 of 36 (the other 8 have 77-114 pairs at the site, under the floor; their estimates 1.55-2.08) | — (the deletion is invisible: reads of exon 2 get mapping quality 0) |
| GT copies exact (2 / 3+) | **28 of 28** (26 / 2) | — |
| People with two or more GT copies called carriers | **0 of 28** | — |
| Simulated carriers / affected people found | **26 / 26 of 26 called** (34 / 34 of all 34 before the floor) | none |
| Real carriers | none in the panel | — |
| Time; memory | remote slice 32 s (median); tool 2.3 s; under 100 MB per evaluation worker, 18 MB for the tool | — |

The tuning half: 23 of 36 called, all 23 exact (21 with two copies, 2 with three), none called a carrier; 21 of 21
simulated carriers and affected people found. The three estimates at one copy below 1.4 (tuning half; people called,
normal called carriers, simulated found of all 64): depth 23/36, 0, 41; share 23/36, 0, 42; mean 23/36, 0, 42.

**The workflow's kit** (GIAB IDT exomes, leave-one-out kit references from the other six): only 40-70 read pairs at
the site (about 120 needed at their GT share of 0.44), so these exomes are not called even with a full kit; the share
estimates ranged 1.21-2.54 (HG001 1.21, HG006 2.54), which is the noise the floor guards against. 0.8 s and 18 MB per
slice. In Galaxy (release 0.33), on the whole HG001 BAM with that demonstration kit: the tool job 6 s, 45 read pairs
at the site (121 needed), no call; the VCF workflow given its JSON ran 16 jobs in 837 s (report 39 s), section 6
states that NCF1 was not assessed and why, NCF1 stays in the "not detected" list of the report and of the
plain-language summary, and all 343 finding rows are stated.

**Disclosed changes.**
- **Read-pair floor.** The grid's minimum read pairs (10-40) could not be tested: every panel exome has more. The
  first choice (share, 1.5, 10 pairs: held out 36 of 36 exact, 68 of 68 simulated found) would have called GIAB HG001
  a carrier at 45 read pairs. After seeing this, a binomial floor was added (`needed_pairs`: a normal person above
  the cut-off with 99 % probability) and the settings chosen again (share, 1.2: all called); since that floor shrinks
  as the cut-off falls, it was made symmetric (a carrier below the cut-off with 99 % probability too) and the
  settings chosen a third time, giving the ones above.
- **No real carrier.** Sensitivity rests on simulations, which thin real counts and do not realign reads.
- **Which locus.** The truth and the tool count GT copies wherever they lie: a person with the deletion on both NCF1
  copies and a GT-carrying pseudogene (about 5 % of haplotypes carry one) would read as a carrier.

### Structural variants (wes_manta 1.6.0, wes_sv 0.1.0, report 0.33.0)

**Exomes**: the GIAB Google Brain IDT exomes of HG002 and HG005 (NovaSeq, 50x; public FASTQ), aligned and
duplicate-marked as in the FASTQ workflow (bwa 158 s, MarkDuplicates 427 s per exome at 32 threads), Manta in exome
mode on each. **Kit references**: Manta calls of the workflow's other GIAB IDT exomes (HG001-HG007, NA12891,
NA12892), leaving out the sample and its parents: six exomes each.

**Truth**: HG002 (tuning): the GIAB v5.0q structural-variant benchmark (VCF and benchmark regions). HG005 (held
out): its HPRC release 2 phased assembly as the HPRC aligned it to GRCh38 (winnowmap), turned into SVs by
`tests/sv_truth.py` (CIGAR gaps and the joins between a contig's alignments, both haplotypes; callable where each
haplotype covers the reference exactly once). Checked first on HG002 (GIAB's dipcall alignment of its Q100
assembly): it recovered 87.5 % of the v5.0q SVs near the targets, so true calls missing from the HG005 truth count as
false and its precision is a lower bound. **Scored** (`tests/sv_eval.py`): truth SVs of at least 50 bp with a
breakpoint within 150 bp of an IDT target, inside the truth's callable region; a call matches a truth SV of the same
kind (deletion; insertion or duplication; inversion or translocation breakpoints match any kind) with breakpoints
within 500 bp and a size within a factor 2. Deletions that span whole targets with both breakpoints away from them
are counted apart (read depth finds those).

**Settings**, chosen on HG002 by a rule fixed before scoring: precision at least 0.80, then the most truth SVs found,
then the fewest false calls, over minimum support 2-15 reads and minimum Manta quality 0-400. No setting reached
0.80 (the best 0.787 found 55 instead of 73), so the rule fell back to the most found: support 2, quality 50.

| Near the IDT targets | HG002 (tuning) | HG005 (held out) |
|---|---|---|
| Manta PASS alone: found / truth; true, false calls (precision) | 73/546; 84, 50 (0.63) | 65/444; 74, 45 (0.62) |
| **wes_sv**: found / truth (recall); true, false calls (precision) | **73/546 (13 %); 82, 27 (0.75)** | **63/444 (14 %); 72, 29 (0.71)** |
| High-confidence calls | 64/546; 70, 19 (0.79) | 61/444; 69, 16 (0.81) |
| Truth with at least 20 reads of depth | 56/305 (18 %); 0.71 | 49/243 (20 %); 0.69 |
| Outside / in tandem repeats | 32/150 (21 %), 0.68 / 41/396 (10 %), 0.76 | 26/126 (21 %), 0.69 / 37/318 (12 %), 0.73 |
| Deletions spanning whole targets (left to read depth) | 0/27 | 0/2 |
| Calls touching coding exons: true of all | 24/40 | 17/34 |
| Of interest | 1, true: TUBA3C deletion (772 bp, 1 of 5 coding exons) | 1, true: SLC22A1 deletion (1,442 bp) |
| Review categories, true / false: recurrent in the kit; tandem repeat; common; low confidence | 7/6; 2/2; 5/1; 9/7 | 5/4; 2/1; 7/1; 2/11 |
| Retrocopies | PABPC1, PRKRA, TYRO3 | MOSMO, PABPC1, PRKRA |
| Time; memory | Manta 34 s at 32 threads (up to 124 s on a busy host), 1.5-1.9 GB; wes_sv 1.7 s, 240 MB | the same |

**Recall by size** (found / truth near the targets, HG002; HG005):

| Size | Deletions | Insertions and duplications |
|---|---|---|
| 50-99 bp | 20/99; 27/86 | 14/88; 10/77 |
| 100-299 bp | 13/61; 9/57 | 5/114; 4/84 |
| 300-999 bp | 12/37; 7/24 | 3/73; 1/64 |
| 1-10 kb | 4/17; 4/11 | 0/40; 0/29 |
| 10 kb or more | 2/9; 1/6 | 0/8; 0/1 |

Most SVs near exons are tandem-repeat length changes (396 of 546 in HG002) and insertions, which short reads in
exomes rarely resolve; outside tandem repeats about 1 in 5 is found. Deletions of 50-1,000 bp are found best.

**In Galaxy** (release 0.34): both tools' tests pass (wes_manta 9 s, wes_sv 6 s). On the whole HG001 BAM wes_manta
took 94 s and wes_sv 7 s (1.8 s of analysis) with a demonstration kit reference of HG002-HG007 (HG001's parents
left out): 121 of 170 calls near the targets kept, 1 of interest (a heterozygous 1,137-bp deletion of an RGL3 coding
exon, gnomAD-SV 0.0055), 52 coding calls for review, retrocopies of AP3S1, BOD1, FBRSL1, SKA3 and UQCR10. The VCF
workflow given its JSON ran 16 jobs in 822 s (report 40 s); section 4 lists the calls, the limitations of the report
and of the plain-language summary say how much is seen, and all 401 finding rows are stated.

**Disclosed changes and choices.**
- **Manta quality** was added to the grid after the first look at HG002 (the first grid had read support only).
- **Kit filter.** Removing every call seen in the kit reference was tried first and dropped: it removed true SVs
  shared by unrelated people. The kit now only moves a call from *of interest* to *recurrent in the kit* (2 or more
  exomes, fixed, not tuned).
- **Retrocopies and segmental duplications.** The intron-exact retrocopy rule and low confidence in segmental
  duplications were added after seeing HG002's false calls (TYRO3, PRKRA, PABPC1).
- **After seeing HG005.** The *recurrent in the kit* category and the absorption of translocation breakpoints into
  retrocopies were added after seeing HG005's list of calls of interest; both artefacts there (TRAF3IP3, AP3S1) and
  the TYRO3 breakpoints were also in HG002's list. HG005's numbers above are after these changes.
- **Rejected callers.** Delly 1.2.8 on the same exomes (108 s): 183 false calls near the targets on HG002 against
  Manta's 40 in an early comparison. A split- and clipped-read caller of our own did worse than Manta.
- The data files (gnomAD-SV, repeats, segmental duplications) were cut to 1 kb around the coding exons after the
  evaluation; the evaluation was rerun with the cut files and gave identical results.

### Mobile-element insertions (wes_mei 0.1.0, report 0.36.0)

**Exomes**: the GIAB Google Brain IDT exomes of HG002 and HG005, aligned and duplicate-marked as in the FASTQ
workflow (the same BAMs as for the structural variants above). **Truth**: insertions of at least 50 bp within 150 bp
of an IDT target. HG002 (tuning): GIAB v5.0q inside its benchmark regions. HG005 (held out): its HPRC phased assembly
as the HPRC aligned it to GRCh38 (winnowmap), insertions taken from the CIGAR of each haplotype
(`tests/asm_insertions.py`; callable where each haplotype covers the reference exactly once, 2,661 Mb). Checked
first on HG002's own assembly: scored against it, the calls gave the same found and true counts as against v5.0q.
Each inserted sequence, its poly(A/T) ends trimmed, is named by the tool's own classifier (Dfam k-mers, share at
least 0.5), and one site is kept per element within 50 bp. **Scored** (`tests/mei_eval.py`): a call matches a truth
mobile-element insertion within 50 bp; calls inside the truth's regions and within 150 bp of a target count.

| Near the IDT targets | HG002 (tuning) | HG005 (held out) |
|---|---|---|
| Truth mobile-element insertions: Alu, SVA, L1, HERV-K | 21: 16, 2, 2, 1 | 22: 14, 5, 2, 1 |
| **wes_mei**: found / truth (recall); true, false calls (precision) | **9/21 (43 %); 9, 2 (0.82)** | **10/22 (45 %); 10, 1 (0.91)** |
| Found by group: Alu, SVA, L1, HERV-K | 9/16, 0/2, 0/2, 0/1 | 9/14, 0/5, 1/2, 0/1 |
| Calls matching another (non-mobile-element) insertion | 0 | 1 |
| Calls in or within 50 bp of a coding exon | 2, both true and common in gnomAD-SV (DOCK3, NUP160 Alu) | 2, both true: NUP160 Alu (common); BCO2 L1 (of interest: not in gnomAD-SV) |
| All calls per exome (also away from targets) | 14 | 15 |
| Time; memory | 28 s; 175-210 MB | 28 s; 175-210 MB |

The BCO2 LINE-1 insertion is in both HG002 and HG005 (HG002's copy was missed: alt fraction 0.294, just under the 0.3 cut), so it is a
polymorphism absent from gnomAD-SV's sites near that exon; a kit reference would mark it recurrent once two
laboratory exomes carry it. **Why most are missed**: at the missed sites nearly all reads span the site unclipped.
The inserted allele is captured less (the bait is broken by the insertion), and reads lying mostly in the element
map to one of its reference copies; this is a limit of exome data, not of the call thresholds (with support 2 and
no alt-fraction cut HG002 gave 10 of 21 found, with 129 false calls).

**Disclosed changes and choices.** All were made on HG002; HG005 was scored once, with the settings fixed.
- **Mate evidence** (naming the sequences of mates of reads pointing at the site) was added after the first HG002
  run, which found 6 of 21 with 118 false calls; so was naming the clip after a poly(A/T) tail.
- **Local-rearrangement filter.** Dropping clips found within 3 kb was added after seeing HG002's false calls. It was
  first 20 bp of the clip, which lost a true Alu, and was changed to 40 bp.
- **Alt fraction** at least 0.3 was chosen on HG002 from a grid of minimum support (2-8 reads) and alt fraction
  (0-0.3), by the rule most found at precision at least 0.8: 9 of 21 at 0.82 (support 2-5 give the same; support 3
  kept). The best without the rule was 10 of 21 at 0.77 (support 5, alt fraction 0.1); the alt-fraction cut costs
  the BCO2 L1.
- **L1P1_orf2** was added to the consensus after HG002's L1 clips from ORF2 went unnamed (L1HS_3end covers 902 bp).
- The truth is named by the tool's own classifier, so a call and its truth agree on the group by construction; an
  inserted sequence the classifier cannot name counts as another insertion, not as a mobile element.

**On the 12 laboratory exomes** (Twist Exome 2.5, DRAGEN 4.2 BAMs with chr names; Galaxy, each with a
leave-one-out kit reference built from the command-line calls of 10 of the other 11 good exomes, L10 left out):

| | Laboratory exomes (L1-L12) |
|---|---|
| Calls per exome near the targets; in or within 50 bp of a coding exon | 12-68 (median 45); 2-9 (median 6), Alu 61, L1 9 in all |
| Coding calls by category, all exomes: common; recurrent in the kit; low confidence; of interest | 43; 22; 2; 3 |
| Of interest without the kit reference | 0-4 per exome (25 in all; four insertions recur, in 3-8 exomes each) |
| **Of interest with the kit reference** | **3 exomes, one each: Alu next to coding exons**; not in gnomAD-SV, 17-21 supporting reads, alt fraction 0.48-0.61 |
| Time; memory | command line 21-256 s at 8 threads, 112-373 MB; Galaxy jobs 30-343 s |

The report rows of the 12 reports rerun with report 0.36.0 and the wes_mei JSON are those of 0.35.2 plus the
mobile-element rows (3 of interest, 67 for review); nothing else changed, and the plain-language summary states
them. The three calls of interest are unconfirmed (no PCR or long reads yet).

**In Galaxy** (release 0.36): the tool tests pass (wes_mei 10 s; the 7 report tests). The FASTQ workflow has the
wes_mei step after duplicate marking; the VCF workflow, invoked on L3 with its earlier inputs plus L3's wes_mei JSON,
ran 16 jobs in 31 min (most of it queued behind the 12 wes_mei jobs; report 39 s). Its report has the
mobile-element section, 7 mobile-element rows (all for review), the limitations text, and every finding row stated
in the plain-language summary.

### SMA and alpha-thalassaemia couple risks (wes_couple 0.2.0)

**Data.** The calls are the wes_smn and wes_hba calls of the validations below, made with the settings chosen on
their tuning halves ([`tests/smn_eval.py`](tests/smn_eval.py), [`tests/hba_eval.py`](tests/hba_eval.py)
`score --calls`). Every pair of people within a half is a test couple.

**Truth.** The true couple risk comes from the same people's genome-based SMN1 copies and long-read alpha-globin
alleles. For alpha-globin the alleles themselves are used, so a cis `--/aa` is known even where the exome cannot see
it.

**Script.** [`tests/couple_cn_eval.py`](tests/couple_cn_eval.py). The couple rules have no setting to tune. Pairs
share people, so they are not independent.

| Couples (pairs) | Screened | At-risk couples found | False at-risk couples | Time / memory |
|---|---|---|---|---|
| SMA, held-out half (1,245 exomes) | 505,515 of 774,390 | 78/105, risk exact in all 78 | 27 (0.01 %) | 5 s for all four sets of pairs, 71 MB; the Galaxy job on two real reports (HG001 0.28 and a DRAGEN exome) 5 s |
| Alpha-thalassaemia, held-out half (341) | 40,186 of 57,970 | no screened couple at risk: all 174 at-risk couples involve one of the 3 `--/aa` carriers, none of whom was counted | 0 Hb Bart's, 0 HbH | |
| SMA, tuning half (1,245) | 494,515 of 774,390 | 91/91 | 0 | |
| Alpha-thalassaemia, tuning half (342) | 41,905 of 58,311 | Hb Bart's 1/3 (3/3 with *to confirm*), HbH 96/156 (144/156 with *to confirm*) | Hb Bart's 0, HbH 6 (0.01 %) | |

**Why the tuning half is shown.** The held-out half has no counted cis carrier, so the alpha-globin couple risks
cannot be measured there; the tuning half is shown for that reason only, with the caveat that the wes_hba settings
were chosen on it.

**The *to confirm* rule.** A couple is listed *to confirm* when two genes were read as -a/-a (HBQ1 not called
deleted), the partner carries a deletion, and a cis `--/aa` would raise the risk. Its record:

| Half | Couples flagged | Truly at the higher risk |
|---|---|---|
| Held out | 273 (0.7 %) | 0, since no cis carrier was counted |
| Tuning | 297 | 50 |

On this evidence the rule was first dropped. It was restored after the tuning-half result was seen. Both decisions
followed the results and are stated here.

**A change tried and not adopted.** The 600-read threshold of wes_hba counts reads over the HBA exons. A deletion
lowers those reads, and the held-out `--/aa` carriers have 276-445 of them, so none of them is counted. A threshold
on the reads four genes would give (reads × 4 / estimate) was tried, with the settings chosen again on the tuning
half. That run picked 800 reads. Held out, fewer exomes were counted (250 vs 284), the three cis carriers were
still not counted, and one silent carrier was called cis. The change was dropped and wes_hba stays 0.1.0.

**The real limit.** The uncounted cis carriers come from exomes of low overall depth (control-exon depth 17-24,
median 39 for aa/aa). A couple where a partner is not counted is told so, and gets a request for a dedicated test when the
other partner is a carrier.

### Alpha-globin genes (wes_hba 0.1.0, report 0.28.0)

**Truth**: the 1000 Genomes people of the 1KG-ONT-Vienna long-read panel (Schloissnig et al., Nature 2025) who also
have a 1000 Genomes exome (966). Their ONT CRAMs were read remotely over the alpha-globin cluster
(`tests/hba_truth.py`):
- **Alleles.** Reads that span HBA2-HBA1 name them (αα, -α3.7, -α4.2, ααα, --), counted after a correction for
  deleted chromosomes needing shorter reads.
- **Zygosity.** It comes from these reads.
- **Depth.** Long-read depth over the genes against the flanks removes gross misfits only. With about 17 reads per
  point it cannot tell three genes from four.

683 people have truth:

| Genotype | People |
|---|---|
| αα/αα | 549 |
| -α3.7/αα | 92 |
| -α3.7/-α3.7 | 15 |
| ααα/αα | 15 |
| --/αα | 8 |
| -α4.2/αα | 2 |
| ααα/-α3.7 | 2 |

The others were left out:

| Reason | People |
|---|---|
| Zygosity unclear from the reads | 131 |
| Fewer than 4 spanning reads | 120 |
| Depth misfit | 25 |
| Other events | 7 |

**Exomes**: the same people's 1000 Genomes exomes (several capture kits, 76-101 bp reads), read remotely over the
globin and control exons (`tests/hba_eval.py`; median 1,363 reads over the HBA exons). Each exome was calibrated
against the K tuning exomes with the most similar control-exon depth profile. Settings (K, reads, the cut-offs between
gene counts, no-call bands) were chosen on the tuning half (342); results are on the held-out half (341).

| | Held out (341 exomes) |
|---|---|
| Genes counted (at least 600 reads over the HBA exons) | 284 (83 %) |
| Alpha-gene count exact | 270/284 (95.1 %) |
| Deletion carriers (fewer than four genes) found | 41/47 (87 %); the 6 missed were counted as four genes |
| False deletion calls (four genes counted as fewer) | 2/237 (0.8 %) |
| Two genes: cis (--/αα, HBQ1 deleted) called | none held out (no cis person reached 600 reads); tuning 2, both right |
| Time; memory | 0.6 s per exome slice, 0.4 s on a whole GIAB exome BAM; under 65 MB |

Per truth group, held out: two genes 7 of 12 exact (1 counted as four, 4 not counted); three genes 34 of 47 (5 counted
as four, 8 not counted); four genes 227 of 274 (2 counted as three, 1 as five, 44 not counted); five genes 2 of 8 (5
counted as four, 1 not counted). The tuning half gave 95.9 % exact, 51/54 carriers found and 2/236 false deletion
calls.

**How the design came about.**
- **First scoring.** It used the median over the three exons, cut-offs only and a read threshold gridded only up to
  400. It gave 89 % exact held out but 5.7 % false deletion calls, too many for a carrier result.
- **The changes.** The tuning half then showed the errors gathered in low-read exomes, whose estimates run low. The
  method was changed: exons pooled, read threshold gridded to 1,000, no-call bands fitted so false calls stay at or
  below 1 %, and the HBQ1 cis cut-off moved from 1.5 to 1.25 (tuning cis 0.56-1.12, trans 1.39-2.91). All of it was
  chosen on the tuning half again, and the numbers above are from that second choice.
- **Earlier changes.** The truth rule was changed twice before any exome was scored. Raw read shares called two
  healthy adults --/--; depth within 0.15 left 349 of the 966 without truth. The control exons were narrowed from
  0.2-5 Mb to 0.2-1.5 Mb before scoring, to cut the download.
- **A weak truth.** One held-out "two genes counted as four" (HG03060) rests on 5 long reads, all -α3.7.
- **The 1000 Genomes exomes are harder than a laboratory's own kit.** People with four genes spread over estimates
  of about 2.9-6, over many centres and chemistries.

**The workflow's kit** (GIAB IDT exomes, leave-one-out kit references from the other six): all seven counted four
genes, estimates 3.88-4.23, 934-1,101 HBA reads. NA12878, NA12891 and NA12892 are αα/αα in their long reads.

### SMN1 and SMN2 copy number (wes_smn 0.1.0, report 0.27.0)

**Truth**: the 1000 Genomes samples of Chen et al. (Genet Med 2020; medRxiv 19006635 supplement): MLPA or digital
PCR (Table S2) where available (1,109 samples), otherwise SMNCopyNumberCaller on the same person's 30x genome
(Table S12; 1,381). **Exomes**: their 1000 Genomes GRCh38 exomes (several capture kits, 76-101 bp reads), read
remotely over the SMN exons, exon 7-8 and the control exons (`tests/smn_eval.py`; 2,490 exomes, median 202 reads at
c.840). Each exome was calibrated against the K tuning exomes with the most similar control-exon depth profile, as a
laboratory builds one kit reference. Settings (sites, depth exons, reads, K and the cut-offs) were chosen on the
tuning half (even positions of the sorted samples, 1,245) and every result is reported on the held-out half (1,245).

| | Held out (1,245 exomes) |
|---|---|
| Copies stated (at least 100 reads at c.840) | 1,006 (81 %) |
| SMN1 copies exact | 957/1,006 (95.1 %); against MLPA / digital PCR 441/465 |
| Carriers (one SMN1) | 13 of the 15 stated found; 6 more had too few reads |
| False carrier calls | 2/991 (0.2 %) |
| SMN2 copies exact | 1,139/1,233 (92.4 %) |
| Time; memory | 1.4 s per exome slice (11-14 s on a whole GIAB exome BAM); under 100 MB |

**The read threshold**, chosen on the tuning half by thinning the c.840 reads: false carrier calls were 0 of 1,229
with 120 or more reads, 1 with 80-100, 4 with 60 and 9-16 with 40 (kit references of 30 and 60 exomes). Held out, a
15-exome kit reference gave 2 false carrier calls at full depth against 0 with 60, so the README asks for 30 or more.
**How the design came about**: the first scoring had no read threshold and its settings were chosen before the
thinning check; after the check the threshold was added and the settings were chosen again on the tuning half
(the reported numbers are from that second choice, with the threshold counting c.840 reads only).

**The workflow's kit** (GIAB IDT exomes, 2x151 bp, control depth about 45x here): 45-74 reads at c.840, so no copy
number is stated for any of the seven. That is correct for NA12891: an earlier version without the threshold called
him a carrier, and SMNCopyNumberCaller on his 30x genome (1000 Genomes, run here with `tests/smn_genome_truth.sh`)
gives 2 SMN1 and 1 SMN2. The GIAB novoalign genomes of HG003-HG007 could not serve as truth: the caller saw about half
the expected SMN reads (raw total copies 0.25-0.47). A laboratory exome with about twice this depth should reach the
threshold. On Galaxy, `wes_smn` on the HG001 exome (with a demonstration kit reference from the six other
GIAB IDT exomes) took 16 s and withheld the copies (72 reads); the VCF workflow 0.27 with its summary ran 16/16
jobs ok in 974 s (report 43 s), the report names the reason in section 6, keeps SMN1/SMN2 among what was not
assessed, and the plain-language summary states all 339 finding rows.

### Tissue expression (report 0.26.0, GTEx v10)

**Question**: does a penalty for genes little expressed in the organs of the patient's phenotype rank the disease
gene higher? **Data**: the 2,883 published patients of the ranking benchmark (phenopacket-store spiked into GIAB
exomes, every ranked gene's features saved; tuning and held-out halves by disease, section "Ranked candidate
genes"), evaluated offline with `tests/expression_eval.py`: a gene below T TPM in all of the patient's organs gets
log score + log P; T in 0.1-10 TPM, P in 1 (no penalty) to 0.03, chosen on the tuning half.

| | Tuning (1,449) | Held out (1,434) |
|---|---|---|
| Patients with a GTEx organ among their terms | 1,359 | 1,322 |
| Disease gene below 1 TPM in its patient's organs (below 10 TPM) | 23 (204) | 34 (180) |
| Current ranking: disease gene first; in the first five | 91.3 %; 97.5 % | 91.7 %; 96.0 % |
| Best penalty on the tuning half | none: every penalty lowered top 1 (T 1 TPM, P 0.3: 1,318 against 1,323) | unchanged (also checked at T 0.3-3, P 0.3-0.5) |
| Time; memory | evaluation 6 s, 250 MB; building the tables 4.3 s, 115 MB | |

So expression is shown next to the ranked genes and in the TSV row, not used in the score. The genes the
variant evidence and phenotype already rank first are seldom little expressed; the ones that are (2-3 % of
disease genes below 1 TPM in the affected organs, for example genes of developmental disorders measured in adult
tissue) would be pushed down. On Galaxy, the VCF workflow 0.26 on HG001 (phenotype HP:0001250, HP:0001263; organs
brain and nerve) ran 16/16 jobs ok in 838 s; the report job took 39 s (40 s for 0.25), its ten ranked genes are
in the same order as with 0.25 and each shows its brain expression (all at least 6 TPM, none low), and the
plain-language summary states all 339 finding rows.

### Rh C/c from read depth (wes_bloodgroup 0.2.0, release 0.44)

**Question**: release 0.43 found that no exome (and no short-read genome) shows the Rh C allele. Can it be counted
from the reads after all, and does the count match long-read assemblies?

**Method** (section 4x, fixed before any scoring): the C allele's exon 2 is RHD's, so its reads align to RHD as
often as to RHCE. At the five exon 2 sites where C and c differ (c.150, 178, 201, 203, 307), all reads of both genes
(any mapping quality, base quality 13) are counted with the RHD-like or the c base. The RHD-like share is (RHD
copies + C alleles) / (RHD copies + 2); with the RHD copies from depth (release 0.43), C alleles =
round(share x (RHD copies + 2) - RHD copies), 0-2, with at least 40 reads. Nothing was tuned.

**Truth**: the HPRC release 2 phased assemblies (both haplotypes, aligned to GRCh38 by the HPRC) of the 104 people
who also have a 1000 Genomes exome, read remotely over the RH region (`tests/rh_truth.py`): per haplotype, the contig
that spans RHD, TMEM50A and RHCE (its split alignment records joined when collinear) gives the base at each C/c site
(C: c.307 and at least 3 of the 4 others RHD-like; c: none) and whether RHD is there (at least 90 % of its exons
aligned) or deleted. 205 of 208 haplotypes have a truth; C on 80 of them. Sorted by name and split in two halves
(every other person). Script: `bloodgroup_eval.py rhc`.

| Half | People with truth | C alleles exact | C+ / c+ phenotype agrees | C+: assemblies / called / both | c+: assemblies / called / both | RHD copies exact (assemblies) | RhD negative: assemblies / called / both | Time, memory |
|---|---|---|---|---|---|---|---|---|
| tuning | 51 | 50 | 50 | 29 / 30 / 29 | 39 / 39 / 39 | 48 of 51 | 6 / 6 / 6 | 0.3 s (C/c and RHD measures) |
| held-out | 50 | **50** | **50** | **28 / 28 / 28** | **41 / 41 / 41** | **49 of 50** | **3 / 3 / 3** | 2.8 s and 0.43 GB for the whole tool |

The one wrong C count (tuning, NA18508) had the expected share for two RHD copies and c/c (0.515) but one RHD copy
from depth. The RHD depth misses (3 tuning, 1 held-out) are African samples with both RHD copies present in the
assemblies and a depth ratio of 0.52-0.69, which fits RHD variants with RHCE-like stretches that are common in Africa
(RHDψ, RHD-CE-D hybrids). The assemblies are an independent check of release 0.43's RHD copies too.

**Antigen frequencies** on the 312 people of release 0.43 (every one counted): C+ in 0.62 of Europeans, 0.23 of
Africans, 0.92 of East Asians, 0.90 of South Asians, 0.75 of Admixed Americans; c+ in 0.80 of Europeans and 1.00 of
Africans: close to published frequencies (C+ about 68 %, 27 % and 93 %; c+ about 80 % and 98 %). Release 0.43's
genome comparison is unchanged (its scoring compares E/e only, as the genomes cannot type C/c).

**Changes after seeing results**: none to the method. The note for c-negative people (anti-c) was added with it.

**In Galaxy** (release 0.44): the tool test passes (the RhD-negative exome of release 0.43, now C- c+ E- e+).
**Laboratory exomes** (run 261008, 12 Twist exomes, DRAGEN BAMs, in Galaxy): 12/12 counted. RhCE: C+ c+ in 9
(one RHD copy in 8 of them: the common DCe/dce, R1r), C+ c- in 2 (two RHD copies,
DCe/DCe, R1R1; both get the anti-c note), C- c+ in 1 (RhD negative: dce/dce, rr). 15-19 s per exome in
Galaxy (2.4-6.1 s for the tool), 0.45 GB; the same as on the command line. **Disclosed**: (1) the first Galaxy run
took 11-430 s per exome because `samtools mpileup -l` streams the whole BAM (the 1000 Genomes slices are small, so
the evaluation did not show it); a region (`-r`) now makes it use the index, with identical counts on the slices
and identical calls in the lab. (2) On these Twist exomes the share for one RHD copy and one C is 0.71-0.81
against the expected 0.667 (the cut to two C alleles is 0.833; the two nearest are 0.809 and 0.797). This bias was not seen on the
1000 Genomes kits; with no typed truth for the laboratory, the rule was not changed: a C+ c- call with one RHD copy
on a Twist exome should be checked by serology.

### Blood groups (wes_bloodgroup 0.1.0, release 0.43)

**Question**: does `wes_bloodgroup` give the blood groups the same people's whole genomes give, and does it find
the RhD-negative people?

**Samples**: 312 people of the 1000 Genomes Project (12 per population, 26 populations; random, seeded by the population's name) who have both
an exome (the project's GRCh38 exome CRAMs, several older capture kits) and a 30x genome (NYGC). Sorted by sample and
split in two halves (every other sample): tuning (156) and held-out (156, of which 155 scored: one has no genome
RHD measure).
Script: `tests/bloodgroup_eval.py`; the exomes are read only in the 41 blood group regions (1.3 Mb).

**Truth**: the genomes' phased SNV and indel calls (NYGC 3,202-sample panel, 2022): each haplotype is matched to its
best single ISBT allele, the two combined as in the exome. The RHD copies come from the genome's read depth over RHD
against two flanking control regions (the common RHD deletion is not in the genome SV calls). A comparison counts only
where the genome typed every variant of both answers' alleles (RHD c.1136 has no genome record: 68 and 72 RHD
comparisons cannot be checked).

| System | Tuning: compared (not typed) | Tuning: agree | Held-out: compared (not typed) | Held-out: agree |
|---|---|---|---|---|
| ABO | 123 (33) | 119 (96.7 %) | 131 (24) | **127 (96.9 %)** |
| RhD (phenotype) | 88 | 88 (100 %) | 83 | **83 (100 %)** |
| RHD copies (0/1/2) | 156 | 154 (98.7 %) | 155 | **151 (97.4 %)** |
| RhD negative (no RHD) | genome 10, called 11 | 10 found, 1 false | genome 11, called 11 | **11 found, 0 false** |
| Rh E/e | 156 | 156 (100 %) | 155 | **155 (100 %)** |
| Kell K/k | 156 | 156 (100 %) | 155 | **155 (100 %)** |
| Duffy Fy a/b | 156 | 156 (100 %) | 155 | **155 (100 %)** |
| Kidd Jk a/b | 156 | 156 (100 %) | 155 | **154 (99.4 %)** |
| MNS S/s | 156 | 155 (99.4 %) | 154 (1) | **153 (99.4 %)** |

The other 29 typed systems agree in 94-100 % of the held-out samples, except KLF1 (58 %: c.304T>C, a common benign
variant, sits in GC-rich exon 2 without reads in most of these exomes; the tool flags it as ambiguous); Xg is never
typed (its variants are outside the exome). ABO is not typed in 24-33 samples with too few reads at its sites (older
capture kits). Time: 5.7 s per exome (median, both mapping-quality
pileups of the 41 regions), peak 0.44 GB; on whole laboratory exomes see below.

**Antigen frequencies** (both halves, exome / genome; `bloodgroup_eval.py score --phenotypes`, then
`tests/bloodgroup_antigen_freq.py`): in the 60 Europeans K+ 0.08 / 0.08, Fy(a)+ 0.65 / 0.65, Fy(b)+ 0.90 / 0.90,
Jk(a)+ 0.78 / 0.78, E+ 0.28 / 0.28, S+ 0.67 / 0.67, RhD negative 0.22 / 0.22, close to published European
frequencies (9 %, 66 %, 83 %, 77 %, 30 %, 55 %, 15-17 %); Duffy-null in 77 of the 84 Africans in both. **Rh C**: 2 of
311 exomes and none of the same people's genomes were C+, where about 70 % of Europeans and 90 % of East Asians are. The C
allele's exon 2 is RHD-like, so its reads align to RHD in both: the genomes share the exome's blind spot, and their
agreement on C/c was no evidence. C/c was reported as not assessable in 0.43; release 0.44 counts it from read
depth (below).

**Changes after seeing results** (disclosed; the tuning half unless stated):
- Antigen-level phenotypes: a weak allele counts as antigen positive (with a note), because the phase of a weak
  Kidd allele was ambiguous; phenotypes of systems without an antigen pair list their alleles in a fixed order; the
  GYPB allele families 3 and 4 carry S and s.
- Inverted sites: first taken from the tables' "!" mark, then derived from the VCF records, because the mark also
  flags variants recorded the usual way (11 variants; ABO from 83 % to 100 % of the then 88 compared).
- A fit that weighs differences against allele frequencies (one difference worth 2-6 log units) was tested and
  lost (ABO 35 %, Duffy 75 % at cost 4-6); the fewest differences are kept, with fewer assumed variants at sites
  without reads as the next criterion.
- When RHD copies are measured, the whole-gene deletion allele is not a candidate for the remaining copy (it made
  every one-copy sample "also fit" RhD negative).
- M/N (GYPA, 31-50 % agreement) and P1/P2 (33 %) declared not assessable.
- The evaluation counts a comparison only where the genome typed every variant of both answers, and treats an
  inverted site without any genome record as not typed in the genome.
- The tuning half grew from 118 to 156 samples as the exome slices finished; the table above is on all 156.
- **After the held-out score**: (1) an RhD-negative laboratory exome (no reads at any RHD site) came out "not typed";
  fixed, and both halves' scores did not change. (2) Rh C/c was dropped (above): the held-out Rh share went from 154
  to 155 of 155 (the one disagreement was a C/c call). (3) The "also fits" note names alternatives that need variants
  at sites without reads.

**In Galaxy** (release 0.43): the tool test passes (an RhD-negative 1000 Genomes exome, chr1:25.2-25.8 Mb).
`wes_bloodgroup` ran in the histories of the 12 exomes of run 261008 (section 3) on the DRAGEN BAMs with hs38DH, as
`run_dragen.py` runs it, and the 12 reports were run again with its summary. All 12 were typed for ABO, RhD, E/e,
Kell, Duffy, Kidd and S/s; RHD depth ratios fell into the three copy groups (1 exome at 0, 8 at 0.55-0.68, 3 at
1.19-1.31), so the 1000 Genomes cut-offs hold for the Twist kit. Galaxy's tables are identical to the command line's in
12 of 12. 14-18 s per exome in Galaxy; outside Galaxy 2.1-5.8 s and 0.45 GB peak (`/usr/bin/time`). In 11 exomes the
only doubt is RHD c.1136 (DAU0) without reads; the low-coverage exome L10 (8x) leaves ABO, E/e and Duffy open too
and its plain-language statement says moderate confidence. Both workflows were updated in Galaxy with no upgrade
messages.

### Confirmation primers (wes_primers 0.1.0, release 0.42)

**Question**: does `wes_primers` find a Sanger primer pair for the variants a laboratory confirms, and are the pairs
it calls unique really unique in the genome?

**Variants**: ClinVar (release 2026-11-28) pathogenic or likely pathogenic SNVs and indels up to 200 bp with 2 or more
stars (multiple submitters without conflicts, expert panel, practice guideline) in the 84 ACMG SF v3.2 genes, up to
20 per gene (random, seeded by the gene name). The genes were sorted by name and split in two halves (every other
gene): a tuning half and a held-out half, each 42 genes. The design parameters were fixed beforehand from the Primer3
and Primer-BLAST defaults (section 4w). The tuning half was run first; the held-out half was run once, after the
changes listed below.

**Independent check**: every chosen pair was searched again with BLAST+ 2.16 (`blastn-short`, word size 7, no
filtering, E-value 1000) against the whole GRCh38 primary assembly, a different search from the tool's own (BWA,
ungapped, up to 3 mismatches). A BLAST hit counts as a priming site with Primer-BLAST's three defaults: the primer's
3' end aligns; targets with 6 or more differences (mismatches, gaps, unaligned 5' bases) are ignored; otherwise it
primes unless it has 2 or more differences in all and 2 or more in the last 5 bases. A pair fails if its primers make
any other product up to 4 kb. Script: `tests/primers_eval.py`.

| Half | Genes | Variants | Pair designed | No unique pair | No pair | BLAST: other product | In segmental duplications: variants / designed / other product | Design time, peak memory | BLAST time |
|---|---|---|---|---|---|---|---|---|---|
| tuning | 42 | 692 | 668 (96.5 %) | 12 | 12 | 11 of 668 (1.6 %) | 0 / 0 / 0 | 62 s, 4.4 GB | 181 s |
| held-out | 42 | 719 | **698 (97.1 %)** | 8 | 13 | **11 of 698 (1.6 %)** | 22 / 6 / **0** | 59 s, 4.4 GB | 176 s |

Times on 16 threads of the galaxy host (aarch64); memory is the peak resident size (`/usr/bin/time`), mostly the BWA
index. Of the held-out failures, 16 are in PMS2 (8 with no unique pair because of PMS2CL; 8 with no pair at all, where
the exons sit in repeats and the duplicated block); the report already sends PMS2 exons 11-15 to `wes_pms2`
(section 4r) and long-range PCR. The 22 other-product pairs (both halves) make products of 0.6-3.5 kb from sites with
4-5 mismatches or a gap, which the tool's 3-mismatch search does not see. In a PCR such a product competes with a
250-700 bp intended product and usually shows as a faint second band, but the laboratory should check the gel.

**Changes after seeing results** (disclosed):
- The 18-mer repeat mask (stretches whose 18-mers occur 5 or more times in GRCh38) was added after the first run on
  one laboratory exome (one primer pair had 142 off-target products in Alu/L1), before either half was run.
- The BLAST check first lacked Primer-BLAST's "6 or more mismatches are ignored" rule and called 312 of the tuning
  half's 668 pairs non-unique, nearly all from 7-12 bases aligned at the 3' end. The rule was added to the check
  (a Primer-BLAST default; the tool's own rule did not change).
- A minimum product of 40 bp was added to the tool after the tuning half showed a 10 bp "product" from two
  overlapping sites (TSC1); the tuning half went from 12 to 11 other-product pairs.
- **Tested, not adopted**: a 4-mismatch genome search on the tuning half. It took 319 s instead of 62 s (peak
  6.4 GB) and designed only 181 of 692 pairs, because most primers gain a 4-mismatch site that the 3' rule lets prime;
  the one BLAST failure left among those 181 shows it would not remove them all either.

**In Galaxy** (release 0.42): the tool test passes (14 s). `wes_primers` ran in the histories of the 12 exomes of run
261008 (section 3), with the inputs the workflow step uses (the report's findings, the reference, the annotated VCF,
the gnomAD extract and the cached BWA index): 207 variants to confirm, **190 pairs designed**, 10 with no unique pair
(genes with near-identical copies), 7 with no pair; 23 s per exome in Galaxy, 4.3 GB peak (the same command outside
Galaxy, 31 s), and Galaxy's tables are identical to the command line's. Both workflows were updated in Galaxy with no
upgrade messages; the workflows were not run again from the start for this release (the new step adds no input).

### Report wording and noisy sites (report 0.38.0, artefact list with noisy sites)

**Problem**: a review of the run 261008 reports found three errors. (1) A G6PD variant in a heterozygous person
was handled as if G6PD were a dominant gene: X-linked genes counted as "dominant" in the diagnostic rules. (2) The
CNV notes called two genes "dominant genes where loss of function causes disease": each has Definitive
recessive GenCC submissions and one weak dominant one (Moderate or Supportive).
(3) MSH2 c.942+2 calls in three exomes (three different alleles at the poly(A) next to the exon 5 splice donor,
QUAL below 30) were reported as ACMG secondary findings (Lynch syndrome). All 12 exomes have low-quality calls of
different alleles there, so no single allele recurs and the recurrent-artefact list did not hold it.

**Changes**: (1) X-linked genes are never counted as dominant; a heterozygous woman with a G6PD variant gets a note
that her enzyme activity ranges from normal to deficient and should be measured before oxidant drugs (CPIC).
(2) A minority inheritance mode is dropped when another mode has a Strong/Definitive submission and the minority
mode has neither one nor two submitters at Moderate or above. (3) The artefact list gains **noisy sites** (README
section 2): at most 50 bp, calls at most 5 bp apart, in >= 30 % of the samples, >= 3 different alleles, median
QUAL < 30. A rare call (gnomAD AF < 0.1 % or absent) inside one is marked as a recurrent artefact (low confidence),
and an ACMG secondary finding there goes to *review*, to be confirmed by an independent method. The noisy-site rule
and its thresholds were designed after seeing the MSH2 calls (disclosed); they were then checked on the GIAB exomes
below, which played no part in choosing them.

**Noisy sites on GIAB** (`tests/noisy_sites_eval.py`; GIAB IDT exomes, truth v4.2.1 inside the benchmark regions;
calls passing the workflow's default quality filter):

| Noisy-site list | Exome | Noisy sites | Rare calls marked | In the benchmark | Real (in the truth) | False | Build time | Build memory |
|---|---|---|---|---|---|---|---|---|
| Leave-one-out from the other 2 GIAB exomes | HG001 | 2 | 0 | 0 | 0 | 0 | 28 s | 22 MB |
| | HG002 | 0 | 0 | 0 | 0 | 0 | 28 s | 20 MB |
| | HG005 | 1 | 0 | 0 | 0 | 0 | 28 s | 22 MB |
| The laboratory's (10 Twist exomes of run 261008) | HG001 | 350 | 50 | 13 | 0 | 13 | 29.5 s | 47 MB |
| | HG002 | 350 | 25 | 0 | 0 | 0 | | |
| | HG005 | 350 | 28 | 0 | 0 | 0 | | |

Two exomes are too few for noisy sites to form (each needs >= 2 samples with >= 3 alleles), so the leave-one-out
rows only show that the rule is quiet on a small set. The laboratory's list, from another kit and caller (DRAGEN),
is the harder test: of 103 rare GIAB calls it would mark, the 13 inside the benchmark regions are all false calls
and no real variant is marked; the other 90 lie outside the benchmark (difficult regions, where truth is not known).

**End to end** (Galaxy, run 261008 with `run_dragen.py` as in release 0.40: panels rebuilt with noisy sites, 347-361
per leave-one-out list, then the VCF workflow and the reports; against the reports of 0.40):

| Change | Exomes | Rows |
|---|---|---|
| MSH2 c.942+2 secondary finding: reportable -> review (noisy site; summary: not reported unless confirmed) | 3 | 3 |
| G6PD variant, heterozygous: the activity note added (still review) | 1 | 1 |
| Deletions in two recessive genes: "dominant gene" -> "recessive gene: carrier" (class unchanged, uncertain) | 2 | 2 |
| Heterozygous ClinVar P/LP in a gene now recessive only: "relevance unclear" -> carrier | 6 | 7 |
| Candidate in a gene now recessive only, one allele: candidate -> inheritance not met | 4 | 5 |
| Splice variant in a gene that is now dominant only (its recessive mode was one Moderate submission), where loss of function is not the mechanism, so no PVS1: likely pathogenic -> uncertain | 1 | 1 |
| Rows whose flags or notes changed only (noisy site or inheritance text), and the gene ranks that follow | all | the rest |
| Rare calls of each exome inside a noisy site (methods sentence) | all | 10-27, median 14 |

Every changed row is one of these. The plain-language summaries changed with the rows (the three MSH2 statements,
the G6PD note, the new carrier statements). A first rerun showed the MSH2 review statement saying the variant "is not
classified in ClinVar" (wrong: ClinVar lists them as likely pathogenic); the statement was rewritten and the 12
report jobs rerun, which changed only those three statements. Report time and memory are unchanged: three exomes took
28.3-28.8 s and 1.18-1.19 GiB with 0.37.0 and 0.38.0 alike. The panels step (12 leave-one-out artefact lists with
the other panels) took about 2.5 min.

### Repeat call guard: the kit reference (wes_repeats 0.2.0, report 0.37.0)

**Problem**: in run 261008, ExpansionHunter called ARX's second alanine repeat (PRTS, X-linked; normal 12,
pathogenic from 20 units) in the pathogenic range in three of the exomes, two with `run_dragen.py`
and one in the hand run. An allele of 33 units (99 bp) fits in a 150 bp read, yet no spanning read had that size;
the calls rested on 4-5 flanking and in-repeat reads among 100-150x coverage.

**What was measured** (`tests/repeats_kit_eval.py`; ExpansionHunter's JSON of each exome, `wes_repeats --eh-json`):
per screened repeat, the per mille of an exome's reads (spanning, flanking, in-repeat) longer than the size the
tool flags.

| | ARX_2 | the other 18 screened repeats |
|---|---|---|
| Laboratory DRAGEN exomes (Twist Exome 2.5), 12 | 100-207 per mille in 11 (the shallow exome has no call); median 125 | median 0-4, at most 11 |
| GIAB IDT exomes (BWA-MEM), 7 | 0 | 0, but HG003's real ATXN2 30 allele (164) |
| Simulated expansions that were flagged (README section above) | | tuning (HG003, HG006): 73, 10th percentile 47.6, median 167; held out (NA12892): 34, 10th percentile 67, median 183 |

A per-call threshold cannot separate the two. The simulated true expansions longer than a read were often
supported by only 1-3 reads, at 1-4 % of the locus depth, as the false ARX calls were (2.5-5 %). A rule asking
spanning reads for an allele that fits in a read would also drop them: ExpansionHunter sizes such expansions at
23-41 units, within a read. What separates them is the kit: the noise is in almost every exome of the laboratory's
kit and in none of the GIAB kit's. So the guard works per repeat and per kit: where the kit's median exome has
>= 50 per mille above the flagged size, a weak true expansion could not stand out from the noise, and the repeat is
reported as *kit background*, not classified. The cut-off is the tuning simulations' 10th percentile, rounded; the
rule was designed after seeing the ARX calls (disclosed).

**Result** (leave-one-out kit references, each exome against the run's other exomes; L10 out of the panels as in
release 0.39):

| | Before (0.39) | With the kit reference (0.40) |
|---|---|---|
| Laboratory exomes: repeats in the pathogenic range | 2 (ARX_2) | 0 |
| Laboratory exomes: repeats reported as kit background | - | ARX_2 in 11 (not called in the shallow one) |
| Laboratory exomes: any other class changed | - | none |
| GIAB exomes (leave-one-out among the 7) | HG003 ATXN2 possible expansion | the same; no repeat is kit background |
| Simulated expansions flagged (GIAB backgrounds) | 17/19 and 17/19 held out | unchanged (no GIAB repeat is kit background) |
| Held-out simulated expansions below the cut-off | | 3/34 (9 %): the weakest true signal a kit's median noise would hide |

**End to end** (Galaxy, run 261008 with `run_dragen.py --ref` as in release 0.39; reports against those of 0.39):
the findings and plain-language summaries are identical but for the report version, the two ARX_2
pathogenic-range rows of two exomes, now absent (with their summary statements), and the limitations sentence,
which names ARX_2 as too noisy in this kit's exomes in the 11 exomes where it is kit background.

| Step | Time | Memory |
|---|---|---|
| ExpansionHunter once per exome (`run_dragen.py` panels step, 12 DRAGEN exomes) | 2 min 40 s (6-23 s each) | 165-210 MB |
| `wes_repeats --build-reference` from the 11 JSONs (per panel) | 0.1 s (about 10 s with the panel's other references) | 14 MB |
| `wes_repeats` in Galaxy with the kit reference | as before: 6-23 s per DRAGEN exome | 165-210 MB |
| analyse + collect, 12 exomes (VCF workflow 0.40) | 1 h 45 min | 49 MB (driver) |

### Repeat expansions (wes_repeats 0.1.0, report 0.25.0)

**Exomes**: the GIAB exomes of the workflow's kit (IDT, 2x151 bp; `tests/repeats_eval.py`). The older 1000 Genomes
exomes (76-101 bp reads) were tried and dropped: a repeat longer than the read cannot be spanned, so they do not
represent current exomes. **Truth**: gnomAD's ExpansionHunter genotypes of the PCR-free genomes of NA12891 and
NA12892 (same repeat definitions), and HG001's Mendelian consistency with them. **Expansions**: no exome of a
patient was available, so heterozygous expansions were simulated (`tests/repeats_simulate.py`): the reference
flanks around the repeat expanded just inside the pathogenic range and far beyond a read, wgsim reads at half the
locus's exome depth, aligned with BWA-MEM and merged with half of a GIAB exome's reads (tuning backgrounds HG003 and
HG006, held out NA12892).

A repeat is *assessable* when typed in at least 6 of the 7 exomes, no parent's exome genotype is more than one unit
from the genome's and HG001 has no Mendelian error; *screened* when it also has STRchive ranges that fit gnomAD (at
most 0.5 % of its alleles in the pathogenic range) and its simulated expansions were flagged in at least 3 of 4 in
the tuning backgrounds.

| | Result |
|---|---|
| Repeats | 86 typed by the catalogue: 19 screened, 20 sizes only, 49 not assessable (2 with alternative motifs not typed) |
| Parents' exome genotypes vs genome (typed repeats) | 87/103 within one unit (all of the screened and sizes-only ones) |
| Simulated expansions, screened repeats, held-out background | just inside the pathogenic range: 17/19 flagged (12 called in the pathogenic range); far beyond a read: 17/19 flagged (12 in range) |
| Same, tuning backgrounds | 37/38 and 36/38 flagged |
| Healthy GIAB exomes (7 people, 266 screened alleles) | 1 flagged: HG003 ATXN2 30 repeats, an intermediate allele (27-33, ALS risk); no allele in a pathogenic range |
| Time; memory | 2.2-3.0 s per exome; 55 MB |

How the design came about: with STRchive's own catalogue, its counts and ranges disagreed at several repeats in
healthy people (AR 32-40 against a pathogenic minimum of 38, PABPN1 above its normal maximum), so the repeat
definitions are gnomAD's, whose genotypes show whether a range fits; the 99.5th-percentile flag replaced a flag at
the normal maximum, which would have flagged 2.6 % of healthy ATXN1 and HTT alleles. Expansions longer than the
reads are sized too short in about a third of the simulations: they are flagged, not reliably classified. On
Galaxy, `wes_repeats` on the HG001 exome took 13 s (39 repeats assessable, 36 called, none flagged), and the VCF
workflow 0.25 with its outputs ran 16/16 jobs ok in 821 s; the plain-language summary names the repeats an exome
cannot assess (all 339 finding rows stated).

### Sample identity and contamination (wes_identity 0.1.1, report 0.24.0)

GIAB exomes (the workflow's IDT alignments: HG001 and her parents NA12891 and NA12892, HG003 and HG004, HG006 and
HG007; `tests/identity_eval.py`).

**Kinship**: all 34 pairs of the seven exomes and two independent halves of HG001's reads (a duplicate) were
classified as expected: HG001 with each parent 0.243 and 0.254 (first degree), the two halves 0.500 (same
person), and every unrelated pair, the spouses included, unrelated.

**Contamination**: the reads at the sites of one exome mixed with another, unrelated one's at 1, 2, 5, 10 and 20 %
(truth = the realised share of the second person's reads). The settings were chosen on two tuning pairs (HG001 +
HG006, HG003 + HG007: at least 30 reads per site, error rate 0.1 %) and reported on two other pairs:

| Held-out mixture | 0 % | 1 % | 2 % | 5 % | 10 % | 20 % |
|---|---|---|---|---|---|---|
| HG004 + NA12891 | 0.04 % | 1.04 % | 1.98 % | 4.95 % | 9.80 % | 19.07 % |
| NA12892 + HG007 | 0.00 % | 0.81 % | 1.98 % | 5.36 % | 10.90 % | 21.20 % |

Mean absolute error 0.32 percentage points on the held-out mixtures (0.25 on the tuning ones); the seven pure exomes
0.0-0.1 %. Mixtures of exactly 2 % were estimated at 1.9-2.0 %, at the reporting threshold. Time and memory: the pileup
of a whole exome's sites 2.1 s (median), the whole evaluation 5 min 33 s and 17 MB. On Galaxy, `wes_identity` on
HG001 with the six other exomes' fingerprints took 7 s (contamination 0.07 %, both parents found, the others
unrelated); the VCF workflow 0.24 with its summary ran 16/16 jobs ok in 836 s, and the report and the plain-language
summary state the two relatives (all 339 finding rows stated).

**Minimum sites (wes_identity 0.1.1)**: no contamination estimate from fewer than 500 sites with 30 reads, and no
kinship from fewer than 500 sites genotyped in both samples. The limit was set after the fact: a 6× laboratory exome
(sample L10 of the Twist run, 2026-12-05) was reported "44 % contaminated" from 7 sites and a "second-degree
relative" of another sample from 259. The other eleven laboratory exomes (41-147× at the sites) use 4,112-5,331 sites
and were unaffected: all 55 pairs unrelated (kinship −0.028 to 0.021), contamination 0-0.26 %.

### Literature (report 0.23.0, PubTator3 November 2026)

**Against ClinVar** (`tests/pubtator_eval.py`): ClinVar GRCh38 variants of at most 50 bp in one gene, looked up as the
report does (rsID; gene:p. for missense variants), with the full PubTator3 article sets. Without any filter, half of
the well-reviewed benign variants had an article: catalogues (supplementary tables of sequencing, frequency and
association studies) mention hundreds of thousands of variants each. Articles that mention more than a limit of
variants were therefore not counted; the limit was chosen after this sweep (the build's default had been 50):

| Articles not counted | Catalogue articles | P/LP ≥ 2 stars with an article | B/LB ≥ 2 stars with an article | ClinVar-cited articles of P/LP found |
|---|---|---|---|---|
| none | 0 | 64.7 % | 49.4 % | 42.6 % |
| **> 500 variants (used)** | 70 | **58.4 %** | **12.1 %** | **28.6 %** |
| > 100 variants | 2,194 | 52.9 % | 11.0 % | 23.0 % |
| > 50 variants | 8,608 | 49.2 % | 9.7 % | 19.7 % |
| > 20 variants | 35,558 | 41.9 % | 7.1 % | 14.3 % |

The 70 largest catalogues made most of the benign variants look published; below 500, each step removed more of the
pathogenic variants' literature than of the benign ones'. With the limit of 500: pathogenic / likely pathogenic
variants of ≥ 1 star 28.5 % with an article (median 3), benign ≥ 1 star 4.5 % (median 1). ClinVar cites many
catalogues too, so PubTator3 then finds 28.6 % of ClinVar's cited articles (it also sees abstracts and open-access
full texts only). Almost all matches come through rsIDs (gene:HGVS adds 1-2 points). An article stays context, not
evidence. Build: about 7-10 min and 4.0-4.4 GB, reading the PubTator3 files streamed (about 3 GB) and the MeSH names;
evaluation 2 min 24 s and 3.6 GB; the report reads only the rows of its own variants. The VCF workflow 0.23 on
HG001 with both tables ran 16/16 jobs ok in 835 s: 18 reported variants with articles (27 before catalogues were
dropped; the variants that had only a catalogue entry, such as two large sequencing-study tables, no longer show
one), and the plain-language summary states all 337 finding rows.

### CYP2D6 copy number (wes_cyp2d6 0.1.0, report 0.22.0)

**Truth**: Cyrius (Chen et al., Pharmacogenomics J 2021; 99.3 % concordant with GeT-RM/PacBio truth) on the
1000 Genomes 30x genomes, its 2,504 per-sample genotypes (Table S3 of the preprint's supplement). Full CYP2D6
copies: *5 counts 0, xN counts N, the *68 and *13-type hybrids 0 (they lack the CYP2D6 body), *36-type copies 1.
**Panel** (`tests/cyp2d6_fetch.sh`, `tests/cyp2d6_eval.py`): the 722 samples whose passing genotype has a deletion,
duplication or hybrid and 722 others at random; 1,441 have a GRCh38 exome CRAM, of which chr22:40.6-43.6 Mb was
fetched. The 1000 Genomes exomes come from several capture kits, so each exome was calibrated with the K tuning
exomes of the most similar control-exon depth profile (never itself), as a laboratory builds one reference from
its exomes of one kit. Settings were chosen on the tuning half (even positions) by exact calls: the mean of the
read-odds and depth estimates, at least 20 reads per site, K = 60, *68 threshold 0.6, cut-offs 0.35 / 1.1 / 2.3 /
3.45 / 5.25.

| Held-out half (720 exomes) | Result |
|---|---|
| Exact CYP2D6 copy number (0, 1, 2, 3, 4, 5+) | 620/720 (86.1 %); tuning half 87.5 % |
| Deletion (< 2 copies) found / false | 85/94 (90.4 %) / 4 of 626 (0.6 %) |
| Duplication (> 2 copies) found / false | 167/209 (79.9 %) / 17 of 511 (3.3 %) |
| *68 hybrid found / false | 46/53 (86.8 %) / 77 of 667 (11.5 %): shown as possible, low confidence |
| CYP2D7 3' end (*36) | not detected (the exon 9 sites are rarely covered by exomes) |
| Time; memory | 0.6 s per exome (median; 0.2-0.3 s on the GIAB BAMs); 12 MB |

Errors concentrate in East Asian populations (CDX, CHB, CHS: about 50-65 % exact), where *36+*10 tandems are
common and three-copy genotypes were often called two. How many exomes the kit reference needs (held-out half, each
exome against its K most similar tuning exomes, cut-offs refitted for each K):

| Kit reference | Exact copies | Deletions found / false | Duplications found / false |
|---|---|---|---|
| 5 exomes | 77.2 % | 80.9 % / 1.8 % | 74.2 % / 6.8 % |
| 10 exomes | 82.1 % | 91.5 % / 2.4 % | 75.1 % / 3.9 % |
| 15 exomes | 85.3 % | 90.4 % / 0.5 % | 78.5 % / 2.9 % |
| 30 exomes | 85.8 % | 93.6 % / 0.6 % | 80.4 % / 3.9 % |
| 60 exomes | 86.7 % | 94.7 % / 0.5 % | 79.9 % / 3.5 % |
| all 721 tuning exomes (several kits mixed) | 60.7 % | 50.0 % / 2.1 % | 18.2 % / 3.1 % |

The reference must come from exomes of the same capture kit; from about 15 exomes on the results level off.

**GIAB IDT exomes** (the workflow's alignments, each against a kit reference of the other six): HG001 (NA12878,
GeT-RM *3/*68+*4) was called two copies with a *68, correctly; HG003, HG004, HG006, HG007, NA12891 and NA12892 have
no independent truth here (2, 3, 4, 3, 2 and 2 copies). A six-exome reference is below the 15 recommended. On
Galaxy, `wes_cyp2d6` on the HG001 exome took 5 s (two copies and a *68), and the VCF workflow 0.22 with its summary
ran 16/16 jobs ok in 820 s; the report's pharmacogenomics section and the plain-language summary state the copies.

### Ranked candidate genes (report 0.21.0)

**Published patients** (`tests/ranking_eval.py`): phenopacket-store 0.1.27 (Monarch Initiative, CC BY 4.0) holds
10,377 patients from the literature with their observed HPO terms and causal variants. 9,685 of 773 OMIM diseases
have GRCh38 variants of at most 50 bp; at most five per disease were drawn (2,961). Their variants were annotated
once by the VCF workflow 0.20 (knowledge release 2026-11-28), stripped of their ClinVar fields (the report must
rank them from the evidence; PS1 ignores the variant itself) and added, with the patient's genotype, to the
annotated exome of a GIAB sample: tuning diseases (even positions of the sorted disease list) to HG003 or HG004,
held-out diseases to HG006 or HG007 (hemizygous patients to the male). 78 cases were dropped because the workflow
did not keep the variant (off target or filtered). The background's own findings, about 60 ranked genes per exome
(ClinVar pathogenic variants, carrier alleles, rare candidates), compete with the disease gene. The weights were
chosen on the tuning half by the share of patients with the disease gene first.

| Held-out (1,434 patients, 381 diseases) | Disease gene first | Among the first 5 | Among the first 10 | Ranked at all |
|---|---|---|---|---|
| Combined (report 0.21.0) | **91.7 %** | **96.0 %** | 96.4 % | 98.2 % |
| Phenotype only (ties by variant) | 89.7 % | 95.0 % | 96.0 % | 98.2 % |
| Variant evidence only | 45.5 % | 76.4 % | 85.5 % | 98.2 % |
| The report's tables in reading order (before 0.21) | 0 % | 91.2 % | 95.6 % | 98.2 % |
| Combined, autosomal dominant (592) / recessive (757) / X-linked (56) | 91.2 / 92.7 / 96.4 % | 96.8 / 96.3 / 98.2 % | | |

Tuning half (1,449 patients, 379 diseases): combined 91.3 % first, 97.5 % among five. The report took a median of 20 s per case
(max 24 s) and at most 2.0 GB, as before; the ranking itself adds milliseconds.

How the method came about: the first run (GenCC genes only as disease genes) ranked the disease gene at all in
89.5 % of the held-out patients and first in 83.5 %. The genes it missed were diagnosed on both halves: 310 of the
340 missed variants lay in 73 genes that GenCC does not list yet (recently described, e.g. COX18, AK9), so genes
with an OMIM/Orphanet disease in the HPO annotations were added as disease genes and the benchmark rerun from the
start (the numbers above). The table order of earlier reports lists the background's ClinVar findings first, so a
new candidate was never first there. Simulated patients (`ranking_eval.py cases`: ClinVar ≥ 2-star
pathogenic variants, five terms drawn from the disease's own HPO annotations plus one of another disease; 392 held
out, weights chosen on their tuning half) put the gene first in 99.5 % (phenotype alone 98.5 %, variants alone
62.2 %): an upper bound only, because their terms come from the same annotations the report matches against. The VCF workflow 0.21 on HG001 (HPO terms seizure and global
developmental delay, all inputs) ran 16/16 jobs ok in 835 s and ranked 67 genes; the plain-language summary states
all 336 finding rows.

### Low-confidence calls in the ranking; carriers with a second allele (report 0.35.0)

The first laboratory run (12 Twist exomes, DRAGEN 4.2.11, release 0.35.1) showed two faults. The ranking put
low-confidence calls first: MSH2 c.942+2 at a 21-22 A homopolymer (QUAL 4-9) in three samples, a one-base deletion in a run of seven G
(low quality) in a fourth. And in one exome a ClinVar pathogenic allele of a recessive gene was reported as carrier
status although a second variant of the same gene (not in ClinVar, automated likely pathogenic) was
found too. Both changes were made **after seeing these results**, and the factor 0.3 was set to the existing
genotype-misfit factor, not tuned. The published-patient benchmark above, rerun from the start with report 0.35.0
(same 2,961 cases, backgrounds and knowledge release 2026-11-28; weights chosen on the tuning half as before,
w 3, eps 0.1, misfit 0.3), cannot tune it: the disease gene's own call is low confidence in only 5 of 2,883 cases
(no reference context there, so repeats are not flagged), so the test mostly shows the effect on the background's
competing genes.

| Low-confidence factor | Held out: first | Among 5 | Among 10 | Tuning: first | Time, memory |
|---|---|---|---|---|---|
| 1 (before) | 92.0 % | 96.0 % | 96.4 % | 91.2 % | |
| **0.3 (report 0.35.0)** | **92.1 %** | 96.0 % | 96.3 % | 91.6 % | median 21 s per case (max 26 s), at most 2.0 GB |
| 0.1 | 92.2 % | 96.0 % | 96.3 % | 91.6 % | |

On the 12 laboratory exomes (report rerun on Galaxy, same inputs): MSH2 drops from first to 3rd-5th in three
exomes, the low-quality deletion from first to second in a fourth; the recessive allele moves from carrier status
to review with both variants named, and its gene stays first. No other finding changed category in any sample.

### Plain-language summary (report 0.20.0)

**Check**: the report states each finding row (the categories in `PLAIN_ROWS`: diagnostic, review, candidates,
de novo, CNVs, UPD, mtDNA, mosaic, secondary findings, carriers, pharmacogenomics, risk alleles, HLA, KIR,
haplogroups, panels) and records how many it stated in `report_meta`. It also lists any finding statement without
a row behind it (only the absence statements and those from the CNV summary and runs of homozygosity are allowed).
Report 0.20.0 was rerun on Galaxy on the latest report job of each GIAB exome, with the inputs those reports had:

| Sample | Finding rows stated | Statements | Words | Statements without a finding | Report time (before: 0.19 or older) |
|---|---|---|---|---|---|
| HG001 | 250/250 | 43 | 1,354 | 0 | 38 s (38 s) |
| HG002 | 118/118 | 35 | 1,083 | 0 | 32 s (34 s) |
| HG003 | 108/108 | 26 | 826 | 0 | 32 s (31 s) |
| HG004 | 110/110 | 26 | 803 | 0 | 31 s (32 s) |
| HG005 | 109/109 | 30 | 974 | 0 | 29 s (30 s) |
| HG006 | 112/112 | 27 | 938 | 0 | 31 s (32 s) |
| HG007 | 113/113 | 28 | 864 | 0 | 31 s (31 s) |

The summary itself takes 2 ms and 28 KB (all test inputs); the report's time and memory are unchanged. Reading the
seven summaries changed three things before release: PharmCAT's ambiguous diplotypes (325 possible SLCO1B1
diplotypes in HG005) are condensed to two and a count; an ACMG-review variant already described as de novo is
referred back; and the runs-of-homozygosity statement no longer infers related parents from the total. The GIAB
totals, all from children of unrelated parents, split into 6–26 Mb (HG001, HG004, HG007) and 161–187 Mb (HG002,
HG003, HG005, HG006), so an exome total in that range says nothing about relatedness. The summary and section 9
now state the GIAB range (the earlier section 9 guide said a total above about 70–100 Mb suggests relatedness).
The VCF workflow 0.20 on HG001 (all knowledge files, panel, HPO terms, mtDNA, HLA, KIR and mosaic outputs) ran
16/16 jobs ok in 895 s, with the *plain_summary* output (43 statements, 250/250 finding rows stated).

### CADD (report 0.18.0, CADD v1.7)

**Extract.** `data/build_cadd.sh` reads CADD v1.7 (all SNVs, 87 GB; gnomAD v4.0 indels, 1.3 GB) only where it
overlaps the canonical coding exons ± 50 bp, by remote tabix: 159.5 million alleles, 1.0 GB, in 79 min with 32
readers (peak memory 1.9 GB). Nothing is downloaded in full. `data/build_insilico.sh` joins it with AlphaMissense and
REVEL into the workflows' missense input.

**Thresholds.** CADD PHRED at the ClinGen calibration (Pejaver et al., AJHG 2022, Table 2): PP3 Supporting
[25.3, 28.1), Moderate ≥ 28.1; BP4 Supporting (17.3, 22.7], Moderate (0.15, 17.3], Strong ≤ 0.15. The calibration was
made on an earlier CADD version, so v1.7 was measured on the ClinVar benchmark above (same inputs as report 0.12:
MANE, curated gene-disease table, expert-panel rules, MaveDB, gnomAD coverage and pext), odd chromosomes for tuning:

| Missense policy | Tuning: P/LP → P/LP (wrong) | Tuning: B/LB → B/LB (wrong) | Held-out: P/LP → P/LP (wrong) | Held-out: B/LB → B/LB (wrong) | Held-out expert B/LB | Time | Memory |
|---|---|---|---|---|---|---|---|
| REVEL, AlphaMissense where no REVEL (report 0.17) | 74.8 % (0.2 %) | 43.7 % (0.1 %) | 73.4 % (0.2 %) | 46.3 % (0.0 %) | 70.3 % | 9 s | 0.84 GiB |
| **same, CADD where neither has a score** (chosen) | 74.8 % (0.2 %) | 44.0 % (0.1 %) | 73.4 % (0.2 %) | 46.7 % (0.0 %) | 70.5 % | 9 s | 0.84 GiB |
| CADD alone | 70.4 % (0.3 %) | 44.9 % (0.1 %) | 69.7 % (0.2 %) | 46.1 % (0.0 %) | 68.8 % | 9 s | 0.84 GiB |

CADD alone is weaker than REVEL on pathogenic variants (73.4 → 69.7 % held-out), so it only fills in: on the
held-out half it gave codes to 27 missense SNVs without a REVEL or AlphaMissense score (all ClinVar benign or likely
benign; 16 moved from VUS to likely benign) and changed nothing on the pathogenic side. A first version also
applied CADD to the other effects the report treats like missense (in-frame indels, stop-lost SNVs), which CADD
scores but its calibration does not cover; it gave BP4 to pathogenic in-frame deletions (MSH6) and stop-lost
variants (GCK, IDUA, FGFR3, HBA2), so CADD codes are limited to missense SNVs. For all other variants the score is
shown, not scored.

### gnomAD coverage and exon expression (report 0.12.0)

Two ClinGen considerations were added and tested on the ClinVar benchmark above (tuning half first):
- **PM2 needs coverage.** An allele absent from gnomAD gets PM2 only where at least half of the gnomAD v4.0 exomes
  had ≥ 20 reads (`COVERAGE_MIN_OVER20` 0.2, 0.5 and 0.8 tried). On the tuning half the rule barely changes
  anything: P/LP 74.9 → 74.8 %, B/LB 43.6 → 43.7 % at 0.5, because ClinVar variants lie in well-covered coding exons.
  It matters in samples: in the three GIAB exomes it fired once, on TBP p.Gln94del (HG002, possibly de novo) in the
  CAG repeat that gnomAD exomes barely cover, which moved from VUS to likely benign (BP3 without PM2).
- **pext is shown, not scored.** Removing PVS1 from loss-of-function variants in bases with low pext (GTEx v10; mean
  over tissues < 0.1, or highest tissue < 0.05 or < 0.1, in genes whose best bases reach 0.5) only lost pathogenic
  LoF calls on the tuning half (89.4 → 88.1 % with the mean, → 89.2 % with the highest tissue) and fixed none of the
  four benign LoF variants called LP. pext is printed next to LoF variants for the reviewer.

| Report 0.12.0 | ClinVar P/LP | ClinVar B/LB | Expert P/LP | Expert B/LB | Time | Memory |
|---|---|---|---|---|---|---|
| Tuning half | 74.8 % / 0.2 % | 43.7 % / 0.1 % | 79.1 % / 0.3 % | 44.2 % / 0.2 % | 9 s | 0.84 GiB |
| Held-out half | 73.4 % / 0.2 % | 46.3 % / 0.0 % | 67.4 % / 0.6 % | 70.3 % / 0.1 % | 8 s | 0.84 GiB |
| HG002 report, all inputs (one run) | | | | | 27.7 s | 1.90 GiB |

### Couple carrier screening (wes_couple 0.1.0, report 0.13.0)

**Sensitivity, by spiking.** Real pathogenic alleles were added to two real exomes: HG001 (as the female partner) and
HG002 (male). In each of 10 trials, 20 recessive genes were chosen from the 348 with ≥ 2 held-out ClinVar
pathogenic/likely pathogenic alleles (≥ 2 stars, even chromosomes: the held-out half of the ACMG benchmark). One allele
went into each partner's annotated VCF, as the fully annotated record from the benchmark's VCF-workflow run, with a
heterozygous call. Both reports and the couple tool were then run ([`tests/couple_spike_eval.py`](tests/couple_spike_eval.py)).

| Spiked alleles | Couple genes found | To confirm first | Couple results from the real exomes | Time (10 trials, 10 in parallel) | Memory |
|---|---|---|---|---|---|
| In ClinVar | **194 / 200** | 6 (100 % in all) | 0 | 36 s | 1.3 GiB |
| New: ClinVar annotation removed | **107 / 200** | 2 (54.5 % in all) | 0 | 35 s | 1.3 GiB |

- **Known alleles.** The first run found 193 of 200 and showed two faults, both fixed:
  - The tool dropped low-confidence calls in paralogous genes (VWF, HBA2, CHEK2, NEB). They now count, under
    *to confirm*.
  - SnpEff listed a new overlapping Ensembl 115 gene first for some variants. The report now uses the gene with a
    MANE transcript.
- **New variants.** Each allele must reach P/LP by the automated ACMG classification alone, which happens for about
  74 % of held-out pathogenic alleles (section 7), so about 0.74² of couples are found. Of the 91 missed pairs:
  56 had an allele listed but classified VUS, and 35 had an allele not listed at all (a missense variant with no
  phenotype terms, no strong predictor and no ClinVar data). Such couples need the variants reviewed by hand.

**Real couples.** The six GIAB parents (HG003 × HG004, HG006 × HG007, NA12891 × NA12892) were run through the VCF
workflow release 0.12 in Galaxy and report 0.13 ([`tests/couple_real_eval.py`](tests/couple_real_eval.py)). All 15
pairs of them were screened, the three real couples and 12 unrelated pairs. Each run took 2 s or less.

| Pairs | Couple risks | To confirm | X-linked (female carrier) | One partner a carrier |
|---|---|---|---|---|
| 3 real couples | 0 | 1 (FANCD2, HG006 × HG007) | 0 | 6-9 genes per couple |
| 12 unrelated pairs | 0 | 5 (FANCD2) | 0 | 4-9 genes per pair |

- **Truth check.** The carrier alleles of HG003, HG004, HG006 and HG007 were looked up in their GIAB v4.2.1
  benchmark sets: 12 of 15 inside the benchmark regions are real. The 3 false ones are the same FANCD2
  c.1278+1G>T, near its pseudogene FANCD2P2, called in four of the six parents at allele fractions 0.21-0.35.
- **FANCD2 handling.** FANCD2 was added to the report's paralogous genes (low confidence). The couple tool also
  flags the identical allele in both partners when it is absent from gnomAD or below 0.01 % there: that points to a
  recurrent artefact (or relatedness). Such results go to *to confirm*, never to the couple risks.
- **Inheritance.** Only 6 of the 31 parental carrier alleles reached the child, against the 50 % expected. Three
  of the 31 are the FANCD2 artefact. HG002 inherited none of the 7 real alleles of his parents, which his GIAB truth
  set confirms (chance 1 in 128).
- **Genetic sex.** Running the report on the parents' calls showed that its sex cut-off from chrX heterozygosity
  (< 0.10 male) was too strict for these exomes: off-target X calls give males 0.06-0.11. It was moved to < 0.25 male,
  > 0.40 female (QC-passed calls); all nine exomes are now right (males 0.06-0.11, females 0.56-0.62). HG005 was
  "inconclusive" before.

The ACMG benchmark is unchanged by report 0.13 (held-out P/LP 73.4 %, B/LB 46.3 % on the correct side).

### Mitochondrial DNA from exome reads (wes_mito 0.1.0, report 0.11.0, GIAB IDT exomes)

`wes_mito` was run on the duplicate-marked BAMs of the seven GIAB exomes still on the server: one process
per sample (pinned to cores 64-127), 11 s and 27 MB each.

| Sample | Median chrM depth | ≥ 20× | Homoplasmic | Heteroplasmic | Mixture check (sites) | Time | Memory |
|---|---|---|---|---|---|---|---|
| HG001 | 14× | 14 % | 14 | 0 | — (0) | 11.1 s | 0.03 GiB |
| NA12891 (HG001's father) | 121× | 100 % | 16 | 7 | flagged (3) | 11.7 s | 0.03 GiB |
| NA12892 (HG001's mother) | 49× | 100 % | 15 | 10 | flagged (7) | 11.0 s | 0.03 GiB |
| HG003 | 12× | 13 % | 36 | 0 | — (0) | 11.0 s | 0.03 GiB |
| HG004 | 11× | 8 % | 11 | 0 | — (0) | 10.9 s | 0.03 GiB |
| HG006 | 39× | 98 % | 41 | 6 | — (1) | 11.2 s | 0.03 GiB |
| HG007 | 82× | 100 % | 26 | 28 | flagged (17) | 11.4 s | 0.03 GiB |

The chrM depth follows the two library batches of these exomes (HG001-HG004 low, HG006/HG007/NA12891/NA12892 high).

**Maternal inheritance.** mtDNA comes from the mother only, which checks the homoplasmic calls without a truth set:
- all 14 homoplasmic variants of HG001 are in her mother NA12892;
- 14 of the mother's 15 homoplasmic variants are called in HG001. The other, m.8860A>G, is in 6 of HG001's 7 reads
  (86 %): below the 90 % homoplasmic cut-off, and too few reads for a heteroplasmic call;
- the father NA12891 shares only 6 of his 16 with HG001, all of them common to both parents' haplogroups.

**Mixture check.** HG007 has heteroplasmy at 17 positions that are common homoplasmic variants of other haplogroups
(and a group of calls near 88 %): a second mtDNA lineage, most likely from nuclear mitochondrial segments in its
deeper off-target reads, or contamination. NA12891/NA12892 have 3 and 7 such sites. The report then warns that low
heteroplasmy is unreliable in the sample. There is no mtDNA truth set for these cell lines, so heteroplasmy calls
are not benchmarked.

### HLA typing (wes_hla 0.1.0, report 0.14.0, GIAB IDT exomes)

`wes_hla` was run on the duplicate-marked BAMs of the nine GIAB NovaSeq 6000 IDT exomes (HG002 and HG005 realigned
with the workflow's BWA-MEM settings; IPD-IMGT/HLA 3.66.0; 16 threads, cores pinned) and scored with
[`tests/hla_giab_eval.py`](tests/hla_giab_eval.py) against published types:

* HG001 (NA12878) and its parents NA12891, NA12892: the 1000 Genomes HLA types (Abi-Rached et al., PLoS One 2018);
  HLA-A, -B, -C, -DRB1, -DQB1.
* HG002: clinical sequence-based typing, trio-phased (Chin et al., Nat Commun 2020, Supplementary Table 4); HLA-A,
  -B, -C, -DRB1, -DQA1, -DQB1. For HG003 and HG004 this gives the allele each passed to HG002 (one per gene).
* HG005 and its parents: no published types; Mendelian consistency only.

Nothing was fitted: T1K runs with its `--preset hla` defaults and the quality cut-off (20 of 60) was set before the
runs; the G-group rule is the definition of the resolution exome reads can give.

| Sample | Two-field match | Same G group | High-confidence calls: match | Low-confidence genes | Time | Memory |
|---|---|---|---|---|---|---|
| HG001 | 10/10 | 10/10 | 10/10 | – | 2:52 | 3.6 GiB |
| NA12891 | 10/10 | 10/10 | 10/10 | – | 3:00 | 3.6 GiB |
| NA12892 | 10/10 | 10/10 | 10/10 | DRB5 (artefact, see below) | 2:50 | 3.6 GiB |
| HG002 | 11/12 | 12/12 | 10/10 | DQA1 | 2:51 | 3.8 GiB |
| HG003 (one allele per gene) | 5/6 | 5/6 | 5/5 | DQA1, DRB5 | 2:54 | 3.7 GiB |
| HG004 (one allele per gene) | 5/6 | 6/6 | 5/5 | DQA1 | 2:49 | 3.7 GiB |
| **All** | **51/54 (94.4 %)** | **53/54 (98.1 %)** | **50/50 (100 %)** | | | |

Per gene: HLA-A, -B, -C, -DRB1 and -DQB1 10/10 each, at two fields and with high confidence. HLA-DQA1 is the weak
gene: 1/4 at two fields, 3/4 in the same G group (DQA1\*01:05 for 01:01, identical in exon 2), and every DQA1 call
is low confidence (T1K quality < 20 or competing candidates), in all nine samples. HG003's DQA1\*03:01 was called
03:100N. **Mendelian consistency** over HLA-A, -B, -C, -DRB1, -DQA1, -DQB1, -DPA1 and -DPB1: HG001 trio 8/8,
HG005 trio 8/8, HG002 trio 7/8 (DQA1, low confidence). Spurious DRB3/DRB4/DRB5 calls (reads of a related DRB gene,
e.g. DRB5 with DRB1\*01:01/01:01 in NA12892, all three secondary genes in HG006) are marked low confidence by the
DR-haplotype rule.

The runs took 2:37-3:00 min each (T1K's read extraction from the whole BAM is most of it; the allele reference is
built in 15 s), 3.5-3.8 GiB. As a Galaxy job on HG001 (4 slots) `wes_hla` took 175 s and PharmCAT with the HLA
outside calls 19 s; PharmCAT then reported HLA-A and HLA-B as outside calls (\*01:01/\*11:01, \*08:01/\*56:01) and gave
the CPIC recommendations for abacavir, allopurinol, carbamazepine and oxcarbazepine (standard use: no risk allele). Associations found: HG001 and
NA12891 DQ2.5 (the DR3-DQ2.5 haplotype of the CEPH family), NA12891 DQB1\*06:02, HG006 B\*51; no CPIC risk allele
(B\*57:01, B\*15:02, A\*31:01, B\*58:01) in the nine. Celiac DQ2/DQ8 is excluded for HG004 and the HG005 family
from DQB1 alone (no DQB1\*02 or \*03:02), and *not determined* where DQB1\*03:02 meets an uncertain DQA1 (HG002,
HG003).

### mtDNA and Y haplogroups (wes_mito 0.2.0, wes_yhaplo 0.1.0, report 0.15.0)

Two truth sets, scored on the trees themselves (`tests/haplogroup_eval.py`): a call is the **same** node as the
truth, **more derived** (a descendant: a newer tree, or more markers), **less resolved** (an ancestor: correct, fewer
markers) or on **another branch** (an error); *consistent* = the first three.

* **1000 Genomes phase 3 exomes**: 104 males, 4 per population from all 26 populations, chosen to cover different
  major Y lineages (31 major lineages, A0 to T). The chrM and chrY reads of their GRCh38 exome CRAMs (2010-2013
  captures, HiSeq 2000) were fetched by region. Truth for mtDNA: the curated phase 3 mtDNA sequences from the
  low-coverage genomes, classified with the same HaploGrep3 tree; truth for Y: Poznik et al. (Nat Genet 2016), most
  derived SNP placed on the YFull tree (from low-coverage genomes *and* these exomes, so not fully independent).
  The panel's mtDNA coverage ranged from 4 % to 100 % (median 100 %; 15 samples below 40 %, 5 without chrM reads).
  The 40 % coverage gate of the mtDNA confidence was set on the odd-numbered half of the panel (the first 0.1 step
  above every tuning sample whose call was less resolved or wrong) and is reported on the other half.
* **GIAB IDT exomes** (NovaSeq 6000, the workflow's BWA-MEM alignments): truth = the same tools on the deep GIAB
  genomes (Illumina 100-300×; about 110,000× on chrM; chrY 2.8-26.6 Mb for HG002 and HG006), plus maternal and paternal
  consistency in the trios.

| Panel | mtDNA: consistent | same / more derived / less resolved / other branch | Y: consistent | same / more derived / less resolved / other branch | Time per sample (mtDNA; Y) | Peak memory |
|---|---|---|---|---|---|---|
| 1000 Genomes, 104 males (5 without chrM reads: no call) | 96/99 (97.0 %) | 81 / 2 / 13 / 3 | 101/101 (100 %)¹ | 13 / 25 / 63 / 0 | 1.6 s (max 5.8); 3.2 s (max 5.2) | 214 MB; 126 MB |
| GIAB exomes vs deep genomes | 7/7 | 7 / 0 / 0 / 0 | 2/2 | 0 / 0 / 2 / 0 | 1.3-2.2 s; 2.0-2.4 s | 201-221 MB; ≤ 196 MB |

¹ 3 more truth SNPs (I2-S434, D2-JST022456, FH-M2713) are not in the YFull marker list and could not be placed; their
calls (F\*, D-Z1527, H-Z5866\*) are in the expected lineages. 98 of 104 Y calls reached the truth's major
haplogroup (A-T) or below; six stopped at the paragroup F\* (older captures with few Y markers).

**mtDNA confidence, held-out half** (52 samples): high 30 (27 same, 1 more derived, 2 less resolved, 0 other
branch), medium 11 (all same), low 9 (2 other branch, 6 less resolved, 1 same), no call 2. All three wrong mtDNA
calls of the panel had less than 26 % of the mtDNA covered, where HaploGrep3 still reported quality 0.5-1.0.

**GIAB exomes** (9 samples): mtDNA H13a1a1a (HG001, NA12892), H5a7 (HG002, HG004), K1a1b1a (HG003), F2b1 (HG005,
HG007), D4a3a (HG006), H1e1a8 (NA12891), each identical to the deep genome where one was available (7/7); maternal
consistency 3/3 trios. Y: J-L816 (HG002, HG003; genome J-ZS2721, more derived), D-N1\* (HG005, HG006; genome
D-MF618315), I1\* (NA12891); paternal consistency 2/2; the four women were not typed (Y/X read ratio 0.012 against
0.18-0.29 in the men: sex check 9/9). Each tool took a few seconds and about 200 MB; as Galaxy jobs on HG003
(16 slots) `wes_mito` with the haplogroup took 24 s and `wes_yhaplo` 15 s.

**Workflow run**: the VCF workflow 0.15 on HG001's calls with all knowledge inputs and the Galaxy outputs of
`wes_mito` 0.2.0 and `wes_yhaplo` ran 16/16 jobs ok (804 s); the report lists the mtDNA haplogroup (H13a1a1a, high)
and "Y haplogroup: not typed" with the genetic sex, the haplogroup details in the mitochondrial section, and a
`haplogroup` row in the findings TSV.

### KIR genes (wes_kir 0.1.0, wes_hla 0.2.0, report 0.16.0)

`tests/kir_eval.py`; gene content (present/absent) of the 17 KIR genes.

* **1000 Genomes exomes against their genomes**: the 104 males of the haplogroup panel; 100 also have a 30× genome
  (NYGC). The reads of chr19:54.6-55.0 Mb and the chr19 alternative haplotypes (GRCh38DH carries KIR haplotypes as
  alts) were fetched from both CRAMs. Truth: T1K (`kir-wgs` preset) on the genome, a gene present when its abundance
  is ≥ 25 % of the framework genes' mean. The exome cut-offs were chosen on the even half (49 samples) by accuracy
  over all gene calls: T1K quality added nothing (0 = any called allele) and the abundance cut-off is 10 % of the
  framework genes. The same cut-offs were chosen with a truth threshold of 15 % or 35 %.
* **GIAB IDT exomes** (the workflow's BWA-MEM alignments, the KIR region plus the unmapped reads): HG002 and HG005
  against their HPRC assemblies annotated by SKIRT (Zenodo 8094803, CC BY 4.0), and trio consistency (each gene of
  a child in a parent).

| Panel | Gene calls correct | Sensitivity / specificity | Gene content identical | AA/Bx genotype | B-content group | Time per sample | Peak memory |
|---|---|---|---|---|---|---|---|
| 1000 Genomes, held-out half (51) | 864/867 (99.7 %) | 100 % / 98.9 % | 48/51 | 51/51 | 51/51 | 95 s¹ | 2.7 GB¹ |
| 1000 Genomes, tuning half (49) | 830/833 (99.6 %) | 100 % / 98.9 % | 46/49 | 49/49 | 49/49 | | |
| GIAB HG002, HG005 vs assemblies | 34/34 | 100 % / 100 % | 2/2 | 2/2 | 2/2 | 13 s | 1.0 GB |

¹ The 1000 Genomes extracts include the full-length alternative haplotypes of the leukocyte receptor complex (about
2.9 million reads); on a workflow BAM (Ensembl primary assembly) the tool took 13 s (median of 9) and 1.0 GB.

The three wrong calls of the held-out half were KIR2DL5B (1) and KIR2DL5A (2) called present (paralogues that exome
reads tell apart poorly); no present gene was missed. GIAB: HG002 Bx (Cen A/B, Tel B/B; KIR2DS2 without KIR2DL2, as
in its assembly), HG005 AA, both 17/17 genes; trios consistent (HG002 12/12 genes in a parent, HG005 9/9, HG001
16/16); HG005-HG007 all AA. With the earlier quality cut-off of 20, HG005's KIR2DS4 (quality 16) was missed.

**HLA ligands**: the exon-2 rule of `wes_hla` 0.2.0 gave the published KIR ligand group for 28 of 28 well-known
alleles (B\*57:01, B\*27:05, B\*44:02, B\*51:01, B\*13:02, B\*58:01, B\*38:01 Bw4; B\*08:01, B\*07:02, B\*35:01,
B\*15:01 Bw6; B\*46:01 C1; ten HLA-C alleles C1/C2; A\*23/24/25/32 Bw4). `wes_hla` 0.2.0 also reads T1K's exon
coordinates as 1-based (0.1.0 shifted the exons by one base, which split 202 G groups on intron differences); the
GIAB HLA results did not change (51/54 two-field, 53/54 G group, 50/50 high-confidence calls, same Mendelian checks).

**Galaxy**: on HG003 (16 slots) `wes_hla` 0.2.0 took 169 s and `wes_kir` 16 s: Bx, Cen A/B, Tel A/B (Better),
with the pairs KIR2DL1-C2 (C\*06:02), KIR2DL2/3-C1 (C\*12:03), KIR3DL1-Bw4 (B\*13:02, B\*38:01). HG001 (C1/C1,
Bw6/Bw6): KIR2DL1 and KIR3DL1 without their ligands. The VCF workflow 0.16 on HG001's calls with all knowledge
inputs and the Galaxy outputs of `wes_hla` 0.2.0 and `wes_kir` ran 16/16 jobs ok (13 min); the report's section 8
lists the KIR genes, genotype, motifs, B-content group and ligand pairs, and the findings TSV a `kir_genotype` row.

### Gene panels (report 0.17.0, PanelApp snapshot of 22 November 2026)

**Panel suggestions** (`tests/panel_eval.py`): simulated patients from the 7,117 diseases of `phenotype.hpoa` that
HPO links to exactly one gene and that have ≥ 5 phenotype terms. Each patient gets 5 (or 2) of the disease's own
terms at random and 1 term of another disease; a suggestion is right when the panel has the disease gene rated
green. 1,500 patients per half (diseases at even/odd positions); the ranking method was chosen on the even half by
the share of patients with a right panel among the first three, and the evaluation's scoring is checked against the
report's own function.

How the rule came about (each step changed what is suggested, not how the methods are scored):
1. Counting any panel, *sum* won by putting a superpanel first (median 4,449 green genes: Mendeliome, Paediatric
   disorders): right, but useless as a suggestion.
2. A cap of 500 green genes made *max* (the best green gene) win, but a Galaxy run with two general terms (seizure,
   developmental delay) showed ties at full score and single-gene panels first. *max_sum* (ties broken by the sum
   over the green genes) was added; it won on the tuning half with 5 and with 2 terms.
3. The cap also hid the epilepsy panels (GE 402: 632 green genes). Superpanels are now recognised by PanelApp's own
   panel type (*Super Panel*, *Superpanel*), untyped exome-wide lists by size (> 1,000 green genes), and screening
   and research lists by name; 45 of the 685 panels are not suggested. *max_sum* won again on the tuning half.

| Method (final rule) | Held-out, 5 terms: right panel first | in first 3 | Held-out, 2 terms: first | in first 3 | Green genes of the first panel (median, 5 / 2 terms) |
|---|---|---|---|---|---|
| **max_sum** (chosen) | 1,226/1,403 (87.4 %) | 93.8 % | 768/1,396 (55.0 %) | 71.1 % | 547 / 547 |
| max | 75.6 % | 82.9 % | 27.2 % | 38.2 % | 18 / 9 |
| sum_sqrt | 64.9 % | 80.4 % | 46.7 % | 65.5 % | 370 / 250 |
| sum_log | 52.0 % | 72.7 % | 43.4 % | 64.8 % | 795 / 547 |
| sum | 47.3 % | 66.6 % | 40.9 % | 60.8 % | 795 / 795 |
| share | 38.4 % | 58.4 % | 22.1 % | 36.7 % | 5 / 1 |

For 6.5 % (5 terms) and 6.9 % (2 terms) of the held-out diseases the gene is green on no suggestible panel, so no
suggestion could be right; the rates exclude them. About 8 ms per patient (31 s and 287 MB for both halves). The
patients' terms come from the same annotations the matching uses, so real patients will see lower rates: the figures
are an upper bound and a comparison between methods. *max_sum* buys its accuracy with broader panels (median 547
green genes against 18 for *max*).

### The FASTQ workflow's reference: second copies masked (run_fastq.py, release 0.45)

The first laboratory exome run from its FASTQ files (L10) showed a fault of the FASTQ workflow: the Ensembl primary
assembly holds some sequence twice that a person has once. These are the pseudoautosomal regions (on X and on Y) and
the false duplications of GRCh38 named by the Genome Reference Consortium, most of them on chromosome 21. Reads there
align equally well to both copies, get mapping quality 0, and the genes are lost: CBS, CRYAA, U2AF1, SIK1, SHOX, CSF2RA,
CRLF2 and others. `data/mask_reference.py` writes the second copies as N (4.1 Mb; coordinates unchanged; 27 s, 10 MB).
Its chromosome Y is base for base that of the 1000 Genomes reference hs38DH.

| Exome (median depth) | Reference | Targets read by DRAGEN and lost here, of 287,879 | on 21 | on X | False "partial loss of chromosome 21" | Time, whole workflow | Mapping | Lowest free disk |
|---|---|---|---|---|---|---|---|---|
| L10 (7x) | Ensembl, unmasked | 364 | 115 | 156 | yes | 1.29 h | 58 min | 30 GB |
| L10 (7x) | masked | 52 | 0 | 1 | no | 1.29 h | 58 min | 24 GB |
| L12 (50x) | masked | 54 | 0 | 0 | no | 2.4 h* | 74 min | 10 GB |

Lost: under 0.1 of the median depth here and over 0.5 in the DRAGEN BAM of the same library. The targets still lost
are in gene families with near-identical copies (NBPF, GOLGA, NPIP); 717 (L12) and 796 (L10) targets are the other way
round, read here and lost by DRAGEN. Memory was not recorded by Galaxy; building the BWA index takes 5-6 GB.
\* With a restart: a shared conversion of ClinVar had been deleted by hand while L12 ran, and one step was run again.

**All earlier FASTQ validations in this section used the unmasked file**, so their figures do not cover these genes.
The DRAGEN BAMs of L10 and L12 have normal depth in these genes, so the DRAGEN-based reports do not have this fault.

**L12, findings against the DRAGEN-based report** (another aligner and variant caller on the same reads):

| Findings | DRAGEN | FASTQ | same |
|---|---|---|---|
| HLA types, blood groups, haplogroups, KIR, PMS2, HBA | 17 | 17 | 17 |
| Pharmacogenes (`pgx`) | 12 | 12 | 12 |
| ClinVar associations | 112 | 119 | 112 |
| ClinVar drug responses | 59 | 60 | 58 |
| Candidates | 16 | 32 | 11 |
| CNVs, high confidence | 14 | 10 | 4 |
| CNVs, low confidence | 21 | **247** | 7 |

Two things are not right yet. The CNV panel comes from the DRAGEN BAMs of the run, and the two aligners differ in
repeated genes, so the FASTQ run reports many false low-confidence CNVs. And FreeBayes calls more one-base insertions in
homopolymers than DRAGEN, which the laboratory's artefact list (from DRAGEN calls) does not know. Both need laboratory
references built from FASTQ runs (ROADMAP item 30). Until then the DRAGEN-based report is the one to read for CNVs.

**All 12 exomes of run 261008 from FASTQ** (2026-12-17/18, on the new data disk, masked reference, DRAGEN-based
laboratory references): every Galaxy job ok, 51 per exome, 1.3 h (L10, 7x) to 4.7 h (L5) per exome, one exome at a time.

### Laboratory references from FASTQ runs (run_dragen.py --from-fastq; tested, not adopted)

ROADMAP item 30. With the DRAGEN-based references a FASTQ report has many false low-confidence CNVs (above). `run_dragen.py
--from-fastq` (section 3) builds the same references from the FASTQ runs instead: each exome's from the other FASTQ
runs of run 261008 (leave-one-out, L10 excluded as in all panels), then analyses the exome again with them. Nothing is
tuned, so there is no held-out half. Rules fixed beforehand: adopt if (1) the median low-confidence CNVs per exome fall
by at least half, (2) the high-confidence CNVs shared with the DRAGEN-based report do not fall in total, (3) no
candidate, ClinVar pathogenic association, secondary finding or high-confidence CNV that the FASTQ report with
DRAGEN-based references (B) shares with the DRAGEN-based report (A) is lost with the FASTQ-based references (C), and
(4) the candidates not in A do not rise in total. Scored by `tests/fastq_panels_eval.py`.

| Exome | Low-conf. CNVs A / B / C | High-conf. CNVs A / B / C | of them shared with A: B / C | Candidates A / B / C | B's findings shared with A, lost in C |
|---|---|---|---|---|---|
| L1 | 21 / 410 / 35 | 18 / 13 / 29 | 6 / 11 | 12 / 25 / 25 | 1 of 19 |
| L2 | 26 / 327 / 34 | 11 / 8 / 17 | 2 / 4 | 10 / 28 / 28 | 0 of 12 |
| L3 | 41 / 376 / 57 | 13 / 11 / 25 | 2 / 7 | 12 / 32 / 32 | 0 of 14 |
| L4 | 19 / 308 / 32 | 13 / 7 / 24 | 2 / 10 | 13 / 29 / 29 | 0 of 16 |
| L5 | 37 / 450 / 35 | 14 / 11 / 20 | 3 / 13 | 19 / 33 / 33 | 0 of 25 |
| L6 | 26 / 404 / 30 | 13 / 14 / 20 | 7 / 11 | 14 / 28 / 28 | 0 of 21 |
| L7 | 16 / 303 / 30 | 18 / 15 / 33 | 10 / 13 | 19 / 35 / 35 | 1 of 30 |
| L8 | 31 / 434 / 32 | 13 / 10 / 19 | 2 / 7 | 10 / 33 / 33 | 1 of 12 |
| L9 | 34 / 305 / 54 | 22 / 13 / 28 | 8 / 14 | 15 / 31 / 31 | 1 of 22 |
| L10 (7x) | 6 / 9 / 8 | 2 / 1 / 5 | 0 / 1 | 7 / 6 / 6 | 0 of 1 |
| L11 | 24 / 374 / 38 | 15 / 11 / 20 | 4 / 11 | 10 / 30 / 30 | 1 of 17 |
| L12 | 21 / 247 / 38 | 14 / 10 / 23 | 5 / 11 | 16 / 33 / 33 | 1 of 20 |
| **Total** | 302 / 3,947 / 423 | 166 / 124 / 263 | 51 / 113 | 157 / 343 / 343 | **6 of 209** |

- Rule 1 met: median low-confidence CNVs 350.5 -> 34.5.
- Rule 2 met: high-confidence CNVs shared with A 51 -> 113.
- Rule 4 met: candidates not in A 202 -> 202. The candidates are the same in B and C.
- **Rule 3 not met: 6 lost. Not adopted.**

The six losses, each traced afterwards:

- **An MSH2 call at the poly(A) splice donor in one exome** is the noisy site of item 23. With the DRAGEN-based list it is a
  recurrent artefact (secondary finding to review). With the FASTQ-based list it became a high-confidence,
  *reportable* secondary finding: a known artefact reported as a finding.
  - The site is as noisy in the FASTQ runs: 11 of 12 exomes have a call there.
  - The noisy-site rule wants a median QUAL below 30. That threshold was set on DRAGEN's QUAL (3-30 at this site), but
    FreeBayes gives the same calls QUAL 34-227.
  - The common one-base deletion of the run is in gnomAD, so no single allele is listed either.
- **Four high-confidence CNVs are not called with the FASTQ-based CNV panel:** an HLA class II
  duplication, a small deletion on X, and three GSTT4 copy changes, which count as
  three losses.
  - Rerun with each panel, the five calls have log10 Bayes factors of 5.8-10.4 with the DRAGEN panel and are absent
    with the FASTQ panel.
  - The exome's own depths are nearly the same in both (one GSTT4 deletion at 0.46-0.76 of the panel against
    0.47-0.69); a different panel depth at single targets moves the segment under the threshold.
  - GSTT4/GSTT2B and HLA-DR/DQ are common copy-number polymorphisms that some panel members carry.

Gains (a description after the results, not a rule): C shares 270 key findings with A, B 209. Most of the gain is in
high-confidence CNVs; C also has 150 high-confidence CNVs not in A, B 73.

Time and memory (on a server shared with other jobs):
- Adopting the 12 FASTQ runs (BAM index, VCF): about 1 min per exome.
- Mosaic scans: 76-988 s per exome.
- Leave-one-out references: 686-808 s per exome.
- The second pass in Galaxy: about 3 h for 12 exomes, waiting in the Slurm queue behind each other.
- Whole run: 4.96 h; the driver's peak memory 333 MB; `wes_cnv` 15-17 s and 0.97 GB per exome.

What it would take: a noisy-site rule that does not depend on the caller's QUAL scale (or the DRAGEN noisy sites kept
beside the FASTQ list), and a CNV panel that does not drop common polymorphic CNVs. Both are changes made after seeing
these results, so they need another run's exomes to test them. Until then a FASTQ report uses the DRAGEN-based
references, and the DRAGEN-based report is the one to read for CNVs.

### Noisy sites for any caller (artefact list; tested, not adopted)

ROADMAP item 34. Item 30 showed that the noisy-site rule (median QUAL < 30) needs DRAGEN's QUAL scale. Two rules that
do not depend on the caller were tried in `data/build_artefact_list.sh`:
- (a) `repeat`: no QUAL bound; the site must overlap a reference homopolymer of >= 8 bp or a tandem repeat (period
  2-6) spanning >= 12 bp.
- (b) `percentile`: the median QUAL below the 10th percentile of all input calls' QUAL.

The rules were fixed beforehand. Tuning used leave-one-out lists of the 12 exomes of run 261008, from their FreeBayes
calls (the FASTQ runs of item 30) and from their DRAGEN calls. A candidate qualifies if (1) every FreeBayes list holds
MSH2's poly(A) site and (2) the DRAGEN lists keep >= 90 % of the current noisy sites. Of those that qualify, the one
that marks fewer rare calls is chosen. Held out, to be looked at once after the choice: GIAB HG001, HG002 and HG005
FreeBayes calls, with no real variant marked. Scored by `tests/noisy_rule_tune.py`.

| Rule | FreeBayes lists with MSH2 | FreeBayes noisy sites (12 lists) | DRAGEN noisy sites (12 lists) | DRAGEN sites of the current rule kept | Rare calls marked, FreeBayes / DRAGEN (12 exomes) | Time, 12 lists | Peak memory |
|---|---|---|---|---|---|---|---|
| current (`qual`, QUAL < 30) | 0 of 12 | 40,924 | 4,291 | 100 % | 7,587 / 2,067 | 32 min / 11 min | 0.33 / 0.05 GB |
| (a) `repeat` | 12 of 12 | 147,535 | 2,357 | **28.2 %** | 44,120 / 396 | 32 min / 11 min | 0.33 / 0.05 GB |
| (b) `percentile` | **0 of 12** | 31,342 | 2,661 | **62.2 %** | 5,698 / 1,545 | 33 min / 11 min | 0.48 / 0.05 GB |

Times are for 12 leave-one-out lists with the evaluation of each exome (FreeBayes / DRAGEN calls). The peak memory is
the evaluation script's with its builds.

- **No candidate qualifies, so nothing is adopted** and the held-out GIAB check was not run.
- (a) finds MSH2, but most of DRAGEN's noisy sites are not in reference repeats. On FreeBayes calls it marks about
  3,700 rare calls per exome, far too many.
- (b) still misses MSH2: FreeBayes' QUAL there is above the 10th percentile of its calls.
- The default stays `qual`. A FASTQ run keeps the DRAGEN-based artefact list (with its noisy sites), and a laboratory
  without DRAGEN calls should know that its list may miss such sites (section 2).

Found on the way and fixed:
- **Atomised `*` alleles.** `bcftools norm --atomize` leaves a `*` allele beside the real one in FreeBayes'
  multi-allelic records (`C>G,*`), so the builder counted `C>G,*` and `C>G` as different alleles. It now splits them
  again and drops the `*`, as the report already did. A FreeBayes list of 11 exomes went from 101,888 to 101,556
  records; a DRAGEN list is byte for byte the same.
- **The evaluation's gnomAD frequencies.** `tests/noisy_sites_eval.py` read the gnomAD frequency that the FASTQ
  workflow had already written into its VCFs, and failed on `*` alleles. It now removes the old field before
  annotating and takes the first allele.

### Chromosome arms and the mosaic fraction (wes_cnv 0.4.0, report 0.45.0, release 0.51)

ROADMAP item 35. Since release 0.7, `wes_cnv` has named whole-chromosome gains and losses from the median ratio per
chromosome, with fixed bounds: 1.10/0.90 'partial', 1.35/0.65 'whole copy'. Version 0.4.0 adds:
- the median ratio of each arm (p and q, split at the GRCh38 centromeres of UCSC's cytoband table; the acrocentric
  chromosomes have only q);
- calls of an arm change when its chromosome as a whole is not called;
- the share of cells a change implies (2 |ratio - 1|, to 5 %);
- bounds set against the noise of real exomes.

The report names arm changes as such, and the plain-language summary says "Chromosome arm".

**Validation** (`tests/aneuploidy_eval.py`):
- **Simulated changes in real exomes.** Per-target read counts were thinned (binomial) or raised (Poisson) on
  chromosomes 8, 13, 18 and 21 and on arms 1q, 5p, 12p and 18q, gains and losses, by the factor of a mosaic fraction
  f (1 ± f/2). The fractions were 10, 20, 30, 50 and 100 %, with the unchanged exome alongside.
- **Exomes.**
  - Tuning: L1-L6 of run 261008, each with its leave-one-out DRAGEN CNV panel.
  - Held out: L7-L9, L11 and L12, and the 9 GIAB IDT exomes, each with the other 8 as its panel.
- **Rule fixed beforehand.** Each bound is the smallest deviation from 1 that gives no call on any unchanged tuning
  exome (autosomes, where calls are made), plus 0.01. That gives **0.024** for whole chromosomes and **0.0273** for
  arms (before: 0.10).
  - *Disclosed:* the first scoring also counted chromosome X, where no call is made. It gave 0.037 and 0.0383, and
    was corrected to the rule as written after the held-out results had been seen.
- **Raised in a noisy exome (added after the results, disclosed).** The rerun of run 261008 gave L10 (7x, failed QC,
  never part of the panels or the validation) ten false calls at median ratios 0.92-1.08. So each bound is now raised
  to 4 times the exome's own spread (MAD) of its autosomes' (arms') medians, where that is larger. One changed
  chromosome hardly moves that spread.
  - L10's spread is 0.033, against at most 0.0126 in the 20 validated exomes, so its bounds become 0.134 and it gets
    no call.
  - The factor 4 is about the largest of some 40 values of normal noise, not tuned. The figures below include the
    raise; it lifted the bounds of L3, L7, HG002, HG005, HG007 and NA12891.

| Change | Mosaic fraction | Found, held-out exomes (14 × 4 places) | Estimated fraction (median) | Its error (median) |
|---|---|---|---|---|
| Whole chromosome, gain | 10 % | 42 of 56 | 9.0 % | 1.6 points |
| | 20 % / 30 % / 50 % | 56 / 56 / 56 of 56 | 18.6 / 28.2 / 47.6 % | 1.6 / 2.0 / 2.5 |
| | 100 % (trisomy) | 56 of 56 | 96.6 % | 3.4 |
| Whole chromosome, loss | 10 % | 51 of 56 | 10.2 % | 1.2 |
| | 20 % / 30 % / 50 % | 56 / 56 / 56 of 56 | 20.0 / 30.0 / 50.2 % | 1.3 / 1.3 / 1.3 |
| | 100 % (monosomy) | 56 of 56 | 100 % | 0 |
| Arm, gain | 10 % | 41 of 56 | 8.9 % | 1.8 |
| | 20 % / 30 % / 50 % | 56 / 56 / 56 of 56 | 18.3 / 28.0 / 47.6 % | 2.0 / 2.2 / 2.6 |
| | 100 % | 56 of 56 | 96.5 % | 3.5 |
| Arm, loss | 10 % | 50 of 56 | 10.4 % | 1.5 |
| | 20 % / 30 % / 50 % | 56 / 56 / 56 of 56 | 20.3 / 30.2 / 50.4 % | 1.8 / 1.6 / 1.3 |
| | 100 % | 56 of 56 | 100 % | 0 |

Without the raise, the 10 % rows were 44, 56, 44 and 54 of 56.

- **False calls:** none in any of the 20 unchanged exomes. The largest autosomal deviations of the held-out exomes are
  NA12891's 0.020 for a chromosome and HG007's 0.025 for an arm.
- **Gains read slightly low:** a full trisomy gives a median ratio of 1.47-1.48, not 1.5. The normalisation (median
  autosomal depth, the panel's first principal component) takes part of a large gain away.
- **What a call can be:** a change of a whole arm looks the same as a large CNV covering the arm, and a mosaic looks
  the same as a large CNV covering part of the chromosome. Both need a karyotype or chromosomal microarray.
- **Time and memory:** `wes_cnv` takes 16 s and 1.0 GB per exome, as before. The 1,620 simulation runs took 23.5 min
  with 16 at a time.
- **Not tested:** the X chromosome (its sex-complement call is unchanged) and arms other than the four simulated.

**End to end** (Galaxy, run 261008: `wes_cnv` 0.4.0 rerun on each exome with its leave-one-out panel, then the report
0.45.0 with its outputs, against the reports of release 0.49):
- **No chromosome or arm change in any of the 12 exomes.** The findings and plain-language summaries are identical
  but for the version, date and fingerprint rows.
- **L10** (7x) gets raised bounds (0.133) and a sentence saying that only larger changes are seen there.
- **Time:** the `wes_cnv` jobs took 29-34 s in Galaxy, the reports 33-46 s.
- **Panel input:** the panels' per-target depth files of release 0.39 had been purged in a disk cleanup, so they were
  uploaded again from `panels/without_<sample>/cnv` (the same files).

### What a mosaic variant does (wes_mosaic 0.3.0, report 0.46.0, release 0.52)

ROADMAP item 36. Until now the mosaic calls carried their gene only: a synonymous change and a stop gain in a disease
gene looked alike, and both reached the plain-language summary.
- `wes_mosaic` 0.3.0 looks up each call in ClinVar (classification and review status at the same allele) and in the
  workflow's missense scores (AlphaMissense, REVEL) with `bcftools query`, as it already did for gnomAD.
- The report works out each call's effect on the MANE Select transcript of its gene
  ([`effect.py`](tools/wes_clinical_report/effect.py): SnpEff's terms and splice-region sizes). It uses the transcript
  models the report already reads for 5′UTR start signals (item 33). Their table now also carries each transcript's
  coding end from the Ensembl GFF3 (`data/build_utr_models.py`, `install.sh` rebuilds an older table), because
  selenoproteins read a UGA as selenocysteine and do not end at the first stop.
- Ordering and findings as in section 4g: ClinVar pathogenic first, then loss of function, other protein changes and
  the rest; only protein-changing, splice-site or ClinVar-pathogenic calls in disease genes become findings.

**Validation** (`tests/effect_eval.py`): the effect of every germline SNV of the GIAB HG001, HG002 and HG005 exomes
(FreeBayes calls) against the workflow's own SnpEff 5.4c (`-ud 0 -ss 2`, database GRCh38.115) on the same MANE Select
transcript. Counted: the SNVs that either gives a coding or splice effect. Tuning: odd chromosomes; held out: even.
Rule fixed beforehand: the most severe effect agrees on at least 99 % of the held-out SNVs and the amino-acid change on
at least 99 % of the missense ones.

| Half | SNVs | Most severe effect agrees | Missense amino-acid change agrees | Time | Memory |
|---|---|---|---|---|---|
| Tuning (odd), first version | 39,463 | 39,443 (99.949 %) | 17,748 of 17,748 | 0.6 s | 0.19 GB |
| Tuning (odd), with the coding ends | 39,463 | 39,452 (99.972 %) | 17,756 of 17,756 | 0.6 s | 0.19 GB |
| **Held out (even)** | 29,863 | **29,858 (99.983 %)** | **12,770 of 12,770** | 0.5 s | 0.16 GB |

- **Adopted.** The coding end was added on the tuning half, before the held-out half was scored. The first version
  ended selenoproteins (SELENON, GPX1 and others) at their selenocysteine UGA.
- **The differences that remain:**
  - SnpEff calls the last 3 bases of a transcript a splice region, though there is no splice site there; the report
    calls them 3′UTR (11 tuning, 4 held-out SNVs).
  - One transcript starts at a CUG (leucine) codon: SnpEff says start lost, the report missense.
- Time is for the effects of all SNVs once the models and sequences are read (6-7 s); SnpEff took about 2 min and 6.6
  GB per exome.

**End to end** (Galaxy, run 261008: `wes_mosaic` 0.3.0 rerun on each exome with ClinVar and the missense scores, then
the report 0.46.0 with its outputs and the new transcript models, against release 0.51):
- **219 mosaic calls** in the 12 exomes:
  - 212 got an effect: 123 missense, 87 synonymous, 1 synonymous in a splice region and 1 stop gain (in a gene
    without a GenCC disease);
  - 7 lie outside a MANE Select transcript;
  - 52 are in ClinVar, none pathogenic or likely pathogenic.
- **Mosaic findings:** 27 before, 14 now. The 13 that dropped are synonymous calls in disease genes. All 14 left are
  missense, now named with their amino-acid change, ClinVar class and AlphaMissense score.
- **Nothing else changed:** no other finding row differs from 0.51.
- **Time:** the mosaic jobs took 37-1,237 s in Galaxy (mostly the pileup; several shared the host), the reports 33-50 s.

### How far a CNV can reach (tested, not adopted; wes_cnv 0.5.0 `--extent`, release 0.52)

ROADMAP item 37. A CNV call spans the targets it covers. The true breakpoints lie between its outermost changed targets
and the nearest unchanged ones, and genes in that gap may or may not be included. `wes_cnv --extent` writes each call's
largest extent: out to the nearest used target outside the call on either side, plus the genes only that extent
reaches.

**Validation** (`tests/cnv_extent_eval.py`):
- **Simulated events.** Deletions and duplications with known breakpoints were added to real exomes: 5 runs of 20
  events per exome, each over 3-30 targets, half heterozygous losses and half single-copy gains. Each breakpoint was
  drawn uniformly inside the gap or the edge target. Each target's read count changed by the share of it the event
  covers.
- **Exomes.** Tuning: L1-L6. Held out: L7-L9, L11, L12 and the 9 GIAB IDT exomes.
- **Rule fixed beforehand.** Adopted if both breakpoints lie inside the largest extent for at least 95 % of the
  held-out events found; no setting is tuned.

| Exomes | Events found | Both breakpoints inside the largest extent | Median uncertainty per side | Genes only in the largest extent | Time | Memory |
|---|---|---|---|---|---|---|
| Tuning (6) | 552 of 600 | 341 (61.8 %) | 1.1-1.5 kb | none | 16 s per run | 1.0 GB |
| **Held out (14)** | 1,293 of 1,400 | **810 (62.6 %)**: deletions 71.1 %, duplications 53.7 % | 1.6 kb | none | 16 s per run | 1.0 GB |

- **Not adopted** (62.6 % against 95 %). The 100 `wes_cnv` runs took 95 s with 16 at a time.
- **Why it fails:** most misses lie just beyond the extent (held out: median 412 bp, 62 % within 1 kb). The breakpoint
  falls inside an edge target that the event covers only partly, and that target's change is too small to call, so it
  counts as unchanged.
- **Genes only in the extent:** none, in any event. Coding exons without a target are rare in the kit, so a gap between
  targets seldom holds one.
- **GIAB HG002 truth deletions:** of the 20 v5.0q deletions over 3 or more targets, `wes_cnv` calls 2 (the others are
  common deletions that the GIAB panel shares). 1 of the 2 lies inside its largest extent.
- **What stays:** `--extent` is a research option, off by default, so the default output is unchanged. The report does
  not use it.
- **For a later item:** extending the extent past the nearest unchanged target would be chosen after these results, so
  it needs exomes of another run to test it fairly.

### Mosaic insertions and deletions (tested, not adopted; wes_mosaic 0.4.0 `--indels`, report 0.47.0, release 0.53)

ROADMAP item 38. `wes_mosaic` piles up single-base changes only, so a low-fraction frameshift or in-frame deletion is
never seen. Two parts were tested, each with its own rule fixed beforehand.

**What an indel does** ([`effect.py`](tools/wes_clinical_report/effect.py), `tests/effect_eval.py --indels`): the
effect of every coding or splice-site indel of up to 20 bp of the GIAB HG001, HG002 and HG005 exomes (FreeBayes calls)
against the workflow's SnpEff 5.4c on the same MANE Select transcript. Tuning: odd chromosomes; held out: even. Rule:
the effect agrees on at least 98 % of the held-out indels; the protein change is shown only if it also agrees on at
least 95 % of the held-out frameshift and in-frame ones.

| Half | Indels | Effect agrees | Protein change agrees (frameshift, in-frame) | Time | Memory |
|---|---|---|---|---|---|
| Tuning (odd), first version | 1,687 | 1,076 (63.8 %) | 493 of 589 | 1.0 s | 0.10 GB |
| Tuning (odd), final | 1,537 | 1,526 (99.3 %) | 588 of 599 (98.2 %) | 1.0 s | 0.10 GB |
| **Held out (even)** | 1,392 | **1,386 (99.6 %)** | **434 of 436 (99.5 %)** | 0.8 s | 0.09 GB |

- **Passed.** Changes made on the tuning half, before the held-out half was scored:
  - An indel is first moved to its 3′-most position in transcript direction, as SnpEff does, so an indel in a run next
    to an exon is judged where the run ends.
  - An insertion's splice effect is taken from the genomic base after it, on either strand. Of five choices tried on
    the tuning half (the base after in transcript direction, before, both, the anchor, the genomic base after), this
    one matched SnpEff best (99.3 %).
  - The comparison of protein changes: in a repeat, SnpEff names the first unit and HGVS (and the report) the last.
    Two descriptions now count as agreeing when they give the same protein.
- **Left:** SnpEff writes `p.Met1fs` where HGVS writes `p.Met1?`. A frameshift whose first new codon is a stop is
  sometimes called stop gained by SnpEff, sometimes not.
- The effects are used for any mosaic indel that reaches the report. With the calling part not adopted, none does.

**Finding mosaic indels** (`tests/mosaic_indel_eval.py`): the read mixtures of the SNV evaluation rebuilt (GIAB
coding-exon reads of one parent plus 5-40 % of the other's; tuning HG003 + HG004, held out HG006 + HG007; panel of
normals from HG001, NA12891, NA12892).
- **Truth:** the minor parent's indels of up to 20 bp inside both benchmark regions (48 Mb of coding regions), with no
  variant of the major parent within 10 bp: 773 heterozygous in the tuning pair, 638 in the held-out pair. It is not
  restricted by gnomAD, since only about 65 per pair are rare. So recall and precision are counted with the gnomAD
  filter off, and the pure exome's calls with every production filter.
- **Tuning:** the tuning pair chose 3 alternate reads, an indel error rate of 2 %, p ≤ 1e-4, repeats of at most 4 bp,
  both strands and no panel of normals. That gave the most truth indels in the 20 % mixture with at most 5 indel calls
  in the pure exome.
- **Rule fixed beforehand:** adopted if on the held-out pair at least 25 % of the truth indels are found in the 20 %
  mixture with a precision of at least 90 %, and the pure exome gets at most 5 indel calls.

| Held-out pair (HG006 + HG007) | Heterozygous truth indels found | Precision | Pure exome (HG006) | Time per scan | Memory |
|---|---|---|---|---|---|
| ~2.5 % allele fraction (5 % mixture) | 2/638 (0.3 %) | 3.2 % | 2 indel calls (0.04 per Mb) | 251 s median (118-548 s) | 1.3 GB |
| ~5 % (10 % mixture) | 14/638 (2.2 %) | 13.8 % | | | |
| **~10 % (20 % mixture)** | **104/638 (16.3 %)** | **41.0 %** | | | |
| ~20 % (40 % mixture) | 333/638 (52.2 %) | 52.5 % | | | |

- **Not adopted:** 16.3 % found against 25 %, precision 41 % against 90 %. The tuning pair gave 14.6 % and 46.1 % at
  the same fraction, with 5 calls in its pure exome.
- **Why precision is low:** of the 189 held-out calls at 20 % with no GIAB variant of either parent within 10 bp, 147
  are also seen in the pure HG007 exome. There they sit at a median allele fraction of 0.13, often with several
  lengths at one site (−1, +1, −3 bases). These are slippage artefacts of that library at allele fractions like a
  mosaic variant's, mostly at indels common in gnomAD.
- **With the gnomAD filter on** (a figure added after the results): the held-out precision at 20 % is 11 of 13 calls,
  but few truth indels are left to find, because most of the truth is common.
- **Why recall is low:** at the exomes' depth of about 60 reads, a 10 % indel has about 6 supporting reads. Indel reads
  are also aligned less reliably than single-base changes.
- **What stays:** `--indels` (Galaxy: "Insertions and deletions too") is a research option, off by default, so the
  default output is unchanged. With it on, it uses the settings chosen on the tuning pair.
- **For a later item:** deeper sequencing, or a panel of normals of the laboratory's own exomes built with `--indels`
  (the lab panel holds SNV sites only), would be the next things to test.

**End to end** (Galaxy, run 261008: `wes_mosaic` 0.4.0 with its default, indels off, rerun on each exome, then the report 0.47.0, against release 0.52): the mosaic calls of all 12 exomes are byte-identical, no finding row and no line of the plain-language summary changed. The mosaic jobs took 60-1,274 s (several shared the host), the reports 34-50 s.

### PVS1 strength at canonical splice sites (tested, not adopted; report 0.48.0, release 0.54)

ROADMAP item 39. The report gives every variant at the ±1,2 positions of an intron PVS1 Very strong. The ClinGen SVI
decision tree (Abou Tayoun et al. 2018) asks what skipping the neighbouring exon does. Reading frame lost and NMD
predicted: Very strong. Frame kept, or NMD escaped: Strong if more than 10 % of the protein is lost, otherwise Moderate.
[`effect.py`](tools/wes_clinical_report/effect.py) (`exon_skip`) predicts the skip on the MANE Select transcript.

**Test set.** Every ClinVar SNV with ≥ 2 stars whose consequence is splice donor or acceptor on 1–22 and X: 13,152 P/LP
and 150 B/LB, as one pseudo-sample through the VCF workflow in Galaxy. 13,297 remained after its filters. Tuning: odd
chromosomes and X; held out: even. Nothing was tuned.

**Rule, fixed beforehand:** on the held-out half, the share of B/LB classified P/LP falls by at least a quarter, and
the share of P/LP classified P/LP falls by at most 2 percentage points.

| Half | PVS1 at ±1,2 | P/LP → P/LP (95 % CI) | B/LB → P/LP (95 % CI) | Time | Memory |
|---|---|---|---|---|---|
| Tuning | always Very strong | 7,855 of 8,007, 98.1 % (97.8–98.4) | 7 of 85, 8.2 % (4.0–16.0) | 22 s | 0.46 GB |
| Tuning | decision tree | 4,452 of 8,007, 55.6 % (54.5–56.7) | 3 of 85, 3.5 % (1.2–9.9) | 22 s | 0.46 GB |
| **Held out** | always Very strong | **5,074 of 5,145, 98.6 %** (98.3–98.9) | **3 of 60, 5.0 %** (1.7–13.7) | 21 s | 0.46 GB |
| **Held out** | decision tree | **2,912 of 5,145, 56.6 %** (55.2–57.9) | **1 of 60, 1.7 %** (0.3–8.9) | 21 s | 0.46 GB |

- **Not adopted.** The benign half of the rule was met (three variants became one, too few to be sure of), but the
  pathogenic half failed: recall fell by 42 points against the 2 allowed.
- **Why:** in this set PVS1 is usually the only strong evidence. With PM2_Supporting it gives 9 points (likely
  pathogenic); PVS1_Strong with PM2_Supporting gives 5 and PVS1_Moderate 3, both uncertain. About a third of the
  held-out variants are predicted to keep the frame. Such variants need patient, segregation or RNA evidence to reach
  likely pathogenic under the tree, which a single exome does not have.
- **Bias of the test:** ClinVar submitters apply PVS1 themselves, so the P/LP labels partly repeat the rule in use and
  favour "always Very strong". The set cannot show that Very strong is right for a frame-keeping skip.
- **Expert-panel genes** (canonical sites, held out): P/LP recall 99.1 % → 49.7 %; other genes 98.9 % → 58.1 %. In some
  (such as *PAH* and *MYBPC3*) no PVS1 was left at all after the panel's rules were applied to the lower strength.
- **Check of the prediction:** in 12,381 of 12,520 variants it agrees with the skipped exon's length being a multiple of
  three or not. The others can differ because the exon is partly coding or the skip creates a stop codon.
- **What stays, shown and not scored** (added after the results, so not part of the test): each canonical splice SNV
  carries a note such as "if the exon next to the site is skipped: reading frame kept or NMD not predicted, 4 % of the
  protein lost". A reviewer can then lower PVS1 by hand. Cryptic splice sites and critical protein regions are not
  modelled.

Scripts: `tests/acmg_clinvar_set.py --splice`, `tests/acmg_clinvar_eval.py --utr-models … --pvs1-splice tree|always`.

**End to end** (Galaxy, run 261008: the report 0.48.0 rerun on the 12 exomes, against release 0.53): 
the exon-skip note is new on 15 variants in 8 of the 12 exomes. Without that note every finding row is identical, and no
line of the plain-language summary changed. The reports took 34–52 s.

### Known pathogenic variants at the same splice site (PS1 for splicing; tested, not adopted; report 0.49.0, release 0.55)

ROADMAP item 40. A variant near a splice site but outside ±1,2 can get only PP3_Supporting from SpliceAI. ClinGen
(Walker et al., AJHG 2023) adds PS1 when ClinVar has a pathogenic variant with the same predicted event at that site.
The strengths were read from the table as reproduced by the PALB2 expert panel (PMC12520758):

| Known variant | Pathogenic | Likely pathogenic |
|---|---|---|
| at the same base | PS1 | PS1_Moderate |
| elsewhere in the same motif, ±1,2 included | PS1_Moderate | PS1_Supporting |

- **Motifs:** donor: last 3 exon and 6 intron bases; acceptor: 20 intron bases and the first exon base (MANE Select).
- **Same event:** the largest SpliceAI delta has the same type and position, and is not lower than the known variant's by
  more than a tolerance ([`splice_ps1.py`](tools/wes_clinical_report/splice_ps1.py)).
- **Known variants:** ClinVar P/LP SNVs with ≥ 1 star, never the variant itself. "Pathogenic/Likely pathogenic" counts
  as likely pathogenic; the ROADMAP rule did not say so, and it was decided before any result. 44,121 variants were
  scored with SpliceAI; 699 got no score and are left out.

**Test set.** ClinVar ≥ 2-star SNVs in the motifs outside ±1,2 on 1–22 and X: all 1,427 P/LP and 10,000 random B/LB
through the VCF workflow in Galaxy; 11,419 remained after its filters. Tuning: odd chromosomes and X; held out: even.
The tuning half chose the tolerance 0.2 from 0, 0.05, 0.1 and 0.2 (P/LP recall 3.8, 4.7, 5.3 and 5.8 %; no B/LB affected).

**Rule, fixed beforehand,** on the held-out half: P/LP classified P/LP rises by at least 5 percentage points, B/LB
classified P/LP rises by at most 0.5 points, and each strength given to ≥ 20 P/LP variants has a likelihood ratio at or
above its ACMG level.

| Half | PS1 for splicing | P/LP → P/LP (95 % CI) | B/LB → P/LP (95 % CI) | Time | Memory |
|---|---|---|---|---|---|
| Tuning | off | 2 of 993, 0.2 % (0.1–0.7) | 0 of 5,820 (0–0.1) | 7 s | 0.42 GB |
| Tuning | on | 58 of 993, 5.8 % (4.5–7.5) | 0 of 5,820 (0–0.1) | 8 s | 0.42 GB |
| **Held out** | off | **0 of 434** (0–0.9) | **0 of 4,172** (0–0.1) | 6 s | 0.42 GB |
| **Held out** | on | **19 of 434, 4.4 %** (2.8–6.7) | **0 of 4,172** (0–0.1) | 7 s | 0.42 GB |

| Held out | P/LP with the code | B/LB with the code | Likelihood ratio (95 % CI) | ACMG level |
|---|---|---|---|---|
| PS1 | 19 | 0 | 374 (23–6,186) | 18.7 |
| PS1_Moderate | 73 | 0 | 1,410 (88–22,720) | 4.3 |
| PS1_Supporting | 58 | 0 | 1,122 (69–18,127) | 2.1 |

(0.5 added to each count, because no B/LB variant got a code.)

- **Not adopted:** recall rose by 4.4 points against the 5 required. The other two conditions were met. The interval
  includes 5, so the miss is narrow, but the bar was set beforehand and is kept.
- **Why recall rises so little:** 150 of 434 held-out P/LP variants got a code, but only PS1 at full strength (4 points)
  reaches likely pathogenic with PP3_Supporting and PM2_Supporting. PS1_Moderate gives 4 points in total and
  PS1_Supporting 3; likely pathogenic needs 6.
- **Bias of the test:** ClinVar submitters can use the same argument, so the labels partly repeat it. The likelihood
  ratios are therefore upper estimates.
- **What stays, shown and not scored** (decided after the results, so not part of the test): the variant's flags name the
  known variant, its ClinVar number and stars, and the strength ClinGen allows. A reviewer can add it by hand.

| Step | Time | Memory |
|---|---|---|
| SpliceAI scores of all 44,121 known variants (once; CPU, up to 64 processes) | 1 h 38 min | not measured |
| Update with 988 new variants (`install.sh data`) | 5 min 53 s | not measured |

Scripts: `data/build_clinvar_splice.py`, `tests/acmg_clinvar_set.py --motif`, `tests/acmg_clinvar_eval.py --clinvar-splice
… --tolerance …`.

**End to end** (Galaxy, run 261008: the report 0.49.0 rerun on the 12 exomes, against release 0.54): the note is new on
one variant in one of the 12 exomes. Without it every finding row is identical, and no line of the plain-language summary
changed. The reports took 34–49 s.

### In-frame insertions and deletions: PM4 only where the protein does not tolerate change (report 0.50.0, release 0.56)

ROADMAP item 41. The report gave PM4 (Moderate) to every in-frame change outside a repeat, but most benign ones got it too.
AlphaMissense (CC BY 4.0, not trained on ClinVar classes) says how well each residue tolerates change.

- **Residue table** ([`data/build_am_residues.py`](data/build_am_residues.py)): the mean score of all missense SNVs in each
  codon of the MANE Select transcripts; 19,227 transcripts, 11.1 million residues (3.9 % without a score), 8.5 MB.
- **Score of a change** ([`inframe.py`](tools/wes_clinical_report/inframe.py)): the mean over the residues it removes or
  replaces and two on each side; for an insertion or duplication, the two residues beside the insertion point and two
  more on each side.
- **PM4** (Moderate) from a score of 0.4; no PM4 below it. Unchanged: BP3 inside repeats, stop loss, and PM4 where there
  is no score (another transcript, or a residue AlphaMissense does not cover).

**First proposal, not adopted.** ClinVar ≥ 2-star in-frame changes (≤ 50 bp) through the VCF workflow; tuning: odd chromosomes
and X, held out: even. It had a second level, PM4_Supporting. The tuning half (AUC 0.942 with two more residues on each
side, 0.899 without) chose the cuts 0.3 and 0.4. The rule, fixed beforehand, required held-out likelihood ratios of 4.3 for PM4
and 2.1 for PM4_Supporting.

| Held out: 332 P/LP, 617 B/LB | P/LP with the code | B/LB with the code | Likelihood ratio (95 % CI) | Required | Time | Memory |
|---|---|---|---|---|---|---|
| PM4, before | 298 | 501 | 1.11 (1.05–1.17) | 4.3 | 6 s | 0.27 GB |
| PM4, score ≥ 0.4 | 211 | 64 | 6.13 (4.79–7.83) | 4.3 | 6 s | 0.27 GB |
| PM4_Supporting, 0.3–0.4 | 35 | 57 | **1.14** (0.77–1.70) | 2.1 | | |

**Second proposal, adopted.** One cut, 0.4, without the Supporting level. It was made after seeing the table above, so it was
tested on variants not used before: every ClinVar 1-star in-frame change of the even chromosomes. The rule was committed first:
likelihood ratio at least 4.3, B/LB with PM4 at least halved, at least 60 % of the P/LP keep it, P/LP classified P/LP
falls by at most 2 points, no more B/LB classified P/LP.

| 1-star set: 759 P/LP, 711 B/LB | Before | **PM4 from 0.4** | Required |
|---|---|---|---|
| Likelihood ratio of PM4 (95 % CI) | 1.14 (1.08–1.21) | **4.55** (3.76–5.51) | ≥ 4.3 |
| B/LB with PM4 | 525 | **99** (−81 %) | ≤ 262 |
| P/LP with PM4 | 641 | **481** (75 % kept) | ≥ 60 % kept |
| P/LP classified P/LP | 60 | 60 | at most 2 points lower |
| B/LB classified P/LP | 0 | 0 | no more |
| B/LB classified LB/B | 151 (21.2 %) | 210 (29.5 %) | |
| P/LP classified LB/B | 1 | 1 | |
| Time, memory | 6 s, 0.27 GB | 6 s, 0.27 GB | |

- **Narrow margin:** the interval of the likelihood ratio (3.76–5.51) includes 4.3. The ≥ 2-star held-out half gave 6.13.
- **Bias:** ClinVar submitters use PM4 themselves, and 1-star classes are less certain than 2-star ones.
- **What it changes:** PM4 alone never makes a variant likely pathogenic, so recall is unchanged; benign in-frame changes are
  now more often called likely benign instead of uncertain.
- **Lost evidence:** a quarter of the P/LP in-frame changes lie where the score is below 0.4 and no longer get PM4.
- **Stop loss** keeps PM4, but its likelihood ratio was 1.00 (54 P/LP, 11 B/LB, 1-star) and 0.86 (29 and 5, ≥ 2-star
  held out): too few benign ones to set a rule.
- **Shown:** the flags of an in-frame change give the score and whether PM4 was withheld.

Building the table takes 8 s and 1.5 GB. Scripts: `tests/acmg_clinvar_set.py --inframe [--one-star]`,
`tests/acmg_clinvar_eval.py --am-residues … --pm4-cuts …`, `tests/inframe_eval.py`.

**End to end** (Galaxy, run 261008: the report 0.50.0 rerun on the 12 exomes, against release 0.55): every finding row and
every line of the plain-language summary except the version is identical, because none of the 12 lists an in-frame change
outside a splice site. The reports took 35–49 s. The note is not shown for a loss-of-function variant that also deletes
residues: the first rerun put it on a splice-site deletion, where it was misleading.

### PP2 only where missense variants cause disease (report 0.51.0, release 0.57)

ROADMAP item 42. The report gave PP2 (Supporting) to every missense variant in a gene with a gnomAD missense Z above 3.09.
The ACMG definition also asks that missense variants are a common cause of the gene's disease. The ClinVar residue table the
report already reads says so: PP2 is now given where the gene has at least 3 P/LP missense variants (≥ 1 star) and they are at
least 40 % of its P/LP and B/LB ones. The variant itself is never counted. No new input; without the table, the Z rule remains.

**Test on later knowledge.** Gene counts, PS1, PM5 and PM1 came from ClinVar of January 2025. The variants are missense SNVs that
were neither P/LP nor B/LB then and are, with ≥ 1 star, in the 2026-11 release: all 14,927 P/LP and 15,000 random B/LB,
through the VCF workflow. Likelihood ratios are among missense variants. The rule was committed before any result.

**Tuning** (odd chromosomes and X; 8,999 P/LP, 8,503 B/LB). Every bin of the share from 0.4 up had a likelihood ratio of at least 2.1
(0.4–0.5: 2.7; 0.9–1: 51), the bins below 1.1 or less.

| Candidate | P/LP with PP2 | B/LB with PP2 | Likelihood ratio (95 % CI) |
|---|---|---|---|
| Z > 3.09 (before) | 27.3 % | 13.4 % | 2.03 (1.91–2.17) |
| A: Z > 3.09 and ≥ 3 P/LP | 26.4 % | 8.9 % | 2.96 (2.74–3.19) |
| **B: P/LP share ≥ 0.4 and ≥ 3 P/LP** (chosen) | 66.2 % | 8.2 % | 8.06 (7.49–8.67) |
| C: A or B | 69.6 % | 14.3 % | 4.85 (4.60–5.12) |

**Held out** (even chromosomes, looked at once): adopted, every condition holds.

| 5,377 P/LP, 6,229 B/LB | Before | **B** | Required |
|---|---|---|---|
| Likelihood ratio of PP2 (95 % CI) | 1.58 (1.47–1.68) | **9.74** (8.82–10.77) | lower limit ≥ 2.1 |
| The same, ≥ 2 stars (1,051 P/LP, 300 B/LB) | 0.57 (0.46–0.70) | **5.01** (3.67–6.83) | ≥ 2.1 |
| The same, variants without PS1, PM5 or PM1 | 1.54 (1.43–1.66) | **9.61** (8.67–10.65) | ≥ 2.1 |
| P/LP classified P/LP | 1,288 (24.0 %) | **1,840 (34.2 %)** | at most 1 point lower |
| B/LB classified P/LP | 3 (0.05 %) | 2 (0.03 %) | at most 0.5 points higher |
| B/LB classified LB/B | 4,238 (68.0 %) | 4,565 (73.3 %) | |
| P/LP classified LB/B | 50 (0.93 %) | 55 (1.02 %) | |
| Time, memory | 9 s, 0.82 GB | 10 s, 0.82 GB | |

- **Bias:** ClinVar submitters use PP2 themselves, and genes keep the kind of submissions they had, so the ratios are optimistic.
  They would support Moderate; PP2 stays at Supporting, its ACMG strength.
- **Not a few genes:** the P/LP variants with PP2 lie in 401 genes; without the 10 most frequent the ratio is 8.8 (checked afterwards).
- **Classified variants only:** variants still uncertain in ClinVar are not in the test.
- **Little-studied genes:** with fewer than 3 known P/LP missense variants a gene gives no PP2, even with a high Z.
- **Expert panels** still decide: PP2 is removed where the gene's panel does not use it.
- **Shown:** a candidate with PP2 carries the gene's counts ("PP2: 41 of 45 classified ClinVar missense variants of … are pathogenic").
- The 1.4 in the table of section 7's ACMG validation was measured over all kinds of variants; among missense variants the old rule gave 1.6–2.0.

Scripts: `tests/acmg_clinvar_set.py --missense-since OLD NEW`, `tests/acmg_clinvar_eval.py --pp2 … --clinvar-protein …`,
`tests/pp2_eval.py`.

**End to end** (Galaxy, run 261008: the report 0.51.0 rerun on the 12 exomes, against release 0.56; the reports took 35–49 s): the
same finding rows, 99 of 4,221 changed. 66 are places or scores in the gene ranking, 33 are evidence codes of missense
variants. Four variants changed class: two uncertain → likely pathogenic, two likely pathogenic → uncertain. The
plain-language summaries of 4 people changed accordingly.

**Gene ranking.** The ranking uses the evidence points, so the published-patient benchmark (section "Ranked candidate genes") was
repeated with the old and the new PP2, everything else equal. The limit was set before the runs: at most 1 point lower.

| Held out: 1,434 published patients | Old PP2 | **New PP2** | Time per report, memory |
|---|---|---|---|
| Disease gene first | 92.2 % | **92.6 %** | 28 s, 2.1 GB (both) |
| Among the first 5 | 96.1 % | **96.0 %** | |
| Among the first 10 | 96.4 % | **96.4 %** | |

These use the report's own weights (w 4, eps 0.05), so the accuracy quoted in the plain-language summary (92 % and 96 %) still
holds. With weights chosen again on the tuning half: 92.5 → 92.8 % first, 96.0 → 96.2 % among five; the weights were not changed.

### BP7 on top of BP4 for silent and intronic variants (tested, not adopted)

A silent variant with no predicted splice effect gets one benign point (BP7), an intronic one also one (BP4). PM2 gives one point
the other way, so a rare one stays uncertain. ClinGen's splicing group (Walker et al. 2023, as applied by the PALB2 expert panel,
PMC12520758) lets both codes be used: SpliceAI ≤ 0.1, and the variant silent and away from the exon's edges, or intronic at or beyond
+7/−21. Where a gene's panel also asks for a position that is not conserved, which the report cannot check, the test left BP7 out.

Test set (`tests/acmg_clinvar_set.py --silent`): ClinVar SNVs with ≥ 1 star, all P/LP and 4,000 random B/LB of each kind, through the
VCF workflow. Nothing was tuned; the odd chromosomes and X served to find programming errors, the even ones were looked at once, after the rule
(ROADMAP item 43) was committed.

| Held out (even chromosomes) | Silent, before | Silent, both codes | Intronic, before | Intronic, both codes | Rule |
|---|---|---|---|---|---|
| Variants (P/LP, B/LB) | 212, 1,745 | same | 1,027, 1,331 | same | |
| Likelihood ratio of BP4 + BP7 (95 % interval) | – | 0.154 (0.108–0.220) | – | 0.095 (0.069–0.130) | upper limit ≤ 0.23 |
| B/LB classified LB/B | 11.9 % | 87.3 % | 16.2 % | 51.2 % | at least +10 points |
| **P/LP classified LB/B** | 0.5 % | **13.2 %** | 0.4 % | **3.7 %** | at most +3 points |
| P/LP classified P/LP | 0 % | 0 % | 0 % | 0 % | at most −1 point |
| Time, memory (both kinds) | 7 s, 0.44 GB | 7 s, 0.44 GB | | | |

- **Not adopted:** both kinds break the limit on pathogenic variants called benign, the intronic ones narrowly (3.3 points). The limit was not
  moved afterwards. The report keeps one code per variant.
- **What was given up:** most benign silent variants stay uncertain. Such variants reach the report only when something else points to
  them (a ClinVar entry, a predicted splice effect), so few are seen.
- **What the misses are:** 53 of the 63 pathogenic variants with both codes that moved have a SpliceAI score of 0.02 or less: SpliceAI sees nothing there. Which of them are real splice
  variants it misses, and which are wrong ClinVar entries, was not checked.
- **Bias:** ClinVar submitters use BP4 and BP7 themselves, which favours the benign side of the test.
- **Gene ranking** with both codes (1,434 held-out patients): first 92.8 %, among five 96.2 % with weights chosen again on the tuning half (release 0.57 with such weights: the same; corrected in 0.59); 30 s and 2.1 GB per report.

### PM1 at Moderate in missense hotspots (report 0.52.0, release 0.58)

ROADMAP item 44. The report gives PM1 to a missense variant with at least 3 pathogenic and no benign ClinVar missense variants at other
residues within 5. Until release 0.57 it counted as Supporting (1 point). ACMG's default is Moderate (2 points). Now it is Moderate, except
in genes whose ClinGen panel allows only Supporting (AKT3, MTOR, PIK3CA, PIK3R2, TNNT2). A gene whose panel does not use PM1 stays without it, and PM1 with PP3
still counts at most 4 points. The definition of a hotspot did not change and nothing was tuned.

**Prospective test** (`tests/acmg_clinvar_set.py --missense-since`, `tests/pm1_eval.py`). Hotspots, PS1 and PM5 came from the report's ClinVar table (release
of 2026-11-22). The variants are the 602 missense SNVs that ClinVar classified with ≥ 1 star between then and 2026-12-21; 586
were classified as missense after the workflow. The rule was committed first and the set looked at once.

| 309 P/LP, 277 B/LB | Supporting (0.57) | Moderate (0.58) | Rule |
|---|---|---|---|
| P/LP with PM1 | 63 (20.4 %) | same | at least 50 |
| Likelihood ratio of PM1 (95 % interval) | 56.5 (7.9–404.5) | same | lower limit ≥ 4.3 |
| The same, variants without PS1 or PM5 | 39.9 (5.5–289.3) | same | lower limit ≥ 4.3 |
| **P/LP classified P/LP** | 91 (29.4 %) | **107 (34.6 %)** | at least +2 points |
| B/LB classified P/LP | 0 | 0 | at most +0.5 points |
| P/LP classified LB/B | 3 | 3 | – |
| Time, memory | 7 s, 0.22 GB | 7 s, 0.22 GB | |

**Gene ranking** (1,434 held-out published patients, `tests/ranking_eval.py`; at most 1 point lower allowed):

| | 0.57 | 0.58 |
|---|---|---|
| Disease gene first | 92.6 % | 92.5 % |
| Among the first 5 / 10 | 96.0 / 96.4 % | 96.0 / 96.4 % |
| Time, memory per report (40 side by side; 32 for 0.57) | 28 s, 2.1 GB | 26 s, 2.1 GB |

- **Corrected in release 0.59:** the ranking table first gave 92.7 and 96.2 % for 0.58. Those used weights chosen again on the tuning half, while the 0.57
  column used the report's own. The 0.58 report was run again; both columns now use the report's own weights. The decision does not change.
- **Small set:** only one B/LB variant had PM1, so the intervals are wide. The 63 P/LP variants lie in 51 genes, at most 3 in one.
- **Bias:** ClinVar submitters use PM1 themselves, which favours the test.
- **Overlap:** 14 of the 17 variants whose class changed have PM1, PP2 and PP3_Moderate together. PM1 and PP2 both come from ClinVar missense
  variants, of the neighbourhood and of the whole gene, so they are not fully independent.

**End to end** (Galaxy, run 261008: the report 0.52.0 rerun on the 12 exomes, against release 0.57; the reports took 35–58 s): the same 4,221
finding rows, 11 changed: 7 evidence codes and 4 places or scores in the gene ranking. No variant changed class, and all 12
plain-language summaries are the same.

### PM5 at Strong with two pathogenic changes at the residue (report 0.53.0, release 0.59)

ROADMAP item 45. PM5 says that another missense change at the same residue is P/LP in ClinVar (≥ 1 star). Until release 0.58 it counted 2 points
(Moderate) however many such changes were known. With at least two different ones it is now PM5_Strong, 4 points, as most ClinGen panels
that allow PM5_Strong for missense variants define it (hearing loss, RASopathy, HHT, LDLR, TP53 and others). Not counted twice: PM5_Strong takes the place of PM1,
and beside PS1, PM5 stays Moderate. A panel that does not allow Strong, or only for truncating variants (SCID, BRCA1/2), keeps its own level.

**Test on later knowledge** (the variants of item 42: missense SNVs classified after January 2025, judged with the ClinVar residues of January 2025;
the number of pathogenic changes per residue had not been looked at). The rule was committed before any result.

**Tuning** (odd chromosomes and X; 8,999 P/LP, 8,503 B/LB) compared two candidates:

| Candidate | P/LP with PM5_Strong | B/LB with PM5_Strong | P/LP classified P/LP |
|---|---|---|---|
| Before | – | – | 45.0 % |
| **A: at least two P/LP changes** (chosen) | 724 | 0 | 45.8 % |
| B: and no B/LB change at the residue | 721 | 0 | 45.8 % |

**Held out** (even chromosomes, looked at once): adopted, every condition holds.

| 5,377 P/LP, 6,229 B/LB | Before | **A** | Required |
|---|---|---|---|
| P/LP with PM5_Strong | – | 378 (7.0 %) | at least 50 |
| B/LB with PM5_Strong | – | 1 (0.02 %) | |
| Likelihood ratio of PM5_Strong (95 % interval) | – | **438** (62–3,116) | lower limit ≥ 18.7 |
| The same, ≥ 2 stars (1,051 P/LP, 300 B/LB) | – | ≥ 51 (3–816; no B/LB) | ≥ 18.7 |
| The same, variants without PS1 or a PM1 hotspot | – | 287 (40–2,046) | ≥ 18.7 |
| **P/LP classified P/LP** | 2,015 (37.5 %) | **2,076 (38.6 %)** | at least +1 point |
| B/LB classified P/LP | 2 (0.03 %) | 2 (0.03 %) | at most +0.5 points |
| P/LP classified LB/B | 55 | 55 | |
| Time, memory | 10 s, 0.82 GB | 10 s, 0.82 GB | |

- **Narrow margin:** the gain, 1.1 points, is just above the 1 point required; on the tuning half it was 0.8. Many variants with PM5_Strong lose PM1 for it
  and keep the same points.
- **Few benign variants** have PM5 at all, so the intervals are wide.
- **Bias:** ClinVar submitters use PM5 themselves, which favours the test.
- **Genes:** the 378 P/LP variants lie in 134 genes; SCN1A has 50, COL2A1 23, ACVRL1 17.
- **One pathogenic change** (PM5 left at Moderate) also had a likelihood ratio above Strong (1,042 P/LP and no B/LB held out). It stays at Moderate, ACMG's strength.

**Gene ranking** (1,434 held-out published patients, `tests/ranking_eval.py`; at most 1 point lower allowed):

| | 0.58 | 0.59 |
|---|---|---|
| Disease gene first, the report's own weights | 92.5 % | **92.6 %** |
| Among the first 5 / 10, the report's own weights | 96.0 / 96.4 % | 96.0 / 96.4 % |
| Disease gene first, weights chosen again on the tuning half | 92.7 % | 92.8 % |
| Time, memory per report (40 side by side) | 25 s, 2.1 GB | 25 s, 2.1 GB |

**End to end** (Galaxy, run 261008: the report 0.53.0 rerun on the 12 exomes, against release 0.58; the reports took 39–62 s, with the ranking benchmark
running beside them): the same 4,221 finding rows, 7 changed. Three missense variants, in three people, went from uncertain to likely
pathogenic; two rows changed only their codes (PM5_Strong in place of PM5 and PM1, the same points) and two are scores in the gene ranking. One plain-language summary
changed: a variant to review is now a draft likely pathogenic finding.

Scripts: `tests/acmg_clinvar_set.py --missense-since OLD NEW`, `tests/acmg_clinvar_eval.py --pm5 … --clinvar-protein …`, `tests/pm5_eval.py`.

### BP1 where missense variants rarely cause disease (tested, not adopted; shown since report 0.54.0, release 0.60)

ROADMAP item 46, the counterpart of PP2. ACMG BP1 (Supporting, 1 benign point) is for a missense variant in a gene whose disease comes mainly from
loss of function. Tested definition: loss of function is a mechanism of the gene, at least 10 of its missense variants are classified in ClinVar
(≥ 1 star, the variant itself not counted), and at most a tuned share of them is P/LP. Not with PS1, PM5 or PM1, nor with SpliceAI ≥ 0.2. A gene
whose ClinGen panel lists BP1 follows the panel (PALB2: every missense variant; the others: no BP1).

**Test on later knowledge:** the variants of items 42 and 45 (classified after January 2025, judged with the ClinVar of January 2025). The rule was committed first.

**Tuning** (odd chromosomes and X; 8,999 P/LP, 8,503 B/LB): the cut is the highest edge up to which every bin has a likelihood ratio of at most 0.4.

| P/LP share in the gene | P/LP | B/LB | Likelihood ratio (95 % interval) |
|---|---|---|---|
| 0 | 32 | 725 | 0.04 (0.03–0.06) |
| up to 0.02 | 10 | 135 | 0.07 (0.04–0.13) |
| 0.02–0.05 | 29 | 302 | 0.09 (0.06–0.13) |
| **0.05–0.1** (cut) | 93 | 318 | 0.28 (0.22–0.35) |
| 0.1–0.2 | 214 | 380 | 0.53 (0.45–0.63) |
| 0.2–0.3 | 152 | 156 | 0.92 (0.74–1.15) |

**Held out** (even chromosomes, looked at once): **not adopted**, one of seven conditions fails.

| 5,377 P/LP, 6,229 B/LB | Without BP1 | With BP1 | Rule |
|---|---|---|---|
| B/LB with BP1 | – | 1,518 (24.4 %) | at least 200 |
| P/LP with BP1 | – | 151 (2.8 %) | |
| Likelihood ratio of BP1 (95 % interval) | – | 0.115 (0.098–0.136) | upper limit ≤ 0.48 |
| The same, ≥ 2 stars / variants without BP4 | – | 0.019 / 0.094 | ≤ 0.48 |
| **B/LB classified LB/B** | 4,565 (73.3 %) | 4,735 (**76.0 %**) | **at least +3 points (got 2.7)** |
| P/LP classified LB/B | 55 (1.02 %) | 62 (1.15 %) | at most +0.5 points |
| P/LP classified P/LP | 2,076 (38.6 %) | 2,076 (38.6 %) | at most −0.5 points |
| Time, memory | 10 s, 0.82 GB | 10 s, 0.82 GB | |

- **Reliable, but it changes little:** most benign variants with BP1 already have BP4 and are called LB/B without it.
- **Shown, not scored** (decided after seeing the result): a missense candidate in such a gene carries the counts, for example "only 2 of 45 classified ClinVar
  missense variants of … are pathogenic: ACMG BP1, benign supporting, could be considered (not scored)". A reviewer can use it.
- **Caution:** KMT2D (15), COL11A2 (8) and ALMS1 (8) have most of the P/LP variants with BP1: such a gene can still have a disease-causing missense domain.
- **Bias:** ClinVar submitters use BP1 themselves, and genes keep the kind of submissions they had.
- **Gene ranking** was not run again: no evidence point changes.

**End to end** (Galaxy, run 261008: the report 0.54.0 rerun on the 12 exomes, against release 0.59; the reports took 36–59 s): the same 4,221
finding rows. The note is new on 11 candidate variants in 8 people; no code, class, ranking or plain-language summary changed.

Scripts: `tests/acmg_clinvar_eval.py --bp1 … --clinvar-protein …`, `tests/bp1_eval.py`.

### Exons that only the MANE Plus Clinical transcript has (report 0.55.0, release 0.61)

ROADMAP item 47. For 73 genes, among them CACNA1C, CDKN2A, LMNA, MECP2, SCN5A and TP63, MANE names a second transcript that is needed
clinically (Plus Clinical). Until release 0.60 the report used it only when MANE Select was not hit at all. A variant in an exon of Plus Clinical alone
(24,216 bases in 71 genes, CDS ± 2) was therefore read as intronic: no PVS1, no missense evidence. Now a variant that is not of HIGH or MODERATE impact on
Select, and of higher impact on Plus Clinical, is named and classified on Plus Clinical, with a flag that gives its effect on Select. Every other variant keeps Select.

**Test set** (`tests/acmg_clinvar_set.py --plus-clinical`): every ClinVar P/LP and B/LB variant with ≥ 1 star in those bases, through the VCF workflow (1,982, of which 1,976 passed
its filters). Nothing was tuned; the rule was committed first. The odd chromosomes and X (129 P/LP, 417 B/LB) served to find programming errors; there, P/LP
classified P/LP went from 26.4 to 75.2 %, B/LB classified P/LP from 4 to 5.

**Held out** (even chromosomes, looked at once): adopted, every condition holds.

| 267 P/LP, 1,163 B/LB | MANE Select (0.60) | **With Plus Clinical (0.61)** | Rule |
|---|---|---|---|
| **P/LP classified P/LP** | 30 (11.2 %) | **139 (52.1 %)** | at least +10 points |
| B/LB classified P/LP | 1 (0.1 %) | 1 (0.1 %) | at most +1 point |
| P/LP classified LB/B | 2 (0.7 %) | 2 (0.7 %) | at most +1 point |
| B/LB classified LB/B | 186 (16.0 %) | 181 (15.6 %) | at most −5 points |
| Effect among those ClinVar lists, moved variants | – | 1,265 of 1,276 (99.1 %) | at least 95 % |
| Time, memory | 6 s, 0.26 GB | 6 s, 0.26 GB | |

**Gene ranking** (section on `tests/ranking_eval.py`; 1,434 held-out published patients, the report's own weights; at most 1 point lower allowed):

| | 0.60 | **0.61** |
|---|---|---|
| Disease gene first | 92.6 % | 92.6 % |
| In the first five | 96.0 % | 96.0 % |
| Time, memory per report | 25 s, 2.1 GB | 26 s, 2.1 GB |

- **Few genes:** the 109 newly recognised held-out P/LP variants lie in 16 genes; WNK1 (34), DST (22), VPS13B (11) and LAMA3 (10) have most of them. In PCDH15
  only 2 of its P/LP variants moved to P/LP.
- **The effects that differ** from ClinVar's are mostly frameshifts that ClinVar lists as nonsense: both truncate the protein.
- **Not covered:** transcripts outside MANE; mosaic calls, blood groups and the other tools with their own MANE Select models; variants of HIGH or MODERATE impact on both
  transcripts, which stay on Select.
- **Seen only if sequenced:** the exome kit must cover the exon.

**Laboratory exomes (run 261008, 12 people):** the rule applies to 21 distinct variants (1 to 12 per person, 100 in all), but no report row, class or plain-language summary
changed. 13 of the 21 are common; of the 8 rare ones, 7 are missense changes with low REVEL scores (at most 0.17) and one is silent. The report lists a rare missense variant only
with a strong predictor score, a ClinVar lead or a phenotype match, and this release does not change that selection. So the benefit shows only on ClinVar so far.
AlphaMissense has no score for 6 of these 7 missense variants; there the report relies on REVEL or CADD.

Scripts: `tests/acmg_clinvar_set.py --plus-clinical`, `tests/acmg_clinvar_eval.py --plus-clinical off|on`, `tests/plus_clinical_eval.py`.

### ClinVar conflicts where most laboratories say pathogenic (report 0.56.0, release 0.62)

ROADMAP item 48. ClinVar calls a variant *conflicting* when its laboratories disagree (184,250 variants in the release used here). Until release 0.61 the report treated
all of them like uncertain variants, although ClinVar gives the number of submissions per class (CLNSIGCONF): a variant that nine laboratories call pathogenic and one uncertain
was listed only if it passed the candidate filters. Now a conflicting variant with more pathogenic or likely pathogenic than uncertain submissions, and none benign or likely
benign, gets its own table for review. Low-penetrance and risk terms count as uncertain.

**Truth:** what the conflict became later, in ClinVar's own releases (`tests/conflict_eval.py`). The rule and three candidates were committed first. Tuning (conflicting on
2023-01-07, state on 2025-01-06, odd chromosomes and X):

| Candidate (P = pathogenic + likely pathogenic, no benign) | Flagged | Resolved | Became P/LP (95 % interval) | Became LB/B | Share of the 1,705 that became P/LP |
|---|---|---|---|---|---|
| **A: P > uncertain (chosen)** | 1,969 | 919 | 898, 97.7 % (96.5–98.5) | 0 | 52.7 % |
| B: P ≥ 2 and ≥ 2/3 | 1,845 | 892 | 874, 98.0 % (96.8–98.7) | 0 | 51.3 % |
| C: P ≥ 3 and ≥ 3/4 | 815 | 490 | 484, 98.8 % (97.4–99.4) | 0 | 28.4 % |

**Held out** (conflicting on 2025-01-06, state on 2026-11-22, even chromosomes, looked at once): adopted, every condition holds.

| Candidate A, 54,843 conflicts | Result | Rule |
|---|---|---|
| Flagged; resolved since | 1,697; 479 | at least 50 resolved |
| **Resolved to P/LP** (95 % interval) | **473, 98.7 % (97.3–99.4)** | lower limit at least 90 % |
| Resolved to LB/B | 1 (0.2 %) | at most 1 % |
| Share of the 1,069 conflicts that became P/LP | 44.2 % | at least 25 % |
| Time, memory (reading two ClinVar releases) | 34 s, 1.2 GB | |

- **Most conflicts stay open:** 1,217 of the 1,697 flagged variants were still conflicting in November 2026. The 98.7 % says how the resolved ones ended, not how the open ones will.
- **Not independent:** a laboratory that submits later can see the earlier submissions, which favours the test.
- **Frequency:** the report also asks for a gnomAD frequency below its cut-off; the test did not.
- **Not found:** more than half of the conflicts that became P/LP did not lean that way before.

**Laboratory exomes (run 261008, 12 people):** 8 rows in 4 people (at most 3 each, median 0). They were in the data before, but not in the report. No other row, class or
ranking changed. The automated class of these 8 ranges from likely pathogenic to likely benign, so each needs its submissions read. Report time 35 to 50 s per person, as before.

`wes_primers` 0.1.1 designs confirmation primers for these variants too.

### Truncations near the end of a gene (report 0.57.0, release 0.65)

ROADMAP items 51 and 52. A stop in the last exon, or less than 50 bases before the last exon junction, escapes
nonsense-mediated decay and leaves a shortened protein. By its size alone the report gave PVS1_Strong (more than 10 % of
the protein lost) or PVS1_Moderate (less); with PM2_Supporting that is 5 or 3 points, and likely pathogenic needs 6. Such
a variant therefore stayed uncertain, pathogenic ones too. The ClinGen decision tree (Abou Tayoun et al. 2018) also asks
whether the lost end is critical. The report now looks this up among ClinVar's truncating variants (≥ 1 star, never the
variant itself) in the same end of the MANE Select transcript:

| ClinVar knows | Loses > 10 % | Loses ≤ 10 % |
|---|---|---|
| One P/LP truncation further along, no B/LB one before | PVS1_Strong + PM5_Supporting | PVS1_Strong |
| Two or more of them | PVS1_Strong + PM5_Supporting | PVS1_Strong + PM5_Supporting |
| A B/LB truncation that removes more | no PVS1 | no PVS1 |
| Nothing | PVS1_Strong | PVS1_Moderate |

In genes with a ClinGen expert panel PVS1 goes up to the panel's level at most, and this rule gives no PM5. The report
names the best-reviewed known variant.

**Two tests.** Both used ClinVar of January 2025 as evidence, with rules committed beforehand. The first took variants
that ClinVar classified after that date, plus the older benign ones, because these are few. Three versions were compared
on odd chromosomes and X; the one above was chosen and checked once on the even ones. It missed one condition: the lower
limit of its likelihood ratio was 4.11, and 4.3 was required. ClinVar has few benign truncations (83 counted), so the same
rule, unchanged, was tested once more on benign variants from gnomAD v4.1: truncations in genes where loss of function
causes disease that are too frequent for it (≥ 2 homozygotes in genes with a recessive disease, otherwise an allele
frequency of at least 1 in 10,000), against 4,000 older P/LP variants. There every condition held, and the rule was adopted.

| | Tuning (odd, X) | Held out (even) | gnomAD benign |
|---|---|---|---|
| P/LP classified P/LP | 3.3 → 57.0 % (n = 3,420) | 3.1 → **65.8 %** (2,435) | 3.9 → 63.8 % (3,905) |
| B/LB classified P/LP | 0.4 → 1.3 % (445) | 0 → 1.2 % (257) | 0.5 → 3.2 % (187) |
| Likelihood ratio, P/LP further along (95 % CI) | 9.3 (5.3–16.3) | 7.6 (**4.11**–14.1) | 7.0 (**4.70**–10.5) |
| – more than 10 % lost | 2.5 | 4.6 | 3.6 |
| – 10 % or less lost | 65 | 11.8 | 35 |
| Likelihood ratio, B/LB before (95 % CI) | 0.06 (0.04–0.08) | 0.07 (0.05–0.11) | 0.32 (0.16–0.64) |
| Time, memory | 8 s, 0.35 GB | 7 s, 0.35 GB | 8 s, 0.35 GB |

**Gene ranking** (`tests/ranking_eval.py`, 1,434 held-out patients): the disease gene is first in 92.6 % and among the
first five in 96.0 %, as before; median 26 s and at most 2.1 GB per patient.

**Limits.**
- This is a second test after a near miss, and should be read as such.
- ClinVar's submitters reason in the same way, which favours the first test; the gnomAD variants do not depend on them,
  but the P/LP side of both tests comes from ClinVar.
- More benign variants reach likely pathogenic: 6 of 187 instead of 1 in the gnomAD set.
- On the gnomAD variants the benign part (no PVS1) is weaker than on ClinVar's. Its upper limit there, 0.64, would not
  have met the 0.48 asked of it in the first test; this was not a condition of the second.
- 25 frequent truncations were left out because ClinVar calls them P/LP; 22 of them have a P/LP truncation further along.
- In genes with an expert panel PM5 is not given, so a truncation there can stay uncertain however many pathogenic ones lie
  further along; the note names them.
- A frameshift is placed where it starts, not where its new stop lies.

**Laboratory exomes.** In the 12 exomes of run 261008 three of 4,229 findings changed, apart from the gene-ranking rows of
one sample. A carrier variant that ClinVar calls pathogenic went from uncertain to likely pathogenic; one candidate lost
PVS1, because a truncation that removes more of the protein is benign; one ClinVar pathogenic variant in an expert-panel
gene got the note, without new points. No plain-language summary changed.

Scripts: `data/build_clinvar_truncation.py`, `tests/acmg_clinvar_set.py --truncating`, `tests/truncation_gnomad_set.py`,
`tests/acmg_clinvar_eval.py --truncations`, `tests/truncation_eval.py`.

### The gene of a variant where two disease genes overlap (tested, not adopted)

ROADMAP item 54. The report judges a variant in the first disease gene of SnpEff's list, which follows the most severe effect on
any transcript. Tested instead: the disease gene with the most severe effect on its principal (MANE) transcript (A), and the same
with loss of function counting little where it is no disease mechanism (B). Truth: ClinVar's disease, where gene_disease.tsv or
GenCC links its number to exactly one of the genes. Rule committed first; A and B tied on the tuning half, so A was taken.

| | Tuning (odd chromosomes, X) | Held out (even), today | Held out, A |
|---|---|---|---|
| P/LP variants in the right gene | 1,044 of 1,045 (99.90 %), A and B the same | 811 of 814 (99.63 %) | 811 of 814 (99.63 %) |
| Wrong to right / right to wrong | 0 / 0 | – | 0 / 0 (required: wrong ones fall by a third, p < 0.05) |
| P/LP called P/LP | 734 (70.2 %) | 709 (87.1 %) | 709 (87.1 %) |
| B/LB called P/LP | 1 of 732 (0.14 %) | 3 of 944 (0.32 %) | 3 of 944 (0.32 %) |
| Time, memory | 11.5 s, 0.79 GB | 10.4 s, 0.79 GB | 10.4 s, 0.79 GB |

The fault that prompted the item is real but rare: four pathogenic variants of 1,859 are judged in the wrong gene (*GALK1*/*ITGB4*,
*DNM1L*/*YARS2* and two in *MYH11*/*NDE1*), and the severity on the principal transcript does not find them. The rule would only move
one benign variant of the tuning half and eight of the held-out half to another gene. Limits: variants whose disease fits both genes
or neither could not be scored, and only genes that SnpEff annotates at the variant count. The first scoring run read the wrong
column and counted no variant; it was corrected before any result was seen. The report did not change.

Scripts: `tests/gene_choice_set.py`, `tests/gene_choice.py`, `tests/gene_choice_eval.py`.

### The FASTQ workflow run end to end again (release 0.66)

ROADMAP item 55. The FASTQ workflow had been rebuilt with every release but last ran from start to finish at release 0.49. Two
laboratory exomes, one shallow (7x) and one of usual depth (50x), were run from their FASTQ files with the released workflow and reference data (masked
FASTA, DRAGEN-based laboratory references). Conditions committed beforehand, nothing tuned; **all four hold**.

| | L10 (7x) | L12 (50x) | Required |
|---|---|---|---|
| Galaxy jobs ok | 51 of 51 | 51 of 51 | all |
| Reference and data inputs of the report, FASTQ / VCF workflow | 60 / 60, the same | 60 / 60, the same | the same |
| Raw calls (allele and genotype) as in the 0.49 run | 113,561 of 113,562 (99.999 %) | 237,865 of 237,871 (99.997 %) | ≥ 99.9 % |
| Variants in this and the DRAGEN-based report with the same genotype: same category, ACMG class and codes | 33 of 33 | 200 of 200 | ≥ 99 % |
| HLA, blood groups, haplogroups, KIR, PMS2, HBA, pharmacogenes as in the 0.49 run | 33 of 33 rows | 38 of 38 rows | the same |
| Time, whole workflow (0.49) | 1.52 h (1.31 h) | 2.46 h (2.30 h) | – |
| Memory | not recorded by Galaxy (64 GB reserved per job) | not recorded | – |

The two exomes ran side by side, those of 0.49 one at a time, so the times are not a comparison of the releases. Slowest steps
of L12: mapping 80 min, splicing prediction 22 min, duplicate marking 21 min; the report took 55 s. The seven raw calls that
differ are insertions or deletions with reference alleles of 19-48 bases, called at the same site with another length or genotype; why
the caller decided differently was not traced, and none of them is a finding in either report. Variants that only one of the two
reports lists (FASTQ 253, DRAGEN-based 209 for L12) come from the other aligner and caller and were not judged here; the CNV
limits of section *The FASTQ workflow's reference* still hold. Two exomes of one kit do not cover trios, phenotype terms or
panels, which were left empty.

Script: `tests/fastq_release_eval.py`.

### The disease a finding is named after, and common recessive variants (report 0.59.0, release 0.67)

ROADMAP items 58 and 59, both rules committed before any result. The test family of item 56 had shown the faults: CFTR F508del was
"linked to Fetal anomalies with a likely genetic cause", and ACADM c.985A>G was "probably mild".

**1. The name.** ClinVar lists every condition any laboratory gave, in no order of importance, and the summary took the first.
The conditions are now ranked by the GenCC validity of the disease for this gene (same MONDO number), ties by the disease that
ClinGen curated, then conditions with a disease number before the others. Truth: the disease for which a ClinGen expert panel
classified the same variant; P/LP variants with at least two names, the panel's among them.

| Ranking | Tuning (odd chromosomes, X): variants / mean over genes | **Held out** (even): variants / mean over genes |
|---|---|---|
| ClinVar's first name (until 0.66) | 38.2 % / 30.3 % | 32.4 % / 27.0 % |
| A: conditions with a disease number first | 53.4 % / 48.8 % | – |
| B: highest GenCC validity | 75.9 % / 65.7 % | – |
| C: B, ties by number of submitters | 56.0 % / 53.3 % | – |
| D: C, ties by P/LP variants of the gene | 51.4 % / 51.7 % | – |
| **E: B, ties by ClinGen's curation** | 89.5 % / 77.6 % | **79.9 % / 74.7 %** (required: 80 % for both) |
| E without ClinGen's data in GenCC | 47.1 % / 48.9 % | 39.6 % / 40.8 % |
| Variants / genes | 2,414 / 91 | 1,178 / 40 |

Time and memory: 14 s, 0.04 GB for all of ClinVar. **E missed the bar fixed beforehand on both measures and is used all the same,
by a decision taken after the result**, because it is right more than twice as often as the first name and the name only
labels a finding: which variants are reported, and their class, do not depend on it. E was added after the tuning results of A-D
and before the held-out half was looked at.

- Many misses are other names of the same disease or a broader group (CDH1: 109 of the 237), but not all: for 14 MYH7 variants
  *skeletal myopathy* is named where the panel judged hypertrophic cardiomyopathy. The other names stay in the findings table.
- The gain comes mostly from ClinGen's own gene curations, which are related to the panels that serve as truth. For genes
  without one, expect the lower row.
- Two plain faults were corrected as well: names with a comma were cut in two, and placeholders (*Inborn genetic diseases*, drug
  responses) were taken for diseases.
- The workflow now also copies ClinVar's `CLNDISDB`. A VCF annotated without it keeps ClinVar's order.

*On real reports.* The 12 laboratory exomes were rerun (39-56 s per report): no finding, class or rank changed, only names in the
plain-language summary, mostly from "*gene*-related disorder" to the disease. Their files were given `CLNDISDB` from the ClinVar
release they had been annotated with (2026-11-01). The current one (2026-11-22) would not change any P/LP call in them. The rebuilt workflow ran
completely on the child of item 56: both CFTR variants are linked to cystic fibrosis. Gene ranking: unchanged (92.6 % first).

**2. Common recessive variants.** Tested: no BS1 and BS2 for a variant of a recessive gene that ClinVar calls P/LP with two stars
or more. **Not adopted**, because frequency is a warning even there:

| P/LP, two stars or more, in January 2025 | Variants | Still P/LP in November 2026 (lower 95 % limit) | Conflicting | B/LB |
|---|---|---|---|---|
| With BS1 or BS2 | 167 | **89.2 %** (83.6 %); required 95 % (90 %) | 18 | 0 |
| With neither | 54,407 | 97.6 % (97.5 %) | 1,247 | 0 |

Time and memory: 15 s, 0.42 GB. F508del and ACADM c.985A>G therefore keep the automated class *uncertain significance*; ClinVar's class puts
them among the diagnostic findings. Only the wording changed: homozygotes in gnomAD no longer make a condition "probably mild".
The report says that it may be mild, begin late, not affect everyone or show only under stress, and that this does not make
the variant harmless.

Scripts: `tests/condition_eval.py`, `tests/common_recessive_eval.py`.

### One BWA index for all runs (run_fastq.py --bwa-index)

ROADMAP item 57. The family of item 56 was run again from the same FASTQ files, with the index built once by
`install.sh bwa-index` instead of anew in every mapping job. Conditions committed beforehand, nothing tuned. **Four of the five
hold. The third holds for the reports but not for the raw calls**: 17 of 744,281 records differ, which was traced to FreeBayes
and not to the index (below).

| | Mother | Father | Child | Required |
|---|---|---|---|---|
| Galaxy jobs ok | 51 of 51 | 51 of 51 | 51 of 51 | all |
| Alignment records, every field, in order | 40,565,800 identical | 41,890,814 identical | 36,503,184 identical | identical |
| Raw calls that differ | **4** of 252,559 | **3** of 254,642 | **10** of 237,080 | 0 |
| Findings table | identical but for date and fingerprint | the same | the same | identical |
| Mapping, before → after | 76 → 10 min | 77 → 10 min | 74 → 8 min | at least 50 min less |
| Whole workflow, before → after | 2.23 → 0.99 h | 2.21 → 0.94 h | 1.84 → 0.67 h | reported |

| Outside Galaxy | Time | Peak memory |
|---|---|---|
| `bwa index`, once per reference genome (1 core) | 54 min | 4.5 GB |
| `bwa mem`, the child (16 threads) | 7 min | 6.8 GB |

An index of another FASTA is refused (tried on the server with the unmasked genome's), and so is one older than its FASTA
(unit test). The server was shared with other work during the earlier run, so not all of the time saved outside the mapping
step (splicing prediction took 2 to 6 min less) comes from this change.

*Why raw calls differ.* The alignments are identical; only the BAM headers differ, in the paths of the recorded commands.
FreeBayes 1.3.10 gives the same calls each time for the same file under the same name, but the choice between candidates that
fit (almost) equally well depends on circumstances without meaning. The child's BAM, called again without any change except a
longer file name, gave 10 other records out of 235,217 (`tests/freebayes_repeat_eval.sh`, chromosomes 1-22, X, Y, 3.3 min);
one comment line added to the header also changes some. Any two runs of this workflow can therefore differ in a few raw calls,
with or without the shared index. Nearly all are lengths of single-base repeats, where calls are uncertain anyway, and none
reached a report here. This is not corrected: it is a property of the caller, older than this item. The first explanation,
that FreeBayes varies from run to run, was tested and was wrong.

Limits: one family, one kit; a run started by hand in Galaxy still builds its own index.

Scripts: `tests/index_eval.py`, `tests/freebayes_repeat_eval.sh`.

### A whole family from FASTQ files (run_fastq.py --families)

ROADMAP item 56. The public family HG001 (child), NA12892 (mother) and NA12891 (father) was run from FASTQ files, parents first,
with four disease variants written into the reads (`tests/plant_variants.py`). Conditions committed beforehand, nothing tuned;
**all five hold, in the second run**. The first run could not test the planted variants: the planting script had appended them
in another gzip format, where fastp 1.4.0 stops reading without an error. The script was corrected, `run_fastq.py` now stops a
run that loses reads, and the same four variants were used again, because nothing about them had been seen.

| | Result | Required |
|---|---|---|
| Galaxy jobs ok; parental inputs of the child's report | 51 of 51 for each person; 6 of 6 | all |
| Planted genotypes right (4 variants, 3 people) | 12 of 12 | 12 |
| KMT2D p.Gln356* | de novo, confirmed in the parents' reads; pathogenic (draft) | de novo, at least likely pathogenic |
| CFTR F508del and W1282X | diagnostic, in trans, one from each parent | the same |
| ACADM c.985A>G | diagnostic, homozygous, both parents carry it | the same |
| Rank of KMT2D / CFTR / ACADM with the terms of its disease | 1 / 1 / 1 | first 3 |
| Child's alleles found in the mother / father (homozygous common sites) | 99.8 % / 99.6 % | ≥ 90 % |
| Kinship to mother / father; between the parents | 0.25 / 0.24; -0.01 | first degree; unrelated |
| Uniparental disomy; de novo CNVs besides the known one at 22q11.22 | none; none | none |

| | Mother | Father | Child |
|---|---|---|---|
| Time, whole workflow | 2.23 h | 2.21 h | 1.84 h |
| Mapping (including the BWA index, built anew each time) | 76 min | 77 min | 74 min |
| Splicing prediction / duplicate marking | 17 / 9 min | 17 / 9 min | 10 / 8 min |
| Clinical report | 90 s | 78 s | 73 s |
| Memory | not recorded by Galaxy | not recorded | not recorded |

The parents ran side by side and the server was shared with another project, so the times are upper estimates; the first run
took 1.93, 1.90 and 1.83 h.

*What the parents add.* Without them the same variants are found and KMT2D is still first, but it is not known to be new
(no PS2), and the report cannot tell whether the two CFTR variants lie on different copies of the gene.

Limits:

- One family and four planted variants show that the workflow works, not how often it is right.
- The child's report lists 20 further de novo and 17 possible de novo variants, all also present in the first run without
  planted variants. HG001's DNA comes from a cell line, which gathers mutations in culture; they were not judged.
- The automated ACMG class of F508del and of ACADM c.985A>G is *uncertain significance*: the rules on frequency and on
  homozygotes in gnomAD count against them. They are diagnostic findings because of their ClinVar class (item 59).
- The report calls ACADM c.985A>G "probably mild, late-onset or of reduced penetrance" because of the 19 homozygotes, which
  is misleading for MCAD deficiency, a treatable disease that can be fatal in infancy (corrected in 0.67, item 59).
- The plain-language summary takes ClinVar's first condition name, for F508del "Fetal anomalies with a likely genetic
  cause" instead of cystic fibrosis (corrected in 0.67, item 58).

Scripts: `tests/plant_variants.py` (6 min and 0.42 GB per person), `tests/family_eval.py`.

### Changes of the start codon (report 0.58.0, release 0.66)

ROADMAP item 53. A variant that changes the ATG gets PVS1_Moderate, because translation may begin at another ATG; with
PM2_Supporting that is 3 points, uncertain. Every change of the ATG has the same effect, so another known one should tell
whether the lost start matters. Tested once, with the rule committed beforehand and nothing tuned: evidence from ClinVar of
January 2025; P/LP variants classified after it; B/LB variants of ClinVar and, by the definition of item 52, of gnomAD.

| Another change of the same start codon | P/LP (n = 342) | B/LB (n = 48) | Likelihood ratio (95 % CI) | Required | Outcome |
|---|---|---|---|---|---|
| P/LP, none B/LB: PVS1_Strong + PM5_Supporting | 176 (51.5 %) | 1 (2.1 %) | 24.7 (**3.5**–172) | ≥ 9.0, lower limit ≥ 4.3 | not adopted, shown as a note |
| B/LB: no PVS1 | 0 | 5 (10.4 %) | 0.01 (0.00–**0.25**) | upper limit ≤ 0.48 | adopted |

Time and memory: 7 s, 0.30 GB for 1,723 variants. The first rule would have recognised 37.3 % instead of 1.6 % of the new P/LP
variants, with 1 of 97 B/LB variants wrongly likely pathogenic, but 48 benign variants are too few to show that it is reliable:
only a result without any exception could have passed. All known benign ones are used up, so a new test has to wait for more.
The report names the other change, its ClinVar number and stars, and says that it is not scored; a reviewer can weigh it.

Gene ranking (`tests/ranking_eval.py`, held-out half, 1,434 patients): right gene first 92.6 %, in the top 5 96.0 %, both as
before (1,719 s with 50 workers, at most 2.2 GB for one process).

In Galaxy: 301 unit tests pass (1 skipped), as do the annotation test and the tool tests of the report, CNV, mosaic and couple
tools. The 12 lab exomes were rerun: none of 4,229 rows changed, and in the summaries only the version line. The rebuilt VCF
workflow was run on the test set and its PVS1 and PM5 codes compared with the evaluation, both with the released table: 1,632 of
1,637 variants agree. For four of the other five the two chose different genes of an overlapping pair; for one (CCDC134) the
report takes the inheritance from HPO's diseases, which the evaluation script does not read, so the evaluation is the stricter
one. The FASTQ workflow was rebuilt and run end to end
afterwards (item 55, above).

Scripts: `data/build_clinvar_truncation.py` (classes SP and SB), `tests/start_loss_set.py`, `tests/start_loss_eval.py`.

### One name per gene (data/harmonise_symbols.py, release 0.64)

ROADMAP item 50. SnpEff names genes as Ensembl 115 does; the disease, dosage, panel and frequency tables use the HGNC names of their own dates. Where they differ (*CCDC65* here, *DRC2* in GenCC),
the report found no disease, dosage or panel for the gene. `install.sh data` now writes the annotation's name into the gene column of every table when it is built (map: `gene_symbols.tsv`, from
HGNC and Ensembl). No tool changed. The rule was committed first; all five conditions hold.

**1 and 2. Names right, none missing** (`tests/symbols_check.py`; checked with the gene numbers the tables carry, which the renaming does not use):

| Table | Genes under another name | Rows with a gene number, right | Still missing |
|---|---|---|---|
| GenCC | 15 | 33 of 33 | 0 |
| HPO phenotype to genes | 9 | 1,014 of 1,014 | 0 |
| ClinGen dosage (*GBA1*, *SKIC3* ...) | 8 | 8 of 8 | 0 |
| PanelApp (141 of the genes also under the annotation's name) | 161 | 1,523 of 1,523 | 0 |
| gnomAD constraint | 209 | 1,885 of 1,885 | 0 |
| PubTator genes | 50 | 50 of 50 | 0 |
| Curated gene-disease; carrier; ClinVar residues | 14; 11; 49 | no numbers | 0 |
| Collins dosage; GTEx expression | 1,349; 544 | no numbers | 0 |

*Corrected after the first run:* gnomAD writes "NA" for a missing name, and "NA" was once the name of *XK*; those rows became *XK* (98.55 % right, rule 99.5 %). Missing-value marks are now never
names. Because this was changed after seeing the result, the renaming was then checked on ClinVar's gene names (symbol and NCBI number), not used before: 216 of 216 right; 50 more cannot be checked,
mostly records HGNC has merged into another gene.

**3. Effect** (ClinVar >= 2 stars, up to 20 variants per class of each affected gene; 580 P/LP and 1,439 B/LB annotated, 149 genes had any):

| | Before | **Now** | Rule |
|---|---|---|---|
| P/LP variants whose gene has its GenCC disease (579) | 563 (97.2 %) | **579 (100 %)** | at least 95 % |
| ... its curated gene-disease entry (576) | 569 (98.8 %) | **576 (100 %)** | |
| P/LP classified P/LP | 388 | 392 | |
| B/LB classified P/LP | 1 | 1 | at most +0.5 points |
| Time, memory | 7 s, 0.28 GB | 7 s, 0.28 GB | |

The rule for the disease was too easy: it held before the change as well. The gain is the 16 variants without a disease before.

**4. Nothing else moves:** HG001 and HG002: no row changed. The 12 laboratory exomes with the same table versions: 10 of 4,229 rows changed, all of renamed genes and only in the note; no class and no
plain-language summary. With the tables of the new reference release (three of them newer than those the reports used) 15 rows changed, again only in the note.

**5. Gene ranking** (1,434 held-out patients): 92.6 % first, 96.0 % in the first five, as before; 28 s and 2.1 GB per report.

**Couple screen:** genes split over two names had their carrier alleles split too, or were not matched at all. *CCDC65* has a carrier frequency of 1 in 115 in one group, above the 1 in 200 used for
screening, and could not be found before. Rates of 14 genes were recomputed; 40 control genes came out identical.

### ClinVar conflicts in the couple screen (wes_couple 0.4.0, release 0.63)

ROADMAP item 49. The couple screen ignored a conflicting allele unless its automated class was P/LP, even when most ClinVar laboratories call it pathogenic. It now counts
as an allele to confirm. Nothing was tuned; the three conditions were committed first, and all hold.

**1. Do these alleles turn out pathogenic in the carrier genes?** (`tests/conflict_eval.py couple`: conflicting on 2025-01-06, state on 2026-11-22, odd chromosomes and X, a period
not looked at there before; recessive and X-linked genes only.) 2,118 flagged, 671 resolved since:

| | Result | Rule |
|---|---|---|
| **Resolved to P/LP** (95 % interval) | **637, 94.9 % (93.0–96.4)** | lower limit at least 90 % |
| Resolved to VUS; to LB/B | 32 (4.8 %); 2 (0.3 %) | LB/B at most 1 % |
| Time, memory | 39 s, 0.8 GB | |

**2. Are such couples found?** (`tests/couple_spike_eval.py --mode leaning`: 10 trials of 20 of the 519 recessive genes on even chromosomes that have both kinds; a ClinVar P/LP allele in
HG001, a leaning one below 1 % in HG002.)

| 200 shared genes | wes_couple 0.3.0 | **wes_couple 0.4.0** | Rule |
|---|---|---|---|
| Listed as a firm risk (automated class P/LP) | 82 | 82 | |
| Listed to confirm | 1 | 115 | |
| **Listed in all** | 41.5 % | **98.5 %** | at least 95 % |
| Firm although the allele has no P/LP class | 0 | 0 | 0 |
| Time, memory | 49 s, 1.5 GB | 49 s, 1.5 GB | |

The three missed: two genes that the annotation still lists under an old name (*CCDC65*, now *DRC2*; *TRAF3IP1*, also *IFT54*), so that the allele and the carrier table do not meet, whatever
its ClinVar class; one variant that the test counts under a neighbouring gene (*GPHN*, really *RDH12*).

**3. Is the extra work small?** (`tests/couple_pairs_eval.py`; people paired only to test the software.)

| Pairs | Firm risks changed | To confirm | One partner a carrier | Time |
|---|---|---|---|---|
| 15 pairs of the six GIAB parents | 0 | 6 → 6 | 118 → 123 | 0.2 s |
| 66 pairs of the 12 laboratory exomes | 0 | 4 → 4 | 516 → 560 | 0.7 s |

The rule allowed 0.1 more genes to confirm per pair; there were none. **Limits:** laboratories can see earlier submissions, which favours the first test; most conflicts (1,446 of 2,118)
are still open; the spiked couples are simulated.

### Genetic ancestry (wes_ancestry 0.1.0, release 0.45)

**Truth**: the genetic ancestry group gnomAD gave each 1000 Genomes genome (v3.1.2; a random forest on the genomes'
principal components). **Exomes**: simulated from the same people's 30x genotypes (NYGC, 3,173 people with a gnomAD
entry), each with the per-site depths of one laboratory exome; halves by family. The plan was to read the real exomes
remotely, but at about 4 h each that was not feasible; the change was made before any result. Six real GIAB exomes (IDT,
NovaSeq 6000), not simulated, are a separate check.

**Settings** (tuning half, 30 combinations of site spacing and share; rule fixed before: most groups right, ties to the
larger spacing, then the higher share): 100 kb, 50 %.

| Set | Right group | Admixed | Wrong group | Time, memory |
|---|---|---|---|---|
| Tuning half, 1,594 people, without the related-groups rule | 1,426 (89.5 %) | 167 | 1 | 0.06 s per fit, 0.93 GB for the whole half |
| Held-out half, 1,573 people, without it | 1,394 (88.6 %) | 175 | 4 | same |
| Tuning half, with it (90 %) | 1,499 (94.0 %) | 93 | 2 | same |
| **Held-out half, with it** | **1,473 (93.6 %)** | 92 | 8 | same |
| Held-out half, a quarter of the depth | 1,473 (93.6 %) | 92 | 8 | same |
| Six real GIAB exomes (3 European, 2 Ashkenazi, 1 Han Chinese) | 6 | 0 | 0 | 40-44 s to count the reads at all 65,921 sites |

Held-out half by group: African 440/440, East Asian 292/292, South Asian 293/293, Finnish 45/45, non-Finnish European
257/264 (4 called Finnish, 3 Ashkenazi), Admixed American 146/239 (92 admixed, 1 African; in the tuning half
these are mostly Puerto Rican and Colombian people, who are admixed). The exome's shares differ from the same person's whole-genome shares by a median of
0.012 (95th percentile 0.090).

**Changed after seeing held-out results**: the related-groups rule. Without it 83 of 264 held-out Europeans were
"admixed". In the tuning half these were Tuscan and Iberian people whose shares spread over the European, Ashkenazi,
Middle Eastern and Finnish groups. The rule's 90 % was chosen on the tuning half (seven cut-offs, same rule), then the
held-out half was scored a second time, so its figure with the rule is not a first look.

**Limits**: no Ashkenazi or Middle Eastern person is in the 1000 Genomes, so those two groups rest on two exomes and
none. gnomAD's frequencies include the 1000 Genomes people themselves (a small part of each group). Someone with two
origins can still reach 50 % for one of them: the shares are always shown, and the confidence is then moderate.

**The 12 laboratory exomes** (DRAGEN BAMs, in Galaxy): all assessed, all in the four related groups (11 closest to the
non-Finnish European, 1 to the Ashkenazi group at 33 % against 32 %, the reason for the cautious wording). The reports
changed only in the ancestry line and the version and input lines. 24-319 s per exome in Galaxy (12 at once); peak 0.54 GB (measured on all 65,921 sites).

### Ancestry-aware carrier risks (release 0.47)

Rules were fixed before the results; script [`tests/ancestry_freq_eval.py`](tests/ancestry_freq_eval.py).

**Frequency filter: tested, not adopted.** ClinVar benchmark (section *Automated ACMG/AMP classification*), variants that
pass today's 1 % cut-off and would fail with the person's own group's FAF95 added. The rule: adopt if, on the tuning half,
at least 0.5 % of the benign variants are removed and no pathogenic one is lost.

| Person's group | Benign removed, tuning (of 6,597) | Benign removed, held-out (of 3,525) | Pathogenic lost, tuning / held-out |
|---|---:|---:|---|
| Ashkenazi Jewish | 37 (0.56 %) | 25 (0.71 %) | 1 / 1 (*ABCA4* 1:94030953 C>T, *WFS1* 4:6301467 C>T) |
| Finnish | 49 (0.74 %) | 26 (0.74 %) | 0 / 0 |
| the other six | 1 each (0.02 %) | 2 each (0.06 %) | 0 / 0 |

**Carrier frequencies.** 2,485 unrelated 1000 Genomes people (NYGC 30x), the 1,953 ClinVar P/LP alleles of recessive genes
compared, the same alleles on both sides; a gene counts once per person.

| Group | People | Carriers seen, phased panel | Carriers seen, all PASS calls | Predicted: own group | Predicted: former maximum | Predicted: overall |
|---|---:|---:|---:|---:|---:|---:|
| African | 656 | 491 | 529 | 589 | 2,722 | 870 |
| Admixed American | 345 | 269 | 306 | 288 | 1,432 | 458 |
| East Asian | 502 | 422 | 473 | 525 | 2,083 | 666 |
| Finnish | 98 | 74 | 96 | 124 | 407 | 130 |
| non-Finnish European | 397 | 376 | 456 | 572 | 1,647 | 527 |
| South Asian | 487 | 184 | 231 | 340 | 2,021 | 646 |
| **all** | **2,485** | **1,816** | **2,091** | **2,437** | **10,312** | **3,296** |

- The own group's rate is 17 % above what is seen; the former maximum was 4.9 times it, the overall rate 1.6 times.
- *Changed after the first result:* the phased panel leaves out variants seen once, which many of these alleles are. The
  comparison was repeated with the unfiltered call set (PASS); both columns are shown.
- What is left is mostly small insertions and deletions (578 predicted, 345 seen; single-base variants 1,859 and 1,762), hard
  to call in both data sets. South Asians are over-predicted by 47 %, for which we have no explanation. Not tuned.
- 1000 Genomes is a small part of gnomAD, so the two are not fully independent. Ashkenazi and Middle Eastern people are not
  in 1000 Genomes: those rates are unchecked here, apart from *HEXA* (1 in 29 Ashkenazi; about 1 in 30 is the textbook figure).

**Found on the laboratory's reports, after the first version** (changed before release): the former maximum added up each
allele's highest group, so it fitted no real group, and gnomAD's `grpmax` leaves out the Ashkenazi and Finnish groups (*HEXA*
1 in 86 instead of 1 in 29). It is now the highest of the group rates; 292 genes instead of 414 reach 1/200. Earlier couple
screens used the former maximum. Genes whose usual carrier alleles are not in the data got misleadingly low
figures (*SMN1*, *GBA1*); 52 genes are now marked and get none.

**Twelve laboratory exomes** (run 261008): all reports re-run in Galaxy; apart from the version and settings rows and the
new `ancestry_groups` row, no finding changed. Eleven of the twelve have a mixed or unsure ancestry call, so the highest of several groups is used.

| Step | Time | Memory |
|---|---:|---:|
| gnomAD group counts at 106,599 sites (once per data release, 96-110 remote readers) | 2 h 25 min | not measured |
| Carrier gene table | 5 s | 230 MB |
| Report | 30-38 s | not measured |

### Start signals before the protein (report 0.44.0, release 0.49)

Rules were fixed before the results (ROADMAP item 33); script [`tests/utr_eval.py`](tests/utr_eval.py). ClinVar variants with at
least one star in the 5′UTR exons of MANE Select transcripts, pathogenic or likely pathogenic against benign or likely benign;
odd chromosomes for tuning, even ones held out and looked at once. Adopt if the likelihood ratio of a mark (share of P/LP marked
divided by share of B/LB marked) is at least 2.08 (the odds of PP3 supporting) in tuning and its lower 95 % bound stays above 1
held out.

| Half | P/LP marked | B/LB marked | Likelihood ratio (95 %) | SNVs | Indels | Time | Memory |
|---|---:|---:|---:|---:|---:|---:|---:|
| tuning (odd chromosomes) | 23 of 183 | 54 of 4,242 | 9.9 (6.2-15.7) | 12.3 | 3.7 | 38 s | 84 MB |
| held out (even chromosomes) | 12 of 69 | 50 of 3,197 | 11.1 (6.2-19.9) | 7.4 | 13.8 | 36 s | 84 MB |

- Adopted. The marked pathogenic variants are the known cases (*HAMP*, *IRF6*, *HBB*, *PRKAR1A*, *NF1*, *PAX6*, *LDLR*,
  *SLC2A1*, *ENG*, *POMC*, *GCH1*, ...). Most pathogenic 5′UTR variants (87 %) are not marked: they act otherwise (promoter, splicing,
  repeat expansions), so an unmarked variant is not cleared.
- Not in the rule, seen in tuning: a new stop inside an upstream frame was more common among the pathogenic variants (32 of
  183 against 20 of 4,242). Not used: it was not fixed beforehand.
- Nothing was changed after seeing the results.

**Twelve laboratory exomes** (run 261008): 73-296 5′UTR variants checked per exome (fewer in L10, the low-depth sample), 6-28
change an upstream ATG, 1-8 are marked; none is rare in a gene where loss of function causes disease, so no new candidate. No
finding changed; section 3 has the new counts.

| Step | Time | Memory |
|---|---:|---:|
| Transcript table (`data/build_utr_models.py`, once per release) | 23 s | 81 MB |
| Report 0.43.0, one laboratory exome | 31.7 s | 1.24 GB |
| Report 0.44.0, same exome | 32.2 s | 1.24 GB |

### Changes read together (report 0.43.0, release 0.48)

Rules were fixed before the results: adopt if at least 99 % of the combined effects agree with the truth in HG002. Script
[`tests/codon_eval.py`](tests/codon_eval.py). The truth haplotypes (HG002 v5.0q; HG005 v4.2.1; HG001 v4.2.1 phased with the
1000 Genomes panel) were annotated with `bcftools csq`, an independent haplotype-aware program. The 12 laboratory exomes have no
truth; there the caller's own genotypes were given to `bcftools csq`, which tests the combined protein change, not the phase.

| Sample | Use | Same-codon groups | Phase right (from reads) | Protein change agrees, codons | Protein change agrees, indel pairs | Time | Memory |
|---|---|---:|---:|---:|---:|---:|---:|
| HG002 | tuning | 216 | 56 of 56 | 100 of 100 | 1 of 1 | 13 s | 1.2 GB |
| HG001 | held out | 226 | 59 of 59 | 92 of 92 | none in the benchmark regions | 14 s | 1.2 GB |
| HG005 | held out | 204 | 44 of 45 | 98 of 98 | none comparable | 13 s | 1.2 GB |
| 12 laboratory exomes | no truth | 2,105 | - | 1,792 of 1,796 | 184 of 184 | 3-16 s each | 0.6 GB |

- Groups outside the benchmark regions (85-97 per GIAB sample), with a member missing from the truth, or that the reads
  leave open (0-5) are not scored. For indel pairs GIAB says almost nothing, so their evidence is the laboratory comparison.
- The one wrong phase in HG005 is probably an error of the truth: 101 of 101 read pairs show both changes together.
- The four laboratory differences: in three the script had picked the other allele of an HLA gene with two different alleles at the site
  (both answers are right by the genetic code); one is real, a codon with three changes whose phase the reads leave partly open.
- `bcftools csq` crashes on some inputs, so six of the 276 sample-chromosomes could not be compared; 119 groups have no joint entry there.

**Changed after seeing results.** (1) The first held-out run agreed on all protein changes (HG001 81 of 81, HG005 85 of 85), but the
phase was wrong in 6 of 45 HG005 groups. Five came from alleles listed twice (`1/0` and `0/1`); these now count as
homozygous, so the table above is no longer strictly held out. In the truth, 131 of the 151 such alleles found in HG002 are
homozygous and 12 heterozygous (8 unclear); in HG005 104 of 107 and 3. (2) On the laboratory exomes a group with a
call below QUAL 30 was first only noted. That kept a stop codon that does not exist as a *likely pathogenic* candidate although 73
read pairs showed both changes. The number of reads with all changes decides now. (3) Both alleles of the neighbouring indel site are tried.

**Twelve laboratory exomes** (2,038 codon groups and 313 indel pairs decided): 884 codons with another amino acid, 101 stops avoided, 3 stops gained, 256
frames restored. Nearly all are common variants. Reports re-run in Galaxy: one false *likely pathogenic* candidate is
gone; one pair of missense changes formerly shown as two rare alleles is one change; six reports have new `read_together`
rows. Nothing else changed apart from ranks and notes.

| Report, one laboratory exome | Time | Memory |
|---|---:|---:|
| 0.42.0 | 20.6 s | 1.24 GB |
| 0.43.0 | 31.7 s | 1.24 GB |

### Biological traits (wes_traits 0.1.0, release 0.46)

**What could be checked**: the genotypes, the direction of the rules and the detection of Y loss. **What could not**: the
traits themselves. No eye colour, age or other trait of the sequenced people is known, so the share of people for whom
each statement is true comes from the cited studies, not from our own measurement.

| Check | Data | Result | Time, memory |
|---|---|---|---|
| Genotypes against the GIAB benchmark v4.2.1 | HG001, HG003, HG004, HG006 exomes (IDT) | 88 of 88 equal, 25 of them not homozygous reference; 16 not read (the eye-colour and lactase sites are outside that kit) | 1.2 s, 0.48 GB per exome |
| Genotypes against DRAGEN's calls | the 12 laboratory exomes (Twist) | 290 of 290 equal, 76 of them not homozygous reference; 22 not read, all in L10 (very low depth) | 5.5-6.4 s each, 12 at once |
| Direction of the rules | 1000 Genomes 30x genotypes, 18 populations | as published: light eyes 83 % in Finns and 0 % in East Asia and nearly all of Africa, dry earwax 94 % in Beijing and 0 % in Africa, lactase persistence 93 % in north-western Europeans and 17 % in Tuscany, ALDH2 flush 25-45 % in East Asia only, CCR5-delta32 only with European ancestry | < 1 min |
| Loss of chromosome Y | the 6 laboratory men, Y reads thinned (20 times each) | no loss: ratio 0.94-1.03, 0 of 6 flagged; 10 % of cells: 19 of 120 flagged; 15 %: 41 of 120; 20 % or more: 120 of 120 | from the `wes_cnv` summary |

**Changed after seeing these results**: (1) the CCR5 deletion is counted from the reads' sequence; the pileup had missed
most of the reads that carry it. (2) Skin colour: people with neither European variant were first called
"darker", which the population table showed to be wrong for East Asia (over 90 % of people); now "not predicted".
(3) An unread deciding site can no longer give a result through its partner site (found by a unit test). The 85 % cut-off
for Y loss was set from the same six men whose thinned reads test it, so the 0 of 6 is not an independent false-positive rate.

**The 12 laboratory exomes** (DRAGEN BAMs, in Galaxy): 26 of 26 sites read in 11; 4 of 26 in L10. None of the six men shows
loss of chromosome Y (ratio 0.94-1.03) and no unflagged mosaic call lies in a clonal haematopoiesis gene. No earlier
finding changed: the new rows are the traits and the version and input lines. 1.2-4.8 s for the tool, 15-19 s per Galaxy
job; 0.48 GB peak, measured on a GIAB exome. The new step of the FASTQ workflow was imported without
upgrade messages but not yet run from FASTQ files in this release (disk space).

### Reanalysis with a new knowledge release (`reanalyse.py`, report 0.60.0, release 0.68)

ClinVar changes every week, and a report shows only what was known on its day. `reanalyse.py` replaces the ClinVar fields of the
report's annotated VCF, runs the report with the current knowledge tables and the sample's own unchanged inputs, and compares it with the earlier
one. ClinVar filters nothing before the report, so a variant classified only now is still there.

**Test.** Nine public GIAB exomes, with the rule committed before any result: refreshed back to the ClinVar of 2024-11-03 (A), forward to that of
2026-11-22 (B), and once more to the same release (C). A and B differ only in ClinVar.
[`tests/reanalyse_eval.py`](tests/reanalyse_eval.py) checks them without the tool's own code.

| Condition | Result (9 exomes) |
|---|---|
| 1. ClinVar fields as added by two separate bcftools calls to a file without them; rest of the VCF unchanged | **0** of 496,698 records differ |
| 2. Findings whose category, ClinVar class or ACMG class differs are listed, and no others | **187 / 187**; 0 missed, 0 extra |
| 3. Same release again: changes listed | **0** |
| 4. The sample's own inputs are the same datasets | 9 / 9 |
| 5. Changed results named in the plain-language summary | 5 / 5 |

| Step, per exome (host shared with a mapping job on 120 cores) | Time |
|---|---|
| Old ClinVar fields off | 9-12 s |
| New ClinVar fields on | 29-48 s |
| Report | 45-61 s |
| Nine exomes together | about 5 min |

Memory was not recorded by Galaxy for these jobs; the report needed 1.7 GiB when it was measured before (report 0.10.0).

In two years five results changed: for example, *SPEN* p.Arg758* in NA12891 went from candidate to diagnostic finding.

**Changed after seeing results:** three faults of the script, found by checking the refreshed files, were corrected before the runs above:
Galaxy ignored the ClinVar settings without an error; removing and adding the same field in one bcftools call lost its header line, so that a second
refresh failed; a paused job was waited for without end. The script now refuses a refresh whose job did not get the ClinVar file, or whose VCF does not declare the
fields. The evaluation first looked up gene-level findings under the wrong key (3 of 187) and was corrected.

**The 12 laboratory exomes**, reported with a ClinVar of early November 2026 and refreshed to that of 22 November: none of the 3,479 listed findings changed.

**The report** (0.60.0) names every changed result and up to 25 findings to review in the plain-language summary, which gave only their number.
Repeat expansions, SMN1 loss, pathogenic mitochondrial variants, alpha-thalassaemia disease and similar results now count as results when they change; they were
listed among the other variants.

**Limits.** A sample whose inputs were deleted from Galaxy is not reanalysed, and the script says so. This includes the aligned reads, so exomes run
with `run_fastq.py --drop-bam` cannot be reanalysed this way. FASTQ runs were checked with `--dry-run` only (12 of 12 exomes of a run that kept its reads can be). After an update of the report tool alone, use
`--force`. A change can then also come from the tool's rules, not only from new knowledge.

### The other copy of a recessive gene (report 0.61.0, release 0.69)

A recessive condition needs both copies of a gene. When the report found one pathogenic allele it said *carrier*, and a second rare variant of the
gene appeared only if it qualified as a candidate by itself. Without HPO terms most missense variants do not. Beside every such allele the report now
lists the gene's other rare variants that could affect the protein, with their phase and scores, and the share of the coding bases read fewer than 20
times; the plain-language summary says what would settle it. Nothing is reclassified: these variants are leads, not findings.

**Test** ([`tests/second_hit_eval.py`](tests/second_hit_eval.py)): published patients (phenopacket-store) with a recessive disease and two different
variants, added to public GIAB exomes. The first variant keeps its ClinVar entry, the second loses it, as if never described; a patient whose variants are
both in ClinVar gives two tests. The rule was committed before the code; the held-out half was run once.

| Second variant listed | Report 0.60.0 | Report 0.61.0 |
|---|---|---|
| Tuning half, no HPO terms (234 tests) | 159 (67.9 %) | 231 (98.7 %) |
| Tuning half, with terms | 222 (94.9 %) | 232 (99.1 %) |
| **Held-out half, no HPO terms (245 tests)** | 176 (71.8 %) | **245 (100 %)** |
| Held-out half, with terms | 243 (99.2 %) | **245 (100 %)** |
| Median time per report, held-out (100 reports at once) | 33.5 s | 34.8 s |
| Peak memory per report (nine public exomes) | 1.5-1.8 GB | 1.5-1.8 GB |

Leaving out missense variants whose predictor speaks clearly for benign (BP4 at Moderate or stronger) was tried on the tuning half: it lost 2.6 points
(225 of 234), more than the 1 point the rule allowed, so they stay.

| Condition on the nine public GIAB exomes | Result |
|---|---|
| Extra rows per exome (at most 1) | **0.11** (one row in nine exomes, 21 carrier results) |
| Rows the report had before, unchanged | 9 / 9 exomes |
| Unread share equals a separate count from the coverage file | 8 / 8 genes |

**Changed after seeing results:** only the wording of the summary. In three exomes it named a doubtful second call in a recessive gene without saying
that the call is doubtful. Such a call is no longer repeated there when it is listed elsewhere, and is otherwise named as a low-confidence call.

**The 12 laboratory exomes:** every earlier row is unchanged. None of the genes behind their 29 carrier results holds another such variant; a separate
count from the annotated files finds only common (43) and benign (1) ones. For three exomes the summary names a gene that was not read well enough
to exclude a variant on the other copy.

**Limits.** The tests ask whether the variant is listed, not whether it is recognised as disease-causing. The patients' variants are ones the
exome can call: deletions of one or two exons and deep-intronic variants stay unseen. Without the parents or reads over both variants the phase is unknown.

### Known disease variants the exome could not read (report 0.62.0, release 0.70)

"92 % of the gene was read" does not say what lies in the other 8 %. For the clinically relevant genes (ACMG secondary findings, phenotype genes, applied
panels, genes with a finding or a single recessive allele) the report now counts ClinVar's pathogenic and likely pathogenic variants (at least one star, up to
50 bp) at positions with fewer than 10 usable reads, names the best established ones, and separates those more than 20 bases from an exon, which no exome is built
to read. The plain-language summary says that a negative result does not cover them. Table: `clinvar_sites.tsv.gz`
([`data/build_clinvar_sites.py`](data/build_clinvar_sites.py); 338,119 variants in 5,421 genes, 5 MB, built in 33 s with 0.15 GB). It needs the aligned reads.

**Why 10 reads** ([`tests/unread_sites_eval.py`](tests/unread_sites_eval.py)): truth variants of public exomes in coding bases (GIAB v4.2.1, benchmark regions), by usable
reads at the position (MAPQ and base quality at least 20, no duplicates). The limit was set on two exomes and tested once on three others.

| Exome | Truth variants | Below 10 reads: found | 10 reads or more: found | Share of all misses below 10 reads |
|---|---|---|---|---|
| HG003 (tuning) | 20,513 | 0 of 797 | 98.4 % | 71 % |
| HG004 (tuning) | 20,550 | 0 of 820 | 98.0 % | 67 % |
| **HG001 (held out)** | 19,990 | **0 of 820** | **98.5 %** | 73 % |
| **HG006 (held out)** | 20,242 | **0 of 757** | **98.3 %** | 69 % |
| **HG007 (held out)** | 20,394 | **0 of 808** | **98.2 %** | 70 % |

The cut is this sharp because the FASTQ workflow itself drops calls with fewer than 10 reads. Another caller, such as DRAGEN, may still find a variant at
fewer reads; the list then errs on the side of caution. From 10 to 14 reads 71-78 % are found, so a position just above the limit is not certain either.

| Condition | Result |
|---|---|
| Counts per gene equal a separate count of the reads | 520 of 520 genes in five public exomes |
| Rows the report had before, unchanged | 5 / 5 public and 12 / 12 laboratory exomes |
| Extra time per report (at most 60 s) | 0.3-4.7 s (30-43 s in all); laboratory exomes: median 52 s before and after |
| Extra peak memory (at most 0.5 GB) | up to 0.1 GB (1.5-1.9 GB in all) |

In HG001 (epilepsy panel) none of the known variants of *RMRP* (291), *RNU4-2* (30) and *TERC* (31) can be read: these genes make no protein and the kit does not
target them. 218 of 281 in *CBS* are unread because GRCh38 holds a false second copy of the gene; the masked reference avoids that.

**The 12 laboratory exomes:** in eleven, 170-366 of about 57,000 known variants are unread, 43-52 of them far from an exon. In L10, already marked as a
poor sample (read 8 times on average), 39,092 of 56,417 (69 %) are.

**Changed after seeing results:** entries that ClinVar calls only "Single allele" now show their position and change instead.

**Limits.** Only variants already in ClinVar are counted. The count depends on how many are known for a gene, not on how likely the person is to carry one.

### The current release from FASTQ to report (release 0.70)

The complete FASTQ workflow had not been run since releases 0.68-0.70 added rules and an input, and its accuracy had last been measured with the first
version. Two public exomes (HG001, HG006; NovaSeq 6000, IDT kit, 18.2 and 21.6 million read pairs) went through it again with the current release and
reference tables. The rule was committed before the run ([ROADMAP](ROADMAP.md), item 63). The original FASTQ files were no longer on the server, so the reads were taken back
from the alignments of the first validation: every pair is there, but already trimmed, so this run does not test trimming.

| Condition | Result |
|---|---|
| Every job ok; empty inputs only those a single exome without laboratory references cannot have | **51 of 51 jobs in both exomes**; empty: parents, phenotype, panels, previous report, laboratory and kit references; the quality filter was left at its default |
| Recall and precision at most 0.005 below the first validation | **lowest difference -0.0001** (table) |
| Known disease variants of the truth set (ClinVar pathogenic or likely pathogenic, at least one star) are in the report | **5 of 5** (HG001: *PLG*, *PAH*; HG006: *SLC25A13*, *SERPINB7*, *EFCAB6*) |

Accuracy against GIAB v4.2.1 inside kit × benchmark regions (35.5 and 35.8 Mb; allele-exact,
[`tests/giab_calls_eval.sh`](tests/giab_calls_eval.sh)), with the cost of the whole workflow (51 jobs):

| Exome | Calls | Version | SNV recall / precision | Indel recall / precision | Time to report | Highest memory of a step |
|---|---|---|---|---|---|---|
| HG001 | raw | first | 0.9887 / 0.9409 | 0.9266 / 0.7015 | 1.5 h (sum of 26 jobs) | not recorded |
| | | **0.70** | 0.9888 / 0.9409 | 0.9266 / 0.7015 | 41 min | 22.1 GB |
| | after the quality filter | first | 0.9807 / 0.9902 | 0.8963 / 0.8980 | | |
| | | **0.70** | 0.9808 / 0.9901 | 0.8963 / 0.8980 | | |
| HG006 | raw | first | 0.9879 / 0.9543 | 0.9478 / 0.7368 | not recorded | not recorded |
| | | **0.70** | 0.9881 / 0.9543 | 0.9478 / 0.7368 | 47 min | not measured |
| | after the quality filter | first | 0.9818 / 0.9912 | 0.9331 / 0.9380 | | |
| | | **0.70** | 0.9821 / 0.9912 | 0.9331 / 0.9380 | | |

The calls are nearly the same because the caller and its settings are: what changed since the first version is what is done with them. The
filter (QUAL at least 20, at least 10 reads) costs 0.6-0.8 points of SNV recall and removes most false calls.

The steps that cost most (16 cores each; several run side by side):

| Step | Time, HG001 / HG006 | Peak memory, HG001 |
|---|---|---|
| Read mapping (BWA-MEM) | 8.1 / 10.4 min | 21.4 GB |
| Capture metrics (Picard) | 8.3 / 9.0 min | 1.3 GB |
| Marking duplicates (Picard) | 8.2 / 9.9 min | 2.4 GB |
| Splice prediction | 7.8 / 9.4 min | **22.1 GB** |
| HLA typing | 2.8 / 2.9 min | 3.9 GB |
| Variant calling (FreeBayes) | 2.8 / 2.9 min | 3.8 GB |
| Functional annotation (SnpEff) | 2.4 / 2.3 min | 14.4 GB |
| Mosaic scan | 1.1 / 1.2 min | 3.3 GB |
| Clinical report | 0.9 / 0.9 min | 1.9 GB |
| Confirmation primers | 0.4 / 0.4 min | 3.9 GB |

Galaxy records no job memory. It was measured in a second, untimed run of HG001, by adding up the memory of each job's processes twice a second; memory shared
between processes counts more than once, so the figures are upper bounds, and a peak shorter than half a second can be missed. The steps not listed stayed at or below 2.1 GB.
The report of that second run is identical to the first, apart from the fingerprint and names of its input files.

**Changed after seeing results:** only the scoring script, for old and new calls alike. It counted pieces of calls outside the scored regions as false: a call that touches a
region's edge was kept whole and then taken apart. This had made indel precision look 0.11-0.14 lower (HG001 raw: 0.56 instead of 0.70). The regions are now
applied again after normalisation. The conditions are met with either version of the script. (Before any new result, the script had been corrected to
take multi-base calls apart.)

**Limits.** Two exomes of one kit and one sequencer. Neither has laboratory references, parents or a phenotype; those inputs were tested with the laboratory
exomes and the family test above.

### Known disease variants in the reads that were not called (report 0.63.0, release 0.71)

A variant can be visible in the reads and still be missing from the call list: too few reads for the caller, a call of low quality, or a position outside the
targets. The report now searches the aligned reads for exactly the known change at each of ClinVar's 338,119 pathogenic or likely pathogenic variants (at least one star, up to
50 bp). It lists a change that **at least 2 read pairs and 20 % of them** carry if no call covers these bases. These are hints: low confidence, no ACMG class,
to be confirmed (Sanger) before use. The plain-language summary says so. Code: [`unread.py`](tools/wes_clinical_report/unread.py); it needs the aligned reads and
`clinvar_sites.tsv.gz` of 0.71 (new columns with the alleles; an older table switches the search off).

An allele found on one strand only is **not** listed if at least 3 reads of the other strand cover the position without it. The report counts these.

The rule was committed before the results ([ROADMAP](ROADMAP.md), item 64) and chosen on HG003 and HG004. The strand rule was added later (below); the final rule
was then tested once on HG002 and HG005, run from their original FASTQ files with this release (51 of 51 jobs ok each). Real: coding variants of the GIAB truth set that the workflow
did not call. Absent: known disease alleles that the truth set does not have.

| Exome | Use | Real variants found, of those not called | Absent alleles listed, of about 300,000 | Time of a report, 0.70 / 0.71 | Peak memory, 0.70 / 0.71 |
|---|---|---|---|---|---|
| HG003 | tuning | 300 of 1,116 (26.9 %) | 0 | 33 / 45 s | 1.5 / 1.8 GB |
| HG004 | tuning | 317 of 1,213 (26.1 %) | 1 (*STRC*) | 32 / 45 s | 1.5 / 1.8 GB |
| **HG002** | **test, new** | **344 of 1,187 (29.0 %)** | **2** (*STRC*, *PRSS1*) | 43 / 55 s | 1.8 / 2.1 GB |
| **HG005** | **test, new** | **307 of 1,168 (26.3 %)** | **0** | 43 / 55 s | 1.8 / 2.1 GB |
| HG001 | seen before the strand rule | 277 of 1,108 (25.0 %) | 0 | 45 / 56 s | 1.9 / 2.1 GB |
| HG006 | seen before the strand rule | 297 of 1,088 (27.3 %) | 0 | 32 / 45 s | 1.5 / 1.8 GB |
| HG007 | seen before the strand rule | 314 of 1,151 (27.3 %) | 0 | 31 / 44 s | 1.5 / 1.8 GB |

| Condition | Result |
|---|---|
| New exomes: at least 20 % of the real variants found, on average at most 1 absent allele listed | **met, the second just**: 29.0 and 26.3 %; 2 and 0 (average 1.0) |
| Known disease variants deleted from the call list are listed, with the reads a separate count gives | 16 of 16 in seven public exomes |
| Rows the report had before, unchanged | 7 of 7 public and 12 of 12 laboratory exomes |
| At most 60 s and 0.5 GB more per report | public exomes: +12-13 s, +0.2-0.3 GB. **Laboratory exomes: time missed** (below) |
| No allele listed in more than 2 of the 12 laboratory exomes | met: none in more than one |

The three wrong hints lie in genes with a near-identical copy (*STRC* twice, *PRSS1*); the report says so next to them. HG007 also shows a *CFTR* change in 2 of 9 reads in a
run of seven T, outside the regions the truth set covers: probably a read error, and marked as such.

**Time on the laboratory exomes.** Their alignments (1-20 GB) are on a USB disk and the search has to read them. With 12 reports at once a report took 52-430 s (median 217 s; before 52 s).
On its own the search took 75 s for an alignment of 14 GB, 20 s once the file was in memory. The condition is missed there; the release was adopted all the same, because the
delay comes from that disk. Without `clinvar_sites.tsv.gz` the search does not run.

**The 12 laboratory exomes:** eleven have no such hint. L10, already marked as a poor sample (read 8 times on average), has 4, each from 2-4 reads.

**Changed after seeing results:**
- A read pair counts once, and an insertion or deletion counts if either mate shows it. At first 2 of 12 deleted variants, both insertions, were not listed.
- The strand rule. With the first rule everything above had passed, but the 12 laboratory exomes, all from different people, got 33 hints: one splice-site allele in 11 of them, another in 9,
  always in reads of one strand while the other strand did not show it. This is an artefact of the assay. The GIAB exomes, from another laboratory, did not show it. The strand rule costs 25 of 647 real
  variants found in the tuning exomes and 22 of 673 in the new ones.

**Limits.** Only the exact changes in ClinVar are searched; block replacements are not. An artefact on both strands would pass; the laboratory should look at any allele that returns in several people.
About three quarters of the variants the workflow misses stay missed.

### Age of the knowledge behind a report (report 0.64.0, release 0.72)

A classification is only as current as the files behind it, and files of different dates can contradict each other: a variant can be pathogenic in one ClinVar file and
uncertain in another. The report now reads the manifest of the knowledge release (`MANIFEST.tsv`), lists the date of every file, and **warns, also in the plain-language
summary**, if the ClinVar files are more than 14 days apart, if ClinVar is more than 90 days older than the report, or if a file is not the one the manifest names (line count).
No finding or class changes. Code: [`knowledge.py`](tools/wes_clinical_report/knowledge.py).

The release in use until now was such a mixture: its ClinVar VCF was of 2026-11-22, its other ClinVar tables of 2026-12-23 to 2026-12-30. Between the VCFs of 2026-11-22 and
2026-12-28, 3,906 variants became newly pathogenic or likely pathogenic.

The rule was committed before the results ([ROADMAP](ROADMAP.md), item 65).

| Exomes, same knowledge files | Findings unchanged, 0.71 / 0.72 | Mixed dates reported | Time of a report, 0.71 / 0.72 | Peak memory, 0.71 / 0.72 |
|---|---|---|---|---|
| HG001 | all | yes | 55.1 / 55.9 s | 1.5-2.0 GB in all seven, |
| HG002 | all | yes | 76.6 / 76.6 s | the same within 2 MB |
| HG003 | all | yes | 23.4 / 23.5 s | |
| HG004 | all | yes | 23.3 / 23.6 s | |
| HG005 | all | yes | 76.7 / 76.7 s | |
| HG006 | all | yes | 23.8 / 23.8 s | |
| HG007 | all | yes | 23.7 / 23.7 s | |
| 12 laboratory exomes | all, 12 of 12 | yes, 12 of 12 | not compared | not compared |

**A complete refresh** (`update.sh`) took 2 h 47 min and at most 3.9 GB; most of it is waiting for downloads. All ClinVar files are now of 2026-12-28. Reports with the old
files against reports with the new ones:

| Exomes | Warning, before / after | Findings changed | Traced to a changed knowledge record |
|---|---|---|---|
| 7 public | 7 / 0 | 8 | 6; **2 are a fault of the pipeline** (below) |
| 12 laboratory | 12 / 0 | 14; 10 of them one variant, already marked as a recurrent artefact of the laboratory, in a gene new in HPO | 14 of 14 |

| Condition | Result |
|---|---|
| Mixed release warns, complete refresh does not | met, 19 of 19 |
| Same knowledge: every finding unchanged | met, 19 of 19 |
| All ClinVar files within 14 days; every change traces to a knowledge record | dates met; **tracing missed** in one public exome (HG001, 2 changes) |
| At most 5 s and 0.1 GB more per report | met: at most +0.8 s, +2 MB |

**The missed condition.** A call file can hold the same allele twice, only one of the two records gets the gnomAD and ClinVar fields, and the report's result depended on which record came first;
annotating again swapped them (*VIPAS39*, HG001). The fault is older than this release and is fixed in 0.73 (next section). In reports made with 0.72 or older, "not in ClinVar" or "absent from
gnomAD" can be wrong for such an allele.

**A second old fault, fixed here.** Tracing also showed that the rules of ClinGen expert panels were missing for eight genes: *MLH1*, *MSH2*, *MSH6*, *PMS2*, *KCNQ1*, *VWF*,
*SERPINC1* and, since this refresh, *FOXG1*. The reader looked at the state of the panel's *next* version and dropped the released rules as soon as a new version was begun. The table now
covers 140 genes instead of 133, and `update.sh` warns when a gene loses its rules. Reports made with 0.71 or older judged variants in the first seven genes by the general ACMG rules:
run them again (`reanalyse.py`). The table above is of the corrected files.

**Changed after seeing results, not part of the rule.** Besides the panel rules, four refresh attempts stopped or were stopped before this one, and the live release was not touched by any of them:

- a date lookup ended the script; servers that refuse a connection now and then are asked again;
- Orphanet changed its file format on 2026-12-14 and the old reader found no rows in it. The reader knows both formats now, and a source without rows is an error;
- the ClinGen registry refuses Python's own download client, so it is read with `curl` like the other sources;
- a source that cannot be read no longer stops the update: its previous file stays, with a warning. ClinVar is the exception.

### One record per allele, with all its database fields (report 0.65.0, release 0.73)

When a site has two different long alleles that contain the same small change, the normalisation lists that change twice, once per chromosome copy (`1/0` and `0/1`). The report has long
counted the two as one homozygous variant. But `bcftools annotate` gives the database fields to **only one of the two records**, and the report kept the first one in the file. If that was
the record without fields, a common variant looked absent from gnomAD, and a variant that ClinVar knows looked unknown.

The report now takes the fields of each database from whichever record of the allele has them, also from a record that the sample does not carry (`0/0`), and reads the records of one position
in a fixed order. The workflow does not change, so stored variant files and reanalysis profit too. Code: `records_by_position()` in
[`wes_clinical_report.py`](tools/wes_clinical_report/wes_clinical_report.py).

The rule was committed before the code ([ROADMAP](ROADMAP.md), item 66). The truth is a separate annotation of the same alleles with one record each.

| Exome | Alleles listed twice | Alleles with a wrong or missing field, 0.72 / 0.73 | Findings changed | Time of the report, 0.72 / 0.73 | Peak memory, 0.72 / 0.73 |
|---|---:|---:|---:|---:|---:|
| HG001 | 209 | 22 / **0** | 1 | 57.3 / 57.2 s | 2,149 / 2,147 MB |
| HG002 | 220 | 20 / **0** | 0 | 80.7 / 80.6 s | 2,137 / 2,133 MB |
| HG003 | 208 | 0 / **0** | 0 | 25.6 / 25.6 s | 1,559 / 1,558 MB |
| HG004 | 220 | 1 / **0** | 0 | 25.0 / 24.7 s | 1,561 / 1,561 MB |
| HG005 | 223 | 17 / **0** | 0 | 79.0 / 78.9 s | 2,129 / 2,127 MB |
| HG006 | 219 | 1 / **0** | 0 | 25.3 / 25.2 s | 1,530 / 1,531 MB |
| HG007 | 224 | 0 / **0** | 0 | 25.0 / 25.0 s | 1,546 / 1,547 MB |

All 21 reports were timed while running side by side.

- **Any order.** With the records of every position reversed, the findings table is identical in 7 of 7 exomes.
- **Nothing else moves.** The other 53,827 to 55,385 alleles per exome keep every field, and no zygosity changes.
- **The one changed finding** (HG001): a variant in HLA-DRB1, a polymorphic gene that short reads read poorly, was listed as a rare candidate. Its gnomAD frequency was in the second record. It is no
  longer a candidate, and the genes ranked below it move up one place.
- **What was at stake elsewhere:** in HG004, a deletion that 14.7 % of gnomAD chromosomes carry and ClinVar calls benign had neither fact attached.
- **How often it strikes depends on the file's history.** The same exomes had 25 to 36 such alleles before their ClinVar fields were refreshed for these measurements, because re-annotation changes the
  order of the two records. That is how the fault was found: two findings of HG001 changed in item 65 although no knowledge about them had.
- **Correction.** The plan first said that alleles beside a `*` lose their fields. They do not, unless they are also listed twice.
- **A gap in the check, corrected after seeing results.** The first list of affected alleles left out those whose second record is `0/0`; HG004 and HG006 have one each. The check failed there although the
  report was right; the table is of the corrected check.

**The 12 laboratory exomes** were reported again in Galaxy with 0.73. Their DRAGEN call files list no allele twice (7,217 to 30,616 variants each), so the fault never touched them: 11 of 12 findings
tables are identical. In one, a note on a benign variant now names a different neighbour: two deletions at the same position fit the note equally well, and the fixed order picks the other one. No class
changes. The fault concerns exomes called with FreeBayes, as in this pipeline's FASTQ workflow. Run reports of such exomes made with 0.72 or older again (`reanalyse.py`).

| Condition | Result |
|---|---|
| Every field of a doubled or starred allele equals the clean annotation | met, 7 of 7 |
| Records of each position reversed: same findings | met, 7 of 7 |
| An allele listed once keeps its fields, zygosity and class | met, 7 of 7 |
| At most 1 s and 10 MB more per report | met: no measurable difference |

### Inheritance of genes known only from a group of diseases (report 0.66.0, release 0.74)

Orphanet gives inheritance per disease. Often that "disease" is a group with many genes, and several modes are listed. GenCC keeps **one** of them for each gene, dominant whenever dominant is listed. For 90 genes such an
entry was the only evidence, and the report called them dominant: one allele then seemed sufficient.

Measured on genes whose mode other submitters establish (Strong or Definitive, one mode):

| Orphanet lists for the disease | GenCC's "dominant" is right |
|---|---:|
| one mode | 1,121 of 1,188 (94 %) |
| several modes | 438 of 915 (48 %) |

An entry of the second kind no longer counts as evidence for one mode. A gene that has nothing else takes the modes of its ClinGen or G2P entries of limited validity, else those of its OMIM diseases in HPO, else the group's modes
that are possible on its chromosome. The report shows such a disease as "a group of diseases" with all its modes. Code: `gene_modes()` in [`wes_clinical_report.py`](tools/wes_clinical_report/wes_clinical_report.py); evaluation:
[`tests/inheritance_eval.py`](tests/inheritance_eval.py).

The rule was committed before the code ([ROADMAP](ROADMAP.md), item 67). The genes were split in two halves; the first chose between using HPO first (adopted) and the group's list alone, the second was used once:

| Held-out genes (1,553), only their Orphanet entries shown | 0.73 | 0.74 |
|---|---:|---:|
| Exactly the established mode | 1,296 | **1,469** |
| The established mode among others | 106 | 59 |
| **Established mode missing** | 149 | **25** |
| No mode | 2 | 0 |
| Dominant genes that lose "dominant" | – | 1 of 514 |

With everything known, 84 of 5,171 genes change: 27 from dominant to recessive, 25 from both to recessive, 17 from dominant to both, 7 from dominant to X-linked, 8 others.

| Exome | Variants that change | Time of the report, 0.73 / 0.74 | Peak memory, 0.73 / 0.74 |
|---|---:|---:|---:|
| HG001 | 1 | 64.3 / 64.2 s | 2,146 / 2,152 MB |
| HG002 | 0 | 85.1 / 85.8 s | 2,137 / 2,138 MB |
| HG003 | 1 | 27.4 / 27.3 s | 1,558 / 1,560 MB |
| HG004 | 0 | 31.9 / 31.9 s | 1,558 / 1,561 MB |
| HG005 | 1 | 85.5 / 85.6 s | 2,129 / 2,128 MB |
| HG006 | 0 | 32.2 / 32.2 s | 1,528 / 1,529 MB |
| HG007 | 2 | 32.9 / 33.1 s | 1,547 / 1,547 MB |

Times were taken with both versions running side by side, before the PVS1 correction below, which adds one set lookup; memory is of the final code. The five variants were read: AVIL (HG005 and HG007) and STK36 (HG007) are now judged as
recessive genes, so one allele is no longer enough; ANKS3 (HG003) is shown with both models; FAAP100 (HG001) loses a remark about BP1. No automated class changes. Genes ranked below AVIL or STK36 move by one place.

- **Changed after seeing results.** In the first version AVIL p.Arg94* became likely pathogenic, because PVS1 applies to recessive genes. The ClinGen decision tree for PVS1 assumes a Strong or Definitive gene-disease relationship
  (Abou Tayoun et al. 2018), and ClinGen rates AVIL's as limited. A mode taken from the fallback therefore gives no PVS1. This takes PVS1 from 8 genes that had it before, unless haploinsufficiency or LOEUF supports it. (Since 0.75 the next section's rule does this for all genes.)
- **Ranking test:** 2,883 simulated patients, each run with both versions: every disease gene keeps its rank (first in 91.4 % of the tuning and 92.7 % of the held-out half). The test shows no harm; it cannot show the gain, because
  its disease genes have established modes. Median 33 s and at most 2.1 GB per patient with both versions, 40 patients at a time.
- **Limit of the evidence.** Genes with an established mode are better described in HPO than the genes the rule is for, so the gain there may be smaller. The step with entries of limited validity could not be tested in this way.

**The 12 laboratory exomes** were reported again in Galaxy with 0.74. Nine findings tables are identical; in each of the other three, one variant changes, always a single allele that already did not fit the inheritance, in a gene the
rule touches. One goes from likely benign to uncertain, because the stricter frequency limit for dominant genes no longer applies. One loses PVS1 and stays uncertain: the price of the correction above, as the gene's
recessive disease is known but not established in these sources. No diagnostic finding or carrier result changes.

| Condition | Result |
|---|---|
| Held-out genes that lack their mode fall by at least half | met: 149 to 25 |
| At most 1 % of dominant genes lose "dominant" | met: 1 of 514 (0.2 %) |
| Public exomes: only rows of affected genes change (and ranks below them); time and memory within 2 % | met |
| Ranking not worse | met: identical |
| Laboratory exomes: every changed row traced to the rule | met: 3 rows in 3 exomes |

### PVS1 by the strength of the gene-disease evidence (report 0.67.0, release 0.75)

PVS1, the strongest code for a truncating variant, was given in full to every recessive, X-linked or LoF-intolerant gene, however weak the evidence for its disease. The ClinGen guidance (Abou Tayoun et al. 2018, Table 1) wants a
Strong or Definitive gene-disease relationship for the full strength, takes off one or two levels for a Moderate one, and gives no PVS1 without evidence that loss of function causes disease. ClinVar shows the same gradient. The table counts
the nonsense and frameshift variants it classifies (one star or more) in genes that got PVS1, but only those **near the end of the protein**, where nonsense-mediated decay is not expected, because that is what our ClinVar table
holds (`clinvar_truncation.tsv.gz`). Among all truncating variants the shares are probably higher:

| Best evidence for the gene's disease | Pathogenic | Benign | Share pathogenic |
|---|---:|---:|---:|
| Definitive | 20,026 | 209 | 99 % |
| Strong | 847 | 46 | 95 % |
| Moderate | 54 | 12 | 82 % |
| Orphanet entry only | 5 | 6 | 46 % |

| Evidence group (since 0.75) | Genes that could get PVS1 | PVS1 |
|---|---:|---|
| **Established**: Strong or Definitive in GenCC, ClinGen or G2P; ClinGen haploinsufficiency 3; ACMG SF; a ClinGen expert panel | 3,804 | as before |
| **Intermediate**: Moderate; haploinsufficiency 2; or an OMIM disease in HPO that nobody has classified as limited or worse | 546 | two levels lower |
| **Weak**: the other disease genes | 434 | not given |
| No disease entry at all | 2,173 | not given |

The report says beside the variant why PVS1 was lowered or left out. Code: `gene_evidence()` and `pvs1_by_evidence()` in [`wes_clinical_report.py`](tools/wes_clinical_report/wes_clinical_report.py).

The rule was committed before the code ([ROADMAP](ROADMAP.md), item 68). One level needs two known LoF variants **and** a mouse model; the data here has no mouse models, so two levels is the strict reading. One level was to be
used only if it ranked more disease genes first on the tuning half; it did not.

| Ranking test, disease gene first / among the first five | 0.74 | One level | **Two levels (0.75)** |
|---|---:|---:|---:|
| Tuning half (1,449 patients) | 1,324 / 1,416 | 1,322 / 1,416 | 1,322 / 1,416 |
| Held-out half (1,434 patients) | 1,329 / 1,377 | not looked at | 1,329 / 1,377 |
| Time for all 2,961 patients, 34 at a time | 3,160 s | 3,185 s | 3,187 s |
| Peak memory per patient | 2,177 MB | 2,180 MB | 2,181 MB |

Three tuning patients lose places (two from first to second, one from 8th to 12th); no held-out patient changes.

| Exome | Variants that change | Likely pathogenic → uncertain (automated class) | Time of the report, 0.74 / 0.75 | Peak memory, 0.74 / 0.75 |
|---|---:|---:|---:|---:|
| HG001 | 1 | 0 | 84.1 / 84.3 s | 2,149 / 2,151 MB |
| HG002 | 1 | 1 | 106.9 / 107.0 s | 2,137 / 2,136 MB |
| HG003 | 0 | 0 | 52.6 / 52.5 s | 1,559 / 1,560 MB |
| HG004 | 0 | 0 | 52.6 / 52.6 s | 1,562 / 1,562 MB |
| HG005 | 1 | 0 | 105.4 / 105.4 s | 2,125 / 2,133 MB |
| HG006 | 1 | 1 | 54.0 / 54.2 s | 1,531 / 1,527 MB |
| HG007 | 3 | 2 | 52.6 / 52.6 s | 1,548 / 1,548 MB |

Both versions ran side by side together with the test suite, so the times are for comparison only. Every change was read. The four class changes are single truncating alleles in ARHGEF28 (HG002), MYO1A (HG006), AK9 and CYP2D6
(HG007): none has an established disease, and none fitted the inheritance. For AVIL (HG005, HG007) only the reason is new.

- **What it costs.** Of the 6,055 truncating variants of the same table that ClinVar calls pathogenic with two stars or more, 8 (0.1 %) are in genes that lose strength, as are 88 of the 14,914 with one star and 37 of the 292 benign ones. A variant with a ClinVar
  class keeps that class in the report.
- **New disease genes** that nobody has curated yet get less: their truncating variants stay uncertain until GenCC, ClinGen or G2P classify the gene. Reanalysis (`reanalyse.py`) picks that up.
- **It replaces the restriction of 0.74**, which withheld PVS1 from genes known only from a disease group. That restriction also hid a BP1 remark on a missense variant in HG001, which is back: the one change that is not a truncating
  variant, so condition 2 is not met to the letter.
- **Not checked:** the guidance also asks for known LoF variants and their share among the gene's variants, which this rule leaves out.
- **Gene names with a hyphen** (NKX2-5, H1-4) were cut at the hyphen in the transcript models (`utr.py`). The report finds these models by transcript, so findings are hardly affected; the names are right after the next
  `update.sh --regions`.

**The 12 laboratory exomes** were reported again in Galaxy with 0.75. In each of them 1 to 6 variants change, 39 in all; no finding appears, disappears or changes its category. The automated class of 17 falls from likely pathogenic
to uncertain; the other 22 were uncertain and stay so. One truncating variant of a gene without an established disease is in all 12 exomes, so it is a property of the kit or the reference rather than of the patients; it no longer gets
points. Three of the 17 are variants that ClinVar calls pathogenic or likely pathogenic (two diagnostic findings in one exome, one carrier result in another), in a gene with a known OMIM disease that no curator has classified. They keep their
ClinVar class and their place in the report. Because of them the report now gives the reason beside the automated class of diagnostic and carrier findings too, which the first version did only for candidates.

| Condition | Result |
|---|---|
| Held-out half: at most 0.3 points fewer disease genes first or among the first five | met: no change |
| Public exomes: only truncating variants of affected genes change (and ranks) | met but for one remark (HG001) |
| Time and memory within 2 % | met |
| Laboratory exomes: every change traced | met: 39 variants, all traced |

## 8. Scope and limitations

Germline SNVs and short indels in the exome targets, and CNVs of several exons from read depth (section 7).
Not covered: CNVs of one or two exons (none of 24 GIAB deletions found at 100×; a scan for them was tested and not adopted, section 7), most structural variants (split and discordant
reads find about 1 in 7 of those near the exons, section 4u), most mobile-element insertions (about 2 in 5 of those near the exons found, section 4v), CNV breakpoints, CNVs in segmental duplications (marked low confidence), large mtDNA deletions and repeat
expansions. mtDNA variants come from the off-target reads: heteroplasmy below about 25 % is not detectable in
low-coverage exomes (median 11-14× in one GIAB batch), and NUMT reads can mimic low heteroplasmy (the mixture check
flags it). MITOMAP refuses automated downloads, so mtDNA classifications come from ClinVar and gnomAD only. dbNSFP
(BayesDel, CADD, MetaRNN and others) needs a registration with an institutional address and is not used; REVEL,
AlphaMissense and CADD (fallback for missense SNVs without the others) are the missense predictors. VCEP frequency cut-offs are read from the panels' free text and the
panels' gene-specific rules that need case or functional data are not applied. Gains and losses of whole chromosomes and arms are found from about 20 % of the cells (simulations, section 7); a whole-arm change looks like a large CNV, balanced rearrangements and triploidy are not seen, and every call needs a karyotype or chromosomal microarray. CNV calls need ≥ 3 other samples of the same kit; with a small or mixed-batch panel they miss small
events, and relatives in the same run share their inherited CNVs. The automated ACMG/AMP class uses only the evidence a VCF supports (no functional, segregation, case-count or
literature evidence) and is a draft for review, and the HPO ranking depends on the terms given. Trio analysis needs the parents' calls on the same reference and
works on the variants the proband's caller found; de novo status at repeats, segmental duplications and other
loci where calls are written differently stays *possibly de novo*, and a parent's low-level mosaicism (a single
alt read among ≥ 15) is read as reference. UPD detection needs both parents; heterodisomic segments shorter than
~30 Mb are usually missed, and a deletion of one parent's copy looks like isodisomy unless CNV calls are given. The comparison with a previous report sees only what that report listed: a variant called but not listed before shows as new without its earlier state. The ClinVar release is known only when the *Knowledge release* input is given: the annotated VCF does not record it. HLA typing from an exome resolves G groups
(two-field alleles that differ in the antigen-recognition exons), not three- or four-field alleles, null alleles
caused outside these exons, or new alleles; HLA-DQA1 was the least reliable gene in the GIAB exomes (section 7), and
an HLA-B\*57:01 or HLA-B\*15:02 result should be confirmed by a clinical HLA test before a drug decision.
Panel suggestions rank panels by their best-matching gene (ties by the sum) and depend on the HPO terms given; they were measured on
simulated patients only, and the PanelApp snapshot is as current as the last update. The gene ranking was validated on published patients, whose terms are often more complete than a referral's;
it ranks only genes with a reported variant, so a cause the exome misses (section 8) cannot appear. The plain-language summary is fixed wording from
rules; it states what the report found, not a clinical interpretation, and lists at most five candidates, de novo
or mosaic variants by name (the rest are counted). Runs of homozygosity from an exome do not show parental
relatedness unless the total is well above the GIAB range (6–187 Mb). Repeat expansions: 19 repeats are screened from an exome and 20 only sized; FMR1, C9orf72, FXN, RFC1 and 45 others are
not assessable, long expansions are underestimated, and every possible expansion needs a targeted test.
Confirmation primers (section 4w) are checked against GRCh38 only, with up to 3 mismatches and no gaps: about 1 in 60
chosen pairs still has a second product of 0.6-3.5 kb that BLAST finds (section 7); SNPs rarer than 1 %, gnomAD sites
outside the exome extract and structural variants under a primer are not avoided, and every pair needs laboratory
validation before clinical use.
Blood groups (section 4x) are predicted from the DNA, not typed serologically: M/N and P1/P2 cannot be read from
an exome; Rh C/c is counted from read depth and depends on the RHD copies, which are undercounted in some African
RHD variants; RHD-RHCE hybrid alleles and new alleles are not recognised; RHD c.1136 (DAU0) has no reads in
most exomes, so RhD variants of the DAU family stay possible ("also fits"); ABO needs reads over exon 7. Every
result needs a blood bank typing before a transfusion or pregnancy decision.
Contamination is estimated against gnomAD's global allele frequencies: a contaminant of a population far from
the sample's, or contamination by a relative, is under- or misestimated; kinship needs the other samples'
fingerprints. SMN1 copies need a kit reference and at least 100 reads at exon 7 (an exome at about 45x, like the GIAB IDT exomes, has fewer): otherwise only a complete absence of SMN1 is reported, and a '2+0' silent carrier looks like two copies. Alpha-globin genes need a kit reference and at least 600 reads over the HBA exons. STRC copies need a kit reference of at least 20 exomes; a deletion on one chromosome together with an extra gene-like copy on the other looks like two copies, and STRC point variants come only from the variant calls. On the older 1000 Genomes exomes, 87 % of the deletion carriers were found; the rest were counted as four genes. Cis and trans two-gene deletions are told apart only when HBQ1 is clearly deleted. Point variants and HS-40 deletions are not seen. Tissue expression is GTEx's adult tissues: a gene expressed only during development or in a tissue GTEx does not sample (eye, inner ear, cartilage) shows as low without being excluded. Literature links are text-mined (PubTator3): articles without an rsID or with an unusual variant name are missed,
and a mention is not evidence of pathogenicity. CYP2D6 copy number needs a kit reference of the laboratory's own exomes; it was validated on older 1000 Genomes
exomes of several kits, misses about 20 % of duplications and does not see *36-type conversions or star alleles
defined by small variants. Mosaic variants are found reliably only from about 10–20 %
allele fraction at exome depth (SNVs in the coding exons only: small insertions and deletions were tested and not adopted, item 38; the panel of normals has three GIAB exomes plus, where built, the laboratory's own exomes of the kit; the
effect is worked out on the MANE Select transcript only); every call needs orthogonal confirmation. KIR typing gives gene content,
not copy number; KIR2DL5A and KIR2DL5B are the genes most often called present
wrongly (paralogues), and three-digit KIR alleles were not validated. Haplogroups from an exome are often less resolved than from a genome (the Y call in 63 of 104
1000 Genomes exomes, the mtDNA call in 13 of 99); with less than 40 % of the mtDNA covered the mtDNA haplogroup is low
confidence and can be wrong (3 of 15 such samples). Haplogroups describe one maternal and one paternal line, not
ancestry. The reports support expert review; they are not a diagnosis. This is a research workflow,
not a validated clinical pipeline.
