# Components of the WES workflows

Everything the two workflows use: programs, Galaxy tools, reference and knowledge data, and the analyses built on
them. What comes next is in [`ROADMAP.md`](ROADMAP.md). Update this file with every release. `install.sh` installs all of it (column *Stage*: the `install.sh` stage
that provides it); README section 1 explains the stages, section 2 the workflow inputs, section 7 the validation.

Release 0.67 (2026-12-29). GRCh38 throughout, Ensembl chromosome names (`1`, `MT`) unless a file says otherwise.

## 1. Analyses, by release

| Release | Date | Added | Validation (README section 7) |
|---|---|---|---|
| FASTQ v1 / VCF v2 | 2026-11-07 | QC (FastQC, fastp, MultiQC), BWA-MEM alignment, duplicate marking, FreeBayes calling, normalisation, SnpEff annotation, ClinVar and gnomAD frequencies, filtering, coverage (mosdepth, HS metrics) | HG001 end-to-end run |
| report 0.1 | 2026-11-16 | Clinical interpretation report (HTML + findings TSV), runs of homozygosity, complex-allele atomisation | Clinical report on HG001 |
| report 0.2 | 2026-11-16 | gnomAD v4.1 joint frequencies (FAF95, grpmax), ACMG secondary findings v3.3 | |
| report 0.3 | 2026-11-17 | Recurrent-artefact list of the laboratory | |
| report 0.4 | 2026-11-17 | AlphaMissense, SpliceAI (local tool `spliceai_score`), PharmCAT (local tool `pharmcat_pgx`), GenCC new export | Recent GIAB exomes |
| report 0.5 | 2026-11-18 | ClinGen dosage, ClinVar residue evidence (PS1/PM5), HPO disease match, read-backed phase | |
| release 0.6 | 2026-11-19 | Trio analysis: de novo, parental origin, compound heterozygotes, parentage | GIAB trios |
| release 0.7 | 2026-11-19 | Exome CNV calling (local tool `wes_cnv`) and CNV interpretation (ACMG/ClinGen CNV points); `install.sh` | GIAB IDT exomes |
| report 0.8 | 2026-11-20 | Automated ACMG/AMP classification | ClinVar ≥ 2 stars (30,000 variants) |
| report 0.9 | 2026-11-20 | Uniparental disomy and parent of origin from trios | GIAB trios |
| report 0.10 | 2026-11-20 | Reanalysis: changes since a previous report | GIAB exomes |
| release 0.11 | 2026-11-20 | MANE naming, curated gene-disease table, ClinGen VCEP rules and Evidence Repository, REVEL, MaveDB PS3/BS3, Collins dosage, gnomAD exome CNVs, UniProt features, provenance; mitochondrial DNA (local tool `wes_mito`) | Knowledge sources; mtDNA |
| release 0.12 | 2026-11-21 | gnomAD exome coverage gates PM2; pext next to loss-of-function variants | Coverage and pext |
| release 0.13 | 2026-11-21 | Couple carrier screening (local tool `wes_couple`), carrier gene table; sex check in the report | Couple screening |
| release 0.14 | 2026-11-21 | HLA typing (local tool `wes_hla`, T1K): class I/II alleles, CPIC HLA pharmacogenomics through PharmCAT outside calls, HLA disease associations | HLA typing |
| release 0.75 | 2026-12-31 | PVS1 by the strength of the gene-disease evidence (report 0.67.0; no new file or program) | PVS1 by the strength of the gene-disease evidence |
| release 0.74 | 2026-12-31 | A disease group's inheritance no longer makes a gene dominant (report 0.66.0; no new file or program) | Inheritance of genes known only from a group of diseases |
| release 0.73 | 2026-12-31 | An allele listed twice by the normalisation is one variant with all its database fields, whatever the order of the records (report 0.65.0; no new file or program) | One record per allele, with all its database fields |
| release 0.72 | 2026-12-30 | Age of the knowledge behind a report (report 0.64.0, `knowledge.py`; new input `MANIFEST.tsv`, which now has the number of lines and ClinVar's date); `update.sh` keeps all ClinVar files together and refuses shrunken files; Orphanet's new file format; ClinGen panel rules of eight genes restored | Age of the knowledge behind a report |
| release 0.71 | 2026-12-30 | Known disease variants the reads show but the call list lacks (report 0.63.0, `unread.py`; `clinvar_sites.tsv.gz` has two new columns, ref and alt: rebuild it) | Known disease variants in the reads that were not called |
| release 0.70 | 2026-12-30 | Known disease variants at positions the exome could not read (report 0.62.0, `unread.py`; new input `clinvar_sites.tsv.gz`) | Known disease variants the exome could not read |
| release 0.69 | 2026-12-30 | The other copy of a gene with one pathogenic recessive allele: other rare variants and unread bases (report 0.61.0; no new data or program) | The other copy of a recessive gene |
| release 0.68 | 2026-12-29 | Reanalysis of reported exomes with a new knowledge release (`reanalyse.py`, BioBlend; no new data or program); report 0.60.0 names the changes in the plain-language summary | Reanalysis with a new knowledge release |
| release 0.67 | 2026-12-29 | The disease a finding is named after: ClinVar's conditions ranked by GenCC validity and ClinGen curation (report 0.59.0, `conditions.py`; the workflow also copies `CLNDISDB`); wording on homozygotes in gnomAD | The disease a finding is named after |
| release 0.66 | 2026-12-26 | Start-loss variants: ClinVar's other changes of the same start codon shown, no PVS1 where one is benign (report 0.58.0; `clinvar_truncation.tsv.gz` also lists start codons) | Changes of the start codon |
| release 0.65 | 2026-12-26 | Truncations near the end of a gene are judged by ClinVar's truncations of the same protein end (report 0.57.0, `truncation.py`; new input `clinvar_truncation.tsv.gz`) | Truncations near the end of a gene |
| release 0.64 | 2026-12-26 | Every reference table names genes as the annotation does (`data/harmonise_symbols.py`, run by `install.sh data`): diseases, dosage, panels and carrier rates of renamed genes are found; no tool changed | One name per gene |
| release 0.63 | 2026-12-26 | The couple screen counts ClinVar conflicts that lean pathogenic as alleles to confirm (`wes_couple` 0.4.0) | ClinVar conflicts in the couple screen |
| release 0.62 | 2026-12-26 | ClinVar conflicts where most laboratories say pathogenic: own review table and summary line (report 0.56.0, `wes_primers` 0.1.1) | ClinVar conflicts where most laboratories say pathogenic |
| release 0.61 | 2026-12-25 | Variants in exons that only the MANE Plus Clinical transcript has are named and classified on it (report 0.55.0); the annotation-logic test runs with every release | Exons that only the MANE Plus Clinical transcript has |
| release 0.60 | 2026-12-25 | BP1 in genes where missense variants rarely cause disease: tested, not adopted, shown as a note (report 0.54.0) | BP1 where missense variants rarely cause disease |
| release 0.59 | 2026-12-25 | PM5 at Strong where at least two other changes of the residue are pathogenic (report 0.53.0) | PM5 at Strong with two pathogenic changes |
| release 0.58 | 2026-12-24 | PM1 at Moderate in ClinVar missense hotspots (report 0.52.0); BP7 on top of BP4 tested, not adopted | PM1 at Moderate in missense hotspots |
| release 0.57 | 2026-12-23 | PP2 only in genes where missense variants are a common cause of disease, from the ClinVar residue table (report 0.51.0) | PP2 only where missense variants cause disease |
| release 0.56 | 2026-12-23 | PM4 for in-frame insertions and deletions only where AlphaMissense says the protein does not tolerate change (report 0.50.0, `inframe.py`); new input `am_residues.tsv.gz` | In-frame insertions and deletions |
| release 0.55 | 2026-12-23 | PS1 for splicing (ClinGen, Walker et al. 2023) tested and not adopted; the report (0.49.0, `splice_ps1.py`) names a known pathogenic variant with the same predicted effect at the same splice site, not scored; new input `clinvar_splice.tsv.gz` | Known pathogenic variants at the same splice site |
| release 0.54 | 2026-12-23 | PVS1 at canonical splice sites tested against the ClinGen SVI decision tree and left at Very strong; the report (0.48.0, `effect.py`) predicts what skipping the neighbouring exon does and shows it, not scored | PVS1 strength at canonical splice sites |
| release 0.53 | 2026-12-20 | Mosaic insertions and deletions tested: the report (0.47.0, `effect.py`) names the effect of an indel (frameshift, in-frame, splice site; validated against SnpEff); `wes_mosaic` 0.4.0 `--indels` finds indels up to 20 bp but was not adopted (off by default) | Mosaic insertions and deletions |
| release 0.52 | 2026-12-20 | What a mosaic variant does: `wes_mosaic` 0.3.0 adds ClinVar and the missense scores of each call; the report (0.46.0, `effect.py`) works out its effect on the MANE Select transcript and ranks ClinVar-pathogenic and loss-of-function calls first; the transcript models gain the coding end (`data/build_utr_models.py`). How far a CNV can reach tested, not adopted (`wes_cnv` 0.5.0 `--extent`, off by default) | What a mosaic variant does; How far a CNV can reach |
| release 0.51 | 2026-12-19 | Chromosome arms and the mosaic fraction: the median ratio per chromosome arm (GRCh38 centromeres from UCSC's cytoband table, built into the tool), arm changes and the share of cells a change implies, bounds set on simulations and raised in noisy exomes (`wes_cnv` 0.4.0, report 0.45.0). Noisy sites for any caller tested, not adopted (`NOISY_RULE` options in `data/build_artefact_list.sh`, with `data/noisy_repeat_filter.py`); the builder drops the `*` alleles atomising leaves | Chromosome arms and the mosaic fraction; Noisy sites for any caller |
| release 0.50 | 2026-12-19 | Laboratory references from FASTQ runs, as an option: `run_dragen.py --from-fastq` builds the kit references, CNV panel, mosaic panel of normals and artefact list from `run_fastq.py` runs, `run_fastq.py --panel-dir` uses them; tested, not adopted (a noisy MSH2 site missed, four high-confidence CNVs lost), so FASTQ runs keep the DRAGEN-based references; all 12 exomes of run 261008 run from FASTQ | Laboratory references from FASTQ runs |
| release 0.49 | 2026-12-15 | Start signals before the protein: 5′UTR variants that create or remove an upstream ATG reading into the protein's start (`utr.py` of `wes_clinical_report`, 0.44.0; new input `utr_models.tsv.gz`) | Start signals before the protein |
| release 0.48 | 2026-12-14 | Changes read together: two changes of one codon, or two indels that restore the frame, on the same chromosome copy (`codon.py` of `wes_clinical_report`, 0.43.0) | Changes read together |
| release 0.47 | 2026-12-14 | Ancestry-aware carrier risks: carrier frequency per gnomAD group for every recessive gene (`data/build_group_freq.sh`, column `group_carrier_freq`), read by the couple screen (0.3.0) for the untested partner and by the report (0.42.0) for the chance that a partner carries | Ancestry-aware carrier risks |
| release 0.46 | 2026-12-14 | Biological traits that a few variants decide, and the changes blood gathers with age (local tool `wes_traits`), report 0.41.0 | Section 8 and the plain-language summary |
| release 0.45 | 2026-12-12 | Genetic ancestry: closest gnomAD v4.1 group and shares from the reads (local tool `wes_ancestry`), report 0.40.0; masked reference for the FASTQ workflow (`data/mask_reference.py`, `install.sh data`): the second copies of the pseudoautosomal regions and of GRCh38's false duplications as N, which gives back CBS, CRYAA, U2AF1, SHOX, CRLF2 and their neighbours; one command for a run from its FASTQ files (`run_fastq.py`) | Genetic ancestry; the FASTQ workflow's reference |
| release 0.44 | 2026-12-09 | Rh C/c from read depth: the RHD-like share of the exon 2 reads of RHD and RHCE with the RHD copies gives the C alleles (`wes_bloodgroup` 0.2.0; a c-negative note for pregnancy); report 0.39.1 | Rh C/c from read depth |
| release 0.43 | 2026-12-09 | Blood groups: ABO, RhD (the RHD gene deletion from read depth), Rh E/e, Kell, Duffy, Kidd, S/s and the other ISBT systems with exonic alleles predicted from the reads, with transfusion and pregnancy notes in the report and the plain-language summary (local tool `wes_bloodgroup`, ISBT allele tables from bloodAGENT; Rh C/c, M/N and P1/P2 named as not assessable); report 0.39.0; `run_dragen.py` runs it and collects the table | Blood groups |
| release 0.42 | 2026-12-09 | Confirmation primers: a Sanger primer pair for every variant the report asks to confirm (local tool `wes_primers`: Primer3, whole-genome specificity with BWA and Primer-BLAST's mismatch rule, common gnomAD SNPs, the sample's own variants and genome-wide repeats kept out of the primers; variants no unique pair reaches named with the method to use); `install.sh bwa-index` registers the reference's BWA index in Galaxy; `run_dragen.py` collects the primer table and sheet | Confirmation primers |
| release 0.41 | 2026-12-09 | Report wording and noisy sites: the artefact list (`data/build_artefact_list.sh`) also holds noisy sites (`<NOISY>`: short stretches where many of the laboratory's samples carry different low-quality calls, e.g. MSH2's poly(A)); report 0.38.0 marks a rare call there as a recurrent artefact and moves an ACMG secondary finding there to review; a gene's minority inheritance mode (one weak GenCC submission against Definitive or Strong ones) is no longer used, so NARS2 and SELENON are recessive in the CNV notes; X-linked genes are no longer treated as dominant (G6PD), with a G6PD activity note for heterozygous women; `run_dragen.py` rebuilds outdated artefact lists and re-uploads changed panels | Report wording and noisy sites (GIAB leave-one-out, run 261008 against 0.40) |
| release 0.40 | 2026-12-08 | Repeat call guard: `wes_repeats` 0.2.0 with a kit reference (`--build-reference`), so that a screened repeat where the kit's own exomes carry reads beyond the normal size is reported as kit background instead of classified (ARX in the laboratory's DRAGEN exomes); `run_dragen.py` builds it per sample (leave-one-out) and runs `wes_repeats` with it; report 0.37.0 shows it and names it in the limitations | Repeat call guard (12 laboratory exomes, GIAB exomes, simulated expansions) |
| release 0.39 | 2026-12-08 | One command for a whole DRAGEN sequencing run (`run_dragen.py`): renamed VCFs, linked BAMs, the read-based tools, leave-one-out laboratory references (kit references, SV and MEI kits, CNV panel, mosaic panel of normals, artefact list), the VCF workflow with every input, reports collected; re-runnable from its state file | One command for a DRAGEN run (run 261008 against the hand-run release 0.37) |
| release 0.38 | 2026-12-07 | Read-based tools on DRAGEN BAMs as they are (chr names, 3,366 contigs, duplicates marked): `wes_mito` 0.2.1 (mitochondrial sequence written under the BAM's name; samtools stderr no longer a pipe, which hung on chrM BAMs); mosdepth with chr-named BEDs; Manta with the 1000 Genomes hs38DH reference; all other tools checked unchanged on a laboratory exome | Mitochondrial DNA; every read-based analysis |
| release 0.37 | 2026-12-07 | Mosaic panel of normals for the laboratory's kit: sites with candidates in >= 2 of its 11 unrelated Twist Exome 2.5 exomes plus the GIAB panel (50,025 sites); `wes_mosaic` 0.2.0 reads BAMs with `chr` names (DRAGEN) directly and keeps OpenBLAS to one thread | Mosaic variants |
| release 0.36 | 2026-12-06 | Mobile-element insertions (Alu, LINE-1, SVA, HERV-K) in or next to coding exons from clipped reads and their mates, named by Dfam 4.0 consensus k-mers (local tool `wes_mei`: genes, gnomAD-SV v4.1 INS:ME frequency, optional kit reference); report 0.36.0 | Mobile-element insertions |
| release 0.35.2 | 2026-12-06 | Report 0.35.0: low-confidence calls count their probability times 0.3 in the gene ranking (a homopolymer artefact was ranked first in 4 of 12 laboratory exomes); a ClinVar P/LP carrier allele with a second allele in the same recessive gene that only the automated rules rate P/LP is reported for review as possibly two disease-causing alleles, not as carrier status | Published patients held out (1,434): first 92.0 % → 92.1 %; 12 laboratory exomes |
| release 0.35.1 | 2026-12-05 | Fixes found on the first laboratory run: runs of homozygosity on autosomes 1-22 only (bcftools roh 1.24 crashed on male VCFs with haploid chrX/chrY genotypes, as DRAGEN 4.2 writes them, so the report of every such male sample stopped); the report names the VCF's sample, not the workflow's dataset label, and the SMN1 screening sentence reads "SMN1 2 copies; SMN2 1 copies" instead of "2 copies; SMN2 1 copies of SMN1" (report 0.34.1); `wes_identity` 0.1.1 estimates nothing from fewer than 500 sites (a 6× exome was called contaminated from 7) | 12 laboratory exomes (Twist Exome 2.5, DRAGEN 4.2.11): the 6 male samples failed before, pass after |
| release 0.35 | 2026-12-05 | CNVs of one or two exons tested and not adopted: `wes_cnv` 0.3.0 adds a 1-2-target scan and a matched reference set as command-line research options (defaults unchanged); report 0.34.0 states the measured limit | CNVs of one or two exons |
| release 0.34 | 2026-12-04 | Structural variants from split and discordant reads: Manta 1.6.0 in exome mode (local tool `wes_manta`), filtered and annotated near the targets (local tool `wes_sv`: genes and coding exons, gnomAD-SV v4.1 frequency, tandem repeats, segmental duplications, retrocopies, optional kit reference); report 0.33.0 | Structural variants |
| release 0.33 | 2026-12-04 | NCF1 c.75_76delGT read together with the pseudogenes NCF1B and NCF1C (local tool `wes_ncf1`): NCF1 copies with the GT, chronic granulomatous disease and carrier status, against a kit reference; report 0.32.0 | NCF1 c.75_76delGT |
| release 0.32 | 2026-12-04 | STRC and CATSPER2 gene copies read together with the pseudogene STRCP1 (local tool `wes_strc`): hearing loss DFNB16 and deafness-infertility deletions, carrier status, against a kit reference; report 0.31.0 | STRC copy number |
| release 0.31 | 2026-12-03 | PMS2 exons 11-15 read together with PMS2CL (local tool `wes_pms2`): pooled variants with ClinVar and exon losses against a kit reference, in the secondary findings; report 0.30.0 | PMS2 exons 11-15 |
| release 0.30 | 2026-12-02 | CYP21A2 and GBA1 disease alleles copied from their pseudogenes (local tool `wes_paralog`): gene conversions and fusions, against a kit reference; report 0.29.0 | CYP21A2 and GBA1 pseudogene alleles |
| release 0.29 | 2026-12-02 | Couple screen 0.2.0 (`wes_couple`): spinal muscular atrophy and alpha-thalassaemia couple risks from the SMN1 and alpha-globin gene counts; BAM tools (+galaxy1) use the `.bai` beside a BAM linked from the read-only sequencing disk when Galaxy holds no index | Couple screening; Sequencing runs on the data disk |
| release 0.28 | 2026-12-02 | Alpha-globin gene copies (local tool `wes_hba`): alpha-thalassaemia deletions and carrier status, against a kit reference | Alpha-globin gene copies |
| release 0.27 | 2026-11-30 | SMN1/SMN2 copy number (local tool `wes_smn`): spinal muscular atrophy and SMA carrier status, against a kit reference | SMN1 and SMN2 copy number |
| release 0.26 | 2026-11-29 | Tissue expression of the ranked genes in the organs of the patient's phenotype (GTEx v10 medians, HPO organ systems); shown, not scored | Tissue expression |
| release 0.25 | 2026-11-29 | Repeat expansions (local tool `wes_repeats`, ExpansionHunter 5): 19 disease repeats screened, 20 sized, the rest named as not assessable | Repeat expansions |
| release 0.24 | 2026-11-29 | Sample identity and contamination (local tool `wes_identity`): DNA contamination, genotype fingerprint, kinship with the laboratory's other samples | Sample identity |
| release 0.23 | 2026-11-29 | Literature offline: articles per reported variant and per ranked gene, with the gene's literature diseases, from PubTator3 bulk files | Literature |
| release 0.22 | 2026-11-29 | CYP2D6 copy number (local tool `wes_cyp2d6`): deletion *5, duplications, *68 hybrid, against a kit reference; report pharmacogenomics section | CYP2D6 copy number |
| release 0.21 | 2026-11-28 | One ranked list of candidate genes from the variant evidence and the phenotype; genes with an HPO (OMIM/Orphanet) disease count as disease genes | Ranked candidate genes |
| release 0.20 | 2026-11-28 | Plain-language summary of every finding (report section 14 and a text output), with confidence and the confirmation needed | Plain-language summary |
| release 0.19 | 2026-11-28 | Mosaic SNVs (local tool `wes_mosaic`): 1–25 % allele fraction in the coding exons, panel of normals (`data/build_mosaic_pon.py`), report section | Mosaic variants |
| release 0.18 | 2026-11-28 | CADD v1.7 scores (coding exons ± 50 bp) shown for every variant; missense PP3/BP4 from CADD where REVEL and AlphaMissense have no score | CADD |
| release 0.17 | 2026-11-22 | Gene panels from a local PanelApp snapshot (Genomics England, Australia): panels applied by test code or id, findings flagged or restricted, green-gene coverage, panels suggested from HPO terms; scheduled data update (`update.sh`) | Gene panels |
| release 0.16 | 2026-11-21 | KIR typing (local tool `wes_kir`, T1K): KIR gene content, A/B genotype, B-content group, KIR-HLA ligand pairs; `wes_hla` 0.2.0 gives each HLA-A/B/C allele's KIR ligand group (and reads the exons 1-based: one fix to the G groups) | KIR genes |
| release 0.15 | 2026-11-21 | mtDNA haplogroup (`wes_mito` 0.2.0, HaploGrep3) and Y-chromosome haplogroup (local tool `wes_yhaplo`, Yleaf) as maternal/paternal lineages in the report, with a Y-versus-sex check | Haplogroups |

## 2. Programs on the host

Used by the data scripts (`data/`), not by Galaxy jobs (those get their own Conda environments).

| Program | Version (tested) | Licence | Stage |
|---|---|---|---|
| bcftools, samtools, tabix/bgzip (htslib) | 1.21 (apt) | MIT/Expat | `system` (apt, or Conda with `--conda`) |
| bedtools | 2.31.1 | MIT | `system` |
| curl, gawk, python3 (+ venv) | distribution | various | `system` |
| Ephemeris, BioBlend (Python; BioBlend also runs `run_dragen.py` and `reanalyse.py`) | 0.10.11, 1.9.0 | AFL-3.0, MIT | `venv` (`~/wes-venv`) |
| minimap2 (the kit-reference builders of `wes_pms2`, `wes_strc` and `wes_ncf1` that `run_dragen.py` runs; to rebuild `tools/wes_paralog/data`, `tools/wes_pms2/data`, `tools/wes_strc/data` and `tools/wes_ncf1/data` and the validation truth) | 2.27 (apt) | MIT | `system` (since 0.39); the Galaxy tools themselves use minimap2 2.28 from bioconda, installed by Galaxy with the tool |
| ExpansionHunter (the repeat kit references `run_dragen.py` builds; the Galaxy tool `wes_repeats` gets its own from bioconda) | 5.0.0 | Apache-2.0 | `system --conda` (no apt package; or `run_dragen.py --expansionhunter` with Galaxy's environment of `wes_repeats`) |
| BWA (the indexes `install.sh bwa-index` builds for `wes_primers` and `run_fastq.py`) | 0.7.19 (Conda; the galaxy host has no bwa on the PATH, its index was already registered) | GPL-3.0 | `system` (since 0.42) |
| BLAST+ (only to validate `wes_primers`: `tests/primers_eval.py`) | 2.16.0 (apt) | public domain | not installed by `install.sh` |
| gxformat2 (Python, only to rebuild the `.ga` files with `build.py`) | 0.29.2 | AFL-3.0 | a throwaway venv |

## 3. Galaxy tools

Tool Shed repositories (`tools.yml`, stage `tools`; latest installable revisions):

| Tool | Licence | Used for |
|---|---|---|
| FastQC (devteam), fastp (iuc), MultiQC (iuc) | GPL-3.0, MIT, GPL-3.0 | read QC and the QC report |
| BWA (devteam), Picard (devteam), samtools stats / faidx | GPL-3.0, MIT, MIT | alignment, duplicates, HS metrics, statistics |
| mosdepth (iuc) | MIT | per-target and per-exon coverage, CNV depth |
| FreeBayes (devteam) | MIT | variant calling |
| bcftools norm / filter / annotate / stats / roh / view, bedtools (iuc) | MIT | normalisation, annotation, filtering, ROH, regions |
| SnpEff, SnpSift (iuc) | MIT | consequences and HGVS; prioritisation filter |

Local tools (`tools/`, stage `local-tools`; Galaxy installs their Conda requirements):

| Tool | Version | Conda requirements | Licence of the main dependency | Added |
|---|---|---|---|---|
| `wes_clinical_report` | 0.67.0 | python 3.12, samtools 1.22 | this repository | 0.1 |
| `spliceai_score` | 1.3.1 | spliceai 1.3.1, numpy 1.26.4, setuptools 80.9, bcftools 1.24 | SpliceAI: GPL-3.0 | 0.4 |
| `pharmcat_pgx` | 3.4.0+galaxy1 | pharmcat3 3.4.0 | MPL-2.0 (guidelines: CPIC CC0, DPWG, FDA via ClinPGx) | 0.4 |
| `wes_cnv` | 0.5.0 | python 3.12, numpy 2.2.6, samtools 1.22 | this repository | 0.7 |
| `wes_mito` | 0.2.1 | python 3.12, samtools 1.22, haplogrep3 3.2.2 | HaploGrep3: MIT | 0.11 (haplogroup 0.15, DRAGEN BAMs 0.38) |
| `wes_couple` | 0.4.0 | python 3.12 | this repository | 0.13 (0.2.0: 0.29, 0.3.0: 0.47) |
| `wes_hla` | 0.2.0 | t1k 1.0.10, samtools 1.22, python 3.12 | T1K: MIT | 0.14 (KIR ligands 0.16) |
| `wes_yhaplo` | 0.1.0 | yleaf 4.1.7, samtools 1.22, python 3.12 | Yleaf: GPL-3.0 | 0.15 |
| `wes_kir` | 0.1.0 | t1k 1.0.10, samtools 1.22, python 3.12 | T1K: MIT | 0.16 |
| `wes_mosaic` | 0.4.0 | bcftools 1.22, samtools 1.22, python 3.12 | this repository | 0.37 |
| `wes_repeats` | 0.2.0 | expansionhunter 5.0.0, samtools 1.22, python 3.12 | ExpansionHunter: Apache-2.0; repeats from gnomAD v3.1.3 (CC0), ranges from STRchive (MIT), `data/build_repeat_loci.py`; kit reference from the laboratory's exomes | 0.25, 0.40 |
| `wes_identity` | 0.1.1 | samtools 1.22, python 3.12 | this repository; sites from gnomAD v4.1 (CC0) | 0.24 |
| `wes_cyp2d6` | 0.1.0 | samtools 1.22, python 3.12 | this repository; paralogous sites from Cyrius v1.1.1 (Apache-2.0) | 0.22 |
| `wes_smn` | 0.2.0 | samtools 1.22, python 3.12 | this repository; SMN1/SMN2 sites from SMNCopyNumberCaller (Apache-2.0) | 0.27 |
| `wes_hba` | 0.1.0 | samtools 1.22, python 3.12 | this repository | 0.28 |
| `wes_paralog` | 0.1.0 | samtools 1.22, python 3.12 | this repository; sites from GRCh38 and ClinVar | 0.30 |
| `wes_pms2` | 0.1.0 | samtools 1.22, minimap2 2.28, python 3.12 | this repository; PMS2 block and PMS2CL differences from GRCh38 | 0.31 |
| `wes_strc` | 0.1.0 | samtools 1.22, minimap2 2.28, python 3.12 | this repository; STRC-CATSPER2 block and STRCP1 differences from GRCh38 | 0.32 |
| `wes_ncf1` | 0.1.0 | samtools 1.22, minimap2 2.28, python 3.12 | this repository; NCF1 block and NCF1B/NCF1C differences from GRCh38 | 0.33 |
| `wes_manta` | 1.6.0 | manta 1.6.0 | Manta: GPL-3.0 | 0.34 |
| `wes_sv` | 0.1.0 | python 3.12 | this repository; data from gnomAD-SV v4.1 (CC0) and GIAB stratifications v3.6 (public domain) | 0.34 |
| `wes_mei` | 0.1.0 | samtools 1.22, python 3.12 | this repository; data from Dfam 4.0 curated families (CC0) and gnomAD-SV v4.1 (CC0) | 0.36 |
| `wes_bloodgroup` | 0.2.0 | samtools 1.22, bcftools 1.22, python 3.12 | this repository; ISBT allele tables from bloodAGENT (BSD-2-Clause, Kiel University) | 0.43 (0.2.0: 0.44) |
| `wes_ancestry` | 0.1.0 | samtools 1.22, bcftools 1.22, python 3.12, numpy 2.2.6 | this repository; site table (2.1 MB, bundled) from the gnomAD v4.1 joint frequencies (CC0) by `data/build_ancestry_sites.py` | 0.45 |
| `wes_traits` | 0.1.0 | samtools 1.22, bcftools 1.22, python 3.12 | this repository; 26 variants and rules from the cited publications (README section 4z) | 0.46 |
| `wes_primers` | 0.1.1 | primer3 2.6.1, bwa 0.7.19, samtools 1.22, bcftools 1.22, python 3.12 | this repository; Primer3: GPL-2.0; BWA: GPL-3.0; uses the server's cached BWA index of the reference (`bwa_mem_indexes`) | 0.42 |

Tested on aarch64 (Ubuntu, Galaxy 26.2); every requirement also has a bioconda/conda-forge build for x86-64.
SpliceAI's TensorFlow 2.19 is the only aarch64 build and needs numpy 1.26.

Data inside the Conda packages (no separate download): HaploGrep3's mtDNA tree PhyloTree 17 Forensic Update 1.2
(6,380 haplogroups; installed by the package's post-link step from GitHub, so the Galaxy dependency install needs
internet) and Yleaf's YFull v14 and ISOGG trees with their GRCh38 marker positions. HaploGrep3's FASTA input needs an
x86-64 native library; the tools pass HSD text, which works on aarch64.

## 4. Reference and knowledge data

Stage `data` downloads and builds them into `--data-dir` and lists each file with its source and date in
`MANIFEST.tsv`; stage `upload` puts them into one Galaxy history. `update.sh` (scheduled weekly, README section 1)
makes a new dated release with the frequently changing sources refreshed (ClinVar, GenCC, HPO, ClinGen, G2P/Orphanet,
UniProt, IPD-IMGT/HLA, IPD-KIR, PanelApp and the tables built from them); the other files are version-pinned.

| File | Source | Licence | Used for | Added |
|---|---|---|---|---|
| `GRCh38.ensembl115.primary_assembly.fa` | Ensembl 115 | no restrictions | reference genome (VCF workflow) | v1 |
| `GRCh38.ensembl115.primary_assembly.masked.fa` | the file above, masked by `data/mask_reference.py` with `GCA_000001405.15_GRCh38_GRC_exclusions.bed` (NCBI) and the Y pseudoautosomal regions | no restrictions | reference genome of the FASTQ workflow: same coordinates, 4.1 Mb of second copies as N | 0.45 |
| `canonical_cds.GRCh38.115.bed` | Ensembl 115 GTF | no restrictions | per-gene coverage | v1 |
| SnpEff `GRCh38.115` | SnpEff download tool (stage `upload`) | MIT / Ensembl | consequences | v1 |
| `clinvar.GRCh38.vcf.gz` | NCBI ClinVar (weekly) | public domain | ClinVar classifications | v1 |
| `gnomad.v4.1.joint.targets.GRCh38.bcf` | gnomAD v4.1 joint sites, `data/build_gnomad_extract.sh` (needs `--regions`) | CC0 | population frequencies | 0.2 |
| `gnomad.v4.1.constraint_metrics.tsv` | gnomAD v4.1 | CC0 | LOEUF / pLI | v1 |
| `gencc-submissions.tsv` | GenCC | CC0 | gene-disease validity | v1 |
| `phenotype_to_genes.txt`, `phenotype.hpoa` | HPO release | HPO licence (free, attribution) | phenotype ranking, disease match | v1, 0.5 |
| `ClinGen_gene_curation_list_GRCh38.tsv`, `ClinGen_region_curation_list_GRCh38.tsv` | ClinGen FTP | ClinGen terms (free) | dosage sensitivity, recurrent CNV regions | 0.5, 0.7 |
| `clinvar_sites.tsv.gz` | ClinVar `variant_summary`, `data/build_clinvar_sites.py` | public domain | known disease variants at unread positions, and in the reads without a call | 0.70 (alleles: 0.71) |
| `clinvar_protein.tsv.gz` | ClinVar `variant_summary`, `data/build_clinvar_protein.py` | public domain | PS1 / PM5 | 0.5 |
| `alphamissense.hg38.bcf` | Zenodo 10813168, `data/build_alphamissense.sh` | CC BY 4.0 | missense predictions | 0.4 |
| `missense_scores.hg38.bcf` | AlphaMissense + REVEL v1.3 (Zenodo 7072866), `data/build_revel.sh` | CC BY 4.0 + REVEL non-commercial | PP3 / BP4 (REVEL first) | 0.11 |
| `GRCh38_segdups.bed` | GIAB stratifications v3.6 | public domain | CNV confidence | 0.7 |
| `MANE.GRCh38.v1.5.summary.txt.gz` | NCBI MANE 1.5 | public domain | MANE naming | 0.11 |
| `gene_disease.tsv` | ClinGen validity, G2P, Orphanet; `data/build_gene_disease.py` | CC0, CC0, CC BY 4.0 | disease context, inheritance, mechanism | 0.11 |
| `gene_symbols.tsv` | HGNC complete set and Ensembl 115 gene names (`genes.GRCh38.115.gtf.gz`); `data/harmonise_symbols.py` | CC0; Ensembl: no restrictions | one name per gene in all tables | 0.64 |
| `vcep_rules.tsv`, `erepo_variants.tsv` | ClinGen CSpec registry, Evidence Repository; `data/build_vcep.py` | ClinGen terms | gene-specific ACMG rules, expert classifications | 0.11 |
| `Collins_rCNV_2022.dosage_sensitivity_scores.tsv.gz` | Zenodo 6347673 | CC BY 4.0 | pHaplo / pTriplo | 0.11 |
| `mave_evidence.tsv.gz` | MaveDB bulk download (Zenodo 20840937), `data/build_mavedb.py` | CC0 | PS3 / BS3 | 0.11 |
| `gnomad.v4.1.cnv.all.vcf.gz` | gnomAD v4.1 exome CNVs | CC0 | CNV frequencies (4O) | 0.11 |
| `uniprot_features.tsv.gz` | UniProtKB/Swiss-Prot, `data/build_uniprot_features.py` | CC BY 4.0 | protein features | 0.11 |
| `pubtator_variants.tsv.gz`, `pubtator_genes.tsv.gz` | PubTator3 bulk files (NCBI; mutation, gene, relation, disease) and MeSH 2025 names (NLM), `data/build_pubtator.py`, monthly | public domain | literature | 0.23 |
| `gene_organ_expression.tsv.gz`, `hpo_organs.tsv` | GTEx v10 gene median TPM (GTEx Portal), HPO `hp.obo`; `data/build_expression.py` | GTEx open access (cite the GTEx Consortium); HPO terms of use | expression of ranked genes | 0.26 |
| `paralog_kit.tsv` (laboratory's own) | `wes_paralog.py --build-reference` on >= 20 of the laboratory's exomes of one capture kit | laboratory data | CYP21A2/GBA1 calibration | 0.30 |
| `tools/wes_paralog/data/paralog_sites.tsv`, `control_exons.bed`, `clinvar_names.tsv` | GRCh38 (gene-pseudogene alignment), ClinVar pathogenic alleles and names, Ensembl canonical CDS minus GRCh38 segmental duplications; `build_sites.py` (minimap2) | public domain | CYP21A2/GBA1 sites and control exons | 0.30 |
| `pms2_kit.tsv` (laboratory's own) | `wes_pms2.py --build-reference` on >= 20 of the laboratory's exomes of one capture kit | laboratory data | PMS2 exon copies; variants common in the laboratory | 0.31 |
| `tools/wes_pms2/data/pms2_block.fa`, `pms2_exons.tsv`, `pms2_psv.tsv`, `control_exons.bed` | GRCh38 chr7:5,970,001-5,990,000, Ensembl 115 canonical CDS, PMS2CL aligned to the block; `build_data.py` (minimap2) | public domain | PMS2 realignment target, exons, PMS2CL differences | 0.31 |
| `strc_kit.tsv` (laboratory's own) | `wes_strc.py --build-reference` on >= 20 of the laboratory's exomes of one capture kit | laboratory data | STRC and CATSPER2 gene copies | 0.32 |
| `tools/wes_strc/data/strc_block.fa`, `strc_exons.tsv`, `strc_psv.tsv`, `control_exons.bed` | GRCh38 chr15:43,590,001-43,650,000, Ensembl 115 canonical CDS, the STRCP1 copy aligned to the block; `build_data.py` (minimap2) | public domain | STRC realignment target, exons, STRCP1 differences | 0.32 |
| `ncf1_kit.tsv` (laboratory's own) | `wes_ncf1.py --build-reference` on >= 20 of the laboratory's exomes of one capture kit | laboratory data | NCF1 copies with the GT at c.75_76 | 0.33 |
| `tools/wes_ncf1/data/ncf1_block.fa`, `ncf1_exons.tsv`, `ncf1_sites.tsv`, `control_exons.bed` | GRCh38 chr7:74,770,001-74,792,000, Ensembl 115 canonical CDS, NCF1B and NCF1C aligned to the block; `build_data.py` (minimap2) | public domain | NCF1 realignment target, exons, pseudogene differences | 0.33 |
| `sv_kit.tsv` (laboratory's own) | `wes_sv.py --build-reference` on Manta calls (wes_manta) of >= 3 of the laboratory's exomes of one capture kit | laboratory data | structural variants recurrent in the kit | 0.34 |
| `tools/wes_sv/data/gnomad_sv_coding.tsv.gz`, `tandem_repeats_coding.bed.gz`, `segdups_coding.bed.gz` | gnomAD-SV v4.1 sites (genomes), GIAB stratifications v3.6 GRCh38 AllTandemRepeats and segdups, each within 1 kb of the canonical coding exons; `build_data.py` (streamed, nothing else kept) | CC0; public domain | SV frequency, repeat and segmental-duplication flags | 0.34 |
| BWA index of `GRCh38.ensembl115.primary_assembly.fa` (`.amb .ann .bwt .pac .sa`, 5.5 GB) | `install.sh bwa-index` (`bwa index`, about 1 h), registered in Galaxy's `bwa_mem_indexes` table | derived from the Ensembl FASTA (no restrictions) | primer specificity in `wes_primers` | 0.42 |
| BWA index of `GRCh38.ensembl115.primary_assembly.masked.fa` (5.5 GB, and a copy of the FASTA with `--index-dir`) | `install.sh bwa-index` (about 1 h), entry `GRCh38_ensembl115_masked` | derived from the Ensembl FASTA (no restrictions) | alignment in `run_fastq.py` runs, instead of an index built in every mapping job | item 57 |
| `mei_kit.tsv` (laboratory's own) | `wes_mei.py --build-reference` on wes_mei calls (TSV) of >= 3 of the laboratory's exomes of one capture kit | laboratory data | mobile-element insertions recurrent in the kit | 0.36 |
| `tools/wes_mei/data/mei_consensus.fa`, `gnomad_sv_mei.tsv.gz` | Dfam 4.0 curated families (`Dfam-curated_only-1.embl.gz`): the 60 consensus sequences of AluY/S/J, L1HS, L1PA1-8, L1P1_orf2, SVA_A-F, LTR5_Hs and HERVK (`build_consensus.py`); gnomAD-SV v4.1 INS:ME sites near canonical coding exons (21,701, from the wes_sv extract) | CC0; CC0 | naming inserted sequence; mobile-element insertion frequency | 0.36 |
| `hba_kit.tsv` (laboratory's own) | `wes_hba.py --build-reference` on >= 30 of the laboratory's exomes of one capture kit | laboratory data | alpha-globin calibration | 0.28 |
| `tools/wes_bloodgroup/data/variation_annotation.dat`, `genotype_to_phenotype_annotation.dat`, `exonic_annotation.hg38.BGStarget.txt` | bloodAGENT ([ikmb/bloodAGENT](https://github.com/ikmb/bloodAGENT)) `config/` DRAGEN tables: the ISBT allele definitions (1,378 alleles of 40 systems, 1,230 variants with hg38 VCF records) and the RefSeq exons of the blood group genes; licence in `LICENSE.bloodAGENT` | BSD-2-Clause | blood groups | 0.43 |
| `tools/wes_hba/data/globin_exons.tsv`, `control_exons.bed` | Ensembl canonical CDS, GRCh38 segmental duplications; `data/build_hba_data.py` | public | alpha-globin exons and chr16 control exons | 0.28 |
| `smn_kit.tsv` (laboratory's own) | `wes_smn.py --build-reference` on >= 30 of the laboratory's exomes of one capture kit | laboratory data | SMN1/SMN2 calibration | 0.27 |
| `tools/wes_smn/data/smn_sites.tsv`, `smn_exons.tsv`, `control_exons.bed` | SMNCopyNumberCaller `data/SMN_SNP_38.txt` (Illumina), Ensembl canonical CDS, GRCh38 segmental duplications; `data/build_smn_data.py` | Apache-2.0 (sites) | SMN1/SMN2 sites and exons | 0.27 |
| `cyp2d6_kit.tsv` (laboratory's own) | `wes_cyp2d6.py --build-reference` on ≥ 15 of the laboratory's exomes of one capture kit | laboratory data | CYP2D6 calibration | 0.22 |
| `GRCh38_full_analysis_set_plus_decoy_hla.fa` (optional, `install.sh data --dragen-reference`) | 1000 Genomes `technical/reference/GRCh38_reference_genome` (3.3 GB; the contigs of DRAGEN hg38 BAMs) | public | reference for Manta on DRAGEN BAMs | 0.38 |
| `mosaic_pon.vcf` (laboratory's own) | `wes_mosaic --all` scans of the laboratory's unrelated exomes, `data/build_mosaic_pon.py --min-samples 2`, merged with the GIAB panel (for the Twist Exome 2.5 exomes of run 261008: 11 exomes, 50,025 sites; README section 7) | laboratory data | mosaic artefact sites | 0.19, 0.37 |
| `gnomad.v3.1.chrM.vcf.gz` | gnomAD v3.1 chrM | CC0 | mtDNA frequencies | 0.11 |
| `gnomad_exome_coverage.tsv`, `gnomad_pext.tsv` | gnomAD v4.0 coverage, GTEx v10 pext; `data/build_gnomad_sites.py` (needs `--regions`) | CC0 | PM2 gate, pext | 0.12 |
| `utr_models.tsv.gz` | Ensembl 115 GFF3 × MANE v1.5 Select: exons, protein start and coding end of each transcript (coding end since 0.52); `data/build_utr_models.py` | Ensembl: no restrictions; MANE: public domain | upstream ATGs in 5′UTRs (0.49) | 0.49 |
| `am_residues.tsv.gz` | AlphaMissense (Zenodo 10813168) × MANE Select v1.5 codons; `data/build_am_residues.py` (needs `--regions`) | CC BY 4.0 | PM4 of in-frame changes | 0.56 |
| `clinvar_splice.tsv.gz` | ClinVar P/LP SNVs in the splice motifs × SpliceAI 1.3 events; `data/build_clinvar_splice.py` (needs SpliceAI, installed with the `spliceai_score` tool, and `--regions`) | ClinVar: public domain; SpliceAI scores: CC BY-NC 4.0 (non-commercial), so built on site and not shipped | known variants at the same splice site | 0.55 |
| `clinvar_truncation.tsv.gz` | ClinVar P/LP and B/LB truncating variants that escape NMD × MANE Select exons; `data/build_clinvar_truncation.py` (needs `--regions`) | public domain (ClinVar); Ensembl: no restrictions | evidence for truncations near a protein's end | 0.65 |
| `carrier_genes.tsv` | ClinVar × gnomAD v4.1 × gene-disease table × ClinGen actionability; `data/build_carrier_genes.py` (needs `--regions`) | as its sources | couple screening; report section 6 (0.47) | 0.13 |
| `carrier_group_freq.tsv.gz` | gnomAD v4.1 joint allele counts per ancestry group at the ClinVar P/LP alleles gnomAD has; `data/build_group_freq.sh` (read remotely at build time, only the blocks at the sites) | CC0 | source of `group_carrier_freq` in `carrier_genes.tsv` | 0.47 |
| `hla.dat` | IPD-IMGT/HLA (current release; the file states it, e.g. 3.66.0) | CC BY-ND 4.0 | HLA typing | 0.14 |
| `kir.dat` | IPD-KIR (current release; the file states it, e.g. 2.15.0) | CC BY-ND 4.0 | KIR typing | 0.16 |
| `cadd.v1.7.cds.bcf` | CADD GRCh38 v1.7 (SNVs, gnomAD v4.0 indels) for the canonical coding exons ± 50 bp, `data/build_cadd.sh` (remote tabix reads, nothing downloaded in full) | free for non-commercial use | variant ranking; missense PP3/BP4 fallback | 0.18 |
| `insilico_scores.hg38.bcf` | AlphaMissense + REVEL + CADD, `data/build_insilico.sh`; the file for the workflows' *Missense predictions* input | as its sources | in-silico evidence | 0.18 |
| `panelapp_panels.tsv` | Genomics England PanelApp and PanelApp Australia, `data/build_panelapp.py` (one-time snapshot; no phenotype text) | non-commercial use, with acknowledgement | gene panels | 0.17 |

Benchmark data (validation only, not used by the workflows): the 1000 Genomes GRCh38 exome CRAMs and 30x genome CRAMs (NYGC) with the phased SNV/INDEL/SV panel of the 3,202 genomes (2022) for the blood groups (`tests/bloodgroup_eval.py`), and the HPRC release 2 assemblies of the 104 people with a 1000 Genomes exome for Rh C/c and RHD (`tests/rh_truth.py`); phenopacket-store 0.1.27 (Monarch Initiative,
`all_phenopackets.zip`, CC BY 4.0; published patients with HPO terms and GRCh38 variants) for the gene ranking
(`tests/ranking_eval.py`, README section 7); Cyrius CYP2D6 calls of the 1000 Genomes genomes (Chen et al. 2021,
preprint supplement Table S3) and the 1000 Genomes GRCh38 exome CRAMs (chr22 slices) for CYP2D6 copy number
(`tests/cyp2d6_eval.py`); gnomAD v3.1.3 STR genotypes (CC0) and STRchive (MIT) for the repeat statuses
(`tests/repeats_eval.py`, `tests/repeats_simulate.py`); HPRC release 2 phased assemblies aligned to GRCh38 (Human Pangenome Reference Consortium, public; read remotely, `tests/paralog_truth.py`) and the 1000 Genomes GRCh38 exome CRAMs (CYP21A2, GBA1 and control-exon slices) for the pseudogene alleles (`tests/paralog_eval.py`); the same assemblies (`tests/pms2_truth.py`), exome CRAMs (PMS2, PMS2CL and control-exon slices) and FreeBayes 1.3.10 as the baseline for PMS2 exons 11-15 (`tests/pms2_eval.py`); the same assemblies (`tests/strc_truth.py`) and exome CRAMs (STRC, STRCP1 and control-exon slices) for STRC copy number (`tests/strc_eval.py`); the same assemblies (`tests/ncf1_truth.py`) and exome CRAMs (NCF1, NCF1B, NCF1C and control-exon slices) for NCF1 c.75_76delGT (`tests/ncf1_eval.py`); the GIAB Google Brain IDT exome FASTQs of HG002 and HG005 (public), the GIAB HG002 v5.0q structural-variant benchmark and its dipcall alignment, and HG005's HPRC release 2 assembly aligned to GRCh38 (`tests/sv_truth.py`) for structural variants (`tests/sv_eval.py`); Delly 1.2.8 (BSD-3-Clause) was compared and not adopted; Google Brain's 100x FASTQs of the 9 GIAB IDT exomes (public; aligned once, only per-target depth kept), the GIAB HG002 v5.0q benchmark and HG005's assembly truth for CNVs of one or two exons (`tests/cnv_small_eval.py`).

Not used, and why: OMIM (licence), HGMD (commercial), dbNSFP (registration pending; its CADD comes directly from the CADD server instead), MITOMAP (no bulk download),
COSMIC/OncoKB (somatic, commercial licences).
