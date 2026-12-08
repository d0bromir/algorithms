# Roadmap of the WES workflows

What is planned next, in order, and what "done" means. Update this file in every pull request that adds or changes
an analysis (and [`COMPONENTS.md`](COMPONENTS.md) with it). Agreed 2026-11-28.

## Rules every item follows

1. **Everything stays in the laboratory.** Data are downloaded once by `install.sh data` (or refreshed by
   `update.sh`) and used offline; no analysis sends sample data or queries anywhere.
2. **Measured, not assumed.** Each analysis is validated with accuracy, time and memory side by side; settings are
   chosen on a tuning set and reported on a held-out set; changes to a method after seeing results are stated.
3. **Reproducible.** `install.sh` installs every new program and data file; `COMPONENTS.md` lists it with version,
   licence and the release that added it; the README documents inputs, outputs, validation and limits.
4. **Deployed and run.** Each release is deployed on the Galaxy server and run end to end before its pull request.
5. **Ends in plain language.** Every result with biological or clinical meaning also appears in the plain-language
   summary (item 2), with its confidence and whether it needs confirmation.

## Plan

| # | Item | What it gives | How it is validated | Status |
|---|---|---|---|---|
| 1 | Mosaic variants (`wes_mosaic`) | Low allele-fraction SNVs in the coding exons, with a panel of normals | Read mixtures of GIAB exomes (tuning HG003+HG004, held out HG006+HG007): recall by allele fraction, precision, false calls per Mb in pure samples | done (0.19), README section 7 |
| 2 | Plain-language summary | One readable text, at the end of the report and as a `.txt` output: diagnosis and candidates, what could not be tested, CNVs and chromosomes, UPD/ROH, secondary findings, carrier status and couple risk, medicines (PGx, HLA drug alleles), risk alleles (APOE with its consent flag), mtDNA, HLA/KIR, lineages, mosaic variants, sample quality; each statement with its confidence and whether it needs confirmation | Checked on the GIAB reports (every reported finding appears; no statement without a finding behind it) | done (0.20), README sections 4h and 7 |
| 3 | Combined phenotype and variant ranking of candidate genes | One ranked "most likely diagnosis" list from the variant evidence and the HPO match | Real ClinVar pathogenic variants spiked into GIAB exomes with HPO terms of the disease: rank of the right gene (top 1 / top 5), tuning and held-out diseases | done (0.21), README sections 4i and 7 |
| 4 | CYP2D6 copy number from exome depth | Gene deletion (*5) and duplications, which change the metaboliser status PharmCAT reports | GeT-RM / 1000 Genomes reference CYP2D6 types of the available exomes | done (0.22), README sections 4j and 7 |
| 5 | Literature evidence offline | Publications that mention each reported variant and gene (PubTator3 bulk download) | Share of ClinVar P/LP variants with a publication; time and size | done (0.23), README sections 4k and 7 |
| 6 | Sample identity and contamination | Contamination estimate and relatedness / sample-swap check with local resources | GIAB trios (expected relatedness), in-silico contaminated mixtures | done (0.24), README sections 4l and 7 |
| 7 | Repeat expansions (ExpansionHunter) | The disease repeats an exome captures, with the loci that cannot be assessed named | GIAB samples and any public positive controls; the report lists FMR1 and others as not assessed | done (0.25), README sections 4m and 7 |
| 8 | Tissue expression context (GTEx medians) | Whether a candidate gene is expressed in the organ the phenotype points to | Effect on the ranking of item 3 | done (0.26): no gain as a penalty, so shown only |
| 9 | SMN1/SMN2 copy number from exome depth | Spinal muscular atrophy status and SMA carrier status (SMN1 copies), SMN2 copies as a modifier; the report no longer lists SMN1 as not detected where the kit is calibrated | Public exomes with genome-based SMN1/SMN2 copy numbers as truth (tuning and held-out samples), accuracy of 0, 1, 2+ SMN1 copies; time and memory | done (0.27), README sections 4o and 7 |
| 10 | Alpha-globin gene copies (HBA1/HBA2) from exome depth | Alpha-thalassaemia deletions: silent carrier (3 genes), trait (2; cis when HBQ1 is deleted too), HbH disease (1), triplication (5); the report no longer lists HBA1/HBA2 as not detected where the kit is calibrated | 1000 Genomes exomes against the same people's ONT long reads (1KG-ONT-Vienna; alleles from reads spanning the genes, zygosity from long-read depth), tuning and held-out halves: exact gene count, deletion carriers found, false deletion calls; time and memory | done (0.28), README sections 4p and 7 |
| 11 | SMA and alpha-thalassaemia in the couple screen (`wes_couple` 0.2.0) | The couple's risk of a child with spinal muscular atrophy, Hb Bart's hydrops fetalis or HbH disease from both reports' SMN1 copies and alpha-globin gene counts; the residual risk when one partner is a carrier; cis deletions that cannot be excluded marked "to confirm"; these genes leave the couple screen's "not detected" list | Every pair of the held-out exomes of items 9 and 10: at-risk couples found, false at-risk couples, against the same people's genome or long-read truth; time and memory | done (0.29), README sections 4b and 7 |
| 12 | Genes with near-identical pseudogenes: CYP21A2 (congenital adrenal hyperplasia), GBA1, PMS2 exons 11-15 | Carrier and disease alleles the variant caller misses or misplaces (gene conversions, 30-kb deletions) | Public samples with long-read or MLPA truth, tuning and held-out | done: CYP21A2 and GBA1 (0.30; gene conversions and fusions, a screen), README sections 4q and 7; PMS2 exons 11-15 (0.31; variants of the four pooled copies and exon losses, which copy not told apart), README sections 4r and 7 |
| 13 | STRC copy number (with STRCP1 and CATSPER2) | Biallelic STRC deletions (after GJB2 the commonest genetic cause of mild-to-moderate hearing loss) and carrier status; deafness-infertility syndrome when CATSPER2 is deleted too; STRC leaves the "not detected" list where the kit is calibrated | HPRC release 2 assemblies of 1000 Genomes people with an exome (STRC copies per haplotype), tuning and held-out halves; simulated deletions; time and memory | done (0.32), README sections 4s and 7 |
| 14 | NCF1 against NCF1B/NCF1C (chronic granulomatous disease) | The share of NCF1-like copies carrying the c.75_76delGT allele (normally 2 of 6): fewer than 2 GT-intact copies suggests NCF1 c.75_76delGT on both chromosomes (the commonest cause of autosomal recessive CGD) or one chromosome (carrier) | The same assemblies (GT-intact copies per haplotype), tuning and held-out; simulated conversions; time and memory | done (0.33), README sections 4t and 7 |
| 15 | Structural variants from split and discordant reads in exome targets | Deletions, duplications, inversions and translocation breakpoints that fall in or next to captured exons, which read depth misses or cannot place | GIAB HG002 structural-variant benchmark (GRCh38) for HG002's exome as tuning; another GIAB sample's SV truth held out; recall by size and precision; time and memory | done (0.34; Manta in exome mode, filtered and annotated; about 1 in 7 SVs near the targets found, 3 in 4 calls true), README sections 4u and 7 |
| 16 | Single- and two-exon CNVs | Heterozygous and homozygous deletions and duplications of one or two exons (DMD, PRKN, NPHP1 and most exon-level disease CNVs), which `wes_cnv` 0.2 finds in 1 % and 8 % of simulations: a reference set matched to each sample from the same-kit panel, read counts instead of mean depth, single-target calls with their own evidence threshold; the report stops listing single-exon CNVs as not detected only if validation supports it | GIAB HG002 v5.0q deletions of 1-2 targets (truth; tuning) and HG005's assembly truth (held out); simulated 1-2-target deletions and duplications in the GIAB IDT exomes (tuning HG002, held out HG001/HG005) and in the laboratory's 12 Twist exomes of one run (held out); false calls per exome; time and memory | done, not adopted (0.35; at 100x the default finds 0 of 24 GIAB 1-2-target deletions; a 1-2-target scan and a matched reference set were tested: 10-25 % of the scan's calls true, below the rule's 50 %; the report states the limit), README section 7, [#110](https://github.com/d0bromir/algorithms/pull/110) |
| 17 | Mobile-element insertions in coding exons | Alu, L1 and SVA insertions into exons (a known cause of e.g. BRCA2, NF1 and CLCN5 disease) from clipped reads with a mobile-element consensus, which neither the variant caller nor Manta reports | GIAB HG002 v5.0q insertions classified by sequence against Dfam consensus sequences (tuning) and HG005's assembly (held out); recall and precision near the targets; time and memory | done (0.36), README section 7 |
| 18 | Report fixes from the first laboratory run | Low-confidence calls no longer ranked first; a carrier with a second allele that only the automated rules rate P/LP is flagged as possibly two-hit | Published-patient ranking benchmark rerun (held out); the 12 laboratory exomes | done (0.35.2), README section 7 |
| 19 | Mosaic panel of normals for the laboratory's kit (Twist Exome 2.5) | The good lab exomes give 20-150 possible mosaic calls each with the GIAB (IDT) panel of normals, most of them recurrent artefacts of the kit; a panel built from the laboratory's own exomes (leave-one-out for evaluation), and `wes_mosaic` reading DRAGEN BAMs (chr names) directly | Calls per pure laboratory exome with the IDT panel against the Twist panel; recall on read mixtures of two unrelated laboratory exomes (minor sample's private rare heterozygous SNVs; tuning pairs from L1-L6, held out from L7-L12) and the share of truth sites a panel would remove; the panel's minimum exome count chosen on tuning by a rule fixed beforehand; time and memory | done (0.37; >= 2 of 11 exomes, chosen after the mixtures, disclosed: the rule fixed beforehand picked 5; 2-5 fold fewer calls than the IDT panel alone on held-out exomes, no found mixture variant lost), README sections 4g and 7 |
| 20 | Every read-based tool on DRAGEN BAMs as they are | The laboratory's BAM tools ran on renamed copies of the DRAGEN BAMs (chr1 -> 1), which were deleted for disk space, so no lab sample can be rerun from its reads; each tool reads the linked BAM with chr names directly, and the README stops listing tools that need renamed copies | Every BAM job of a laboratory exome rerun in Galaxy on the DRAGEN BAM against the earlier run on the renamed copy: identical outputs (after the chromosome names), or each difference explained and fixed; time and memory | done (0.38; wes_mito 0.2.1 hung on chrM BAMs and was fixed, identical on all 12 exomes; mosdepth needs chr-named BEDs; Manta needs the hs38DH reference (downloaded, 3.3 GB); every other tool unchanged on L3), README sections 3 and 7 |
| 21 | One command for a DRAGEN sequencing run (`run_dragen.py`) | Everything the laboratory did by hand for run 261008 (VCF renaming, BAM linking, the read-based tools, leave-one-out kit references, panels of normals, artefact list, CNV panel, the VCF workflow with every input) lived in unversioned scripts on the server; one documented, re-runnable command in the repository runs a whole run folder | Run 261008 rerun from its DRAGEN folder into new histories: every panel, tool output and report against the hand-run release 0.37 results (identical, or each difference explained); time and memory per step | done (0.39; panels, renamed VCFs and the mito and mosaic calls identical to the hand run; report findings identical but for CNVs (the hand run's depths were computed outside Galaxy without mosdepth's fast mode), SVs (hs38DH kit) and 3 read-based rows from the duplicates the DRAGEN BAMs keep, among them a false ARX_2 expansion of the hand run; two faults found and fixed, the first run's missense input (no CADD/REVEL) and a full server disk), README sections 3 and 7 |
| 22 | Repeat call guard | `wes_repeats` called ARX's alanine repeat in the pathogenic range in healthy laboratory exomes (L4 12/33, L9 12/34; L6 in the hand run) from a few reads; stop such calls without losing true expansions | The read support of every flagged call in the 12 laboratory exomes, the GIAB exomes and the simulated expansions (tuning HG003/HG006, held out NA12892); the rule's effect leave-one-out on the laboratory and GIAB exomes; run 261008 end to end against release 0.39; time and memory | done (0.40; read counts cannot separate them, the kit can: a kit reference of the laboratory's exomes marks a repeat as kit background where the median exome has >= 50 per mille of reads above the flagged size (tuning simulations' 10th percentile; rule designed after seeing ARX, disclosed); ARX_2 is kit background in 11 laboratory exomes, both false calls gone, nothing else changed; no GIAB repeat is kit background, simulated detection unchanged), README sections 4m and 7 |

Not planned: polygenic risk scores (an exome lacks the genome-wide variants they need), OMIM and HGMD (licences),
MITOMAP (no bulk download). Waiting: dbNSFP (needs an institutional registration).

## Done (newest first)

| Release | Item | Pull request |
|---|---|---|
| 0.40 | Repeat call guard: kit reference for `wes_repeats` | (this PR) |
| 0.39 | One command for a DRAGEN run (`run_dragen.py`) | #121 |
| 0.38 | Read-based tools on DRAGEN BAMs as they are (`wes_mito` 0.2.1, Manta with hs38DH) | #120 |
| 0.37 | Mosaic panel of normals for the laboratory's Twist kit; `wes_mosaic` reads DRAGEN BAMs | #119 |
| 0.36 | Mobile-element insertions near coding exons (`wes_mei`) | #118 |
| 0.35.2 | Report fixes from the first laboratory run (ranking, possible two-hit carriers) | #116 |
| 0.34 | Structural variants from split and discordant reads (`wes_manta`, `wes_sv`) | #107 |
| 0.33 | NCF1 c.75_76delGT read together with NCF1B and NCF1C (`wes_ncf1`) | #105 |
| 0.32 | STRC copy number read together with STRCP1 (`wes_strc`) | #104 |
| 0.31 | PMS2 exons 11-15 read together with PMS2CL (`wes_pms2`) | #101 |
| 0.30 | CYP21A2 and GBA1 pseudogene-derived alleles (`wes_paralog`) | #99 |
| 0.29 | Sequencing runs on the data disk: linked DRAGEN BAMs (BAM tools +galaxy1, report 0.28.1) | #98 |
| 0.29 | SMA and alpha-thalassaemia couple risks (`wes_couple` 0.2.0) | #95 |
| 0.28 | Alpha-globin gene copies (`wes_hba`) | #94 |
| 0.27 | SMN1/SMN2 copy number (`wes_smn`) | #87 |
| 0.26 | Tissue expression of the ranked genes (GTEx v10); shown, not scored | #85 |
| 0.25 | Repeat expansions (`wes_repeats`) | #83 |
| 0.24 | Sample identity and contamination (`wes_identity`) | #81 |
| 0.23 | Literature offline (PubTator3) | #79 |
| 0.22 | CYP2D6 copy number (`wes_cyp2d6`) | #78 |
| 0.21 | Candidate genes ranked by variant evidence and phenotype | #75 |
| 0.20 | Plain-language summary (report section 14 and a text output) | #73 |
| 0.19 | Mosaic variants (`wes_mosaic`) with a panel of normals | #70 |
| 0.18 | CADD v1.7 scores built locally; missense fallback | #68 |
| 0.17 | Gene panels from a local PanelApp snapshot | #64 |
| — | Scheduled data update (`update.sh`) | #61 |
| 0.16 | KIR typing; KIR ligands in HLA typing | #54 |
| 0.15 | mtDNA and Y haplogroups | #51 |
| 0.14 | HLA typing | #48 |

Earlier releases: see [`COMPONENTS.md`](COMPONENTS.md), section 1.
