# Variant calling with CERTA's MAPQ options

The scripts of [VALIDATION_RESULTS.md](../VALIDATION_RESULTS.md), "Variant
calling" (2026-11-05), as they ran. galaxy (ARM64) maps the reads, a2
(x86-64) calls and scores. The two hosts cannot reach each other, so a
third machine relays the records as CRAM.

1. **a2: tools and truth.**
   - [setup.sh](setup.sh) downloads the GIAB truth sets (HG002 v5.0q,
     CMRG v1.00 and v4.2.1, HG005 and HG001 v4.2.1) and the v3.6
     stratifications,
     and creates hap.py's environment.
     - Its bioconda `deepvariant=1.10.0` environment is not used: the
       package holds only wrapper scripts with unfilled placeholders.
   - DeepVariant comes from its Docker image instead. a2 runs no
     containers, so:
     - `python3 -I dv_fetch.py google/deepvariant 1.10.0 ~/vc/dv` unpacks
       the layers, checking each digest;
     - [dvrun.sh](dvrun.sh) runs each tool with the image's own loader and
       Python ([dv_unzip.py](dv_unzip.py) restores the symlinks of its zips).
   - [truth.sh](truth.sh) renames the truth sets' contigs to the
     reference's, writes hap.py's stratification list and RTG's SDF.
   - HG001's v4.2.1 truth (VCF, index and BED, GIAB's files of 2026-10-02
     on galaxy) is copied to `~/vc/dl/truth`. setup.sh also downloads
     Platinum Pedigree's NA12878 truth v1.2.1 (2026-12-29, md5-checked) to
     `~/vc/dl/pp_v1.2.1`. call.sh scores HG005 against v4.2.1, and HG001
     against v4.2.1 (`NAME.v421`) and Platinum Pedigree (`NAME.pp`).
   - HG002's v4.2.1 (2026-12-30) is GIAB's VCF with the BED that leaves
     out the trio's inconsistent sites, the only BED in its folder. The
     folder has no md5s, so the files are checked by size. call.sh scores
     HG002 against it too (`NAME.v421`) once truth.sh has prepared it.
     A run whose VCF exists is scored again without calling, and
     `ONLY="v421"` restricts that to the named truths (`v5q`, `cmrg`,
     `v421`, `pp`).
2. **galaxy: mapping.** [vc_map.sh](vc_map.sh) `GENOME OUT_DIR` streams the
   30× FASTQs once to five mappings ([fanout.py](fanout.py)). Each mapping
   keeps the records overlapping `targets.bed`: chr20 and the CMRG genes,
   padded by 1 kb.
   - HG005's stream was the whole of ENA's run SRR14724528 (725,804,508
     reads, about 35×).
   - HG001 (2026-12-29) reads ENA's SRR14724533, the same library series,
     from galaxy's copy: `R1=file://… R2=file://…`. `NAMES="pair minibwa
     bwa-mem2"`: CERTA's three configurations place every read the same
     (HG005's target records have one md5 of fields 1–4 and 6–9), so one of
     them gives the same subset. `PINC` and `AUXC` set the cores.
3. **Relay.** [relay.sh](relay.sh) `GENOME`: CRAM on galaxy, a copy to a2,
   an md5 check, then step 4.
4. **a2: calling and scoring.** [call.sh](call.sh) `GENOME NAME...` runs
   DeepVariant (64 make_examples shards, call_variants,
   postprocess_variants) and hap.py with vcfeval. [vc_table.py](vc_table.py)
   `DIR GENOME EVAL NAME=LABEL...` writes the tables, with each run's
   mapping cost.
5. **Diagnostics.**
   - [remap60.sh](remap60.sh): every MAPQ ≥ 30 set to 60.
   - [vc_subset.sh](vc_subset.sh) `GENOME MODE...`: the same read pairs
     mapped again with each of CERTA's MAPQ modes.
   - [allele_mapq.py](allele_mapq.py): at SNV sites, the MAPQ of the reads
     that show the variant against those that show the reference;
     [allele_tags.py](allele_tags.py): their tiers.
   - [neutral.sh](neutral.sh), [neutral3.sh](neutral3.sh) (galaxy): `--mapq
     pair` models fitted without some inputs (`truth_mapq_pair.py fit
     --drop`), cross-validated on HG002; [vc_model.sh](vc_model.sh) (a2)
     builds CERTA with such a model and calls the subset.
   - [vc_opts.sh](vc_opts.sh) `GENOME TAG OPTIONS...`: the subset mapped
     with other options (e.g. `--max-dist 1200`), by `$CERTA` if set,
     called; [lost_reads.py](lost_reads.py) counts the reads minibwa
     places with MAPQ ≥ 20 that CERTA puts elsewhere or leaves unmapped,
     and why those with a nearby mate were not rescued.
   - [mate_rescue.sh](mate_rescue.sh) `BUILD_DIR`: `--iv-rescue local`
     against the same build without it, on both subsets
     ([VALIDATION_RESULTS.md](../VALIDATION_RESULTS.md#a-local-mate-rescue)).
     [swap_lost.py](swap_lost.py) gives the reads CERTA loses minibwa's
     records (with `--mapq`, also minibwa's MAPQ where CERTA places a read
     at its locus): how much of the gap to minibwa they explain.
   - [pr_mapq.sh](pr_mapq.sh) `BUILD_DIR` (a2): the subsets with PR mates'
     MAPQ from the pairs found; [same_records.py](same_records.py) checks
     that only MAPQ and XQ differ from the build before
     ([VALIDATION_RESULTS.md](../VALIDATION_RESULTS.md#the-mapq-of-mates-placed-by-the-pair)).
   - [t2t_feat.sh](t2t_feat.sh) `BUILD` (galaxy): the subsets mapped with
     `--t2t --feature-tags`, one TSV of T2T classes per genome (relayed to
     a2's `~/vc/diag`); [t2t_gate.py](t2t_gate.py) (a2) writes the BAMs of
     the T2T-gated MAPQ rules for call.sh. [errors_table.py](errors_table.py)
     `DIR EVAL NAME=LABEL...`: FN and FP per run, in all, segdups and the
     difficult regions.
   - [fp_cross_truth.sh](fp_cross_truth.sh) `GENOME EVAL_A EVAL_B NAME...`
     (a2): each run's false SNV calls against one truth, looked up in its
     scoring against the other (real there, false there too, or outside its
     regions); HG001's v4.2.1 and Platinum Pedigree
     ([VALIDATION_RESULTS.md](../VALIDATION_RESULTS.md#hg001-a-second-held-out-genome)),
     HG002's v4.2.1 and v5.0q
     ([VALIDATION_RESULTS.md](../VALIDATION_RESULTS.md#hg002-against-v421-the-genome-not-the-truth-set)).
   - [lost_run.sh](lost_run.sh) (a2): the reads minibwa places with MAPQ
     ≥ 20 that CERTA puts elsewhere, re-mapped with `--feature-tags
     --witness`; [lost_diag.py](lost_diag.py) re-scores minibwa's alignment
     under CERTA's objective against CERTA's interval and parts (search
     miss, scored as well, or above XU).
     [vote_sweep.sh](vote_sweep.sh): the lost pairs with seed votes off and
     at several settings ([VALIDATION_RESULTS.md](../VALIDATION_RESULTS.md#reads-certa-lost)).
   - [dv_map.sh](dv_map.sh) `BUILD_DIR TAG OPTIONS...` (galaxy): the
     subsets mapped there (a2's disk is nearly full) into `S_TAG.bam`;
     [dv_relay.sh](dv_relay.sh) `TAG` (the relay machine) copies them to a2
     and calls them.
   - [bwscale.sh](bwscale.sh) `GENOME IN OUT TABLE` (a2): a BAM or CRAM with
     every MAPQ rewritten through a table, for the fitted MAPQ on BWA-MEM's
     scale ([VALIDATION_RESULTS.md](../VALIDATION_RESULTS.md#the-fitted-mapq-on-bwas-scale)).
   - [dv_final.sh](dv_final.sh) `BUILD_DIR TAG=OPTIONS...` (galaxy): the
     subsets mapped with several option sets, the reads extracted once, as
     CRAM (a third of the BAM, for the 3 MB/s relay). `PINC` and `AUXC` set
     the cores of certa and of samtools on a shared host; `KEEP_SUBSETS=1`
     keeps the reads for a second build's run (the T2T model's refit,
     [truth_2026-12_refit](../results/truth_2026-12_refit/README.md#the-t2t-model-in-variant-calling-2026-12-29));
     `GENOMES` (e.g. `HG001`) replaces HG002 and HG005, and the reads come
     from vc_map.sh's target records as CRAM or BAM.
     [dv_relay_cram.sh](dv_relay_cram.sh) `TAG...` (the relay machine)
     copies them to a2, checks their md5 and starts call.sh there; it takes
     `GENOMES` too, and `=NAME` relays `NAME.cram` itself (e.g. `=minibwa`).
   - `--near-copies cap`
     ([truth_2026-12_near](../results/truth_2026-12_near/README.md)):
     - [near_run.sh](near_run.sh) `R` (galaxy) builds `R/src` and maps the
       three subsets by dv_final.sh with the option off and on, without and
       with `--t2t`. It then checks the records: off against S_refit and
       S_t2trefit by same_records.py, cap against off by
       [near_records.py](near_records.py). That one requires that only
       MAPQ, XQ, XP and XK differ and that MAPQ never rises, and counts the
       copies, the records lowered and AS − XK.
     - [near_repeat.sh](near_repeat.sh) `R` maps again the pairs that ran
       beside another session's jobs, and compares their records with the
       first runs'.
     - [near_md5.sh](near_md5.sh) `SAMTOOLS CRAM...` hashes the decoded
       records with TLEN's sign dropped, to compare records across hosts.
     - [near_rule.py](near_rule.py) `VC_DIR COSTS.tsv` (a2) applies the
       plan's rule. [near_sites.py](near_sites.py) `OLD.tsv NEW.tsv` follows
       fp_sites.py's CERTA-only false SNV calls from one run to another.
   - A cheaper search for it, the same records, which made it the default
     ([truth_2026-12_near_fast](../results/truth_2026-12_near_fast/README.md)):
     - [near_fast_run.sh](near_fast_run.sh) `R` (galaxy) builds `R/src` and
       maps the three subsets as near_run.sh does, then hashes each CRAM's
       records and its counterpart's from truth_2026-12_near by near_md5.sh
       and writes the costs. Meanwhile [busy_sampler.py](busy_sampler.py)
       `SECONDS` logs the CPU of the processes outside the run's session.
     - [near_fast_rule.py](near_fast_rule.py) `R` applies the plan's rule.
   - The records whose copy scores above their own
     ([truth_2026-12_near_above](../results/truth_2026-12_near_above/README.md)):
     [near_above.sh](near_above.sh) `OUT` (a2) picks them from HG002's
     S_near, with the same reads in minibwa and bwa-mem2 and the GRCh38
     windows around them. [near_above.py](near_above.py) `score DIR`
     realigns each read with CERTA's scores, on its own diagonals, off them
     and anywhere, and places the other aligners' records.
   - Error sites, read by read (a2; the sites as TSV from hap.py's VCFs):
     - [site_reads.py](site_reads.py): the reads over indel sites per run,
       with the indel or clipped near it
       ([hg005_indel_sites.md](../results/truth_2026-11_refit/hg005_indel_sites.md)).
     - [snv_tiers.py](snv_tiers.py), [snv_missing.py](snv_missing.py) and
       [snv_ties.py](snv_ties.py): at false SNV calls only CERTA makes, the
       reads with the false allele by tier and what minibwa does with them,
       the reads minibwa has there that CERTA lacks, and their equally best
       loci.
     - [lowend.sh](lowend.sh): the model's Phred 3–4 rewritten below
       DeepVariant's MAPQ floor and called
       ([snv_fp_diagnosis.md](../results/truth_2026-11_fp/snv_fp_diagnosis.md)).
     - [snv_t2t.py](snv_t2t.py): where T2T-CHM13 puts the reads CERTA counts
       at those sites (from a `--t2t --feature-tags` run of the same reads,
       [t2t_feat.sh](t2t_feat.sh)); [t2t_tiers.py](t2t_tiers.py): T2T's
       disagreements over all records, by tier and region
       ([lean_t2t.md](../results/truth_2026-11_lean/lean_t2t.md)).
     - [fp_sites.py](fp_sites.py) and [fp_site_reads.py](fp_site_reads.py):
       the false SNV calls only one of two runs makes, by region class,
       and every run's reads over them. [fp_truth.sh](fp_truth.sh)
       (galaxy) labels those reads by HG002's own genome as test B does
       ([fp_truth_tsv.py](fp_truth_tsv.py)) and maps them again with
       `--feature-tags`. [fp_reads_table.py](fp_reads_table.py) judges
       them, and [fp_unlabelled.py](fp_unlabelled.py) shows what the
       labels leave open
       ([truth_2026-12_fp_reads](../results/truth_2026-12_fp_reads/README.md)).
       [fp_ends.py](fp_ends.py) shows where the false allele lies in those
       reads, and what minibwa and BWA-MEM2 do with that read base
       ([truth_2026-12_fp_ends](../results/truth_2026-12_fp_ends/README.md)).
       [fp_copies.py](fp_copies.py) scores those reads at each aligner's
       copy with BWA-MEM's scoring
       ([truth_2026-12_fp_copies](../results/truth_2026-12_fp_copies/README.md)).
     - [indel_sites.py](indel_sites.py) `RUN.vcf.gz OTHER.vcf.gz`: RUN's
       indel error sites from hap.py's VCFs, each marked if OTHER has one
       within 10 bp; [indel_reads.py](indel_reads.py): at the sites one run
       does not share, the reads the other aligns with an indel there and
       what the first did with each (the indel too, clipped there, aligned
       over it without it, or away)
       ([gap2.md](../results/truth_2026-12_indels/gap2.md)).
   - Long indels ([gap2.md](../results/truth_2026-12_indels/gap2.md)):
     - [gap2_emulate.sh](gap2_emulate.sh) `[--find | --clean] GENOME
       NAME...` (a2): the records of a run realigned under two-piece gap
       costs by [tools/gap2_realign.cpp](../../tools/gap2_realign.cpp),
       before the mapper did it, called as `NAME_g2` (every replacement) or,
       with `LONG=1`, `NAME_g2L` (those with a gap of 12+).
     - [long_gaps_vc.sh](long_gaps_vc.sh) `BUILD_DIR GENOME...` (a2): the
       subsets mapped by a build with `--long-gaps 0` and `1` (`S_lg0`,
       `S_lg1`), called, then mapped again back to back for the cost.
       `SCRATCH` (default `/dev/shm/certa_gap2`) takes the CRAMs, the
       examples and hap.py's temporary files; call.sh takes `SCRATCH` too.
