# HG002's extra false SNV calls in hard-to-map sequence: the reads behind them (2026-12-30)

With `--t2t`, CERTA makes 351 false SNV calls on HG002 against v5.0q, and minibwa 309. The excess lies in
hard-to-map sequence outside the segmental duplications: 84 against 42 in GIAB's `lowmap_or_segdup` minus
`segdups` ([HG002 against v4.2.1](../truth_2026-12_hg002_v421/README.md#where-the-excess-false-calls-lie)). At the
false calls only CERTA makes there, are the reads with the false allele misplaced, by where each read comes from
in HG002's own genome, or placed right?

**No conclusion, by the plan's rule: most of those reads have no truth label.** Only 13 of the 55 sites have the
two labelled false-allele reads the rule asks for, and it needs 28. At 3 of the 13, misplaced reads carry most of
the false allele. The labelled reads there are mostly placed right (57 against 12), but they are a fifth of the
reads (69 of 330). In segmental duplications, which the plan only reports, all 8 counted sites are
misplacement-driven.

- *Plan:* fixed before any site or read was looked at ([PLAN.txt](PLAN.txt); a2's copy was first written at
  09:57:19 UTC). Two clarifications were added at 10:04 UTC, after the site lists and the reads were pulled and
  before any truth label existed: reads with no linear truth count as unknown, and the strand is not judged.
- *Sites:* hap.py's PASS false SNV calls against v5.0q of the `--t2t` refit (`S_t2trefit`) with no false SNV
  call of minibwa within 10 bp ("CERTA-only"), and the converse ("minibwa-only"). Each site goes in one class
  by hap.py's Regions: segdups; `lowmap_or_segdup` outside segdups ("low-map"); the rest. 134 CERTA-only sites
  (55 low-map, 41 segdup, 38 other) and 95 minibwa-only (15, 39, 41): [sites.tsv](sites.tsv).
- *Reads:* the primary records over each site with an aligned base, in four runs (below). Only the reads
  DeepVariant counts count here: MAPQ >= 5, and base quality >= 10 at the site. The false allele is the called
  alt base, or the ref base where the truth is homalt.
- *Truth:* 7,402 read pairs are at the sites and in the variant-calling subset. 205 more are at them in minibwa's
  or BWA-MEM2's records only; the subset keeps only pairs with both mates in the target records, so CERTA never
  mapped those. The 7,402 were mapped to both HG002 Q100 haplotype genomes with CERTA's default mode and minibwa,
  and labelled by `truth_label.py` as test B is (`--margin 2`, pair labels, `--check` with minibwa). That
  labels 2,626 of the 14,804 mates (17.7 %); 34 have no linear truth. A record is placed right if its mate's
  truth is on the same contig within 150 bp.
- *CHM13:* the subset was rebuilt from the same five CRAMs (19,890,218 reads in pairs, as `S_t2trefit` mapped)
  and mapped again by the refit build (certa md5 `8e7ca851...`) with `--feature-tags`. All 19,332,310 target
  records equal `S_t2trefit.cram`'s in name, flag, contig, position, MAPQ and CIGAR ([feat.out](feat.out)), and
  so do a2's 11,621 records of the site reads. The T2T classes (XC) come from that run.

| run | its part here | CPU | memory |
|---|---|---:|---:|
| `S_t2trefit`: CERTA `--intervals --iv-pair all --iv-rescue local --mapq pair --t2t`, the refit | the false calls, the reads, the T2T classes | 6,461 s (galaxy, shared) | 42.8 GiB |
| `S_refit`: the same without `--t2t` | the MAPQ without `--t2t` (same placements) | 3,321 s (a2) | 21.6 GiB |
| minibwa | the false calls, the reads | 75,512 s (30x) | 9.5 GiB |
| BWA-MEM2 | the reads | 333,333 s (30x) | 34.6 GiB |

CERTA's CPU (user + system) and memory are for mapping the HG002 subset
([the refit](../truth_2026-12_refit/README.md)); minibwa's and BWA-MEM2's are for the 30x pass. This diagnosis
ran on galaxy alongside another session's untimed job:
- the `--feature-tags` run took 5,926 s of CPU and 42.9 GiB;
- each haplotype's indexes took 134 s and 83.5-83.6 GiB (CERTA) and 264-327 s and 55.7-55.9 GiB (minibwa), built
  one at a time with at least 206 GiB available;
- mapping the 7,402 pairs took at most 36 s and 21.3 GiB (CERTA) and 1.6 s and 7.1 GiB (minibwa) per haplotype.

## The reading

The plan's rule, by `vc/fp_reads_table.py` ([reads_table.md](reads_table.md)). A site counts when it has at
least 2 labelled false-allele reads; it is misplacement-driven when more than half of them are misplaced.

| sites | class | run | sites | counted | misplacement-driven | false-allele reads: right | misplaced | no linear truth | unknown | CPU | memory |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| CERTA-only | **low-map** | `S_t2trefit` | 55 | **13** | **3** | 57 | 12 | 0 | 261 | 6,461 s | 42.8 GiB |
| CERTA-only | segdup | `S_t2trefit` | 41 | 8 | 8 | 2 | 45 | 0 | 328 | 6,461 s | 42.8 GiB |
| CERTA-only | other | `S_t2trefit` | 38 | 24 | 1 | 137 | 2 | 9 | 290 | 6,461 s | 42.8 GiB |
| minibwa-only | low-map | minibwa | 15 | 3 | 0 | 30 | 0 | 0 | 86 | 75,512 s | 9.5 GiB |
| minibwa-only | segdup | minibwa | 39 | 13 | 4 | 44 | 41 | 0 | 270 | 75,512 s | 9.5 GiB |
| minibwa-only | other | minibwa | 41 | 16 | 0 | 64 | 0 | 5 | 1,108 | 75,512 s | 9.5 GiB |

No read was at the right locus on the wrong strand.

- **Low-map, the plan's question: no conclusion.** Fewer than half of the 55 sites count.
  - The 12 misplaced reads are mostly tier IV, at MAPQ 20-60. minibwa places 10 of them right, 7 with MAPQ >= 5.
  - The 57 placed right are mostly S1 and PR, at MAPQ 50-60. minibwa places 49 of them right with MAPQ >= 5.
- **Segmental duplications (reported): misplaced reads make the calls.** 45 misplaced against 2 right, at all 8
  counted sites.
  - The misplaced reads are pair-certificate mates (PR, 36) with two equally best single-end loci (XB 2, 35), at
    MAPQ 5-19: 34 of the 45 with `--t2t`, 28 without. Their truth is within 1 Mb for 38 of them.
  - minibwa misplaces 28 of the same reads too, 16 of them below MAPQ 5, and has 15 outside its targets.
- **Other (reported): the reads are placed right.** 137 against 2; 1 of 24 counted sites is
  misplacement-driven.

## What the labels leave open

*Looked at after the plan's reading:* `vc/fp_unlabelled.py` ([unlabelled.md](unlabelled.md)), with both
aligners' records on the haplotype genomes.

At the CERTA-only sites, the reads each aligner counts:

| class | run | sites where it counts more false-allele reads | false-allele reads counted | of them, counted by both | other reads counted | CPU | memory |
|---|---|---:|---:|---:|---:|---:|---:|
| low-map | `S_t2trefit` | **38** of 55 | **330** | 174 | 602 | 6,461 s | 42.8 GiB |
| low-map | minibwa | 7 of 55 | 219 | 174 | 496 | 75,512 s | 9.5 GiB |
| segdup | `S_t2trefit` | 34 of 41 | 375 | 129 | 649 | 6,461 s | 42.8 GiB |
| segdup | minibwa | 4 of 41 | 161 | 129 | 346 | 75,512 s | 9.5 GiB |
| other | `S_t2trefit` | 13 of 38 | 438 | 388 | 588 | 6,461 s | 42.8 GiB |
| other | minibwa | 10 of 38 | 459 | 388 | 571 | 75,512 s | 9.5 GiB |

At the other sites both count as many: 10, 3 and 15.

The 156 false-allele reads at the low-map sites that only CERTA counts:
- *minibwa:* 59 at the site below MAPQ 5 (or base quality 10), 92 elsewhere or outside the targets, 5 at the
  site with another base.
- *Truth:* unknown 135, right 11, misplaced 10.
- *CERTA's tier:* IV 52, MR 52, R 14; PR 21, S1 12, S0 4, SR 1. So 118 are outside the edit and pair
  certificates.
- *Without `--t2t`:* 50 are below MAPQ 5. `--t2t` lifted them over DeepVariant's floor.

Why CERTA's unlabelled false-allele reads have no label, from CERTA's default mode on the two haplotype genomes:

| class | CERTA's counted false-allele reads | unlabelled | unique on a haplotype | a repeat on both | not placed on either | a repeat on one, not placed on the other |
|---|---|---:|---:|---:|---:|---:|
| low-map | only CERTA counts them | 135 | 15 | 50 | **53** | 17 |
| low-map | minibwa counts them too | 126 | 31 | 53 | 30 | 12 |
| segdup | only CERTA counts them | 211 | 18 | **180** | 10 | 3 |
| segdup | minibwa counts them too | 117 | 16 | 92 | 6 | 3 |
| other | only CERTA counts them | 31 | 11 | 10 | 8 | 2 |
| other | minibwa counts them too | 259 | 88 | 116 | 33 | 22 |

"A repeat": tied, a second locus within one edit, tier SR, or a pair within the pair margin. "Not placed": the
edit certificate did not place it, and it went to the fallback FASTQ. "Unique on a haplotype": unlabelled by
`truth_label.py`'s other rules (e.g. both haplotypes unique at different GRCh38 loci).

Of the 53 low-map reads only CERTA counts and cannot place on either haplotype:
- *minibwa on HG002's genome:* it clips 20 bases or more from 28 of them, so they are chimeric or span a
  difference from the assembly. Its best MAPQ there is >= 30 for 21 of them, 1-29 for 27.
- *CERTA on GRCh38:* it places them in the interval tiers, IV 37, MR 9, R 6.

## What it says

- **Whether misplacement makes the low-map excess stays open.** The truth labels cover a fifth of the reads
  there. Most of the rest are repeats in HG002's own genome, or reads that CERTA's edit certificate cannot place
  end to end on it.
- **The extra false-allele evidence comes from reads outside CERTA's certificates.** At those 55 sites CERTA
  counts 330 false-allele reads to minibwa's 219.
  - Of the 156 that only CERTA counts, 118 are tier IV, MR or R.
  - minibwa leaves 59 of them below MAPQ 5 at the site and puts 92 elsewhere or outside the targets.
  - `--t2t` lifts 50 of them over DeepVariant's floor.
- **Such reads are not in the models' fits.** Both `--mapq pair` models were fitted on test B's and H's labels,
  which take only reads certified unique on a haplotype. Reads that are repeats in the sample's own genome, or
  that CERTA cannot place end to end on it, never enter a fit, so the MAPQ they get is an extrapolation. This is
  a plausible cause, not a tested one.
- **In segmental duplications the truth confirms
  [November's reading](../truth_2026-11_fp/snv_fp_diagnosis.md).** The extra false calls come from misplaced
  pair-certificate mates (PR, XB 2) at MAPQ 5-19, with or without `--t2t`. minibwa misplaces many of the same
  reads, but leaves them below MAPQ 5 or outside the targets.
- **Elsewhere,** the reads are placed right and both aligners' pileups are about the same size. Each aligner
  makes about as many false calls the other does not (38 against 41).

*Next:* measure that gap in the fits over all of test B's reads. That means the MAPQ that CERTA, with and without
`--t2t`, and minibwa give the reads that are repeats in HG002's own genome or not placed end to end on it. If
CERTA counts far more of them, refit with those reads in: as their own class, or with soft labels (right with
probability 1/k for a repeat over k loci). Score the refit on HG002, then HG001 and HG005.

## Files

- [PLAN.txt](PLAN.txt): the plan and its clarifications.
- [sites.tsv](sites.tsv): the site lists, by `vc/fp_sites.py` from both runs' hap.py VCFs (`bcftools query`
  of CHROM, POS, REF, ALT, Regions, then GT, BD and BVT of TRUTH and QUERY).
- [reads_table.md](reads_table.md): the rule's verdict and the reported tables, by `vc/fp_reads_table.py`.
- [unlabelled.md](unlabelled.md): what the labels leave open, by `vc/fp_unlabelled.py`.
- [feat.out](feat.out), [feat.log](feat.log), [truth.out](truth.out): galaxy's `vc/fp_truth.sh`. The subset
  rebuilt and the `--feature-tags` run checked; the haplotype indexes and the labels.
- [run_feat.sh](run_feat.sh), [run_truth.sh](run_truth.sh): galaxy's drivers.

The reads at the sites (`vc/fp_site_reads.py`: `reads.tsv`, and every target record of the site pairs per run,
`recs_RUN.tsv`) are in a2's `~/vc/diag/fpreads`. The feature-tag records (`feat.tsv`), the labels (`truth.tsv`,
`names_b.tsv`) and the haplotype BAMs are in galaxy's `/data/mybook/scratch/certa/fpreads/run`, and the haplotype
indexes in `/data/mybook/scratch/certa/fpreads/hap`.
