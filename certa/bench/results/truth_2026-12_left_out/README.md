# Test B's reads that the labels leave out: the MAPQ each aligner gives them

*2026-12-30. [PLAN.txt](PLAN.txt) was saved on galaxy at 13:15:31 UTC (md5 53a38bc28090), before any
test B record was read for this question.*

## Question

With `--t2t`, HG002's extra false SNV calls lie in hard-to-map sequence outside the segmental
duplications (84 against minibwa's 42, against v5.0q). At those sites, most of the reads that only
CERTA counts are reads test B's labels leave out by design: repeats in HG002's own genome, or reads
CERTA's edit certificate cannot place end to end there
([truth_2026-12_fp_reads](../truth_2026-12_fp_reads/README.md)). Both `--mapq pair` models were
fitted on those labels only. So, over the whole of test B: do the models give such reads MAPQ >= 5
(DeepVariant's floor) far more often than minibwa does?

## What was counted

- **Reads:** test B's 19,943,583 HG002 pairs (39,887,166 mates).
- **Own-genome classes:** from CERTA's default-mode records on the two HG002 haplotypes, the records
  test B's labels were made from (2026-10-31), read as `vc/fp_unlabelled.py` reads them. The mates
  left out by design (U) are 5,951,551 (14.92 %):
  - a repeat on both haplotypes: 4,728,895 (of which tied or SR on both: 745,301);
  - a repeat on one, not placed on the other: 438,746;
  - not placed on either haplotype: 783,910.

  The pair-label truth, the one both refits were fitted on, labels 32,571,657 mates.
- **Runs** (primary records):
  - CERTA, the refit build (certa md5 8e7ca8511821) with `--intervals --iv-mapq cert --iv-pair all
    --iv-rescue local --mapq pair`, with and without `--t2t`: `truth_refit.sh check` (2026-12-28).
    These are the models and options of `S_t2trefit` and `S_refit`. The two runs place every mate
    the same way; MAPQ differs on 19.47 % of placed mates.
  - minibwa: test B's placements (2026-10-31).
- **Region:** each run's own placement, [POS, POS + 150) overlapping GIAB's
  `alllowmapandsegdupregions` and not its `segdups`.

One change from the plan: it named `B/minibwa.npz` for minibwa, but that file (`truth_eval.py score`)
has no positions. They come from the place file of the same run (`truth_t2t.py place`, 2026-11-04),
whose placed and MAPQ arrays are identical to it. The first report stopped at the missing array,
before writing anything.

## Result

| run | U placed in the region | N: U there at MAPQ >= 5 | N / minibwa's | labelled there at MAPQ >= 5 | / minibwa's | wall | CPU | memory |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| CERTA `--t2t` refit | 2,034,497 | **889,430** | **0.874** | 835,929 | 1.003 | 112 s | 6,568 s | 42.8 GiB |
| CERTA refit, no `--t2t` | 2,034,497 | 971,086 | 0.954 | 834,860 | 1.002 | 62 s | 3,597 s | 21.4 GiB |
| minibwa | 2,049,196 | 1,018,206 | 1.000 | 833,395 | 1.000 | 69 s | 3,367 s | **9.7 GiB** |

The costs are the runs' own, from their logs on galaxy; nothing was timed for this.

**By the plan's rule: no.** N(t2t) / N(minibwa) is 0.874, under the rule's 1.2. In that region the
`--t2t` refit puts 13 % fewer of the left-out reads above MAPQ 5 than minibwa does, while the
labelled reads there are level (1.003). So test B does not show that the models' MAPQ on those
reads makes HG002's low-map excess. The plan's other branch follows: how the reads at the excess
sites are aligned, not their MAPQ.

## Reported, not judged

From [report.md](report.md):
- **Each class of U, in the region at MAPQ >= 5,** the `--t2t` refit against minibwa:
  - a repeat on both haplotypes: 772,351 against 859,781 (0.90);
  - tied or SR on both: 40,337 against 74,613 (0.54), where a MAPQ >= 5 claims more than a tie allows;
  - a repeat on one, not placed on the other: 37,842 against 61,577 (0.61);
  - not placed on either: 79,237 against 96,848 (0.82).
- **Other regions:** 3,436,130 against 3,719,047 in all regions (0.92), and 750,836 against 731,014 in
  segdups (1.03). Without `--t2t`, CERTA counts 31 % more in segdups than minibwa (956,076).
- **`--t2t` both lifts and drops:** of the 889,430 the `--t2t` refit counts in the region, 49,736 are
  below MAPQ 5 without `--t2t`. Another 131,392 counted without `--t2t` drop below 5 with it.
- **What minibwa does with those 889,430:** it counts 840,092 (94.5 %) at the same locus too. It gives
  23,968 a MAPQ below 5 there, and puts 25,319 elsewhere (3,022 of them at MAPQ >= 5).
- **Their tier and MAPQ on GRCh38:**
  - tier: S0 485,466, PR 143,528, S1 99,512, MR 74,488, IV 45,705, R 36,469, SR 4,262;
  - MAPQ: 5-19 33,303, 20-39 41,277, 40-59 556,595, 60 258,255.
- **Labelled mates misplaced at MAPQ >= 5:** the `--t2t` refit 600 per million (19,504), minibwa 779
  (25,325), the refit without `--t2t` 1,064 (34,632). In the region they are 1,428, 2,175 and
  2,760 per million.

## What it means

- Over the whole of test B, the `--t2t` refit gives fewer of the reads its training labels leave out
  MAPQ >= 5 than minibwa does: in low-map regions outside segdups, in every class of them, and in all
  regions together. HG002's 156 extra false-allele reads at its 55 low-map sites are not a sign of a
  general MAPQ excess on such reads. Either a few loci hold them, or they come from how the reads
  are aligned.
- So this test does not support a refit with those reads in.

## Next

The plan's other branch: how the reads at the excess sites are aligned. For the false-allele reads
only CERTA counts there, where in the read the false allele lies, and whether minibwa clips that end
where CERTA aligns it. The site reads of
[truth_2026-12_fp_reads](../truth_2026-12_fp_reads/README.md) hold each record's CIGAR and the base
at the site, so no new mapping is needed.

## Costs of the count

On galaxy, cores 56-63 at nice 10, alongside the WES session's jobs (not timed):
- each haplotype's records (samtools and Python): 215 s wall, 292 s CPU, 0.96 GiB;
- each CERTA run's records: 60 s, 59 s, 0.38 GiB;
- the report: 495 s, 490 s, 4.31 GiB.

## Files

- [PLAN.txt](PLAN.txt): the plan and its rule.
- [report.md](report.md): the output of `truth_left_out.py report`.
- [run.out](run.out): the driver's log (the inputs' md5 sums and sizes, the parsers' counts, the times).
- [run_left_out.sh](run_left_out.sh): the galaxy driver.
- The script: [truth_left_out.py](../../truth_left_out.py).
