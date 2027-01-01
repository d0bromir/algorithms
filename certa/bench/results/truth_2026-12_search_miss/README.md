# Test B's mates that minibwa places with MAPQ ≥ 20 and CERTA elsewhere, against the truth (2026-12-31)

On HG002's variant-calling subset, 51,787 reads that minibwa places with
MAPQ ≥ 20 were elsewhere in CERTA. They were judged against minibwa: 24 k
looked like search misses under CERTA's objective, and 28 k scored as well
where CERTA put them ([VALIDATION_RESULTS.md](../../VALIDATION_RESULTS.md#reads-certa-lost)).
The subset has no truth, so this study takes the same kind of mates on test B
(19,943,583 real HG002 NovaSeq X pairs) and judges them by its truth.

**The plan was fixed before the run** ([PLAN.txt](PLAN.txt)). It was
committed with the script and the driver at 19:01:57 UTC (278fdbf) and the
run started on galaxy at 19:03:01 UTC. It fixes the runs, the classes of the
mates CERTA has wrong, two checks and a three-way rule. It also fixes that
nothing is re-run or tuned after the results.
- *Added after the results, not in the plan:* each mate's class in HG002's own
  genome ([own_genome.py](own_genome.py), [below](#why-the-truth-judges-so-few)),
  and a check of the labelled mates CERTA leaves unmapped
  ([below](#what-it-leaves)).

## Answer

**By the plan's rule, outcome 3: the lead closes.**
- **Few have a truth.** Of the 63,544 mates minibwa places with MAPQ ≥ 20 and
  CERTA elsewhere, the truth judges 388 (0.6 %).
- **Who is right there:** minibwa is at the locus for 198 (51.0 %), under
  the rule's 2/3. CERTA is there for 81 (20.9 %), and neither for 109
  (28.1 %).
- **What a better search could fix:** 38 of the 198 (19.2 %), or 1.2 per
  million labelled mates. Those are the mates CERTA left unplaced, the
  single-end misses and the pair misses. For the rest, CERTA's own pair
  scores at least as well under its objective, or the partner has no truth.

| run | labelled mates at the locus | away from the locus | confident where the other run is elsewhere | of those, labelled | at the locus there: this run | the other run | neither | CPU | memory |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| CERTA | **32,520,979 (99.844 %)** | **50,678** | 64,639 | 1,512 | 824 | 374 | 314 | 3,704 s | 21.47 GiB |
| minibwa | 32,518,347 (99.836 %) | 53,310 | 63,544 | 388 | 198 | 81 | 109 | **3,367 s** | **9.66 GiB** |

- *The truth:* the pair-label truth both refits were fitted on, with
  32,571,657 labelled mates.
- *At the locus:* the truth's contig and strand, within 150 bp of its leftmost
  base.
- *Confident where the other run is elsewhere:* MAPQ ≥ 20, while the other
  run has no placement, another contig, or a placement more than 1 kb away.
  For minibwa these are the lost mates; for CERTA, the reverse set.
- *Costs:* each run's own /usr/bin/time, on galaxy's 64 cores.
  - CERTA: main a1567ea, `--intervals --iv-pair all --iv-rescue local --mapq
    pair`, writing SAM into samtools' BAM. 70 s wall.
  - minibwa: its test B run of 2026-10-31.
- **The reverse set is as large.** CERTA places 64,639 mates with MAPQ ≥ 20
  where minibwa is elsewhere. Of the 1,512 with a truth, CERTA is at the
  locus for 824, minibwa for 374.
- **The M mates lie in difficult regions:** 184 of the 198, and 127 of them
  in segmental duplications.

## The M mates under CERTA's objective

Each mate minibwa places at the locus and CERTA elsewhere (M) is realigned
with CERTA's scores within 100 bp of its truth (s_truth) and of CERTA's
record (s_certa), and so is its partner. It falls in the first class that
fits ([report.md](report.md), [records.tsv](records.tsv)):

| class | S0 | S1 | PR | R | IV | MR | none | all |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| unplaced by CERTA | | | | | | | 10 | **10** |
| single-end miss (s_truth > XL) | | 4 | 2 | | 13 | 2 | | **21** |
| partner without a truth | 1 | 9 | 9 | 1 | 8 | 24 | | **52** |
| pair miss (the truth's pair scores more) | | | | | 2 | 5 | | **7** |
| CERTA's pair scores as well | 3 | 29 | 24 | 4 | 23 | 25 | | **108** |

Columns are CERTA's tier at the record; no M mate is in SR, S2, SL or BM.
- **Fixable (the first, second and fourth classes): 38.** The rule needed at
  least 1,000 of them and half of M.
- **Unplaced:** the 10 reads align poorly even at their truth (s_truth 25–68).
  - For 3, the truth's alignment scores 25–26, and CERTA's XL equals it. That
    is below the 30 that CERTA reports (BWA-MEM's -T, `kMinScore`). CERTA's
    score counts the clip penalties, and BWA-MEM's AS does not.
  - For the other 7 (s_truth 45–68), CERTA found nothing as good: XL 12–19,
    or none.
- **Single-end misses:** 13 of the 21 are in tier IV, where tier R's bands did
  not reach the truth. s_truth exceeds XL by 1–4 for 7, by 5 for 3, by 6–9 for
  2, and by 10 or more for 9.
  - The 4 in S1 are consistent with the certificate. S1 certifies the fewest
    edits, not CERTA's score, and s_truth stays within XU.
- **Pair misses:** the truth's pair scores 1–4 more for 2, and 10 or more
  for 5.
- **CERTA's pair scores as well:** the scores tie for 17. CERTA's pair scores
  1–4 more for 49, 5–9 more for 26, and 10 or more for 16. There GRCh38
  holds a copy that fits the pair at least as well as its origin does.
- **CERTA's MAPQ at the 198:** 0 for 29, 1–4 for 69, 5–19 for 50 and 20–59
  for 50. For the 81 mates where minibwa is the one away from the truth, its
  MAPQ is 20–59 for 77 and 60 for 4.

## Why the truth judges so few

*Added after the results, not in the plan* ([own_genome.md](own_genome.md)).
Each mate is classed by CERTA's certified records on HG002's two haplotype
genomes, as in [truth_2026-12_left_out](../truth_2026-12_left_out/README.md):

| set | mates | labelled | no linear truth | unique on a haplotype, unlabelled by the other rules | a repeat on both haplotypes | a repeat on one, not placed on the other | placed on neither | the confident run's CPU | its memory |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| lost (minibwa confident, CERTA elsewhere) | 63,544 | 388 | 765 | 6,874 | **25,545** | 6,871 | **23,096** | 3,367 s | 9.66 GiB |
| reverse (CERTA confident, minibwa elsewhere) | 64,639 | 1,512 | 389 | 2,938 | **38,839** | 8,458 | 12,499 | 3,704 s | 21.47 GiB |
| all of test B | 39,887,166 | 32,571,657 | 28,201 | 1,244,642 | 4,728,895 | 438,746 | 783,910 | | |

The 5 and 4 excluded mates of the two sets are not shown.
- **Two thirds of the lost mates have no origin the labels can certify.** For
  40 % (25,545), the best placement on each haplotype is a repeat by the label
  rule's margins (2 edits for a mate, 10 points for a pair). Another 36 %
  (23,096) are placed on neither haplotype.
- **In each direction, the other aligner is cautious on the repeats.**
  - At the 25,545 lost mates that are repeats on both haplotypes, CERTA's
    MAPQ is below 5 for 21,344 (84 %).
  - At the 38,839 such mates of the reverse set, minibwa's is below 5 for
    32,261 (83 %).
- **Over all of test B, the two place about as many mates of each class with
  MAPQ ≥ 20:**

| mates with MAPQ ≥ 20 | labelled | unique on a haplotype, unlabelled by the other rules | a repeat on both haplotypes | a repeat on one, not placed on the other | placed on neither | CPU | memory |
|---|---:|---:|---:|---:|---:|---:|---:|
| CERTA | 32,505,000 | 1,082,262 | 2,760,129 | 135,637 | 383,459 | 3,704 s | 21.47 GiB |
| minibwa | 32,502,993 | 1,098,246 | 2,735,288 | 150,682 | 417,727 | **3,367 s** | **9.66 GiB** |
| *all mates of the class* | *32,571,657* | *1,244,642* | *4,728,895* | *438,746* | *783,910* | | |

- **What this suggests for the 51,787 on the subset:** they counted where two
  aligners disagree more than where CERTA's search failed. On test B, where
  the truth can judge, few such mates are search misses. Most are reads whose
  origin HG002's own genome does not certify. There each aligner is confident
  where the other is not, about equally often.

## What it leaves

- **CERTA leaves 104 labelled mates unmapped (minibwa 34): 98 with an edit
  label, 6 with a pair label.**
  - The five builds of 2026-11 whose test B placements are saved on galaxy
    left 92–98 of the same 98 unmapped, the seed votes' and the alternatives'
    among them. So this is not new.
  - VALIDATION_RESULTS.md's "No mate with a truth is left unplaced" (seed
    votes, 2026-11) counted only the mates those fixes placed differently. It
    is corrected there.
- **The 21 single-end misses and 7 pair misses** are 0.9 per million labelled
  mates. 13 single-end misses are in tier IV, beyond tier R's bands, as at
  the 141 records whose nearby alignment outscores their own
  ([truth_2026-12_near_above](../truth_2026-12_near_above/README.md)).
- **Confident errors where the other run is right.**
  - Where the truth judges the two sets, CERTA has MAPQ ≥ 20 at 374 mates
    away from their truth while minibwa is at it: the reverse set's M. The
    lost set's 50 such mates, where minibwa's MAPQ is also ≥ 20, are among
    them.
  - minibwa does the same at 81, the lost set's C. The reverse set's 34 such
    mates, where CERTA's MAPQ is also ≥ 20, are among them.
  - *Corrected 2027-01-01:* this said 424 (50 + 374) and 115 (81 + 34). A
    mate that both runs place with MAPQ ≥ 20, more than 1 kb apart, is in
    both sets, so those 50 and 34 were counted twice.
  - The plan classed only the lost set's M mates under CERTA's objective.
    The 374 are classed in
    [truth_2027-01_confident](../truth_2027-01_confident/README.md): 33 are
    search misses, and for 294 the truth's pair scores within 9 points of
    CERTA's.

## Runs and checks

- **Build:** main a1567ea's sources plus this study's bench files (278fdbf),
  built on galaxy (certa md5 333d07e303f5).
  - The first upload of the sources had its text files' line endings
    converted by git (core.autocrlf), and the plan's md5 there differed from
    the commit's.
  - The sources were uploaded again without the conversion before anything
    ran. The run's log has the committed plan's md5 (bdaa6ab402c3), and no C++
    source carries a CR.
- **Galaxy:** the WES session had freed it. At the start: load 0.86, 215 GiB
  available. Timeline ([run.out](run.out)): build 19:04:04, mapping 19:04:34,
  parse 19:05:44, select 19:10:34, extract 19:10:37, score 19:10:56, done
  19:11:02 UTC.
- **Inputs (md5, [run.out](run.out)):**
  - the truth f72b559dfdc4;
  - minibwa's placements 0bf7bd344be2, and its time file 42968a8f2378;
  - B_1.fq bd7091ed4e0c, B_2.fq 571ecfb85208.
- **Checks ([report.md](report.md)):**
  - every mate has a primary record (39,887,166);
  - no record of the 159 selected pairs is missing;
  - the window check fails for 0 records (s_certa ≥ the record's own CIGAR's
    score);
  - the bound check fails for 0 M mates (s_truth ≤ XU);
  - the proper-pair rule agrees with CERTA's flag 0x2 on 199,968 of the first
    200,000 placed pairs.
- **The script** ([truth_search_miss.py](../../truth_search_miss.py)) was
  tested before the run on a synthetic genome with each class and a bound
  failure. One and two workers gave the same records.
- **own_genome.py** ran twice after the results; the second run added the
  per-class totals. The first run's tables are the same in the second
  ([own_genome.time](own_genome.time): 6.2 s CPU, 2.4 GiB).

## Files

- [PLAN.txt](PLAN.txt): the plan.
- [run_search_miss.sh](run_search_miss.sh): the galaxy driver.
- [report.md](report.md): `truth_search_miss.py score`'s report, with the
  rule's verdict.
- [records.tsv](records.tsv): the 198 M mates, with their class, tier, MAPQs,
  scores (s_truth, s_certa, XL, XU, AS, the partner's s_truth and s_certa),
  V_truth − V_certa and strata.
- [own_genome.py](own_genome.py), [own_genome.md](own_genome.md): the classes
  in HG002's own genome (added after the results).
- [run.out](run.out), [B.log](B.log), [B.time](B.time),
  [own_genome.time](own_genome.time): the logs (paths under the home folder as
  `~`).
