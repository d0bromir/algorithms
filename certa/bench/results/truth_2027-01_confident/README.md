# Test B's mates that CERTA places with MAPQ ≥ 20 away from their truth while minibwa is at it (2027-01-01)

The [last study](../truth_2026-12_search_miss/README.md) found 374
labelled test B mates that CERTA places with MAPQ ≥ 20, more than 1 kb from
minibwa's placement, where minibwa is at the truth and CERTA is not (W).
The other way round there were 81 (W′). This study classes the 374 under CERTA's own
objective, checks their certificates against the truth's alignment, and asks
what a cap from the truth's pair would do to their MAPQ.

- **A correction to the last study's README:** it gave 424 and 115. A mate
  that both runs place with MAPQ ≥ 20, more than 1 kb apart, is in both of
  its sets, so 50 of the 424 and 34 of the 115 were counted twice. This run
  confirms those overlaps, and that README is corrected.

**The plan was fixed before the run** ([PLAN.txt](PLAN.txt)). It was
committed with the script and the driver at 13:43:10 UTC (76dcd25), and the
run started on galaxy at 13:44:38 UTC. It fixes the classes, five checks,
the cap and a four-way rule, and that nothing is re-run or tuned after the
results.
- *Added after the results, not in the plan:* what CERTA's own records
  showed of the competing pair, and a closer look at the search misses
  ([below](#what-certas-records-showed)).

## Answer

**By the plan's rule, outcome 2: a far-copy cap is the next lead.**
- **No certificate fails.** XU, the edit certificate (XE, XD, XB, XR) and XS
  hold at all 374 mates and their partners against the truth's alignment.
- **Few are search misses:** 33 (8.8 %), under the rule's half of 187.
- **Most are ties or close calls under CERTA's objective.** The truth's pair
  scores exactly as CERTA's for 153 (40.9 %), and 1–9 below it for 141
  (37.7 %).
- **A cap from the truth's pair brings 239 (63.9 %) below MAPQ 20**, over the
  rule's half. All 153 ties fall to 0. The cap is BWA-MEM's MAPQ with the
  truth's pair as the second best, as `--near-copies cap` does for nearby
  copies.
- **GRCh38 clearly prefers CERTA's placement** (by 10 points or more) for 47
  (12.6 %).
- **minibwa is at the truth there, but cautious:** its MAPQ is 0 for 212 of
  the 374, and below 20 for 324. At the 153 ties it is 0 for 131.
- **The ceiling is small.** The 239 are 1.3 % of CERTA's 18,063 confident
  errors on test B. A cap would also lower the MAPQ of correct mates, which
  only a test at matched N can weigh.

## All confident errors

| run | labelled mates with MAPQ ≥ 20 | confident errors | per million labelled mates | the other run: at the locus, > 1 kb away | at the locus, within 1 kb | not at the locus, within 1 kb | not at the locus, > 1 kb away | unplaced | CPU | memory |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| CERTA | 32,505,000 | **18,063** | **554.6** | 374 (50) | 30 (13) | 17,345 (15,076) | 314 (5) | 0 | 3,704 s | 21.47 GiB |
| minibwa | 32,502,993 | 18,860 | 579.0 | 81 (34) | 30 (14) | 18,640 (15,076) | 101 (5) | 8 (0) | **3,367 s** | **9.66 GiB** |

- *Confident error:* MAPQ ≥ 20, and not at the locus (the truth's contig and
  strand, within 150 bp of its leftmost base). The next five columns say
  where the other run places the mate, within 1 kb of this run's placement
  or not. In brackets: those the other run also places with MAPQ ≥ 20. The
  first of them is W for CERTA and W′ for minibwa.
- *Labelled mates:* 32,571,657, those of the pair-label truth both refits
  were fitted on.
- *Costs:* each run's own /usr/bin/time on galaxy's 64 cores, as in the last
  study. CERTA is main a1567ea (the same CERTA as main 26c97a0), `--intervals
  --iv-pair all --iv-rescue local --mapq pair`, 70 s wall.
- **CERTA has 797 fewer confident errors (4.2 %)** at about as many confident
  mates.
- **W is 2.1 % of CERTA's confident errors.** Most confident errors of both
  runs lie within 1 kb of the other run's placement, and 15,076 are
  confident in both.

### How often each MAPQ level is misplaced

| run | MAPQ 20–29 | 30–39 | 40–49 | 50–54 | 55–59 | 60 | all ≥ 20 | CPU | memory |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| *the share CERTA's level stands for (its Phred)* | *25–32 % (5–6)* | *16–20 % (7–8)* | *5–13 % (9–13)* | *1.3–4 % (14–19)* | *0.013–1 % (20–39)* | *0.01 % (40)* | | | |
| CERTA | 25.0 % of 23,398 | 14.6 % of 12,957 | 5.74 % of 74,760 | 1.42 % of 245,091 | 0.077 % of 2,650,085 | 0.0017 % of 29,498,709 | **0.056 %** of 32,505,000 | 3,704 s | 21.47 GiB |
| minibwa | 25.6 % of 21,077 | 10.3 % of 17,174 | 4.24 % of 113,447 | 1.59 % of 256,343 | 0.49 % of 170,457 | 0.0061 % of 31,924,495 | 0.058 % of 32,502,993 | **3,367 s** | **9.66 GiB** |

- *Misplaced share:* the labelled mates with that MAPQ that are not at the
  locus.
- *The share a level stands for:* `--mapq pair` writes MAPQ =
  kBwaScale[Phred] (certa/pair_model.h), so each MAPQ level stands for a
  range of the model's Phred.
- **On test B, each of CERTA's levels is misplaced at or below the share it
  stands for.** This is not a held-out test: the pair model was fitted on all
  of test B, with test A ([the refit](../truth_2026-12_refit/README.md)).
- **MAPQ ≥ 20 allows up to 32 % misplaced.** 5,857 of the 23,398 mates at
  MAPQ 20–29 are, and 195 of the 374 are among them.

## W under CERTA's objective

Each W mate and its partner were aligned again with CERTA's scores, within
100 bp of the truth and of CERTA's records ([report.md](report.md),
[records.tsv](records.tsv)). V_truth and V_certa are the two pairs' scores,
less 17 for a pair that is not proper. Each mate falls in the first class
that fits:

| class | S0 | S1 | PR | R | IV | MR | all | F: the cap brings it below 20 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| a check fails | | | | | | | **0** | |
| search miss: the truth outscores XL, or the truth's pair scores more | 11 | 8 | 7 | 1 | 3 | 3 | **33** | 31 |
| tie: the pairs score the same | 23 | 25 | 64 | 9 | 1 | 31 | **153** | 153 |
| close: CERTA's pair scores 1–9 more | 5 | 34 | 73 | 1 | 4 | 24 | **141** | 54 |
| clear: CERTA's pair scores 10 or more more | 1 | 11 | 26 | 1 | 2 | 6 | **47** | 1 |
| all | 40 | 78 | 170 | 12 | 10 | 64 | **374** | **239** |

Columns are CERTA's tier at the record; no W mate is in SR, S2, SL or BM.

| class | CERTA's MAPQ: 20–29 | 30–39 | 40–49 | 50–59 | capped: 0 | 1–19 | 20–59 |
|---|---:|---:|---:|---:|---:|---:|---:|
| search miss | 22 | 7 | 2 | 2 | 25 | 6 | 2 |
| tie | 97 | 32 | 23 | 1 | 153 | | |
| close | 65 | 29 | 30 | 17 | | 54 | 87 |
| clear | 11 | 10 | 19 | 7 | 1 | | 46 |
| all | **195** | 78 | 74 | 27 | **179** | 60 | 135 |

The cap is not built, so it has no CPU or memory yet.
- *The cap:* mapq_margin(V_certa − V_truth) when CERTA's pair is proper
  (338 mates), else mapq_se(s_certa, s_truth, L), both as near_cap in
  certa/interval.h. It cuts the model's Phred to the largest level whose
  MAPQ is at most the cap. For a proper pair it keeps MAPQ ≥ 20 only when
  CERTA's pair scores 4 or more above the truth's.
- **minibwa's MAPQ at the same mates**, where it is at the truth: 0 at 131
  of the ties, 54 of the close calls, 17 of the search misses and 10 of the
  clear ones; 20 or more at 8, 24, 7 and 11 of them.
- **Search misses:** 12 are single-end (the truth's alignment outscores XL
  by 1–25; 7 PR, 3 S1, 2 IV). PR certifies the pair and S1 the fewest
  edits, not the mate's score, so these agree with their certificates. 21
  are pair misses ([below](#what-certas-records-showed)).
- **Close:** the cap brings below 20 the 54 whose pairs are proper and differ
  by 1–3. It leaves at 20–59 the 8 with that margin whose CERTA pair is not
  proper, where it compares the mate's own scores, and the 79 that differ by
  4–9.
- **Clear:** the truth's pair scores 10–118 below CERTA's. There GRCh38 fits
  CERTA's placement clearly better than the reads' origin, which genome
  knowledge (`--t2t`) addresses, not a search or a cap.
- **Regions:** 363 of the 374 overlap GIAB's difficult regions, 306 of them
  segmental duplications; 154 lie in the v5.0q benchmark regions.

## What CERTA's records showed

*Added after the results, not in the plan* (from [records.tsv](records.tsv)
and the two SAM files, not committed).
- **PR (64 ties):** the pair certificate's margin, AS plus the partner's AS
  minus XS, is 0 for all 64. It is an input of the pair model (f[9] in
  pair_model.h), and the model still gave Phred 5 or more. XS bounds every
  other proper pair, so a margin of 0 says only that another pair may score
  as well.
  - At all 170 PR mates in W, the margin is at most V_certa − V_truth, and
    equal for 113, as checks a and d imply.
- **MR (31 ties):** XM, the margin to the next pair that place_pair found, is
  0 for all 31, and 1–3 for 21 of the 24 close ones. XM is not a model input:
  adding it changed the held-out misplaced mates by under 2 % (2026-11-20).
  The MR record's MAPQ, an input of the model, is BWA-MEM's max(q_se,
  min(q_pe, q_se + 40)) (interval.h). It keeps the mate's single-end MAPQ
  when the pair's own MAPQ q_pe is 0.
- **S0 and S1 (48 ties):** XB is 2 or more for 20, another locus with the
  same fewest edits.
- **16 of the 33 search misses have a partner CERTA left unmapped.**
  - The partner has no truth. Its best alignment in the proper window of
    the mate's truth scores −1 to 50, and below 30 (BWA-MEM's -T, under
    which CERTA reports nothing) for 13 of them.
  - 15 of the 16 are pair misses. For 14 of those the mate scores the same
    at both loci, and CERTA's record certifies the tie itself (S0 or S1 with
    XB = 2 and XD = XE). Its MAPQ there is 22–27 (Phred 5–6), where an even
    two-way tie would be Phred 3.
  - For 12 of the 14, the partner's alignment at the truth scores below 30.
    They count as pair misses only by the 17-point unpaired penalty, against
    a partner too weak to report. Without them, 21 search misses are left.
- **So a first form of the cap may need no new search for PR, MR and the
  tied S0 and S1 records:** their tags already show the competitor. Whether
  such a cap lowers more misplaced mates than correct ones below 20 is what
  the test at matched N measures.

## Runs and checks

- **Inputs** (md5s in [run.out](run.out)): the last study's test B run (B.bam
  b879a1c7f8f4, its parse run.npz 1bd7557381a0, certa 333d07e303f5), the
  truth f72b559dfdc4, minibwa's placements 0bf7bd344be2.
- **Mapped again:** the 288 pairs that hold a W mate (576 reads), with the
  same options and `--feature-tags`, on 16 threads: 0.73 s wall, 1.37 s CPU,
  20.51 GiB, the index ([sub.time](sub.time), [sub.log](sub.log)).
- **Galaxy:** the WES session had freed it; load 2.51 and 215 GiB available at
  the start. Timeline ([run.out](run.out)): context 13:44:47, select
  13:44:52, extract 13:44:54, mapping 13:45:47, score 13:45:48, done
  13:45:52 UTC.
- **Checks** ([report.md](report.md)):
  - a. The window check fails for 0 of 559 records, and the edit DP (e_certa
    = XE) for 0 of 171 S0 and S1 records;
  - b–d. XU, the edit certificate and XS fail at 0 W mates;
  - e. all 576 records mapped again equal B.bam's, apart from XO, XN and XM;
  - the proper-pair rule on the realigned starts agrees with flag 0x2 for all
    357 W mates with a mapped partner.
- **Seen** (in the plan, not in the rule): for 82 of the 118 S0 and S1 mates,
  the model's gap input was at most the truth's edit gap. It is not defined
  for the other tiers, whose XE is −1.
- **The script** ([truth_confident.py](../../truth_confident.py)) was tested
  before the run on a synthetic genome with every class, a failure of each
  check and the cap. One and two workers gave the same records.

## Files

- [PLAN.txt](PLAN.txt): the plan.
- [run_confident.sh](run_confident.sh): the galaxy driver.
- [context.md](context.md): `truth_confident.py context`, both runs'
  confident errors and misplaced shares.
- [report.md](report.md): `truth_confident.py score`'s report, with the
  rule's verdict.
- [records.tsv](records.tsv): the 374 W mates, with their class, tier,
  MAPQs, scores and edits at both loci, the partner's, the capped MAPQ and
  strata.
- [names.txt](names.txt): the 288 pairs.
- [run.out](run.out), [sub.log](sub.log), [sub.time](sub.time): the logs
  (paths under the home folder as `~`).
