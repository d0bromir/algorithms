# `--far-copies cap`: a MAPQ cap from other pairs elsewhere, not adopted (2027-01-01)

[truth_2027-01_confident](../truth_2027-01_confident/README.md) looked at
the 374 test B mates that CERTA places with MAPQ ≥ 20 away from their truth,
where minibwa is at it. For 294 of them the truth's pair scores within 9
points of CERTA's pair. By that study's rule, a far-copy cap came next.

`--far-copies cap` caps a mate's MAPQ at BWA-MEM's formula, with a second
best taken from the pairs CERTA already finds: the best other proper pair in
which this mate lies elsewhere. Its score is written as XJ, and S is the
pair's two AS summed. `--near-copies cap` does the same for nearby copies.
This test asks whether the cap lowers confident misplacements on held-out
reads without costing DeepVariant's calls or much CPU.

**The plan was fixed before any galaxy run** ([PLAN.txt](PLAN.txt)). It
was committed with the code at 15:28:46 UTC (ed30a28). Galaxy's build
started at 15:34:14 and the first mapping at 15:43:48. The plan fixes:
- the runs and checks;
- a three-part rule for each configuration;
- that nothing is re-run or tuned after seeing the results.

## Verdict

| configuration | records | (1) test H, misplaced summed over four N | (2) HG002 v5.0q errors | held out, summed | (3) CPU: HG002, HG005, HG001 | memory | rule |
|---|---|---|---|---|---|---|---|
| without `--t2t` | MAPQ alone changed | 24,937 → 25,704 | 3,496 → 3,527 | 4,248 → 4,278 | +0.22 %, −0.03 %, +0.44 % | +0.02 %, +0.02 %, −0.00 % | **fails** (1) and (2) |
| with `--t2t` | MAPQ alone changed | 12,813 → 17,550 | 3,269 → 3,398 | 3,903 → 3,985 | +0.00 %, +0.06 %, +0.12 % | +0.08 %, +0.04 %, +0.04 % | **fails** (1) and (2) |

- *Held out:* HG005 v4.2.1, HG001 v4.2.1 and HG001 Platinum Pedigree.
- *The rule:*
  - (1) also allows no N to rise by more than 1 %. At 99.75 % of the
    labelled mates, the misplaced rise by 4.65 % and 47.5 %.
  - (2) allows none of the three held-out truths to rise by more than 1 %.
    HG005 rises by 2.32 % and 4.82 %.
  - [vc/far_rule.py](../../vc/far_rule.py) applied it
    ([rule.out](rule.out)).

- **Not adopted.** The cap fails (1) and (2) in both configurations and
  passes only (3). As the plan fixes, the option goes: the same pull request
  removes its code again, and ed30a28 keeps it.
- **Outside chrX's PARs, the labelled ties it lowers are coin tosses.**
  (Corrected on 2027-01-02. This said the cap lowers mates that are mostly
  placed right.)
  - On test H it lowers MAPQ on 1,198,140 mates (921,191 with `--t2t`).
    95.5 % of them are exact ties (S − XJ = 0; 85.9 % with `--t2t`). 93 %
    go from MAPQ 1–19 to below 10 (76 %).
  - Of the labelled mates it lowers, 71 % are at their truth (74 % with
    `--t2t`). But 25,504 of these 61,652 lie in chrX's pseudo-autosomal
    regions (PARs), where a mate is right on either copy
    ([below](#test-h-without-the-par-labels-post-hoc-2027-01-02)).
  - Outside the PARs, 50.3 % are at their truth (18,168 of 36,148), as
    ties between two copies should be. With `--t2t` it is 59.2 % (24,741
    of 41,806).
  - So at the largest N the ranking got worse because the cap moved PAR
    mates below the rest. Scored without their labels, the cap lowers
    test H's misplaced at every N but one, where they are equal, without
    `--t2t`.
- **DeepVariant misses more true SNVs in segmental duplications.** On
  HG002 against v5.0q, the missed SNVs there rise from 463 to 561 and the
  false ones fall from 101 to 71; with `--t2t`, 394 → 550 and 73 → 51.
  - DeepVariant keeps only reads with MAPQ ≥ 5 (`make_examples`' default),
    so a mate set to 0 no longer counts.
  - Capped, CERTA's segdup errors (789 and 758) are about minibwa's (784)
    and BWA-MEM2's (789). So CERTA's lead in segmental duplications comes
    from the MAPQ its pair model gives such ties.
- **It does remove confident errors, at a price.** At each run's own
  MAPQ ≥ 20 on test H:
  - The misplaced mates fall from 16,249 to 15,496 without `--t2t`, and
    from 10,723 to 8,312 with it.
  - But 2,103 and 18,463 labelled mates fall below 20, and only 36 % and
    13 % of them were misplaced. Outside chrX's PARs (454 and 4,368 of
    them are inside), 46 % and 17 % were.
- **It costs almost nothing:** at most +0.44 % CPU and +0.08 % peak
  memory on the subsets. It adds no search pass: it reuses the pairs that
  the pair certificate and `place_pair` already find.

## Test H, held out

HG005's 19,984,082 pairs, scored against its pair labels (30,792,296
labelled mates) by [truth_far.py](../../truth_far.py) score
([H.md](H.md), [H_t2t.md](H_t2t.md)):
- *Misplaced:* a mate not on its truth's contig and strand within 150 bp
  of the truth's leftmost base.
- *Each N:* the misplaced among each run's N most confident placed
  labelled mates, with the boundary MAPQ pro rata. N is the given share of
  the labelled mates.
- *MAPQ ≥ 20:* each run's own confident mates and how many of them are
  misplaced.

| run | 99.75 % | 99.29 % | 98 % | 95 % | sum | mates at MAPQ ≥ 20 | misplaced | CPU | memory |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| CERTA `--mapq pair` | **18,097.3** | 4,853.5 | 1,535.1 | 451.4 | **24,937.3** | 30,706,589 | 16,249 | 4,254 s | 24.78 GiB |
| + `--far-copies cap` | 18,939.2 | **4,785.4** | **1,528.4** | 451.4 | 25,704.4 | 30,704,486 | **15,496** | 4,247 s | 21.50 GiB |
| CERTA `--mapq pair --t2t` | **10,026.9** | 2,035.7 | 589.6 | 161.2 | **12,813.3** | 30,718,348 | 10,723 | 7,922 s | 42.81 GiB |
| + `--far-copies cap` | 14,790.7 | **2,009.8** | **588.5** | 161.2 | 17,550.2 | 30,699,885 | **8,312** | 7,927 s | 42.80 GiB |
| minibwa | 19,865.9 | 6,055.3 | 1,606.1 | 1,542.6 | 29,070.0 | 30,707,040 | 17,036 | 3,741 s | 10.09 GiB |
| BWA-MEM2 | 19,480.3 | 6,263.1 | 4,691.5 | 4,547.9 | 34,982.9 | 30,720,348 | 21,362 | 17,300 s | 32.94 GiB |

- *The four N:* 30,715,315, 30,573,671, 30,176,450 and 29,252,681 mates.
- *CPU and memory:* user + system time and peak memory of each mapping on
  galaxy, `-t 64` on cores 0–63.
  - The first run, without the cap, read the reads cold: 112 s to read
    against 6 s, and 51 s waiting on output. So its peak memory is 3.3 GiB
    higher, not because of the cap. The subsets below measure the cap's
    memory.
  - minibwa's and BWA-MEM2's are earlier runs, on another host state.
- **At the off run's own MAPQ levels** (the N of its mates at or above
  each):
  - Without `--t2t`, the cap's ranking is a little better: 16,249 →
    16,126 misplaced at MAPQ ≥ 20 and 8,903 → 8,635 at MAPQ ≥ 40.
  - With `--t2t` it is worse: 10,723 → 16,727 and 5,436 → 5,618.
  - At MAPQ 60, nothing changes (238 and 131).
- **The mates it lowers, by tier** (without `--t2t`): PR 859,728, MR
  225,161, IV 62,803, R 18,423, S0 14,958, S1 14,797 and SR 2,270.
  - Single-end certificates (S0, S1) are lowered where their pair went
    through `place_pair`.
  - No mate at MAPQ 60 is lowered without `--t2t`, and 9 are with it.
- **Most other pairs found tie:** 63 % of the mates with XJ are exact ties,
  and a further 29 % are 5 points apart (S − XJ = 5, one mismatch's worth).
  - 1,465 of the mates with XJ (0.07 %) have XJ above S; this was not
    looked into. The cap gives those MAPQ 0.

## Test H without the PAR labels (post hoc, 2027-01-02)

The tie-label check ([truth_2027-01_ties](../truth_2027-01_ties/README.md))
found where test H's right ties come from.
- **25,977 of test H's labelled mates lie in chrX's PARs,** 25,531 of them
  at exact ties.
  - Ensembl's chrY carries the same sequence there. The scoring moves a
    placement in a Y PAR to X (truth_lift.py's `par_to_x`), as GIAB's
    analysis set masks chrY's PARs. So such a mate is at its truth on
    either copy.
  - CERTA's pair model gives them a median MAPQ of 16, and the cap lowers
    25,504 of them.
- **Scored again without those labels** (the same runs, so the same costs;
  [H_nopar.md](../truth_2027-01_ties/diag/H_nopar.md),
  [H_t2t_nopar.md](../truth_2027-01_ties/diag/H_t2t_nopar.md)):

| run | 99.75 % | 99.29 % | 98 % | 95 % | sum | mates at MAPQ ≥ 20 | misplaced | CPU | memory |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| CERTA `--mapq pair` | 12,212.7 | 4,407.6 | 1,439.0 | 444.1 | 18,503.4 | 30,705,957 | 16,232 | 4,254 s | 24.78 GiB |
| + `--far-copies cap` | **11,940.4** | **4,358.9** | **1,432.9** | 444.1 | **18,176.4** | 30,704,308 | **15,481** | 4,247 s | 21.50 GiB |
| CERTA `--mapq pair --t2t` | **6,466.8** | 1,828.3 | 539.6 | 159.1 | **8,993.8** | 30,713,857 | 10,686 | 7,922 s | 42.81 GiB |
| + `--far-copies cap` | 6,519.0 | **1,809.6** | **538.6** | 159.1 | 9,026.3 | 30,699,762 | **8,300** | 7,927 s | 42.80 GiB |
| minibwa | 12,451.0 | 5,117.6 | 1,587.0 | 1,538.4 | 20,694.1 | 30,707,023 | 17,021 | 3,741 s | 10.09 GiB |
| BWA-MEM2 | 12,676.0 | 5,236.4 | 4,680.7 | 4,537.4 | 27,130.4 | 30,720,327 | 21,342 | 17,300 s | 32.94 GiB |

- *The four N:* the same shares of the 30,766,319 labelled mates left:
  30,689,403, 30,547,878, 30,150,993 and 29,228,003.
- **Without `--t2t` the cap would pass (1):** the misplaced fall at every N
  but the last, where they are equal (−2.23 %, −1.10 %, −0.42 %, 0.00 %;
  −1.77 % summed).
- **With `--t2t` it would still fail (1), narrowly:** summed they rise by
  0.36 %, at 99.75 % by 0.81 %. At the off run's own MAPQ ≥ 20 they rise
  from 10,686 to 14,075.
- **The verdict stands.** DeepVariant's errors, rule (2), rose in both
  configurations, and its targets hold no PAR interval. This re-scoring is
  post hoc and changes no rule.
- **The PAR labels also widen CERTA's lead at the largest N.** At 99.75 %,
  CERTA without `--t2t` has 12,213 misplaced against minibwa's 12,451
  here, and 18,097 against 19,866 with the labels.

## DeepVariant errors, CPU and memory

FN + FP of PASS calls on the targets ([vc_errors_far.md](vc_errors_far.md)
has the strata; [errors.tsv](errors.tsv) the totals):
- *CERTA's CPU and memory:* user + system time and peak memory of mapping
  the subset on galaxy, `-t 64` on cores 0–63. Each cap run is timed
  against an off run of the same build, mapped just before it.
- *CERTA's errors without the cap* are S_near's and S_t2tnear's
  ([truth_2026-12_near](../truth_2026-12_near/README.md)), whose records
  the off runs write unchanged.
- *minibwa's and BWA-MEM2's:* their 30× pass.

HG002, the calibration genome:

| run | v5.0q SNV | v5.0q indel | v5.0q total | CMRG SNV | CMRG indel | CMRG total | v4.2.1 total | CPU | memory |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| CERTA `--mapq pair` | 1,737 | 1,759 | 3,496 | 744 | 283 | 1,027 | 700 | 3,467 s | 21.50 GiB |
| + `--far-copies cap` | 1,773 | 1,754 | 3,527 | 809 | 285 | 1,094 | 725 | 3,474 s | 21.50 GiB |
| CERTA `--mapq pair --t2t` | **1,523** | **1,746** | **3,269** | **643** | **266** | **909** | **517** | 5,993 s | 42.85 GiB |
| + `--far-copies cap` | 1,639 | 1,759 | 3,398 | 766 | 273 | 1,039 | 634 | 5,993 s | 42.88 GiB |
| minibwa | 1,745 | 1,775 | 3,520 | 800 | 278 | 1,078 | 717 | 75,512 s (30×) | **9.5 GiB** |
| BWA-MEM2 | 1,761 | 1,848 | 3,609 | 805 | 291 | 1,096 | 703 | 333,333 s (30×) | 34.6 GiB |

HG005, held out:

| run | v4.2.1 SNV | v4.2.1 indel | v4.2.1 total | CPU | memory |
|---|---:|---:|---:|---:|---:|
| CERTA `--mapq pair` | 582 | 65 | 647 | 3,274 s | 21.51 GiB |
| + `--far-copies cap` | 596 | 66 | 662 | 3,273 s | 21.52 GiB |
| CERTA `--mapq pair --t2t` | **490** | 70 | **560** | 5,850 s | 42.86 GiB |
| + `--far-copies cap` | 521 | 66 | 587 | 5,854 s | 42.87 GiB |
| minibwa | 543 | **63** | 606 | 75,787 s (30×) | **9.0 GiB** |
| BWA-MEM2 | 553 | 73 | 626 | 335,649 s (30×) | 34.7 GiB |

HG001, held out:

| run | v4.2.1 SNV | v4.2.1 indel | v4.2.1 total | PP SNV | PP indel | PP total | CPU | memory |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| CERTA `--mapq pair` | 595 | 102 | 697 | 1,845 | 1,059 | 2,904 | 3,155 s | 21.40 GiB |
| + `--far-copies cap` | 556 | 106 | 662 | 1,897 | 1,057 | 2,954 | 3,169 s | 21.40 GiB |
| CERTA `--mapq pair --t2t` | 533 | **101** | 634 | **1,674** | **1,035** | **2,709** | 5,881 s | 42.73 GiB |
| + `--far-copies cap` | **477** | 102 | **579** | 1,780 | 1,039 | 2,819 | 5,888 s | 42.75 GiB |
| minibwa | 547 | 106 | 653 | 1,956 | 1,060 | 3,016 | 74,330 s (30×) | **9.7 GiB** |
| BWA-MEM2 | 543 | 102 | 645 | 1,957 | 1,060 | 3,017 | 333,033 s (30×) | 33.7 GiB |

(PP: Platinum Pedigree v1.2.1.)

- **The same pattern in every genome and truth: fewer false SNV calls,
  more missed SNVs.**
  - False SNV calls fall, for example HG001 against v4.2.1 from 139 to 96
    (160 → 96 with `--t2t`).
  - Missed SNVs rise, for example HG002 against v5.0q from 1,373 to 1,454
    (1,184 → 1,336).
  - Only on HG001 against v4.2.1 do the false calls fall more than the
    missed ones rise. On the same genome against Platinum Pedigree they do
    not (2,904 → 2,954 and 2,709 → 2,819).
- **Where:** almost all in segmental duplications and the other difficult
  regions. Outside them, no truth moves by more than 3 errors.

Segmental duplications, HG002 against v5.0q:

| run | missed SNVs | false SNVs | indel errors | segdup errors | CPU | memory |
|---|---:|---:|---:|---:|---:|---:|
| CERTA `--mapq pair` | 463 | 101 | 162 | 726 | 3,467 s | 21.50 GiB |
| + `--far-copies cap` | 561 | 71 | 157 | 789 | 3,474 s | 21.50 GiB |
| CERTA `--mapq pair --t2t` | **394** | 73 | **146** | **613** | 5,993 s | 42.85 GiB |
| + `--far-copies cap` | 550 | **51** | 157 | 758 | 5,993 s | 42.88 GiB |
| minibwa | 556 | 71 | 157 | 784 | 75,512 s (30×) | **9.5 GiB** |
| BWA-MEM2 | 548 | 82 | 159 | 789 | 333,333 s (30×) | 34.6 GiB |

Capped, CERTA misses about as many segdup SNVs as minibwa and BWA-MEM2,
which give such ties MAPQ 0 by design. CMRG, HG005 and HG001 against
Platinum Pedigree show the same in their segmental duplications
([vc_errors_far.md](vc_errors_far.md)).

## What the cap does to the subsets' records

| subset | mapped records | with XJ | MAPQ lowered | with `--t2t` | CPU the cap adds | with `--t2t` | memory the cap adds | with `--t2t` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| HG002 | 19,214,635 | 851,582 (4.43 %) | 351,042 (1.83 %) | 207,513 (1.08 %) | +8 s (+0.22 %) | +0 s (+0.00 %) | +0.02 % | +0.08 % |
| HG005 | 19,531,538 | 839,248 (4.30 %) | 340,274 (1.74 %) | 200,775 (1.03 %) | −1 s (−0.03 %) | +4 s (+0.06 %) | +0.02 % | +0.04 % |
| HG001 | 19,475,538 | 1,095,053 (5.62 %) | 425,427 (2.18 %) | 204,798 (1.05 %) | +14 s (+0.44 %) | +7 s (+0.12 %) | −0.00 % | +0.04 % |

- *The records* ([far/](far/), by [vc/far_records.py](../../vc/far_records.py)):
  each cap CRAM differs from its off run only in MAPQ, XQ, XP and XJ.
  MAPQ never rises, it falls only with XJ, and XQ stays at or below MAPQ.
  The tiers each lowers are in the same files.
- *With `--t2t`, fewer records are lowered* from the same pairs: the T2T
  gate has already set many of them low.
- *CPU and memory:* each cap run timed right after its off run, as in
  the DeepVariant tables. The off runs took 0.1–0.6 % less CPU
  than 12-31's runs of the same records
  ([truth_2026-12_near_fast](../truth_2026-12_near_fast/README.md)), so
  galaxy was in about the same state.

## Test B and PR 184's mates

Test B (HG002, in the pair models' training set), without `--t2t`
([B.md](B.md)):

| run | 99.75 % | 99.29 % | 98 % | 95 % | sum | mates at MAPQ ≥ 20 | misplaced | CPU | memory |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| CERTA `--mapq pair` | 14,254.8 | 4,767.1 | 1,589.4 | **646.1** | 21,257.4 | 32,505,000 | 18,063 | 3,699 s | 21.48 GiB |
| + `--far-copies cap` | **14,016.2** | **4,717.1** | **1,583.1** | **646.1** | **20,962.4** | 32,503,099 | **17,242** | 3,714 s | 21.49 GiB |
| minibwa | 14,848.3 | 6,499.2 | 1,952.7 | 1,893.0 | 25,193.2 | 32,502,993 | 18,860 | 3,367 s | 9.66 GiB |

- **In-sample, rule (1) would hold.** The sum falls by 1.4 %, and none of
  the four N rises. It fails on held-out HG005, the reads the rule judges.
- **The 374 mates of
  [truth_2027-01_confident](../truth_2027-01_confident/README.md):**
  - XJ is on 267 of them, and the cap brings 201 below MAPQ 20 (144 to
    MAPQ 0).
  - By tier: PR 89 of 170, MR 49 of 64, S1 34 of 78, S0 21 of 40, R 7 of 12
    and IV 1 of 10.
  - A cap from the truth's own pair would have brought 239 below 20.

## Runs and checks

- **Build:** ed30a28 (main b42f0f2 plus the change). Galaxy's copy of the
  sources came from `git archive` of ed30a28 and was built with
  `-DCERTA_CUDA=OFF` ([build.log](build.log); certa md5 `f2807e21…`). The
  scripts and truths it read have the md5s in [run.out](run.out).
- **Mappings** ([run.out](run.out), by
  [vc/far_run.sh](../../vc/far_run.sh) and
  [vc/dv_final.sh](../../vc/dv_final.sh)):
  - *The subsets*, the timed part (15:43:48–16:18:08 UTC): `-t 64` on cores
    0–63, samtools on cores 64–95. Each genome's subset was mapped four
    times back to back: off, then cap, without and then with `--t2t`. The
    subsets were built again from the target records and match 12-31's
    ([subsets.md5](subsets.md5)). Times and logs are in [vc/](vc/).
  - *Tests H and B* (16:18:08–16:28:54 UTC), into BAMs, the same way. Their
    times and logs are in [maps/](maps/).
- **Records** (samtools 1.24, 16:28:54–17:24:19 UTC):
  - Every off CRAM decodes to the same records as its counterpart from
    truth_2026-12_near_fast, with TLEN as decoded and with |TLEN|
    ([md5/](md5/), [vc/near_md5.sh](../../vc/near_md5.sh)). So the calls
    without the cap are those of truth_2026-12_near.
  - On tests H and B, truth_far.py found the same placements, tiers, AS and
    proper flags, and MAPQ lowered only with XJ.
- **Other work** ([busy.tsv](busy.tsv), by
  [vc/busy_sampler.py](../../vc/busy_sampler.py) every 30 s, 106 samples
  over the mappings):
  - Processes outside the run's session used 0.47–0.62 cores (mean 0.53),
    none more than 0.05. Every pair averaged 0.54–0.56 cores, below the 2
    that would have called for a repeat.
  - No download was running on galaxy before or after the timed part.
  - At the start galaxy had 215 GiB available
    ([host_start.txt](host_start.txt)).
- **Calls** (a2, 16:49–17:35 UTC, [call.log](call.log)):
  - DeepVariant 1.10.0 and hap.py by [vc/call.sh](../../vc/call.sh), on
    the six cap CRAMs.
  - The CRAMs were copied from galaxy by
    [vc/dv_relay_cram.sh](../../vc/dv_relay_cram.sh), with the same md5 on
    both hosts.
- **Tests before the runs** (WSL, on ed30a28's code):
  - CI's suite passed: seeds 11–15 of test_certa, verify_lemmas, and
    test_longread 1 and 2. Seeds 1 and 2 and the default seed passed too.
  - The unit tests compare each PR mate's other pair elsewhere with an
    oracle's (86–139 mates a seed). They also rerun with the exact search,
    which raised no mate's value on any seed.
  - The mutants FC1–FC3 were all caught. Failing checks on seed 1 / seed 2:
    FC1 1/1, FC2 4/5, FC3 3/3.
  - On 100,000 simulated pairs from a genome with segmental duplications:
    - the off records equal main's byte for byte;
    - `certa check` accepts every record of both runs, with `--witness`;
    - the cap lowered MAPQ on 2.65 % of the records, and the misplaced
      records fell from 88 to 44 at MAPQ ≥ 20 and from 2,920 to 360 at
      MAPQ ≥ 1.

## What it leaves

- **Where CERTA's confident errors come from.** DeepVariant uses the ties
  that the cap lowers, though outside chrX's PARs half of them are placed
  wrong. So most of CERTA's confident errors at far-copy ties (PR 184) are
  the other side of its recall in segmental duplications. A cap from the
  second best, as BWA-MEM computes MAPQ, gives that recall back.
- **The open question, why real ties were not coin tosses, is answered**
  ([truth_2027-01_ties](../truth_2027-01_ties/README.md), 2027-01-02):
  - In the simulation, about half of the mates the cap lowered were
    misplaced, as a tie between two true copies should be.
  - On test H only 29 % of the labelled ones were (26 % with `--t2t`).
    That came from the PAR mates, right on either copy. Outside the PARs,
    49.7 % are misplaced (40.8 % with `--t2t`).
  - The labels do not favour CERTA's choices at ties. Where CERTA and
    BWA-MEM2 place a labelled tie differently, each is right as often.
- **The code** is removed again in the same pull request, with its tests
  and mutants. ed30a28 keeps it, and the scripts of this test stay:
  [truth_far.py](../../truth_far.py), [vc/far_records.py](../../vc/far_records.py),
  [vc/far_rule.py](../../vc/far_rule.py) and [vc/far_run.sh](../../vc/far_run.sh).
- **Galaxy keeps the runs' files:** BAMs and parses of tests H and B in
  /data/mybook/scratch/certa/far_2027-01, and the subsets' CRAMs in
  `~/vc/HG00{2,5,1}/S_{faroff,far,t2tfaroff,t2tfar}.cram`.
