# Both `--mapq pair` models refit on the pair labels (2026-12-28)

[truth_refit.sh](../../truth_refit.sh) fits both models again on the current
build's records, using two truths in turn:
- the labels from the mates' own edit certificates;
- the labels from the pair certificate
  ([VALIDATION_RESULTS.md](../../VALIDATION_RESULTS.md#labels-from-the-pair-certificate)).

Two rules, fixed in the script's header before the runs, choose between the
fits and against the committed models.

**Inputs.**
- *Build:* 9f2e0c2, whose C++ is main's (8001bbe): certa md5 `eb7c9019…`.
- *Features:* tests A, B and H with `--intervals --iv-mapq cert --iv-pair all
  --iv-rescue local --mapq-limit 10 --feature-tags --long-gaps 0 --t2t`.
- *Truths:* [run.out](run.out) has the md5 of every truth.
  - Test A's edit labels serve both fits, since A has no pair labels.
  - B has 31,931,012 mates with an edit label and 32,571,657 with a pair
    label; this build places 50,574 of the latter elsewhere.
  - H has 30,127,192 and 30,792,296; 45,786 placed elsewhere.

**Runs.**
- *Host:* galaxy, cores 0–63, one mapping at a time ([run.out](run.out)).
- *Features:* 329, 650 and 652 s wall for A, B and H (3,812, 6,238 and
  7,422 s CPU, user + system), 46.4–46.6 GiB ([A.time](A.time),
  [B.time](B.time), [H.time](H.time)).
- *Fits, cross-validation and holdout:* 1 h 36 min.
- *Scoring:* `eval --workers 16` gives the same MAPQ as one process
  (bit-identical on a test, 2026-12-28). One process had taken 70 minutes
  per evaluation of test B's odd pairs.
- *Scripts:* [run.out](run.out) has the md5 of the scripts the runs used.
  The committed ones differ from them only in comments, a docstring and a
  blank line.

**The first run was redone.** It took its features with the default
`--long-gaps 1`, which shows some records realigned at the same locus. On
0.08 % of the pairs, their SAM fields are not the inputs `--mapq pair`
reads.
- The C++ check then differed on 8,155 of test A's mates. Main's own build,
  with the committed trees, differs as often.
- [replay_diagnosis.md](replay_diagnosis.md) has the cause and the check that
  confirms it: 0 differences with `--long-gaps 0` features.
- On those features rule 1 had kept the edit labels for the pair model:
  there the fit on the pair labels was 6.4 % worse at 99.75 % on the edit
  labels.
- The first run's tables are in [first_run/](first_run/).

## Rule 1: which labels

The rule: for each model, the fit on the pair labels replaces the fit on the
edit labels if, on test B's odd pairs scored with the pair labels, it
misplaces fewer mates per million at two of the three N, and more by over
5 % at none, there or on the edit labels alone.
- *The fits:* each is fitted on test A and B's even pairs.
- *Each entry:* misplaced mates per million among the run's N most
  confident ([cv_B_pairlabels.md](cv_B_pairlabels.md),
  [cv_B_editlabels.md](cv_B_editlabels.md)).

| model | fitted on | pair labels: 99.75 % | 99.44 % | 95.58 % | edit labels: 99.75 % | 99.44 % | 95.58 % |
|---|---|---|---|---|---|---|---|
| pair | edit labels | 465.4 | 198.4 | 22.8 | 120.7 | 72.1 | 18.1 |
| pair | pair labels | **446.1** (−4.1 %) | **192.7** (−2.9 %) | **22.5** (−1.3 %) | 123.9 (+2.7 %) | 75.2 (+4.3 %) | 18.1 (0 %) |
| T2T | edit labels | 265.0 | 87.8 | 10.6 | 62.1 | 32.1 | 8.8 |
| T2T | pair labels | **261.3** (−1.4 %) | **86.1** (−1.9 %) | **10.2** (−3.8 %) | 64.5 (+3.9 %) | 32.7 (+1.9 %) | 8.8 (0 %) |

**Both models take the pair labels.** On the pair labels each is ahead at all
three N, and it is at most 4.3 % behind on the edit labels.

## Rule 2: the holdout, HG005

The rule: the refit replaces the committed model unless, on HG005 scored with
the pair labels, it misplaces more than 5 % more mates at two or more of the
four N.
- *Scored on:* 30,792,296 mates
  ([holdout_H_pairlabels.md](holdout_H_pairlabels.md)).
- *Ranked by:* the model's Phred.

| run | 99.75 % | 99.29 % | 98.00 % | 95.00 % | MAPQ ≥ 40 |
|---|---|---|---|---|---|
| pair model, committed | 594.4 | 163.3 | **46.9** | 16.1 | 89.02 % |
| pair model, refit | **589.3** (−0.9 %) | **159.4** (−2.4 %) | 47.9 (+2.1 %) | **15.4** (−4.3 %) | 87.54 % |
| T2T model, committed | 340.2 | 69.4 | **19.2** | 5.5 | 93.45 % |
| T2T model, refit | **324.8** (−4.5 %) | **67.0** (−3.5 %) | 19.4 (+1.0 %) | **5.3** (−3.6 %) | 93.83 % |
| minibwa | 646.8 | 198.1 | 53.2 | 52.7 | 99.61 % |
| BWA-MEM2 | 634.2 | 204.9 | 155.5 | 155.5 | 99.66 % |

**Both refits replace the committed models.** Each is ahead at three of the
four N and at most 2.1 % behind at the fourth. With one index, the pair model
misplaces 9–71 % fewer than minibwa; with `--t2t`, 50–90 % fewer.

**By label source** (not part of the rules):
- *The mates the pair labels add* (src 2, 673,778 mates;
  [holdout_H_src2.md](holdout_H_src2.md)).
  - Both refits misplace fewer at every N, by up to 8.9 %. For example, the
    pair model is at 8,558 per million at 95 % against the committed
    model's 9,390.
  - Against minibwa, the pair model is ahead at 99.75 and 99.29 %, level at
    98 %, and 1.8 % behind at 95 % (minibwa 8,407; the committed model
    was 11.7 % behind). The T2T model is 7–45 % ahead.
- *The edit labels*, src 1 alone
  ([holdout_H_editlabels.md](holdout_H_editlabels.md),
  [holdout_H_src1.md](holdout_H_src1.md)).
  - The refits rank these mates slightly worse at the looser N. The pair
    model: 67.7 against 62.3 per million at 99.29 % (+8.7 %), 9.3 against
    9.9 at 95 %.
  - The T2T model is 4.3–7.7 % worse at 99.29, 98 and 95 % (2.8 against
    2.6 at 95 %), and 3.1 % better at 99.75 %.
- *The fits on the edit labels*, which rule 1 did not pick:
  - on HG005's pair labels, they are level with the chosen fits (within
    3.7 %);
  - on the edit labels alone, they are better (pair model 63.5 at 99.29 %).

## Segmental duplications (2026-12-29)

In segmental duplications, minibwa had misplaced 5–10 % fewer of the N most
confident pair-labelled mates than the committed `--mapq pair`
([VALIDATION_RESULTS.md](../../VALIDATION_RESULTS.md#labels-from-the-pair-certificate)).
`truth_refit.sh segdup` scores the same features in GIAB's segmental
duplications (`eval --stratum segdup`), at the shares of N and at that
section's N, minibwa's mates with MAPQ ≥ 40 in the set (`--ref minibwa`).
- *HG005:* the committed models and the refits
  ([segdup_H_src2.md](segdup_H_src2.md): the pair-labelled mates;
  [segdup_H_all.md](segdup_H_all.md): every labelled mate).
- *Test B's odd pairs:* the cross-validation fits, since the refits were
  fitted on all of B ([segdup_B_src2.md](segdup_B_src2.md),
  [segdup_B_all.md](segdup_B_all.md)).
- *Run:* galaxy, cores 0–63, 2026-12-29 16:02–16:06 UTC
  ([run_2026-12-29.out](run_2026-12-29.out) has the scripts' md5).

Misplaced mates per million among the N most confident, HG005's 108,761
pair-labelled mates in segmental duplications:

| run | minibwa's N (74.81 %) | 99.75 % | 99.29 % | 98.00 % | 95.00 % |
|---|---|---|---|---|---|
| pair model, committed | 51,605.8 | 131,207.5 | 129,147.8 | 123,359.1 | 109,766.3 |
| pair model, refit | 46,748.6 | 131,194.1 | 128,813.9 | 122,505.2 | 108,010.2 |
| T2T model, committed | 29,951.8 | 131,149.3 | 128,261.3 | 120,254.3 | 101,300.6 |
| T2T model, refit | **27,151.6** | **131,026.1** | **127,895.8** | **119,368.0** | **98,652.7** |
| minibwa | 46,590.2 | 135,901.2 | 133,639.5 | 127,179.6 | 111,477.2 |
| BWA-MEM2 | 52,349.0 | 134,533.2 | 132,336.8 | 126,063.5 | 110,814.7 |

- **The pair model is level with minibwa at minibwa's N** (3,804 of 81,369
  mates against 3,791), where the committed model misplaced 4,199. At every
  share it is 3.1–3.7 % ahead.
- **The T2T model's refit** misplaces 9.3 % fewer than the committed one.
- **Every labelled mate in segmental duplications** (923,011): at
  minibwa's N (93.29 %), the pair model 9,723.4 per million against the
  committed 10,244.4 and minibwa's 9,932.6.
- **Test B's odd pairs** (66,286 pair-labelled mates there): at minibwa's N
  (74.32 %), the fit on the pair labels 44,834.9, on the edit labels
  47,296.6, minibwa 46,421.5. T2T: 24,421.6 against 27,055.7.
- CPU and memory: the runs of the holdout above; the scores replay the
  trees on the features.

## Variant calling and cost

**Setup** ([vc_errors.md](vc_errors.md) has the strata).
- *Calls:* DeepVariant 1.10.0 on the variant-calling subsets; errors =
  FN + FP.
- *Runs:* main's build and the refit build, mapped on a2 by
  [vc/refit_vc.sh](../../vc/refit_vc.sh) without `--t2t`. So only the pair
  model is tested here.
- *Placements:* every record has the same name, flag, contig, position and
  CIGAR in both runs.
- *CPU and memory:* mapping the HG002 subset on a2's 64 threads, two runs
  each, back to back, SAM to /dev/null ([vc/](vc/)). minibwa's and
  BWA-MEM2's are from their 30× runs on galaxy (VALIDATION_RESULTS.md,
  "Variant calling").

| run | HG002 SNV | HG002 indel | CMRG SNV | CMRG indel | HG005 SNV | HG005 indel | CPU | memory |
|---|---:|---:|---:|---:|---:|---:|---|---|
| CERTA `--mapq pair`, main | 1,749 | **1,763** | 764 | **270** | 575 | 68 | 3,324 s | 21.6 GiB |
| CERTA `--mapq pair`, refit | 1,748 | 1,764 | 752 | 282 | 582 | 65 | **3,321 s** | 21.6 GiB |
| minibwa | **1,745** | 1,775 | 800 | 278 | **543** | **63** | 75,512 s (30×) | **9.5 GiB** |
| BWA-MEM2 | 1,761 | 1,848 | 805 | 291 | 553 | 73 | 333,333 s (30×) | 34.6 GiB |

**The calls are level.**
- *Totals:* HG002 3,512 errors for both; CMRG 1,034 for both. On HG005,
  held out, 647 for the refit against 643.
- *False SNV calls:* 369 against 374 on HG002, 160 against 166 on CMRG, and
  130 against 127 on HG005 (minibwa 309, 113 and 71).
- *Segmental duplications:* HG002 726 against 713, HG005 304 against 306
  (minibwa 784 and 308).

**The cost is the same.** The trees have the same number and depth.
- HG002: 3,321 against 3,324 s of CPU, 56.3 against 56.6 s wall.
- HG005: 3,133 against 3,142 s, 53.4 against 53.6 s.
- Memory: 21.6 GiB for all.

## The T2T model in variant calling (2026-12-29)

**Setup** ([vc_errors_t2t.md](vc_errors_t2t.md) has the strata).
- *Mappings:* galaxy, by [vc/dv_final.sh](../../vc/dv_final.sh) with
  `--iv-rescue local --mapq pair --t2t hs1.cidx --t2t-chain
  hs1ToHg38.over.chain`. Two builds: 9f2e0c2 (main's C++ with the committed
  trees; certa md5 `eb7c9019…`) and the same source with the refit headers
  (`8e7ca851…`). The CRAMs were copied to a2 with an md5 check by
  [vc/dv_relay_cram.sh](../../vc/dv_relay_cram.sh), then called by call.sh.
- *Reads:* built again on galaxy from its five target CRAMs; R1 and R2 are
  md5-identical to a2's for both genomes, so these calls and the ones
  without `--t2t` above come from the same reads.
- *Placements:* every record has the same name, flag, contig, position,
  CIGAR and mate fields in both runs (HG002 19,332,310 records, HG005
  19,645,350). MAPQ differs on 9.6 % and 9.1 % of them.
- *Shared host:* another session's job ran on galaxy's cores 72–127 from
  16:19:19 to 16:47:32 UTC. Three of the four mappings ran beside it
  ([run_2026-12-29.out](run_2026-12-29.out)); only HG002's before the refit
  ran alone.

| run | HG002 SNV | HG002 indel | CMRG SNV | CMRG indel | HG005 SNV | HG005 indel |
|---|---:|---:|---:|---:|---:|---:|
| `--t2t`, before the refit | 1,568 | **1,750** | 674 | **263** | 505 | 68 |
| `--t2t`, refit | **1,539** | 1,751 | **653** | 264 | **491** | 70 |
| no `--t2t`, refit | 1,748 | 1,764 | 752 | 282 | 582 | 65 |
| minibwa | 1,745 | 1,775 | 800 | 278 | 543 | **63** |

- **Totals:** HG002 3,318 → 3,290, CMRG 937 → 917, HG005 573 → 561
  (minibwa 3,520, 1,078 and 606).
- **Segmental duplications:** HG002 636 → 613, HG005 304 → 296 (minibwa 784
  and 308).

**Cost** (`*.map.time` in [vc/](vc/): wall, user and system seconds, peak
KiB; galaxy, certa on cores 0–63):

| run | HG002 wall | HG002 CPU | HG002 memory | HG005 wall | HG005 CPU | HG005 memory |
|---|---:|---:|---:|---:|---:|---:|
| `--t2t`, before the refit | 100.3 s | 5,922 s | 42.9 GiB | 109.7 s (shared) | 6,368 s (shared) | 42.8 GiB |
| `--t2t`, refit | 110.6 s (shared) | 6,461 s (shared) | 42.8 GiB | 108.0 s (shared) | 6,321 s (shared) | 42.8 GiB |

- On HG005, where both mappings ran beside the other job, the refit used
  0.7 % less CPU. The trees have the same number and depth.

## Checks

- *CERTA's MAPQ equals the script's replay of the chosen trees on every
  mapped mate:* tests A and B (19,940,651 and 39,667,804 mates), with and
  without `--t2t` ([check.out](check.out), `*.check_*.replay`). This was
  the build of 9f2e0c2's source with the two headers (certa md5
  `8e7ca851…`).
- *CI's checks pass with the two headers* (WSL, g++ 13.3, `CERTA_CUDA=OFF`):
  - the build's bio checks, and ctest;
  - `test_certa` on seeds 11–15;
  - `verify_lemmas`, and `test_longread` 1 and 2;
  - `demo.sh 5000000 100000`.

## Files

- *Model files* ([headers.md5](headers.md5)):
  - `refit_pair_pairlabels.h` is now `include/certa/mapq_model.h` (md5
    `30e45d79…`);
  - `refit_t2t_pairlabels.h` is now `include/certa/mapq_model_t2t.h`
    (`7a2a0db2…`);
  - the other fits are listed by md5 and not kept.
- *Tables:* `cv_*.md`, `holdout_H_*.md`, `segdup_*.md`, `vc_errors.md` and
  `vc_errors_t2t.md`.
- *Logs:* `*.log` (fits and mappings) and `*.time` (`/usr/bin/time`: wall,
  user, system seconds, peak KiB).
