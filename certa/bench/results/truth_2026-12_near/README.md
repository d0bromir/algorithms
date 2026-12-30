# Nearby copies in MAPQ: `--near-copies cap` (2026-12-30)

CERTA's second bests count only loci that do not overlap the reported
alignment, and a window search keeps only its window's best. So a tandem
copy shifted by less than a read length, or a copy beside the record in its
partner's window, never lowered MAPQ. At HG002's extra low-map false SNV
calls, 34 of the 44 reads whose two copies tie have the other copy that
close ([truth_2026-12_fp_copies](../truth_2026-12_fp_copies/README.md)).
`certa map --near-copies cap` looks for such a copy and caps MAPQ at
BWA-MEM's formula with the copy as the second best
([README](../../../README.md)).

**The plan was fixed before any run on real reads** ([PLAN.txt](PLAN.txt)).
It was committed at 18:58:47 UTC (76913bc) and its clarifications with the
code at 19:34:56 UTC (1fb5326); the first mapping started at 19:36:36. It
fixes the runs, the scoring, a three-part rule for each configuration, and
that nothing is re-run or tuned after seeing the results.
- *Since then:* three off/cap pairs ran beside another session's jobs on
  galaxy. As agreed with that session beforehand, they were timed again
  after its jobs. The rule uses the repeats, whose records equal the first
  runs' ([below](#runs-and-checks)).

## Verdict

| configuration | (1) HG002 v5.0q errors | (2) held out, summed | a held-out truth rising | (3) CPU: HG002, HG005, HG001 | memory | rule |
|---|---|---|---|---|---|---|
| without `--t2t` | 3,512 → **3,496** | 4,271 → **4,248** | none | +7.39 %, +6.95 %, +6.71 % | −0.05 %, +0.01 %, −0.07 % | fails on (3) |
| with `--t2t` | 3,290 → **3,269** | 3,931 → **3,903** | none | +2.33 %, +2.58 %, +2.69 % | +0.13 %, +0.07 %, −0.02 % | **holds** |

Held out: HG005 v4.2.1, HG001 v4.2.1 and HG001 Platinum Pedigree. The
rule allows at most 5 % more CPU and 1 % more memory on each subset.
[vc/near_rule.py](../../vc/near_rule.py) applied it to the hap.py tables
and [costs.tsv](costs.tsv) ([rule.out](rule.out)).

- **The rule holds for one configuration, so `--near-copies cap` stays an
  option, off by default**, as the plan fixes for that case.
- **With `--t2t`:** 21 fewer errors on HG002 (0.6 %) and 28 fewer held out
  (0.7 %), none more on any truth, for 2.3–2.7 % more CPU and at most
  0.13 % more memory.
- **Without `--t2t`:** 16 and 23 fewer, for 6.7–7.4 % more CPU.

## Errors, CPU and memory

Errors are FN + FP of PASS calls on the targets
([vc_errors_near.md](vc_errors_near.md) has the strata).
- *CERTA's CPU and memory:* user + system time and peak memory of mapping
  the subset on galaxy, `-t 64` on cores 0–63. The rows without the cap
  are timed with the new build and `--near-copies off`, mapped just before
  each cap run; their records equal S_refit's and S_t2trefit's, whose calls
  these are.
- *minibwa's and BWA-MEM2's:* their 30× pass
  ([VALIDATION_RESULTS.md](../../VALIDATION_RESULTS.md),
  [truth_2026-12_hg001](../truth_2026-12_hg001/README.md)).

HG002, the calibration genome:

| run | v5.0q SNV | v5.0q indel | v5.0q total | CMRG SNV | CMRG indel | CMRG total | CPU | memory |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| CERTA `--mapq pair` | 1,748 | 1,764 | 3,512 | 752 | 282 | 1,034 | 3,396 s | 21.57 GiB |
| + `--near-copies cap` | 1,737 | 1,759 | 3,496 | 744 | 283 | 1,027 | 3,647 s | 21.56 GiB |
| CERTA `--mapq pair --t2t` | 1,539 | 1,751 | 3,290 | 653 | **264** | 917 | 5,948 s | 42.88 GiB |
| + `--near-copies cap` | **1,523** | **1,746** | **3,269** | **643** | 266 | **909** | 6,086 s | 42.94 GiB |
| minibwa | 1,745 | 1,775 | 3,520 | 800 | 278 | 1,078 | 75,512 s (30×) | **9.5 GiB** |
| BWA-MEM2 | 1,761 | 1,848 | 3,609 | 805 | 291 | 1,096 | 333,333 s (30×) | 34.6 GiB |

HG005, held out:

| run | v4.2.1 SNV | v4.2.1 indel | v4.2.1 total | CPU | memory |
|---|---:|---:|---:|---:|---:|
| CERTA `--mapq pair` | 582 | 65 | 647 | 3,216 s | 21.50 GiB |
| + `--near-copies cap` | 582 | 65 | 647 | 3,440 s | 21.50 GiB |
| CERTA `--mapq pair --t2t` | 491 | 70 | 561 | 5,781 s | 42.85 GiB |
| + `--near-copies cap` | **490** | 70 | **560** | 5,930 s | 42.88 GiB |
| minibwa | 543 | **63** | 606 | 75,787 s (30×) | **9.0 GiB** |
| BWA-MEM2 | 553 | 73 | 626 | 335,649 s (30×) | 34.7 GiB |

HG001, held out:

| run | v4.2.1 SNV | v4.2.1 indel | v4.2.1 total | PP SNV | PP indel | PP total | CPU | memory |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| CERTA `--mapq pair` | 597 | 102 | 699 | 1,866 | 1,059 | 2,925 | 3,088 s | 21.39 GiB |
| + `--near-copies cap` | 595 | 102 | 697 | 1,845 | 1,059 | 2,904 | 3,295 s | 21.37 GiB |
| CERTA `--mapq pair --t2t` | **533** | **101** | **634** | 1,696 | 1,040 | 2,736 | 5,813 s | 42.73 GiB |
| + `--near-copies cap` | **533** | **101** | **634** | **1,674** | **1,035** | **2,709** | 5,970 s | 42.72 GiB |
| minibwa | 547 | 106 | 653 | 1,956 | 1,060 | 3,016 | 74,330 s (30×) | **9.7 GiB** |
| BWA-MEM2 | 543 | 102 | 645 | 1,957 | 1,060 | 3,017 | 333,033 s (30×) | 33.7 GiB |

(PP: Platinum Pedigree v1.2.1. The CPU and memory of HG005's runs with
`--t2t` and of all of HG001's come from the repeated pairs.)

- **Mostly false SNV calls fall:** on HG002, 369 → 364 without `--t2t`
  and 351 → 339 with it; on HG001 against Platinum Pedigree, 454 → 432 and
  465 → 448. Missed SNVs move by at most 6, indel errors by at most 5.
- **Not in segmental duplications:** their errors do not change on any
  truth, but for one fewer on HG001 against Platinum Pedigree with `--t2t`
  (785 → 784). Almost all the calls that change lie in the other
  difficult regions (HG002 v5.0q: 3,401 → 3,386 and 3,191 → 3,171).
- **The CERTA-only low-map false SNV calls** (HG002 against v5.0q, with
  `--t2t`, against minibwa;
  [truth_2026-12_fp_reads](../truth_2026-12_fp_reads/README.md)): 44 of
  the 55 remain and 11 are gone. 3 new ones appear, so 47 are left. Of all
  134 CERTA-only false SNV calls, 121 are left, and the 41 in segdups all
  remain ([sites_near.md](sites_near.md), by
  [vc/near_sites.py](../../vc/near_sites.py) from
  [sites_t2tnear.tsv](sites_t2tnear.tsv)).

## What the cap does to the records

[vc/near_records.py](../../vc/near_records.py) compared each cap run with
its off run ([checks/](checks/)). Only MAPQ, XQ, XP and XK differ, and
MAPQ never rises.

| subset | records | a copy (XK) | MAPQ lowered | to MAPQ 0–9 | errors, off → cap | CPU added | per read | memory |
|---|---:|---:|---:|---:|---|---:|---:|---:|
| HG002 | 19,332,310 | 19,692 | 14,423 | 8,271 | 3,512 → 3,496 | +251 s | 12.6 µs | −0.05 % |
| HG002 `--t2t` | 19,332,310 | 17,213 | 13,303 | 7,547 | 3,290 → 3,269 | +138 s | 7.0 µs | +0.13 % |
| HG005 | 19,645,350 | 19,832 | 14,266 | 8,158 | 647 → 647 | +224 s | 11.1 µs | +0.01 % |
| HG005 `--t2t` | 19,645,350 | 17,220 | 13,385 | 7,484 | 561 → 560 | +149 s | 7.4 µs | +0.07 % |
| HG001 | 19,592,251 | 20,477 | 14,289 | 8,235 | 699 → 697; PP 2,925 → 2,904 | +207 s | 10.3 µs | −0.07 % |
| HG001 `--t2t` | 19,592,251 | 17,105 | 13,175 | 7,379 | 634 → 634; PP 2,736 → 2,709 | +156 s | 7.8 µs | −0.02 % |

(Errors against v5.0q on HG002 and v4.2.1 on the others. CPU per read:
the CPU added over the reads mapped, 19.9–20.2 million per subset.)

- **The copies:** about 0.1 % of the records have one, and the cap lowers
  MAPQ on 0.07 %. AS − XK is 0 (a tie) for 37–41 % of them and 5 (one
  mismatch) for 35–39 %. It is 1–4 or 6–9 for 22 %, and 10 or more for
  under 1 %.
- **A copy above the record:** for 107–189 records per run, the copy
  scores above AS.
  - Of HG002's 160 without `--t2t`, 19 are records `--long-gaps`
    realigned. Their AS is the realigned alignment's, while the cap
    compares the copy with the certified one (OP/OC).
  - The other 141 are in tiers IV (63), MR (47) and S1 (31). There an
    alignment 8 or more diagonals away scores higher than the one CERTA
    writes, and the cap gives MAPQ 0. Why CERTA's own alignment scores
    lower there was not examined.
- **The cost:** 10–13 µs a read without `--t2t` and 7–8 µs with it. From
  the synthetic test, the plan expected about 5 µs and +3 %. Why it costs
  less with `--t2t` was not examined.

## Runs and checks

- **Build:** main fe484af plus the change (1fb5326), from `git archive`,
  built on galaxy with `-DCERTA_CUDA=OFF` ([build.log](build.log); certa
  md5 `b46b5cd5…`). Before the runs, the unit tests (`test_near_copies`)
  and the CI suite passed in WSL.
- **Mappings** ([run.out](run.out), by [vc/near_run.sh](../../vc/near_run.sh)
  and [vc/dv_final.sh](../../vc/dv_final.sh)): galaxy, 19:36–20:12 UTC,
  `-t 64` on cores 0–63, samtools on cores 64–95. Each genome's subset
  was mapped four times back to back: `--near-copies off` and `cap`,
  without and with `--t2t`. HG002's reads were those an earlier test left
  on galaxy; HG005's and HG001's were built again from their target
  records. Times and logs are in [vc/](vc/).
- **The off check:** with `--near-copies off`, the new build writes every
  genome's records exactly as S_refit and S_t2trefit, MAPQ and XQ
  included.
  - With `--t2t`, and HG001 without it: by
    [vc/same_records.py](../../vc/same_records.py) on galaxy
    ([checks/](checks/)), on 19,332,310, 19,645,350 and 19,592,251
    records.
  - HG002 and HG005 without `--t2t`: their S_refit exists only on a2, so
    the galaxy check could not open it ("record counts differ after 0" in
    run.out). Instead [vc/near_md5.sh](../../vc/near_md5.sh) hashed the
    decoded records on each host with samtools 1.24
    ([offcheck_md5.txt](offcheck_md5.txt)): `19356689…` for HG002 and
    `55f64862…` for HG005, on both hosts.
  - Across samtools versions only the hash with TLEN's sign dropped
    compares: decoders regenerate TLEN and differ in its sign for mates
    that start at the same position. The same file (HG002's S_near) hashes
    differently with samtools 1.18 and 1.24, and the same once the sign is
    dropped.
- **Cap against off** (near_records.py on galaxy, [checks/](checks/)):
  every other field is equal, XK appears only with the cap, MAPQ never
  rises, and XQ ≤ MAPQ.
- **Calls:** the six cap CRAMs were copied to a2 with an md5 check
  ([vc/dv_relay_cram.sh](../../vc/dv_relay_cram.sh); md5s in
  `vc/*/S_*.cram.md5`). DeepVariant 1.10.0 and hap.py then ran by
  [vc/call.sh](../../vc/call.sh), 20:13–20:59 UTC ([call.log](call.log)).
- **The shared host:** another session's report jobs started at 19:59:21
  UTC on galaxy, and its Galaxy jobs at 20:01:29; all had ended by
  20:18:05.
  - They overlapped the last 6 s of HG005's pair with `--t2t` and both of
    HG001's pairs. Those three pairs were mapped again at 20:47–20:58 UTC,
    after those jobs ended, with the same build ([repeat.out](repeat.out),
    by [vc/near_repeat.sh](../../vc/near_repeat.sh)). The repeats' decoded
    records have the same md5 as the first runs'.
  - CPU added, first runs against repeats: +2.67 % and +2.58 % (HG005
    with `--t2t`), +6.68 % and +6.71 % (HG001), +2.26 % and +2.69 %
    (HG001 with `--t2t`). The verdict is the same with either.

## What it leaves

- With `--t2t`, `--near-copies cap` lowers the errors at little cost.
- Making it the default needs a cheaper search without `--t2t` and a new
  test.
- The 141 records whose nearby alignment outscores CERTA's are a lead for
  CERTA's own alignment at the locus.
