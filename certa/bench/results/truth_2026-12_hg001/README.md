# HG001, a second held-out genome for variant calling (2026-12-29)

Both `--mapq pair` models were fitted on HG002 and chosen on HG005. This
repeats the variant-calling test on HG001 (NA12878), which no fit, threshold
or choice for `--mapq pair` or `--t2t` had used. It uses two truths:
- GIAB HG001 v4.2.1, the release HG005 is scored against;
- Platinum Pedigree's NA12878 small variants v1.2.1 (Kronenberg et al.,
  *Nature Methods* 2025), newer and larger in the difficult regions.

**The plan was fixed before any mapping** ([PLAN.txt](PLAN.txt), 19:44:54
UTC): the runs, the truth and the tables, and that nothing is re-run or
tuned after seeing them.
- *Since then:* the second truth was added at 20:20:09 UTC, before any
  result. The check of the false calls under the other truth
  ([below](#the-false-calls-are-real)) was added after the tables.
- *A correction:* the plan says HG001 had not been used in CERTA's work.
  Paper 1 reports it as a chr20 benchmark of the default mode
  ([FINDINGS.md](../../../FINDINGS.md)); nothing was fitted or tuned on it.

**Inputs.**
- *Reads:* ENA SRR14724533, NovaSeq 6000, PCR-free 2×151, from the series
  of HG005's SRR14724528. The whole run, as for HG005: 361,142,741 pairs,
  109.1 Gb, about 35×; md5-checked against ENA (2026-12-20).
- *Builds:* 9f2e0c2, main's C++ with the trees before the refit (certa md5
  `eb7c9019…`), and main's, with the refit's trees (`8e7ca851…`).
- *Truths on the targets* (chr20 and the CMRG genes, 1 kb padding; hap.py
  `-T`):

| truth | SNVs | indels | SNVs in segdups | indels in segdups |
|---|---:|---:|---:|---:|
| GIAB v4.2.1 (chr1–22) | 82,950 | 12,039 | 2,410 | 195 |
| Platinum Pedigree v1.2.1 (chr1–22, X) | 87,968 | 19,692 | 4,404 | 783 |

- *Platinum Pedigree's files:* from the consortium's Amazon Open Data
  bucket (`platinum-pedigree-data`, `truthset_v1.2/`) on 2026-12-29. Their
  md5s match its README ([vc/setup.sh](../../vc/setup.sh) has the
  commands).

**Runs** ([run.out](run.out), [call.log](call.log)).
- *galaxy, the 30× pass* ([vc/vc_map.sh](../../vc/vc_map.sh), 20:00–21:48
  UTC): CERTA, minibwa and BWA-MEM2 read one stream on cores 0–111.
  - All three read all 722,285,482 reads ([fanout.log](vc/HG001/fanout.log):
    none dropped).
  - CERTA's 30× mapping serves only as a read source. Its interval modes
    keep the same target records (HG005's check), so one of them suffices.
- *galaxy, the subsets* ([vc/dv_final.sh](../../vc/dv_final.sh),
  21:48–22:00 UTC): the union of the three sets of target records,
  20,079,468 reads. CERTA mapped it four times (`-t 64` on cores 0–111):
  before and after the refit, without and with `--t2t`.
- *Placements:* all four runs give every record (19,592,251) the same name,
  flag, contig, position, CIGAR and mate fields. The refit's MAPQ differs on
  10.75 % of them without `--t2t` and 9.13 % with it.
- *a2:* the six CRAMs were copied with an md5 check
  ([vc/dv_relay_cram.sh](../../vc/dv_relay_cram.sh), [cram.md5](cram.md5)).
  DeepVariant 1.10.0 and hap.py then ran by [vc/call.sh](../../vc/call.sh),
  22:01–22:46 UTC.
- *Shared host:* galaxy ran the WES session's Galaxy jobs at the same
  time. At two checks (20:20 and 21:49 UTC) 147 and 208 GiB of memory were
  available.

## Results

Errors are FN + FP of PASS calls ([vc_errors_hg001.md](vc_errors_hg001.md)
has the strata). CPU is user + system on galaxy: CERTA's for its subset
mapping, minibwa's and BWA-MEM2's for the 30× pass. Memory is the peak.

| run | v4.2.1 SNV | v4.2.1 indel | v4.2.1 total | PP SNV | PP indel | PP total | CPU | memory |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| CERTA `--mapq pair --t2t`, before the refit | 557 | **101** | 658 | 1,719 | 1,046 | 2,765 | 5,864 s | 42.7 GiB |
| CERTA `--mapq pair --t2t`, refit | **533** | **101** | **634** | **1,696** | **1,040** | **2,736** | 5,863 s | 42.7 GiB |
| CERTA `--mapq pair`, before the refit | 595 | 104 | 699 | 1,874 | 1,050 | 2,924 | 3,122 s | 21.4 GiB |
| CERTA `--mapq pair`, refit | 597 | 102 | 699 | 1,866 | 1,059 | 2,925 | 3,123 s | 21.3 GiB |
| minibwa | 547 | 106 | 653 | 1,956 | 1,060 | 3,016 | 74,330 s (30×) | **9.7 GiB** |
| BWA-MEM2 | 543 | 102 | 645 | 1,957 | 1,060 | 3,017 | 333,033 s (30×) | 33.7 GiB |

(PP: Platinum Pedigree v1.2.1.)

- **Against v4.2.1:** `--t2t` with the refit has the fewest errors: 634,
  2.9 % fewer than minibwa (653) and 1.7 % fewer than BWA-MEM2 (645).
  Without `--t2t`, CERTA has 7.0 % more than minibwa (699 against 653), as
  on HG005 (647 against 606, 6.8 % more).
- **Against Platinum Pedigree:** CERTA has the fewest errors with and
  without `--t2t`: 2,736 and 2,925, 9.3 % and 3.0 % fewer than minibwa
  (3,016). BWA-MEM2 has 3,017.
- **The refit, held out a second time:** with `--t2t` the errors fall from
  658 to 634 against v4.2.1 (3.6 %) and from 2,765 to 2,736 against
  Platinum Pedigree (1.0 %). Without `--t2t` they are level (699 and 699;
  2,924 and 2,925). HG002, CMRG and HG005 showed the same.
- **CERTA misses fewer SNVs and calls more false ones.** Against v4.2.1 it
  misses 373 with `--t2t` and 457 without, against minibwa's 452. It calls
  160 and 140 false SNVs against 95, most of the difference in segmental
  duplications (103 and 56 against 46).
- **Cost:** the refit costs what the build before it does (5,863 against
  5,864 s with `--t2t`). CERTA's own 30× pass took 46,364 s and 22.1 GiB,
  against minibwa's 74,330 s and 9.7 GiB and BWA-MEM2's 333,033 s and
  33.7 GiB. That pass used the older build of HG002's and HG005's passes,
  without `--iv-rescue local`.

## The false calls are real

*(Added after the tables: [vc/fp_cross_truth.sh](../../vc/fp_cross_truth.sh),
the last table of [vc_errors_hg001.md](vc_errors_hg001.md).)* Each run's
false SNV calls in segmental duplications against one truth were looked up
in its scoring against the other. The calls are the same VCF scored twice.

| run | false by v4.2.1 | real by PP | false by PP too | outside PP's regions | false by PP | outside v4.2.1's regions |
|---|---:|---:|---:|---:|---:|---:|
| CERTA `--t2t`, refit | 103 | 1 | 78 | 24 | 163 | 85 |
| CERTA `--t2t`, before the refit | 134 | 1 | 110 | 23 | 212 | 102 |
| CERTA, refit | 56 | 1 | 45 | 10 | 121 | 76 |
| CERTA, before the refit | 54 | 1 | 43 | 10 | 134 | 91 |
| minibwa | 46 | 2 | 32 | 12 | 154 | 122 |
| BWA-MEM2 | 61 | 3 | 42 | 16 | 186 | 144 |

- **Platinum Pedigree finds almost none of v4.2.1's false calls to be
  variants:** 1 of CERTA's 103 (with `--t2t`), 2 of minibwa's 46.
- **Where both truths judge, CERTA makes more false calls:** 78 with
  `--t2t` and 45 without, against minibwa's 32 and BWA-MEM2's 42. Before
  the refit, `--t2t` made 110.
- **In the duplications only Platinum Pedigree judges, CERTA makes fewer:**
  85 and 76, against 122 and 144. Platinum Pedigree has 83 % more SNVs in
  segmental duplications on the targets, and these regions turn its totals
  in CERTA's favour.
- **So the false calls around paralogs are errors by both truths,** not a
  gap in v4.2.1. They are the calls diagnosed on HG002 and HG005
  ([snv_fp_diagnosis.md](../truth_2026-11_fp/snv_fp_diagnosis.md)). With
  `--t2t`, CERTA calls more of the variants in the duplications (100 missed
  against 115 without), and more false ones.

## Files

- [PLAN.txt](PLAN.txt): the plan, fixed before the run.
- [run.out](run.out): galaxy's driver output, with the md5 of the scripts
  and builds it used. [call.log](call.log) is a2's.
- [cram.md5](cram.md5): the six CRAMs called on a2.
- [vc_errors_hg001.md](vc_errors_hg001.md): errors by stratum against both
  truths, and the cross-truth table.
- `vc/HG001/`: `/usr/bin/time` files (wall, user, system seconds, peak KiB)
  and fanout's log.
  - The four subset mappings: `S_*.map.time` and CERTA's logs.
  - The 30× pass: `pair`, `minibwa` and `bwa-mem2`.
- *Scripts:* the committed vc_map.sh, dv_final.sh, call.sh and
  fp_cross_truth.sh are the ones that ran. The committed truth.sh differs
  from the one that ran (`496c12ef…`) only in its header comment.
