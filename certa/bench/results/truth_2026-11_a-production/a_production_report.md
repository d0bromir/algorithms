Mates: 39,968,164; with a GRCh38 truth 30,127,192; no linear truth 8,776; other (excluded or not labelled) 9,832,196.

**Placement (mates with a truth).** Misplaced: in the SAM file, not at the truth.

| Aligner | in SAM % | at truth % | misplaced | MAPQ ≥ 1 | ≥ 20 | ≥ 40 | ≥ 60 |
|---|---|---|---|---|---|---|---|
| hg005-bio | 19.913 | 19.897 | 4,746 | 4,726 | 1,665 | 785 | 441 |
| hg005-calibrated | 19.913 | 19.897 | 4,746 | 4,726 | 1,462 | 383 | 234 |

**Avoidable errors**: misplaced mates that some other aligner placed at the truth (the rest no aligner placed there), by MAPQ.

| Aligner | misplaced | MAPQ ≥ 1 | ≥ 20 | ≥ 40 | ≥ 60 |
|---|---|---|---|---|---|
| hg005-bio | 0 | 0 | 0 | 0 | 0 |
| hg005-calibrated | 0 | 0 | 0 | 0 | 0 |

**Placed against misplaced as the MAPQ threshold falls** (mates with a truth; placed / misplaced).

| Aligner | MAPQ ≥ 60 | MAPQ ≥ 50 | MAPQ ≥ 40 | MAPQ ≥ 30 | MAPQ ≥ 20 | MAPQ ≥ 10 | MAPQ ≥ 1 | MAPQ ≥ 0 |
|---|---|---|---|---|---|---|---|---|
| hg005-bio | 4,921,122 / 441 | 5,348,909 / 645 | 5,605,072 / 785 | 5,770,640 / 1,366 | 5,876,515 / 1,665 | 5,949,492 / 1,949 | 5,999,182 / 4,726 | 5,999,202 / 4,746 |
| hg005-calibrated | 4,809,484 / 234 | 5,217,373 / 337 | 5,465,077 / 383 | 5,624,135 / 538 | 5,870,757 / 1,462 | 5,948,303 / 1,906 | 5,999,182 / 4,726 | 5,999,202 / 4,746 |

**Strata** (mates with a truth in each; at truth % / misplaced with MAPQ ≥ 20).

| Stratum | mates | hg005-bio | hg005-calibrated |
|---|---|---|---|
| bench | 28,035,676 | 19.934 / 249 | 19.934 / 206 |
| easy | 19,575,635 | 19.939 / 7 | 19.939 / 7 |
| difficult | 10,510,710 | 19.828 / 1,552 | 19.828 / 1,366 |
| lowmap_segdup | 1,496,120 | 19.469 / 1,462 | 19.469 / 1,276 |
| segdup | 815,143 | 19.316 / 1,258 | 19.316 / 1,072 |
| lowmap | 1,135,643 | 19.374 / 1,429 | 19.374 / 1,256 |
| tandem | 7,626,213 | 19.833 / 694 | 19.833 / 642 |
| mhc | 55,975 | 19.693 / 1 | 19.693 / 1 |
| cmrg_falsedup | 1,252 | 9.744 / 2 | 9.744 / 2 |
| par | 25,039 | 19.310 / 2 | 19.310 / 2 |

**Calibration** (mates with a truth): misplaced / expected from MAPQ (Σ 10^(−MAPQ/10)).

| Aligner | MAPQ 0–9 | MAPQ 10–19 | MAPQ 20–29 | MAPQ 30–39 | MAPQ 40–49 | MAPQ 50–60 |
|---|---|---|---|---|---|---|
| hg005-bio | 49,710: 2,797 / 15,197.4 | 72,977: 284 / 3,405.2 | 105,875: 299 / 422.6 | 165,568: 581 / 68.9 | 256,163: 140 / 10.7 | 5,348,909: 645 / 6.4 |
| hg005-calibrated | 50,899: 2,840 / 15,401.4 | 77,546: 444 / 3,504.0 | 246,622: 924 / 727.7 | 159,058: 155 / 66.0 | 247,704: 46 / 10.3 | 5,217,373: 337 / 6.2 |

**No linear truth** (8,776 mates: origin not 1:1 in GRCh38): placed, and with MAPQ ≥ 20.

| Aligner | placed | MAPQ ≥ 20 |
|---|---|---|
| hg005-bio | 6.313 % | 333 |
| hg005-calibrated | 6.313 % | 300 |
