# Long indels: a two-piece gap cost at the certified locus

CERTA reports, at the locus its certificate picks, the alignment that
maximizes BWA-MEM's score, in which a gap of k bases costs 6 + k. A read that
carries a long insertion or deletion then scores as well clipped as aligned
through it, or better, and is reported clipped; DeepVariant sees no indel in
it. minibwa scores gaps with two pieces, min(12 + 2k, 23 + k) against a match
of 2 (twice BWA-MEM's 6 + k up to k = 11, cheaper beyond), and aligns such
reads through.

The emulation re-aligns CERTA's records (S_wpair, the wide-band pair run of
`truth_2026-11_refit`) that have a soft clip of 10 or more bases, under
minibwa's scores (match 2, mismatch 8, gap min(12 + 2k, 23 + k), 10 per
clipped end), against the reference from 100 bases before the read's first
base (clips included) to 100 after its last; the new alignment replaces the
old one if it scores higher under those scores (`include/certa/gap2.h`,
`tools/gap2_realign.cpp`, `bench/vc/gap2_emulate.sh`). Positions, CIGARs, NM,
mates' PNEXT and template lengths follow; MAPQ and the interval tags do not
change. Two variants:

- **g2**: every replacement. Besides the long gaps it takes alignments that
  score more under BWA-MEM's own scores too, mostly mate-rescued records whose
  rescue window cut a clip boundary short.
- **g2L**: only the replacements whose new CIGAR has a gap of 12 or more bases
  (the ones the two-piece cost makes).

## Rule, fixed on 2026-12-17 before any realigned CRAM was called

A variant goes into the mapper only if, against S_wpair (hap.py, PASS calls):

1. INDEL errors (FN + FP) fall on all three truth sets: HG002 v5.0q (target
   regions), HG002 CMRG v1.00, HG005 v4.2.1 (target regions);
2. SNP errors rise by at most 0.5 % on each (9 on HG002 v5.0q, 4 on CMRG,
   2 on HG005).

Of g2 and g2L, the one with fewer indel errors over the three sets is taken;
within 3 of each other, g2L, the narrower change. Speed and memory are then
measured in the mapper on the truth sets; if it costs more than 10 % CPU time
or 0.5 GiB of memory, it goes behind an option rather than on by default.

Baseline (PASS; errors = FN + FP):

| truth set | caller input | INDEL FN | INDEL FP | INDEL errors | SNP errors |
|---|---|---:|---:|---:|---:|
| HG002 v5.0q | S_wpair | 1,321 | 497 | 1,818 | 1,822 |
| HG002 v5.0q | minibwa | 1,281 | 494 | 1,775 | 1,745 |
| HG002 CMRG | S_wpair | 230 | 62 | 292 | 838 |
| HG002 CMRG | minibwa | 223 | 55 | 278 | 800 |
| HG005 v4.2.1 | S_wpair | 63 | 9 | 72 | 597 |
| HG005 v4.2.1 | minibwa | 55 | 8 | 63 | 543 |

## Result: g2L passes (2026-12-17)

DeepVariant 1.10.0 and hap.py as in `bench/vc/call.sh`, on a2; PASS calls,
errors = FN + FP. CPU and memory are those of mapping the HG002 subset
(VALIDATION_RESULTS.md, "Tier R's wide band"; minibwa: its 30× run):

| caller input | HG002 SNV | HG002 indel | CMRG SNV | CMRG indel | HG005 SNV | HG005 indel | CPU | memory |
|---|---:|---:|---:|---:|---:|---:|---|---|
| S_wpair | 1,822 | 1,818 | 838 | 292 | 597 | 72 | 3,311 s | 21.6 GiB |
| g2 | 1,814 | 1,787 | 841 | 286 | 596 | 68 | 3,311 s + realignment | 21.6 GiB |
| g2L | 1,814 | **1,786** | 839 | **285** | 596 | **68** | 3,311 s + realignment | 21.6 GiB |
| minibwa | **1,745** | 1,775 | **800** | 278 | **543** | 63 | 75,512 s (30×) | **9.5 GiB** |

- **Both variants pass the rule.** Indel errors fall on all three sets
  (g2L: −32, −7, −4), SNP errors rise nowhere by more than 3 (g2: CMRG +3;
  g2L: CMRG +1). Over the three sets g2L has 2,139 indel errors and g2 2,141,
  so **g2L** is taken.
- **The indel gap to minibwa shrinks** from 43 to 11 on HG002 v5.0q, from 14
  to 7 on CMRG and from 9 to 5 on HG005.
- **Per site** (`bench/vc/indel_sites.py`, S_wpair against g2L): g2L fixes
  30 sites on HG002 v5.0q (28 with an indel of 12 or more bases), 9 on CMRG
  (7) and 4 on HG005 (4: insertions of 24, 27 and 35 bases at chr20
  38,166,305, 38,790,115 and 52,354,715, a 34-base deletion at chr21
  45,989,998), and adds no indel error anywhere. g2 adds one, a 1-base
  insertion FP at chr20 64,201,982.
- **What it cannot reach.** Of HG005's two remaining long-insertion misses,
  at chr20 18,898,847 (28 bases) CERTA's reads now carry the insertion as
  minibwa's do (the same CIGARs), and the call differs for other reads. At
  chr20 63,732,368 (32 bases) CERTA keeps alignments like 33M3D63M4I14M37S:
  under minibwa's own scores they outscore minibwa's (33M3D21M32I65M) on all
  four reads, 172, 166, 166 and 136 against 165, 165, 165 and 125. minibwa
  aligns through the insertion because its chain has seeds on both sides, not
  for a better score; no realignment by score reaches it.

Replacements found (full window; records with a clip of 10 or more bases):

| genome | records | aligned again | replaced (g2) | with a gap of 12+ (g2L) | CPU (one core) | memory |
|---|---:|---:|---:|---:|---:|---:|
| HG002 | 19,330,399 | 570,960 | 25,739 | 8,370 | 419 s | 2.9 GiB |
| HG005 | 19,642,312 | 541,584 | 23,904 | 6,967 | 319 s | 2.9 GiB |

The tool's memory is its own copy of the reference; in the mapper the
realignment needs about 80 KB per thread. HG002's CPU is that of the first
version of the fill; HG005's that of the second, which gives the same
replacements. 1,329 of HG005's replacements (65 with a gap of 10+ bases) do
not overlap the alignment they replace: they move a read with a long clip to
a slightly better partial alignment up to about 190 bases away.

**Cheaper, at the locus.** Two changes cut the cost for the mapper, both in
`gap2.h`: the fill covers only the diagonals within 100 of the record's
alignment (its first and last aligned base), and a score-only pass decides
whether the traceback runs. On HG005 that takes 126 s instead of 319 s and
keeps 6,899 of the 6,967 long-gap replacements as they are; 12 get another
alignment, 56 drop out (28 of them do not overlap the record's alignment),
and 35 come in. A pre-check for a 12-mer of the clip in the window instead
(`gap2_anchor`) would align 84,112 records instead of 541,584 but lose 713 of
the 6,967.

A first HG002 run of both variants read HG005's realigned CRAMs, through a
scratch file name both genomes shared (32,406 indel errors); it was
discarded, the script fixed (one scratch folder per genome) and HG002 run
again.

## In the mapper: `--long-gaps` (2026-12-17)

g2L went into the mapper as `--long-gaps 1` (`include/certa/long_gaps.h`,
called by the SAM writer in `src/sam_output.cpp`). It is the banded fill
and score-only pass above. A record with a soft clip of 10 or more bases
shows the realignment only if it has a gap of 12 or more bases and
overlaps the certified alignment. `OP` and `OC` keep the certified
alignment, and `certa check` verifies against them (THEORY.md §8).

The rule is the one above, with the same build and `--long-gaps 0` as the
baseline (S_lg0). S_lg0's records are byte-identical to those of main's
build (f601dc6), checked on the first 200,000 pairs of the HG002 subset.
Both runs were mapped on a2 by `bench/vc/long_gaps_vc.sh` (`--intervals
--iv-pair all --iv-rescue local --mapq pair`) and called as above. CPU and
memory are those of mapping the HG002 subset on a2's 64 threads, two runs
each back to back, SAM to /dev/null; minibwa's are from its 30× run:

| caller input | HG002 SNV | HG002 indel | CMRG SNV | CMRG indel | HG005 SNV | HG005 indel | CPU | memory |
|---|---:|---:|---:|---:|---:|---:|---|---|
| S_lg0 | 1,754 | 1,797 | 768 | 276 | 576 | 74 | **3,151 s** | 21.6 GiB |
| S_lg1 | 1,746 | **1,765** | **766** | **270** | 575 | 69 | 3,288 s | 21.6 GiB |
| minibwa | **1,745** | 1,775 | 800 | 278 | **543** | **63** | 75,512 s (30×) | **9.5 GiB** |

- **It passes.** Indel errors fall on all three sets (−32, −6, −5), and SNP
  errors fall too (−8, −2, −1). The cost is 4.3 % more CPU on HG002
  (3,151 → 3,288 s) and 4.7 % on HG005 (2,971 → 3,109 s), with 0.04 GiB
  more memory, so it is on by default.
- **CERTA now makes fewer indel errors than minibwa on HG002:** 1,765
  against 1,775 on v5.0q and 270 against 278 on CMRG. On HG005 it is still
  behind, 69 against 63.
- **Per site** (`indel_sites.py`, S_lg0 against S_lg1):
  - fixed: 30 sites on HG002 v5.0q (28 with an indel of 12 or more bases)
    and 8 on CMRG (7);
  - fixed on HG005: 5 sites, the insertions of 24, 27, 36 and 35 bases at
    chr20 38,166,305, 38,790,115, 50,366,199 and 52,354,715, and the
    34-base deletion at chr21 45,989,998;
  - added: no indel error anywhere.
- **Records realigned:**
  - HG002: 8,317 of the 19,332,310 in the targets. The longest gap is a
    deletion in 5,247 (502 of 50 or more bases) and an insertion in 3,070.
  - HG005: 6,883 of 19,645,350 (4,273 deletions, 2,610 insertions).
- **The truth sets do not change** ([truth_long_gaps.md](truth_long_gaps.md)).
  Tests A, B and H have the same share at the locus and the same confident
  errors at every N. Of the mates shown differently (4,781, 6,863 and
  7,561), 1,371, 666 and 735 have a truth, and none of them crosses the
  locus boundary.
- **HG005's remaining indel gap:** 11 sites are errors only for CERTA, and
  7 only for minibwa.
  - Two are the long insertions above that no realignment by score
    reaches (chr20 18,898,847 and 63,732,368).
  - One is a 12-base insertion at chr16 70,957,723 (FN and FP).
  - The rest are indels of 1–6 bases.
