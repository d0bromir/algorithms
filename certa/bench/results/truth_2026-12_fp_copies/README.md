# HG002's extra low-map false-allele reads: CERTA's copy against minibwa's, scored the same way (2026-12-30)

*[PLAN.txt](PLAN.txt) was committed at 16:58:50 UTC (4b7332d), before any GRCh38 sequence at these loci was
read. One clarification, on a check, was committed at 17:04:52 UTC (4864dfe), before any score difference
between the aligners was computed.*

## Question

On HG002, the 55 false SNV calls in hard-to-map sequence outside the segmental duplications that only CERTA's
`--t2t` refit makes rest on 156 false-allele reads that minibwa does not count. minibwa puts 69 of them at
another copy on the same contig ([where the false allele lies](../truth_2026-12_fp_ends/README.md)). Scored the
same way, which copy is better for those reads, CERTA's or minibwa's?

**They tie, by the plan's rule: 44 of the 69 score within one mismatch at both copies, 36 exactly the same.**
CERTA still gives 41 of the 44 MAPQ 20-59. 34 of the tied copies lie within 500 bp of each other, inside the
insert, so the mate cannot tell them apart either.

## What was compared

- *Scoring:* BWA-MEM's defaults: match +1, mismatch -4, a gap of k bases -(6 + k), -5 for each clipped read end,
  -1 for a base N. The score of a locus is the larger of the record's own CIGAR there, and the best alignment of
  the read within 16 diagonals of the record's start before clipping, over GRCh38 from 40 bp before the record to
  40 bp after it ([`vc/fp_copies.py`](../../vc/fp_copies.py)). D is the score at CERTA's copy less the score at
  minibwa's. The classes are *equal* (|D| <= 4, less than one mismatch), *CERTA's better* (D >= 5) and
  *minibwa's better* (D <= -5).
- *Reads:* the 69 of [where the false allele lies](../truth_2026-12_fp_ends/README.md) that minibwa puts at
  another copy: 36 at another locus, and 33 aligned 21 bp or more from the site.
- *Sequences:* the reads as sequenced, from the FASTQ of `S_t2trefit`'s records of the site reads (a2's
  `~/vc/diag/fpreads`). The plan named the haplotype SAMs, but those hold no sequence for 49 of the 133 mates:
  CERTA placed those mates on neither haplotype, and minibwa's haplotype SAMs keep no sequences. Where both
  sources hold a read, they agree.
- *GRCh38:* 187 windows by `samtools faidx` of a2's reference, the one the variant calls used
  ([regions.txt](regions.txt)).

**Checks** (before any reading, [copies.md](copies.md)):
- NM recomputed from the read, the window and the CIGAR equals each record's NM tag for all 133, 133, 106 and
  100 records of `S_t2trefit`, `S_refit`, minibwa and BWA-MEM2.
- BWA-MEM2's AS equals the best contiguous stretch of its CIGAR's score for 98 of its 100 records. The plan first
  asked for its whole CIGAR's score, and that check failed (87 of 100). BWA-MEM keeps its local extension's best
  score as AS even where it extends the alignment to the read end; the 13 that differ all had AS above their
  CIGAR's score, by 1-4. The plan's clarification says so.
- CERTA's AS equals its CIGAR's score, less 5 per clipped end, for all 133 records.

## The reading

By [copies.md](copies.md):

| aligner | reads at another copy | equal (abs D <= 4) | CERTA's copy better (D >= 5) | its own copy better (D <= -5) | CPU | memory |
|---|---:|---:|---:|---:|---:|---:|
| minibwa | 69 | **44** | 21 | 4 | 75,512 s | 9.5 GiB |
| BWA-MEM2 | 30 | 25 | 2 | 3 | 333,333 s | 34.6 GiB |

`S_t2trefit` places all of these reads at its own copy (6,461 s, 42.8 GiB). CPU (user + system) and memory are as
in [truth_2026-12_fp_reads](../truth_2026-12_fp_reads/README.md): CERTA's for mapping the HG002 subset,
minibwa's and BWA-MEM2's for the 30x pass. The scoring itself took 3 s on the PC.

- **The rule: the copies tie** for 44 of the 69 (64 %). D is 0 for 36 of them; by minibwa's class, 21 of the 36
  at another locus and 23 of the 33 shifted ones tie.
- **BWA-MEM2 agrees:** where it puts a read at another copy (30 of the 156), 25 tie.
- D for minibwa's 69: 1 at -10 or less, 3 at -9 to -5, 1 at -4 to -1, 36 at 0, 7 at 1 to 4, 8 at 5 to 9, 13 at
  10 or more. The median score is 116 at both copies: these reads differ from GRCh38 by several bases wherever
  they go.

## What else the scores show

These were looked at after the reading.
- **The tied copies are near each other.** Of the 44, 23 are within 150 bp of each other, 11 at 151-500 bp, and
  10 more than 10 kb apart. CERTA's insert is about 375 bp (the median over the 156 reads' pairs; quartiles
  258-541), so the mate cannot separate the 34 within 500 bp.
- **CERTA is confident on ties; minibwa mostly is not.** CERTA's MAPQ on the 44: 40-59 for 31, 20-39 for 10,
  5-19 for 2, 60 for 1; without `--t2t`, 37 are at 5 or more. minibwa's MAPQ at its copy is below 5 for 30 of
  them. They are 34 mates at 18 of the 55 sites. CERTA's tiers: IV 19, PR 11, R 6, MR 5, S1 2, S0 1.
- **Where CERTA's copy is better (21),** minibwa is the one that is off, with MAPQ 5 or more for 14. All 21
  copies are within 500 bp. CERTA's tiers: IV 16, S1 5.
- **BWA-MEM2's own second copy:** its AS equals its XS for 69 of the 156 reads, and is within 4 of it for 19
  more. That is 88 of the 120 reads in its targets. For the 51 that minibwa leaves below MAPQ 5 at the site,
  AS equals XS for 26 and is within 4 for 8.

## What it says

- **The extra evidence is reads that fit two nearby copies equally well.** For most of them CERTA claims one copy
  with MAPQ 20-59, where minibwa (and BWA-MEM2's XS) see a tie. DeepVariant counts CERTA's, so its false alleles
  reach the pileup.
- **A lead in the code (not yet tested).** CERTA decides what counts as another copy by overlap on the
  reference.
  - The pair certificate's other pair must have a mate that does not overlap R1's: "a shifted copy of R1's own
    alignment is not one" (`include/certa/pair.h`).
  - In interval mode, a pair's second-best score skips candidates whose mates overlap the best pair's
    (`same_locus`, `include/certa/interval.h`).
  - So a tandem copy shifted by less than a read length never counts against MAPQ. 23 of the 44 tied copies are
    that close. The certified bounds are defined that way (XQ is about non-overlapping loci), but the point
    MAPQ need not be. BWA-MEM lets hits that cover the same part of the read compete wherever they lie on the
    reference.
- **Next, by the rule:** why CERTA's tiers do not count the other copy, and a fix. The fix would count an
  alignment on another diagonal (shifted by more than the indel band) as a second copy in the point MAPQ, and
  in the `--mapq pair` features. Then score it on HG002's DeepVariant errors, and hold it out on HG001 and HG005.
  XO, the best other candidate's distance, is in the `--feature-tags` run on galaxy (`feat.bam`), for the
  copies CERTA did see.

## Files

- [PLAN.txt](PLAN.txt): the plan, its rule and the clarification of the AS check.
- [copies.md](copies.md): `python vc/fp_copies.py score DIR windows.fa --fq R1.fq R2.fq single.fq`, with DIR the
  local copy of a2's `~/vc/diag/fpreads` and the FASTQ from there.
- [regions.txt](regions.txt): `vc/fp_copies.py regions DIR`, the windows fetched. The windows themselves
  (`windows.fa`, md5 edb4c1d8...) are in a2's `~/vc/diag/copies`.
