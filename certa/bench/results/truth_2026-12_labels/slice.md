# Labels from the pair certificate: the 200,000-pair slice

*(2026-12-19.)*
- **Reads:** the first 200,000 pairs of Test B (HG002 NovaSeq X).
- **Mapping:** on a2 (64 threads) to both haplotype genomes.
- **Labelling:** on galaxy with `bench/truth_label.py --margin 2 --pair-margin 10`, minibwa's haplotype mappings as the check.
- **Builds:**
  - old: the build of PR d0bromir/algorithms#134, c26df82;
  - fix: XS no longer counts shifted copies of the pair's own mates;
  - fix + pre-check: the same, with `window_parts_absent`.
- **Depth:**
  - default: `--pair-prove 10 --pair-giveup 10 --pair-anchors 16`;
  - 40: `--pair-prove 40 --pair-giveup 0 --pair-anchors 64`.

## S − XS of the pairs the pair certificate places (maternal haplotype)

**Which pairs:** both mates tier PR, with equal XS; S = AS + AS(mate).

**"After a repeated base":** at least one mate's first aligned base
equals the reference base before it (`diag/pr_left.sh`, `diag/tab.py`).

| S − XS | old, depth 40: pairs (after a repeated base) | fix, default depth | fix, depth 40 |
|---|---|---|---|
| 0–4 | 8,336 (48.1 %) | 7,887 (48.3 %) | 7,892 (48.2 %) |
| 5 | 2,627 (49.1 %) | 1,881 (49.9 %) | 2,654 (49.3 %) |
| 6 | 54 (59.3 %) | 53 (56.6 %) | 63 (54.0 %) |
| 7 | 2,588 (**97.2 %**) | 53 (45.3 %) | 108 (50.0 %) |
| 8–9 | 1,735 (0.0 %) | 130 (40.0 %) | 264 (43.9 %) |
| 10 | 357 (0.0 %) | 4,104 (51.5 %) | 1,194 (48.6 %) |
| 11–12 | 270 (0.0 %) | 6 (50.0 %) | 172 (45.3 %) |
| 13–19 | 0 | 9 (55.6 %) | 1,262 (50.6 %) |
| 20–29 | 0 | 6 (50.0 %) | 1,486 (52.1 %) |
| 30–39 | 0 | 2 (0.0 %) | 740 (52.8 %) |
| 40 | 0 | 0 | 132 (51.5 %) |
| pairs | 15,967 | 14,131 | 15,967 |
| S − XS ≥ 10 | 627 | 4,127 | 4,986 |

**Before the fix:**
- No pair had S − XS above 12.
- At 7, nearly every pair had a mate after a repeated base.
- Between 8 and 12, no pair had one.

XS counted shifted copies of the pair's own mates.
- With a repeated base, one base to the left with a 1-bp deletion costs 7.
- Otherwise the shift costs 8–12.

**After the fix,** every margin has the background rate of about 50 %. At
depth 40, the margin stops at the depth, 40.

## Labels

| labels | mates with a truth | labelled by the pair | in segmental duplications (share of the truth) | lowmap ∩ segdup | pair labels minibwa disagreed with (dropped) |
|---|---|---|---|---|---|
| CERTA 0.5 (edit certificate only) | 321,770 (80.44 %) | 0 | 2.701 % | 4.912 % | — |
| old, default depth | 322,409 | 638 | 2.731 % | 4.986 % | 0 |
| old, depth 40 | 322,483 | 782 | 2.750 % | 5.003 % | 0 |
| fix, default depth | 327,137 | 5,366 | 2.922 % | 5.461 % | 56 |
| fix, depth 40 | 327,969 (81.99 %) | 6,268 | 3.053 % | 5.652 % | 66 |

**Edit labels agree where both have one:** 321,722 of 321,722 at depth 40.

**At depth 40, 48 mates lose their edit label.** More anchors certify their
pair, so these mates are placed by the pair there.

## minibwa's disagreements

`diag/pair_dis.sh` lists the mates of pairs that are unique by ≥ 10 at
depth 40 and that minibwa places more than 20 bp from CERTA on the same
haplotype. It compares aligned starts, so a soft clip counts as a shift.
There are 31 such mates (`dis.tsv`).

- **27 are at another copy.** minibwa's MAPQ there is 0 or 1.
  - 22 form a proper pair in minibwa (11 pairs; one is on chrX, which both
    haplotype genomes carry). Each pair scores ≤ XS under BWA-MEM's scoring,
    computed from minibwa's NM and CIGAR. Four score exactly XS, so the
    bound is attained:
    - b104560: 290;
    - b173219: 278;
    - b191505: 290;
    - b124113: 284.
  - 5 are mates minibwa did not pair. It put one mate 74 kb to 2.3 Mb from
    the other.
- **2 are shifted by 93 and 84 bp in a tandem repeat** (b61433/2,
  b20052/1). Both placements are exact. A shift that overlaps the pair's
  own mate is not another pair, so XS does not bound it. Both shifts are
  within the 150 bp of "at the locus".
- **2 write a long indel near the mate's start differently:**
  - b153905/2: a 20-bp deletion against a 19-bp soft clip;
  - b170768/2: a 10-bp insertion against a 28-bp deletion.

## Cost

**Setup:** a2, 64 threads, the maternal haplotype. Each build ran three
rounds, alternating, with the SAM written to /dev/null. The table gives the
median of the three.

| build | default depth: wall / CPU | depth 40: wall / CPU | peak memory |
|---|---|---|---|
| old | 2.20 / 17.23 s | 2.20 / 20.43 s | 21.7 GiB |
| fix | 2.20 / 18.51 s (+7.4 %) | 2.22 / 21.65 s (+6.0 %) | 21.7 GiB |
| fix + pre-check | 2.19 / 17.30 s (+0.4 %) | 2.21 / 20.24 s (−0.9 %) | 21.7 GiB |

**The rounds' CPU times:**
- old: 17.47, 17.22, 17.23 s at the default depth, and 20.12, 20.43,
  20.45 s at depth 40;
- fix + pre-check: 17.48, 17.27, 17.30 s at the default depth, and 20.24,
  20.53, 19.95 s at depth 40.

The pre-check takes away the DP's cost. It changes no record:
- the slice gives the same SAM records at both depths (cmp45);
- all of Test B gives the same records, on GRCh38 and on the maternal
  haplotype at depth 40 (md5, `runs_a2.log`).
