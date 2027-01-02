# A T2T-CHM13 index of GRCh38's hard regions alone (2027-01-02)

`--t2t` maps every pair on T2T-CHM13 as well and holds a second index. On
test H its peak memory is 42.81 GiB, against the default build's 24.78 GiB,
and its CPU is 7,922 s against 4,254 s. This check asks whether an index of
part of T2T-CHM13 could keep most of its gain. It is an estimate made from
existing runs before building anything
([truth_t2t_regions.py](../../truth_t2t_regions.py)). The rule for reading it
was fixed before the run ([PLAN.txt](PLAN.txt)).

- *The sets:* each holds T2T-CHM13's sequence that does not lift to GRCh38
  (6.81 % of it).
  - *R0:* nothing else: a sink for the sequence GRCh38 lacks.
  - *R1:* and the sequence that lifts into GIAB's low-mappability regions and
    segmental duplications (`Union/GRCh38_alllowmapandsegdupregions`).
  - *R2:* and the sequence that lifts into any of GIAB's difficult regions
    (`Union/GRCh38_alldifficultregions`).

  The rest would be masked to N, so that the chain still lifts what is left.
- *The estimate:* a mate keeps `--t2t`'s MAPQ when BWA-MEM2's placement of it
  on T2T-CHM13 lies in the set, and takes the default build's otherwise.
  BWA-MEM2's placement (November's runs) stands in for CERTA's own, which the
  records do not keep. Both runs place every mate alike, so only the MAPQ
  mixes.
- *Each share's cell:* misplaced mates per million among the run's N most
  confident labelled mates, at N = that share of them. In brackets: the
  share of `--t2t`'s gain (the default's figure minus `--t2t`'s) that the
  estimate keeps.
- *CPU and memory:* the two runs' time files, on galaxy. An estimate's
  memory is `--t2t`'s peak with the T2T index masked to the set, the index's
  size taken from its layout. Its CPU is not measured.

## Test H (HG005, held out)

Without chrX's PAR labels (30,766,319 mates):

| run | T2T-CHM13 indexed | 99.75 % | 99.29 % | 98.00 % | 95.00 % | CPU | memory |
|---|---:|---:|---:|---:|---:|---:|---:|
| default build | none | 397.9 | 144.3 | 47.7 | 15.2 | 4,254 s | 24.78 GiB |
| `--t2t` | 100 % | 210.7 | 59.8 | 17.9 | 5.4 | 7,922 s | 42.81 GiB |
| R0, estimate | 6.8 % | 384.2 (7 %) | 130.9 (16 %) | 42.8 (17 %) | 12.5 (28 %) | not measured | about 26.6 GiB |
| R1, estimate | 15.3 % | 223.9 (93 %) | 66.1 (93 %) | 25.0 (76 %) | 8.2 (72 %) | not measured | about 28.1 GiB |
| R2, estimate | 25.4 % | 219.1 (96 %) | 60.2 (100 %) | 22.0 (86 %) | 6.8 (86 %) | not measured | about 29.8 GiB |

With all labels (30,792,296 mates):

| run | T2T-CHM13 indexed | 99.75 % | 99.29 % | 98.00 % | 95.00 % | CPU | memory |
|---|---:|---:|---:|---:|---:|---:|---:|
| default build | none | 589.2 | 158.7 | 50.9 | 15.4 | 4,254 s | 24.78 GiB |
| `--t2t` | 100 % | 326.4 | 66.6 | 19.5 | 5.5 | 7,922 s | 42.81 GiB |
| R0, estimate | 6.8 % | 569.9 (7 %) | 143.8 (16 %) | 45.6 (17 %) | 12.7 (28 %) | not measured | about 26.6 GiB |
| R1, estimate | 15.3 % | 358.1 (88 %) | 75.4 (90 %) | 25.8 (80 %) | 8.3 (72 %) | not measured | about 28.1 GiB |
| R2, estimate | 25.4 % | 346.5 (92 %) | 69.3 (97 %) | 23.0 (89 %) | 7.0 (85 %) | not measured | about 29.8 GiB |

## Where the gain lies

The misplaced mates in each run's N, without the PAR labels, by where
BWA-MEM2 places them on T2T-CHM13:

| N | run | no lift | lifts into R1's regions | lifts into R2's other regions | lifts outside both | CPU | memory |
|---|---|---:|---:|---:|---:|---:|---:|
| 99.75 % | default build | 1,727 | 9,574 | 52 | 860 | 4,254 s | 24.78 GiB |
| 99.75 % | `--t2t` | 537 | 5,217 | 16 | 696 | 7,922 s | 42.81 GiB |
| 99.29 % | default build | 658 | 3,220 | 9 | 520 | 4,254 s | 24.78 GiB |
| 99.29 % | `--t2t` | 100 | 1,253 | 2 | 474 | 7,922 s | 42.81 GiB |
| 98.00 % | default build | 262 | 1,034 | 5 | 138 | 4,254 s | 24.78 GiB |
| 98.00 % | `--t2t` | 61 | 378 | 1 | 99 | 7,922 s | 42.81 GiB |
| 95.00 % | default build | 115 | 305 | 1 | 23 | 4,254 s | 24.78 GiB |
| 95.00 % | `--t2t` | 0 | 142 | 0 | 18 | 7,922 s | 42.81 GiB |

(BWA-MEM2 leaves 3,402 labelled mates unmapped on T2T-CHM13. None of them
is misplaced in either run's N.)

- **Most of the gain is in R1's regions.** The misplaced mates that
  `--t2t` removes mostly lift into GRCh38's low-mappability regions and
  segmental duplications (4,357 of 5,747 at 99.75 %). Most of the rest do not
  lift at all (1,190).
- **A sink for the sequence GRCh38 lacks is not enough.** R0 keeps 7–28 %
  of the gain. This agrees with November's check of the false SNV calls only
  CERTA makes: T2T-CHM13 put 12–13 % of their false-allele reads in
  sequence GRCh38 lacks, and 29–51 % elsewhere in GRCh38
  ([lean_t2t.md](../truth_2026-11_lean/lean_t2t.md)).

## By the plan's rule

**No set passes, so the lead closes.** The rule asked for a set that
indexes at most 25 % of T2T-CHM13 and keeps at least 80 % of the gain at
each of the four N, without the PAR labels.
- *R1* indexes 15.3 %. It keeps 93 % at 99.75 and 99.29 %, but only 76 % at
  98 % and 72 % at 95 %.
- *R2* keeps 86–100 %, but it indexes 25.4 %.

## Post hoc: why R1 falls short at 98 and 95 %

This check was made after the rule was read
([posthoc.py](posthoc.py), [posthoc.md](posthoc.md)).

- **The shortfall comes mostly from how the estimate mixes MAPQ.** Its
  extra misplaced mates at 98 and 95 % are mostly mates inside R1, which
  carry `--t2t`'s own MAPQ:
  - at 98 %, 598 of them fall within the estimate's N, against 378 within
    `--t2t`'s;
  - at 95 %, 199 against 142.

  The other mates carry the default build's MAPQ, from another model. That
  moves the boundary of the estimate's N, and more of R1's misplaced mates
  fall inside it.
- **Outside R1, little is lost at the loose N.** The estimate's misplaced
  mates outside R1 that `--t2t` keeps out of its N are 27 at 98 % and 6 at
  95 %. At 99.75 % they are 176. BWA-MEM2 lifts 89 % of those 176 to their
  truth from T2T-CHM13, in sequence outside R1 that `--t2t` reads and R1
  would not.
- **Counted class by class, R1 would keep 95–98 % of the gain at every N.**
  This count takes each class's misplaced mates from `--t2t`'s N inside R1
  and from the default's N outside it, with or without the PAR labels.

  A model refit on a masked index would rank every mate by one model. So it
  could come closer to this count than the estimate does, but only a build
  can tell. The build would need:
  - an index of the masked T2T-CHM13;
  - test B mapped with it, and the T2T model refit on those records;
  - test H at matched N, and timing;
  - DeepVariant on HG002, HG005 and HG001.

## The memory

- **Where the full T2T index's 21.32 GiB goes:** 2.90 GiB of reference
  (a byte a base), 17.42 GiB of entries (6 bytes each) and a 1.00 GiB
  bucket directory.
- **Masking removes entries alone:** R0 would still hold 5.09 GiB, R1
  6.57 GiB and R2 8.33 GiB. With R1, `--t2t`'s peak would be about 28 GiB
  instead of 42.81.
- **Storing only the kept sequence**, with a smaller directory, would save
  about 3 GiB more. That needs the chain's coordinates moved, a code change.

## What it leaves

- **Whether to build R1 anyway.** The rule says no. The post hoc count says
  R1 might keep nearly all of the gain.
- **CPU is not estimated.** With most of T2T-CHM13 masked, most pairs would
  find no T2T placement. That could make the T2T pass faster, or slower if
  such pairs go on searching.
- **The masked index's own placements.** A mate whose T2T copy is masked
  may find a worse copy inside R1. It would then look placed elsewhere, or
  confirmed at the wrong copy. The estimate cannot see that; a refit could
  learn it in part.

## Runs and checks

- **Runs:** on galaxy, 2027-01-02, at nice 10 on cores 64–71
  ([run.sh](run.sh), [run.out](run.out)). No reads were mapped.
  - *The estimate:* 20:43–20:46 UTC, 150 s, peak 3.9 GiB ([H.time](H.time)).
  - *The post hoc check:* 20:46–20:48 UTC, 100 s, peak 4.3 GiB
    ([posthoc.time](posthoc.time)).
  - *A first run of both* (20:27–20:34 UTC), before the class tables had
    their CPU and memory columns, gave the same figures: H.tsv was the same
    byte for byte, and so were the class counts.
- **Inputs:** their checksums are in [inputs.md5](inputs.md5). The truth and
  both CERTA runs are the same files as in
  [truth_2027-01_nopar](../truth_2027-01_nopar/README.md), and the default
  and `--t2t` figures are the same as there.
- **Placements:** the same in both CERTA runs.
- **The script was tested on synthetic data:**
  - the chain's coverage, the BED overlap on both strands, the index layout
    and the pro rata weights, each against a hand count;
  - end to end: with every mate in the set the estimate reproduces `--t2t`,
    and with none it reproduces the default.

## Files

- [PLAN.txt](PLAN.txt): the question, the estimate and the rule, fixed
  before the run.
- [H.md](H.md), [H.tsv](H.tsv): the estimate's report and its figures.
- [posthoc.py](posthoc.py), [posthoc.md](posthoc.md): the post hoc check.
- [inputs.md5](inputs.md5), [run.sh](run.sh), [run.out](run.out),
  [H.time](H.time), [posthoc.time](posthoc.time): the runs.
