# Why the first refit's replay differed (2026-12-28)

`truth_refit.sh check` maps a test with `--mapq pair`, using a build with the
refitted headers. It then replays the trees on the features of the same reads
(`truth_mapq_pair.py replay --bwa`). In November the two matched on every mate
([replay.md](../truth_2026-11_refit/replay.md)). The first refit's check
stopped at test A:

| `--mapq pair` run on test A | trees | features replayed | mapped mates | MAPQ differs |
|---|---|---|---|---|
| refit build | refit (pair) | `--t2t --feature-tags`, `--long-gaps 1` (the first run's A.edit.npz) | 19,940,651 | 8,155 |
| refit build, `--t2t` | refit (T2T) | the same | 19,940,651 | 6,033 |
| main's build | committed (pair) | the same | 19,940,651 | 8,651 |

Main's own build differs about as often, so the new trees are not the cause.
[replay_diag.out](first_run/replay_diag.out) has the runs.

**What differs.**
- *Placements:* identical across the `--mapq pair` runs: the refit build's,
  main's, with `--feature-tags` and with `--t2t`. Every record has the same
  name, flag, contig and POS.
- *Unmapped partners:* none of the mates that differ has a partner mapped in
  only one of the runs.
- *Other record fields:* between a feature run with the point MAPQ and one
  with `--mapq pair`, only MAPQ and XQ differ, and both by design. MAPQ is
  the model's own output. XQ is capped at the MAPQ written, after both mates'
  inputs have been read.

**The cause: `--long-gaps`.** It has been on by default since 2026-12-17,
after November's check.
- It aligns again, at the certified locus, every record with a long soft clip,
  and writes that alignment: its CIGAR, NM, clips, AS, POS and TLEN.
- `--mapq pair` reads the certified alignment instead. `RecordWriter::pair_interval`
  runs the model before `shown` realigns the record.
- So on pairs with a realigned mate, the SAM fields that `feat` reads are not
  the model's inputs.
- On test A, `--long-gaps 1` against `--long-gaps 0`, both with `--t2t
  --feature-tags`, changes the records of 8,314 of the 10,000,000 pairs
  ([fields_A_lg1_vs_lg0.txt](fields_A_lg1_vs_lg0.txt)):

| field | mates | pairs |
|---|---|---|
| NM | 8,394 | 8,300 |
| clip | 7,487 | 7,423 |
| TLEN | 7,464 | 3,732 |
| AS | 6,534 | 6,477 |
| unclipped start | 4,781 | 4,731 |

**The check.** Test A's features were taken again with `--long-gaps 0`, so the
records show the certified alignments ([replay_diag2.out](replay_diag2.out)).
The `--mapq pair` runs above (default `--long-gaps 1`) were then replayed
against them:

| `--mapq pair` run on test A | trees | features replayed | MAPQ differs |
|---|---|---|---|
| refit build | refit (pair) | `--feature-tags --long-gaps 0` | 0 of 19,940,651 |
| main's build | committed (pair) | the same | 0 of 19,940,651 |
| refit build, `--t2t` | refit (T2T) | `--t2t --feature-tags --long-gaps 0` | 0 of 19,940,651 |

**Conclusions.**
- CERTA evaluates the trees exactly.
- The first refit was fitted, cross-validated and held out on features that
  differ from the model's inputs on about 0.08 % of the pairs.
- The second run takes its features with `--long-gaps 0`
  (`truth_refit.sh features`). Everything else, the rules included, is
  unchanged.
- The first run's tables are kept in [first_run/](first_run/).
