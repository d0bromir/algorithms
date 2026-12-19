# `certa check` on the fitted MAPQs (2026-12-18)

The runs behind
[VALIDATION_RESULTS.md, "`certa check` on the fitted MAPQs"](../../VALIDATION_RESULTS.md#certa-check-on-the-fitted-mapqs).

- **Reads:** the first 200,000 pairs of the 30× HG002 chr20 subset (a2
  `~/vc/subset_HG002`, also used for the variant calls).
- **Index:** GRCh38, `grch38.s1v3.cidx`; with `--t2t`, also `hs1.cidx` and
  UCSC `hs1ToHg38.over.chain`.
- **Builds:**
  - before: the committed build 279df86 (`claude/certa-indels`);
  - after: the same with `cap_xq` and `pair_model_mapq_certified`.
  - Both were built on a2 with `scripts/build.sh`'s flags (g++, `-O3
    -march=native`).
- **Runs on a2:** 16 threads, run one after another. The unit tests on seeds
  1 and 2 and the mutants ran at the same time, so the times show no
  regression but are not a benchmark.
- **Commands:**
  - map: `certa map grch38.s1v3.cidx R1.fq R2.fq OPTS -t 16 -o x.sam`, where
    OPTS is nothing (`default`), or `--intervals --iv-pair all --iv-rescue
    local --witness` (`point`), plus `--mapq pair` (`pair`), `--mapq cal`
    (`cal`), or `--mapq pair --mapq-scale phred` (`phred`);
  - check: `certa check grch38.s1v3.cidx x.sam --failures x.fails`.
- **Comparison:** the two outputs were compared record by record. Headers
  were identical apart from `@PG`. Every record that differs keeps every
  field and tag except XQ and XH, and has XQ = min(XQ before, MAPQ). XH
  disappears only where XQ became 0.
- **Times:** `/usr/bin/time`, as wall s, CPU (user) s and peak memory in
  kB.

## a2 (output of the verification script)

```
build.sh (unit tests seed 20260927, bio tests) exit 0
XQ cap: 3392 of 4000 --mapq cal, 5011 of 7644 --mapq pair and 4848 of 8000 certified mates' records capped, XQ <= MAPQ in all
all certificate checks passed
all bio checks passed
map head default exit 0 (wall s, user s, max kB): 2.00 14.06 21916636
map new default exit 0 (wall s, user s, max kB): 2.07 14.16 21911040
compare default: records 361820: identical 361820, XQ lowered to MAPQ 0 (XH dropped as XQ became 0: 0), other differences 0; XQ above MAPQ: committed 0, fixed 0
map head point exit 0 (wall s, user s, max kB): 4.59 54.47 21933412
map new point exit 0 (wall s, user s, max kB): 4.59 53.07 21937164
compare point: records 400000: identical 400000, XQ lowered to MAPQ 0 (XH dropped as XQ became 0: 0), other differences 0; XQ above MAPQ: committed 0, fixed 0
check head point exit 0: accepted 100.0000% [check] wrong_xq: 0 [check] xs_unproven: 0  (3.73 134.29 21522112)
check new point exit 0: accepted 100.0000% [check] wrong_xq: 0 [check] xs_unproven: 0  (3.72 128.14 21521100)
map head pair exit 0 (wall s, user s, max kB): 4.64 53.51 21943036
map new pair exit 0 (wall s, user s, max kB): 4.67 54.41 21939344
compare pair: records 400000: identical 398004, XQ lowered to MAPQ 1996 (XH dropped as XQ became 0: 12), other differences 0; XQ above MAPQ: committed 1996, fixed 0
check head pair exit 2: accepted 99.3390% [check] wrong_xq: 1996 [check] xs_unproven: 648  (Command exited with non-zero status 2
3.61 127.54 21524276)
check new pair exit 0: accepted 100.0000% [check] wrong_xq: 0 [check] xs_unproven: 0  (3.66 127.42 21523244)
map head cal exit 0 (wall s, user s, max kB): 4.54 52.82 21934532
map new cal exit 0 (wall s, user s, max kB): 4.58 53.35 21938496
compare cal: records 400000: identical 376641, XQ lowered to MAPQ 23359 (XH dropped as XQ became 0: 0), other differences 0; XQ above MAPQ: committed 23359, fixed 0
check head cal exit 2: accepted 93.9753% [check] wrong_xq: 23359 [check] xs_unproven: 740  (Command exited with non-zero status 2
3.16 95.99 21522120)
check new cal exit 0: accepted 100.0000% [check] wrong_xq: 0 [check] xs_unproven: 0  (3.63 128.94 21522624)
map head phred exit 0 (wall s, user s, max kB): 4.68 54.63 21936540
map new phred exit 0 (wall s, user s, max kB): 4.67 53.80 21939736
compare phred: records 400000: identical 377547, XQ lowered to MAPQ 22453 (XH dropped as XQ became 0: 12), other differences 0; XQ above MAPQ: committed 22453, fixed 0
check head phred exit 2: accepted 94.2673% [check] wrong_xq: 22453 [check] xs_unproven: 478  (Command exited with non-zero status 2
3.18 100.41 21521596)
check new phred exit 0: accepted 100.0000% [check] wrong_xq: 0 [check] xs_unproven: 0  (3.69 128.60 21523132)
seed 1 exit 0
seed 2 exit 0
XQ cap: 3340 of 4000 --mapq cal, 5033 of 7610 --mapq pair and 4902 of 8000 certified mates' records capped, XQ <= MAPQ in all
all certificate checks passed
XQ cap: 3392 of 4000 --mapq cal, 5036 of 7590 --mapq pair and 4834 of 8000 certified mates' records capped, XQ <= MAPQ in all
all certificate checks passed
XQ3	OK	killed	--mapq pair, two certified mates: the capped XQ not written back	(lemmas: all lemma checks passed, seed 1: 4902 check(s) FAILED, seed 2: 4834 check(s) FAILED)
XQ1	OK	killed	--mapq pair: XQ left above the MAPQ the model writes	(lemmas: all lemma checks passed, seed 1: 9935 check(s) FAILED, seed 2: 9870 check(s) FAILED)
XQ2	OK	killed	--mapq cal: XQ left above the MAPQ the table writes	(lemmas: all lemma checks passed, seed 1: 3340 check(s) FAILED, seed 2: 3392 check(s) FAILED)
mutants: 3, unexpected: 0
```

## galaxy: `--t2t` (32 threads, pinned to cores 0–63)

`certa map grch38.s1v3.cidx R1.fq R2.fq --intervals --iv-pair all
--iv-rescue local --mapq pair --witness --t2t hs1.cidx --t2t-chain
hs1ToHg38.over.chain -t 32`, then `certa check`.

A first version of the fix capped XQ inside `pair_model_mapq`, but the
writer passes two certified mates to the model as copies, and it copied
back only MAPQ and the Phred:

```
[check] 400000 of 400000 records checked: accepted 99.4578%
[check]   wrong_xq: 1744
[check]   xs_unproven: 425
```

All 1,744 were XQ above MAPQ: 187 in tier S0, 70 in S1 and 1,487 in PR.
All 425 `xs_unproven` were their PR mates.

With `pair_model_mapq_certified`, which writes the capped XQ back too:

```
map: 7.08 s wall, 119.21 s user, 44381172 kB
[check] 400000 of 400000 records checked: accepted 100.0000%
[check]   wrong_score: 0
[check]   wrong_xl: 0
[check]   xu_unproven: 0
[check]   xh_unproven: 0
[check]   wrong_xq: 0
[check]   xs_unproven: 0
[check]   moved: 0
check: 3.88 s wall, 110.45 s user, 21525908 kB
compared with the first version: records 400000: identical 398256, XQ lowered to MAPQ 1744 (XH dropped as XQ became 0: 107), other differences 0
```
