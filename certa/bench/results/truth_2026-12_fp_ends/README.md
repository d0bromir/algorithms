# HG002's extra false SNV calls in hard-to-map sequence: where the false allele lies in the reads (2026-12-30)

*[PLAN.txt](PLAN.txt) was committed at 16:47:02 UTC (b4ad17f; md5 b952e6aafc7d), before any read's CIGAR was
compared with another aligner's.*

## Question

On HG002, CERTA's `--t2t` refit (`S_t2trefit`) makes 55 false SNV calls in hard-to-map sequence outside the
segmental duplications that minibwa does not make. At those sites it counts 156 false-allele reads that
minibwa does not count ([the reads behind them](../truth_2026-12_fp_reads/README.md)). The MAPQ the models give
such reads over all of test B is not the cause ([test B's left-out reads](../truth_2026-12_left_out/README.md)).
Does CERTA align a read end that minibwa soft-clips, so that the false allele enters the pileup from a clipped
end?

**No, by the plan's rule: minibwa clips that read base in 1 of the 156 reads,** and the rule asked for 52. The
false allele lies no nearer the read ends than in the reads both aligners count. minibwa puts most of these
reads at another copy nearby, or leaves them at the site below MAPQ 5.

## What was compared

- *Reads:* those DeepVariant counts, with MAPQ >= 5 and base quality >= 10 at the site. The false allele is the
  called alt base, or the ref base where the truth is homalt.
- *Data:* the records of [truth_2026-12_fp_reads](../truth_2026-12_fp_reads/README.md) (a2's
  `~/vc/diag/fpreads`). They hold every primary record over each site, and every target record of the site
  reads, with one primary record per mate. No new mapping: [`vc/fp_ends.py`](../../vc/fp_ends.py) ran on the
  PC in under a second.
- *Measures:* from CERTA's record, the site's read base, by its index in the read as sequenced. Then what
  minibwa's record of the same mate does with that read base (and BWA-MEM2's, reported):
  - *not in the targets or unmapped:* no record in the variant-calling targets;
  - *another locus:* another contig, or its start before clipping more than 150 bp from CERTA's;
  - *clipped:* at the locus, the base soft-clipped;
  - *shifted:* at the locus, the base in an insertion or aligned to another position;
  - *below the floor:* aligned at the site, with MAPQ below 5.

## The reading

The low-map sites, by [ends.md](ends.md):

| aligner | false-allele reads only CERTA counts | not in the targets or unmapped | another locus | clipped | shifted | below the floor | at the site, MAPQ >= 5 | CPU | memory |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `S_t2trefit` | 156 | 0 | 0 | 0 | 0 | 0 | 156 | 6,461 s | 42.8 GiB |
| minibwa | 156 | 33 | 36 | **1** | 35 | 51 | 0 | 75,512 s | 9.5 GiB |
| BWA-MEM2 | 156 | 36 | 14 | 1 | 17 | 48 | 40 | 333,333 s | 34.6 GiB |

CPU (user + system) and memory are as in [truth_2026-12_fp_reads](../truth_2026-12_fp_reads/README.md): CERTA's
for mapping the HG002 subset, minibwa's and BWA-MEM2's for the 30x pass.

- **The rule: no clipping rule follows.** minibwa clips the false-allele base in 1 read (0.6 %), where the
  threshold was 1/3 (52 reads). No site has more than half of its extra false-allele reads clipped, and only one
  has any.
- **The false allele lies where it lies in the other reads.** Its distance to the nearer end of CERTA's aligned
  part:

| reads at the low-map sites | reads | median distance (bases) | within 10 bases | CERTA's record soft-clipped | run | CPU | memory |
|---|---:|---:|---:|---:|---|---:|---:|
| false allele, only CERTA counts it | 156 | 33 | 20 (12.8 %) | 36 (23 %) | `S_t2trefit` | 6,461 s | 42.8 GiB |
| false allele, both count it | 174 | 35 | 24 (13.8 %) | 26 (15 %) | `S_t2trefit` | 6,461 s | 42.8 GiB |
| CERTA's other counted reads | 602 | 32 | 106 (17.6 %) | 81 (13 %) | `S_t2trefit` | 6,461 s | 42.8 GiB |

  If the site were placed uniformly in a 151-base read, about 13 % of reads would have it within 10 bases of
  an end. Of the extra reads whose false allele lies within 20 bases of an end, 20 of 39 have it nearer the 3'
  end.

## What minibwa does instead

These were looked at after the reading ([ends.md](ends.md), sections 3-5).
- **A nearby copy, for 69 reads.**
  - *Another locus (36):* all on the same contig, 25 of them within 1 kb and 11 within 1 Mb. minibwa's MAPQ is
    below 5 for 21. CERTA's tiers: IV 21, MR 6, R 6, PR 3. Its alignment has 7 edits or more for 13.
  - *Shifted (35):* 33 are aligned 21 bp or more from the site, 14 of them more than 100 bp. That is the same
    stretch at another copy, not another placement of an indel. minibwa's MAPQ is below 5 for 18.
- **Below the floor (51):** at the site, with MAPQ below 5. CERTA's alignment there has 0-2 edits for 36; its
  tiers are MR 20, IV 13, PR 10.
- **Not in the targets (33):** these records do not show where minibwa puts them. CERTA's alignment has 0-2
  edits for 31, and its tier is MR for 22.
- **BWA-MEM2 counts 40 of the 156 at the site**, as CERTA does: 13 of minibwa's other-locus reads, 12 of the
  shifted ones, 12 of those below the floor and 3 of those outside its targets.
- **Segmental duplications and the other sites** (reported): minibwa clips none of the 246 and 50 extra reads
  there. In segdups it leaves 117 below the floor and 107 outside its targets. At the other sites it shifts 31
  of the 50.
- **CERTA's records leave open whether it saw the other copy.** Most of them carry no XS. The feature-tag
  extract (`feat.tsv`) did not keep XO, the best other candidate's distance; galaxy's `feat.bam` has it. XQ, the
  certified MAPQ bound, is 0 for all 36 other-locus reads, against 118 of the 174 reads both aligners count.

## What it says

- **No clipping rule.** CERTA does not align read ends that minibwa clips, and the false allele sits at ordinary
  positions in the reads.
- **The extra evidence comes from reads that fit more than one place nearby.** minibwa puts 69 of the 156 at
  another copy within 1 Mb, 58 of them within 1 kb, and leaves 51 more at the site below MAPQ 5. Which copy is
  right is not known. Most of these reads are repeats in HG002's own genome too, so they have no truth label.
- **Next, by the rule:** which locus is better, by one scoring of both. Each of these reads is to be aligned at
  CERTA's, minibwa's and BWA-MEM2's loci with BWA-MEM's scoring, from its sequence and GRCh38.
  - If the copies score the same, CERTA's MAPQ >= 5 is too high for a read with an equal copy nearby. The fix
    is in how its interval tiers look for a second copy.
  - If minibwa's copy scores better, CERTA's tiers miss the better copy.
  - If CERTA's scores better, minibwa is the one that is off there, and the false calls need another
    explanation, such as a copy GRCh38 lacks.

## Files

- [PLAN.txt](PLAN.txt): the plan and its rule.
- [ends.md](ends.md): `python vc/fp_ends.py DIR`, with DIR the local copy of a2's `~/vc/diag/fpreads`. It holds
  the rule's tables, the distances, the outcomes by tier and by site, and the segdup and other sites.
