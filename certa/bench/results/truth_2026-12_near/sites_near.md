| class | CERTA-only before | still there | gone | new | CERTA-only now |
|---|---:|---:|---:|---:|---:|
| lowmap | 55 | 44 | 11 | 3 | 47 |
| segdup | 41 | 41 | 0 | 0 | 41 |
| other | 38 | 31 | 7 | 2 | 33 |
| all | 134 | 116 | 18 | 5 | 121 |

CERTA's false SNV calls against v5.0q only it makes, by region class, from fp_sites.py on hap.py's VCFs of HG002
against minibwa's: before (`S_t2trefit`) 351 false SNV calls against minibwa's 309, of them CERTA-only 55 lowmap,
41 segdup, 38 other; now (`S_t2tnear`) 339, of them 47 lowmap, 41 segdup, 33 other. The "before" list is
results/truth_2026-12_fp_reads/sites.tsv, made again here with the same md5 (`c24b3ae9…`).
