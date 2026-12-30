#!/usr/bin/env bash
# Raw calls of an exome against its GIAB truth, inside given regions (ROADMAP item 63).
#   giab_calls_eval.sh CALLS.vcf[.gz] TRUTH.vcf.gz REGIONS.bed REF.fa LABEL      (bcftools in PATH; all in the same chromosome names)
# Allele-exact after normalisation (split, left-aligned): stricter than haplotype matching for complex indels.
set -euo pipefail
calls=$1; truth=$2; bed=$3; ref=$4; label=$5
T=$(mktemp -d); trap 'rm -rf "$T"' EXIT
prep() {  # in out [filter]
  local in=$1 out=$2; shift 2
  bcftools view --no-version "$in" -Oz -o "$out.in.gz"; bcftools index -t "$out.in.gz"
  bcftools view --no-version -R "$bed" "$@" -Ou "$out.in.gz" | bcftools norm --no-version -m -any -f "$ref" -Ou 2>/dev/null \
    | bcftools view --no-version -e 'ALT="*" || GT="ref" || GT~"\."' -Ou | bcftools sort -Ou 2>/dev/null | bcftools norm --no-version -d exact -Oz -o "$out" 2>/dev/null
  bcftools index -t "$out"
}
prep "$calls" "$T/c.vcf.gz" -f PASS,. & a=$!
prep "$truth" "$T/t.vcf.gz" & b=$!
wait $a; wait $b
for type in snp indel; do
  bcftools isec --no-version -c none -p "$T/$type" -i "TYPE=\"$type\"" -i "TYPE=\"$type\"" "$T/c.vcf.gz" "$T/t.vcf.gz"
  n() { grep -vc '^#' "$T/$type/$1" || true; }
  awk -v l="$label" -v t=$type -v fp="$(n 0000.vcf)" -v fn="$(n 0001.vcf)" -v tp="$(n 0003.vcf)" 'BEGIN {
    printf "%-14s %-5s TP %6d FP %5d FN %5d  recall %.4f  precision %.4f\n", l, t, tp, fp, fn, tp/(tp+fn), tp/(tp+fp) }'
done
