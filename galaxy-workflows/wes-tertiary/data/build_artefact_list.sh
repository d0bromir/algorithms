#!/usr/bin/env bash
# Build the recurrent-artefact list of the clinical report from the laboratory's own exome calls.
#
#   build_artefact_list.sh reference.fa gnomad.bcf out.vcf.gz calls1.vcf.gz [calls2.vcf.gz ...]
#
# calls*.vcf.gz  germline calls of earlier samples from the same capture kit, sequencer and pipeline (the "Raw variant
#                calls" of the FASTQ workflow, or the caller's VCF given to the VCF workflow); single- or multi-sample.
# gnomad.bcf     the population-frequency extract of the workflows (data/build_gnomad_extract.sh).
#
# An allele is listed when it is called in at least MIN_SAMPLES samples (default 2) and in at least MIN_FRACTION of
# them (default 0.1), while its gnomAD v4.1 frequency (overall AF and grpmax FAF95) is below MAX_GNOMAD (default
# 0.001) or absent. A real allele carried by 10 % of unrelated people cannot be that rare in gnomAD, so such alleles
# are systematic errors of the assay (GC-rich or repetitive targets, alignment or reference problems). The report
# marks matching findings low confidence; it does not remove them. Use samples of unrelated individuals only:
# families and a cohort from one founder population share real rare alleles. Needs bcftools >= 1.17.
#
# Calls are normalised as in the workflows (split, atomised, left-aligned; the '*' alleles atomising leaves are
# dropped, as the report drops them) and must pass the same quality filter
# (QUALITY, a bcftools expression), so the list holds the alleles the report can see.
#
# Output INFO: ARTEFACT_N (samples with the allele), ARTEFACT_HOM (of them homozygous), ARTEFACT_TOTAL (samples
# examined), gnomAD_AF/gnomAD_FAF95 (when gnomAD has the allele).
#
# Noisy sites (ALT <NOISY>, INFO END, NOISY_N, NOISY_ALLELES): in unstable homopolymers every sample carries a
# different length, so no single allele recurs, but the site does. Calls of all qualities whose positions lie within
# NOISY_GAP bp (default 5) of each other form a site (at most NOISY_SPAN bp, default 50); it is listed when at least
# NOISY_FRACTION (default 0.3) of the samples, and MIN_SAMPLES, have a call there, the calls are NOISY_ALLELES or more
# different alleles (default 3), and their median QUAL is below NOISY_QUAL (default 30). The report marks rare calls
# inside such a site low confidence (an MSH2 splice-donor poly(A) run gave 12 of 12 exomes 9 alleles, QUAL 3-30).
# NOISY_RULE chooses the quality condition (ROADMAP item 34): "qual" (median QUAL < NOISY_QUAL; DRAGEN's scale),
# "repeat" (no QUAL condition; the site overlaps a reference homopolymer of >= NOISY_HOMOPOLYMER bp, default 8, or a
# tandem repeat of period 2-6 spanning >= NOISY_TANDEM bp, default 12) or "percentile" (median QUAL below the
# NOISY_PERCENTILE-th percentile, default 10, of the QUAL of all calls in the input VCFs).
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
REF=$1 GNOMAD=$2 OUT=$3; shift 3
MIN_SAMPLES=${MIN_SAMPLES:-2} MIN_FRACTION=${MIN_FRACTION:-0.1} MAX_GNOMAD=${MAX_GNOMAD:-0.001}
NOISY_GAP=${NOISY_GAP:-5} NOISY_SPAN=${NOISY_SPAN:-50} NOISY_FRACTION=${NOISY_FRACTION:-0.3}
NOISY_ALLELES=${NOISY_ALLELES:-3} NOISY_QUAL=${NOISY_QUAL:-30} NOISY_RULE=${NOISY_RULE:-qual}
NOISY_HOMOPOLYMER=${NOISY_HOMOPOLYMER:-8} NOISY_TANDEM=${NOISY_TANDEM:-12} NOISY_PERCENTILE=${NOISY_PERCENTILE:-10}
case "$NOISY_RULE" in qual|repeat|percentile) ;; *) echo "NOISY_RULE must be qual, repeat or percentile" >&2; exit 1;; esac
QUALITY=${QUALITY:-'(FILTER="PASS" || FILTER=".") && QUAL>=20 && FMT/DP>=10'}  # the workflows' default quality filter
TMP=$(mktemp -d)
trap 'rm -rf "$TMP"' EXIT

# one line per (allele, sample) with a non-reference genotype: CHROM POS REF ALT sample hom
total=0
for vcf in "$@"; do total=$((total + $(bcftools query -l "$vcf" 2> /dev/null | wc -l))); done
[ "$total" -gt 0 ] || { echo "no samples in the input VCFs" >&2; exit 1; }
f=0
for vcf in "$@"; do
    f=$((f + 1))
    bcftools norm --no-version -m -any --atomize -c x -f "$REF" -Ou "$vcf" 2>> "$TMP/norm.log" \
      | bcftools norm --no-version -m -any -Ou 2>> "$TMP/norm.log" | bcftools view -e 'ALT="*"' -Ou \
      | bcftools view -i "$QUALITY" -Ou \
      | bcftools query -f '%CHROM\t%POS\t%REF\t%ALT[\t%GT]\n' \
      | awk -v f="$f" 'BEGIN {OFS="\t"} {for (i = 5; i <= NF; i++) if ($i ~ /[1-9]/)
            print $1, $2, $3, $4, f ":" i, ($i ~ /^[1-9][\/|][1-9]$/ && substr($i, 1, 1) == substr($i, 3, 1))}'
done | sort -u -k1,1 -k2,2n -k3,3 -k4,4 -k5,5 > "$TMP/carriers.tsv"

# every call, of any quality: CHROM POS REF ALT sample QUAL (for the noisy sites)
f=0
for vcf in "$@"; do
    f=$((f + 1))
    bcftools norm --no-version -m -any --atomize -c x -f "$REF" -Ou "$vcf" 2>> "$TMP/norm.log" \
      | bcftools norm --no-version -m -any -Ou 2>> "$TMP/norm.log" | bcftools view -e 'ALT="*"' -Ou \
      | bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t%QUAL[\t%GT]\n' \
      | awk -v f="$f" 'BEGIN {OFS="\t"} {for (i = 6; i <= NF; i++) if ($i ~ /[1-9]/)
            print $1, $2, $3, $4, f ":" i, ($5 == "." ? 0 : $5)}'
done | sort -k1,1 -k2,2n > "$TMP/all_calls.tsv"

# the QUAL bound of a noisy site
case "$NOISY_RULE" in
    qual) MAXQ=$NOISY_QUAL ;;
    repeat) MAXQ=1e300 ;;
    percentile) MAXQ=$(cut -f6 "$TMP/all_calls.tsv" | sort -g \
        | awk -v p="$NOISY_PERCENTILE" '{q[NR] = $1} END {i = int(NR * p / 100); print NR ? q[i < 1 ? 1 : i] : 0}') ;;
esac
awk -v N="$total" -v m="$MIN_SAMPLES" -v fr="$NOISY_FRACTION" -v na="$NOISY_ALLELES" -v mq="$MAXQ" \
    -v gap="$NOISY_GAP" -v span="$NOISY_SPAN" 'BEGIN {OFS="\t"}
    function flush(   k, n, a, q, i, j, t, med) {
        if (!c) return
        n = 0; for (k in smp) n++
        a = 0; for (k in all) a++
        for (i = 2; i <= nq; i++) {t = qs[i]; for (j = i - 1; j >= 1 && qs[j] > t; j--) qs[j + 1] = qs[j]; qs[j + 1] = t}
        med = nq % 2 ? qs[(nq + 1) / 2] : (qs[nq / 2] + qs[nq / 2 + 1]) / 2
        if (n >= m && n >= fr * N && a >= na && med < mq + 0)
            print c, s, ".", b, "<NOISY>", ".", ".", "END=" e ";NOISY_N=" n ";NOISY_ALLELES=" a ";ARTEFACT_TOTAL=" N
        delete smp; delete all; nq = 0; c = ""}
    {end_ = $2 + length($3) - 1
     if ($1 != c || $2 > e + gap || end_ > s + span) {flush(); c = $1; s = $2; e = end_; b = substr($3, 1, 1)}
     if (end_ > e) e = end_
     smp[$5] = 1; all[$2 SUBSEP $3 SUBSEP $4] = 1; qs[++nq] = $6 + 0}
    END {flush()}' "$TMP/all_calls.tsv" > "$TMP/noisy.tsv"
if [ "$NOISY_RULE" = repeat ]; then
    python3 "$(dirname "$0")/noisy_repeat_filter.py" "$REF" "$NOISY_HOMOPOLYMER" "$NOISY_TANDEM" \
        < "$TMP/noisy.tsv" > "$TMP/noisy.kept" && mv "$TMP/noisy.kept" "$TMP/noisy.tsv"
fi

{
    echo "##fileformat=VCFv4.2"
    awk '{print "##contig=<ID=" $1 ",length=" $2 ">"}' "$REF.fai"
    echo '##INFO=<ID=ARTEFACT_N,Number=1,Type=Integer,Description="Samples of the laboratory set with the allele">'
    echo '##INFO=<ID=ARTEFACT_HOM,Number=1,Type=Integer,Description="Of them, homozygous">'
    echo '##INFO=<ID=ARTEFACT_TOTAL,Number=1,Type=Integer,Description="Samples in the laboratory set">'
    echo '##INFO=<ID=END,Number=1,Type=Integer,Description="Last position of a noisy site">'
    echo '##INFO=<ID=NOISY_N,Number=1,Type=Integer,Description="Samples with a call at the noisy site">'
    echo '##INFO=<ID=NOISY_ALLELES,Number=1,Type=Integer,Description="Distinct alleles called at the noisy site">'
    echo '##ALT=<ID=NOISY,Description="Site where many samples carry different low-quality calls">'
    echo "##artefact_list=recurrent in >= $MIN_SAMPLES and >= $MIN_FRACTION of $total samples, gnomAD AF and FAF95 < $MAX_GNOMAD or absent; $(date +%F)"
    printf '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n'
    awk -v N="$total" -v m="$MIN_SAMPLES" -v fr="$MIN_FRACTION" 'BEGIN {OFS="\t"}
        function out() {if (n >= m && n >= fr * N) print c, p, ".", r, a, ".", ".", "ARTEFACT_N=" n ";ARTEFACT_HOM=" h ";ARTEFACT_TOTAL=" N}
        {k = $1 SUBSEP $2 SUBSEP $3 SUBSEP $4
         if (k != prev) {if (NR > 1) out(); prev = k; c = $1; p = $2; r = $3; a = $4; n = 0; h = 0}
         n++; h += $6}
        END {if (NR) out()}' "$TMP/carriers.tsv"
    cat "$TMP/noisy.tsv"
} | bcftools sort -Ob -T "$TMP" -o "$TMP/recurrent.bcf" 2> /dev/null
bcftools index "$TMP/recurrent.bcf"
bcftools annotate --no-version -a "$GNOMAD" -c INFO/gnomAD_AF,INFO/gnomAD_FAF95 -Ou "$TMP/recurrent.bcf" \
  | bcftools view --no-version -e "INFO/gnomAD_AF>=$MAX_GNOMAD || INFO/gnomAD_FAF95>=$MAX_GNOMAD" -Oz -o "$OUT"
bcftools index -t -f "$OUT"
echo "$OUT: $(bcftools index -n "$OUT") recurrent alleles from $total samples in $# files"
