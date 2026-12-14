#!/usr/bin/env bash
# Allele counts per genetic ancestry group (gnomAD v4.1 joint) at chosen sites, for the carrier frequencies per group
# (data/build_carrier_genes.py --groups) and the own-group frequency rules.
#
#   build_group_freq.sh sites.bed out.tsv.gz [parallel_jobs]
#
# sites.bed  0-based positions, Ensembl names (1..22, X). gnomAD is read remotely (only the blocks at the sites), once, when
# the reference data are built; nothing is read at run time. CC0 data. Needs bcftools >= 1.17, bedtools, awk.
# Columns: chrom pos ref alt filter, then for each of afr amr asj eas fin mid nfe sas: AC AN nhomalt. One allele per row.
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
SITES=$1 OUT=$2 JOBS=${3:-96}
URL=${GNOMAD_URL:-http://storage.googleapis.com/gcp-public-data--gnomad/release/4.1/vcf/joint/gnomad.joint.v4.1.sites.chr%s.vcf.bgz}
# The work folder is named after the sites, and kept when a piece fails: the same command then reads only what is missing.
TMP="${OUT%.tsv.gz}.tmp.$(cat "$SITES" | sha256sum | cut -c1-12)"; mkdir -p "$TMP"; rm -f "$TMP"/*.bed
awk '{print "chr"$1"\t"$2"\t"$3}' "$SITES" | sort -k1,1 -k2,2n | bedtools merge -i - > "$TMP/sites.bed"
bedtools merge -d "${GAP:-200}" -i "$TMP/sites.bed" | awk -v n="${CHUNK:-40}" -v d="$TMP" '{if ($1 != c || k == n) {i++; k = 0; c = $1}
    k++; f = sprintf("%s/part%05d.%s.bed", d, i, substr($1, 4)); print >> f; close(f)}'
FMT='%CHROM\t%POS\t%REF\t%ALT\t%FILTER'
for g in afr amr asj eas fin mid nfe sas; do FMT="$FMT\t%INFO/AC_joint_$g\t%INFO/AN_joint_$g\t%INFO/nhomalt_joint_$g"; done
one() {
    local b=$1 c n t; set -o pipefail; t=${b%.bed}.tsv; c=${b%.bed}; c=${c##*.}
    [[ -e $t ]] && return 0
    for n in 1 2 3 4 5 6 7 8; do
        if bcftools view --no-version -R "$b" --regions-overlap pos -T "$TMP/sites.bed" -i 'AC_joint>0' -Ou "$(printf "$URL" "$c")" 2> "$b.log" \
            | bcftools query -f "$FMT\n" | sed 's/^chr//' > "$t.part"; then mv "$t.part" "$t"; echo "$(basename "$b") $(wc -l < "$t")"; return 0; fi
        sleep $((10 * n))
    done
    echo "$(basename "$b"): failed" >&2; return 1
}
export -f one; export TMP URL FMT
ls "$TMP"/part*.bed | xargs -P "$JOBS" -I{} bash -c 'one {}' ||
    { echo "some pieces could not be read; run the same command again to read only those" >&2; exit 1; }
{ printf 'chrom\tpos\tref\talt\tfilter'; for g in afr amr asj eas fin mid nfe sas; do printf "\tAC_$g\tAN_$g\thom_$g"; done; echo; cat "$TMP"/part*.tsv; } | gzip -9 > "$OUT.part"
mv "$OUT.part" "$OUT"; rm -rf "$TMP"
echo "$OUT: $(($(zcat "$OUT" | wc -l) - 1)) alleles, $(du -h "$OUT" | cut -f1)"
