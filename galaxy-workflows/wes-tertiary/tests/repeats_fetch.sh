#!/usr/bin/env bash
# Data for tests/repeats_eval.py: for each person of the 1000 Genomes panel (tests/haplogroup_panel_1kg.tsv: sample,
# population, -, -, exome CRAM URL), the reads of ExpansionHunter's 31 repeat loci (+-1.5 kb, LOCI_BED) from the
# GRCh38 exome CRAM and from the 30x genome CRAM (NYGC, GENOME_INDEX), fetched remotely through the CRAM index
# (--region-file; -L would read the whole file). REFERENCE is GRCh38_full_analysis_set_plus_decoy_hla.fa.
#
#   repeats_fetch.sh PANEL LOCI_BED GENOME_INDEX REFERENCE OUTDIR [JOBS]
set -uo pipefail
panel=$1 bed=$2 index=$3 ref=$4 out=$5 jobs=${6:-8}
mkdir -p "$out"
one() {
    s=$1 exurl=$2
    wurl=$(awk -F'\t' -v s="$s" '$10 == s {print $1}' "$index" | head -1 | sed 's#^ftp://#https://#')
    for kind in ex wgs; do
        url=$([ $kind = ex ] && echo "$exurl" || echo "$wurl")
        f="$out/$s.$kind.bam"
        [ -n "$url" ] && [ ! -s "$f.bai" ] || continue
        for try in 1 2 3; do
            samtools view -b -T "$ref" --region-file "$bed" -o "$f" "$url" 2> "$f.err" && samtools index "$f" && break
            sleep $((try * 5))
        done
        [ -s "$f.bai" ] && rm -f "$f.err" || echo "$s $kind failed" >&2
    done
}
export -f one
export out ref index bed
cut -f1,5 "$panel" | xargs -P "$jobs" -L 1 bash -c 'one "$0" "$1"'
ls "$out"/*.bai | wc -l
