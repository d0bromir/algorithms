#!/usr/bin/env bash
# Exome data for tests/cyp2d6_eval.py: for each sample of the panel (sample, population, Cyrius genotype, -, exome
# CRAM URL), the reads of chr22:40.6-43.6 Mb (CYP2D6, CYP2D7 and the control exons of wes_cyp2d6) from the 1000
# Genomes GRCh38 exome CRAM, fetched remotely as BAM. REFERENCE is GRCh38_full_analysis_set_plus_decoy_hla.fa (the
# CRAMs' reference). Failed downloads (network errors) are retried three times; samples without an exome are listed.
#
#   cyp2d6_fetch.sh PANEL REFERENCE OUTDIR [JOBS]
set -uo pipefail
panel=$1 ref=$2 out=$3 jobs=${4:-16}
mkdir -p "$out"
one() {
    s=$1 url=$2
    [ -s "$out/$s.bam.bai" ] && return
    for try in 1 2 3; do
        if samtools view -b -T "$ref" -o "$out/$s.bam" "$url" chr22:40600000-43600000 2> "$out/$s.err" \
                && samtools index "$out/$s.bam"; then
            rm -f "$out/$s.err"
            return
        fi
        grep -q "404\|No such file" "$out/$s.err" && break
        sleep $((try * 5))
    done
    rm -f "$out/$s.bam"
    echo "$s failed" >&2
}
export -f one
export out ref
cut -f1,5 "$panel" | xargs -P "$jobs" -L 1 bash -c 'one "$0" "$1"'
ls "$out"/*.bam.bai 2>/dev/null | wc -l
