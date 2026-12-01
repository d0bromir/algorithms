#!/usr/bin/env bash
# Genome truth for tests/smn_eval.py where the published tables have none (the GIAB exomes of the workflow's kit):
# SMNCopyNumberCaller (Illumina, Apache-2.0; the caller of the published 1000 Genomes calls) on each sample's
# 30x genome, read remotely over its SMN and normalisation regions (data/SMN_region_38.bed, +-1 kb).
#
#   smn_genome_truth.sh SMNCC_DIR PYTHON REFERENCE OUTDIR SAMPLE=CRAM_OR_BAM_URL ...
set -euo pipefail
cc=$1 py=$2 ref=$3 out=$4
shift 4
mkdir -p "$out"
awk 'BEGIN{OFS="\t"} {s=$2-1000; if (s<0) s=0; print $1,s,$3+1000}' "$cc/data/SMN_region_38.bed" |
    sort -k1,1V -k2,2n > "$out/regions.bed"
: > "$out/manifest.txt"
for x in "$@"; do
    s=${x%%=*} url=${x#*=}
    if [[ ! -s "$out/$s.bam.bai" ]]; then
        # BAMs named without "chr" are renamed to the chr names of SMN_region_38.bed
        head=$(samtools view -H -T "$ref" "$url")
        if [[ "$head" == *"SN:chr5"* ]]; then
            samtools view -b -M -L "$out/regions.bed" -T "$ref" -o "$out/$s.bam" "$url"
        else
            sed 's/^chr//' "$out/regions.bed" > "$out/regions.nochr.bed"
            samtools view -h -M -L "$out/regions.nochr.bed" "$url" |
                sed -E 's/^(@SQ\tSN:)([0-9XYM]+)\t/\1chr\2\t/; /^@/!s/^([^\t]+\t[0-9]+\t)([0-9XYM]+)\t/\1chr\2\t/;
                        /^@/!s/^(([^\t]+\t){6})([0-9XYM]+)\t/\1chr\3\t/' |
                samtools view -b -o "$out/$s.bam"
        fi
        samtools index "$out/$s.bam"
    fi
    realpath "$out/$s.bam" >> "$out/manifest.txt"
done
"$py" "$cc/smn_caller.py" --manifest "$out/manifest.txt" --genome 38 --prefix smn_genome --outDir "$out" --threads 4
cut -f1-4 "$out/smn_genome.tsv"
