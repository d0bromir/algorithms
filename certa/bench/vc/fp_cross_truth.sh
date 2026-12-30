#!/bin/bash
# a2: fp_cross_truth.sh GENOME EVAL_A EVAL_B NAME...: each run's false SNV calls
# (hap.py BD=FP, PASS) against one truth, looked up in its hap.py output against
# the other truth: TP there, FP there too, or UNK (outside that truth's regions).
# Whole targets and segmental duplications (the GIAB stratification), each way.
# HG001: fp_cross_truth.sh HG001 v421 pp S_t2trefit S_t2tpre S_refit S_main minibwa bwa-mem2
set -euo pipefail
G=$1 A0=$2 B0=$3; shift 3
O=~/vc/$G; E=~/vc/mamba/envs/happy/bin
t=$(mktemp -d); trap 'rm -rf $t' EXIT
q() { $E/bcftools query -f '%CHROM\t%POS\t%INFO/Regions[\t%BD\t%BVT]\n' $1; }
echo "| run | false SNV calls against | region | calls | TP against the other | FP against it too | outside its regions |"
echo "|---|---|---|---:|---:|---:|---:|"
for n in "$@"; do
  for A in $A0 $B0; do
    B=$([ $A = $A0 ] && echo $B0 || echo $A0)
    q $O/$n.$B.vcf.gz | awk -F'\t' '$6 != "" {print $1":"$2"\t"$6}' | sort -u -k1,1 > $t/b
    for reg in '*' segdups; do
      q $O/$n.$A.vcf.gz | awk -F'\t' -v reg="$reg" '{
          k = split($3, a, ","); s = (reg == "*")
          for (i = 1; i <= k; i++) if (a[i] == reg) s = 1
          if (s && $6 == "FP" && $7 == "SNP") print $1":"$2 }' | sort -u > $t/a
      join -t $'\t' -a 1 -e none -o 0,2.2 $t/a $t/b | awk -F'\t' -v n=$n -v a=$A -v reg="$reg" '
          {c[$2]++; m++}
          END {o = m - c["TP"] - c["FP"] - c["UNK"]; if (o) { print "unmatched: " o > "/dev/stderr"; exit 1 }
               printf "| %s | %s | %s | %d | %d | %d | %d |\n", n, a, (reg == "*" ? "all" : reg), m, c["TP"], c["FP"], c["UNK"]}'
    done
  done
done
