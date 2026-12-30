#!/bin/bash
# a2 (x86-64): tools and truth for the variant-calling test of CERTA's MAPQ
# options. DeepVariant 1.10.0 and hap.py 0.3.15 from bioconda via micromamba
# (no containers on a2); GIAB truth sets and stratifications. Downloads go to
# their own directories under ~/vc/dl, scripts live in ~/vc/scripts.
set -euo pipefail
V=~/vc
mkdir -p $V/bin $V/dl/truth $V/dl/strat
if [ ! -x $V/bin/micromamba ]; then
  curl -fsSL -o $V/bin/micromamba https://github.com/mamba-org/micromamba-releases/releases/latest/download/micromamba-linux-64
  chmod +x $V/bin/micromamba
fi
$V/bin/micromamba --version
export MAMBA_ROOT_PREFIX=$V/mamba
G=https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release
cd $V/dl/truth
for f in AshkenazimTrio/HG002_NA24385_son/v5.0q/HG002_GRCh38_v5.0q_smvar.vcf.gz \
         AshkenazimTrio/HG002_NA24385_son/v5.0q/HG002_GRCh38_v5.0q_smvar.vcf.gz.tbi \
         AshkenazimTrio/HG002_NA24385_son/v5.0q/HG002_GRCh38_v5.0q_smvar.benchmark.bed \
         AshkenazimTrio/HG002_NA24385_son/v5.0q/NIST_HG002_v5.0q_variant-benchmarksets_README.md \
         AshkenazimTrio/HG002_NA24385_son/v5.0q/checksum.md5 \
         AshkenazimTrio/HG002_NA24385_son/CMRG_v1.00/GRCh38/SmallVariant/HG002_GRCh38_CMRG_smallvar_v1.00.vcf.gz \
         AshkenazimTrio/HG002_NA24385_son/CMRG_v1.00/GRCh38/SmallVariant/HG002_GRCh38_CMRG_smallvar_v1.00.vcf.gz.tbi \
         AshkenazimTrio/HG002_NA24385_son/CMRG_v1.00/GRCh38/SmallVariant/HG002_GRCh38_CMRG_smallvar_v1.00.bed \
         AshkenazimTrio/HG002_NA24385_son/NISTv4.2.1/GRCh38/HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz \
         AshkenazimTrio/HG002_NA24385_son/NISTv4.2.1/GRCh38/HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz.tbi \
         AshkenazimTrio/HG002_NA24385_son/NISTv4.2.1/GRCh38/HG002_GRCh38_1_22_v4.2.1_benchmark_noinconsistent.bed \
         ChineseTrio/HG005_NA24631_son/NISTv4.2.1/GRCh38/HG005_GRCh38_1_22_v4.2.1_benchmark.vcf.gz \
         ChineseTrio/HG005_NA24631_son/NISTv4.2.1/GRCh38/HG005_GRCh38_1_22_v4.2.1_benchmark.vcf.gz.tbi \
         ChineseTrio/HG005_NA24631_son/NISTv4.2.1/GRCh38/HG005_GRCh38_1_22_v4.2.1_benchmark.bed \
         NA12878_HG001/NISTv4.2.1/GRCh38/HG001_GRCh38_1_22_v4.2.1_benchmark.vcf.gz \
         NA12878_HG001/NISTv4.2.1/GRCh38/HG001_GRCh38_1_22_v4.2.1_benchmark.vcf.gz.tbi \
         NA12878_HG001/NISTv4.2.1/GRCh38/HG001_GRCh38_1_22_v4.2.1_benchmark.bed; do
  [ -s $(basename $f) ] || curl -fsS -O $G/$f
done
grep smvar checksum.md5 | grep GRCh38 | md5sum -c - || true
# HG002's v4.2.1 (2026-12-30): the older truth on the calibration genome, to compare
# with HG001's and HG005's; its folder has only the bed without the trio's
# inconsistent sites, and no md5s (sizes 156252944, 1657747, 11494021 bytes).
# HG001's second truth (2026-12-29): Platinum Pedigree's NA12878 small variants v1.2.1
# (GRCh38, Kronenberg et al., Nature Methods 2025), from the consortium's Amazon Open
# Data bucket; the md5s are those of its README.
P=https://platinum-pedigree-data.s3.amazonaws.com/truthset_v1.2
mkdir -p $V/dl/pp_v1.2.1 && cd $V/dl/pp_v1.2.1
for f in NA12878_hq_v1.2.1.latest-smallvar.vcf.gz NA12878_hq_v1.2.1.latest-smallvar.vcf.gz.tbi \
         NA12878_hq_v1.2.smallvar.bed.gz; do
  [ -s $f ] || curl -fsS -O $P/$f
done
printf '%s  %s\n' 808c2df3293749b355f6aa9d558d5ca1 NA12878_hq_v1.2.1.latest-smallvar.vcf.gz \
  4b5b327afd25902f8350891143f4c175 NA12878_hq_v1.2.smallvar.bed.gz | md5sum -c -
S=$G/genome-stratifications/v3.6/GRCh38@all
cd $V/dl/strat
for f in SegmentalDuplications/GRCh38_segdups.bed.gz SegmentalDuplications/GRCh38_notinsegdups.bed.gz \
         Union/GRCh38_alllowmapandsegdupregions.bed.gz Union/GRCh38_notinalllowmapandsegdupregions.bed.gz \
         Union/GRCh38_alldifficultregions.bed.gz Union/GRCh38_notinalldifficultregions.bed.gz \
         GRCh38-genome-stratifications-md5s.txt; do
  [ -s $(basename $f) ] || curl -fsS -O $S/$f
done
echo "== $(date +%T) envs"
[ -d $MAMBA_ROOT_PREFIX/envs/dv ] || $V/bin/micromamba create -y -n dv -c conda-forge -c bioconda \
  deepvariant=1.10.0 samtools bcftools htslib > $V/dv_env.log 2>&1
[ -d $MAMBA_ROOT_PREFIX/envs/happy ] || $V/bin/micromamba create -y -n happy -c conda-forge -c bioconda \
  hap.py=0.3.15 rtg-tools > $V/happy_env.log 2>&1
$V/bin/micromamba list -n dv | grep -E "deepvariant|tensorflow|samtools" || true
$V/bin/micromamba list -n happy | grep -E "hap.py|rtg" || true
du -sh $V/mamba $V/dl
echo "== $(date +%T) setup finished"
