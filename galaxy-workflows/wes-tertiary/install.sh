#!/usr/bin/env bash
# Install everything the WES workflows need on a Galaxy server: command-line programs, Tool Shed tools, the local
# tools and their dependencies, the workflows, and the reference and clinical knowledge files.
#
#   ./install.sh [options] STAGE [STAGE ...]
#
# Stages (run in the order given; "all" = system venv tools local-tools workflows data upload):
#   check        report what is installed and what is missing; changes nothing
#   system       command-line programs for the data scripts (bcftools, bedtools, samtools, tabix, minimap2, bwa, curl, gawk,
#                python3-venv) from apt, or into a conda environment with --conda (which adds ExpansionHunter for
#                run_dragen.py's repeat kit references)
#   venv         Python virtual environment with Ephemeris and BioBlend ($VENV)
#   tools        Tool Shed repositories from tools.yml (Ephemeris shed-tools)
#   local-tools  copy tools/* to the local tool directory, check the local tool config and the HTML allowlist
#                (changed only with --configure), then let Galaxy install the tools' Conda dependencies
#   workflows    import the two .ga workflows (with --update: new version of workflows already present)
#   data         download and build the reference and knowledge files into --data-dir, with MANIFEST.tsv
#   upload       upload the --data-dir files into a new Galaxy history and fetch the SnpEff database there
#   bwa-index    BWA indexes of the --data-dir reference FASTA (wes_primers checks primer specificity against it) and
#                of the masked one (run_fastq.py aligns to it), about 1 h and 5.5 GB each, registered in Galaxy's
#                bwa_mem_indexes data table (bwa_mem_index.loc in the tool-data directory); not part of "all"
#
# Options:
#   --galaxy URL            Galaxy server (default http://localhost)
#   --data-dir DIR          reference data directory (default /data/galaxy/wes-ref/release-<YYYY-MM>)
#   --local-tools-dir DIR   tool_path of the local tool config (default /srv/galaxy/local_tools)
#   --galaxy-config DIR     Galaxy config directory (default /etc/galaxy)
#   --galaxy-user USER      Unix user Galaxy runs as (default galaxy)
#   --regions BED           regions for the gnomAD extract (capture kit BEDs, Ensembl names); without it the
#                           gnomAD extract (about 2 h, 1.6 GB) is skipped
#   --jobs N                parallel gnomAD readers (default 32)
#   --ensembl N             Ensembl release of the FASTA, the coding-exon BED and SnpEff (default 115)
#   --history NAME          history name for "upload" (default "WES reference data <data-dir name>")
#   --previous-history NAME "upload": copy the files that did not change from this history (the previous release)
#                           instead of uploading them again (Galaxy shares their storage)
#   --conda                 "system": install the programs with conda/mamba into $PREFIX instead of apt
#   --update                "workflows": update workflows that already exist
#   --configure             "local-tools": write a missing local_tool_conf.xml and add the report tools to the
#                           HTML allowlist; without it the Galaxy configuration is only checked, never changed
#   --dry-run               print the commands that change something instead of running them
#   --tool-data DIR         Galaxy's tool-data directory for "bwa-index" (default: the .loc file that
#                           Galaxy's *tool_data_table_conf.xml name for the BWA tool)
#   --index-dir DIR         where "bwa-index" keeps the FASTA files and their indexes (default: --data-dir)
#   --dragen-reference      "data": also download the hg38 analysis set the DRAGEN BAMs are aligned to (1000 Genomes
#                           GRCh38_full_analysis_set_plus_decoy_hla, 3.3 GB), needed only by Manta on DRAGEN BAMs
#
# The Galaxy admin API key is read from $GALAXY_API_KEY or ~/.galaxy_admin_key, and handed to the Python helper in
# its environment, never on a command line. Every stage can be re-run: what is already in place is left alone.
# Needs bash, sudo (for apt and the Galaxy directories) and an admin account on the Galaxy server.
set -Eeuo pipefail
trap 'echo "install.sh: failed at line $LINENO" >&2' ERR

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
GALAXY_URL="http://localhost"
DATA_DIR="/data/galaxy/wes-ref/release-$(date +%Y-%m)"
LOCAL_TOOLS="/srv/galaxy/local_tools"
GX_CONF="/etc/galaxy"
GX_USER="galaxy"
REGIONS=""
JOBS=32
ENSEMBL=115
HISTORY=""
PREV_HISTORY=""
USE_CONDA=0
UPDATE=0
CONFIGURE=0
DRY=0
DRAGEN_REF=0
TOOL_DATA=""
INDEX_DIR=""
VENV="${VENV:-$HOME/wes-venv}"
PREFIX="${PREFIX:-$HOME/wes-env}"
LOCAL_TOOL_IDS=(wes_clinical_report spliceai_score pharmcat_pgx wes_cnv wes_mito wes_couple wes_hla wes_yhaplo wes_kir wes_mosaic wes_cyp2d6 wes_identity wes_repeats wes_smn wes_hba wes_paralog wes_pms2 wes_strc wes_ncf1 wes_manta wes_sv wes_mei wes_primers wes_bloodgroup wes_ancestry wes_traits)

die() { echo "install.sh: $*" >&2; exit 1; }
say() { printf '\n== %s\n' "$*"; }
run() { if ((DRY)); then printf '[dry-run] %s\n' "$*"; else "$@"; fi; }
have() { command -v "$1" >/dev/null 2>&1; }
read_as_root() { if [[ $EUID -eq 0 ]]; then "$@"; else sudo "$@"; fi; }  # changes nothing: also in a dry run
as_root() { if [[ $EUID -eq 0 ]]; then run "$@"; else run sudo "$@"; fi; }

STAGES=()
while (($#)); do
    case "$1" in
        --galaxy) GALAXY_URL="$2"; shift 2 ;;
        --data-dir) DATA_DIR="$2"; shift 2 ;;
        --local-tools-dir) LOCAL_TOOLS="$2"; shift 2 ;;
        --galaxy-config) GX_CONF="$2"; shift 2 ;;
        --galaxy-user) GX_USER="$2"; shift 2 ;;
        --regions) REGIONS="$(realpath "$2")"; shift 2 ;;
        --jobs) JOBS="$2"; shift 2 ;;
        --ensembl) ENSEMBL="$2"; shift 2 ;;
        --history) HISTORY="$2"; shift 2 ;;
        --previous-history) PREV_HISTORY="$2"; shift 2 ;;
        --conda) USE_CONDA=1; shift ;;
        --update) UPDATE=1; shift ;;
        --configure) CONFIGURE=1; shift ;;
        --dry-run) DRY=1; shift ;;
        --dragen-reference) DRAGEN_REF=1; shift ;;
        --tool-data) TOOL_DATA="$2"; shift 2 ;;
        --index-dir) INDEX_DIR="$2"; shift 2 ;;
        -h|--help) sed -n '2,/^set -euo/p' "$0" | sed '$d; s/^# \{0,1\}//'; exit 0 ;;
        all) STAGES+=(system venv tools local-tools workflows data upload); shift ;;
        check|system|venv|tools|local-tools|workflows|data|upload|bwa-index) STAGES+=("$1"); shift ;;
        *) die "unknown argument '$1' (see --help)" ;;
    esac
done
((${#STAGES[@]})) || die "no stage given (see --help)"
[[ -d "$PREFIX/bin" ]] && export PATH="$PREFIX/bin:$PATH"

api_key() {
    if [[ -n "${GALAXY_API_KEY:-}" ]]; then return; fi
    [[ -r "$HOME/.galaxy_admin_key" ]] || die "no API key: set GALAXY_API_KEY or create ~/.galaxy_admin_key"
    GALAXY_API_KEY="$(tr -d ' \n\r\t' < "$HOME/.galaxy_admin_key")"
    export GALAXY_API_KEY
}
helper() {  # Python helper with the API key in its environment
    [[ -x "$VENV/bin/python" ]] || die "no virtual environment at $VENV: run the 'venv' stage first"
    api_key
    run env GALAXY_URL="$GALAXY_URL" "$VENV/bin/python" "$HERE/install/galaxy_setup.py" "$@"
}

PROGRAMS=(bcftools bedtools samtools tabix bgzip minimap2 bwa curl gawk python3)
stage_check() {
    say "programs"
    local p
    for p in "${PROGRAMS[@]}"; do
        if have "$p"; then printf '  %-9s %s\n' "$p" "$(command -v "$p")"; else printf '  %-9s MISSING\n' "$p"; fi
    done
    if have ExpansionHunter; then printf '  %-9s %s\n' ExpansionHunter "$(command -v ExpansionHunter)"
    else echo "  ExpansionHunter: not on the PATH (run_dragen.py --expansionhunter)"; fi
    if have bcftools; then
        local v; v="$(bcftools --version | head -1 | awk '{print $2}')"
        printf '  bcftools version %s (data scripts need >= 1.17)\n' "$v"
    fi
    say "Python environment $VENV"
    if [[ -x "$VENV/bin/python" ]]; then "$VENV/bin/pip" list 2>/dev/null | grep -iE '^(ephemeris|bioblend) ' | sed 's/^/  /'
    else echo "  missing"; fi
    say "local tools in $LOCAL_TOOLS"
    local t
    for t in "${LOCAL_TOOL_IDS[@]}"; do
        if [[ -f "$LOCAL_TOOLS/$t/$t.xml" ]]; then
            if diff --strip-trailing-cr -rq "$HERE/tools/$t" "$LOCAL_TOOLS/$t" >/dev/null 2>&1; then echo "  $t: installed, same as the repository"
            else echo "  $t: installed, DIFFERS from the repository"; fi
        else echo "  $t: not installed"; fi
    done
    say "data directory $DATA_DIR"
    if [[ -f "$DATA_DIR/MANIFEST.tsv" ]]; then column -t -s $'\t' "$DATA_DIR/MANIFEST.tsv" | sed 's/^/  /'
    else echo "  no MANIFEST.tsv (run the 'data' stage)"; fi
    if [[ -x "$VENV/bin/python" ]] && { [[ -n "${GALAXY_API_KEY:-}" ]] || [[ -r "$HOME/.galaxy_admin_key" ]]; }; then
        say "Galaxy $GALAXY_URL"
        helper check "$HERE/tools.yml" "${LOCAL_TOOL_IDS[@]}"
    fi
}

stage_system() {
    say "command-line programs"
    if ((USE_CONDA)); then
        local c; c="$(command -v micromamba || command -v mamba || command -v conda || true)"
        [[ -n "$c" ]] || die "--conda: no micromamba, mamba or conda on PATH"
        if [[ -d "$PREFIX/conda-meta" ]]; then echo "  $PREFIX exists"
        else run "$c" create -y -p "$PREFIX" -c conda-forge -c bioconda \
                 "bcftools>=1.17" bedtools samtools htslib minimap2 bwa expansionhunter=5.0.0 curl gawk python=3.12; fi
        return
    fi
    have apt-get || die "no apt-get: use --conda, or install ${PROGRAMS[*]} with the system's package manager"
    local missing=() p
    for p in bcftools bedtools samtools tabix minimap2 bwa curl gawk python3-venv ca-certificates; do
        dpkg -s "$p" >/dev/null 2>&1 || missing+=("$p")
    done
    have ExpansionHunter || echo "  ExpansionHunter (run_dragen.py's repeat kit references) has no apt package:" \
        "use --conda, or run_dragen.py --expansionhunter <Galaxy's Conda environment of wes_repeats>/bin/ExpansionHunter"
    if ((${#missing[@]} == 0)); then echo "  all present"; return; fi
    echo "  installing: ${missing[*]}"
    as_root apt-get update -q
    as_root env DEBIAN_FRONTEND=noninteractive apt-get install -y -q "${missing[@]}"
}

stage_venv() {
    say "Python environment $VENV"
    [[ -x "$VENV/bin/python" ]] || run python3 -m venv "$VENV" \
        || die "python3 -m venv failed: install python3-venv (stage 'system')"
    run "$VENV/bin/pip" install -q --upgrade pip
    run "$VENV/bin/pip" install -q "ephemeris>=0.10" "bioblend>=1.2"
}

stage_tools() {
    say "Tool Shed repositories (tools.yml)"
    helper tools "$HERE/tools.yml"
}

stage_local_tools() {
    say "local tools -> $LOCAL_TOOLS"
    local t owner restart=0
    owner="$(stat -c %U "$LOCAL_TOOLS" 2>/dev/null || echo "$GX_USER")"
    [[ -d "$LOCAL_TOOLS" ]] || as_root install -d -o "$GX_USER" -g "$GX_USER" "$LOCAL_TOOLS"
    for t in "${LOCAL_TOOL_IDS[@]}"; do
        if diff --strip-trailing-cr -rq "$HERE/tools/$t" "$LOCAL_TOOLS/$t" >/dev/null 2>&1; then echo "  $t: up to date"; continue; fi
        echo "  $t: copying"
        as_root mkdir -p "$LOCAL_TOOLS/$t"
        as_root cp -r "$HERE/tools/$t/." "$LOCAL_TOOLS/$t/"
        as_root chown -R "$owner:" "$LOCAL_TOOLS/$t"
        restart=1
    done

    say "Galaxy configuration in $GX_CONF"
    local conf="$GX_CONF/local_tool_conf.xml" allow="$GX_CONF/sanitize_allowlist.txt" yml="$GX_CONF/galaxy.yml"
    local todo=0
    if as_root test -f "$conf"; then
        for t in "${LOCAL_TOOL_IDS[@]}"; do
            if as_root grep -q "$t/$t.xml" "$conf"; then echo "  $conf lists $t"
            else echo "  ADD to $conf:  <tool file=\"$t/$t.xml\"/>"; todo=1; fi
        done
    elif ((! CONFIGURE)); then
        echo "  MISSING $conf (re-run with --configure to write it, listing the local tools)"; todo=1
    else
        echo "  writing $conf"
        local tmp; tmp="$(mktemp)"
        {
            echo '<?xml version="1.0"?>'
            echo "<toolbox tool_path=\"$LOCAL_TOOLS\">"
            echo '    <section id="wes_analysis_local" name="WES analysis">'
            for t in "${LOCAL_TOOL_IDS[@]}"; do echo "        <tool file=\"$t/$t.xml\"/>"; done
            echo '    </section>'
            echo '</toolbox>'
        } > "$tmp"
        as_root install -m 0644 "$tmp" "$conf"; rm -f "$tmp"
        todo=1
    fi
    if as_root test -f "$yml"; then
        if as_root grep -q "local_tool_conf.xml" "$yml"; then echo "  galaxy.yml loads local_tool_conf.xml"
        else echo "  ADD $conf to tool_config_file in $yml"; todo=1; fi
        if ! as_root grep -q "sanitize_allowlist_file" "$yml"; then
            echo "  ADD to $yml:  sanitize_allowlist_file: $allow"; todo=1; fi
    fi
    for t in wes_clinical_report pharmcat_pgx; do  # optional: without it the report opens without its styling
        if as_root test -f "$allow" && as_root grep -qx "$t" "$allow"; then echo "  allowlist has $t"
        elif ((CONFIGURE)); then echo "  adding $t to $allow"; as_root sh -c "echo $t >> '$allow'"; restart=1
        else echo "  optional: add the line $t to $allow (or Admin -> Manage Allowlist) for the report's styling"; fi
    done
    if ((todo)); then
        echo "  Galaxy does not load the local tools yet: make the changes above (or re-run with --configure),"
        echo "  restart Galaxy, then re-run 'local-tools'. Galaxy configured by Ansible: put them in its templates."
        return
    fi
    if ((restart)); then echo "  restart Galaxy to load the changes above (copied tools, allowlist)"; fi
    say "dependencies of the local tools (Conda, through Galaxy; SpliceAI's TensorFlow is about 2 GB)"
    helper local-deps "${LOCAL_TOOL_IDS[@]}"
}

stage_workflows() {
    say "workflows"
    local upd=(); ((UPDATE)) && upd=(--update)
    helper workflows "${upd[@]}" "$HERE/wes-tertiary-from-vcf.ga" "$HERE/wes-tertiary-from-fastq.ga"
}

stage_data() {
    say "reference and knowledge files -> $DATA_DIR"
    local p
    for p in bcftools samtools curl gawk python3; do have "$p" || die "$p missing: run the 'system' stage"; done
    ((DRY)) && { echo "[dry-run] would download into $DATA_DIR"; return; }
    mkdir -p "$DATA_DIR"; cd "$DATA_DIR"
    local M=MANIFEST.tsv
    [[ -f $M ]] || printf 'file\tgalaxy_datatype\tsource\tdate\tbytes\tlines\n' > $M
    if ! head -1 $M | grep -q lines; then sed '1s/$/\tlines/' $M > $M.tmp && mv $M.tmp $M; fi  # before 0.72; a new file: $M may be a hard link to an older release's
    manifest() {  # file datatype source; an unchanged file (same size, same source) keeps its row
        local f="$1" bytes d="" n="" old
        bytes="$(stat -c %s "$f")"
        old="$(awk -F'\t' -v f="$f" -v b="$bytes" -v s="$3" '$1 == f && $5 == b && $3 == s {print $4"\t"$6}' $M)"
        IFS=$'\t' read -r d n <<< "$old" || true
        case "$2" in  # lines, unpacked: the report checks that its input is this file (Galaxy unpacks .gz tables)
            tabular|bed|gtf) [[ -n $n ]] || n="$( (if [[ $f == *.gz ]]; then gzip -dc "$f"; else cat "$f"; fi) | awk 'END {print NR}')" ;;
        esac
        awk -F'\t' -v f="$f" '$1 != f' $M > $M.tmp && mv $M.tmp $M
        printf '%s\t%s\t%s\t%s\t%s\t%s\n' "$f" "$2" "$3" "${d:-$(date +%F)}" "$bytes" "$n" >> $M
    }
    source_of() { awk -F'\t' -v f="$1" '$1 == f {print $3}' $M; }
    clinvar_table() {  # file text date: a table made from ClinVar names ClinVar's date; one not made now (no date) keeps its source
        if [[ -n "$3" ]]; then manifest "$1" tabular "$2 (ClinVar $3)"
        else local s; s="$(source_of "$1")"; manifest "$1" tabular "${s:-$2}"; fi
    }
    fetch() {  # url out: resumable download, kept only when complete
        [[ -s "$2" ]] && { echo "  $2: present"; return; }
        echo "  $2 <- $1"
        if curl -fL --no-progress-meter --retry 8 --retry-all-errors -C - -o "$2.part" "$1"; then mv "$2.part" "$2"
        else rm -f "$2.part"; keep "$2"; fi
    }
    keep() {  # a source that cannot be read: the file of the current release stays (update.sh), so that one source does
        local f    # not hold up the others. Not for ClinVar, whose files must be of one release
        for f in "$@"; do
            [[ $f != clinvar* && -s ../current/$f && ! . -ef ../current ]] || { echo "  $f: its source cannot be read"; return 1; }
            rm -f "$f"; ln "../current/$f" "$f"
            echo "  WARNING: $f: its source cannot be read; kept from the current release"
        done
    }
    get_gene_disease() {
        local G2P=https://ftp.ebi.ac.uk/pub/databases/gene2phenotype/G2P_data_downloads g2p_dir g2p_file
        g2p_dir="$(curl -fsL --retry 8 --retry-all-errors "$G2P/" | grep -o 'href="20[0-9_]*/"' | cut -d'"' -f2 | sort | tail -1)" &&
        fetch https://search.clinicalgenome.org/kb/gene-validity/download clingen_gene_validity.csv &&
        fetch "$G2P/$g2p_dir" g2p.listing.html &&
        g2p_file="$(grep -o 'href="allG2P_[^"]*\.csv\.gz"' g2p.listing.html | cut -d'"' -f2 | head -1)" &&
        fetch "$G2P/$g2p_dir$g2p_file" "$g2p_file" &&
        fetch https://www.orphadata.com/data/xml/en_product6.xml en_product6.xml &&
        fetch https://www.orphadata.com/data/xml/en_product9_ages.xml en_product9_ages.xml &&
        python3 "$HERE/data/build_gene_disease.py" clingen_gene_validity.csv "$g2p_file" en_product6.xml \
            en_product9_ages.xml gene_disease.tsv
    }
    build_clinvar_splice() {  # genome.fa: P/LP splice variants with SpliceAI scores; those of the current release are reused
        [[ -s clinvar_splice.tsv.gz ]] && { echo "  clinvar_splice.tsv.gz: present"; return; }
        local prev=../current/clinvar_splice.tsv.gz sai="${SPLICEAI:-}" w=clinvar_splice.tmp old=() n
        [[ -s $prev ]] && old=("$prev")
        [[ -n $sai ]] || sai="$(command -v spliceai || ls -d "$PWD"/../../tool-deps/_conda/envs/*/bin/spliceai 2>/dev/null | head -1 || true)"
        if [[ -z $sai ]]; then
            echo "  clinvar_splice.tsv.gz: SpliceAI not found (set SPLICEAI=/path/to/spliceai)${old:+; kept from the current release}"
            if [[ -n ${old:-} ]]; then cp "$prev" clinvar_splice.tsv.gz; fi
            return
        fi
        echo "  clinvar_splice.tsv.gz <- ClinVar and SpliceAI (about 1 h on 128 cores the first time, then only new variants)"
        rm -rf $w; mkdir $w
        python3 "$HERE/data/build_clinvar_splice.py" select clinvar.GRCh38.vcf.gz utr_models.tsv.gz "$1.fai" $w/sites.vcf "${old[@]}"
        grep '^#' $w/sites.vcf > $w/head
        n="$(grep -vc '^#' $w/sites.vcf || true)"
        if ((n)); then
            grep -v '^#' $w/sites.vcf | split -l 150 -a 4 -d - $w/part.
            ls $w/part.* | PATH="$(dirname "$sai"):$PATH" OMP_NUM_THREADS=2 TF_NUM_INTRAOP_THREADS=2 TF_CPP_MIN_LOG_LEVEL=3 \
                xargs -P "$(( ($(nproc) + 1) / 2 ))" -I{} sh -c 'cat "$1/head" "$2" > "$2.vcf" &&
                    nice spliceai -I "$2.vcf" -O "$2.out" -R "$3" -A grch38 -D 50 -M 0 > "$2.log" 2>&1' _ $w {} "$1"
            cat $w/part.*.out > $w/scored.vcf
        else cp $w/head $w/scored.vcf; fi
        python3 "$HERE/data/build_clinvar_splice.py" table $w/scored.vcf clinvar.GRCh38.vcf.gz utr_models.tsv.gz $w/out.tsv.gz "${old[@]}"
        mv $w/out.tsv.gz clinvar_splice.tsv.gz
        cv_spl="$cv_vcf"
        rm -rf $w
    }
    local ENS="https://ftp.ensembl.org/pub/release-$ENSEMBL"
    local FA="GRCh38.ensembl$ENSEMBL.primary_assembly.fa"
    if [[ ! -s $FA ]]; then
        fetch "$ENS/fasta/homo_sapiens/dna/Homo_sapiens.GRCh38.dna.primary_assembly.fa.gz" "$FA.gz"
        gzip -dc "$FA.gz" | sed 's/^>\([^ ]*\) .*/>\1/' > "$FA.tmp" && mv "$FA.tmp" "$FA" && rm -f "$FA.gz"
    fi
    [[ -s $FA.fai ]] || samtools faidx "$FA"
    manifest "$FA" fasta "$ENS/fasta/homo_sapiens/dna/ (Ensembl names, headers trimmed)"
    # the FASTQ workflow aligns to this one: Y pseudoautosomal copies and GRC false duplications as N, coordinates unchanged
    local FM="${FA%.fa}.masked.fa" GRC=GCA_000001405.15_GRCh38_GRC_exclusions.bed
    local NCBI="https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/000/001/405/GCA_000001405.15_GRCh38/seqs_for_alignment_pipelines.ucsc_ids"
    if [[ ! -s $FM ]]; then
        fetch "$NCBI/$GRC" "$GRC"
        python3 "$HERE/data/mask_reference.py" --fasta "$FA" --exclusions "$GRC" --out "$FM.tmp" && mv "$FM.tmp" "$FM"
    fi
    [[ -s $FM.fai ]] || samtools faidx "$FM"
    manifest "$FM" fasta "$FA masked with $NCBI/$GRC and the Y pseudoautosomal regions (data/mask_reference.py)"

    local CDS="canonical_cds.GRCh38.$ENSEMBL.bed"
    if [[ ! -s $CDS ]]; then
        echo "  $CDS <- Ensembl $ENSEMBL GTF (canonical protein-coding CDS)"
        curl -fsL --retry 8 "$ENS/gtf/homo_sapiens/Homo_sapiens.GRCh38.$ENSEMBL.gtf.gz" | gzip -dc |
          gawk -F'\t' '$3=="CDS" && $9 ~ /tag "Ensembl_canonical"/ && $9 ~ /gene_biotype "protein_coding"/ {
            match($9, /gene_name "[^"]+"/); g = substr($9, RSTART+11, RLENGTH-12); print $1"\t"$4-1"\t"$5"\t"g }' |
          sort -k1,1 -k2,2n -u > "$CDS.tmp" && mv "$CDS.tmp" "$CDS"
    fi
    manifest "$CDS" bed "$ENS/gtf/homo_sapiens/"

    local CV=https://ftp.ncbi.nlm.nih.gov/pub/clinvar
    fetch "$CV/vcf_GRCh38/clinvar.vcf.gz" clinvar.GRCh38.vcf.gz
    manifest clinvar.GRCh38.vcf.gz vcf_bgzip "$CV/vcf_GRCh38/clinvar.vcf.gz ($(gzip -dc clinvar.GRCh38.vcf.gz | grep -m1 '^##fileDate' | cut -d= -f2))"
    local cv_vcf cv_sum="" cv_spl="" cv_tru="" cv_car=""  # ClinVar's date behind each table made in this run
    cv_vcf="$(trap - ERR; gzip -dc clinvar.GRCh38.vcf.gz 2>/dev/null | sed -n '1,/^#CHROM/{s/^##fileDate=//p}; /^#CHROM/q' || true)"  # sed stops early: gzip's error is expected
    [[ $cv_vcf =~ ^[0-9]{4}-[0-9]{2}-[0-9]{2}$ ]] || die "clinvar.GRCh38.vcf.gz: no fileDate in its header"
    if [[ ! -s clinvar_protein.tsv.gz || ! -s clinvar_sites.tsv.gz ]]; then
        cv_sum="$(date -u -d "$(curl -fsSIL --retry 8 --retry-all-errors "$CV/tab_delimited/variant_summary.txt.gz" | tr -d '\r' | sed -n 's/^[Ll]ast-[Mm]odified: //p' | tail -1)" +%F)"
        fetch "$CV/tab_delimited/variant_summary.txt.gz" variant_summary.txt.gz
        python3 "$HERE/data/build_clinvar_protein.py" variant_summary.txt.gz clinvar_protein.tsv.gz
        python3 "$HERE/data/build_clinvar_sites.py" variant_summary.txt.gz clinvar_sites.tsv.gz
        rm -f variant_summary.txt.gz
    fi
    clinvar_table clinvar_protein.tsv.gz "$CV/tab_delimited/variant_summary.txt.gz via data/build_clinvar_protein.py" "$cv_sum"
    clinvar_table clinvar_sites.tsv.gz "$CV/tab_delimited/variant_summary.txt.gz via data/build_clinvar_sites.py" "$cv_sum"

    fetch "https://search.thegencc.org/download/action/submissions-export-tsv?format=new" gencc-submissions.tsv
    manifest gencc-submissions.tsv tabular "https://search.thegencc.org/download (CC0)"
    local GN=https://storage.googleapis.com/gcp-public-data--gnomad/release/4.1
    fetch "$GN/constraint/gnomad.v4.1.constraint_metrics.tsv" gnomad.v4.1.constraint_metrics.tsv
    manifest gnomad.v4.1.constraint_metrics.tsv tabular "$GN/constraint/ (CC0)"
    local HPO=https://github.com/obophenotype/human-phenotype-ontology/releases/latest/download
    local hpo_v=""  # the version of files that are present is the one the manifest names, not today's
    if [[ -s phenotype.hpoa ]]; then hpo_v="$(awk -F'\t' '$1 == "phenotype.hpoa" {print $3}' $M | grep -o 'v20[0-9-]*' || true)"; fi
    [[ -n $hpo_v ]] || hpo_v="$(curl -fsI "$HPO/phenotype.hpoa" | grep -io '/download/v[0-9-]*' | head -1 | cut -d/ -f3 || true)"
    fetch "$HPO/phenotype_to_genes.txt" phenotype_to_genes.txt
    manifest phenotype_to_genes.txt tabular "$HPO/ (${hpo_v:-release unknown})"
    fetch "$HPO/phenotype.hpoa" phenotype.hpoa
    manifest phenotype.hpoa tabular "$HPO/ (${hpo_v:-release unknown})"
    fetch https://ftp.clinicalgenome.org/ClinGen_gene_curation_list_GRCh38.tsv ClinGen_gene_curation_list_GRCh38.tsv
    manifest ClinGen_gene_curation_list_GRCh38.tsv tabular "https://ftp.clinicalgenome.org/"
    fetch https://ftp.clinicalgenome.org/ClinGen_region_curation_list_GRCh38.tsv ClinGen_region_curation_list_GRCh38.tsv
    manifest ClinGen_region_curation_list_GRCh38.tsv tabular "https://ftp.clinicalgenome.org/ (recurrent CNV and population regions)"
    local MANE_V=1.5 MN=https://ftp.ncbi.nlm.nih.gov/refseq/MANE/MANE_human
    fetch "$MN/release_$MANE_V/MANE.GRCh38.v$MANE_V.summary.txt.gz" "MANE.GRCh38.v$MANE_V.summary.txt.gz"
    manifest "MANE.GRCh38.v$MANE_V.summary.txt.gz" tabular "$MN/release_$MANE_V/ (public domain)"
    if [[ ! -s gene_disease.tsv ]]; then
        get_gene_disease || keep gene_disease.tsv
        rm -f g2p.listing.html clingen_gene_validity.csv allG2P_*.csv.gz en_product6.xml en_product9_ages.xml
    fi
    if [[ ! -s vcep_rules.tsv ]]; then
        { fetch "https://erepo.clinicalgenome.org/evrepo/api/classifications/all?format=tabbed" erepo.tsv &&
            python3 "$HERE/data/build_vcep.py" --fetch cspec erepo.tsv vcep_rules.tsv erepo_variants.tsv; } ||
            keep vcep_rules.tsv erepo_variants.tsv
        rm -rf cspec erepo.tsv
    fi
    manifest vcep_rules.tsv tabular "ClinGen CSpec registry via data/build_vcep.py (ClinGen terms of use)"
    manifest erepo_variants.tsv tabular "ClinGen Evidence Repository via data/build_vcep.py (ClinGen terms of use)"
    fetch https://zenodo.org/records/6347673/files/Collins_rCNV_2022.dosage_sensitivity_scores.tsv.gz         Collins_rCNV_2022.dosage_sensitivity_scores.tsv.gz
    manifest Collins_rCNV_2022.dosage_sensitivity_scores.tsv.gz tabular "https://zenodo.org/records/6347673 (CC BY 4.0)"
    if [[ ! -s mave_evidence.tsv.gz ]]; then
        local MV; MV="$(curl -fsL --retry 8 --retry-all-errors https://zenodo.org/api/records/20840937 | python3 -c 'import json,sys; print([f["links"]["self"] for f in json.load(sys.stdin)["files"] if f["key"].endswith(".tar.gz")][0])')"
        fetch "$MV" mavedb.tar.gz
        python3 "$HERE/data/build_mavedb.py" mavedb.tar.gz mave_evidence.tsv && gzip -f mave_evidence.tsv
        rm -f mavedb.tar.gz
    fi
    manifest mave_evidence.tsv.gz tabular "MaveDB bulk download (CC0, Zenodo 20840937) via data/build_mavedb.py"
    if [[ ! -s gnomad.v3.1.chrM.vcf.gz ]]; then  # chrM -> the reference's mitochondrial name (Ensembl: MT)
        fetch https://storage.googleapis.com/gcp-public-data--gnomad/release/3.1/vcf/genomes/gnomad.genomes.v3.1.sites.chrM.vcf.bgz gnomad.chrM.vcf.bgz
        local mt; mt="$(cut -f1 "$FA.fai" | grep -m1 -xE 'MT|chrM')"
        gzip -dc gnomad.chrM.vcf.bgz | sed -e "s/^chrM\t/$mt\t/" -e "s/^##contig=<ID=chrM,/##contig=<ID=$mt,/" | bgzip > gnomad.v3.1.chrM.vcf.gz
        rm -f gnomad.chrM.vcf.bgz
    fi
    manifest gnomad.v3.1.chrM.vcf.gz vcf_bgzip "gnomAD v3.1 chrM sites (CC0), renamed to the reference's mitochondrial contig"
    fetch https://storage.googleapis.com/gcp-public-data--gnomad/release/4.1/exome_cnv/gnomad.v4.1.cnv.all.vcf.gz gnomad.v4.1.cnv.all.vcf.gz
    manifest gnomad.v4.1.cnv.all.vcf.gz vcf_bgzip "gnomAD v4.1 exome CNVs (CC0)"
    if [[ ! -s uniprot_features.tsv.gz ]]; then
        fetch "https://rest.uniprot.org/uniprotkb/stream?query=organism_id:9606+AND+reviewed:true&format=tsv&fields=accession,gene_primary,length,xref_ensembl,ft_domain,ft_region,ft_motif,ft_zn_fing,ft_dna_bind,ft_act_site,ft_binding,ft_repeat,ft_coiled" uniprot_human.tsv &&
            python3 "$HERE/data/build_uniprot_features.py" uniprot_human.tsv uniprot_features.tsv &&
            gzip -f uniprot_features.tsv || keep uniprot_features.tsv.gz
        rm -f uniprot_human.tsv
    fi
    manifest uniprot_features.tsv.gz tabular "UniProtKB/Swiss-Prot human (CC BY 4.0) via data/build_uniprot_features.py"
    fetch https://ftp.ebi.ac.uk/pub/databases/ipd/imgt/hla/hla.dat hla.dat
    local hla_v; hla_v="$(grep -m1 -o 'Release Version [0-9.]*' hla.dat | cut -d' ' -f3 || true)"
    manifest hla.dat txt "https://ftp.ebi.ac.uk/pub/databases/ipd/imgt/hla/ (IPD-IMGT/HLA ${hla_v:-release unknown}, CC BY-ND 4.0; HLA typing with wes_hla)"
    fetch https://ftp.ebi.ac.uk/pub/databases/ipd/kir/kir.dat kir.dat
    local kir_v; kir_v="$(grep -m1 -o 'IPD-KIR Release Version [0-9.]*' kir.dat | cut -d' ' -f4 || true)"
    manifest kir.dat txt "https://ftp.ebi.ac.uk/pub/databases/ipd/kir/ (IPD-KIR ${kir_v:-release unknown}, CC BY-ND 4.0; KIR typing with wes_kir)"
    if ((DRAGEN_REF)); then  # Manta needs every contig of the BAM in its reference (README section 3)
        local K="https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/technical/reference/GRCh38_reference_genome"
        local HS="GRCh38_full_analysis_set_plus_decoy_hla.fa"
        fetch "$K/$HS" "$HS"
        fetch "$K/$HS.fai" "$HS.fai"
        manifest "$HS" fasta "$K/ (1000 Genomes hs38DH: GRCh38 + alternative haplotypes, decoys, HLA; the contigs of DRAGEN hg38 BAMs; Manta on DRAGEN BAMs)"
    fi
    if [[ ! -s panelapp_panels.tsv ]]; then
        echo "  panelapp_panels.tsv <- PanelApp Genomics England + Australia (about 20 min at 1 request/s)"
        python3 "$HERE/data/build_panelapp.py" panelapp_panels.tsv.tmp &&
            mv panelapp_panels.tsv.tmp panelapp_panels.tsv || keep panelapp_panels.tsv
    fi
    manifest panelapp_panels.tsv tabular "PanelApp (Genomics England) and PanelApp Australia gene panels via data/build_panelapp.py (non-commercial use, with acknowledgement)"
    if [[ ! -s pubtator_variants.tsv.gz || ! -s pubtator_genes.tsv.gz ]]; then  # needs MANE and phenotype_to_genes
        echo "  pubtator_{variants,genes}.tsv.gz <- PubTator3 bulk files, streamed (about 3 GB read, 20 min)"
        local PT=https://ftp.ncbi.nlm.nih.gov/pub/lu/PubTator3
        python3 "$HERE/data/build_pubtator.py" --mutation "$PT/mutation2pubtator3.gz" --gene "$PT/gene2pubtator3.gz" \
            --relation "$PT/relation2pubtator3.gz" --disease "$PT/disease2pubtator3.gz" \
            --mane "MANE.GRCh38.v$MANE_V.summary.txt.gz" --hpo-genes phenotype_to_genes.txt \
            --mesh https://nlmpubs.nlm.nih.gov/projects/mesh/2025/asciimesh/d2025.bin \
            --mesh https://nlmpubs.nlm.nih.gov/projects/mesh/2025/asciimesh/c2025.bin --out . ||
            keep pubtator_variants.tsv.gz pubtator_genes.tsv.gz
    fi
    manifest pubtator_variants.tsv.gz tabular "PubTator3 (NCBI, public domain; monthly) variant mentions (tmVar3) via data/build_pubtator.py"
    manifest pubtator_genes.tsv.gz tabular "PubTator3 (NCBI, public domain; monthly) gene mentions and gene-disease relations, MeSH 2025 names (NLM, public domain), via data/build_pubtator.py"
    if [[ ! -s gene_organ_expression.tsv.gz || ! -s hpo_organs.tsv ]]; then
        echo "  gene_organ_expression.tsv.gz, hpo_organs.tsv <- GTEx v10 gene median TPM (9 MB) and hp.obo (11 MB)"
        fetch https://storage.googleapis.com/adult-gtex/bulk-gex/v10/rna-seq/GTEx_Analysis_v10_RNASeQCv2.4.2_gene_median_tpm.gct.gz gtex_v10_median_tpm.gct.gz
        fetch "$HPO/hp.obo" hp.obo
        python3 "$HERE/data/build_expression.py" --gtex gtex_v10_median_tpm.gct.gz --hpo hp.obo --out .
        rm -f gtex_v10_median_tpm.gct.gz hp.obo
    fi
    manifest gene_organ_expression.tsv.gz tabular "GTEx v10 gene median TPM (GTEx Portal open access) per organ via data/build_expression.py"
    manifest hpo_organs.tsv tabular "HPO hp.obo (${hpo_v:-release unknown}) terms -> GTEx organs via data/build_expression.py"
    manifest gene_disease.tsv tabular "ClinGen gene-disease validity (CC0), G2P (CC0), Orphanet (CC BY 4.0) via data/build_gene_disease.py"

    # One name per gene: the tables above name genes as HGNC did on their own date, the annotation as Ensembl $ENSEMBL does
    local GENES="genes.GRCh38.$ENSEMBL.gtf.gz" t
    if [[ ! -s $GENES ]]; then
        curl -fsL --retry 8 "$ENS/gtf/homo_sapiens/Homo_sapiens.GRCh38.$ENSEMBL.gtf.gz" | gzip -dc | gawk -F'\t' '$3=="gene"' | gzip -9n > "$GENES.tmp" && mv "$GENES.tmp" "$GENES"
    fi
    manifest "$GENES" gtf "$ENS/gtf/homo_sapiens/ (gene lines)"
    if [[ ! -s gene_symbols.tsv ]]; then
        fetch https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt hgnc_complete_set.txt
        python3 "$HERE/data/harmonise_symbols.py" map hgnc_complete_set.txt "$GENES" gene_symbols.tsv.tmp && mv gene_symbols.tsv.tmp gene_symbols.tsv
        rm -f hgnc_complete_set.txt
    fi
    manifest gene_symbols.tsv tabular "HGNC (CC0) and Ensembl $ENSEMBL gene names via data/harmonise_symbols.py"
    for t in gencc-submissions.tsv phenotype_to_genes.txt gene_disease.tsv ClinGen_gene_curation_list_GRCh38.tsv \
             gnomad.v4.1.constraint_metrics.tsv vcep_rules.tsv erepo_variants.tsv panelapp_panels.tsv clinvar_protein.tsv.gz clinvar_sites.tsv.gz \
             Collins_rCNV_2022.dosage_sensitivity_scores.tsv.gz gene_organ_expression.tsv.gz mave_evidence.tsv.gz pubtator_genes.tsv.gz; do
        [[ -s $t ]] || continue
        python3 "$HERE/data/harmonise_symbols.py" apply gene_symbols.tsv "$t"
        manifest "$t" tabular "$(awk -F'\t' -v f="$t" '$1 == f {print $3}' $M)"  # its size may have changed
    done
    local GS=https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/genome-stratifications/v3.6/GRCh38@all
    if [[ ! -s GRCh38_segdups.bed ]]; then  # Ensembl names, like the reference
        fetch "$GS/SegmentalDuplications/GRCh38_segdups.bed.gz" GRCh38_segdups.bed.gz
        gzip -dc GRCh38_segdups.bed.gz | sed "s/^chr//" > GRCh38_segdups.bed && rm -f GRCh38_segdups.bed.gz
    fi
    manifest GRCh38_segdups.bed bed "$GS/SegmentalDuplications/ (GIAB v3.6, public domain; CNV confidence)"

    if [[ ! -s alphamissense.hg38.bcf ]]; then
        echo "  alphamissense.hg38.bcf <- Zenodo 10813168 (about 4 min)"
        bash "$HERE/data/build_alphamissense.sh" "$FA" alphamissense.hg38.bcf
    fi
    manifest alphamissense.hg38.bcf bcf "https://zenodo.org/records/10813168 (CC BY 4.0) via data/build_alphamissense.sh"
    if [[ ! -s missense_scores.hg38.bcf ]]; then
        echo "  missense_scores.hg38.bcf <- AlphaMissense + REVEL v1.3 (Zenodo 7072866; about 10 min)"
        bash "$HERE/data/build_revel.sh" "$FA" alphamissense.hg38.bcf missense_scores.hg38.bcf
    fi
    manifest missense_scores.hg38.bcf bcf "AlphaMissense (CC BY 4.0) + REVEL v1.3 (non-commercial) via data/build_revel.sh"
    if [[ ! -s cadd.v1.7.cds.bcf ]]; then
        have tabix && have bedtools || die "tabix and bedtools needed for the CADD extract: run the 'system' stage"
        echo "  cadd.v1.7.cds.bcf <- CADD v1.7 SNVs and gnomAD indels, coding exons +/- 50 bp (remote reads; about 1 h)"
        bash "$HERE/data/build_cadd.sh" "$CDS" "$FA" cadd.v1.7.cds.bcf "$JOBS"
    fi
    manifest cadd.v1.7.cds.bcf bcf "https://cadd.bihealth.org CADD GRCh38 v1.7 via data/build_cadd.sh (free for non-commercial use)"
    if [[ ! -s insilico_scores.hg38.bcf ]]; then
        echo "  insilico_scores.hg38.bcf <- missense_scores + CADD (one file for the workflows' missense input)"
        bash "$HERE/data/build_insilico.sh" missense_scores.hg38.bcf cadd.v1.7.cds.bcf insilico_scores.hg38.bcf
    fi
    manifest insilico_scores.hg38.bcf bcf "AlphaMissense + REVEL + CADD via data/build_insilico.sh; use as the missense predictions (REVEL and CADD non-commercial)"

    if [[ -n "$REGIONS" ]]; then
        if [[ ! -s gnomad.v4.1.joint.targets.GRCh38.bcf ]]; then
            have bedtools || die "bedtools missing: run the 'system' stage"
            cat "$REGIONS" "$CDS" | cut -f1-3 > regions.bed
            echo "  gnomad.v4.1.joint.targets.GRCh38.bcf <- gnomAD v4.1 joint VCFs (about 2 h with 64 readers)"
            bash "$HERE/data/build_gnomad_extract.sh" regions.bed "$FA" gnomad.v4.1.joint.targets.GRCh38.bcf "$JOBS"
        fi
        manifest gnomad.v4.1.joint.targets.GRCh38.bcf bcf "$GN/ joint sites VCFs via data/build_gnomad_extract.sh (CC0)"
        local GB=https://storage.googleapis.com/gcp-public-data--gnomad
        [[ -s regions.bed ]] || cat "$REGIONS" "$CDS" | cut -f1-3 > regions.bed
        if [[ ! -s gnomad_exome_coverage.tsv ]]; then
            echo "  gnomad_exome_coverage.tsv <- gnomAD v4.0 exome coverage summary (4 GB streamed; about 6 min)"
            curl -sfL "$GB/release/4.0/coverage/exomes/gnomad.exomes.v4.0.coverage.summary.tsv.bgz" | gzip -dc |
              python3 "$HERE/data/build_gnomad_sites.py" coverage regions.bed gnomad_exome_coverage.tsv
        fi
        manifest gnomad_exome_coverage.tsv tabular "gnomAD v4.0 exome coverage (CC0) via data/build_gnomad_sites.py"
        if [[ ! -s gnomad_pext.tsv ]]; then
            echo "  gnomad_pext.tsv <- gnomAD GTEx v10 base-level pext (198 MB streamed; about 7 min)"
            curl -sfL "$GB/release/4.1/pext/gnomad.pext.gtex_v10.base_level.tsv.gz" | gzip -dc |
              python3 "$HERE/data/build_gnomad_sites.py" pext regions.bed gnomad_pext.tsv
        fi
        manifest gnomad_pext.tsv tabular "gnomAD GTEx v10 pext (CC0) via data/build_gnomad_sites.py"
        if [[ ! -s utr_models.tsv.gz ]] || ! gzip -dc utr_models.tsv.gz | head -1 | grep -q cds_end; then
            echo "  utr_models.tsv.gz <- Ensembl 115 GFF3 (84 MB) and MANE: exons and coding ends of the MANE Select transcripts"
            fetch "https://ftp.ensembl.org/pub/release-115/gff3/homo_sapiens/Homo_sapiens.GRCh38.115.gff3.gz" ensembl115.gff3.gz
            python3 "$HERE/data/build_utr_models.py" ensembl115.gff3.gz "MANE.GRCh38.v${MANE_V:-1.5}.summary.txt.gz" utr_models.tsv.gz
            rm -f ensembl115.gff3.gz
        fi
        manifest utr_models.tsv.gz tabular "Ensembl 115 GFF3 and MANE v1.5 via data/build_utr_models.py"
        if [[ ! -s am_residues.tsv.gz ]]; then
            echo "  am_residues.tsv.gz <- AlphaMissense, mean score of every residue of the MANE Select transcripts (10 s)"
            python3 "$HERE/data/build_am_residues.py" alphamissense.hg38.bcf utr_models.tsv.gz am_residues.tsv.gz
        fi
        manifest am_residues.tsv.gz tabular "AlphaMissense (CC BY 4.0) via data/build_am_residues.py"
        build_clinvar_splice "$FA"
        if [[ -s clinvar_splice.tsv.gz ]]; then
            clinvar_table clinvar_splice.tsv.gz "ClinVar and SpliceAI via data/build_clinvar_splice.py" "$cv_spl"
        fi
        if [[ ! -s clinvar_truncation.tsv.gz ]] || ! gzip -dc clinvar_truncation.tsv.gz | cut -f4 | grep -x SP > /dev/null; then  # before 0.66 without start codons
            echo "  clinvar_truncation.tsv.gz <- ClinVar truncating variants that escape NMD and start codons, MANE Select transcripts (20 s)"
            python3 "$HERE/data/build_clinvar_truncation.py" clinvar.GRCh38.vcf.gz utr_models.tsv.gz clinvar_truncation.tsv.gz
            cv_tru="$cv_vcf"
        fi
        clinvar_table clinvar_truncation.tsv.gz "ClinVar via data/build_clinvar_truncation.py" "$cv_tru"
        if [[ ! -s carrier_genes.tsv ]]; then
            echo "  carrier_genes.tsv <- ClinVar P/LP x gnomAD v4.1 extract, curated genes, ClinGen pediatric actionability"
            fetch "https://actionability.clinicalgenome.org/ac/Pediatric/api/summ?flavor=flat" actionability_pediatric.json
            [[ -s gnomad.v4.1.joint.targets.GRCh38.bcf.csi ]] || bcftools index -f gnomad.v4.1.joint.targets.GRCh38.bcf
            bcftools view -i 'INFO/CLNSIG~"athogenic" && INFO/CLNSIG!~"onflicting"' clinvar.GRCh38.vcf.gz -Oz -o clinvar_plp.vcf.gz
            tabix -f -p vcf clinvar_plp.vcf.gz
            bcftools annotate -a gnomad.v4.1.joint.targets.GRCh38.bcf -Oz -o clinvar_plp.ann.vcf.gz \
              -c INFO/gnomAD_AF,INFO/gnomAD_grpmax_AF,INFO/gnomAD_grpmax,INFO/gnomAD_filter clinvar_plp.vcf.gz
            echo "  carrier_group_freq.tsv.gz <- gnomAD v4.1 allele counts per ancestry group at those alleles (read remotely)"
            bcftools query -i 'INFO/gnomAD_AF>0' -f '%CHROM\t%POS0\t%POS\n' clinvar_plp.ann.vcf.gz > carrier_sites.bed
            rm -f carrier_group_freq.tsv.gz  # a new ClinVar has new alleles; the old copy may be shared with a former release
            bash "$HERE/data/build_group_freq.sh" carrier_sites.bed carrier_group_freq.tsv.gz
            zcat clinvar_plp.ann.vcf.gz |
              python3 "$HERE/data/build_carrier_genes.py" gene_disease.tsv actionability_pediatric.json carrier_genes.tsv carrier_group_freq.tsv.gz gene_symbols.tsv
            rm -f clinvar_plp.vcf.gz clinvar_plp.vcf.gz.tbi clinvar_plp.ann.vcf.gz carrier_sites.bed
            cv_car="$cv_vcf"
        fi
        clinvar_table carrier_genes.tsv "ClinVar, gnomAD v4.1, ClinGen/G2P/Orphanet, ClinGen actionability via data/build_carrier_genes.py" "$cv_car"
    else
        echo "  gnomAD extract skipped (give --regions kit.bed; see README section 2)"
    fi
    python3 - "$HERE/tools/wes_clinical_report" <<'PY'
import sys
sys.path.insert(0, sys.argv[1])
import knowledge as k
m = k.load("MANIFEST.tsv")
d = {f: k.released(m[f]) for f in [k.VCF] + [k.FILES[a] for a in k.CLINVAR] if f in m}
ok = [x for x in d.values() if x]
if ok and (max(ok) - min(ok)).days > k.APART:
    print("  WARNING: the ClinVar files are of different dates; delete the older ones and run 'data' again:")
    for f, x in sorted(d.items(), key=lambda t: str(t[1])):
        print(f"    {x}  {f}")
PY
    say "done: $DATA_DIR ($(du -sh . | cut -f1))"
    column -t -s $'\t' $M | sed 's/^/  /'
    cd - >/dev/null
}

stage_upload() {
    say "upload $DATA_DIR into Galaxy"
    [[ -f "$DATA_DIR/MANIFEST.tsv" ]] || die "no $DATA_DIR/MANIFEST.tsv: run the 'data' stage first"
    helper upload "$DATA_DIR" "${HISTORY:-WES reference data $(basename "$DATA_DIR")}" "GRCh38.$ENSEMBL" "$PREV_HISTORY"
}

same_sequences() {  # two FASTA files with the same names and sequences (what follows a name may differ)
    [[ "$1" -ef "$2" ]] || cmp -s <(sed 's/^\(>[^ ]*\).*/\1/' "$1" 2>/dev/null) <(sed 's/^\(>[^ ]*\).*/\1/' "$2" 2>/dev/null)
}

index_loc() {  # the .loc file of the BWA tool that Galaxy reads
    local f
    if [[ -n "$TOOL_DATA" ]]; then echo "$TOOL_DATA/bwa_mem_index.loc"; return; fi
    f="$(read_as_root sh -c "cat '$GX_CONF'/*tool_data_table_conf.xml" 2>/dev/null | grep -o 'path="[^"]*bwa_mem_index\.loc"' |
         cut -d'"' -f2 | sort -u | awk '/devteam\/bwa\//{print; d=1; exit} {x=$0} END{if (!d && x) print x}' || true)"
    [[ -n "$f" ]] || die "no bwa_mem_index.loc in $GX_CONF/*tool_data_table_conf.xml (is the BWA tool installed?): give --tool-data DIR"
    echo "$f"
}

register_index() {  # FASTA, value, dbkey, description: build its BWA index when missing and add it to Galaxy's table
    local src="$1" value="$2" fa v d n path rows
    say "BWA index of $src"
    [[ -s "$src" ]] || die "no $src: run the 'data' stage first"
    rows="$( ( DRY=0; helper reload-table bwa_mem_indexes ) )"  # of every .loc file Galaxy reads; changes nothing
    while IFS=$'\t' read -r v d n path; do
        v="${v//[[:space:]]/}"
        if [[ -s "$path" && -s "$path.sa" && ! "$path" -nt "$path.sa" ]] && same_sequences "$src" "$path"; then
            echo "  Galaxy already has one: $v ($path)"; return
        fi
        [[ "$v" != "$value" ]] || die "Galaxy's entry $value ($path) is of another or newer FASTA: remove it from its .loc file"
    done <<< "$rows"
    fa="${INDEX_DIR:-$DATA_DIR}/$(basename "$src")"
    if [[ ! "$src" -ef "$fa" ]] && ! cmp -s "$src" "$fa"; then  # a copy: the data directory may move
        run mkdir -p "$INDEX_DIR"; run cp "$src" "$fa"
    fi
    if [[ -s "$fa.bwt" && -s "$fa.sa" && ! "$fa" -nt "$fa.sa" ]]; then echo "  index present"
    else
        have bwa || ((DRY)) || die "bwa missing: run the 'system' stage"
        echo "  bwa index (about 1 h)"; run bwa index "$fa"
    fi
    echo "  adding $value to $LOC"
    ((DRY)) && return
    printf '%s\t%s\t%s\t%s\n' "$value" "$3" "$4" "$fa" | as_root tee -a "$LOC" >/dev/null
    helper reload-table bwa_mem_indexes "$value" | grep -F "$value" || die "Galaxy does not list $value: does it read $LOC?"
}

stage_bwa_index() {
    local base="$DATA_DIR/GRCh38.ensembl$ENSEMBL.primary_assembly"
    LOC="$(index_loc)"
    register_index "$base.fa" "GRCh38_ensembl$ENSEMBL" GRCh38 "Human GRCh38 Ensembl $ENSEMBL primary assembly (BWA)"
    register_index "$base.masked.fa" "GRCh38_ensembl${ENSEMBL}_masked" hg38 \
        "Human GRCh38 Ensembl $ENSEMBL primary assembly, second copies masked (BWA, wes-tertiary FASTQ workflow)"
}

for s in "${STAGES[@]}"; do "stage_${s//-/_}"; done
