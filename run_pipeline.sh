#!/usr/bin/env bash
# Usage: ./run_pipeline.sh [all|validate|preprocess|taxprofiler|mag|ghg]
# One run = one environment (PRESET). Hosts can still differ per sample (samplesheet 'host').
set -euo pipefail

STAGE="${1:-all}"
PIPE_DIR="$(cd "$(dirname "$0")" && pwd)"

# ======================= EDIT THESE =======================
PRESET="paddy_soil"            # a row of config/presets.csv
SAMPLESHEET="${PIPE_DIR}/assets/samplesheet_example.csv"   # sample,group,fastq[,host]
OUT="${PWD}/results"
HOSTS="${PIPE_DIR}/config/hosts.csv"                       # host key -> FASTA or .mmi
DB="/path/to/databases"

MAG_VERSION="5.5.0"
TAXPROFILER_VERSION="1.2.6"     # check https://nf-co.re/taxprofiler for newer
NFCORE_PROFILE="docker"         # docker | singularity | conda
ADDON_PROFILE="conda"           # conda | mamba | wave_docker | wave_singularity

# GHG module databases
GHG_FASTA="${DB}/ghg/NCyc_MCyc_combined.faa"
GHG_ID2GENE="${DB}/ghg/NCyc_MCyc_id2gene.map"
KOFAM_PROFILES="${DB}/kofam/profiles"
KOFAM_KO_LIST="${DB}/kofam/ko_list"

# nf-core/mag outputs used by the GHG stage (paths differ slightly between releases)
BINS_GLOB="${OUT}/mag/GenomeBinning/DASTool/bins/*.fa*"
# ==========================================================

# ---- preset lookup ----
PRESET_ROW=$(awk -F, -v p="${PRESET}" 'NR>1 && $1==p' "${PIPE_DIR}/config/presets.csv")
[[ -n "${PRESET_ROW}" ]] || { echo "Unknown PRESET '${PRESET}'; see config/presets.csv"; exit 1; }
SEMIBIN_ENV=$(cut -d, -f2 <<< "${PRESET_ROW}")
DEFAULT_HOST=$(cut -d, -f3 <<< "${PRESET_ROW}")
echo "Preset ${PRESET}: SemiBin2 model '${SEMIBIN_ENV}', default host '${DEFAULT_HOST}'"

export NXF_OPTS='-Xms1g -Xmx4g'
mkdir -p "${PIPE_DIR}/runs"/{preprocess,taxprofiler,mag,ghg}
chmod +x "${PIPE_DIR}"/bin/*.py

run_validate() {
    cd "${PIPE_DIR}/runs/preprocess"
    nextflow run "${PIPE_DIR}/main.nf" -profile "${ADDON_PROFILE}" \
        --stage validate --input "${SAMPLESHEET}" --hosts "${HOSTS}" \
        --default_host "${DEFAULT_HOST}" --outdir "${OUT}"
}

run_preprocess() {
    cd "${PIPE_DIR}/runs/preprocess"
    nextflow run "${PIPE_DIR}/main.nf" -profile "${ADDON_PROFILE}" -resume \
        --stage preprocess \
        --input "${SAMPLESHEET}" \
        --hosts "${HOSTS}" \
        --default_host "${DEFAULT_HOST}" \
        --outdir "${OUT}"
}

run_taxprofiler() {
    cd "${PIPE_DIR}/runs/taxprofiler"
    nextflow run nf-core/taxprofiler -r "${TAXPROFILER_VERSION}" -profile "${NFCORE_PROFILE}" -resume \
        --input "${OUT}/samplesheets/taxprofiler_samplesheet.csv" \
        --databases "${PIPE_DIR}/config/taxprofiler_databases.csv" \
        --outdir "${OUT}/taxprofiler" \
        --run_kraken2 \
        --run_krona \
        --run_profile_standardisation
}

run_mag() {
    cd "${PIPE_DIR}/runs/mag"
    nextflow run nf-core/mag -r "${MAG_VERSION}" -profile "${NFCORE_PROFILE}" -resume \
        -params-file "${PIPE_DIR}/config/mag_params.yaml" \
        --input "${OUT}/samplesheets/mag_samplesheet.csv" \
        --semibin_environment "${SEMIBIN_ENV}" \
        --outdir "${OUT}/mag"
}

run_ghg() {
    local checkm2 gtdb
    checkm2=$(find "${OUT}/mag" -iname "*checkm2*summary*.tsv" | head -n 1)
    gtdb=$(find "${OUT}/mag" -iname "gtdbtk_summary*.tsv" | head -n 1)

    if ! compgen -G "${BINS_GLOB}" > /dev/null; then
        echo "No bins match BINS_GLOB=${BINS_GLOB}"
        echo "Find yours with: find ${OUT}/mag/GenomeBinning -name '*.fa*' | head"
        exit 1
    fi
    [[ -n "${checkm2}" ]] || { echo "CheckM2 summary not found under ${OUT}/mag"; exit 1; }
    echo "Bins:    ${BINS_GLOB}"
    echo "CheckM2: ${checkm2}"
    echo "GTDB-Tk: ${gtdb:-not found (taxonomy columns will be skipped)}"

    cd "${PIPE_DIR}/runs/ghg"
    nextflow run "${PIPE_DIR}/main.nf" -profile "${ADDON_PROFILE}" -resume \
        --stage ghg \
        --input "${OUT}/samplesheets/mag_samplesheet.csv" \
        --read_stats "${OUT}/preprocess/read_retention.tsv" \
        --ghg_fasta "${GHG_FASTA}" \
        --ghg_id2gene "${GHG_ID2GENE}" \
        --bins "${BINS_GLOB}" \
        --checkm2_report "${checkm2}" \
        ${gtdb:+--gtdbtk_summary "${gtdb}"} \
        --kofam_profiles "${KOFAM_PROFILES}" \
        --kofam_ko_list "${KOFAM_KO_LIST}" \
        --outdir "${OUT}"
}

case "${STAGE}" in
    validate)    run_validate ;;
    preprocess)  run_preprocess ;;
    taxprofiler) run_taxprofiler ;;
    mag)         run_mag ;;
    ghg)         run_ghg ;;
    all)         run_validate; run_preprocess; run_taxprofiler; run_mag; run_ghg ;;
    *) echo "Usage: $0 [all|validate|preprocess|taxprofiler|mag|ghg]"; exit 1 ;;
esac
