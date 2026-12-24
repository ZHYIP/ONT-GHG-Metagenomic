#!/usr/bin/env bash
# Usage: ./run_pipeline.sh [all|validate|preprocess|taxprofiler|mag|ghg|ghg-reads]
# One run = one environment (PRESET). Hosts can still differ per sample (samplesheet 'host').
# ghg-reads: read-level genes only, no MAGs (e.g. soil or sediment runs without the mag stage).
set -euo pipefail

STAGE="${1:-all}"
PIPE_DIR="$(cd "$(dirname "$0")" && pwd)"

# ======================= SETTINGS =======================
# Edit the defaults here, or set any of them in the environment so this tracked file stays clean:
#   PRESET=wastewater SAMPLESHEET=my_samples.csv DB=/data/db ./run_pipeline.sh all
PRESET="${PRESET:-paddy_soil}"                                         # a row of config/presets.csv
SAMPLESHEET="${SAMPLESHEET:-${PIPE_DIR}/assets/samplesheet_example.csv}"  # sample,group,fastq[,host]
OUT="${OUT:-${PWD}/results}"
HOSTS="${HOSTS:-${PIPE_DIR}/config/hosts.csv}"                          # host key -> FASTA or .mmi
DB="${DB:-/path/to/databases}"
RUN_DIR="${RUN_DIR:-${PIPE_DIR}/runs}"                                 # Nextflow launch dirs (work/, logs)

MAG_VERSION="${MAG_VERSION:-5.5.0}"
TAXPROFILER_VERSION="${TAXPROFILER_VERSION:-1.2.6}"     # check https://nf-co.re/taxprofiler for newer
NFCORE_PROFILE="${NFCORE_PROFILE:-docker}"              # docker | singularity | conda
ADDON_PROFILE="${ADDON_PROFILE:-conda}"                 # conda | mamba | docker | singularity | apptainer | wave_*

# GHG module databases
GHG_FASTA="${GHG_FASTA:-${DB}/ghg/NCyc_MCyc_combined.faa}"
GHG_ID2GENE="${GHG_ID2GENE:-${DB}/ghg/NCyc_MCyc_id2gene.map}"
GHG_DMND="${GHG_DMND:-}"                       # prebuilt DIAMOND db: used instead of building one from GHG_FASTA
GHG_DIAMOND_BLOCK="${GHG_DIAMOND_BLOCK:-}"     # DIAMOND -b; lower it on small machines (empty: pipeline default)
KOFAM_PROFILES="${KOFAM_PROFILES:-${DB}/kofam/profiles}"
KOFAM_KO_LIST="${KOFAM_KO_LIST:-${DB}/kofam/ko_list}"
ENV_METADATA="${ENV_METADATA:-}"               # CSV for ENV_LINK (docs/usage.md); empty: skipped

# nf-core/mag outputs used by the GHG stage (paths differ slightly between releases)
BINS_GLOB="${BINS_GLOB:-${OUT}/mag/GenomeBinning/DASTool/bins/*.fa*}"
CHECKM2_REPORT="${CHECKM2_REPORT:-}"           # empty: found under ${OUT}/mag
GTDBTK_SUMMARY="${GTDBTK_SUMMARY:-}"           # comma-separated; empty: found under ${OUT}/mag
# ========================================================

# ---- preset lookup ----
PRESET_ROW=$(awk -F, -v p="${PRESET}" 'NR>1 && $1==p' "${PIPE_DIR}/config/presets.csv")
[[ -n "${PRESET_ROW}" ]] || { echo "Unknown PRESET '${PRESET}'; see config/presets.csv"; exit 1; }
SEMIBIN_ENV=$(cut -d, -f2 <<< "${PRESET_ROW}")
DEFAULT_HOST=$(cut -d, -f3 <<< "${PRESET_ROW}")
echo "Preset ${PRESET}: SemiBin2 model '${SEMIBIN_ENV}', default host '${DEFAULT_HOST}'"

export NXF_OPTS='-Xms1g -Xmx4g'
mkdir -p "${RUN_DIR}"/{preprocess,taxprofiler,mag,ghg}
chmod +x "${PIPE_DIR}"/bin/*.py

run_validate() {
    cd "${RUN_DIR}/preprocess"
    nextflow run "${PIPE_DIR}/main.nf" -profile "${ADDON_PROFILE}" \
        --stage validate --input "${SAMPLESHEET}" --hosts "${HOSTS}" \
        --default_host "${DEFAULT_HOST}" --outdir "${OUT}"
}

run_preprocess() {
    cd "${RUN_DIR}/preprocess"
    nextflow run "${PIPE_DIR}/main.nf" -profile "${ADDON_PROFILE}" -resume \
        --stage preprocess \
        --input "${SAMPLESHEET}" \
        --hosts "${HOSTS}" \
        --default_host "${DEFAULT_HOST}" \
        --outdir "${OUT}"
}

run_taxprofiler() {
    cd "${RUN_DIR}/taxprofiler"
    nextflow run nf-core/taxprofiler -r "${TAXPROFILER_VERSION}" -profile "${NFCORE_PROFILE}" -resume \
        --input "${OUT}/samplesheets/taxprofiler_samplesheet.csv" \
        --databases "${PIPE_DIR}/config/taxprofiler_databases.csv" \
        --outdir "${OUT}/taxprofiler" \
        --run_kraken2 \
        --run_krona \
        --run_profile_standardisation
}

run_mag() {
    cd "${RUN_DIR}/mag"
    nextflow run nf-core/mag -r "${MAG_VERSION}" -profile "${NFCORE_PROFILE}" -resume \
        -params-file "${PIPE_DIR}/config/mag_params.yaml" \
        --input "${OUT}/samplesheets/mag_samplesheet.csv" \
        --semibin_environment "${SEMIBIN_ENV}" \
        --outdir "${OUT}/mag"
}

find_one() {   # first file under a directory matching a name pattern, or nothing
    [[ -d "$1" ]] && find "$1" -iname "$2" | sort | head -n 1 || true
}

run_ghg() {   # $1 = mags (read level + MAG level) | reads (read level only)
    local level="$1" args
    args=(--stage ghg
          --input "${OUT}/samplesheets/mag_samplesheet.csv"
          --read_stats "${OUT}/preprocess/read_retention.tsv"
          --ghg_id2gene "${GHG_ID2GENE}"
          --outdir "${OUT}")
    if [[ -n "${GHG_DMND}" ]]; then args+=(--ghg_dmnd "${GHG_DMND}"); else args+=(--ghg_fasta "${GHG_FASTA}"); fi
    [[ -z "${GHG_DIAMOND_BLOCK}" ]] || args+=(--ghg_diamond_block "${GHG_DIAMOND_BLOCK}")
    [[ -z "${ENV_METADATA}" ]] || args+=(--env_metadata "${ENV_METADATA}")

    if [[ "${level}" == mags ]]; then
        local checkm2="${CHECKM2_REPORT}" gtdb="${GTDBTK_SUMMARY}" f found=()
        if ! compgen -G "${BINS_GLOB}" > /dev/null; then
            echo "No bins match BINS_GLOB=${BINS_GLOB}"
            echo "Find yours with: find ${OUT}/mag/GenomeBinning -name '*.fa*' | head"
            echo "Without MAGs, run the read level only: $0 ghg-reads"
            exit 1
        fi
        [[ -n "${checkm2}" ]] || checkm2=$(find_one "${OUT}/mag" "*checkm2*summary*.tsv")
        [[ -n "${checkm2}" ]] || { echo "CheckM2 summary not found under ${OUT}/mag (set CHECKM2_REPORT)"; exit 1; }
        if [[ -z "${gtdb}" ]]; then   # nf-core/mag writes one merged summary; GTDB-Tk alone writes one per domain
            gtdb=$(find_one "${OUT}/mag" "gtdbtk_summary*.tsv")
            if [[ -z "${gtdb}" ]]; then
                for f in gtdbtk.bac120.summary.tsv gtdbtk.ar53.summary.tsv; do
                    f=$(find_one "${OUT}/mag" "${f}")
                    if [[ -n "${f}" ]]; then found+=("${f}"); fi
                done
                gtdb=$(IFS=,; echo "${found[*]}")
            fi
        fi
        echo "Bins:    ${BINS_GLOB}"
        echo "CheckM2: ${checkm2}"
        echo "GTDB-Tk: ${gtdb:-not found (taxonomy columns will be skipped)}"
        args+=(--bins "${BINS_GLOB}" --checkm2_report "${checkm2}"
               --kofam_profiles "${KOFAM_PROFILES}" --kofam_ko_list "${KOFAM_KO_LIST}")
        [[ -z "${gtdb}" ]] || args+=(--gtdbtk_summary "${gtdb}")
    fi

    cd "${RUN_DIR}/ghg"
    nextflow run "${PIPE_DIR}/main.nf" -profile "${ADDON_PROFILE}" -resume "${args[@]}"
}

check_ghg_files() {   # for 'all': stop now, not after days of assembly, if a file of the last stage is missing
    local f missing=0 files=("${GHG_DMND:-${GHG_FASTA}}" "${GHG_ID2GENE}" "${KOFAM_PROFILES}" "${KOFAM_KO_LIST}")
    if [[ -n "${ENV_METADATA}" ]]; then files+=("${ENV_METADATA}"); fi
    for f in "${files[@]}"; do [[ -e "${f}" ]] || { echo "Not found: ${f}"; missing=1; }; done
    [[ "${missing}" == 0 ]] || { echo "Set DB (now ${DB}) or the single paths at the top of $0; databases: docs/usage.md section 3"; exit 1; }
}

case "${STAGE}" in
    validate)    run_validate ;;
    preprocess)  run_preprocess ;;
    taxprofiler) run_taxprofiler ;;
    mag)         run_mag ;;
    ghg)         run_ghg mags ;;
    ghg-reads)   run_ghg reads ;;
    all)         check_ghg_files; run_validate; run_preprocess; run_taxprofiler; run_mag; run_ghg mags ;;
    *) echo "Usage: $0 [all|validate|preprocess|taxprofiler|mag|ghg|ghg-reads]"; exit 1 ;;
esac
