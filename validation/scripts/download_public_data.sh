#!/usr/bin/env bash
# Download public validation data.
# Usage: ./download_public_data.sh <outdir> [mock|digester|soil|sludge|all]
set -euo pipefail
OUT="${1:?usage: $0 <outdir> [mock|digester|soil|sludge|all]}"
WHAT="${2:-mock}"
ENA="https://www.ebi.ac.uk/ena/portal/api/filereport"
mkdir -p "${OUT}"

ena_fastq() {   # $1 = run or project accession
    curl -fsSL "${ENA}?accession=$1&result=read_run&fields=run_accession,instrument_platform,instrument_model,base_count,fastq_ftp&format=tsv"
}

if [[ "${WHAT}" == mock || "${WHAT}" == all ]]; then
    mkdir -p "${OUT}/d6331"
    echo "== ZymoBIOMICS D6331 mock, R10.4.1 (ERR15316007)"
    ena_fastq ERR15316007 | tee "${OUT}/d6331/ena_report.tsv"
    tail -n +2 "${OUT}/d6331/ena_report.tsv" | cut -f5 | tr ';' '\n' | while read -r url; do
        [[ -n "${url}" ]] && wget -nc -P "${OUT}/d6331" "ftp://${url}"
    done
    echo "== D6331 reference genomes"
    wget -nc -P "${OUT}/d6331" https://s3.amazonaws.com/zymo-files/BioPool/D6331.refseq.zip
    (cd "${OUT}/d6331" && unzip -n -q D6331.refseq.zip)
fi

if [[ "${WHAT}" == digester || "${WHAT}" == all ]]; then
    mkdir -p "${OUT}/prjeb48021"
    echo "== Anaerobic digester PRJEB48021 (run list; ONT runs only are downloaded)"
    ena_fastq PRJEB48021 | tee "${OUT}/prjeb48021/ena_report.tsv"
    echo "Pick the R10.4.1 runs from ena_report.tsv (instrument_model/base_count),"
    echo "then: wget -nc -P ${OUT}/prjeb48021 ftp://<fastq_ftp>"
    echo "Published MAGs: see https://github.com/Serka-M/Digester-MultiSequencing (Figshare links)"
fi

if [[ "${WHAT}" == soil || "${WHAT}" == all ]]; then
    mkdir -p "${OUT}/soil"
    echo "== Agricultural soil, R10.4.1 (ERR15289757, ~400 Gb: subsample after download)"
    ena_fastq ERR15289757 | tee "${OUT}/soil/ena_report.tsv"
    echo "Large download. Fetch with: wget -nc -P ${OUT}/soil ftp://<fastq_ftp>"
    echo "Then: validation/scripts/subsample_depths.sh <reads> ${OUT}/soil/subsamples"
fi

if [[ "${WHAT}" == sludge || "${WHAT}" == all ]]; then
    mkdir -p "${OUT}/sludge"
    echo "== Activated sludge, Nanopore Q20+ (PRJNA803959)"
    ena_fastq PRJNA803959 | tee "${OUT}/sludge/ena_report.tsv"
    echo "Pick runs from ena_report.tsv, then: wget -nc -P ${OUT}/sludge ftp://<fastq_ftp>"
fi
