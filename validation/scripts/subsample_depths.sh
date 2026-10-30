#!/usr/bin/env bash
# Depth curves (Experiment 1): subsample one FASTQ to several depths x seeds with rasusa.
# Usage: ./subsample_depths.sh <reads.fastq.gz> <outdir> [depths_gb="0.5 1 2 3 4 5 10"] [n_seeds=10]
set -euo pipefail
IN="${1:?reads}"; OUT="${2:?outdir}"
DEPTHS="${3:-0.5 1 2 3 4 5 10}"; SEEDS="${4:-10}"
name=$(basename "${IN}"); name="${name%%.f*q*}"
mkdir -p "${OUT}"
for d in ${DEPTHS}; do
    bases=$(python3 -c "print(int(float('${d}')*1e9))")
    for s in $(seq 1 "${SEEDS}"); do
        out="${OUT}/${name}_${d}Gb_s${s}.fastq.gz"
        [[ -s "${out}" ]] && continue
        rasusa reads --bases "${bases}" --seed "${s}" -o "${out}" "${IN}"
    done
done
echo "Subsamples in ${OUT}. Build a samplesheet from them for the preprocess stage."
