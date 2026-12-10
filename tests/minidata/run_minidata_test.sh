#!/usr/bin/env bash
# Real end-to-end test (no stubs) of validate -> preprocess -> ghg read level on a tiny
# dataset with exactly known answers. Needs on PATH: nextflow, chopper, seqkit, pigz,
# minimap2, samtools, diamond, python3 with pandas + pyyaml.
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/../.." && pwd)"
T="$(mktemp -d)"; trap 'rm -rf "$T"' EXIT
CPUS=2
cat > "$T/mini.config" <<CFG
executor { name = 'local'; cpus = 4; memory = '8 GB' }
process.resourceLimits = [cpus: ${CPUS}, memory: 2.GB, time: 1.h]
CFG
cd "$T"
python3 "$ROOT/tests/minidata/make_minidata.py" "$T/data" > /dev/null
NF=(nextflow run "$ROOT/main.nf" -c "$T/mini.config" -work-dir "$T/work")

"${NF[@]}" --stage preprocess --input data/samplesheet.csv --hosts data/hosts.csv \
    --outdir "$T/results"
"${NF[@]}" --stage ghg --input results/samplesheets/mag_samplesheet.csv \
    --read_stats results/preprocess/read_retention.tsv \
    --ghg_fasta data/ghg.faa --ghg_id2gene data/id2gene.map --ghg_gene_lengths data/gene_lengths.tsv \
    --ghg_diamond_block 0.4 --ghg_diamond_chunks 1 \
    --outdir "$T/results"

python3 "$ROOT/tests/check_contracts.py" "$T/results" --only preprocess samplesheets ghg/ghg_reads ghg/foldback \
    --samples S1,S2
python3 "$ROOT/tests/minidata/check_minidata.py" "$T/results" data/expected.json "$T/work" "$CPUS"
