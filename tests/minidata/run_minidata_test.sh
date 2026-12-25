#!/usr/bin/env bash
# Real end-to-end test (no stubs) of validate -> preprocess -> ghg (read level, MAG level, ENV_LINK) on a
# tiny dataset with exactly known answers. Needs on PATH everything in tests/environment.yml: nextflow,
# chopper, seqkit, pigz, minimap2, samtools, diamond, galah, skani, prodigal, kofamscan (hmmer), coverm,
# python3 with pandas, pyyaml and mappy.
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
    --ghg_fasta data/ghg.faa --ghg_id2gene data/id2gene.map --ghg_gene_lengths data/gene_lengths.tsv --ghg_relabel data/relabel.tsv \
    --ghg_guild_refs data/guild_refs.tsv --ghg_guild_fasta data/guild_refs.faa \
    --ghg_diamond_block 0.4 --ghg_diamond_chunks 1 \
    --bins "data/mags/*.fa.gz" --checkm2_report data/checkm2.tsv --gtdbtk_summary data/gtdbtk.bac120.summary.tsv,data/gtdbtk.ar53.summary.tsv \
    --kofam_profiles data/kofam/profiles --kofam_ko_list data/kofam/ko_list --ghg_kos data/ghg_kos.tsv \
    --env_metadata data/env_metadata.csv \
    --outdir "$T/results"

python3 "$ROOT/tests/check_contracts.py" "$T/results" --samples S1,S2     # all contracts, MAG level included
python3 "$ROOT/tests/minidata/check_minidata.py" "$T/results" data/expected.json "$T/work" "$CPUS"

# The same answers from the shipped copy of the data in one run (-profile test, --stage all), as a new user starts it
nextflow run "$ROOT/main.nf" -profile "test${TEST_ENGINE:+,$TEST_ENGINE}" -work-dir "$T/work_all" --outdir "$T/results_all"
python3 "$ROOT/tests/check_contracts.py" "$T/results_all" --samples S1,S2
python3 "$ROOT/tests/minidata/check_minidata.py" "$T/results_all" "$ROOT/tests/testdata/expected.json" "$T/work_all" 2
