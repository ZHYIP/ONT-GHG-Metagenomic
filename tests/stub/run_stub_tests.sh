#!/usr/bin/env bash
# End-to-end dry run of both custom stages with stubbed tools (no databases needed).
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/../.." && pwd)"
T="$(mktemp -d)"; trap 'rm -rf "$T"' EXIT
cd "$T"
mkdir -p data bins kofam/profiles
for s in DL_1 AP_1 CP_1; do printf '@r\nACGT\n+\nIIII\n' | gzip > data/$s.fastq.gz; done
# mixed hosts: two with a host genome, one soil-like sample without
printf 'sample,group,fastq,host\nDL_1,0,%s/data/DL_1.fastq.gz,cow\nAP_1,1,%s/data/AP_1.fastq.gz,none\nCP_1,2,%s/data/CP_1.fastq.gz,\n' "$T" "$T" "$T" > ss.csv
printf '>h\nACGT\n' > host.fa
printf 'host,fasta\ncow,%s/host.fa\n' "$T" > hosts.csv
for b in M-s1.1 M-s2.4; do printf '>c\nACGT\n' | gzip > bins/$b.fa.gz; done
printf 'Name\tCompleteness\tContamination\nM-s1.1\t90\t2\nM-s2.4\t70\t3\n' > cm2.tsv
printf '>p\nMK\n' > ghg.faa; printf 'p\tmcrA\n' > id2gene.map; touch kofam/ko_list
printf 'sample,environment,CH4_flux\nDL_1,manure,1\nAP_1,manure,2\nCP_1,manure,3\n' > env.csv

nextflow run "$ROOT/main.nf" -stub-run -c "$ROOT/conf/test.config" \
    --stage preprocess --input ss.csv --hosts hosts.csv --default_host cow --outdir "$T/results"

nextflow run "$ROOT/main.nf" -stub-run -c "$ROOT/conf/test.config" \
    --stage ghg --input results/samplesheets/mag_samplesheet.csv \
    --read_stats results/preprocess/read_retention.tsv \
    --ghg_fasta ghg.faa --ghg_id2gene id2gene.map \
    --bins "$T/bins/*.fa.gz" --checkm2_report cm2.tsv \
    --kofam_profiles kofam/profiles --kofam_ko_list kofam/ko_list --env_metadata env.csv --outdir "$T/results"

for f in preprocess/read_retention.tsv pipeline_info/samplesheet.validated.csv samplesheets/mag_samplesheet.csv samplesheets/taxprofiler_samplesheet.csv \
         ghg/ghg_reads_per_Gb.tsv ghg/ghg_reads_indices.tsv ghg/ghg_reads_calls.tsv.gz ghg/ghg_reads_guilds.tsv ghg/env_associations.tsv \
         ghg/mag_ghg_genes.tsv ghg/mag_mapping_summary.tsv ghg/report.html \
         pipeline_info/run_info_preprocess.txt pipeline_info/run_info_ghg.txt; do
    [[ -e "results/$f" ]] || { echo "MISSING: $f"; exit 1; }
done
[[ $(wc -l < results/samplesheets/mag_samplesheet.csv) -eq 4 ]] || { echo "bad samplesheet"; exit 1; }
# CP_1 had an empty host -> default_host (cow); AP_1 -> none
grep -q $'AP_1\tnone\thost_removed' results/preprocess/read_retention.tsv || { echo "host 'none' not applied"; exit 1; }
grep -q $'CP_1\tcow\thost_removed'  results/preprocess/read_retention.tsv || { echo "default_host not applied"; exit 1; }
grep -q '^success: true' results/pipeline_info/run_info_ghg.txt && grep -q 'diamond=' results/pipeline_info/run_info_ghg.txt \
    || { echo "run_info_ghg.txt incomplete"; exit 1; }
echo "Stub tests passed"
