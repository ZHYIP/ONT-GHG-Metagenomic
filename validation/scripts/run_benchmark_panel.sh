#!/usr/bin/env bash
# Read-level benchmark on a simulated panel, one command from accessions to table.
#
# usage: run_benchmark_panel.sh <panel.tsv> <workdir> <NCyc_100.faa> <MCycDB_2021.faa> <NCyc id2gene.map> \
#                               <MCycDB id2gene.map> <kofam profiles dir> <kofam ko_list> [cpus]
# Needs on PATH: badread, seqkit, chopper, diamond, exec_annotation (KofamScan), python3 with pandas, pyyaml, mappy;
# PYRODIGAL_PY = a python with pyrodigal (default python3). Steps are skipped when their output exists.
#
# Rules, fixed before any panel read was scored:
#  - Panel, depth 5x of every genome, seed 1, Badread nanopore2023 at identity 98,99.9,2 (build_sim_panel.py).
#  - Truth genes from KofamScan at the KOs' own thresholds, never edited by hand after scoring. Where a method and
#    KOfam disagree, the case is listed next to the score; the score stays.
#    Known before the run: Methylomirabilis nod may be called norB by K04561 (the pipeline files it as a decoy).
#  - QC and DIAMOND settings: the pipeline's defaults (block size 0.5, memory only). Truth is taken on reads that pass QC.
#  - Every read is scored. All methods of benchmark_read_level.py are reported for every gene.
#  - Several of these species were in earlier panels, so this panel tests the methods against an independent
#    truth, not on unseen genomes.
#
# Truth corrected after the first scoring (2026-12-22, all methods and genes failed), for two faults in the truth
# itself: '-strand' reads of Badread 0.6.0 were placed on the wrong strand, and KOfam's new amoA KO (K28504) was
# missing. Checked against minimap2 placement, not against the scores; no method, threshold or read was changed.
# Added with it: the panel's cumo column (known pmoA / amoA carriers) now stops the build when KOfam's truth
# disagrees, and only the genes with acceptance criteria are scored. One known gene stays out of the truth because
# KOfam misses it (Nitrososphaera viennensis amoA, 260.0 against 273.23): correct calls of it count as false.
set -euo pipefail
PANEL="$(realpath "${1:?panel}")"; NAME="$(basename "$PANEL" .tsv)"; W="$(mkdir -p "${2:?workdir}" && cd "$2" && pwd)"
NCYC="${3:?NCyc faa}"; MCYC="${4:?MCycDB faa}"; NMAP="${5:?NCyc id2gene}"; MMAP="${6:?MCycDB id2gene}"
KPROF="${7:?kofam profiles}"; KLIST="${8:?ko_list}"; CPUS="${9:-4}"
ROOT="$(cd "$(dirname "$0")/../.." && pwd)"; S="$ROOT/validation/scripts"; B="${DIAMOND_BLOCK:-0.5}"
cd "$W"; mkdir -p truth hits db

[[ -s panel/reads.fastq.gz ]] || "${PYRODIGAL_PY:-python3}" "$S/build_sim_panel.py" --panel "$PANEL" --kofam-profiles "$KPROF" \
    --ko-list "$KLIST" --out-dir panel --depth 5 --seed 1 --threads "$CPUS"
[[ -s clean.fastq.gz ]] || { gzip -cd panel/reads.fastq.gz | chopper -q 10 -l 1000 --headcrop 0 -t "$CPUS" | gzip -1 > clean.tmp && mv clean.tmp clean.fastq.gz; }
python3 "$S/make_read_truth.py" --mode badread --input clean.fastq.gz --reference panel/refs.fasta --genes panel/genes.tsv \
    --sample "$NAME" --out truth/truth.tsv

cat "$NMAP" "$MMAP" > db/id2gene.map
[[ -s db/both.dmnd ]] || { cat "$NCYC" "$MCYC" > db/both.faa; diamond makedb --in db/both.faa --db db/both --threads "$CPUS" --quiet; rm db/both.faa; }
[[ -s db/ncyc.dmnd ]] || diamond makedb --in "$NCYC" --db db/ncyc --threads "$CPUS" --quiet
[[ -s db/mcyc.dmnd ]] || diamond makedb --in "$MCYC" --db db/mcyc --threads "$CPUS" --quiet
F=(6 qseqid sseqid pident length qstart qend sstart send evalue bitscore slen)
[[ -e hits/$NAME.ghg_hits.tsv ]] || { diamond blastx -q clean.fastq.gz -d db/both.dmnd -o hits/a.tmp --long-reads --evalue 1e-10 --id 50 \
    --subject-cover 50 -b "$B" -c 4 --outfmt "${F[@]}" --threads "$CPUS" --quiet && mv hits/a.tmp "hits/$NAME.ghg_hits.tsv"; }
for d in ncyc mcyc; do
  [[ -e hits/$NAME.${d}_k1.tsv ]] || { diamond blastx -k 1 -e 1e-4 -q clean.fastq.gz -d "db/$d.dmnd" -o hits/b.tmp \
      -b "$B" -c 4 --outfmt "${F[@]}" --threads "$CPUS" --quiet && mv hits/b.tmp "hits/$NAME.${d}_k1.tsv"; }
done
python3 "$ROOT/bin/ghg_foldback.py" --hits "hits/$NAME.ghg_hits.tsv" --reads clean.fastq.gz --sample "$NAME" --out "hits/$NAME.foldback.tsv" --threads "$CPUS"

python3 "$S/benchmark_read_level.py" --hits "hits/$NAME.ghg_hits.tsv" --profiler-hits "hits/$NAME.ncyc_k1.tsv" "hits/$NAME.mcyc_k1.tsv" \
  --id2gene db/id2gene.map --gene-lengths "$ROOT/assets/ghg_gene_lengths.tsv" --aliases "$ROOT/assets/ghg_gene_aliases.tsv" \
  --relabel "$ROOT/assets/ghg_db_relabel.tsv" --foldback "hits/$NAME.foldback.tsv" --truth truth/truth.tsv \
  --criteria "$ROOT/validation/acceptance_criteria.yaml" --out-dir benchmark
seqkit stats -T panel/reads.fastq.gz clean.fastq.gz > benchmark/reads.tsv
