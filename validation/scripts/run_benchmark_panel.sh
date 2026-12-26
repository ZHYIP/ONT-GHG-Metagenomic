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
#    Scores up to pipeline commit 6948377 were made without --max-hsps 0 (validation/max_hsps/README.md),
#    those up to e63d42a with one search of both strands (validation/strands/README.md).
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
#
# Environment panels (validation/panels/env_*_v1.tsv) have their own rules: validation/panels/README.md. A panel with a depth
# column is also scored as the mocks are: recall on carriers at 3x or more, abundance, verdicts (step "above the LOD").
set -euo pipefail
PANEL="$(realpath "${1:?panel}")"; NAME="$(basename "$PANEL" .tsv)"; W="$(mkdir -p "${2:?workdir}" && cd "$2" && pwd)"
NCYC="${3:?NCyc faa}"; MCYC="${4:?MCycDB faa}"; NMAP="${5:?NCyc id2gene}"; MMAP="${6:?MCycDB id2gene}"
KPROF="${7:?kofam profiles}"; KLIST="${8:?ko_list}"; CPUS="${9:-4}"
ROOT="$(cd "$(dirname "$0")/../.." && pwd)"; S="$ROOT/validation/scripts"; B="${DIAMOND_BLOCK:-0.5}"
cd "$W"; mkdir -p truth hits db

# TRUTH_ONLY=1 stops after the references and truth genes, before any read exists
TO=(); [[ "${TRUTH_ONLY:-0}" == 1 ]] && TO=(--truth-only)
[[ -s panel/reads.fastq.gz ]] || "${PYRODIGAL_PY:-python3}" "$S/build_sim_panel.py" --panel "$PANEL" --kofam-profiles "$KPROF" \
    --ko-list "$KLIST" --out-dir panel --depth 5 --seed 1 --threads "$CPUS" "${TO[@]}"
[[ "${TRUTH_ONLY:-0}" != 1 ]] || exit 0
[[ -s clean.fastq.gz ]] || { gzip -cd panel/reads.fastq.gz | chopper -q 10 -l 1000 --headcrop 0 -t "$CPUS" | gzip -1 > clean.tmp && mv clean.tmp clean.fastq.gz; }
python3 "$S/make_read_truth.py" --mode badread --input clean.fastq.gz --reference panel/refs.fasta --genes panel/genes.tsv \
    --sample "$NAME" --origins truth/reads.paf --out truth/truth.tsv
if [[ -s "$ROOT/validation/panels/genes/$NAME.tsv" ]]; then     # the truth committed before the reads
  cmp "$ROOT/validation/panels/genes/$NAME.tsv" panel/genes.tsv || { echo "truth genes differ from the committed table" >&2; exit 1; }
fi

cat "$NMAP" "$MMAP" > db/id2gene.map
[[ -s db/both.dmnd ]] || { cat "$NCYC" "$MCYC" > db/both.faa; diamond makedb --in db/both.faa --db db/both --threads "$CPUS" --quiet; rm db/both.faa; }
[[ -s db/ncyc.dmnd ]] || diamond makedb --in "$NCYC" --db db/ncyc --threads "$CPUS" --quiet
[[ -s db/mcyc.dmnd ]] || diamond makedb --in "$MCYC" --db db/mcyc --threads "$CPUS" --quiet
F=(6 qseqid sseqid pident length qstart qend sstart send evalue bitscore slen)
[[ -e hits/$NAME.ghg_hits.tsv ]] || { : > hits/a.tmp      # one search per strand, as in the pipeline
  for strand in plus minus; do
    diamond blastx -q clean.fastq.gz -d db/both.dmnd -o hits/s.tmp --strand $strand --long-reads --max-hsps 0 --evalue 1e-10 --id 50 \
        --subject-cover 50 -b "$B" -c 4 --outfmt "${F[@]}" --threads "$CPUS" --quiet
    cat hits/s.tmp >> hits/a.tmp
  done
  rm hits/s.tmp; mv hits/a.tmp "hits/$NAME.ghg_hits.tsv"; }
for d in ncyc mcyc; do
  [[ -e hits/$NAME.${d}_k1.tsv ]] || { diamond blastx -k 1 -e 1e-4 -q clean.fastq.gz -d "db/$d.dmnd" -o hits/b.tmp \
      -b "$B" -c 4 --outfmt "${F[@]}" --threads "$CPUS" --quiet && mv hits/b.tmp "hits/$NAME.${d}_k1.tsv"; }
done
python3 "$ROOT/bin/ghg_foldback.py" --hits "hits/$NAME.ghg_hits.tsv" --reads clean.fastq.gz --sample "$NAME" --out "hits/$NAME.foldback.tsv" --threads "$CPUS"
[[ "${HITS_ONLY:-0}" != 1 ]] || exit 0      # searches are done, nothing is scored

python3 "$S/benchmark_read_level.py" --hits "hits/$NAME.ghg_hits.tsv" --profiler-hits "hits/$NAME.ncyc_k1.tsv" "hits/$NAME.mcyc_k1.tsv" \
  --id2gene db/id2gene.map --gene-lengths "$ROOT/assets/ghg_gene_lengths.tsv" --aliases "$ROOT/assets/ghg_gene_aliases.tsv" \
  --relabel "$ROOT/assets/ghg_db_relabel.tsv" --foldback "hits/$NAME.foldback.tsv" --truth truth/truth.tsv \
  --criteria "$ROOT/validation/acceptance_criteria.yaml" --out-dir benchmark
seqkit stats -T panel/reads.fastq.gz clean.fastq.gz > benchmark/reads.tsv

head -1 "$PANEL" | tr '\t' '\n' | grep -qx depth || exit 0
# above the LOD: the pipeline's own calls table, then mock_report.py with the reads' known origins in place of an alignment
mkdir -p score; C="$ROOT/validation/acceptance_criteria.yaml"
awk -v s="$NAME" 'BEGIN{print "sample\tnum_seqs\tsum_len"} NR==3{print s"\t"$4"\t"$5}' benchmark/reads.tsv > score/read_stats.tsv
(cd score && python3 "$ROOT/bin/ghg_read_counts.py" --hits "../hits/$NAME.ghg_hits.tsv" --id2gene ../db/id2gene.map --read-stats read_stats.tsv \
  --max-overlap 0.5 --gene-lengths "$ROOT/assets/ghg_gene_lengths.tsv" --min-gene-frac 0.5 --aliases "$ROOT/assets/ghg_gene_aliases.tsv" \
  --relabel "$ROOT/assets/ghg_db_relabel.tsv" --foldback "../hits/$NAME.foldback.tsv" --per-read-out calls.tsv.gz --out-prefix ghg_reads)
python3 "$S/mock_report.py" split --paf truth/reads.paf --refs panel/refs.fasta --truth truth/truth.tsv --calls score/calls.tsv.gz --outdir score
# every read has a known origin or is junk, so every call is scored (the mocks leave out calls on unaligned reads)
python3 "$S/score_read_level.py" --calls score/calls.tsv.gz --truth score/truth_all.tsv --criteria "$C" --out score/score_precision.tsv
python3 "$S/score_read_level.py" --calls score/calls.tsv.gz --truth score/truth_lod.tsv --criteria "$C" --out score/score_recall.tsv
python3 "$S/mock_report.py" summary --outdir score --criteria "$C"
SP=(); [[ -s "$ROOT/validation/panels/genes/$NAME.swissprot.tsv" ]] && SP=(--swissprot "$ROOT/validation/panels/genes/$NAME.swissprot.tsv")
python3 "$S/panel_verdicts.py" --panel "$PANEL" --genes panel/genes.tsv --origins truth/reads.paf --score-dir score --criteria "$C" "${SP[@]}" --out score/verdicts.tsv
