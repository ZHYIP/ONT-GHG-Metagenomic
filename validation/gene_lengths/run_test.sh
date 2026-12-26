#!/usr/bin/env bash
# Length rule for the genes outside the seven target genes. Rules: README.md. Needs the machine of setup_machine.sh (source its activate.sh first).
# usage: run_test.sh <workdir> families <profiles.tar.gz> <ko_list> <ghg_markers.faa>
#        run_test.sh <workdir> prep <sample> <hits.tsv> <foldback.tsv> <reads.paf> <refs.coords.tsv> <refs.faa>
#        run_test.sh <workdir> truth <profiles.tar.gz>          after prep of all samples: genes of the samples' genomes
#        run_test.sh <workdir> lengths <profiles.tar.gz> <ghg_markers.faa>     after prep of all samples: usual lengths from complete genomes of other species
#        run_test.sh <workdir> score <outdir> <sample> ...      counts without and with final_gene_lengths.tsv, then compares
# Hits are those of validation/strands (arm strands) and of run_benchmark_d6331.sh: the pipeline's search, each strand by itself.
set -euo pipefail
W="$(mkdir -p "$1" && cd "$1" && pwd)"; PART="$2"; shift 2
H="$(cd "$(dirname "$0")" && pwd)"; R="$(cd "$H/../.." && pwd)"; A="$R/assets"; B="$H/build_lengths.py"
count() {  # <sample> <arm> <length table>
  python3 "$R/bin/ghg_read_counts.py" --hits "$W/$1/$1.ghg_hits.tsv" --id2gene "$GHG_ID2GENE" --read-stats "$W/$1/read_stats.tsv" --max-overlap 0.5 \
    --gene-lengths "$3" --min-gene-frac 0.5 --aliases "$A/ghg_gene_aliases.tsv" --relabel "$A/ghg_db_relabel.tsv" --foldback "$W/$1/$1.foldback.tsv" \
    --per-read-out "$W/$1/$2.calls.tsv.gz" --out-prefix "$W/$1/$2" > /dev/null; }
case "$PART" in
families)
  ln -sf "$(realpath "$2")" "$W/ko_list"; cut -f1,2 "$GHG_ID2GENE" > "$W/labels.tsv"
  python3 "$B" sample "$3" "$GHG_ID2GENE" "$W/sample.faa"
  [[ -s "$W/prokaryote.txt" ]] || { tar -xzOf "$1" profiles/prokaryote.hal | sed 's/\.hmm$//' > "$W/p.tmp"; mv "$W/p.tmp" "$W/prokaryote.txt"; }
  [[ -s "$W/sample.tbl" ]] || python3 "$B" search "$1" "$W/sample.faa" "$W/sample.tbl" "$W/prokaryote.txt"
  python3 "$B" assign "$W/sample.tbl" "$W/ko_list" "$W/sample.faa" "$W" ;;
prep)
  mkdir -p "$W/$1"; cd "$W/$1"; ln -sf "$(realpath "$2")" "$1.ghg_hits.tsv"; ln -sf "$(realpath "$3")" "$1.foldback.tsv"; ln -sf "$(realpath "$4")" reads.paf
  ln -sf "$(realpath "$5")" refs.coords.tsv; sed "s/^>/>$1~/" "$6" > refs.faa
  printf 'sample\tnum_seqs\tsum_len\n%s\t1\t1000000000\n' "$1" > read_stats.tsv ;;      # per-Gb values are not used here
truth)
  cat "$W"/*/refs.faa > "$W/refs.faa"; python3 "$B" search "$1" "$W/refs.faa" "$W/refs.tbl" "$W/kos.txt" ;;
lengths)
  [[ -s "$W/complete.faa" ]] || python3 "$B" genomes "$W/complete.faa" "$W"/*/refs.coords.tsv
  [[ -s "$W/complete.tbl" ]] || python3 "$B" search "$1" "$W/complete.faa" "$W/complete.tbl" "$W/kos.txt"
  python3 "$B" lengths "$W/complete.tbl" "$W/ko_list" "$W/complete.faa" "$2" "$GHG_ID2GENE" "$W" ;;
score)
  O="$1"; shift
  # arm now: the lengths set by hand alone, as the pipeline counted before it adopted the rule
  { printf 'gene\taa_length\n'; awk -F'\t' '$3 == "hand"{print $1 "\t" $2}' "$A/ghg_gene_lengths.tsv"; } > "$W/hand_gene_lengths.tsv"
  { cat "$W/hand_gene_lengths.tsv"; awk -F'\t' 'NR==FNR{have[$1]; next} FNR>1 && !($1 in have){print $1 "\t" $2}' "$W/hand_gene_lengths.tsv" "$O/lengths.tsv"; } > "$W/final_gene_lengths.tsv"
  for s in "$@"; do count "$s" now "$W/hand_gene_lengths.tsv" & count "$s" rule "$W/final_gene_lengths.tsv" & wait; done
  python3 "$H/judge_copies.py" "$W" "$O" "$@" ;;
esac
