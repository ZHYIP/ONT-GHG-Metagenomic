#!/usr/bin/env bash
# Whole-sample test of a read search on each strand by itself. Rules: README.md. Needs the machine of setup_machine.sh (source its activate.sh first).
# usage: run_test.sh <workdir> prep <sample> | search <sample> | score     sample: inverted_pairs_v1, kofam_truth_v1, msa1002, d6322
# inverted_pairs_v1 needs the prepared kofam_truth_v1. Finished steps are skipped. One search at a time.
set -euo pipefail
W="$(mkdir -p "$1" && cd "$1" && pwd)"; PART="$2"; N="${3:-}"
H="$(cd "$(dirname "$0")" && pwd)"; R="$(cd "$H/../.." && pwd)"; S="$R/validation/scripts"
case "$PART" in
prep)
  [[ "$N" == inverted_pairs_v1 ]] || { bash "$H/../max_hsps/run_test.sh" "$W" prep "$N"; exit 0; }
  P="$W/kofam_truth_v1/panel"; mkdir -p "$W/$N/truth"; cd "$W/$N"
  [[ -s refs.fasta ]] || python3 "$H/make_pairs.py" "$P/refs.fasta" "$P/genes.tsv" . | tee made.txt
  [[ -s reads.fastq.gz ]] || { badread simulate --reference refs.fasta --quantity 10x --seed 1 --error_model nanopore2023 --qscore_model nanopore2023 \
      --identity 98,99.9,2 --length 8000,7000 2> badread.log | gzip -1 > r.tmp && mv r.tmp reads.fastq.gz; }
  [[ -s clean.fastq.gz ]] || { gzip -cd reads.fastq.gz | chopper -q 10 -l 1000 --headcrop 0 -t 4 | gzip -1 > clean.tmp && mv clean.tmp clean.fastq.gz; }
  python3 "$S/make_read_truth.py" --mode badread --input clean.fastq.gz --reference refs.fasta --genes genes.tsv --sample "$N" --origins truth/reads.paf --out truth/truth.tsv ;;
search)
  cd "$W/$N"; order=(pipeline strands); case "$N" in msa1002|inverted_pairs_v1) order=(strands pipeline) ;; esac
  for a in "${order[@]}"; do
    mkdir -p "$a"; parts=(both); [[ $a == pipeline ]] || parts=(plus minus)
    for p in "${parts[@]}"; do
      [[ -e "$a/$p.tsv" ]] || {
        python3 "$H/../max_hsps/timed.py" "$a/time_$p.tsv" diamond blastx -q clean.fastq.gz -d "$GHG_DMND" -o "$a/h.tmp" --strand "$p" --long-reads --max-hsps 0 \
          --evalue 1e-10 --id 50 --subject-cover 50 -b 0.5 -c 4 --outfmt 6 qseqid sseqid pident length qstart qend sstart send evalue bitscore slen --threads 4 --quiet
        mv "$a/h.tmp" "$a/$p.tsv"; }
    done
    (cd "$a"; cat "${parts[@]/%/.tsv}" > "$N.ghg_hits.tsv")
    [[ -s "$a/$N.foldback.tsv" ]] || { python3 "$H/../max_hsps/timed.py" "$a/time_foldback.tsv" python3 "$R/bin/ghg_foldback.py" --hits "$a/$N.ghg_hits.tsv" \
        --reads clean.fastq.gz --sample "$N" --out "$a/f.tmp" --threads 4; mv "$a/f.tmp" "$a/$N.foldback.tsv"; }
    printf 'sample\tnum_seqs\tsum_len\n%s\t1\t1000000000\n' "$N" > "$a/read_stats.tsv"      # per-Gb values are not used here
    A="$R/assets"; python3 "$R/bin/ghg_read_counts.py" --hits "$a/$N.ghg_hits.tsv" --id2gene "$GHG_ID2GENE" --read-stats "$a/read_stats.tsv" --max-overlap 0.5 \
      --gene-lengths "$A/ghg_gene_lengths.tsv" --min-gene-frac 0.5 --aliases "$A/ghg_gene_aliases.tsv" --relabel "$A/ghg_db_relabel.tsv" \
      --foldback "$a/$N.foldback.tsv" --per-read-out "$a/calls.tsv.gz" --out-prefix "$a/x" > /dev/null
  done ;;
score) python3 "$H/compare.py" "$W" "$R/validation/acceptance_criteria.yaml" "$H" ;;
esac
