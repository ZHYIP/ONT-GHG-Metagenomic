#!/usr/bin/env bash
# Whole-sample test of `--max-hsps 0`. Rules: README.md. Needs the machine of setup_machine.sh (source its activate.sh first).
# usage: run_test.sh <workdir> prep <sample> | search <sample> | score     sample: kofam_truth_v1, msa1002, d6322
# Finished steps are skipped. One search at a time.
set -euo pipefail
W="$(mkdir -p "$1" && cd "$1" && pwd)"; PART="$2"; N="${3:-}"
H="$(cd "$(dirname "$0")" && pwd)"; R="$(cd "$H/../.." && pwd)"; S="$R/validation/scripts"; V="$R/validation"
clean() { chopper -q 10 -l 1000 --headcrop 0 -t 4 | gzip -1 > clean.tmp && mv clean.tmp clean.fastq.gz; }
case "$PART" in
prep)
  mkdir -p "$W/$N"/{reads,refs,truth}; cd "$W/$N"
  if [[ "$N" == kofam_truth_v1 ]]; then
    [[ -s panel/reads.fastq.gz ]] || "$PYRODIGAL_PY" "$S/build_sim_panel.py" --panel "$V/panels/$N.tsv" --kofam-profiles "$KOFAM_PROFILES" \
      --ko-list "$KOFAM_KO_LIST" --out-dir panel --depth 5 --seed 1 --threads 4
    [[ -s clean.fastq.gz ]] || gzip -cd panel/reads.fastq.gz | clean
    python3 "$S/make_read_truth.py" --mode badread --input clean.fastq.gz --reference panel/refs.fasta --genes panel/genes.tsv \
      --sample "$N" --origins truth/reads.paf --out truth/truth.tsv
    exit 0
  fi
  case "$N" in msa1002) RUN=SRR25508146; D=atcc_msa1002_1003 ;; d6322) RUN=SRR24893244; D=zymo_hmw_d6322 ;; *) exit 1 ;; esac
  bash "$S/run_public_mock.sh" "$N" "$W/$N" "$GHG_DMND" "$GHG_ID2GENE" "$KOFAM_PROFILES" "$KOFAM_KO_LIST" 4
  cmp truth/genes.tsv "$V/mocks/$D/genes_$N.tsv"
  [[ -s reads/first.fastq.gz ]] || python3 "$H/first_reads.py" "$RUN" 600000000 reads/first.fastq.gz
  [[ -s clean.fastq.gz ]] || gzip -cd reads/first.fastq.gz | clean
  [[ -s truth/reads.paf ]] || { minimap2 -c -x map-ont --secondary=no -t 4 refs/all.fasta clean.fastq.gz > truth/p.tmp 2> truth/minimap2.log; mv truth/p.tmp truth/reads.paf; }
  [[ -s truth/truth.tsv ]] || python3 "$S/make_read_truth.py" --mode paf --input truth/reads.paf --genes truth/genes.tsv \
    --sample "$N" --min-mapq 20 --out truth/truth.tsv ;;
search)
  cd "$W/$N"; order=(default hsps0); [[ "$N" != msa1002 ]] || order=(hsps0 default)
  for a in "${order[@]}"; do
    mkdir -p "$a"; X=(); [[ $a == default ]] || X=(--max-hsps 0)
    [[ -s "$a/$N.ghg_hits.tsv" ]] || {
      python3 "$H/timed.py" "$a/time.tsv" diamond blastx -q clean.fastq.gz -d "$GHG_DMND" -o "$a/h.tmp" --long-reads --evalue 1e-10 --id 50 --subject-cover 50 \
        -b 0.5 -c 4 --outfmt 6 qseqid sseqid pident length qstart qend sstart send evalue bitscore slen --threads 4 --quiet "${X[@]}"
      mv "$a/h.tmp" "$a/$N.ghg_hits.tsv"; }
    [[ -s "$a/$N.foldback.tsv" ]] || { python3 "$H/timed.py" "$a/time_foldback.tsv" python3 "$R/bin/ghg_foldback.py" --hits "$a/$N.ghg_hits.tsv" \
        --reads clean.fastq.gz --sample "$N" --out "$a/f.tmp" --threads 4; mv "$a/f.tmp" "$a/$N.foldback.tsv"; }
    printf 'sample\tnum_seqs\tsum_len\n%s\t1\t1000000000\n' "$N" > "$a/read_stats.tsv"      # per-Gb values are not used here
    A="$R/assets"; python3 "$R/bin/ghg_read_counts.py" --hits "$a/$N.ghg_hits.tsv" --id2gene "$GHG_ID2GENE" --read-stats "$a/read_stats.tsv" --max-overlap 0.5 \
      --gene-lengths "$A/ghg_gene_lengths.tsv" --min-gene-frac 0.5 --aliases "$A/ghg_gene_aliases.tsv" --relabel "$A/ghg_db_relabel.tsv" \
      --foldback "$a/$N.foldback.tsv" --per-read-out "$a/calls.tsv.gz" --out-prefix "$a/x" > /dev/null
  done ;;
score) python3 "$H/compare.py" "$W" "$V/acceptance_criteria.yaml" "$H" ;;
esac
