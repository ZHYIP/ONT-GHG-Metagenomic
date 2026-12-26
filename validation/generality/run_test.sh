#!/usr/bin/env bash
# P10: another platform (PacBio HiFi) and another gene set (sulfur cycle, SCycDB). Rules: README.md. Needs the machine of setup_machine.sh (source its activate.sh first).
# usage: run_test.sh <workdir> prep <profiles.tar.gz> <ko_list> <SCycDB.faa> <SCycDB id2gene.map>      no read is touched: genomes, truth genes, usual lengths, databases
#        run_test.sh <workdir> reads <sample>                          mock001_hifi | mock001_r9 | msa1003_hifi
#        run_test.sh <workdir> run <sample> <seven|sulfur>             the pipeline itself (main.nf), then the truth and the score
#        run_test.sh <workdir> profiler <sample>                       SCycDB's own way of counting, same reads
#        run_test.sh <workdir> labels <profiles.tar.gz> <outdir> <sample> ...     every sulfur label, without and with its length, by validation/gene_lengths/judge_copies.py;
#                                                                      then what each false call and each missed gene of the ten is (explain_calls.py)
# Environment: GHG_DMND and GHG_ID2GENE (the pipeline's database), KOFAM_PROFILES (the seven KOs), KO_LIST (for labels), PYRODIGAL_PY, NF_RESOURCES (a config that only lowers resourceLimits), CPUS (4).
set -euo pipefail
W="$(mkdir -p "$1" && cd "$1" && pwd)"; PART="$2"; shift 2
H="$(cd "$(dirname "$0")" && pwd)"; R="$(cd "$H/../.." && pwd)"; V="$R/validation/scripts"; B="$R/validation/gene_lengths/build_lengths.py"; CPUS="${CPUS:-4}"
sample() {   # name -> run, bytes, md5, share of the reads, platform, minimap2 preset, community
  case "$1" in
    mock001_hifi) echo "ERR976/003/ERR9765783/ERR9765783.fastq.gz 3982506052 02ec4bc541b4e1ec5d0f58e4a519f2cb 1 PACBIO_HIFI map-hifi mock001" ;;
    mock001_r9)   echo "ERR976/000/ERR9765780/ERR9765780.fastq.gz 3117261341 33eb90ac7437b0039180f03e7a697269 1 OXFORD_NANOPORE map-ont mock001" ;;
    msa1003_hifi) echo "SRR932/000/SRR9328980/SRR9328980_subreads.fastq.gz 16144205832 9acfc24801f0fec21350da6e8d494c1d 0.24338 PACBIO_HIFI map-hifi msa1003" ;;
    *) echo "unknown sample $1" >&2; exit 1 ;;
  esac; }
strains() { [[ "$1" == mock001 ]] && echo "$H/strains_mock001.tsv" || echo "$R/validation/mocks/atcc_msa1002_1003/strains.tsv"; }
refs_tsv() { [[ "$1" == mock001 ]] && echo "$H/refs_mock001.tsv" || echo "$R/validation/mocks/atcc_msa1002_1003/refs_msa1003.tsv"; }
column() { awk -F'\t' -v c="$1" 'NR==1{for(i=1;i<=NF;i++) if($i==c) k=i; next}{print $k}' "$2"; }
in_blocks() {   # DIAMOND on blocks of reads, each kept when done: a stopped run goes on there (validation/scripts/diamond_in_blocks.py, as for the mocks)
  [[ -z "${REAL_DIAMOND:-}" ]] || return 0
  REAL_DIAMOND="$(command -v diamond)"; mkdir -p "$W/split"; ln -sf "$V/diamond_in_blocks.py" "$W/split/diamond"
  export REAL_DIAMOND DIAMOND_BLOCKS="$W/blocks" PATH="$W/split:$PATH"; }
same() { cmp "$1" "$2" || { echo "$1 differs from the committed table" >&2; exit 1; }; }

case "$PART" in
prep)
  PROF="$(realpath "$1")"; KO="$(realpath "$2")"; FAA="$(realpath "$3")"; MAP="$(realpath "$4")"
  for c in mock001 msa1003; do
    D="$W/$c"; mkdir -p "$D"
    [[ -s "$D/refs/refs.tsv" ]] || python3 "$V/fetch_mock_refs.py" --strains "$(strains $c)" --outdir "$D/refs"
    [[ ! -s "$(refs_tsv $c)" ]] || diff <(column md5 "$(refs_tsv $c)" | sort) <(column md5 "$D/refs/refs.tsv" | sort) || { echo "$c: genomes differ from the committed ones" >&2; exit 1; }
    mapfile -t G < <(column file "$D/refs/refs.tsv" | sed "s#^#$D/refs/#"); cat "${G[@]}" > "$D/refs/all.fasta"
    [[ -s "$D/refs.coords.tsv" ]] || { "${PYRODIGAL_PY:-python3}" "$V/annotate_mock_refs.py" proteins --genomes "${G[@]}" --out "$D/refs.faa" --coords "$D/c.tmp" && mv "$D/c.tmp" "$D/refs.coords.tsv"; }
  done
  # usual length of every sulfur label (validation/gene_lengths, unchanged rule): no read, no hand, no species of the two communities
  L="$W/lengths"; mkdir -p "$L"; cd "$L"
  [[ -s sample.faa ]] || python3 "$B" sample "$FAA" "$MAP" sample.faa
  [[ -s prokaryote.txt ]] || { tar -xzOf "$PROF" profiles/prokaryote.hal | sed 's/\.hmm$//' > p.tmp; mv p.tmp prokaryote.txt; }
  [[ -s sample.tbl ]] || python3 "$B" search "$PROF" sample.faa sample.tbl prokaryote.txt
  python3 "$B" assign sample.tbl "$KO" sample.faa .
  [[ -s complete.faa ]] || python3 "$B" genomes complete.faa "$W"/m*/refs.coords.tsv
  [[ -s complete.tbl ]] || python3 "$B" search "$PROF" complete.faa complete.tbl kos.txt
  python3 "$B" lengths complete.tbl "$KO" complete.faa "$FAA" "$MAP" .
  same all_gene_lengths.tsv "$H/sulfur_gene_lengths.tsv"
  # truth genes: KofamScan at its own thresholds
  mkdir -p "$W/profiles"; column ko "$H/sulfur_ko.tsv" | sort -u | sed 's#.*#profiles/&.hmm#' > "$W/want.txt"
  [[ -n "$(ls "$W/profiles")" ]] || tar -xzf "$PROF" -C "$W" -T "$W/want.txt"
  for c in mock001 msa1003; do
    cd "$W/$c"
    [[ -s seven.kofam.tsv ]] || exec_annotation -p "$KOFAM_PROFILES" -k "$KO" --cpu "$CPUS" --tmp-dir "$W/tmp_$c" -f detail-tsv -o seven.kofam.tsv refs.faa
    [[ -s sulfur.kofam.tsv ]] || exec_annotation -p "$W/profiles" -k "$KO" --cpu "$CPUS" --tmp-dir "$W/tmp_$c" -f detail-tsv -o sulfur.kofam.tsv refs.faa
    python3 "$V/annotate_mock_refs.py" genes --coords refs.coords.tsv --kofam seven.kofam.tsv --out genes_seven.tsv
    python3 "$V/annotate_mock_refs.py" genes --coords refs.coords.tsv --kofam sulfur.kofam.tsv --ko-gene "$H/sulfur_ko.tsv" --out genes_sulfur.tsv
    same genes_sulfur.tsv "$H/genes_${c}_sulfur.tsv"
  done
  same "$W/mock001/genes_seven.tsv" "$H/genes_mock001_seven.tsv"; same "$W/msa1003/genes_seven.tsv" "$R/validation/mocks/atcc_msa1002_1003/genes_msa1003.tsv"
  cd "$W"; ln -sf "$MAP" sulfur.id2gene.map; [[ -s sulfur.dmnd ]] || diamond makedb --in "$FAA" -d sulfur -p "$CPUS" --quiet
  echo "Ready: genomes, truth genes and lengths are the committed ones." ;;
reads)
  read -r U BYTES MD5 SHARE _ < <(sample "$1"); mkdir -p "$W/$1"
  [[ -s "$W/$1/reads.fastq.gz" ]] || python3 "$V/sample_remote_fastq.py" "https://ftp.sra.ebi.ac.uk/vol1/fastq/$U" "$BYTES" "$MD5" "$SHARE" "$W/$1/reads.fastq.gz" ;;
run)
  in_blocks
  read -r _ _ _ _ PLATFORM PRESET C < <(sample "$1"); SET="$2"; cd "$W/$1"; NF=(nextflow run "$R/main.nf" -work-dir "$W/$1/work")
  [[ -z "${NF_RESOURCES:-}" ]] || NF+=(-c "$(realpath "$NF_RESOURCES")")
  if [[ ! -s results/preprocess/read_retention.tsv ]]; then
    printf 'sample,group,fastq,host\n%s,0,%s/reads.fastq.gz,none\n' "$1" "$W/$1" > samplesheet.csv
    "${NF[@]}" --stage preprocess --input samplesheet.csv --ont_platform "$PLATFORM" --outdir "$W/$1/results"
  fi
  CLEAN="results/preprocess/clean_reads/$1.clean.fastq.gz"
  [[ -s reads.paf ]] || { minimap2 -c -x "$PRESET" --secondary=no -t "$CPUS" "$W/$C/refs/all.fasta" "$CLEAN" > paf.tmp 2> minimap2.log; mv paf.tmp reads.paf; }
  if [[ "$SET" == seven ]]; then
    DB=(--ghg_dmnd "$GHG_DMND" --ghg_id2gene "$GHG_ID2GENE"); CRIT="$R/validation/acceptance_criteria.yaml"
  else
    DB=(--ghg_dmnd "$W/sulfur.dmnd" --ghg_id2gene "$(realpath "$W/sulfur.id2gene.map")" --ghg_gene_lengths "$H/sulfur_gene_lengths.tsv" --ghg_aliases "$H/sulfur_aliases.tsv" --ghg_relabel "$H/no_relabel.tsv"); CRIT="$H/sulfur_criteria.yaml"
  fi
  [[ -e "$SET/complete" ]] || {          # the calls exist before the pipeline's last steps have run, so they do not show that it ended well
    "${NF[@]}" --stage ghg --input results/samplesheets/mag_samplesheet.csv --read_stats results/preprocess/read_retention.tsv "${DB[@]}" --ghg_diamond_block 0.5 --outdir "$W/$1/$SET"
    touch "$SET/complete"; }
  "$0" "$W" score "$1" "$SET" "$SET/ghg/ghg_reads_calls.tsv.gz" "$SET/score" "$CRIT"
  if [[ "$SET" == sulfur ]]; then         # the same hits without the length table: what the lengths do
    [[ -s sulfur/no_lengths.calls.tsv.gz ]] || python3 "$R/bin/ghg_read_counts.py" --hits sulfur/ghg/diamond_hits/*.ghg_hits.tsv --id2gene "$W/sulfur.id2gene.map" --read-stats results/preprocess/read_retention.tsv \
      --max-overlap 0.5 --aliases "$H/sulfur_aliases.tsv" --foldback sulfur/ghg/foldback/*.foldback.tsv --per-read-out sulfur/no_lengths.calls.tsv.gz --out-prefix sulfur/no_lengths
    "$0" "$W" score "$1" sulfur sulfur/no_lengths.calls.tsv.gz sulfur/score_no_lengths "$CRIT"
  fi ;;
profiler)
  in_blocks; cd "$W/$1"; mkdir -p sulfur
  [[ -s sulfur/k1.tsv ]] || { diamond blastx -k 1 -e 1e-4 -p "$CPUS" -b 0.5 -q "results/preprocess/clean_reads/$1.clean.fastq.gz" -d "$W/sulfur.dmnd" -o sulfur/k1.tmp --outfmt 6 qseqid sseqid pident length qstart qend sstart send evalue bitscore slen 2> sulfur/k1.log; mv sulfur/k1.tmp sulfur/k1.tsv; }
  python3 "$H/profiler_calls.py" "$1" sulfur/k1.tsv "$W/sulfur.id2gene.map" "$H/sulfur_aliases.tsv" sulfur/profiler.calls.tsv.gz
  "$0" "$W" score "$1" sulfur sulfur/profiler.calls.tsv.gz sulfur/score_profiler "$H/sulfur_criteria.yaml" ;;
labels)
  PROF="$(realpath "$1")"; O="$(realpath "$2")"; shift 2; L="$W/lengths"; cd "$L"; : > refs.faa; cut -f1,2 "$W/sulfur.id2gene.map" > labels.tsv; ln -sf "$KO_LIST" ko_list
  for s in "$@"; do
    read -r _ _ _ _ _ _ C < <(sample "$s"); mkdir -p "$s"; sed "s/^>/>$s~/" "$W/$C/refs.faa" >> refs.faa; ln -sf "$W/$C/refs.coords.tsv" "$W/$s/reads.paf" "$s/"
    ln -sf "$W/$s/sulfur/no_lengths.calls.tsv.gz" "$s/now.calls.tsv.gz"; ln -sf "$W/$s/sulfur/ghg/ghg_reads_calls.tsv.gz" "$s/rule.calls.tsv.gz"
  done
  [[ -s refs.tbl && "$(cat refs.of)" == "$*" ]] || { python3 "$B" search "$PROF" refs.faa refs.tbl kos.txt; echo "$*" > refs.of; }
  [[ -s "$1/reads.paf" ]] || { echo "families of the genomes are ready; run the samples first"; exit 0; }
  python3 "$R/validation/gene_lengths/judge_copies.py" "$L" "$O" "$@"
  for s in "$@"; do
    read -r _ _ _ _ _ _ C < <(sample "$s")
    python3 "$H/explain_calls.py" "$L" "$s" "$W/$s/sulfur/ghg/ghg_reads_calls.tsv.gz" "$W/$s/sulfur/score" "$H/genes_${C}_sulfur.tsv" "$H/sulfur_ko.tsv" "$W/sulfur.id2gene.map" "$O/$s" > "$O/$s.explain.txt"
  done ;;
score)       # <sample> <set> <calls> <outdir> <criteria>
  read -r _ _ _ _ _ _ C < <(sample "$1"); cd "$W/$1"; O="$4"; mkdir -p "$O"
  python3 "$V/make_read_truth.py" --mode paf --input reads.paf --genes "$W/$C/genes_$2.tsv" --sample "$1" --min-mapq 20 --out "$O/truth.tsv"
  python3 "$V/mock_report.py" split --paf reads.paf --refs "$W/$C/refs/all.fasta" --truth "$O/truth.tsv" --calls "$3" --outdir "$O"
  python3 "$V/score_read_level.py" --calls "$O/calls_mapped.tsv" --truth "$O/truth_all.tsv" --criteria "$5" --out "$O/score_precision.tsv" 2> /dev/null
  python3 "$V/score_read_level.py" --calls "$O/calls_lod.tsv" --truth "$O/truth_lod.tsv" --criteria "$5" --out "$O/score_recall.tsv" 2> /dev/null
  python3 "$V/mock_report.py" summary --outdir "$O" --criteria "$5" --min-copies 10 ;;
*) echo "unknown part $PART" >&2; exit 1 ;;
esac
