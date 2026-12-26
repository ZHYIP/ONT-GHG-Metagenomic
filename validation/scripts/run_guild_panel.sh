#!/usr/bin/env bash
# Guild calls (methanogen, ANME, alkane oxidiser) on the add-on panel, one command from accessions to table.
#
# usage: run_guild_panel.sh <workdir> <NCyc_100.faa> <MCycDB_2021.faa> <NCyc id2gene.map> <MCycDB id2gene.map> <kofam profiles dir> <kofam ko_list> [cpus]
# Needs on PATH what run_benchmark_panel.sh needs; PYRODIGAL_PY = a python with pyrodigal. Steps are skipped when their output exists.
# Rules, fixed before any read was simulated: validation/guilds/README.md, sections 5, 5a and 5b. Search and counting settings are the pipeline's.
set -euo pipefail
W="$(mkdir -p "${1:?workdir}" && cd "$1" && pwd)"; NCYC="${2:?NCyc faa}"; MCYC="${3:?MCycDB faa}"; NMAP="${4:?NCyc id2gene}"; MMAP="${5:?MCycDB id2gene}"
KPROF="${6:?kofam profiles}"; KLIST="${7:?ko_list}"; CPUS="${8:-4}"
ROOT="$(cd "$(dirname "$0")/../.." && pwd)"; V="$ROOT/validation/scripts"; G="$ROOT/validation/guilds"; N=anme_v1; B="${DIAMOND_BLOCK:-0.5}"
cd "$W"; mkdir -p truth hits db out
[[ -s panel/reads.fastq.gz ]] || "${PYRODIGAL_PY:-python3}" "$V/build_sim_panel.py" --panel "$ROOT/validation/panels/$N.tsv" --kofam-profiles "$KPROF" \
    --ko-list "$KLIST" --out-dir panel --depth 5 --seed 1 --threads "$CPUS"
[[ -s clean.fastq.gz ]] || { gzip -cd panel/reads.fastq.gz | chopper -q 10 -l 1000 --headcrop 0 -t "$CPUS" | gzip -1 > clean.tmp && mv clean.tmp clean.fastq.gz; }
python3 "$V/make_read_truth.py" --mode badread --input clean.fastq.gz --reference panel/refs.fasta --genes "$G/anme_genes_v1.tsv" \
    --sample "$N" --origins truth/reads.paf --out truth/truth.tsv

cat "$NMAP" "$MMAP" > db/id2gene.map
[[ -s db/both.dmnd ]] || { cat "$NCYC" "$MCYC" > db/both.faa; diamond makedb --in db/both.faa --db db/both --threads "$CPUS" --quiet; rm db/both.faa; }
[[ -e hits/$N.ghg_hits.tsv ]] || { : > hits/a.tmp      # one search per strand, as in the pipeline
  for strand in plus minus; do
    diamond blastx -q clean.fastq.gz -d db/both.dmnd -o hits/s.tmp --strand $strand --long-reads --max-hsps 0 --evalue 1e-10 --id 50 \
        --subject-cover 50 -b "$B" -c 4 --outfmt 6 qseqid sseqid pident length qstart qend sstart send evalue bitscore slen --threads "$CPUS" --quiet
    cat hits/s.tmp >> hits/a.tmp
  done
  rm hits/s.tmp; mv hits/a.tmp "hits/$N.ghg_hits.tsv"; }
python3 "$ROOT/bin/ghg_foldback.py" --hits "hits/$N.ghg_hits.tsv" --reads clean.fastq.gz --sample "$N" --out "hits/$N.foldback.tsv" --threads "$CPUS"
seqkit stats -T clean.fastq.gz | awk -v s="$N" 'BEGIN{print "sample\tnum_seqs\tsum_len"} NR==2{print s"\t"$4"\t"$5}' > read_stats.tsv
python3 "$ROOT/bin/ghg_read_counts.py" --hits "hits/$N.ghg_hits.tsv" --id2gene db/id2gene.map --read-stats read_stats.tsv --foldback "hits/$N.foldback.tsv" \
    --gene-lengths "$ROOT/assets/ghg_gene_lengths.tsv" --aliases "$ROOT/assets/ghg_gene_aliases.tsv" --relabel "$ROOT/assets/ghg_db_relabel.tsv" \
    --per-read-out "out/$N.calls.tsv.gz" --out-prefix "out/$N"

python3 "$ROOT/bin/ghg_read_guilds.py" segments --calls "out/$N.calls.tsv.gz" --reads clean.fastq.gz --sample "$N" --out "out/$N.seg.fna"
diamond makedb --in "$ROOT/assets/ghg_guild_refs.faa" -d db/guild_refs --quiet
diamond blastx -q "out/$N.seg.fna" -d db/guild_refs -F 15 --very-sensitive -k0 -e 1e-5 --max-hsps 1 --outfmt 6 qseqid sseqid pident length bitscore \
    --threads "$CPUS" --quiet -o "out/$N.guild_hits.tsv"
python3 "$ROOT/bin/ghg_read_guilds.py" call --calls "out/$N.calls.tsv.gz" --hits "out/$N.guild_hits.tsv" --refs "$ROOT/assets/ghg_guild_refs.tsv" --margin 0.19 \
    --leave-out "$G/anme_panel_v1.tsv" --out-prefix "out/$N.guild"
python3 "$V/score_guilds.py" --calls "out/$N.guild_calls.tsv.gz" --truth truth/truth.tsv --panel "$G/anme_panel_v1.tsv" --out "out/$N.guild_score.tsv"
