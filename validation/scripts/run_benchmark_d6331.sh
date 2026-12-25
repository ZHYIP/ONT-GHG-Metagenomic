#!/usr/bin/env bash
# Read-level benchmark on real R10.4.1 reads: ZymoBIOMICS D6331 (ENA ERR15316007), one command.
#
# usage: run_benchmark_d6331.sh <workdir> <NCyc_100.faa> <MCycDB_2021.faa> <NCyc id2gene.map> <MCycDB id2gene.map> \
#                               <kofam profiles dir> <kofam ko_list> [cpus]
# Needs on PATH: curl, unzip, seqkit, chopper, minimap2, diamond, exec_annotation (KofamScan), python3 with
# pandas, pyyaml, mappy; PYRODIGAL_PY = a python with pyrodigal (default python3).
# Steps write into <workdir> and are skipped when their output exists.
#
# Rules, fixed before any read was scored:
#  - Reads: each read of the whole run kept with probability FRAC (default 0.0811, about 1 Gb), seqkit seed 1.
#  - QC and DIAMOND settings: the pipeline's defaults (block size 0.5, memory only). No host.
#    Scores up to pipeline commit 6948377 were made without --max-hsps 0 (validation/max_hsps/README.md),
#    those up to e63d42a with one search of both strands (validation/strands/README.md).
#  - Truth genes: KofamScan hits above the KO's own threshold on pyrodigal genes of Zymo's references
#    (annotate_mock_refs.py). Shares nothing with NCycDB/MCycDB. D6331 should carry no pmoA/amoA; the run
#    stops if one is found, or if the profiles lack amoA (K28504, split from K10944 in KOfam of 2026-11-30).
#  - Read truth: primary alignments with MAPQ >= 20 covering >= 50% of the gene, once per read and copy.
#  - Scored reads: a primary alignment with MAPQ >= 20, or a primary alignment to any of the five E. coli strains at
#    any MAPQ. The strains share most of their sequence, so MAPQ alone would drop their reads, and with them false
#    calls on their copper oxidases; the protocol scores them at species level. The run stops if an E. coli genome
#    carries a target gene, since truth on such reads would need its own rule.
#    Calls on all other reads are counted in benchmark_unscored.tsv.
#  - All methods of benchmark_read_level.py are reported for every gene, whichever does best.
#  - What this mock can show: norB recall and precision, and false calls of nirK, nirS, nosZ, pmoA and amoA,
#    which have no true copy here. It cannot show their recall, and mcrA has too few reads for a rate.
#  - The fold-back rule was written from this run (R37, R38), so its gain here is not independent evidence.
set -euo pipefail
W="$(mkdir -p "${1:?workdir}" && cd "$1" && pwd)"; NCYC="${2:?NCyc faa}"; MCYC="${3:?MCycDB faa}"
NMAP="${4:?NCyc id2gene}"; MMAP="${5:?MCycDB id2gene}"; KPROF="${6:?kofam profiles}"; KLIST="${7:?ko_list}"; CPUS="${8:-4}"
ROOT="$(cd "$(dirname "$0")/../.." && pwd)"; S="$ROOT/validation/scripts"; PY="${PYRODIGAL_PY:-python3}"
RUN=ERR15316007; MD5=f1b7fe59c46e8b8b936e4770e923a743; FRAC="${FRAC:-0.0811}"; B="${DIAMOND_BLOCK:-0.5}"
[[ -s "$KPROF/K28504.hmm" ]] || { echo "$KPROF has no K28504 (amoA): use KOfam of 2026-11-30 or later" >&2; exit 1; }
cd "$W"; mkdir -p reads refs/genomes truth hits db
done_() { [[ -s "$1" ]]; }

# 1. reads
FQ="reads/$RUN.fastq.gz"
if ! done_ reads/sub.fastq.gz; then
  done_ "$FQ" || curl -fSL -C - -o "$FQ" "https://ftp.sra.ebi.ac.uk/vol1/fastq/ERR153/007/$RUN/$RUN.fastq.gz"
  echo "$MD5  $FQ" | md5sum -c -
  seqkit sample -p "$FRAC" -s 1 "$FQ" -o reads/sub.tmp.fastq.gz && mv reads/sub.tmp.fastq.gz reads/sub.fastq.gz
fi
if ! done_ reads/clean.fastq.gz; then
  gzip -cd reads/sub.fastq.gz | chopper -q 10 -l 1000 --headcrop 0 -t "$CPUS" | gzip -1 > reads/clean.tmp && mv reads/clean.tmp reads/clean.fastq.gz
fi

# 2. references and truth genes
if ! done_ refs/all.fasta; then
  curl -fsSL -o refs/D6331.refseq.zip https://s3.amazonaws.com/zymo-files/BioPool/D6331.refseq.zip
  unzip -q -o -j refs/D6331.refseq.zip 'D6331.refseq/genomes/*.fasta' -d refs/genomes
  for f in refs/genomes/*.fasta; do g=$(basename "$f" .fasta); awk -v g="$g" '/^>/{print ">" g "__" substr($1,2); next}{print}' "$f"; done > refs/all.tmp
  mv refs/all.tmp refs/all.fasta; md5sum refs/genomes/*.fasta > refs/md5.txt
fi
if ! done_ truth/genes.tsv; then
  "$PY" "$S/annotate_mock_refs.py" proteins --genomes refs/genomes/*.fasta --out truth/refs.faa --coords truth/refs.coords.tsv
  exec_annotation -p "$KPROF" -k "$KLIST" --cpu "$CPUS" --tmp-dir truth/kofam_tmp -f detail-tsv -o truth/refs.kofam.tsv truth/refs.faa
  python3 "$S/annotate_mock_refs.py" genes --coords truth/refs.coords.tsv --kofam truth/refs.kofam.tsv --out truth/genes.tsv
fi
if cut -f4 truth/genes.tsv | grep -qE '^(pmoA|amoA)$'; then echo "pmoA/amoA found in D6331: check the references first" >&2; exit 1; fi
if grep -q '^Escherichia_coli_' truth/genes.tsv; then echo "target gene found in E. coli: its reads need a truth rule first" >&2; exit 1; fi
done_ truth/reads.paf || { minimap2 -c -x map-ont --secondary=no -t "$CPUS" refs/all.fasta reads/clean.fastq.gz > truth/paf.tmp && mv truth/paf.tmp truth/reads.paf; }
python3 "$S/make_read_truth.py" --mode paf --input truth/reads.paf --genes truth/genes.tsv --sample D6331 --min-mapq 20 --out truth/truth.tsv
awk -F'\t' '/tp:A:P/ && ($12>=20 || $6 ~ /^Escherichia_coli_/){print $1}' truth/reads.paf | sort -u > truth/scored_reads.txt

# 3. hits: the pipeline's DIAMOND command on both DBs, then each profiler's own command on its own DB
cat "$NMAP" "$MMAP" > db/id2gene.map
done_ db/both.dmnd || { cat "$NCYC" "$MCYC" > db/both.faa; diamond makedb --in db/both.faa --db db/both --threads "$CPUS" --quiet; rm db/both.faa; }
done_ db/ncyc.dmnd || diamond makedb --in "$NCYC" --db db/ncyc --threads "$CPUS" --quiet
done_ db/mcyc.dmnd || diamond makedb --in "$MCYC" --db db/mcyc --threads "$CPUS" --quiet
F=(6 qseqid sseqid pident length qstart qend sstart send evalue bitscore slen)
[[ -e hits/D6331.ghg_hits.tsv ]] || { : > hits/a.tmp      # one search per strand, as in the pipeline
  for strand in plus minus; do
    diamond blastx -q reads/clean.fastq.gz -d db/both.dmnd -o hits/s.tmp --strand $strand --long-reads --max-hsps 0 --evalue 1e-10 --id 50 \
        --subject-cover 50 -b "$B" -c 4 --outfmt "${F[@]}" --threads "$CPUS" --quiet
    cat hits/s.tmp >> hits/a.tmp
  done
  rm hits/s.tmp; mv hits/a.tmp hits/D6331.ghg_hits.tsv; }
for d in ncyc mcyc; do
  [[ -e hits/D6331.${d}_k1.tsv ]] || { diamond blastx -k 1 -e 1e-4 -q reads/clean.fastq.gz -d "db/$d.dmnd" -o hits/b.tmp \
      -b "$B" -c 4 --outfmt "${F[@]}" --threads "$CPUS" --quiet && mv hits/b.tmp "hits/D6331.${d}_k1.tsv"; }
done
python3 "$ROOT/bin/ghg_foldback.py" --hits hits/D6331.ghg_hits.tsv --reads reads/clean.fastq.gz --sample D6331 --out hits/D6331.foldback.tsv --threads "$CPUS"

# 4. score
python3 "$S/benchmark_read_level.py" --hits hits/D6331.ghg_hits.tsv --profiler-hits hits/D6331.ncyc_k1.tsv hits/D6331.mcyc_k1.tsv \
  --id2gene db/id2gene.map --gene-lengths "$ROOT/assets/ghg_gene_lengths.tsv" --aliases "$ROOT/assets/ghg_gene_aliases.tsv" \
  --relabel "$ROOT/assets/ghg_db_relabel.tsv" --foldback hits/D6331.foldback.tsv --truth truth/truth.tsv \
  --scored-reads truth/scored_reads.txt --criteria "$ROOT/validation/acceptance_criteria.yaml" --out-dir benchmark
seqkit stats -T reads/sub.fastq.gz reads/clean.fastq.gz > benchmark/reads.tsv
echo "scored reads: $(wc -l < truth/scored_reads.txt)"
