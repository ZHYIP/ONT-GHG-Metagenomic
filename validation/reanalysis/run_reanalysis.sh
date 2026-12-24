#!/usr/bin/env bash
# Search reads of published studies as NCycProfiler.PL and MCycDB_FunctionProfiler.PL do, then count with both label sets.
# Rules: README.md. Nothing here may change once the first read is searched.
#
# usage: run_reanalysis.sh <workdir> <part> [cpus]
#   setup         DIAMOND databases, list of entries that matter (5 min)
#   models        the CDD models of the independent check (1.3 GB); stops if a control protein is judged wrong. Run it before S01
#   S01 .. S10    one study: six samples, one after the other (about 1 h each; reads are deleted after their search)
#   check         the independent check of the changed labels, when all studies are searched
#   count         all tables and the verdict, from the runs searched so far (and the check, when it exists)
# Every part can be stopped and started again: finished samples are skipped. Two studies can run side by side.
# Needs the machine of validation/scripts/setup_machine.sh (source its activate.sh first). Peak disk: about 3 GB in <workdir>.
set -euo pipefail
W="$(mkdir -p "${1:?workdir}" && cd "$1" && pwd)"; PART="${2:?part: setup, S01 to S10, check or count}"; CPUS="${3:-4}"
H="$(cd "$(dirname "$0")" && pwd)"; ROOT="$(cd "$H/../.." && pwd)"
: "${NCYC_FAA:?source activate.sh of setup_machine.sh}" "${MCYC_FAA:?}" "${MCYC_MAP:?}"
NMAP="${NCYC_MAP_2019:-$(dirname "$NCYC_FAA")/../src/ncyc/data/id2gene.map.2019Jul}"      # the map NCycProfiler.PL reads
N="${READS:-5000000}"; B="${DIAMOND_BLOCK:-0.5}"      # reads per sample (README.md, section 3); block size for a machine with 16 GB
MAPS=(--ncyc-map "$NMAP" --mcyc-map "$MCYC_MAP" --relabel "$ROOT/assets/ghg_db_relabel.tsv" --aliases "$ROOT/assets/ghg_gene_aliases.tsv")
mkdir -p "$W"/{db,reads,hits,out,log}; cd "$W"

md5sum -c --quiet - <<MD5
b49ac04096ec082ec327397bad7cc7d8  $NMAP
f1f701788a4524f5d3e1cb83b9b3a0fe  $ROOT/assets/ghg_db_relabel.tsv
MD5

VOLS="$(awk -F'\t' '!/^#/ && $1!="gene"{print $4}' "$H/cdd_models.tsv" | sort -u)"
DBS="$(for v in $VOLS; do printf '%s ' "$W/cdd/cdd.$v"; done)"
RPS=(-db "${DBS% }" -evalue 0.01 -max_target_seqs 500 -num_threads "$CPUS" -outfmt "6 qseqid stitle bitscore")
command -v rpsblast > /dev/null || export PATH="$PATH:$W/blast/bin"

fetch() {      # <run> <url> <bytes>: the first N reads of the forward file
  [[ -s "reads/$1.fa.gz" && -s "hits/$1.info.tsv" ]] || python3 "$H/take_reads.py" --run "$1" --url "$2" --bytes "$3" --n $N \
    --out "reads/$1.fa.gz" --info "hits/$1.info.tsv"
}
done_() { local d; for d in ${2//,/ }; do [[ -s "hits/$1.$d.tsv.gz" ]] || return 1; done; }

case "$PART" in
setup)
  [[ -s db/ncyc.dmnd ]] || { diamond makedb --in "$NCYC_FAA" --db db/n --threads "$CPUS" --quiet; mv db/n.dmnd db/ncyc.dmnd; }
  [[ -s db/mcyc.dmnd ]] || { diamond makedb --in "$MCYC_FAA" --db db/m --threads "$CPUS" --quiet; mv db/m.dmnd db/mcyc.dmnd; }
  python3 "$H/count_labels.py" ids "${MAPS[@]}" > db/ids.tmp; mv db/ids.tmp db/ids.txt; wc -l db/ids.txt ;;

S[0-9][0-9])
  [[ -s db/ids.txt ]] || { echo "run the part setup first" >&2; exit 1; }
  mapfile -t ROWS < <(awk -F'\t' -v s="$PART" 'NR==1{for(i=1;i<=NF;i++) c[$i]=i; next} $c["study"]==s{print $c["run"], $c["url"], $c["bytes"], $c["database"]}' "$H/studies.tsv")
  [[ ${#ROWS[@]} -gt 0 ]] || { echo "$PART is not in studies.tsv" >&2; exit 1; }
  F=(6 qseqid sseqid pident length qstart qend sstart send evalue bitscore slen full_qseq)
  for i in "${!ROWS[@]}"; do
    read -r run url bytes dbs <<< "${ROWS[$i]}"
    done_ "$run" "$dbs" && continue
    fetch "$run" "$url" "$bytes"
    next=""; for j in "${ROWS[@]:i+1}"; do read -r r u b d <<< "$j"; done_ "$r" "$d" || { next=1; break; }; done
    [[ -z "$next" ]] || { fetch "$r" "$u" "$b" > "log/$r.fetch" 2>&1 & }          # the next sample arrives during this search
    for d in ${dbs//,/ }; do                                                       # the profilers' command
      [[ -s "hits/$run.$d.tsv.gz" ]] && continue
      t0=$SECONDS
      diamond blastx -k 1 -e 1e-4 -q "reads/$run.fa.gz" -d "db/$d.dmnd" -o "hits/$PART.tmp" -b "$B" -c 4 --outfmt "${F[@]}" --threads "$CPUS" --quiet
      awk -F'\t' 'NR==FNR{k[$1]; next} $2 in k' db/ids.txt "hits/$PART.tmp" | gzip > "hits/$run.$d.tmp"
      echo -e "$run\t$d\t$(wc -l < "hits/$PART.tmp")\t$((SECONDS - t0))" >> log/searches.tsv      # run, database, all hits, seconds
      rm "hits/$PART.tmp"; mv "hits/$run.$d.tmp" "hits/$run.$d.tsv.gz"
    done
    rm -f "reads/$run.fa.gz"; echo "$PART $run done, ${SECONDS} s since the start"
    wait || true                                                                   # a failed prefetch is tried again by fetch
  done ;;

models)
  command -v rpsblast > /dev/null || MAMBA_ROOT_PREFIX="$W/mamba" micromamba create -y -q -p "$W/blast" -c conda-forge -c bioconda blast=2.17.0
  mkdir -p cdd check; S3=https://ncbi-blast-databases.s3.amazonaws.com/2026-10-22-01-05-01
  for v in $VOLS; do
    for x in aux freq loo rps phr pin psq pdb pos pot ptf pto; do
      [[ -s cdd/cdd.$v.$x ]] || { curl -fsS --retry 5 -o cdd/x.tmp "$S3/cdd.$v.$x"; mv cdd/x.tmp "cdd/cdd.$v.$x"; }
    done
  done
  rpsblast -query "$H/controls.faa" -out check/controls.rps.tsv "${RPS[@]}"
  python3 "$H/label_check.py" controls --dir check ;;

check)
  python3 "$H/label_check.py" pick --dir check --studies "$H/studies.tsv" --hits-dir hits --ncyc-faa "$NCYC_FAA" \
    --ncyc-map "$NMAP" --relabel "$ROOT/assets/ghg_db_relabel.tsv" --aliases "$ROOT/assets/ghg_gene_aliases.tsv"
  rpsblast -query check/entries.faa -out check/entries.rps.tsv "${RPS[@]}"
  rpstblastn -query check/reads.fna -out check/reads.rps.tsv "${RPS[@]}"
  python3 "$H/label_check.py" judge --dir check ;;

count)
  C=(); [[ -s check/check.tsv ]] && C=(--check check/check.tsv)
  python3 "$H/count_labels.py" count "${MAPS[@]}" --studies "$H/studies.tsv" --hits-dir hits --out-dir out "${C[@]}" ;;
*) echo "unknown part $PART" >&2; exit 1 ;;
esac
