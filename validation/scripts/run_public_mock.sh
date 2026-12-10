#!/usr/bin/env bash
# Run and score a public mock community exactly as pre-registered in validation/mocks/<mock>/EXPECTED.md.
#
# usage: run_public_mock.sh <mock: d6322 | msa1002 | msa1003> <workdir> <ghg_markers.dmnd> <id2gene.map> \
#                           <kofam profiles dir> <kofam ko_list> [cpus]
# Needs on PATH: nextflow, curl, rasusa, minimap2, exec_annotation (KofamScan), python3 with pandas,
# pyyaml and pyrodigal. Steps write into <workdir> and are skipped when their output exists.
set -euo pipefail
MOCK="${1:?mock}"; W="$(mkdir -p "${2:?workdir}" && cd "$2" && pwd)"
DMND="${3:?dmnd}"; ID2GENE="${4:?id2gene}"; KPROF="${5:?kofam profiles}"; KLIST="${6:?kofam ko_list}"; CPUS="${7:-8}"
ROOT="$(cd "$(dirname "$0")/../.." && pwd)"; S="$ROOT/validation/scripts"
GB=5; SEED=1                                        # pre-registered depth and subsampling seed
case "$MOCK" in
  d6322)   RUN=SRR24893244; MDIR="$ROOT/validation/mocks/zymo_hmw_d6322" ;;
  msa1002) RUN=SRR25508146; MDIR="$ROOT/validation/mocks/atcc_msa1002_1003" ;;
  msa1003) RUN=SRR25508145; MDIR="$ROOT/validation/mocks/atcc_msa1002_1003" ;;
  *) echo "unknown mock $MOCK" >&2; exit 1 ;;
esac
cd "$W"; mkdir -p reads refs truth score

# 1. reads: the whole run from ENA, then a random 5 Gb subsample (rasusa, seed 1)
if [[ ! -s reads/sub.fastq.gz ]]; then
  curl -fsSL "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=$RUN&result=read_run&fields=run_accession,fastq_ftp,fastq_md5&format=tsv" > reads/ena.tsv
  tail -n +2 reads/ena.tsv | cut -f2 | tr ';' '\n' | while read -r u; do [[ -n "$u" ]] && curl -fSL -C - -o "reads/$(basename "$u")" "https://$u"; done
  rasusa reads --input reads/"$RUN"*.fastq.gz --bases "${GB}g" --seed "$SEED" -o reads/sub.fastq.gz
  zcat reads/sub.fastq.gz | head -1 > reads/first_header.txt   # basecall model, if the header kept it
fi

# 2. reference genomes (committed refs.tsv with md5s must match)
if [[ ! -s refs/refs.tsv ]]; then
  if [[ "$MOCK" == d6322 ]]; then
    curl -fsSL -o refs/D6322.refseq.zip https://s3.amazonaws.com/zymo-files/BioPool/D6322.refseq.zip
    python3 - "$W/refs" <<'PY'
import hashlib, sys, zipfile
from pathlib import Path
out = Path(sys.argv[1]); z = zipfile.ZipFile(out / "D6322.refseq.zip"); rows = ["species\tfile\tcontigs\tlength\tmd5"]
for n in sorted(z.namelist()):      # genome FASTAs; skip the 16S/18S rRNA gene files
    low = n.lower()
    if not low.endswith((".fasta", ".fa", ".fna")) or any(k in low for k in ("16s", "18s", "rrna", "ssu")):
        continue
    sp = Path(n).stem.replace(" ", "_"); lines, nc, L = [], 0, 0
    for l in z.read(n).decode().splitlines():
        if l.startswith(">"): nc += 1; lines.append(f">{sp}__{l[1:].split()[0]}")
        else: L += len(l.strip()); lines.append(l.strip())
    p = out / f"{sp}.fasta"; p.write_text("\n".join(lines) + "\n")
    rows.append(f"{sp}\t{p.name}\t{nc}\t{L}\t{hashlib.md5(p.read_bytes()).hexdigest()}")
(out / "refs.tsv").write_text("\n".join(rows) + "\n")
PY
  else
    python3 "$S/fetch_mock_refs.py" --strains "$MDIR/strains.tsv" --outdir refs
  fi
fi
md5s() { awk -F'\t' 'NR==1{for(i=1;i<=NF;i++) if($i=="md5") c=i; next}{print $c}' "$1" | sort; }
if [[ -s "$MDIR/refs_$MOCK.tsv" ]]; then     # the committed copy fixes the references
  diff <(md5s "$MDIR/refs_$MOCK.tsv") <(md5s refs/refs.tsv) \
    || { echo "reference md5s differ from the committed $MDIR/refs_$MOCK.tsv" >&2; exit 1; }
else
  echo "Commit refs/refs.tsv as $MDIR/refs_$MOCK.tsv (with genes.tsv, step 3) before running the reads." >&2
fi
mapfile -t GENOMES < <(awk -F'\t' 'NR==1{for(i=1;i<=NF;i++) if($i=="file") c=i; next}{print "refs/"$c}' refs/refs.tsv)
cat "${GENOMES[@]}" > refs/all.fasta

# 3. truth genes from KOfam (independent of the pipeline's DB)
if [[ ! -s truth/genes.tsv ]]; then
  python3 "$S/annotate_mock_refs.py" proteins --genomes "${GENOMES[@]}" --out truth/refs.faa --coords truth/refs.coords.tsv
  exec_annotation -p "$KPROF" -k "$KLIST" --cpu "$CPUS" -f detail-tsv -o truth/refs.kofam.tsv truth/refs.faa
  python3 "$S/annotate_mock_refs.py" genes --coords truth/refs.coords.tsv --kofam truth/refs.kofam.tsv --out truth/genes.tsv
fi

# Pre-registration stops here: commit refs/refs.tsv and truth/genes.tsv, then run again with RUN_READS=1.
[[ "${RUN_READS:-0}" == 1 ]] || { echo "References and truth genes ready; commit them, then rerun with RUN_READS=1."; exit 0; }

# 4. the pipeline, defaults, no host
if [[ ! -s results/ghg/ghg_reads_calls.tsv.gz ]]; then
  printf "sample,group,fastq,host\n%s,0,%s/reads/sub.fastq.gz,none\n" "$MOCK" "$W" > samplesheet.csv
  NF=(nextflow run "$ROOT/main.nf" -work-dir "$W/work")
  "${NF[@]}" --stage preprocess --input samplesheet.csv --outdir "$W/results"
  "${NF[@]}" --stage ghg --input results/samplesheets/mag_samplesheet.csv \
      --read_stats results/preprocess/read_retention.tsv --ghg_dmnd "$DMND" --ghg_id2gene "$ID2GENE" \
      --ghg_diamond_block 0.5 --outdir "$W/results"
fi

# 5. truth: the pipeline's clean reads aligned to the references (primary, MAPQ >= 20)
CLEAN=$(ls results/preprocess/clean_reads/*.clean.fastq.gz)
[[ -s truth/reads.paf ]] || minimap2 -c -x map-ont --secondary=no -t "$CPUS" refs/all.fasta "$CLEAN" > truth/reads.paf
[[ -s truth/truth.tsv ]] || python3 "$S/make_read_truth.py" --mode paf --input truth/reads.paf \
    --genes truth/genes.tsv --sample "$MOCK" --min-mapq 20 --out truth/truth.tsv

# 6. score: precision on aligned reads, recall on carriers above the LOD (3x), then the summary
python3 "$S/mock_report.py" split --paf truth/reads.paf --refs refs/all.fasta --truth truth/truth.tsv \
    --calls results/ghg/ghg_reads_calls.tsv.gz --outdir score
C="$ROOT/validation/acceptance_criteria.yaml"
python3 "$S/score_read_level.py" --calls score/calls_mapped.tsv --truth score/truth_all.tsv --criteria "$C" --out score/score_precision.tsv
python3 "$S/score_read_level.py" --calls score/calls_lod.tsv --truth score/truth_lod.tsv --criteria "$C" --out score/score_recall.tsv
SUS=(); [[ -s "$ROOT/validation/mocks/nirk_unsupported.txt" ]] && SUS=(--suspects "$ROOT/validation/mocks/nirk_unsupported.txt")
python3 "$S/mock_report.py" summary --outdir score --criteria "$C" "${SUS[@]}"

# 7. open item 2, pre-registered ablation: the unsupported nirK entries as decoys, same DIAMOND hits
if [[ -s "$ROOT/validation/mocks/nirk_unsupported.txt" ]]; then
  mkdir -p nirk_rule
  { cat "$ROOT/assets/ghg_db_relabel.tsv"; awk '{print $1"\tnon_target\topen item 2: nirK label without SwissProt support"}' \
      "$ROOT/validation/mocks/nirk_unsupported.txt"; } > nirk_rule/relabel.tsv
  (cd nirk_rule && python3 "$ROOT/bin/ghg_read_counts.py" --hits "$W"/results/ghg/diamond_hits/*.ghg_hits.tsv \
      --id2gene "$ID2GENE" --read-stats "$W/results/preprocess/read_retention.tsv" --max-overlap 0.5 \
      --gene-lengths "$ROOT/assets/ghg_gene_lengths.tsv" --min-gene-frac 0.5 --aliases "$ROOT/assets/ghg_gene_aliases.tsv" \
      --relabel relabel.tsv --foldback "$W"/results/ghg/foldback/*.foldback.tsv \
      --per-read-out ghg_reads_calls.tsv.gz --out-prefix ghg_reads)
  python3 "$S/mock_report.py" split --paf truth/reads.paf --refs refs/all.fasta --truth truth/truth.tsv \
      --calls nirk_rule/ghg_reads_calls.tsv.gz --outdir nirk_rule/score
  python3 "$S/score_read_level.py" --calls nirk_rule/score/calls_mapped.tsv --truth nirk_rule/score/truth_all.tsv --criteria "$C" --out nirk_rule/score/score_precision.tsv
  python3 "$S/score_read_level.py" --calls nirk_rule/score/calls_lod.tsv --truth nirk_rule/score/truth_lod.tsv --criteria "$C" --out nirk_rule/score/score_recall.tsv
  python3 "$S/mock_report.py" summary --outdir nirk_rule/score --criteria "$C" "${SUS[@]}"
fi
echo "header of the first read (basecall model, if kept): $(cut -c1-300 reads/first_header.txt)"
