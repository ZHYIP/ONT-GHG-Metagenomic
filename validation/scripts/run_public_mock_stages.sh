#!/usr/bin/env bash
# The steps of run_public_mock.sh, one per call, for machines where a job may not run for hours.
#
# usage: run_public_mock_stages.sh <mock: d6322 | msa1002 | msa1003> <workdir> <setup dir> <refs | reads | preprocess | ghg | score>
# <setup dir> is made by setup_machine.sh. Run the stages in this order; each can be started again after a stop.
#
# Pipeline, rules and scoring come from a clean checkout of the tag mocks-v1 in <setup dir>/mocks-v1, never from this branch.
# What differs from the tagged runner, none of it a setting of the pipeline:
#   refs        its own first two steps; also stops when the truth genes are not the committed ones
#   reads       same ENA file, md5 and rasusa command, but the download uses 12 parallel ranges
#   preprocess  its nextflow command plus -resume
#   ghg         its nextflow command plus -resume, with diamond_in_blocks.py in front of DIAMOND
#   score       the tagged runner itself, which skips every step whose output exists
set -euo pipefail
MOCK="${1:?mock}"; W="$(mkdir -p "${2:?workdir}" && cd "$2" && pwd)"; M="$(cd "${3:?setup dir}" && pwd)"; STAGE="${4:?stage}"
HERE="$(cd "$(dirname "$0")" && pwd)"; TAGGED=261e2dbbe4085881bd666b42bbcc3f0907636aec; ROOT="$M/mocks-v1"
source "$M/activate.sh"
[[ -d "$ROOT" ]] || { git -C "$HERE" rev-parse -q --verify "$TAGGED^{commit}" > /dev/null || git -C "$HERE" fetch -q origin tag mocks-v1
  git -C "$HERE" worktree add -q --detach "$ROOT" "$TAGGED"; }
[[ "$(git -C "$ROOT" rev-parse HEAD)" == "$TAGGED" && -z "$(git -C "$ROOT" status --porcelain)" ]] || { echo "$ROOT is not the clean tag mocks-v1" >&2; exit 1; }
cd "$W"; mkdir -p reads split; CPUS=$(nproc); MEM=$(( $(awk '/MemTotal/{print $2}' /proc/meminfo) / 1048576 - 2 ))
echo "process.resourceLimits = [cpus: $CPUS, memory: $MEM.GB, time: 72.h]" > this_machine.config
RUNNER=(bash "$ROOT/validation/scripts/run_public_mock.sh" "$MOCK" "$W" "$GHG_DMND" "$GHG_ID2GENE" "$KOFAM_PROFILES" "$KOFAM_KO_LIST" "$CPUS")
NF=(nextflow run "$ROOT/main.nf" -work-dir "$W/work" -c "$W/this_machine.config" -resume)
echo "$STAGE starts $(date -u)"
case "$STAGE" in
  refs)
    "${RUNNER[@]}"
    case "$MOCK" in d6322) d=zymo_hmw_d6322 ;; *) d=atcc_msa1002_1003 ;; esac
    cmp truth/genes.tsv "$ROOT/validation/mocks/$d/genes_$MOCK.tsv" && echo "truth genes are the committed ones" ;;
  reads)
    RUN=$(sed -n "s/^ *$MOCK) *RUN=\([A-Z0-9]*\);.*/\1/p" "$ROOT/validation/scripts/run_public_mock.sh")
    [[ -s reads/sub.fastq.gz ]] || {
      curl -fsSL --retry 5 -o reads/ena.tsv "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=$RUN&result=read_run&fields=run_accession,fastq_ftp,fastq_md5,fastq_bytes&format=tsv"
      python3 - reads/ena.tsv <<'PY'
import csv, hashlib, os, subprocess, sys, time
from concurrent.futures import ThreadPoolExecutor, as_completed
C = 32 << 20
for row in csv.DictReader(open(sys.argv[1]), delimiter="\t"):
    for url, md5, size in zip(*(row[k].split(";") for k in ("fastq_ftp", "fastq_md5", "fastq_bytes"))):
        out, size = "reads/" + os.path.basename(url), int(size)
        if not os.path.exists(out):
            open(out, "wb").close(); os.truncate(out, size)
        done = set(map(int, open(out + ".done").read().split())) if os.path.exists(out + ".done") else set()
        fd = os.open(out, os.O_WRONLY)
        def part(i):
            a, b = i * C, min((i + 1) * C, size) - 1
            for _ in range(20):
                r = subprocess.run(["curl", "-fsS", "--max-time", "300", "-r", f"{a}-{b}", "https://" + url], capture_output=True)
                if len(r.stdout) == b - a + 1:
                    os.pwrite(fd, r.stdout, a); return i
                time.sleep(10)
            raise SystemExit(f"{url}: bytes from {a} do not arrive")
        todo = [i for i in range((size + C - 1) // C) if i not in done]
        with ThreadPoolExecutor(12) as ex, open(out + ".done", "a") as log:
            for n, f in enumerate(as_completed([ex.submit(part, i) for i in todo]), 1):
                log.write(f"{f.result()}\n"); log.flush()
                if n % 50 == 0: print(f"{n} of {len(todo)} parts", flush=True)
        h = hashlib.md5()
        with open(out, "rb") as fh:
            while x := fh.read(1 << 24): h.update(x)
        if h.hexdigest() != md5: sys.exit(f"{out} does not match ENA's md5 {md5}")
        print(out, "md5 matches ENA", flush=True)
PY
      rasusa reads --bases 5g --seed 1 -o reads/sub.tmp.fastq.gz reads/"$RUN"*.fastq.gz
      gzip -t reads/sub.tmp.fastq.gz; mv reads/sub.tmp.fastq.gz reads/sub.fastq.gz; }
    seqkit stats -T reads/sub.fastq.gz ;;
  preprocess)
    printf "sample,group,fastq,host\n%s,0,%s/reads/sub.fastq.gz,none\n" "$MOCK" "$W" > samplesheet.csv
    "${NF[@]}" --stage preprocess --input samplesheet.csv --outdir "$W/results" ;;
  ghg)
    export REAL_DIAMOND="$(command -v diamond)" DIAMOND_BLOCKS="$W/blocks" PATH="$W/split:$PATH"
    ln -sf "$HERE/diamond_in_blocks.py" split/diamond
    "${NF[@]}" --stage ghg --input results/samplesheets/mag_samplesheet.csv \
      --read_stats results/preprocess/read_retention.tsv --ghg_dmnd "$GHG_DMND" --ghg_id2gene "$GHG_ID2GENE" \
      --ghg_diamond_block 0.5 --outdir "$W/results" ;;
  score)
    [[ -s results/ghg/ghg_reads_calls.tsv.gz ]] || { echo "run stage ghg first" >&2; exit 1; }
    RUN_READS=1 NF_RESOURCES="$W/this_machine.config" "${RUNNER[@]}" ;;
  *) echo "unknown stage $STAGE" >&2; exit 1 ;;
esac
echo "$STAGE done $(date -u)"
