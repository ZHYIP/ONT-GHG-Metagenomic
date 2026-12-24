#!/usr/bin/env bash
# Workflow-level negative tests: bad input must stop the pipeline with a clear message.
set -uo pipefail
ROOT="$(cd "$(dirname "$0")/../.." && pwd)"
T="$(mktemp -d)"; trap 'rm -rf "$T"' EXIT
cd "$T"
printf 'x' | gzip > a.fastq.gz
printf 'host,fasta\ncow,%s/host.fa\n' "$T" > hosts.csv; printf '>h\nACGT\n' > host.fa
fail=0

expect_fail() {   # $1 = label, $2 = message that must appear, rest = nextflow args
    local label="$1" needle="$2"; shift 2
    if out=$(nextflow run "$ROOT/main.nf" "$@" 2>&1); then
        echo "FAIL [$label]: pipeline succeeded but should have stopped"; fail=1
    elif ! grep -q "$needle" <<< "$out"; then
        echo "FAIL [$label]: message '$needle' not shown"; fail=1
    else
        echo "ok   [$label]"
    fi
}

printf 'sample,group,fastq,host\nA,0,%s/a.fastq.gz,goat\nA,0,%s/missing.fastq.gz,\n' "$T" "$T" > bad.csv
expect_fail "bad samplesheet"  "duplicate sample id" --stage validate --input bad.csv --hosts hosts.csv --outdir out1
expect_fail "unknown host"     "host 'goat' not in hosts table" --stage validate --input bad.csv --hosts hosts.csv --outdir out2
expect_fail "unknown stage"    "Unknown --stage" --stage nonsense --input bad.csv --outdir out3
expect_fail "missing input"    "Please provide --input" --stage preprocess --outdir out4
expect_fail "ghg missing args" "Missing --ghg_id2gene" --stage ghg --input bad.csv --read_stats x --outdir out5
expect_fail "all missing args" "Missing --ghg_id2gene" --stage all --input bad.csv --outdir out5b

if out=$(nextflow run "$ROOT/main.nf" --help 2>&1) && grep -q "Usage:" <<< "$out"; then
    echo "ok   [--help]"; else echo "FAIL [--help]"; fail=1; fi

printf 'sample,group,fastq,host\nA,0,%s/a.fastq.gz,cow\n' "$T" > good.csv
if out=$(nextflow run "$ROOT/main.nf" --stage validate --input good.csv --hosts hosts.csv --outdir out6 2>&1) \
    && grep -q "Samplesheet valid: 1 samples" <<< "$out"; then
    echo "ok   [validate-only on good sheet]"; else echo "FAIL [validate-only]"; echo "$out" | tail -5; fail=1; fi

exit $fail
