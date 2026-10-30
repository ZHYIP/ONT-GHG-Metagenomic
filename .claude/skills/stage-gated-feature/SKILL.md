---
name: stage-gated-feature
description: Use for any change to the ont-ghg-meta pipeline (new gene, new output, new stage, parameter, bug fix). Enforces plan -> contract -> test with expected value -> smallest change -> gates G0-G4 -> audit update, so features cannot be declared done on "it runs" alone.
---

# Stage-gated feature development

## 1. Plan (write it before editing code)
- Audit id(s) affected in `docs/audit.tsv`, or a new id.
- Files to change.
- Output contract affected in `assets/contracts.yaml` (columns, stages, built_from).
- The test that will prove it and its expected value.

## 2. Contract
Edit `assets/contracts.yaml` first if any output, column or stage changes.

## 3. Test with an expected value
- Script logic: add a pytest case in `tests/` with exact expected numbers.
- Read-level behaviour: extend `tests/minidata/make_minidata.py` so the expected answer is known by construction, and extend `tests/minidata/check_minidata.py`.
- Bad input: add a case to `tests/negative/run_negative_tests.sh`.

## 4. Implement the smallest change that passes the test.

## 5. Run every gate in order; stop at the first failure
```bash
pytest -q tests
nextflow lint main.nf nextflow.config conf/test.config
bash tests/negative/run_negative_tests.sh
bash tests/stub/run_stub_tests.sh
bash tests/minidata/run_minidata_test.sh
```
On failure: read the task's `.command.sh`, `.command.err` and `.command.log` before changing code.

## 6. Record
- `docs/audit.tsv`: status `tested` only with an existing test; otherwise `partly tested` or `untested`.
- `CHANGELOG.md` entry.
- Summary to the user: gates run with their last lines, audit rows changed, and anything not verified.
