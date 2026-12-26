# Development: contract first, one gate at a time

This pipeline follows the recommendations of Munn & Grenier (2026, bioRxiv 10.64898/2026.09.11.751004): coding agents and humans both produce pipelines that *look* complete but break data contracts. "Runs without crashing" is never accepted as "correct". Every change must pass the gates below in order.

## Gates

| Gate | Proves | Command | Needs tools |
| --- | --- | --- | --- |
| G0 Unit | Helper scripts, validator, contracts, thread wiring, audit integrity | `pytest -q tests` | Python (galah test skips without galah/skani) |
| G1 Lint | Nextflow syntax and channel declarations | `nextflow lint main.nf nextflow.config conf/test.config conf/test_profile.config` | Nextflow |
| G2 Negative | Bad input stops early with a clear message; `--help`; `--stage validate` | `bash tests/negative/run_negative_tests.sh` | Nextflow, Python |
| G3 Stub | All stages, including MAG level, wire together | `bash tests/stub/run_stub_tests.sh` | Nextflow, Python |
| G4 Real mini run | Exact read counts per stage, exact gene copies, decoy exclusion, per-Gb normalisation; MAG level with real galah, Prodigal, KofamScan (synthetic 2-KO subset) and CoverM: exact reps, gene copies, roles and flags; ENV_LINK wiring; all output contracts; thread propagation | `bash tests/minidata/run_minidata_test.sh` | `tests/environment.yml` |
| G5 Real smoke run | One small real sample through all four stages with real databases | `./run_pipeline.sh all` | Full databases; closes audit rows R25–R27 and checks R22–R24 with the real KOfam profiles |
| G6 Validation | Biological accuracy per environment | `validation/README.md` | Validation data |

CI runs G0–G4 on every push, each gate only after the previous one passes.

## The change loop

1. **Plan:** write which requirement (audit id) changes, which files, which output contract, and which test will prove it.
2. **Contract first:** if an output changes, edit `assets/contracts.yaml` before the code.
3. **Test first:** add or extend the test with an exact expected value. For read-level logic, extend `tests/minidata/make_minidata.py` so the expected value is known by construction.
4. **Smallest change** that makes the test pass.
5. **Run G0–G4.** Never skip a gate because a later one passed.
6. **Record:** update `docs/audit.tsv` (status may only move to `tested` with a test that exists) and `CHANGELOG.md`.

## Fixed definitions

- **Read stages:** `raw` → `qc_pass` → `host_removed`. Every per-Gb value divides by unrounded `host_removed` bases.
- **Counting unit:** one read region covering ≥ 50% of the gene's usual length (`assets/ghg_gene_lengths.tsv`, 324 labels; rebuild the measured rows with `validation/gene_lengths` when the databases change; DIAMOND `--subject-cover 50` alone is relative to the matched, often fragmentary, DB entry), overlaps collapsed, decoys excluded, and per read and gene at most max(+ strand, - strand) regions counted (a fold-back read is one molecule). DB entries whose label is contradicted by independent evidence are relabelled or dropped by `assets/ghg_db_relabel.tsv` (built by `validation/scripts/audit_ghg_db.py` from SwissProt names and the DB's own neighbourhood, never from validation genomes or reads).
- **Threads:** every multi-threaded tool takes `${task.cpus}`; G0 checks the code, G4 checks the run.
- **One environment per run:** the preset sets the binning model; hosts may differ per sample.

## What the gates found so far

| Found by | Problem | Fix |
| --- | --- | --- |
| G4 | Per-Gb denominator was rounded to 4 decimals before dividing (infinite values on small data, small silent error on real data) | Divide by unrounded bases |
| G2 | Light tasks requested 2 CPUs and 4 GB, failing on small machines | 1 CPU / 2 GB default; CPU cap from the machine |
| Real galah test | galah 0.4.2 crashes unless genome-info is keyed by name without extension; it also needs skani or fastANI, which the environment lacked | Key fixed; skani added; `--precluster-method skani --cluster-method skani` |
