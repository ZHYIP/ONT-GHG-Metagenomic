# Does the whole pipeline run on real data?

Readiness item P02, gate G5 (`docs/DEVELOPMENT.md`). It closes or keeps open the audit rows R17, R25, R26, R27 and looks at R22 to R24
with the real KOfam. Sections 1 to 4 were written and committed on 2026-12-26, before any of the two samples went through
the pipeline. What was already known then is in section 5.

This is a test of the plumbing: does each stage take what the stage before wrote, and is the result what it should be. It is not
a new accuracy test.

## 1. Samples

| Sample | Run | Why |
| --- | --- | --- |
| `env` | ERR17154620, sediment, 3.29 Gb, all reads | a real environmental sample, drawn |
| `mock` | ERR15316007, ZymoBIOMICS D6331, the first reads up to 5 Gb | its genomes are known, so the genome part can be wrong or right |

**Draw.** ENA, 2026-12-26: `tax_tree(408169) AND instrument_platform="OXFORD_NANOPORE" AND library_source="METAGENOMIC" AND
library_strategy="WGS" AND base_count>=3000000000 AND first_public>=2023-01-01` gave 5,082 runs. In 139 the experiment, the library or the study text names
R10.4.1, a 114 flow cell or a kit 114 (sold for R10.4.1 flow cells). 23 of them are soil, sediment or fresh water (`candidates.tsv`). Taken is
the lowest `md5("20261226|<run>")` with at most 8 Gb, the limit of the machine. Twenty of the 23 belong to one desert study, so the sample is no picture of all
environments. If its reads cannot be downloaded whole (md5 of ENA), the next one is taken.

Each sample is its own group (1 and 2). Host: none. Preset: `sediment`.

## 2. Machine and databases

4 CPUs, 15 GB of memory, about 49 GB of free disk.

| Part | Used here | Full version | Same? |
| --- | --- | --- | --- |
| NCycDB + MCycDB | all | - | yes |
| KOfam | all profiles of the current release | - | yes |
| CheckM2 | database version 3 (Zenodo 14897628) | - | yes |
| Kraken2 | PlusPF capped at 8 GB, k2_pluspf_08_GB_20261022 | PlusPF, more than 100 GB | **no**: same format, fewer k-mers |
| GTDB-Tk | **not run** (`skip_gtdbtk: true`) | r232, about 110 GB of disk; nf-core/mag asks for 140 GB of memory | **no** |

So this run cannot close P02 alone. The taxonomy of genomes and their lineage roles stay untested on a real run, whatever comes out.

Tools come from conda, not from containers. The run uses a clean clone of the commit that holds these rules. Only what `docs/usage.md` tells a user
to edit is edited: database paths, `config/*.yaml`, `config/*.csv`, resource limits.

## 3. What counts as passed

Stages are run by `run_pipeline.sh`, one after the other: validate, preprocess, taxprofiler, mag, ghg.

| | Check | Passed when |
| --- | --- | --- |
| A | each stage | exit code 0 without a change of the pipeline's own code |
| B | contracts | `tests/check_contracts.py` accepts the results |
| C | R17 | taxprofiler and mag accept the samplesheets that preprocess wrote |
| D | R25 | mag reports no unknown or invalid parameter from `config/mag_params.yaml` |
| E | R27 | taxprofiler accepts `config/taxprofiler_databases.csv` with only the path and name changed, and writes a Kraken2 report for both samples |
| F | R26 | `run_pipeline.sh ghg` finds the bins and the CheckM2 table by itself, with no path given by hand |
| G | mock, reads | mcrA at least 1 copy, norB at least 100 copies; nirS, nirK, nosZ, pmoA and amoA at most 2 copies each |
| H | mock, genomes | at least 5 genomes with 90% completeness or more and 5% contamination or less by CheckM2 |
| I | mock, genes in genomes | norB is found in at least one genome; no genome of the mock has nirS, nosZ or pmoA-amoA |
| J | env, reads | the seven genes are reported; no expected value |
| K | sums | clean bases are the same in the retention table and in the GHG tables; `binned_pct` + `unmapped_pct` is between 99 and 101 for both samples |

Expected values for G to I come from the earlier run on 5 Gb of the same mock (`docs/validation_status.md` sections 4 and 7): 4 mcrA and 487 norB
copies, at most 1 false call per gene, and 9 clean genomes. The limits are lower because the reads and the binning differ.
The mcrA genome has 1.6x coverage there, so no mcrA genome is expected.

## 4. When something fails

- The failure is written down with the message and the stage, and check A of that stage is **failed**. It stays failed.
- To see the later stages, the smallest workaround outside the repository is used and named here. No code of the pipeline is changed during the
  run. Fixes come after it, in commits of their own with a test.
- A task that needs more memory or time than this machine has is "not possible here", not failed. It is said for which task.
- An assembly without any bin of 50% completeness in `env` is a result, not a failure.

## 5. Known before the rules were written

Found while looking at whether the run is possible (2026-12-26):

1. **nf-core/mag 5.5.0 needs Nextflow 26.04 or newer** (`nextflowVersion = '!>=26.04.0'`) and stops on an older one. `README.md` and `docs/try_it.md` say 24.04.
   The gates G0 to G4 pass with Nextflow 26.10.9 as they do with 25.10.0.
2. **`run_pipeline.sh taxprofiler` stops with Nextflow 26.04.7 and 26.10.9**: `--run_kraken2 (true): Value is [string] but should be [boolean]`, and the same
   for the two other switches. So `run_pipeline.sh all` cannot finish with any Nextflow version. The same three values in a file given with
   `-params-file` are accepted, and so is `NXF_SYNTAX_PARSER=v1`. **Check A of taxprofiler is failed from the start.** The workaround for the run is
   `NXF_SYNTAX_PARSER=v1` for this stage.
3. **mag asks for 12 CPUs and stops on a smaller machine.** `run_pipeline.sh` has no setting for the limits of the nf-core pipelines. They are set in
   `$NXF_HOME/config`, which Nextflow reads for every run; the documentation does not say so.
4. All 25 names and values in `config/mag_params.yaml` are in the parameter schema of mag 5.5.0, and mag starts with them.

## 6. Added during the run (2026-12-26)

After `validate`, `preprocess` and `taxprofiler`, before `mag` and `ghg`. By Kraken2, 88% of the reads of `env` belong to one species, *Staphylococcus
haemolyticus*. It is filed as sediment but looks like a culture. It stays in the run, but it does not show what the pipeline
does with a real community. So a third sample, `env2`, is added:

- The candidates of `candidates.tsv` are gone through in the order of `key`, from the second one on, at most 8 Gb as before.
- The first 20,000 reads of at least 1,000 bases are classified with the same Kraken2 database. The first run in which no species holds more than 20% of
  these reads and fewer than 90% of them are human is taken.
- At most ten are looked at. If none fits, there is no `env2`, and that is said.
- `env2` is group 3 and goes through all stages like the others. Check J holds for it; E and K too.

Taken: **ERR17153529** (freshwater metagenome, 5,193,579,090 bases), the first one looked at. Of its 20,000 reads the largest species has 15.9%
(*Pseudomonas* sp. REST10), 5.1% are unclassified and 0.01% are human. By that it is a small mixed community, not a rich natural one.

The result is in [RESULT.md](RESULT.md). `score_run.py` does checks E and G to K. It was pushed while mag was running, before any bin, CheckM2 table or gene table of this run existed.
