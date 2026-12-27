# P02 result: the full run on real data (2026-12-26)

**The pipeline runs from raw reads to the final report on three real samples, but not as shipped.** Three of the five stages stopped and needed a
workaround outside the repository. With those, every check of the numbers (E, G to K) passed.

Rules: [README.md](README.md), pushed before the results. Pipeline code: commit `eeab83c` for every stage and sample, never changed during the run.
At that commit the gene length table has 10 labels; the longer table of `3ee7daa` is not in this run.

## Samples

| Name | What | Clean bases |
| --- | --- | --- |
| `env` | ERR17154620, filed as sediment, 88% one *Staphylococcus* species: looks like a culture | 3.01 Gb |
| `mock` | 5 Gb of the public mock community | 4.88 Gb |
| `env2` | ERR17153529, freshwater, a small mixed community | 4.76 Gb |

## Checks

| | Check | Verdict | What was seen |
| --- | --- | --- | --- |
| A | validate | passed | |
| A | preprocess | passed | |
| A | taxprofiler | **failed** | Fault 1 |
| A | mag | **failed** | Fault 2 |
| A | ghg | **failed** | Fault 3 |
| B | contracts | **failed** | One file is missing, `ghg/env_associations.tsv`. It is only made when sample metadata is given, and none was. All other files are accepted |
| C | R17, samplesheets | passed | both nf-core pipelines accept them |
| D | R25, mag parameters | passed | no unknown or invalid parameter |
| E | R27, Kraken2 | passed | a report for all three samples (with the workaround for fault 1) |
| F | R26, finding files | passed | ghg found the bins and the CheckM2 table by itself; no GTDB-Tk table existed to be found |
| G | mock, reads | passed | mcrA 8, norB 438, nirK 1; nirS, nosZ, pmoA and amoA 0 |
| H | mock, genomes | passed | 11 clean genomes, at least 5 were needed |
| I | mock, genes in genomes | passed | norB in 2 genomes; nirS, nosZ and pmoA-amoA in none |
| J | env and env2, reads | passed | see below |
| K | sums | passed | clean bases are the same in both tables; binned + unmapped = 100.0 in all three |

B is a mistake in the rule: it did not say that this file is optional. It stays failed.

## Faults found

1. **`run_pipeline.sh taxprofiler` stops at once.** Three switches (`--run_kraken2`, `--run_krona`, `--run_profile_standardisation`) arrive as text, and
   nf-core/taxprofiler 1.2.6 wants true or false. This does not depend on the profile. Workaround: `NXF_SYNTAX_PARSER=v1`.
2. **mag stops with the conda profile.** Its NanoPlot 1.46.1 accepts any plotly from 5.4 on. Conda now installs 7.3.0, which lacks a function that NanoPlot
   calls. The fault is in the conda packages, not in this pipeline. The default profile of `run_pipeline.sh` is docker, where versions are
   fixed; docker was not tested here. Workaround: plotly 6.9.0 in that one environment.
3. **The ghg stage stops when there is no GTDB-Tk table.** `MAG_GHG_TABLE` in `main.nf` should skip the placeholder `NO_FILE`, but the name it compares
   is `gtdb/NO_FILE`, so an empty file is read as a table. It stops after all searches are done, here after 5.9 hours. Seen with Nextflow 26.10.9; a
   small test shows the same name with 25.10.0. No gate runs MAGs without taxonomy. `GHG_REPORT` has the same comparison three times, without
   harm, because the report skips empty files. Workaround: a taxonomy table with only a header.

Also found: nf-core/mag 5.5.0 needs Nextflow 26.04 or newer, while `README.md`, `docs/try_it.md` and `nextflow.config` say 24.04. mag wants 12 CPUs, and
no setting or page of this repository says how to lower that. For GTDB-Tk mag asks 140 GB of memory; `docs/usage.md` says about 64 GB.

## Genes per sample

Copies in the reads, and copies per Gb ([outcome/reads.tsv](outcome/reads.tsv)):

| Gene | env | mock | env2 |
| --- | --- | --- | --- |
| mcrA | 0 | 8 (1.7) | 0 |
| pmoA, amoA | 0 | 0 | 0 |
| nirK | 0 | 1 (0.2) | 288 (62.1) |
| nirS | 0 | 0 | 95 (20.5) |
| norB | 3 (1.0) | 438 (91.2) | 224 (48.3) |
| nosZ | 0 | 0 | 94 (20.3) |

`env2` has no expected value. Its genomes tell the same story as its reads: nirK is in 5 of them, nosZ in 3, nirS in 1, and none has mcrA or
pmoA-amoA. One genome has nirS, norB and nosZ together.

## Genomes

| Sample | Genomes | Clean (90% complete or more, 5% contaminated or less) | Reads that map to a genome |
| --- | --- | --- | --- |
| env | 1 | 1 | 91.9% |
| mock | 11 | 11 | 95.6% |
| env2 | 20 | 12 | 96.6% |

One `env2` genome with 20% contamination was left out before the gene search. All genomes: [outcome/genomes.tsv](outcome/genomes.tsv). `score.tsv` says
12 genomes for the mock, because it also counts the row of the unbinned contigs.

## What this run does not show

- **GTDB-Tk did not run**: not possible here (110 GB of disk, 140 GB of memory). So taxonomy, the lineage roles, and the flags that need them
  (methanogen, methanotroph, ammonia oxidiser) are untested on real data. With the workaround those flags are 0 in the tables; read them as "not known".
- Kraken2 used the 8 GB database, not the full one.
- Only the conda profile was used. `env2` went through the first three stages by itself, and its files were then joined to those of the other two.
- No sample has pmoA or amoA, and only the mock has mcrA (8 copies). For methane this run shows little.
- It took about 12 hours of computing on 4 CPUs and 15 GB for 12.7 Gb: assembly about 4 hours, gene search about 5.

**P02 is therefore not closed.** Left: one run with GTDB-Tk and the full Kraken2 database on a large machine.

## Repairs (2026-12-27)

The verdicts above stay as they are. Faults 1 and 3 are repaired after the run, each with a test that fails on the old code: the switches are in
`config/taxprofiler_params.yaml`, and `main.nf` recognises `gtdb/NO_FILE` (audit R55 and R56).

- `run_pipeline.sh taxprofiler` with Nextflow 26.10.9, settings checked but no tool started (`-preview`): refused before, accepted now.
- The ghg stage of this run, resumed at `eeab83c` with only this repair and no taxonomy table: it finishes, with the same genes, abundances and read counts as
  with the workaround. The taxonomy, role and lineage-flag columns are now left out instead of 0.
- Fault 2 is not in this repository. `docs/usage.md` names it, the Nextflow version and the limits for the nf-core pipelines.
