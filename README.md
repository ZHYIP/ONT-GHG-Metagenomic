# ont-ghg-meta

[![CI](https://github.com/ZHYIP/ONT-GHG-Metagenomic/actions/workflows/ci.yml/badge.svg)](https://github.com/ZHYIP/ONT-GHG-Metagenomic/actions/workflows/ci.yml)
[![Nextflow](https://img.shields.io/badge/nextflow-%E2%89%A526.04-23aa62)](https://www.nextflow.io/)
[![License: MIT](https://img.shields.io/badge/license-MIT-blue.svg)](LICENSE)

Long-read shotgun metagenomics (Oxford Nanopore R10.4.1, PacBio HiFi) for methane and nitrous-oxide cycling in environmental samples: soil, paddy fields, sediments, freshwater and marine water, wastewater, anaerobic digesters, compost and manure. A GHG module detects and quantifies CH₄/N₂O marker genes at read and genome level, and uses genome taxonomy to tell what a gene means in that environment (for example, mcrA in *Methanoperedens* oxidises methane rather than producing it).

## Why this matters

Methane (CH₄) and nitrous oxide (N₂O) from manure, rice paddies, wetlands and wastewater are made and
consumed by microbes. Most studies measure the gas, or count a few genes by qPCR. They cannot say which
organisms carry the genes, or whether a gene makes the gas or removes it.

This pipeline is built to link the microbiome to the emission. From one ONT long-read run per sample, it:

- counts the genes that make and consume CH₄ and N₂O (mcrA, pmoA/amoA, nirK, nirS, norB, nosZ) per Gb of
  DNA, with checks against database label errors and double-counted reads;
- places the genes in genomes (MAGs) and uses taxonomy to give each gene its role. For example, mcrA in a
  methanogen makes CH₄, but in *Methanoperedens* it removes CH₄;
- summarises production against consumption: a CH₄ balance index (mcrA vs pmoA + amoA, one family at read level) and an N₂O reduction index
  (nosZ vs nirK + nirS);
- tests these against measured CH₄/N₂O flux and same-extract qPCR, with expected directions fixed before
  the data are seen.

The goal is to move from "how much gas" to "which microbes, with which genes, drive it". That knowledge is
needed to design and check mitigation, such as manure management, additives, or microbial communities that
favour N₂O reduction or CH₄ oxidation.

What it does not claim: DNA shows genetic potential, not activity. A gene count is not an emission rate.
The link between genes and flux is tested, not assumed.

It wraps [nf-core/mag](https://nf-co.re/mag) and [nf-core/taxprofiler](https://nf-co.re/taxprofiler) and adds two custom stages: ONT preprocessing, and the GHG gene module.

> **Status: engineering-tested; read level validated on simulated environments and four real mock communities; nirS and nirK fail on two of the mocks, nirK also in two of four rebuilt environment panels, and mcrA, amoA (paddy) and norB (sediment) in one each. On PacBio HiFi reads of two real communities mcrA, amoA, nirS, norB and nosZ pass and nirK fails.** 51 of 56 requirements are tested with exact expected outputs, 4 partly, 1 untested ([audit](docs/audit.tsv)). All stages have run on three real samples, without GTDB-Tk ([full run](validation/full_run/RESULT.md)). Its biological accuracy is being tested under a pre-registered [validation study](validation/README.md); simulated results are in [docs/validation_status.md](docs/validation_status.md). Do not use its gene counts for publication claims until the gene you need shows **pass** in the table below, and re-run the `ghg` stage for any result from v0.6.1 or older: the counts have changed since ([changelog](CHANGELOG.md)).

## Workflow

![Workflow: validate and preprocess, then taxprofiler, nf-core/mag and the GHG gene steps (read level with the fold-back check, MAG level, environment link) and their outputs](docs/images/workflow.png)

The figure is drawn by `docs/images/make_workflow_figure.py` (also as [SVG](docs/images/workflow.svg) and [PDF](docs/images/workflow.pdf)). The same flow as text:

```text
 Raw long reads (Nanopore R10.4.1 or PacBio HiFi★,     Preset per environment (soil, paddy,
        │        samplesheet.csv)                      sediment, water, wastewater, digester,
        │      ┌───────────────────────────────────────────┐   compost, manure)
        └─────▶│ 0 VALIDATE  [validate]                    │            ┆
               │   samplesheet + hosts, all errors at once │            ┆
               └───────────────────────────────────────────┘            ┆
                                     ▼                                  ┆ preset
               ┌───────────────────────────────────────────┐            ┆
               │ 1 PREPROCESS  [preprocess]                │◀┄┄┄┄┄┄┄┄┄┄┄┘
               │   chopper QC (mean Q ≥ 10, length ≥ 1 kb) │
               │   host removal (minimap2, per sample)     │
               │   raw → qc_pass → host_removed            │
               └───────────────────────────────────────────┘
                                     │ clean reads + auto-generated samplesheets
          ┌──────────────────────────┼───────────────────────────────────────┐
          ▼                          ▼                                       ▼
 ┌───────────────────┐  ┌──────────────────────────────┐  ┌─────────────────────────────────────────┐
 │ 2 nf-core/        │  │ 3 nf-core/mag 5.5.0  [mag]   │  │ 4a GHG genes: read level                │
 │   taxprofiler     │  │   metaMDBG assembly          │  │    [ghg]  [ghg-reads]                   │
 │   [taxprofiler]   │  │   MetaBAT2 + SemiBin2        │  │   MAKE_GHG_DB  NCycDB+MCycDB+decoys     │
 │   Kraken2, Krona  │  │   → DAS Tool                 │  │   DIAMOND_READS  blastx, each strand ★  │
 └───────────────────┘  │   CheckM2, GTDB-Tk           │  │        │ hits                           │
           │            └──────────────────────────────┘  │        ▼                                │
           │                           ▼                  │   FOLDBACK_READS                        │
           │            ┌──────────────────────────────┐  │   hits on both strands vs own rev-comp  │
           │            │ 4b GHG genes: MAG level [ghg]│  │   fold-back → count once                │
           │            │   galah dereplication        │  │   inverted pair > ~500 bp → both count  │
           │            │   Prodigal → KofamScan       │  │        │                                │
           │            │   CoverM abundance           │  │        ▼                                │
           │            │   lineage role (GTDB):       │  │   GHG_READ_TABLE                        │
           │            │   methanogen vs ANME,        │  │   copy = region ≥ 50% of gene           │
           │            │   methanotroph vs ammonia    │  │   copies per Gb of clean reads          │
           │            │   oxidiser; methanogen       │  │   CH4 & N2O indices (pmoA+amoA)         │
           │            │   needs d__Archaea           │  │   guild per copy: mcrA, nosZ ★          │
           │            └──────────────────────────────┘  └─────────────────────────────────────────┘
           │                           │                            │                   │ per Gb +
           │                           │                            │                   │ indices
           │                           │                            │                   ▼
           │                           │                            │    ┌──────────────────────────┐
           │                           │                            │    │ 4c ENV_LINK (optional)   │
           │                           │                            │    │    [ghg]  [ghg-reads]    │
           │                           │                            │    │   genes/Gb + indices vs  │
           │                           │                            │    │   fluxes, chemistry,     │
           │                           │                            │    │   qPCR; within-env       │
           │                           │                            │    │   Spearman, bootstrap,   │
           │                           │                            │    │   BH q vs expectations   │
           │                           │                            │    └──────────────────────────┘
           │                           │                            │                   │
           ▼                           ▼                            ▼                   ▼
 (Taxonomic profiles:   (MAG × gene × role table:       (Read-level genes:      (Gene ↔ environment:
  taxprofiler/)          mag_ghg_genes.tsv,              ghg_reads_per_Gb.tsv,   env_associations.tsv:
                         mag_abundance.tsv,              ghg_reads_counts.tsv,   supported /
                         mag_ghg_sample_potential.tsv,   ghg_reads_calls.tsv.gz, contradicted /
                         mag_mapping_summary.tsv,        ghg_reads_indices.tsv,  below detection /
                         community potential %)          ghg/foldback/*.tsv,     not measured)
                                                         ghg_reads_guilds.tsv★,
                                                         report.html)

 ★ new in 0.7
```

| Stage | Command | Output |
| --- | --- | --- |
| 0. Validate | `./run_pipeline.sh validate` | Checked samplesheet; stops on any input problem |
| 1. Preprocess | `./run_pipeline.sh preprocess` | Clean reads, read retention by stage, samplesheets |
| 2. Read taxonomy | `./run_pipeline.sh taxprofiler` | Kraken2 profiles, Krona |
| 3. Assembly and MAGs | `./run_pipeline.sh mag` | Bins, CheckM2, GTDB-Tk |
| 4. GHG genes | `./run_pipeline.sh ghg` (`ghg-reads` without MAGs) | Copies per Gb; MAG gene table; community potential |

Genes covered: mcrA/B/G, acsB, pmoA/amoA, mmoX, hao, narG, napA, nirK, nirS, norB/C, nosZ, nrfA, nifH, ureC, dsrA/B ([list](assets/ghg_kos.tsv)).

## Supported environments

One run covers one environment, set by a preset; hosts can still differ per sample.

| Preset | Host removed by default | Note |
| --- | --- | --- |
| `soil`, `paddy_soil` | none (rice per sample for rhizosphere) | Few MAGs at 3–5 Gb; read-level counts carry the analysis |
| `sediment` | none | Watch ANME (mcrA = CH₄ oxidation) and sulfate reducers |
| `freshwater`, `marine` | none | Low biomass: sequence an extraction blank |
| `wastewater` | human | Remove human reads before sharing data |
| `anaerobic_digester`, `compost` | none | Set a host per sample if fed fresh manure |
| `manure_cattle`, `manure_pig`, `manure_poultry` | cattle, pig, chicken | Host-matched SemiBin2 models where available |

Details and how to add your own: [docs/usage.md](docs/usage.md#2-pick-a-preset-and-hosts).

## Quick start

```bash
git clone https://github.com/ZHYIP/ONT-GHG-Metagenomic.git
cd ONT-GHG-Metagenomic
nextflow run . -profile test,conda --outdir out_test   # does it work here? every step on 400 kB of made-up data, known answers
# 1. set PRESET and paths at the top of run_pipeline.sh (or as environment variables); host genomes in config/hosts.csv
# 2. fill assets/samplesheet_example.csv  (sample,group,fastq,host)
./run_pipeline.sh all
```

Databases, parameters and outputs: [docs/usage.md](docs/usage.md).

## How it is built and tested

Following [Munn & Grenier (2026)](https://www.biorxiv.org/content/10.64898/2026.09.11.751004v1), which found that coding agents produced plausible pipelines that all needed debugging and did not fully match a hand-built reference, this repository is developed **contract first and test-gated**:

| Practice from the preprint | Here |
| --- | --- |
| Miniature dataset with expected outputs | [tests/minidata](tests/minidata): known-by-construction reads; exact counts per stage and gene copies checked with real tools |
| Explicit stage semantics | Read stages `raw` → `qc_pass` → `host_removed`; per-Gb always on `host_removed` |
| Formal metadata schema | [bin/validate_samplesheet.py](bin/validate_samplesheet.py), all errors at once, before any work |
| Data-product contracts | [assets/contracts.yaml](assets/contracts.yaml), checked on real outputs |
| Resource propagation tests | Static check of every threaded tool + run-time check of `.command.sh` |
| `--help`, validate-only, negative tests | `--help`, `--stage validate`, [tests/negative](tests/negative) |
| Final audit checklist | [docs/audit.tsv](docs/audit.tsv): requirement → code → output → test → status |
| Staged plan with test gates; reusable agent skills | [docs/DEVELOPMENT.md](docs/DEVELOPMENT.md), gated CI, [AGENTS.md](AGENTS.md), [.claude/skills](.claude/skills/stage-gated-feature/SKILL.md) |

```bash
pytest -q tests                                  # G0 unit
nextflow lint main.nf nextflow.config            # G1 lint
bash tests/negative/run_negative_tests.sh        # G2 bad input stops early
bash tests/stub/run_stub_tests.sh                # G3 wiring of all stages
bash tests/minidata/run_minidata_test.sh         # G4 real tools, exact expected outputs
```

## Validation status

Criteria were fixed in [validation/acceptance_criteria.yaml](validation/acceptance_criteria.yaml) before any validation data were run. Status is tracked **per environment**; add a column per environment as results come in.

Read level: simulated environments (manure, paddy, sediment, wastewater, digester, a sealed genome-disjoint panel) and real reads: ZymoBIOMICS D6331 R10.4.1 reads, ENA ERR15316007 (study PRJEB88618, Warwick Medical School). MAG level: role logic on 24 genomes of known lineage and assembly of the D6331 reads, with substitute annotation (KofamScan, GTDB-Tk and CheckM2 not run). Three public mocks were scored once under rules fixed beforehand ([mocks](validation/mocks/README.md)); only D6322 is R10-class. Compared with outside tools on the same reads, the pipeline is ahead of a marker search and of two assemblers on a simulated panel, but **not better than BATH**, an HMM search on the reads ([comparison](validation/comparators/RESULT.md)). PacBio HiFi reads and a database of the sulfur cycle were tested the same way ([generality](validation/generality/scored/RESULT.md)): HiFi works for the genes named above, the sulfur database as published does not give usable counts. Numbers, causes of each failure and what is not verified: [docs/validation_status.md](docs/validation_status.md).

| Gene | Read level | MAG level | Paralog / clade | External (qPCR, flux) |
| --- | --- | --- | --- | --- |
| mcrA | pass in all 5 older sets; rebuilt panels: pass in manure, sediment, wastewater, **paddy precision fail** (1 false of 21 calls); real D6331 reads 4/4; HiFi 554/554, no false call | carrier at 1.6x: no MAG (read level only); role logic 6/6 | held-out lineage; methanogen calls 89/89 right, 27% unresolved; ANME 61/61 right, 13% unresolved | not yet tested |
| pmoA/amoA | pass as one family; rebuilt panels: pmoA pass in 4/4, amoA in 3/4 (**paddy precision fail**, 2 calls that the truth misses); split fails on the sealed panel; HiFi: amoA 116/116, pmoA not tested | role logic 13/13 with R33 (11/13 before) | pmoA vs amoA: **fail** at read level | not planned |
| nirK | rebuilt panels: pass in manure and wastewater, **paddy precision fail, sediment precision and recall fail**; older sets: manure recall fail; **real mocks MSA-1002 and MSA-1003 recall fail** (most missed copies are one gene with a doubtful truth label); HiFi: 245/247 and **10/50**, 38 of the 40 missed copies are that same gene | not yet tested | decoy rejection: open item (unsupported nirK-labelled DB entries) | not yet tested |
| nirS | pass in all 5 older sets and 4/4 rebuilt panels; real mocks: D6322 pass (55/55), **MSA-1002 and MSA-1003 precision fail** (all 59 calls that count as false lie on one gene whose function is unsettled); HiFi 135/135, no false call | not yet tested | — | not yet tested |
| norB | rebuilt panels: pass in manure, paddy, wastewater, **sediment recall fail**; real reads: D6331 487/487, mocks D6322 41/45, MSA-1002 217/218, MSA-1003 260/261; HiFi 584/584; older sets: paddy, sediment recall fail | both D6331 qNOR carriers recovered as MAGs (>= 99% complete) | — | not planned |
| nosZ | pass in 4/4 rebuilt panels; older sets 4/5 (manure precision fail, truth artifact); real mocks D6322 46/47, MSA-1002 50/50, MSA-1003 26/27; HiFi 264/268 | not yet tested | clade I 63/63 and II 73/73 right | not yet tested |

```mermaid
flowchart LR
    P["Pre-register criteria<br/>git tag criteria-v1"] --> W["D6331 R10.4.1 reads<br/>(public, ERR15316007)"]
    W --> M["Badread error model"]
    M --> S["Simulated communities per environment<br/>manure · paddy · sediment · wastewater<br/>planted hard cases"]
    S --> T1["Tuning half<br/>thresholds frozen"]
    T1 --> T2["Test half<br/>scored once"]
    W --> SC
    X["Public mocks, rules pre-registered<br/>Zymo D6322 · ATCC MSA-1002 · MSA-1003 (scored)"] --> SC
    Y["Public real samples (planned)<br/>digester · soil · activated sludge"] --> SC
    T2 --> SC{"Score vs criteria"}
    SC -->|pass| E["Own samples<br/>spike-in · qPCR · CH₄/N₂O flux"]
    SC -->|fail| U["Gene reported<br/>as unsupported"]
```

Data source: ZymoBIOMICS D6331 R10.4.1 reads, ENA ERR15316007 (study PRJEB88618, Warwick Medical School), sequenced for Benoit et al. (2026), *High-quality metagenome assembly from nanopore reads with nanoMDBG*, Nature Communications 17, [doi:10.1038/s41467-026-69760-y](https://doi.org/10.1038/s41467-026-69760-y). We did not sequence these reads; they give the error model for the simulated communities and the real-read test. The planned public soil set (ERR15289757) is from the same study.

## Repository layout

```
main.nf, nextflow.config     custom stages (preprocess, ghg)
run_pipeline.sh              driver for all four stages
bin/                         helper scripts used by the workflow
assets/                      GHG KO list, lineage roles, example samplesheet
config/                      nf-core/mag and taxprofiler settings, presets, hosts
config/presets.csv           one row per environment (binning model, default host)
config/hosts.csv             host key -> genome FASTA
assets/lineage_roles.tsv     GTDB lineages that change a gene's meaning
assets/contracts.yaml        output contracts (columns, stages, upstream inputs)
conf/test.config             resources for CI stub runs
docs/                        usage, development gates, audit table, publishing
tests/                       unit, negative, stub and real mini-run tests
AGENTS.md, CLAUDE.md         rules for coding agents working on this repo
validation/                  pre-registered criteria, protocol, scoring scripts
```

## Citation

If you use this workflow, cite it via [CITATION.cff](CITATION.cff) and cite the tools listed in [docs/usage.md](docs/usage.md#tools-to-cite).

## License

MIT, see [LICENSE](LICENSE). Databases (NCycDB, MCycDB, KOfam, GTDB, Kraken2) carry their own licenses.
