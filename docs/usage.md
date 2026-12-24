# Usage

Setup, databases, running each stage, and outputs. For the overview see the [main README](../README.md).

## 1. Install

```bash
# Nextflow (needs Java 17+)
curl -s https://get.nextflow.io | bash && mv nextflow ~/bin/
# Docker (Docker Desktop + WSL2 integration on Windows) or Singularity/Apptainer on HPC
# Conda/mamba for the custom stages, or -profile wave_docker
```

## 2. Pick a preset and hosts

**One run = one environment.** The preset sets the SemiBin2 binning model and the default host. Run different environments as separate projects; mixing soil and manure in one binning run hurts both.

| Preset | SemiBin2 model | Default host | Typical samples |
| --- | --- | --- | --- |
| `manure_cattle` | global | bos_taurus | Deep litter, slurry, lagoons |
| `manure_pig` | pig_gut | sus_scrofa | Pig slurry, lagoons |
| `manure_poultry` | chicken_caecum | gallus_gallus | Poultry litter |
| `compost` | global | none | Compost (set a host per sample if fresh manure) |
| `soil` | soil | none | Upland and agricultural soil |
| `paddy_soil` | soil | none | Bulk paddy soil; rhizosphere samples get `oryza_sativa` |
| `sediment` | global | none | Freshwater, estuarine, marine sediments; wetlands |
| `freshwater` | global | none | Lakes, rivers, reservoirs (filtered biomass) |
| `marine` | ocean | none | Seawater (filtered biomass) |
| `wastewater` | wastewater | homo_sapiens | Influent, activated sludge |
| `anaerobic_digester` | wastewater | none | Biogas digesters |

Edit or add rows in [config/presets.csv](../config/presets.csv); SemiBin2 accepts human_gut, dog_gut, ocean, soil, cat_gut, human_oral, mouse_gut, pig_gut, built_environment, wastewater, chicken_caecum and global.

**Hosts** are set per sample in the samplesheet's `host` column (a key from [config/hosts.csv](../config/hosts.csv)), fall back to the preset's default, and `none` skips removal. Within one environment hosts can differ, e.g. bulk vs rhizosphere paddy soil.

**Wastewater:** human reads are removed by default. Keep it that way before sharing data; human genetic material in sewage is personal data in many jurisdictions.

## 3. Databases (download once)

| What | Used by | Notes |
| --- | --- | --- |
| Host genome FASTA(s) | preprocess | Only for hosts you use; a prebuilt minimap2 `.mmi` also works |
| Kraken2 PlusPF | taxprofiler | Prebuilt indexes from the Langmead lab index page |
| CheckM2 DIAMOND db | mag | `checkm2 database --download` |
| GTDB-Tk r232 (~110 GB) | mag | Needed for the lineage roles in the GHG module |
| NCycDB + MCycDB protein FASTA and `id2gene` maps | ghg (reads) | GitHub `qichao1984/NCyc` and `qichao1984/MCyc`. Concatenate both FASTAs and both maps. Keep the homolog decoys in the FASTA |
| KOfam `profiles/` + `ko_list` | ghg (MAGs) | `ftp.genome.jp/pub/db/kofam/`; only the 22 KOs in [assets/ghg_kos.tsv](../assets/ghg_kos.tsv) are run. Releases before 2026-11-30 have no K28504 (amoA): it is skipped with a note, because K10944 covers amoA there |

## 4. Run

1. Samplesheet: `sample,group,fastq,host`, one gzipped FASTQ per sample (`cat` multiple runs first). `group` is the co-binning group (integers), usually one per site or system.
2. Set `PRESET` and paths at the top of `run_pipeline.sh`, or as environment variables so the tracked file stays unchanged (for example `PRESET=wastewater SAMPLESHEET=my.csv DB=/data/db OUT=/data/results ./run_pipeline.sh all`). Every setting there can be set this way, including `GHG_DMND` (a prebuilt DIAMOND database), `GHG_DIAMOND_BLOCK`, `ENV_METADATA`, `BINS_GLOB`, `CHECKM2_REPORT`, `GTDBTK_SUMMARY` and `RUN_DIR` (where Nextflow keeps `work/`). Then edit `config/hosts.csv`, `config/mag_params.yaml` and `config/taxprofiler_databases.csv`.
3. Set `resourceLimits` in `nextflow.config` to your machine.
4. Run stage by stage or all at once:

```bash
./run_pipeline.sh validate      # checks the samplesheet and hosts only; fix everything it lists
./run_pipeline.sh preprocess
./run_pipeline.sh taxprofiler
./run_pipeline.sh mag
./run_pipeline.sh ghg          # or: ./run_pipeline.sh all
```

Without MAGs (for example a soil or sediment run where you skip the mag stage), `./run_pipeline.sh ghg-reads` runs the read-level genes, and `ENV_LINK` if `ENV_METADATA` is set. `ghg` finds the CheckM2 and GTDB-Tk summaries under `results/mag`; if GTDB-Tk was run on its own it takes `gtdbtk.bac120.summary.tsv` and `gtdbtk.ar53.summary.tsv` together.

Help: `nextflow run main.nf --help`. Test gates without your data: see [DEVELOPMENT.md](DEVELOPMENT.md).

## 5. Outputs

| File | Content |
| --- | --- |
| `pipeline_info/samplesheet.validated.csv` | Samplesheet after validation: hosts resolved, paths absolute |
| `preprocess/read_retention.tsv` | Reads and bases per stage `raw`, `qc_pass`, `host_removed`, with fractions of raw (host share = 1 − host_removed/qc_pass) |
| `pipeline_info/trace_<stage>.tsv` | Per-task CPUs requested vs %CPU used; a threaded task near 100% CPU suggests threads did not propagate |
| `taxprofiler/` | Kraken2 reports, Krona, standardised taxon tables |
| `mag/` | Assemblies, bins, CheckM2, GTDB-Tk, MultiQC |
| `ghg/ghg_reads_per_Gb.tsv` | Marker gene copies per Gb of clean reads, per sample |
| `ghg/ghg_reads_indices.tsv` | Per sample: `CuMMO_pmoA_amoA_per_Gb` (pmoA + amoA, one family at read level), `CH4_balance_index` = log2((mcrA + 0.5) / (pmoA + amoA + 0.5)), `N2O_reduction_index` = log2((nosZ + 0.5) / (nirK + nirS + 0.5)), all per Gb. The CH₄ denominator includes ammonia oxidisers' amoA; use MAG roles to separate them. Empty for a sample with 0 host_removed bases |
| `ghg/ghg_reads_calls.tsv.gz` | Every collapsed read region and its gene call, with `counted` and, for uncounted target regions, `note` = `partial` (below the counting unit) or `foldback` (the same copy on the other strand of a fold-back read); input for validation scoring |
| `ghg/foldback/<sample>.foldback.tsv` | Reads with DIAMOND hits on both strands, each checked against its own reverse complement: `foldback` = 1 and `pal_start`..`pal_end` = the stretch that is its own reverse complement (one molecule read there and back); 0 = e.g. an inverted pair of gene copies, which all count |
| `ghg/mag_ghg_genes.tsv` | Each dereplicated MAG: GTDB taxonomy, lineage role, gene copies, functional flags |
| `ghg/mag_abundance.tsv` | MAG relative abundance (%) per sample |
| `ghg/mag_ghg_sample_potential.tsv` | % of clean reads (by MAG abundance) carrying each gene or flag, per sample; read alongside `mag_mapping_summary.tsv` |
| `ghg/mag_mapping_summary.tsv` | Per-sample `binned_pct` (summed MAG abundance), `unmapped_pct`, and `n_mags_detected` from CoverM |
| `ghg/env_associations.tsv` | With `--env_metadata`: each pre-registered expectation tested per environment and pooled (Spearman, within-environment site-bootstrap CI, within-environment permutation p, BH q, verdict) |
| `ghg/report.html` | Self-contained offline HTML run summary (read retention, read-level GHG genes & indices, fold-backs, and optional MAG & environment sections) |

## 6. Reading the genes across environments

A gene's meaning depends on who carries it. The MAG table resolves this with [assets/lineage_roles.tsv](../assets/lineage_roles.tsv); read-level counts cannot.

| Gene | Usually means | But in | Means instead |
| --- | --- | --- | --- |
| mcrA | Methane production | *Methanoperedens* (paddy, freshwater), ANME-1/2 (marine sediment) | Anaerobic methane **oxidation** |
| pmoA/amoA (one KEGG family) | Ambiguous at read level | Methanotroph lineages / Nitrosomonadaceae, Nitrososphaeria, comammox *Nitrospira* | CH₄ oxidation / NH₃ oxidation |
| pmoA in *Methylomirabilis* (NC10) | Aerobic methanotrophy | Paddy, freshwater sediment | Nitrite-dependent anaerobic CH₄ oxidation |
| dsrAB | Sulfate reduction | Sulfate-rich sediment, marine, brackish paddy | Competition that suppresses methanogenesis |
| nirK/nirS + norB without nosZ | Net N₂O source potential | — | — |

So a high read-level mcrA count in a paddy or marine sediment is **not** evidence of methane production until the MAG table or placement shows which lineages carry it.

### Memory

The read-level DIAMOND search uses DIAMOND's default block size (`--ghg_diamond_block 2.0`), which ran out of 15 GB on 5 Gb of R10 reads. On machines with less than about 32 GB, use `--ghg_diamond_block 0.5` (or raise `--ghg_diamond_chunks`); the search takes longer, and on a test panel (175,260 hits) the hits were identical to the default.

### Database labels

NCycDB and MCycDB carry some wrong target labels (multicopper oxidases labelled nirK, NirF/NirN labelled nirS) and some real NirK, NirS and NorB in their unlabelled decoy sets. `--ghg_relabel` (default `assets/ghg_db_relabel.tsv`) turns wrong targets into decoys (`non_target`), removes doubtful ones (`drop`), keeps fused ones with a condition (`min_aa:<N>`) and gives decoys that are proven to be the gene its label (`<gene>`, or `<gene>;min_aa:<N>` when fused). The table is built from the NCyc_100 + MCycDB_2021 release by `validation/scripts/audit_ghg_db.py`, using curated SwissProt names, the nine active-site residues of NirK, one published nirS clade that SwissProt lacks (denitrifying Campylobacterota) and each entry's nearest DB neighbours. **`nirS_unresolved`** is a row of its own in the read-level tables: 69 cytochrome d1 proteins that the databases call nirS, but that nothing proves or refutes (NirN and NirF share the fold and are no nitrite reductase). They are not in nirS and not in `N2O_reduction_index`. If that row is large next to nirS, say so when you report nirS. A fused entry is a real gene joined to other domains, such as a 659-aa NirK with cytochrome domains or a 1,064-aa NosZ-NosD; a read that matches only the other domains must not count, so hits to it need at least N aligned aa, enough to hold half of the gene. If you use another DB release, rebuild it (about 25 minutes on 4 CPUs, 16 GB of memory); IDs absent from your DB are ignored.

### Linking genes to environment data

Give `--env_metadata env.csv` to the ghg stage. Columns: `sample`, `environment` (preset or your own label), optional `site` (samples from one site are resampled together), then any numeric variables: CH₄/N₂O flux, pH, temperature, moisture, NH₄⁺, NO₃⁻, and same-extract qPCR copies (`qpcr_mcrA`, `qpcr_nirS`, `qpcr_nirK`, `qpcr_nosZ`). Every gene-table sample needs a row; all problems are reported at once. A hypothesis whose variable you did not measure (for example no qPCR) is reported as `not_measured`; if none of the hypothesis variables is a metadata column, the run stops (wrong file or a typo).

Expectations are pre-registered in [assets/env_hypotheses.tsv](../assets/env_hypotheses.tsv): edit and tag that file **before** looking at results. Verdicts:

| kind | verdict | meaning |
| --- | --- | --- |
| ecological | supported / contradicted / not_supported | DNA is potential, not activity: `not_supported` does not falsify the pipeline |
| qpcr | concordant (ρ ≥ 0.80) / weak / pipeline_falsified (ρ < 0.60) | thresholds from `validation/acceptance_criteria.yaml` `external_evidence` |
| both | not_measured (variable not in the metadata) / insufficient_n (< 8 samples) / below_detection (gene seen in < 50% of samples) | not tested |
| both | constant | the gene feature or the variable does not vary, so no rank correlation exists |

Pooled rows rank and permute within each environment, so a manure-vs-soil difference cannot create an association; compare environments by their own rows. Read-level counts are per Gb of clean reads, not per gram: for absolute links (copies per g, flux per m²) add a spike-in.

## 7. Things to know

- **Expectations by environment at 3–5 Gb:** manure, digesters and sludge yield many MAGs; soil and sediment yield few, so read-level counts carry the analysis there. See the detection floors in [validation/README.md](../validation/README.md).
- **Normalisation:** read-level counts are per Gb of clean bases. For per-gram values use a spike-in (protocol in `validation/PROTOCOL.md`).
- **Low-biomass samples (water, some sediments):** sequence an extraction blank alongside; contaminant reads can dominate.
- **Parameter names:** mag params come from the 5.x docs. Unknown names only warn, so check `nextflow run nf-core/mag -r 5.5.0 --help --show_hidden` before the first real run.
- **Compute:** GTDB-Tk needs roughly 64 GB RAM and ~110 GB disk; run stages 3–4 on HPC if your workstation is smaller.
- **ONT chemistry:** `OXFORD_NANOPORE_HQ` assumes R10.4.1 with sup basecalling. For R9.4.1 set `--ont_platform OXFORD_NANOPORE`.
- **Read length:** keep `min_len` at ~1 kb or more. Shorter reads cannot cover half of a 1.7 kb mcrA and lower detection.

## Tools to cite

nf-core/mag, nf-core/taxprofiler, Nextflow, chopper, minimap2, samtools, seqkit, DIAMOND, NCycDB, MCycDB, metaMDBG, MetaBAT2, SemiBin2, DAS Tool, CheckM2, GTDB-Tk, galah, Prodigal, KofamScan, CoverM, Kraken2.
