# Changelog

Format: [Keep a Changelog](https://keepachangelog.com/en/1.1.0/). Versions follow [SemVer](https://semver.org/).

## [Unreleased]

### Added
- `validation/scripts/benchmark_read_level.py` (R43): read-level benchmark for the publication plan. From the same DIAMOND hits and truth it scores the pipeline, the pipeline with DB curation, counting unit or fold-back rule switched off, all three off, and per-read best hit (the NCycDB/MCycDB profilers' counting rule), and reports called vs true copies per gene. With `--profiler-hits` it also scores the two published profilers end to end (`diamond blastx -k 1 -e 1e-4`). `score_read_level.py` exposes its scoring as `score()` for this; its command line is unchanged.
- `validation/scripts/run_benchmark_d6331.sh`: that benchmark on real D6331 R10.4.1 reads in one command, with KOfam truth genes and the scoring rules fixed in its header before any read was scored.
- `validation/scripts/build_sim_panel.py`, `validation/panels/kofam_truth_v1.tsv` and `run_benchmark_panel.sh` (R44): a simulated panel rebuilt from NCBI accessions by one command. Truth comes from KOfam, not from the NCycDB/MCycDB labels under test, and whole genomes are read evenly, look-alike genes included.
- `docs/publication_readiness.tsv`: what a Nature Methods submission needs, as checkable rows (P01 to P14) with the evidence that closes each one.
- `validation/PROTOCOL.md`: the validation protocol of 2026-10-30, word for word apart from the marked omissions, with what its dates can prove and a table of what was done differently. It replaces a placeholder.
- `docs/validation_status.md` section 11: first benchmark against the published NCycDB/MCycDB profilers, on a simulated panel with KOfam truth. The pipeline passes 6 of 7 genes (nirK fails on precision), the profilers none. On about 1 Gb of real D6331 reads the pipeline finds all 86 norB copies with no false call of any target gene; the profilers make 141 false calls.
- `validation/scripts/setup_machine.sh`: one command from a fresh Linux machine to everything the validation scripts need (tools at fixed versions, NCycDB + MCycDB, KOfam truth profiles), with every file checked by md5. `run_public_mock_stages.sh` and `diamond_in_blocks.py` run the public mocks in restartable stages where a job may not last for hours; code, rules and settings stay those of tag `mocks-v1`.
- First public mock scored, under the rules fixed at tag `mocks-v1` (`validation/mocks/zymo_hmw_d6322/scored/RESULT.md`): on 5 Gb of real D6322 reads nirS (55 of 55), norB (41 of 45) and nosZ (46 of 47) pass and no target gene has a false call.
- Second public mock scored under the same rules (`validation/mocks/atcc_msa1002_1003/scored_msa1002/RESULT.md`): on 5 Gb of MSA-1002 reads norB (217 of 218) and nosZ (50 of 50) pass, nirS fails on precision (33 calls that count as false, all on one database entry of unsettled function) and nirK on recall (134 of 367). The reads are below R10-class (median identity 0.959), so by the rules it counts neither for nor against the R10.4.1 claim. MSA-1003 is not scored yet.
- Third public mock scored (`validation/mocks/atcc_msa1002_1003/scored_msa1003/RESULT.md`): on 5 Gb of MSA-1003 reads norB (260 of 261) and nosZ (26 of 27) pass; nirS fails on precision (26 false calls, the same database entry as on MSA-1002) and nirK on recall (6 of 74; all 68 missed copies are one gene whose truth label is doubtful). Reads below R10-class again (median identity 0.961). With all three mocks scored, open item 2 is decided by its fixed rule: the unsupported nirK entries keep their label.
- `validation/external_evidence/` (R28, R30): a search of public data for per-sample qPCR and gas flux next to shotgun reads, with inclusion rules fixed before the search and test rules fixed before any read. No public dataset can replace qPCR on the same extract as long reads. One wetland dataset (N2O flux, short reads, not blind) can test the database and its curation. `external_metadata.py` loads the published tables, `spearman_sample_size.py` shows why 20 samples are needed.
- `validation/foldback_survey/` (P07; R37, R38): plan, 51 checked public runs, script and tests for a survey of fold-back reads in public ONT metagenomes. The definition, the run list and the rule for the answer are fixed before any read of these runs was tested; no result yet.
- Fold-back survey result (P07; `validation/foldback_survey/README.md` section 10): in 45 public ONT metagenomes the median share of bases read twice is 0.38 %, and 11 runs have 1 % or more (highest 11.4 %). By the rule fixed beforehand this is a finding, not a footnote. Where other reads cover the turn, 98 % of the turns do not exist in the genome, so these reads are artefacts. The cause (kit, basecaller) cannot be told from public records.
- `validation/scripts/run_comparators.sh`, `comparator_calls.py` and `benchmark_read_level.py --outside-calls` (R46): outside tools scored on the same reads and truth as the two benchmarks: DIAMOND on the Greening lab markers with MEGAN-LR's counting rule, metaFlye and metaMDBG with METABOLIC's models, and BATH on the reads. Rules, versions and the wording for "not better than" are fixed before any run.
- Result of that comparison (P05; `validation/comparators/RESULT.md`, `comparator_verdict.py`): on the simulated panel the pipeline is **not better than BATH** with the loose cutoffs (same F1 for 4 of 7 genes; the pipeline is better for nirK and norB) and is ahead of the marker search and of both assemblers. On real D6331 reads, where only norB can be judged, it is not better than the marker search at half coverage or the assemblers: all find 86 of 86 copies without a false call.
- `validation/max_hsps/`: rules and scripts for a whole-sample test of DIAMOND's `--max-hsps 0`, fixed before any of its searches; no result yet.
- `validation/reanalysis/` (P06): rules, ten drawn studies (60 runs) and scripts to measure how label errors of NCycDB and MCycDB change gene counts in published data. The same hits are counted with the original and the corrected labels, and NCBI's CDD judges the changed labels as a third source. The rule for "small" and "large" is fixed before any read is searched; no result yet.
- Four environment panels (P04; `validation/panels/env_{manure,paddy,sediment,wastewater}_v1.tsv`, `make_env_panels.py`): 41 to 45 complete genomes each, chosen by rule, with uneven depths and KOfam truth. They replace the simulated sets of `docs/validation_status.md` sections 2 and 3, which cannot be rebuilt. Genomes, truth genes, rules and the failures expected in advance are fixed before any read is simulated; no result yet.
- `validation/guilds/` (P09, R47): a guild call for each counted mcrA copy (methanogen, ANME, alkane oxidiser) and nosZ copy (clade I, clade II, haloarchaea), or "unresolved". 163 reference proteins whose group comes from the organism or a published tree, a margin of 0.19 fixed on the references alone, validation rules and scorer. Not in the pipeline and not validated yet. A lineage without a reference can be called wrong: with all ANME-1 left out, 48 of its 80 fragments got a guild and none was right.
- `ghg_reads_counts.tsv`, `ghg_reads_per_Gb.tsv`: new row `nirS_unresolved`, cytochrome d1 proteins that the databases call nirS and that nothing proves or refutes (R32). It is in no index.
- Environment panels scored once (P04; `docs/validation_status.md` section 13): manure and wastewater pass; paddy fails on mcrA, amoA and nirK, sediment on nirK and norB; 23 of 28 gene checks pass, against 1 for the published profilers. Guild calls (P09, R47): both nosZ clades and methanogen mcrA reach their marks; ANME is untested.
- `-profile test` and `--stage all` (R48): preprocess and ghg in one run, and one command that runs every process on 400 kB of shipped data with known answers.
- `-profile docker`, `singularity` and `apptainer` (R49): every process names a pinned container; one small image (`containers/`) serves the steps that no public image covers. The image is not published yet and no container has been run yet: the GitHub workflow "Containers" does both.
- `scripts/build_curated_db.sh`: downloads NCycDB and MCycDB, checks every file, joins them and writes the corrected label map. `nextflow_schema.json` and `docs/parameters.md` describe every parameter; `docs/try_it.md` and an issue form are for outside testers; `docs/publishing.md` has the release steps (P11 to P13).
- `pipeline_info/run_info_<stage>.txt`: versions, commit, command and duration of a run, for methods sections and bug reports.

### Known problem
- **nirK fails in paddy and sediment** (precision 0.63 and 0.70, sediment recall 0.66) and on the older simulated panel (precision 0.88, criterion 0.90). The database lacks one archaeal nirK, and a broken gene is counted as whole.
- Two similar or identical copies of a gene side by side on one read, on the same strand, can be counted as one, because DIAMOND reports one hit region per database protein. `--max-hsps 0` finds both in a first test and is the planned fix (`docs/validation_status.md` section 13).

### Fixed
- `mock_report.py`: the abundance slope adds 0.5 to true copies as well as to counted ones; before, a perfect count gave a slope below 1 when copies were few. Repaired after the environment panels were scored, so both results are reported: manure and paddy go from fail to pass, no gene or mock verdict changes.
- **Copies per Gb count each base once** (R45). A fold-back read counted its genes once, but all its bases stayed in the denominator, so copies per Gb were too low by the share of bases read twice (median 0.4 % in 45 public ONT metagenomes, highest 11.4 %). `ghg_foldback.py` now measures that share on 20,000 reads per sample chosen at random (`--ghg_foldback_sample`; 0 turns it off), `ghg_reads_summary.tsv` shows it (`returned_share`, `unique_Gb`), and `ghg_reads_per_Gb.tsv` and the indices use `unique_Gb`. **Per-Gb values rise slightly: re-run the ghg stage.** Counts and gene ratios do not change. Takes about 3 minutes for 5 Gb.
- **DB curation corrected after the three public mocks were scored** (R32; `docs/validation_status.md` section 12). 222 real norB that MCycDB files as "amoA homolog" no longer act as decoys; 68 fused nirK that had been dropped count again and 44 unlabelled nirK are found, because a complete copper active site now proves nirK below 35% identity; On the four environment panels, which the correction had never seen, it finds 49 more true copies (1,221 to 1,270) and makes 18 fewer false calls (79 to 61). nirS of denitrifying Campylobacterota is no longer rejected as NirF; 69 nirS entries that only vouch for each other are counted apart (`nirS_unresolved`). The simulated panel and D6331 results do not change. **Read-level nirK and norB values can rise and nirS can fall: re-run the ghg stage.** The DIAMOND database does not change.
- `audit_ghg_db.py`: when NirN was the best hit of an entry but too weak to count, an even weaker NirF hit was taken as proof (6 nirS entries).
- **MAG table missed ammonia oxidisers with a current KOfam** (R19, R23). KOfam of 2026-11-30 moved amoA from K10944 to its own KO, K28504, which the pipeline did not search. `assets/ghg_kos.tsv` now has K28504, counted in the same `pmoA-amoA` column. With the real profiles on 10 known pmoA or amoA genomes, 4 ammonia oxidisers that had 0 copies and no role now get both (*Nitrosomonas europaea*, *Nitrosospira multiformis*, *Nitrospira inopinata*, *Nitrosopumilus maritimus*); the 5 methanotrophs keep their counts. *Nitrososphaera viennensis* is still missed: its amoA scores 260.0, under KOfam's threshold of 273.23. Re-run the MAG stage if you used KOfam of 2026-11-30 or later.
- **DB curation dropped real genes for being long** (R32). Rule B removed all 160 entries longer than 1.5x the usual gene, although many are the gene fused to other domains. 83 of them (nirK 75, norB 6, nosZ 2), where SwissProt proves the gene, are now kept with the new action `min_aa:<N>` in `assets/ghg_db_relabel.tsv`: a hit counts only if it is long enough to hold half of the gene, so a read with only the other domain does not count. On the simulated panel nirK misses 12 copies instead of 18 and nosZ 3 instead of 8, with no new false call; D6331 results do not change. **Read-level nirK, nosZ and norB values can rise: re-run the ghg stage.** The DIAMOND database does not change. The panel led to this fix, so it cannot judge it.
- **Public mocks: wrong reference strains** (found before any read was downloaded). The RefSeq records ATCC lists for MSA-1002/1003 are another strain in 6 of 20 cases and suppressed in two; `strains.tsv` now names the assembly of each ATCC strain, and `fetch_mock_refs.py` downloads exactly that one from eutils and stops if its length is wrong. References, truth genes and the unsupported nirK list are committed; `run_public_mock.sh` downloads reads only after that point (`validation/mocks/README.md`).
- `run_public_mock.sh` could not have finished: it called rasusa with an option that does not exist and stopped on the header of any large FASTQ. It also never checked ENA's md5. Fixed; `NF_RESOURCES` lowers the pipeline's memory request on small machines.
- **NirN was counted as nirS** (R32). NCycDB/MCycDB label a family of NirN proteins (heme d1 synthesis) as nirS, and the curation did not know them because SwissProt files NirN as "Dihydro-heme d1 dehydrogenase". It is now a named decoy like NirF, counted only at >= 40% identity, the bar NirS itself has to meet; 23 more nirS entries become decoys. On simulated reads over the nirS and nirN genes of three bacteria outside every panel, false nirS calls fall from 43 to 1 and all 105 nirS copies found before are still found. **Read-level nirS values can fall: re-run the ghg stage.** The simulated panel and D6331 results do not change.
- The curation table can be rebuilt with one command from NCBI's SwissProt database: before the NirN change, the 886 rows outside rule B came out identical. The old header named 8,148 labelled SwissProt entries; NCBI's database of 2026-10-22 gives 398, or 399 with NirN. `audit_ghg_db.py` now searches neighbours only for the entries whose outcome can depend on them (19,232 of 111,798), which takes about 13 minutes on 4 CPUs.
- `mag_ghg_table.py` counts a protein once per gene, whatever number of its KOs it passes (*Methylococcus capsulatus* pmoA passes both K10944 and K28504).
- `PREP_KOFAM_SUBSET` runs `bin/kofam_subset.sh`: a KO marked `optional` in `ghg_kos.tsv` (K28504 only) is skipped with a note when the KOfam release does not have it; any other missing profile still stops the run.
- `make_read_truth.py` placed every `-strand` read of Badread 0.6.0 on the wrong strand: that release changed what the coordinates in read names mean. The script now compares the reads with the reference to tell which system a file uses, and stops if it cannot (`--minus-coords` overrides).
- KOfam truth had no amoA: KOfam of 2026-11-30 gives amoA its own KO, K28504, and K10944 is now pmoA alone. Truth tables use both, and `build_sim_panel.py` stops when KOfam misses a known pmoA or amoA carrier, unless the panel table lists the miss (`kofam_miss`; one case, *Nitrososphaera viennensis* amoA).
- The pre-registration steps tagged the latest commit as `criteria-v1`; they now tag the commit that fixed the criteria and say when the tag was made.
- `annotate_mock_refs.py` prefixed contig names that `fetch_mock_refs.py` had already prefixed (`X__X__contig`), so no truth gene of a public mock would have matched a read. No mock had been scored yet.

## [0.6.1] - 2026-12-22

Values from 0.6.0 change in two places only: a clean sample with no target hits now gets 0 indices in `ghg_reads_indices.tsv` (it was blank), and pooled (`all`) ENV_LINK confidence intervals change because the site bootstrap is now stratified by environment. Read-level tables now list samples sorted by name. Runs with numeric sample IDs such as `01`, which stopped with an error in 0.6.0, now run. New outputs: `ghg/mag_mapping_summary.tsv` and `ghg/report.html`.

### Fixed
- `ghg_indices.py` / `ghg_read_counts.py` (R09, R40): fixed a vacuous `.all()` bug on 0-gene runs that left `ghg_reads_indices.tsv` empty (`NaN`) for clean samples with 0 target hits instead of `0.0`; `--read-stats` now keeps `sample` as string so numeric sample IDs (`01`, `100`) match cleanly; `--hits` files are sorted by sample name for deterministic column/row order.
- `ghg_env_link.py` (R30): site bootstrap in pooled (`all`) mode now resamples sites within each environment so no bootstrap replicate drops an environment.
- `ghg_env_link.py` (R30): `--metadata` keeps `sample` as text, so numeric sample IDs (`01`) match the gene table; before, such a run stopped with "samples in the gene table without metadata". The stratified bootstrap was changed before any ENV_LINK result was recorded; a new test checks that every replicate keeps every environment with its own number of sites.
- `ghg_report.py` (R42): sample IDs stay text, so `01` is shown as `01`, not `1`. Without `--version` the title shows no version (it showed a fixed 0.6.0).

### Added
- `ghg/mag_mapping_summary.tsv` (R41): `MAG_GHG_TABLE` / `bin/mag_ghg_table.py` preserves CoverM's `unmapped` row and reports per-sample `binned_pct`, `unmapped_pct`, and `n_mags_detected` so MAG potential is read alongside the binned read fraction.
- `ghg/report.html` (R42): new 1-CPU `GHG_REPORT` process (`bin/ghg_report.py`) generates a self-contained offline HTML run summary (read retention, read-level GHG genes & indices, fold-backs, and optional MAG & environment sections), verified by `tests/check_contracts.py` (`format: html`).

### Changed
- Redesigned the 0.6.0 README workflow figure (`docs/images/make_workflow_figure.py` and `workflow.{png,svg,pdf}`) and matching plain-text diagram in `README.md` with balanced box heights, `./run_pipeline.sh` stage badges (including `ghg-reads`), colour-blind-friendly styling, the `d__Archaea` methanogen rule, all MAG and environment-link outputs, and explicit `per Gb + indices` flow into `ENV_LINK`.
- Workflow figure and text diagram: the environment link (4c) shows both stages that run it, `ghg` and `ghg-reads` (it showed `ghg` only; `run_pipeline.sh` passes `ENV_METADATA` to both).
- Version 0.6.1 in `nextflow.config` and `CITATION.cff`. Workflow figure title 0.6.1; it and the text diagram mark `mag_mapping_summary.tsv` and `report.html` as new, and the legend reads "new in 0.6" (0.6.0 and 0.6.1 additions).

## [0.6.0] - 2026-12-21

Re-run any ENV_LINK or read-level result from 0.5.0 that uses `CH4_balance_index` (its denominator is now pmoA + amoA) or that had overlapping hits with equal bitscore (new tie rule). The pre-registered hypotheses are fixed at tag `env-hypotheses-v1`.

### Fixed
- `validation/scripts/run_mag_validation.sh` looked for MAGs in `ghg/mags/`, but `DEREPLICATE_MAGS` publishes them in `ghg/mags/reps/`, so the script always stopped with "no dereplicated MAGs". It now reads `ghg/mags/reps/` and decompresses plain and gzipped bins alike; `score_mags.py` reads gzipped bins and names `m1.fa.gz` as `m1` (it was `m1.fa`, which never matched `mag_ghg_genes.tsv`).
- Threads (R13, R14): `seqkit stats` after QC and host removal gets `-j ${task.cpus}`, `samtools fastq` gets `-@ ${task.cpus}` (was a fixed 2). G0 now checks `seqkit stats`, `samtools fastq`, `pigz` and `ghg_foldback.py`; G4 checks `seqkit stats`, `samtools fastq` and `pigz` at run time.
- `ghg_read_counts.py` (R09): a sample with hits but no read stats stops the run with its name (it wrote NaN per Gb); a sample with 0 host_removed bases, such as an extraction blank, gets an empty per-Gb value, never inf; overlapping hits with equal bitscore are broken by identity, then DB id and position, so the call no longer depends on the order DIAMOND wrote them in. Validation results from earlier versions were not re-run with this tie rule.
- `read_retention.py` (R06): a sample with no raw reads gets fractions 0.0 instead of NaN. (seqkit 2.8.2 writes a row of zeros for an empty file, so such a sample already kept all three stages.)
- `mag_ghg_table.py` (R19, R20): `methanogen = 1` now needs a `d__Archaea` GTDB lineage; an unclassified or bacterial bin with mcrA stays `mcr_carrier = 1` only. `--gtdbtk` takes several summaries (`gtdbtk.bac120.summary.tsv gtdbtk.ar53.summary.tsv`); genome names lose `.fa`/`.fna`/`.fasta`/`.gz` before joining; CoverM sample columns lose `.fastq`/`.fq`(`.gz`) and `.clean`. The pipeline still passes one `--gtdbtk_summary` file (nf-core/mag writes a merged one).
- `ghg_env_link.py` (R30): a hypothesis whose variable is not in the metadata (for example no qPCR) is reported `not_measured` with n = 0 instead of stopping the run; the run stops only if none of the hypothesis variables is a metadata column. A constant feature or variable (no rho) is reported `constant`; it was `weak` (qpcr) or `not_supported` (ecological).
- `KOFAMSCAN` crashed when Prodigal called no protein in a bin (`hmmsearch`: "Sequence file is empty"); it now writes an empty table and the bin gets zero gene copies.
- `mag_abundance.tsv` and `mag_ghg_sample_potential.tsv` list samples in sorted order; CoverM writes them in read-file order, which followed task completion, so the column order could change between runs.

### Added
- Contracts carry value rules (`assets/contracts.yaml`, checked by `tests/check_contracts.py`, R16): `counted` in {0, 1} and `note` in {"", partial, foldback} in the calls table, no inf in `ghg_reads_per_Gb.tsv`, finite retention fractions, and the `env_associations.tsv` verdict vocabulary.
- G4 runs the MAG level and `ENV_LINK` with real tools (R16, R18–R24). `tests/minidata/make_minidata.py` also writes seven gzipped bins made from the read-source contigs, so the existing reads give CoverM its coverage and the read-level data stay byte-identical: `M_methanogen` (mcrA), `M_methanogen_dup` (~99% ANI, less complete: galah must keep `M_methanogen`), `M_anme` (two mcrA copies, *Methanoperedens*), `M_denit` (nirK), `M_decoy` (a 65% identity mcrA homolog), `M_low` (40% complete: dropped) and `M_nogenes` (a stop codon in every frame: no protein). It also writes CheckM2 and GTDB-Tk stand-ins, a 2-KO KOfam subset (single-sequence HMMs built with `hmmbuild`, thresholds placed between the true and decoy scores) and `env_metadata.csv`. `check_minidata.py` checks exact reps, gene copies, roles, flags, the CoverM zero pattern, sample potential = carriers x abundance, the `ENV_LINK` verdicts, and threads reaching galah, KofamScan and CoverM; `check_contracts.py` checks all 12 contracts. `tests/environment.yml` gains prodigal 2.6.3, kofamscan 1.3.0 and coverm 0.7.0. Audit: 33 of 38 rows tested (was 25).
- `run_pipeline.sh` (R39): every setting can be set from the environment instead of editing the tracked file (`PRESET=wastewater DB=/data/db ./run_pipeline.sh all`), including the new `GHG_DMND` (prebuilt DIAMOND db), `GHG_DIAMOND_BLOCK`, `ENV_METADATA`, `CHECKM2_REPORT`, `GTDBTK_SUMMARY` and `RUN_DIR`. New stage `ghg-reads` runs the read level without MAGs; `ghg` without bins now says so. When nf-core/mag's merged GTDB-Tk summary is absent, `gtdbtk.bac120.summary.tsv` and `gtdbtk.ar53.summary.tsv` are used together; `--gtdbtk_summary` takes a comma-separated list, and G4 now passes the two per-domain summaries.
- `ghg/ghg_reads_indices.tsv` (R40): per sample, `CuMMO_pmoA_amoA_per_Gb`, `CH4_balance_index` and `N2O_reduction_index`, computed from unrounded per-Gb values by the new `bin/ghg_indices.py`, which `ghg_env_link.py` now also uses, so the table and the environment tests share one definition. G4 checks all three against values computed from `expected.json`.

### Changed
- Version 0.6.0 in `nextflow.config` and `CITATION.cff`. README workflow figure and text diagram show the indices step and `ghg_reads_indices.tsv`; `FOLDBACK_READS` is no longer marked new.
- `CH4_balance_index` is now log2((mcrA + 0.5) / (pmoA + amoA + 0.5)); it was log2((mcrA + 0.5) / (pmoA + 0.5)). Reads cannot split pmoA from amoA reliably, so the two count as one copper membrane monooxygenase family. The denominator therefore includes ammonia oxidisers' amoA; MAG roles separate them. This was changed before any `ENV_LINK` result was looked at; the definition is in `assets/env_hypotheses.tsv` and `bin/ghg_indices.py`.
- README workflow figure redrawn as a top-down flow that shows each read-level step (DIAMOND, `FOLDBACK_READS`, `GHG_READ_TABLE`) and every output (`docs/images/make_workflow_figure.py`).
- README workflow diagram is now plain text instead of Mermaid, with the same steps as the figure.
- README: "Why this matters" section; validation diagram names the D6331 reads as public (ERR15316007) and marks public real samples as planned; the Munn & Grenier (2026) sentence now follows its abstract; the status line asks to re-run results from v0.3.0 and v0.4.0.
- Docs name the source of the D6331 reads: ZymoBIOMICS D6331 R10.4.1 reads, ENA ERR15316007 (study PRJEB88618, Warwick Medical School), sequenced for Benoit et al. (2026, Nature Communications, nanoMDBG); README, `docs/validation_status.md` and `validation/README.md` cite it, and the soil set ERR15289757 is credited to the same study.
- README validation diagram: the D6331 reads appear once, feeding both the error model and the scoring; the second public-mock node now names the pre-registered mocks (D6322, MSA-1002, MSA-1003, planned). `CITATION.cff` ORCID is active.
- `validation/README.md`: the MAG-level scorer (`score_mags.py`) and role-accuracy scorer (`check_roles.py`) are ticked as built.

## [0.5.0] - 2026-12-10

### Added
- `FOLDBACK_READS` and `bin/ghg_foldback.py` (R38, below); `mappy` 2.28 joins the test environment. `tests/check_contracts.py` checks per-sample outputs (`{sample}` in a contract path).
- Workflow figure (`docs/images/workflow.{png,svg,pdf}`, drawn by `make_workflow_figure.py`) shown in the README, including the fold-back step.
- Public mock communities, pre-registered (`validation/mocks/`): ZymoBIOMICS HMW D6322 and ATCC MSA-1002/1003 real
  reads, with scoring rules fixed before any read is run. Truth genes come from KofamScan on the references,
  independent of NCycDB/MCycDB. New scripts: `run_public_mock.sh`, `fetch_mock_refs.py`, `annotate_mock_refs.py`,
  `mock_report.py` (precision on aligned reads, recall above the LOD, abundance, the fold-back rule, open item 2),
  `list_unsupported_nirk.py`. The mocks also carry the pre-registered test of the nirK decoy rule (open item 2).

### Changed
- Fold-back reads count once, detected from the read sequence (R37, R38). A fold-back read is one molecule read there and back: a stretch of it is followed by its own reverse complement, so a gene in that stretch shows once on each strand. New step `FOLDBACK_READS` (`bin/ghg_foldback.py`) takes the reads with DIAMOND hits on both strands and aligns each to its own reverse complement (minimap2 via `mappy`, forward strand only). A stretch whose reverse-complement partner is itself is a fold-back. Inside it, per gene, at most max(+ strand, - strand) regions count. Everywhere else every copy counts, so two real copies in opposite orientation (an inverted pair) both count. Output `ghg/foldback/<sample>.foldback.tsv`. A fold-back whose return half is too noisy to align is missed and counts twice (as in 0.4.0). Two inverted copies less than ~500 bp apart look like a fold-back and count once, whether identical or ~80% identical (simulated reads with 4% errors: flagged at spacers <= 300 bp, about half at 400 bp, never at >= 500 bp; `test_ghg_foldback_inverted_pair_spacer_limit` pins a 150-bp pair as flagged and a 2-kb pair as not). The mock runner's re-count for the nirK decoy test now passes `--foldback`, so both of its runs treat fold-backs alike.
- The first version of this rule (in the unreleased 0.5.0 candidate) applied max(+, -) to every read. Pre-release testing on the stored validation calls showed it removed 2 false calls (D6331 norB, simulated sediment mcrA) but also 3 true nirK copies: reads holding both copies of an inverted nirK pair of *Nitrospira moscoviensis* (NZ_CP011801; gene orientation from NCBI) in the MiCoDa-shaped agsoil_90, fwsed_50 and sludge_90 communities (recall 0.950 -> 0.942, 0.889 -> 0.867, 0.912 -> 0.904; no verdict changed). The sequence-based rule keeps those copies. On D6331 it still removes the false norB call: the read (ERR15316007.2832720/1, fetched from SRA) aligns to its own reverse complement over 3-3535 of 3,539 bp at 96% identity, so it is flagged and D6331 norB becomes 487/1/0, precision 0.998 (was 0.9959). The simulated sediment mcrA read was not kept, so that case stays open.
- `ghg_reads_calls.tsv.gz` gains a `note` column: `partial` (below the counting unit) or `foldback` for uncounted target regions.
- R37/R38 come from the validation data (D6331, the simulated sediment panel and the MiCoDa-shaped communities), so those sets no longer test them independently; the public mock communities, scored under rules fixed before the run, are the independent test.

### Fixed
- The G0 DIAMOND fold-back test (`test_diamond_strand_convention_and_foldback`) did not always exercise the fold-back: with two identical halves, which half a DB entry picks is a tie, and when both picked the forward half the read showed one strand only. The return half now carries its own errors and the DB a close homolog of it, so the read shows both strands on every run; the test also holds an inverted pair that must count twice.
- G4 (`tests/minidata/check_minidata.py`) failed on some machines: on the fold-back read S2_m5 the mini DB's single mcrA protein is hit by one half and the other half's best hit can be the decoy, so S2 showed 3 non_target regions, not 2. Pipeline counts were right (one mcrA copy counted); the check now counts decoy regions outside S2_m5 and requires S2_m5 to count exactly one mcrA copy, with any other region either a `foldback` mcrA or non_target (R37).
- `docs/validation_status.md` named a commit (`2a7c426`) that is not in the published history; it is `a9101c2`.
- `bin/ghg_env_link.py` left every tested hypothesis without a verdict under pandas >= 3, which stores the pending `None` verdict as NaN; it now checks `pd.notna`. The pipeline's own conda environments pin pandas 2.2 and were not affected; running the script with pandas 3 (or CI's G0 job, which installs the latest pandas) was (R36).

## [0.4.0] - 2026-12-09

### Changed
- Counting unit is now enforced: a read region counts as a gene copy only if its aligned span covers >= `--ghg_min_gene_frac` (0.5) of the gene's canonical protein length (`assets/ghg_gene_lengths.tsv`). `--subject-cover 50` is relative to the matched DB entry, and most NCycDB/MCycDB entries are amplicon fragments, so reads holding a small part of a gene were counted: on simulated R10 panels this was up to 58% of nirK and 62% of nosZ calls (manure) and 1-39% elsewhere. Partial regions stay in `ghg_reads_calls.tsv.gz` with `counted = 0` (new column) (R31).
- NCycDB `amoA_A`/`amoA_B` and MCycDB `amoA` are reported as one gene `amoA` (`assets/ghg_gene_aliases.tsv`), matching the criteria key; previously NCycDB amoA calls fell outside validation scoring (R31).
- `score_read_level.py` scores only counted regions.
- DB label curation: `--ghg_relabel` (default `assets/ghg_db_relabel.tsv`) applies a per-entry curation table before collapsing: entries contradicted by independent evidence become decoys or are dropped, and unlabelled entries with curated target evidence get the target label. The table comes from the new `validation/scripts/audit_ghg_db.py` (curated SwissProt names plus each entry's 10 nearest DB neighbours; never validation genomes or reads). It removes a multicopper oxidase labelled nirK (`634452.APA01_19230`), NirF/NirN labelled nirS and a 1,064-aa "nosZ", and labels 143 unlabelled NirK/NirS/McrA entries (e.g. methanotroph NirK such as `WP_051604114.1`) that outscored the labelled entries on those organisms' reads. Neighbour evidence never overrides a same-gene SwissProt match (otherwise reviewed NorB `Q59647` is dropped because its nearest DB entries are oxidase decoys) (R32).

### Added
- `--ghg_diamond_block` / `--ghg_diamond_chunks` (DIAMOND `-b` / `-c`; defaults 2.0 / 4 = DIAMOND's own). With the default block size DIAMOND ran out of memory on 5 Gb of real R10 reads on a 15 GB machine; `--ghg_diamond_block 0.5` fits (R34).
- `assets/lineage_roles.tsv`: *Methylocapsa* (aerobic methanotroph) and *Nitrosococcus* (gammaproteobacterial AOB). Both were reported as `CuMMO_unresolved`; found by a 24-genome role panel of known lineage (22/24 before, 24/24 after) (R33).
- `--env_metadata` (ghg stage): `ENV_LINK` / `bin/ghg_env_link.py` relates read-level gene abundance to environment metadata (fluxes, soil/water chemistry, same-extract qPCR) per environment and pooled, against pre-registered expectations in `assets/env_hypotheses.tsv`. Pooled tests rank and permute within environment; CIs bootstrap over sites; BH q per environment. qPCR rows apply `external_evidence` from the acceptance criteria (`pipeline_falsified` below 0.60). amoA merges the NCycDB (`amoA_A`, `amoA_B`) and MCycDB (`amoA`) labels. New output `ghg/env_associations.tsv` (R30).

### Fixed
- `make_read_truth.py` counted a gene copy twice on fold-back reads (the two halves of one molecule align to opposite strands of the same locus): on the real D6331 run this was 5 of 496 truth rows and turned 4 correct single calls into misses (mcrA recall 0.80 -> 1.00, norB 0.994 -> 1.00 once fixed). Each copy now counts once per read (R35).
- `validation/scripts/make_read_truth.py --mode badread` placed every `-strand` read at the wrong coordinates: Badread samples those reads from the reverse complement, so `s-e` maps to forward `[L-e, L-s)`. It now requires `--reference` (contig lengths) and also unwraps reads that run past the end of a circular contig. On 65k Badread reads the old truth disagreed with an independent truth for 16% of gene observations (windows centred on genes; larger on whole genomes); the fixed one agrees 100% (R29).

## [0.3.0] - 2026-10-30

Development method adopted from Munn & Grenier 2026 (bioRxiv 10.64898/2026.09.11.751004): contract first, test-gated.

### Added
- `--stage validate`, `--help`, and `bin/validate_samplesheet.py` (schema, all errors at once, path resolution).
- `preprocess/read_retention.tsv` with fixed stages `raw`, `qc_pass`, `host_removed`; replaces the three read_stats files.
- `assets/contracts.yaml` and `tests/check_contracts.py`.
- Real mini run with exact expected outputs (`tests/minidata`), negative tests, static and run-time thread checks, real galah test.
- `docs/audit.tsv`, `docs/DEVELOPMENT.md`, gated CI (G0–G4), `AGENTS.md`/`CLAUDE.md`, `.claude/skills/stage-gated-feature`.
- Per-task trace with CPU use.

### Fixed
- Per-Gb values divided by a denominator rounded to 4 decimals (found by G4).
- Light tasks requested 2 CPUs / 4 GB and failed on small machines; CPU requests are now capped to the machine (found by G2).
- galah genome-info keyed on file basename made galah 0.4.2 crash; now keyed on name without extension. galah also lacked skani/fastANI; skani added and selected explicitly.

## [0.2.0] - 2026-10-30

### Changed
- Renamed from manure-ont-meta to ont-ghg-meta; scope widened from manure to environmental samples.
- Host removal is per sample (`host` column, `config/hosts.csv`); `none` skips it. `--host_fasta`/`--host_mmi` replaced by `--hosts` and `--default_host`.
- MAG flags: `methanogen_mcrA` replaced by `mcr_carrier` plus taxonomy-based `methanogen` / `anaerobic_methanotroph`; pmoA/amoA resolved into methanotroph, ammonia oxidiser or `CuMMO_unresolved`.

### Added
- Environment presets (`config/presets.csv`): soil, paddy, sediment, freshwater, marine, wastewater, digester, compost, manure (cattle, pig, poultry).
- `assets/lineage_roles.tsv`: GTDB lineages that change a gene's meaning (ANME, NC10, AOA/AOB, comammox, methanotrophs).
- dsrA/dsrB (sulfate reduction) in the KO set; `sulfate_reducer_dsrAB` flag.
- Filtered-read stats, so host share is reported per sample.
- Validation: per-environment simulated community templates and public soil and activated-sludge datasets.

## [0.1.0] - 2026-10-30

### Added
- `preprocess` stage: chopper QC, minimap2 host removal, read stats, samplesheets for nf-core/mag and nf-core/taxprofiler.
- `ghg` stage: decoy-aware DIAMOND `--long-reads` gene counting with overlap collapsing; per-read calls; galah dereplication; KofamScan on 19 CH4/N2O KOs; CoverM abundance; functional flags and community potential.
- Pre-registered validation criteria (`validation/acceptance_criteria.yaml`) and scoring scripts.
- Unit tests, stub run, GitHub Actions CI.

### Not yet validated
- Biological accuracy of all gene calls (see `validation/README.md`).
