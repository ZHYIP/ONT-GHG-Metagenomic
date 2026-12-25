# Validation of the GHG module

**Claim under test:** read-level and MAG-level counts of mcrA, pmoA/amoA, nirK/nirS, norB and nosZ correctly detect and quantify these genes in R10.4.1 environmental metagenomes at 3–5 Gb per sample, and the MAG-level roles correctly separate methanogens from anaerobic methanotrophs and methanotrophs from ammonia oxidisers.

Every gene is scored **per environment**: soil, sediment and manure differ in complexity and in which look-alike genes are present, so a pass in one does not carry over.

The full protocol is in [PROTOCOL.md](PROTOCOL.md). This folder holds the machine-readable criteria and the scripts that score against them. Results so far (read level, simulated data only): [docs/validation_status.md](../docs/validation_status.md).

## Pre-registration

The criteria in [acceptance_criteria.yaml](acceptance_criteria.yaml) have not changed since commit `1bc1bf4` (2026-10-30). The tag goes on that commit, not on the latest one, and says when it was made. What the dates can and cannot prove is in [PROTOCOL.md](PROTOCOL.md):

```bash
git tag -a criteria-v1 1bc1bf4 -m "Acceptance criteria v1, committed 2026-10-30 08:23 UTC. This tag was made in December 2026, after results existed; see validation/PROTOCOL.md for what the dates show."
git push origin criteria-v1
```

Any later change needs a new tag and a reason in [CHANGELOG.md](../CHANGELOG.md). A gene that fails is reported as unsupported; it is never rescued by retuning on test data.

## Truth sources

| Source | Data | Tests | Folder layout |
| --- | --- | --- | --- |
| A. Public mock | ZymoBIOMICS D6331 R10.4.1 reads, ENA ERR15316007 (study PRJEB88618, Warwick Medical School); Benoit et al. 2026, [doi:10.1038/s41467-026-69760-y](https://doi.org/10.1038/s41467-026-69760-y). Plus Zymo reference genomes | mcrA sensitivity, specificity for all genes, MAG recovery | `data/d6331/` |
| A2. Public mocks, real reads | ZymoBIOMICS HMW D6322; ATCC MSA-1002 / MSA-1003 (rules: [mocks/README.md](mocks/README.md)) | Recall of nirS, cNOR norB, nosZ, nirK on real reads; LOD and abundance (MSA-1003); fold-back rule; open item 2 | `<workdir>` per mock |
| B. Simulated communities | One per environment from [communities/](communities/), Badread with your own error model, 12 × 10 Gb each | Recall, LOD, abundance error, environment-specific hard cases | `data/simulated/<env>/` |
| C1. Public digester | PRJEB48021 R10.4.1 + published MAGs | Consistency at real complexity (methanogenic) | `data/prjeb48021/` |
| C2. Public soil | ERR15289757, R10.4.1 agricultural soil (~400 Gb; subsample); same study (PRJEB88618, Warwick Medical School; Benoit et al. 2026) | Detection floors and MAG yield in high complexity | `data/soil/` |
| C3. Public activated sludge | PRJNA803959, Nanopore Q20+ | Nitrifiers, comammox, denitrifiers at real complexity | `data/sludge/` |
| D. Own samples | Spike-in, qPCR, CH₄/N₂O flux | Absolute quantification, link to emissions | lab records |

`data/` is git-ignored; record accessions and checksums, not reads.

## Scripts

| Script | Purpose |
| --- | --- |
| `scripts/setup_machine.sh <dir>` | Prepare a fresh Linux machine for everything below: tools at fixed versions, NCycDB + MCycDB, the seven KOfam truth profiles, all checked by md5. Then `source <dir>/activate.sh` |
| `scripts/run_public_mock_stages.sh <mock> <workdir> <setup dir> <stage>` | The public mocks of `mocks/`, one restartable stage per call, with all pipeline and scoring code from tag `mocks-v1`. For machines where a job may not run for hours |
| `scripts/diamond_in_blocks.py` | Stand-in for `diamond` that searches the reads in blocks and keeps finished ones; used by the script above, not by the pipeline |
| `scripts/download_public_data.sh <dir> [mock\|digester\|soil\|sludge\|all]` | Fetch the mock and its references, and the run lists for the digester, soil and sludge datasets from ENA |
| `scripts/subsample_depths.sh <reads> <dir>` | Experiment 1 depth series with `rasusa` (0.5–10 Gb × 10 seeds) |
| `scripts/make_read_truth.py --mode badread\|paf` | Read-level truth in the pipeline's counting unit, from Badread headers (needs `--reference`, the FASTA given to Badread; works out from the reads which strand `-strand` intervals are counted on, since Badread 0.6.0 changed it) or minimap2 PAF |
| `scripts/audit_ghg_db.py` | Audit NCycDB + MCycDB target labels against curated SwissProt names and DB neighbours; writes the `--ghg_relabel` table (`assets/ghg_db_relabel.tsv`). Run once per DB release. Independent evidence only |
| `scripts/score_mags.py` | MAGs of a mock vs its references: completeness, contamination, and whether each expected gene carrier (`expected/d6331_carriers.tsv`) is a passing MAG carrying its gene |
| `scripts/check_roles.py` | MAG roles and flags from `ghg/mag_ghg_genes.tsv` vs `expected/role_panel_expected.tsv` (24 genomes of known lineage); prints mcr and CuMMO role accuracy |
| `scripts/run_mag_validation.sh` | Full MAG-level validation with the real databases (KofamScan, GTDB-Tk, CheckM2): D6331 MAG recovery and the role panel. Run on a machine with those databases |
| `scripts/score_read_level.py` | Per-gene precision, recall, F1 with bootstrap CIs; pass/fail against the criteria |
| `scripts/benchmark_read_level.py` | The pipeline, each counting component switched off, and per-read best hit (the NCycDB/MCycDB profilers' counting rule), all from the same DIAMOND hits and scored on the same truth; optionally the published profilers end to end; also called vs true copies per gene |
| `scripts/run_benchmark_d6331.sh` | That benchmark on real D6331 reads, one command from download to table; rules fixed in its header |
| `scripts/build_sim_panel.py` | Simulated panel from a table of NCBI accessions (`panels/*.tsv`): genomes, KOfam truth genes, Badread reads |
| `scripts/run_benchmark_panel.sh` | The benchmark on such a panel, one command from accessions to table; rules fixed in its header |
| `scripts/make_env_panels.py` | Chooses genomes and depths of the four environment panels by rule; rules in `panels/README.md` |
| `scripts/truth_vs_swissprot.py` | SwissProt family of every truth gene of a panel; shown next to the scores, decides nothing |
| `scripts/run_comparators.sh <workdir> <database dir> [cpus]` | Outside tools (marker search, two assemblers, HMM search on reads) on a finished folder of either benchmark; rules fixed in its header, call tables made by `scripts/comparator_calls.py`, verdict by `scripts/comparator_verdict.py`. Result: [comparators/RESULT.md](comparators/RESULT.md) |
| `scripts/guild_loo.py`, `scripts/score_guilds.py` | Guild of each counted mcrA and nosZ copy (`bin/ghg_read_guilds.py`): the leave-one-out test that fixed its margin; its score on simulated panels. Rules: `guilds/README.md` |
| `scripts/pick_anme_panel.py`, `scripts/run_guild_panel.sh` | Add-on panel of ANME and alkane oxidisers: genomes picked by rule, and one command from accessions to the guild score |

## Worked example: scoring the public mock

```bash
# 1. data
validation/scripts/download_public_data.sh validation/data mock

# 2. pipeline (preprocess + ghg read level) on the mock reads, then:
minimap2 -c -x map-ont -t 16 validation/data/d6331/<references>.fasta \
    validation/data/d6331/ERR15316007*.fastq.gz > mock.paf

# 3. truth (genes.tsv = placement-confirmed gene copies on the references)
validation/scripts/make_read_truth.py --mode paf --input mock.paf \
    --genes validation/data/d6331/genes.tsv --sample ERR15316007 --out mock_truth.tsv

# 4. score
validation/scripts/score_read_level.py \
    --calls results/ghg/ghg_reads_calls.tsv.gz --truth mock_truth.tsv \
    --criteria validation/acceptance_criteria.yaml --out mock_score.tsv
```

## Environment-specific hard cases

| Environment | Template | Planted hard cases |
| --- | --- | --- |
| Manure | [communities/manure.tsv](communities/manure.tsv) | Host DNA; near-identical *Methanobrevibacter*; nirK vs copper oxidases |
| Paddy soil | [communities/paddy_soil.tsv](communities/paddy_soil.tsv) | *Methanoperedens* (mcrA = CH₄ oxidation); NC10 pmoA; AOA vs methanotroph pmoA/amoA; rice host |
| Sediment | [communities/sediment.tsv](communities/sediment.tsv) | ANME-1/2 vs methanogens; sulfate reducers (dsrAB); nosZ clade II |
| Wastewater | [communities/wastewater.tsv](communities/wastewater.tsv) | Comammox vs AOB amoA; human host DNA; nirK/nirS-only denitrifiers |

## Still to build

These parts of the protocol have no script yet (ticked: built since the protocol was written):

- [ ] Placement-based gene annotation of reference genomes (`hmmsearch` → `hmmalign` → `epa-ng` → `gappa`), producing `genes.tsv`
- [x] Simulated read panel builder (per-genome `badread simulate` + pooling, KOfam truth): `scripts/build_sim_panel.py`
- [ ] Per-environment communities with uneven abundance, host reads and CAMI gold standards (`communities/`)
- [x] MAG-level scorer: `scripts/score_mags.py` (minimap2 alignment of MAGs to the source genomes, not skani)
- [ ] LOD fit (binomial GLM of detection on log carrier coverage) and abundance-error report
- [ ] Ablation switches in `main.nf` (decoys off, overlap collapse off, dereplication off). Read-level counting ablations (curation, counting unit, fold-back rule) and the per-read best-hit baseline are in `scripts/benchmark_read_level.py`
- [ ] Read-level placement for paralogs (Experiment 5)
- [x] Role-accuracy scorer for the MAG table (methanogen vs ANME; methanotroph vs ammonia oxidiser): `scripts/check_roles.py`

## Results

| Date | Environment | Truth source | Pipeline commit | Criteria tag | Result file |
| --- | --- | --- | --- | --- | --- |
| — | — | — | — | — | — |
