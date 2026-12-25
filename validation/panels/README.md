# Simulated panels: rules fixed before any read is simulated

| Panel | What it is |
| --- | --- |
| `kofam_truth_v1.tsv` | 30 genomes at one depth (5x); rules in the header of `scripts/run_benchmark_panel.sh`; already scored and used once to correct the pipeline |
| `env_{manure,paddy,sediment,wastewater}_v1.tsv` | One community per environment with uneven depths. The rules below hold for these four |

The four environment panels replace the simulated sets of `docs/validation_status.md` sections 2 and 3, whose genome lists
were not saved and whose truth came from the pipeline's own database labels. Here every genome is an accession, every choice
is a rule in `scripts/make_env_panels.py`, and truth comes from KOfam. Nothing here was scored when this file was committed.

## Genomes

1. **Taxa** (`env_taxa_v1.tsv`). Roles and their taxa come from `validation/communities/<env>.tsv`. A taxon given there as a
   species is used as a species, any other as a genus or order. Background genera are those that a paper names as dominant,
   core or typical in that environment, in the order the paper prints them (sources below). Genera already listed as a role
   are not listed again as background.
2. **One genome per taxon** (`env_candidates_v1.tsv`, NCBI's answer of 2026-12-24). Only assemblies NCBI calls "Complete
   Genome". Order: species not seen before; then RefSeq reference genome, other RefSeq genome, GenBank only (GenBank only for
   roles, not for background); then assembly from type material; then the lowest accession number. One genome per species.
   A taxon without such a genome is left out (listed under "Known before the run").
3. **Seen before** (`seen_species.tsv`): every species of `kofam_truth_v1.tsv`, D6331, D6322, ATCC MSA-1002/1003 and
   `validation/expected/role_panel_expected.tsv`, compared by NCBI species taxid, so renamed species are found. They are used
   only when a role has no other complete genome, and then `seen_before` says `yes`.
4. **Two roles are defined by a gene**, not by a name: comammox is the first *Nitrospira* candidate with a KOfam amoA, the
   nitrite oxidiser the first without.
5. **Size**: roles first, then background in list order up to 36 genomes.
6. **Every gene in every environment**: while a gene has fewer than 4 carrier genomes, the next candidate that carries it is
   added: unseen species before seen ones, this environment's own role taxa before those of the other three files. The row says
   `added_<gene>`.
   So a gene can be present in an environment where it is rare in nature, for example pmoA in manure.
7. Look-alike genes stay as they come with the genomes. Host reads and the "near-identical pair" of the manure file are left
   out: they test host removal and MAG dereplication, not read counting. No clade is held out of the database: the row
   `held_out_mcrA` only names the taxon.

## Depth

Depth of each genome = 3 x exp(z), z standard normal (Python `random.Random(seed).gauss`), in panel order. The median is the
detection limit of `acceptance_criteria.yaml` (3x), so about half of the genomes lie below it. The seed is the first of
1, 2, 3, ... for which (a) every gene has at least one carrier below 3x and two at 3x or more, (b) every gene has at least 20
expected true copies on carriers at 3x or more, (c) no genome holds more than half of a gene's expected copies, (d) the panel
is at most 0.8 Gb. Seeds: manure 1511, paddy 78149, sediment 2271, wastewater 6114. The expected number of true copies of a gene
copy equals the depth of its genome: a read of length l covers half of a gene from l start positions.

## Truth, reads, scoring

- **Truth genes** (`genes/<panel>.tsv`, committed before the reads): pyrodigal and KofamScan above each KO's own threshold,
  as in `build_sim_panel.py`. KOfam decides; no gene is added or removed by hand. The run stops when a rebuild gives another table.
- **A second look that decides nothing** (`genes/<panel>.swissprot.tsv`, `scripts/truth_vs_swissprot.py`, NCBI's swissprot of
  2026-10-22): the best SwissProt hit of every true copy and its family, by the name patterns of `audit_ghg_db.py`. A copy is
  *disputed* when its best hit by bit score belongs to a decoy family and none of the best four hits to its own gene. Reason: in
  MSA-1002 KOfam calls a *Bacillus* multicopper oxidase nirK (`validation/mocks/atcc_msa1002_1003/scored_msa1002/RESULT.md`).
  Truth and verdicts stay KOfam's, on all copies; the same numbers without disputed copies stand in a second column.
  SwissProt was also used to curate the pipeline's database, so that column is not independent of the pipeline and never decides.
  No genome is removed or replaced for a disputed copy.
- `kofam_miss` names a pmoA or amoA that the organism is known for and KOfam does not call: correct calls of it count as false.
  The second column also leaves these calls out.
- **Reads**: Badread 0.6.0, nanopore2023, identity 98,99.9,2, length 8000,7000, seed 1 for the first genome, 2 for the second and so on.
  QC, DIAMOND and counting are the pipeline's defaults, as in `run_benchmark_panel.sh`.
- **One command**: `run_benchmark_panel.sh validation/panels/env_<env>_v1.tsv <workdir> ...` (`TRUTH_ONLY=1` stops before the reads).
- **Criteria**: `acceptance_criteria.yaml`, unchanged, applied to each environment on its own.
  Precision on all reads. Recall on carriers with 3x or more observed coverage after QC, as the criteria say; recall on all
  carriers is reported next to it. Coverage and origin come from the read names, not from an alignment.
- **Abundance**: the `abundance` block of the criteria, one value per carrier genome and gene at 3x or more, counted against
  true copies on the same reads (`mock_report.py`, the script used for the mocks).
- **Verdict per gene**: pass when precision and recall both reach their minimum. A gene with fewer than 10 true copies at 3x or
  more after QC gets its counts and its exact 95% Clopper-Pearson interval, but no verdict ("too few").
- **Verdict per environment**: pass when every gene with a verdict passes; the failed genes are named. Abundance is a second,
  separate verdict (all three limits). An environment does not pass because the four are good on average.
- The published profilers and the ablations are scored on the same reads. They do not change a verdict.
- **Scored once, after the correction that follows the mocks.** The panels are scored with the first commit of the pipeline that
  holds the curation correction (`assets/ghg_db_relabel.tsv`) made after the public mocks (`validation/mocks/`). That correction uses
  the mocks and nothing from these panels. Reads and searches are made before it (`HITS_ONLY=1`). Until then nobody opens a hit
  table for its content or looks at a score.
- `scripts/panel_verdicts.py` writes the verdicts, the exact intervals and the second column.
- One run. Nothing in the pipeline, its database, the truth or the panels is changed because of a score, and nothing is
  rescored. An error in the scoring code itself may be repaired; then both results are reported.
  Done once, after the scores were seen: the abundance slope adds 0.5 to true copies as well as to counted ones (`scored_env/RESULT.md`).

## Known before the run

Expected true copies per gene: gene copies in the genomes / expected copies on reads / of these on carriers at 3x or more.

| Panel | Genomes, Mb | mcrA | pmoA | amoA | nirK | nirS | norB | nosZ |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| manure | 45, 652 | 8 / 36 / 33 | 14 / 37 / 27 | 12 / 45 / 33 | 12 / 52 / 43 | 5 / 24 / 21 | 10 / 43 / 34 | 5 / 25 / 23 |
| paddy | 42, 769 | 6 / 30 / 25 | 8 / 54 / 51 | 12 / 32 / 21 | 18 / 59 / 31 | 4 / 27 / 24 | 24 / 155 / 143 | 4 / 27 / 25 |
| sediment | 41, 711 | 6 / 45 / 45 | 11 / 39 / 22 | 4 / 26 / 23 | 17 / 89 / 77 | 4 / 31 / 29 | 28 / 143 / 130 | 6 / 53 / 50 |
| wastewater | 43, 664 | 4 / 37 / 35 | 14 / 56 / 45 | 9 / 41 / 36 | 13 / 34 / 20 | 12 / 36 / 28 | 15 / 53 / 39 | 10 / 38 / 30 |

- **amoA in paddy will probably fail.** KOfam scores the amoA of *Nitrososphaera gargensis* (264.1) and *Nitrosotalea
  devaniterrae* (261.5) under its threshold (273.23). About 5 correct calls would count as false next to 32 true copies.
- **nirK failed on `kofam_truth_v1`** (0.88 / 0.88 against 0.90 / 0.85), and archaeal nirK is rich here: *Nitrosopumilus* in
  sediment, *Nitrososphaera* in paddy (6 copies).
- **norB**: K04561 calls 3 genes of *Methylomirabilis oxygeniifera* norB (paddy, sediment). Those that are nod are decoys for the pipeline.
  *Marinobacter similis* has a norB split into 264 and 188 aa; the shorter piece is below the counting unit (half of 450 aa).
- **nirS**: a cytochrome d1 protein of *Pseudomonas paraeruginosa* that the source database labels nirS gave 33 false nirS calls in
  MSA-1002. A panel genome with a relative of it will do the same. Which genomes have one was not looked up before the run.
- **Disputed copies**: none of the 295 truth genes. The rule does mark the *Bacillus* protein it was made for (best hit MmcO).
- **Seen before**: *Methylomirabilis oxygeniifera* (paddy, sediment) and *Nitrospira inopinata* (wastewater). NCBI has no complete
  genome of another *Methylomirabilis* species, and none of the first six unseen *Nitrospira* candidates has a KOfam amoA.
- **Roles that are weaker than their name**: ANME-1 has no complete genome at NCBI and is left out. The ANME-2 row and
  *Methanoperedens* are the same metagenome-assembled genome (BLZ2, ANME-2d), so ANME-2a, 2b and 2c are not tested.
  *Paracoccus aminophilus*, *Gemmatimonas phototrophica* and *Anaeromyxobacter oryzae* carry no KOfam nosZ although
  their role names it. They stay: the rule chooses by name, not by gene.
- **Background genera without a complete genome of their own**: manure *Paeniclostridium, Atopostipes*; paddy *Blastocatella,
  Bryobacter, Marmoricola, Lyngbya, Flexibacter, Rivibacter, Chloronema, Fonticella, Syntrophorhabdus, Koribacter, Methanolinea*;
  sediment *Terrimonas, Gaiella, Desulfobacterium, Dechlorospirillum*; wastewater *Competibacter, Propionivibrio, Amarolinea,
  Rhodoplanes, Epiflobacter, Microthrix, Promineofilum, Sarcinithrix, Phosphoribacter*. These include typical
  members of those environments.

## What these panels cannot show

- Simulated errors: Badread's R10.4.1 model, no fold-back reads beyond its chimeras, no extraction bias, no host DNA.
- Complete genomes only, which favours cultured organisms, and one genome per species. Real communities are mostly uncultured.
- 41 to 45 genomes instead of thousands; the depth range is much narrower than in nature.
- Carriers added for a gene are chosen because KOfam finds the gene. This favours genes KOfam knows well.
- NCycDB and MCycDB were built from public genomes and may hold these very proteins: recall for novel clades is not tested.
- The taxa are named by the papers below. Other sites have other communities.

## Sources of the background genera (full texts opened at Europe PMC on 2026-12-24)

| Environment | Source | What was taken |
| --- | --- | --- |
| manure | Lim 2018, doi:10.5713/ajas.17.0704 | dominant genera of fresh and stored swine manure |
| manure | Illarze 2024, doi:10.3390/microorganisms12020305 | dominant genera, then the genera typical of raw and of lagoon-stabilised dairy effluent |
| paddy | He 2019, doi:10.1371/journal.pone.0222191 | dominant genera of blank, indica and japonica rice soils |
| paddy | Zhao 2022, doi:10.3389/fmicb.2022.945927 | major genera of bulk and rhizosphere soil |
| paddy | Li 2023, doi:10.1186/s13568-023-01559-2 | dominant genera, then those that changed with fertiliser |
| paddy | Arunrat 2025, doi:10.1038/s41598-025-09843-w | methanogen genera of clay soils |
| sediment | Tian 2022, doi:10.3390/microorganisms10040816 | dominant genera of a river sediment |
| sediment | Xia 2022, doi:10.1007/s00203-022-02871-4 | dominant, sulfate-reducing and nitrate-reducing genera of an urban water sediment |
| sediment | Habibi 2023, doi:10.3390/microorganisms11020531 | dominant genera of coastal sediment |
| wastewater | Dueholm 2022 (MiDAS 4), doi:10.1038/s41467-022-29438-7 | genera named in the text for process type, temperature, strict, general and loose core |
| wastewater | Vestergaard 2024, doi:10.1186/s40793-024-00604-2 | most abundant genera of Danish plants |
