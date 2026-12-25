# Validation protocol

**Where this text comes from.** The section "Protocol as written" is the study document "GHG Module Validation Study",
last edited on 2026-10-30 at 00:14 UTC and exported here on 2026-12-22. It is word for word, except that the byline and the design of the authors' own field study are left out, as marked, and headings sit one level lower.
The numeric criteria are the ones in `acceptance_criteria.yaml`, committed on 2026-10-30 at 08:23 UTC (`1bc1bf4`)
and not changed since.

**What the dates can and cannot show.** The document and the commit are both older than the first results commit in this
repository (`91d867b`, 2026-10-30 15:22 UTC). The repository was first put on GitHub on 2026-12-09, after those results, so
GitHub alone does not prove the order, and commit dates are set by the machine that made them.

## Done differently from the protocol

| Protocol | What was done | Consequence |
| --- | --- | --- |
| Manure only | Also paddy soil, sediment, wastewater, digester and 12 MiCoDa-shaped communities | Criteria are applied per environment |
| Truth genes by placement (`epa-ng`, `gappa`) | First simulated panels: labels from the DIAMOND search against NCycDB and MCycDB. `run_benchmark_d6331.sh` and `kofam_truth_v1`: KofamScan at the KOs' own thresholds | The first panels are not independent of the database under test. KOfam is independent of it but cannot split pmoA from amoA or nosZ clades |
| Test data never tunes the pipeline | The counting unit (R31) and label curation (R32) were written after the first panels were scored. The fold-back rule (R37, R38) was written from the D6331 run | Those sets no longer test those rules independently. The sealed panel and the public mocks not yet run do |
| 12 samples of 10 Gb, half for tuning and half for testing | Not built | No tuning set; DIAMOND thresholds are the defaults, not tuned (Experiment 4 not done) |
| Error model from an own-lab D6331 run | Model from the public run ERR15316007, or Badread's nanopore2023 | Own extraction bias is not measured |
| D6331 at full depth and subsamples | One 5 Gb subset for the first scoring, about 1 Gb for the benchmark | No depth curve; the empirical detection limit (Experiment 1) is not measured |
| Experiment 2, leave one clade out by order | Database entries removed by identity (80% and 70%) | Tests distance, not a named clade |
| Experiment 3, ablations on the test set | Read-level counting steps only, in `benchmark_read_level.py` | Host removal and dereplication are not ablated |
| Experiment 5, placement against best-hit labels | Not done | pmoA against amoA and nosZ clade I against II are not supported at read level |
| PRJEB48021 digester | Not run | No consistency check at real complexity |
| Spike-in, qPCR and flux | Not done | No absolute quantification and no link to emissions |

## Protocol as written

### Claim and study logic

This study validates one claim: read-level and MAG-level counts of mcrA, pmoA/amoA, nirK/nirS, norB and nosZ correctly detect and quantify these genes in R10.4.1 manure metagenomes at 3–5 Gb per sample. Lint and stub runs already verified that the code runs; this study tests whether its outputs reflect the biology.

No single truth source can test the whole claim, so each covers what the others cannot.

| Truth source | What it can test | What it cannot test |
| --- | --- | --- |
| D6331 mock, ERR15316007 (real R10.4.1 reads) | mcrA sensitivity via *Methanobrevibacter smithii*; specificity for every other gene; MAG recovery; abundance against the lot certificate | Recall for N-cycle genes (most are probably absent from its 21 strains; confirm by annotation); manure complexity; host DNA |
| Simulated manure community | Recall, LOD and abundance error for every gene; planted hard cases; host DNA; held-out lineages; exact read-level truth | Real extraction bias; error patterns outside the trained model; true manure novelty |
| PRJEB48021 digester (real, complex, methanogenic) | MAG recovery at real complexity against published MAGs; plausibility of methanogen calls | Gene truth: published MAGs are estimates too |
| Own samples with spike-in, qPCR and flux | Absolute quantification; link to emissions | Ground truth: qPCR carries its own primer bias |

Two rules hold throughout:

- **Truth uses the pipeline's counting unit.** At read level, a true observation is a read covering at least 50% of a true gene copy, the same rule the pipeline applies with `--subject-cover 50`. At MAG level, truth is gene presence in the MAG's source genome. Any other definition measures a mismatch of definitions, not pipeline error.
- **Test data never tunes the pipeline.** Thresholds are tuned only on the tuning half of the simulated samples. The mock, the held-out simulated half and the digester are scored once, with frozen settings.

### Acceptance criteria (fixed before any run)

A gene's output is usable in a paper only if it meets every criterion below on held-out data. A gene that fails is reported as unsupported; it is never rescued by retuning on test data.

#### Detection and specificity

| Gene | Read-level precision | Read-level recall above LOD | Paralog or clade accuracy | MAG-level precision / recall | Why this bar |
| --- | --- | --- | --- | --- | --- |
| mcrA | ≥ 0.98 | ≥ 0.90 | Held-out lineage: recall ≥ 0.50 | ≥ 0.98 / ≥ 0.90 | Headline CH₄ claim; a false methanogen is costly |
| pmoA/amoA | ≥ 0.95 (family) | ≥ 0.85 | pmoA vs amoA assigned correctly ≥ 0.90 | ≥ 0.95 / ≥ 0.85 | One KEGG family; split only by placement |
| nirK | ≥ 0.90 | ≥ 0.85 | ≥ 0.95 of planted non-nirK multicopper-oxidase copies not called nirK | ≥ 0.90 / ≥ 0.85 | Known confusion with other copper oxidases |
| nirS | ≥ 0.95 | ≥ 0.90 | — | ≥ 0.95 / ≥ 0.90 | Distinct cytochrome cd1; few look-alikes |
| norB | ≥ 0.90 | ≥ 0.85 | cNor and qNor reported together | ≥ 0.90 / ≥ 0.85 | Heme-copper oxidase relatives |
| nosZ | ≥ 0.95 | Clade I ≥ 0.90; clade II ≥ 0.80 | Clade I vs II assigned correctly ≥ 0.90 | ≥ 0.95 / ≥ 0.85 | Clade II is divergent and often under-detected |

MAG-level recall is scored only on MAGs ≥ 90% complete and ≤ 5% contaminated, and the binned fraction of reads is always reported beside it.

#### Limit of detection

Under the pipeline's counting rule, the expected number of qualifying reads for a single-copy gene equals the carrier organism's genome coverage. Detection with 95% probability then needs about 3× coverage.

```latex
\lambda = \frac{D \, f}{G}, \qquad P(\text{detect}) = 1 - e^{-\lambda} \ge 0.95 \;\Rightarrow\; f_{\min} = \frac{3G}{D}
```

Here D is clean bases per sample, f the carrier's share of those bases, and G its genome size. The derivation assumes reads longer than the gene (true for \~6 kb N50 versus 1–1.7 kb genes) and perfect alignment sensitivity; the empirical LOD measures the gap.

- **Pass:** empirical LOD95 (logistic fit of detection over depth replicates) ≤ 1.5× the theoretical value.
- **MAG floor:** assumed at \~15× coverage for a usable ONT MAG, to be confirmed on the mock.

For a 3 Mb genome, the read-level floor is 0.30% of bases at 3 Gb and 0.18% at 5 Gb; the MAG floor is about 1.5% and 0.9%. Methanogens or ammonia oxidisers below these shares will be missed, which may matter in aerobic deep litter.

#### Abundance error (genes above LOD)

- Median |log₂(estimated / true)| ≤ 0.32, i.e. within 25%.
- Log–log regression slope between 0.9 and 1.1, with its 95% CI reported.
- Spearman ρ ≥ 0.95 between estimated and true copies per Gb across simulated samples.

#### Determinism

- Read-level gene tables identical across two clean reruns.
- MAG level: ≥ 95% of MAGs matched reciprocally at ≥ 99.9% ANI, with identical gene calls.

### Truth set A: D6331 mock (real reads, test only)

The mock supplies real R10.4.1 error patterns and one known methanogen. Its main value for N-cycle genes is specificity, because its gut strains likely carry few or none of them.

**Inputs**

- Reads: [ERR15316007](https://pmc.ncbi.nlm.nih.gov/articles/PMC13087279/), D6331 on R10.4.1, 12 Gb, read N50 5.9 kb, mean Q21.2.
- References: complete genomes from Zymo's `D6331.refseq.zip`. The standard spans [bacteria, archaea and fungi](https://www.bioscience.co.uk/cpl/zymobiomics-gut-microbiome-standard); the archaeon should be *Methanobrevibacter smithii* (confirm from the reference package).
- Abundance truth: the lot-specific Certificate of Analysis if the run's lot can be identified; otherwise the theoretical composition, flagged as weaker truth.

**Build the gene truth table**

1. Search all 21 genomes broadly: KOfam HMMs for the 19 KOs at a relaxed E-value of 1e-3, plus DIAMOND blastp against NCycDB + MCycDB at relaxed thresholds. Take the union of candidates.
2. Confirm each candidate by placement: `hmmalign` into the curated reference alignment, `epa-ng` placement, `gappa examine assign`. Accept a copy as a target gene only if it places inside the target clade with likelihood weight ratio ≥ 0.9.
3. Label candidates that place outside the target clade as non-target homologs. These are the mock's built-in specificity tests.
4. Record genome, contig, start, end, strand, gene, clade and copy number for every confirmed copy.

**Assign read-level truth**

- Map reads with `minimap2 -x map-ont`; keep primary alignments with MAPQ ≥ 20.
- A read is a true observation of gene *g* when its alignment covers ≥ 50% of *g*.
- Unmapped and ambiguous reads are excluded from scoring but counted and reported.
- The five *E. coli* strains share most of their sequence, so their reads are scored at species level.

**What a pass looks like here**

- mcrA, mcrB and mcrG are called only from *M. smithii* reads and only in its MAG.
- Every nirK, nirS, norB, nosZ or pmoA/amoA call on a genome lacking that gene is a false positive.
- Host removal against the *Bos taurus* genome removes < 0.1% of mock reads (the mock contains no host).

### Truth set B: simulated manure-like community

The simulation is where recall, LOD and abundance error are measured for every gene, because every read's origin is known by construction.

#### Error model: needs a known genome, not manure

Badread trains a custom model from long reads aligned to [a high-quality reference of the same genome](https://github.com/rrwick/Badread/wiki/Generating-error-and-qscore-models). POD5 from manure has no such reference, so it cannot train the model directly. Your earlier R10.4.1 16S runs cannot either.

1. Run D6331 whole cells (or the D6305 DNA standard) through your own extraction, library kit and MinION R10.4.1 flow cell.
2. Basecall the POD5 with the exact Dorado model and version planned for the manure runs.
3. Align to the Zymo references with `minimap2 -c -x map-ont`, then run `badread error_model` and `badread qscore_model`.
4. Take the read-length distribution, junk and chimera rates from the same run.

This one run also measures your extraction bias against the known composition, which no public dataset can.

#### Community design (about 60 complete genomes)

Candidates below are starting points; inclusion is decided by the same placement-based truth annotation as Truth set A.

| Role | Candidate genomes | What it tests |
| --- | --- | --- |
| Background (\~40) | Manure-typical Clostridia, Bacteroidota, Bacillota, Actinomycetota, Pseudomonadota with complete RefSeq genomes | Realistic complexity; off-target hits |
| Methanogens | *Methanobrevibacter*, *Methanocorpusculum*, *Methanosarcina*, *Methanothrix*, *Methanoculleus* | mcrA recall across orders and pathways |
| Held-out mcrA lineage | A Methanomassiliicoccales genome, removed from the DIAMOND database | Detection of divergent methanogens absent from references |
| pmoA vs amoA | *Methylococcus capsulatus*, *Methylocystis*; *Nitrosomonas europaea*, *Nitrosospira multiformis*; archaeal *Nitrososphaera viennensis*; comammox *Nitrospira inopinata* | Paralog split by placement |
| Denitrifiers, nosZ clade I | *Pseudomonas stutzeri*, *Paracoccus denitrificans* (nirS); a nirK + nosZ rhizobium | nirS, nirK, norB, nosZ I recall |
| Truncated denitrifier | A nirK + norB genome lacking nosZ | The N₂O-source flag |
| nosZ clade II | *Anaeromyxobacter dehalogenans*, *Gemmatimonas aurantiaca*, *Ignavibacterium album* | Divergent nosZ recall and clade assignment |
| Multicopper-oxidase decoys | Non-denitrifiers with laccase-like oxidases (e.g. *E. coli* CueO, *Bacillus subtilis* CotA) | nirK false positives |
| Near-identical pair | Two *Methanobrevibacter* genomes at 95–97% ANI | Dereplication and abundance splitting |
| Host | *Bos taurus* reads at 10% and 40% of bases | Host removal; host-derived false hits |

#### Abundance and sample design

- 12 simulated samples, 10 Gb each, background abundances drawn log-normal as CAMISIM does.
- Each planted carrier rotates through 0.03, 0.1, 0.3, 1 and 3% of bases across samples, so every gene is seen at every level.
- Six samples form the tuning set; six form the frozen test set. Both cover the full abundance grid.

#### Read simulation and gold standards

- Run `badread simulate` per genome with the trained models and per-genome base quantities, then pool and shuffle. A small wrapper replaces CAMISIM's read step, since CAMISIM does not drive Badread natively (assumption to confirm).
- Badread read names carry source contig, strand and coordinates. A read is a true observation of gene *g* if it covers ≥ 50% of *g*; chimeric reads are scored per segment.
- From the same records, write CAMI-format gold standards: a taxonomic profile per sample for OPAL and a contig-to-genome mapping for AMBER after assembly.

### Experiments

Six experiments, each with a fixed readout and a decision rule written before it runs. Tuning touches only the tuning set; everything else is scored once on frozen settings.

| # | Experiment | Design | Readout | Decision rule |
| --- | --- | --- | --- | --- |
| 1 | Depth curves | `rasusa` subsampling by bases to 0.5, 1, 2, 3, 4, 5, 10 Gb, 10 seeds each, on test samples and the mock. Full MAG runs at 3, 5 and 10 Gb, 2 seeds each | Detection probability vs carrier coverage; logistic fit gives LOD95 per gene. MAG recall vs coverage gives the empirical MAG floor | Pass if LOD95 ≤ 1.5× theory. Report the 3 and 5 Gb floors as the study's detection limits |
| 2 | Leave-one-clade-out | Remove one order-level clade per gene from the DIAMOND database: Methanomassiliicoccales (mcrA), Nitrososphaerales (amoA), a clade II nosZ group | Recall of the held-out clade's reads, and whether they are still called the right gene | mcrA held-out recall ≥ 0.50; otherwise document the blind spot and test an HMM-first search as remedy |
| 3 | Ablations | Toggle one step at a time on the test set: host removal; homolog decoys (count every hit); overlap collapsing (count every alignment); dereplication (CoverM on all bins) | Host removal and decoys: per-gene precision. Overlap collapsing: abundance log₂ error. Dereplication: error in community potential per sample | Keep a step only if it improves its readout beyond the bootstrap 95% CI; drop steps that change nothing |
| 4 | Threshold tuning | Grid on the tuning set: DIAMOND identity 40–70%, E-value 1e-5 to 1e-20; KofamScan default threshold vs 0.8× threshold | Per-gene precision–recall curves | Pick the setting with the highest F1 that meets the precision floor; freeze before the test set is touched |
| 5 | Paralog assignment | Same reads, two assignment methods: NCycDB/MCycDB best-hit label vs `epa-ng` placement on curated trees | pmoA vs amoA, nirK vs other copper oxidases, nosZ I vs II accuracy | Adopt placement in the pipeline if it beats best-hit labels on these genes |
| 6 | Determinism | Two clean runs (fresh work directory, no `-resume`) on two test samples | Checksums of sorted read-level tables; reciprocal MAG ANI and gene calls | Must meet the determinism criteria |

Two design choices matter:

- **Subject coverage stays fixed at 50%.** It defines the counting unit (one qualifying read ≈ one genome-coverage of a gene copy), so tuning it would change what is measured. It is varied only as a sensitivity check, with truth recomputed for each value.
- **Experiment 5 tests a gap in the current pipeline.** The pipeline separates pmoA from amoA only by best-hit labels, while the claim needs correct paralog calls. Placement on ONT reads needs the frameshift-corrected protein from DIAMOND's alignment, not an ORF call on the raw read.

### Scoring and benchmarks

Gene-level scoring decides pass or fail; the taxonomy, binning and assembly scores explain why a gene passed or failed.

| Tool | Applied to | Metrics | Truth |
| --- | --- | --- | --- |
| Custom gene scorer | Read- and MAG-level gene calls | Per-gene precision, recall, F1 with bootstrap 95% CIs; LOD95 from a binomial GLM on log coverage; abundance error from log–log regression | Truth tables A and B |
| `epa-ng` + `gappa` | Truth annotation and Experiment 5 | Clade assignment accuracy at likelihood weight ratio ≥ 0.9 | Curated reference trees |
| GraftM | mcrA cross-check | Agreement with `epa-ng` placement | Its official [mcrA package](https://pypi.org/project/graftm/0.10.1); other genes need packages built from curated trees |
| AMBER | Bins from simulated samples | Per-genome completeness and purity; % of bases binned | CAMI-format binning gold standard |
| metaQUAST | Assemblies vs references | Genome fraction; misassemblies; indels per 100 kb | Reference genomes |
| skani | MAG-to-reference and MAG-to-published-MAG matching | ANI ≥ 99% with aligned fraction ≥ 50% | References; PRJEB48021 MAGs |
| OPAL | Taxprofiler profiles (context only) | L1 error; genus-level completeness and purity | CAMI-format profiles; D6331 composition |
| Protein length check (IDEEL-style) | Proteins predicted from MAGs | Share of proteins < 90% of their best reference hit length | UniProt reference proteins |

The protein length check matters for the MAG-level claim: frameshifted proteins lower KofamScan recall even when the gene is present.

#### Curated trees to build from

From memory, to be checked against current literature before use: copper membrane monooxygenase trees for pmoA/amoA (Khadka et al. 2018), nirK/nirS trees (Graf et al. 2014), and nosZ clade I/II framework (Sanford et al. 2012; Jones et al. 2013). Each tree must include the non-target homologs, or placement cannot reject them.

#### Comparison with PRJEB48021 (real complexity, no gene truth)

The [digester repository](https://github.com/Serka-M/Digester-MultiSequencing/blob/main/README.md) provides R10.4.1 reads and the published MAGs. This test checks consistency, not correctness.

- Run the pipeline at 3 Gb, 5 Gb and full depth.
- Report the share of our HQ MAGs matching a published MAG, and the share of published HQ MAGs above our coverage floor that we recover.
- Compare our binned read fraction with the [39–49% reported](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC9262707/) for long-read MAGs from this digester.
- Every MAG classified to a methanogen lineage must carry mcrA.
- Read-level mcrA hits should roughly equal the summed coverage of mcrA-carrying MAGs plus unbinned hits. A large gap means one of the two levels is wrong.

### External evidence on your own samples

Real manure has no ground truth, so the pipeline must agree with two independent measurements: absolute gene copies from spike-in and qPCR, and measured CH₄/N₂O flux. Agreement with qPCR tests the measurement; correlation with flux tests whether the measurement means anything.

#### Spike-in for absolute copies

- Add ZymoBIOMICS Spike-in Control I (D6320) before extraction: [equal cell numbers of *Imtechella halotolerans* and *Allobacillus halotolerans*, 2 × 10⁷ cells each](https://www.zymoresearch.com/pages/zymobiomics-spike-in-controls), to a fixed mass of manure.
- Pilot the spike volume so spike reads land at roughly 1–5% of clean reads at 3–5 Gb.
- The two strains differ in cell-wall toughness, so their read ratio doubles as a per-sample lysis-bias check.
- Sequence one unspiked aliquot per manure system to confirm neither genus occurs naturally (compost may host halotolerant Bacillaceae).

Because one qualifying read corresponds to one genome-coverage of a gene copy, the conversion is direct:

```latex
\text{copies per g} = \frac{n_g}{C_s} \times \frac{N_s}{m}, \qquad C_s = \frac{\text{spike bases}}{G_s}
```

Here n\_g is qualifying reads for gene g, C\_s the spike genome coverage, N\_s spike cells added, and m sample mass.

#### qPCR on the same extracts

Primer sets from memory, to verify before ordering:

| Target | Primer pair | Note |
| --- | --- | --- |
| mcrA | mlas / mcrA-rev | Broad methanogen coverage |
| nirK | FlaCu / R3Cu | Known to miss divergent nirK |
| nirS | cd3aF / R3cd |  |
| nosZ clade I | nosZ1F / nosZ1R |  |
| nosZ clade II | nosZ-II-F / nosZ-II-R | Highly degenerate; expect wider error |

- Standard curves from synthetic gene fragments; efficiency 90–110%, R² ≥ 0.99.
- Test inhibition with a 1:10 dilution (expected ΔCq ≈ 3.3); manure humics often inhibit.
- **Agreement criterion:** Spearman ρ ≥ 0.8 on log₁₀ copies per g across samples. Mean bias within ±0.5 log₁₀ for mcrA and nirS, and within ±1 log₁₀ for nirK and nosZ II given primer gaps.

#### Flux link and power

*Left out of this public copy: the design of the authors' own field study (sites, seasons, sample numbers, power and hypotheses). It will be published with that study.*

#### What falsifies the pipeline

| Pipeline vs qPCR | qPCR vs flux | Reading |
| --- | --- | --- |
| Agree | Correlates | Claim supported: DNA potential tracks emissions |
| Agree | No correlation | Pipeline measures correctly; DNA potential does not predict flux. A biological result, needing RNA or activity data |
| Disagree | Correlates | **Pipeline falsified for that gene** |
| Disagree | No correlation | Inconclusive; check primer coverage and extraction |

- **Falsified outright:** for any gene, pipeline–qPCR ρ < 0.6, or systematic bias > 1 log₁₀, while qPCR efficiency and inhibition checks pass. Between 0.6 and 0.8 is inconclusive.
- **Compositional artifact:** copies per Gb correlate with flux but spike-in absolute copies do not. Report absolute values only.

### Order of work, where it runs, and open assumptions

The own-lab mock run gates everything simulated, so it goes first.

1. **Wet lab:** D6331 whole cells through your extraction, library kit and an R10.4.1 MinION flow cell. Gates the error model and gives your extraction bias.
2. **WSL2:** truth annotation of all reference genomes (HMM search, placement). Light compute.
3. **WSL2 for read level, HPC for MAGs:** ERR15316007 mock, full depth and subsamples.
4. **HPC:** train Badread models, simulate 12 samples × 10 Gb (\~120 Gb of reads), then run Experiments 1–6.
5. **HPC:** PRJEB48021 at 3 Gb, 5 Gb and full depth.
6. **Wet lab and field:** own samples with spike-in, qPCR and paired flux, only after steps 1–5 pass.

This sandbox cannot run any step: it has one CPU and no access to ENA.

#### Assumptions not yet verified

- *M. smithii* is the D6331 archaeon, and its abundance in the mock is above the mcrA detection floor. Check the reference package and certificate.
- ERR15316007 was basecalled with a different Dorado model than yours, so mock results transfer only approximately.
- CAMISIM cannot drive Badread natively; a small wrapper is needed.
- KEGG HMMs cannot be pruned per clade, so MAG-level leave-one-clade-out results are optimistic.
- Read-level placement needs the frameshift-corrected translated alignment from DIAMOND; confirm which output fields your DIAMOND version provides.
- Curated tree sources and primer pairs are from memory.
- The \~15× MAG coverage floor is an assumption until Experiment 1 measures it.
- Neither spike-in genus occurs naturally in the manure systems sampled.
- GraftM packages beyond mcrA must be built from the curated trees.
