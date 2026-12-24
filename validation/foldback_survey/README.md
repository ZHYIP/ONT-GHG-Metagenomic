# Fold-back reads in public ONT metagenomes (P07; R37, R38)

A fold-back read is one molecule read there and back: a stretch of sequence, then its own reverse complement. A gene in
that stretch shows on both strands and is one copy. `bin/ghg_foldback.py` finds such reads and the pipeline counts them
once. This survey asks how often they occur in real metagenomes, and so whether that step matters.

**State: plan, runs, script and tests. No survey read has been tested yet.** The rules below were committed first.
A change after the first result needs a dated line in section 9.
One smoke test of the download (2026-12-24, after the definition was committed) used the first 300 reads of ERR17501756, a
run that the rules exclude. It showed that the command works; it is not a result and changed no rule.

| file | what it is |
|---|---|
| `select_runs.py` | the ENA query, the rules, the draw and the check of each file |
| `candidates.tsv` | the draw: every eligible study, its rank and its run; `result` says what the check found |
| `runs.tsv` | the runs of the survey: study, environment, period, size, URL, md5, what the records state |
| `survey_foldback.py` | the survey (`run`, `summary`), the size calculation (`plan`), the control on known genomes (`control`) |
| `../../tests/test_foldback_survey.py` | tests on made-up reads with known answers |

## 1. What is known, and what this adds

All sources were opened on 2026-12-23. "Abstract" means that only the abstract was read.

| source | data | fold-back reads |
|---|---|---|
| Heinz et al. 2026, doi:10.1186/s12864-025-12492-y, Results | human gDNA, ONT, three HG002 sets | about 0.55-0.6 % of reads |
| same | ONT cDNA; direct cDNA; PacBio HiFi | about 0.05-0.10 %; about 10-20 %; almost none |
| iScience 2026, doi:10.1016/j.isci.2026.115695, Results | ONT R9, ligation kits | 0.18-7.33 % inverted repeats |
| White et al. 2017, doi:10.12688/f1000research.11547.2 | ONT ligation, 2D kit | left out: could not be told from 2D reads |
| Warris et al. 2018, doi:10.1186/s12864-018-5164-1 | PacBio | 0.5 % without amplification; MDA 11.8 % and 40-50 % |
| Vecchi et al. 2026, doi:10.1111/1755-0998.70165 | ONT R10.4.1, MDA + T7 debranching | about a third of the mitochondrial reads |
| Kiguchi et al. 2021, doi:10.1093/dnares/dsab019 (abstract) | PacBio, MDA gut phages | all chimeras: 72 % |

- Heinz et al. align reads to a reference (tool Breakinator). They found that adapter trimmers miss most of these reads
  and that fewer than half have more than 11 bp between the two arms.
- SAVANA (doi:10.1038/s41592-025-02708-0, Methods) drops fold-back-like inversions by default.
- Basecalling does not remove them. In Dorado (source at commit 645d4e4, `api/pipeline_creation.cpp`,
  `splitter/DuplexReadSplitter.cpp`) simplex calling splits a read only at an open-pore signal beside an adapter. The
  search for a template followed by its complement runs only in `dorado duplex`. Simplex splitting came with 0.4.0
  (2023-10-09, `CHANGELOG.md`); the periods in section 2 follow from this.
- **What the survey adds:** no source above, and no hit of our Europe PMC searches, gives the rate over many metagenomes.
  Reference-based tools cannot do it where most reads have no reference. It adds no new method, and a null result is
  useful: it says the step costs little and changes little.

## 2. The runs

1. Query to the ENA portal (`select_runs.py query`), 2026-12-23T16:23Z:
   `instrument_platform="OXFORD_NANOPORE" AND library_source="METAGENOMIC" AND library_strategy="WGS"`.
   Result: 38,535 runs of 1,094 studies (table sha256 `09be209e...b7b899a8`, 21 MB, not kept here).
2. Out, in this order (runs): no FASTQ 1,371; several FASTQ 108; < 100 Mb 15,263; < 20,000 reads 49; mean length outside
   1-50 kb 2,841; amplicon 339; adaptive sampling 100; capture 11; RNA or cDNA 1,238; mock or simulated 603; not raw
   reads 414; library selection 1,218; taxon name gives no environment 7,747. Left: 7,233 runs of 404 studies.
3. Cells: environment (soil and plant, water and sediment, engineered, human, animal; from the ENA taxon name) times
   period of publication (to 2022, 2023-2024, 2025-2026). 15 cells with 15-48 eligible studies each.
4. In each cell the studies are shuffled (seed 20261223) and one run per study is drawn. `check` walks down that order
   and takes the first 3 that pass: file size as ENA says, range requests work, first bytes are FASTQ, and the library
   text at NCBI names none of the excluded things. A study gives at most one run. **45 main runs.**
5. **Amplified group:** one random run of each study whose records name MDA, phi29, REPLI-g, whole-genome
   amplification or single cells (6 studies). It shows that the test finds fold-backs where they must occur. It is
   never pooled with the main group.
6. `chemistry`, `kit`, `basecaller`, `model` and `processing` hold the literal words of the run record, the study text,
   the submitted file name or the read header; `*_in` says which. Otherwise "not stated". Nothing is inferred from the
   date or the instrument.

Result of `check` (2026-12-24): all 51 files passed (45 main, 6 amplified; 51 studies). One candidate was passed over,
because its study was already in the amplified group. Of the 45 main runs, chemistry is stated for 9, the kit for 19, the
basecaller for 3, the model for 2, trimming for 1. After sorting the words into types (`TYPES` in the script) the main
group has R10 8, R9 5, 32 unknown; ligation 14, rapid 2, rapid PCR 1, 28 unknown; guppy 3. **So the survey can give a
rate for ligation kits and a rough one for R9 and R10. It cannot compare basecallers, or ligation with rapid kits.**

## 3. Definition

A read is tested when it has >= 1,000 bp. It is a **fold-back** when `self_rc_segment()` of `bin/ghg_foldback.py`
(imported, not copied) finds a stretch that is its own mirror, and

| rule | why |
|---|---|
| the stretch has >= 650 bp | a returned half of 325 bp is half of the shortest target gene (amoA_A, 645 bp); less gives no second count |
| it reaches one end of the read within 200 bp | a molecule that turned once has no unmirrored sequence on both sides; a natural inverted repeat has |
| it covers >= 10 % of the read | names the share rule; `small` counts what it removes |
| distinct 8-mers >= 0.5 of all in its first half | tandem repeats of a unit that is its own reverse complement mirror themselves |

Reads that fail are reported apart as `short`, `internal`, `small` or `repeat`. The limits of the function hold here
too: two inverted copies < 500 bp apart look like a fold-back, and only the widest stretch of a read is reported. A
molecule that turned several times (MDA) is thus under-counted.

**Artefact or biology.** The sequence alone cannot prove the artefact. Three numbers bound the biological part:
- `natural_expected`: a natural palindrome is mostly seen `internal`. From each internal read follows how many would be
  cut by a read end and pass as fold-backs (`anchored_per_internal`). It is blind to palindromes longer than the reads.
- `same_turn_reads`: fold-backs whose turn (100 bp on both sides) occurs in another fold-back of the run. An artefact
  turns anywhere, a palindrome always at one place. A small, deep genome gives such pairs by chance as well, so this is
  an upper bound of the biological part, not a proof.
- `control`: the same test on reads cut from three genomes with errors added, without the artefact.

Control results (2026-12-24, one thread, a busy machine):

| reads without the artefact | tested | false fold-backs | other mirrored |
|---|---|---|---|
| cut from NC_000913.3, NC_000964.3, NC_003888.3; 1, 5 and 10 % errors | 45,000 | 0 (< 0.009 %) | 30, all in NC_003888.3 |
| Badread, NC_000913.3, default errors, 1 % chimeras, junk and random reads each | 4,149 | 0 | 3, all `repeat` |

Of made-up fold-backs (3,000 bp there; 350, 500, 1,000 or 3,000 bp back; 1,800 per length) all were found at 1 and 5 %
errors. At 10 % errors 83 % (350 bp), 92-96 % (500 bp) and >= 99.5 % (1,000 bp and more) were found. The control has no
fold-back-like biology beyond three genomes and no real ONT error pattern; it cannot show the false rate in real data.

Real there-and-back molecules also exist (hairpin ends of linear replicons). They count as `same_turn` if deep enough.

## 4. What is reported

Per run: reads tested, share of reads (Wilson interval), share of bases in the returned half **R** (the read is the unit;
wider of the linearised ratio interval and the scaled Wilson interval), place of the turn, adapter within 100 bp of the
turn (a missed split, not one molecule folding back), median length and quality of all reads and of fold-backs.

**Over-count.** A gene is counted where at least half of it is read. On a stretch of l bases that is l + 1 start
positions, whatever the gene length. A read of L bases with r returned bases holds L - r different ones. So counting
both strands gives, per true copy, **R / (1 - R)** extra copies. Assumptions: turns fall independently of genes, both
halves are found equally well, r is at least half the gene. The ratio of two genes does not change on average, but the
counts are less precise than they look.

Note on units: copies per Gb divide by all bases, returned ones too. Counting once then gives (1 - R) times the true
copies per Gb, and counting both strands gives the true value on average. For per-Gb values the bases of the returned
half must leave the denominator as well. The pipeline does not do that yet. At R = 0.3 % this is nothing, in MDA data it
is not.

Between runs: median, range and number of runs with R >= 1 %, by environment, period, instrument, library selection, and
by pore, kit type and basecaller **only where stated**. No regression, no test: the stated part is not a random part.

## 5. Size

`survey_foldback.py plan`: 95 % Wilson interval of the read share.

| true share | 5,000 reads | 10,000 | 20,000 | 50,000 |
|---|---|---|---|---|
| 0.1 % | 0.04-0.23 % | 0.05-0.18 % | 0.07-0.15 % | 0.08-0.13 % |
| 1 % | 0.76-1.32 % | 0.82-1.22 % | 0.87-1.15 % | 0.92-1.09 % |

**20,000 tested reads per run**, or 200 MB of download, whichever comes first. No fold-back in 20,000 reads means
< 0.02 % of reads. More reads per run would not help: the spread between runs is what limits the answer.

51 runs: 3.7 GB of download at least, 10 GB at most (`plan`), read as a stream. At 1 MB/s that is 1 to 3 hours. The test
itself needs under 1 CPU-hour (3.8-7 million bases per second, one thread) and about 110 MB of memory.

## 6. Rule for the answer, fixed before any result

Main group only, runs with >= 1,000 tested reads, at least 30 of them. R as in section 4.
- **Rare, a footnote:** median R <= 0.2 % and at most 1 run in 20 with R >= 1 %.
- **Common in some data, a finding:** at least 1 run in 10 with R >= 1 %, or a stated pore, kit type or basecaller with
  >= 5 runs has median R >= 1 %.
- **Between:** report the distribution and claim neither.

Scale: R = 2 % alone would break the precision limit of mcrA (0.98, `validation/acceptance_criteria.yaml`); 0.2 % is a
tenth of that, 1 % is half.

## 7. Limits

- **Start of the file only.** Reads can be sorted by time, barcode or length. `order_len_rho` (rank correlation of
  length with position) and the rates in the first and second half of the tested reads show it, they do not correct it.
- **Depositors trim, split, filter and remove host reads.** Every rate is a lower bound for the raw data. Signs:
  `processing` in `runs.tsv`, `min_len_seen`, `min_q`, and `adapter_share` (reads with a 12-mer of the ligation adapter in
  the first 150 bp; near 0 means trimmed, or another kit). A rate of 0 in a trimmed run does not show a clean library.
- A read cut at its turn by a splitter is not seen at all. A fold-back with a returned half < 325 bp is counted as `short`.
- One run per study; public data is not a random sample of ONT metagenomes. Runs without an environment in the taxon
  name (7,747) are not represented.
- Old, noisy chemistry: at 10 % errors part of the short arms is missed and noisy tandem repeats can pass the 8-mer rule.
- ENA rewrites most read headers, so basecaller and model are rarely known. Statements in a study text may not hold for
  the drawn run.
- The Breakinator source code was not opened; its rules here are those of the paper.

## 8. How to run

Python with mappy, numpy and pandas (`tests/environment.yml`). Hosts: ftp.sra.ebi.ac.uk only. No read is kept on disk.

```
python3 validation/foldback_survey/survey_foldback.py run --outdir <dir> --max-minutes 100   # repeat until it exits 0
python3 validation/foldback_survey/survey_foldback.py summary --outdir <dir>
```

`run` skips finished runs. It starts no new run after 100 minutes and exits 1 while runs are left. A second process on
the same folder shares the work; a third one stops (two connections to ENA at most). `summary` writes `survey_runs.tsv`,
`survey_reads.tsv.gz` (one row per read with a mirrored stretch), `survey_groups.tsv` and prints the answer of section 6.

To repeat the choice of runs: `select_runs.py query`, `draw`, `check`. ENA changes daily, so a new query gives another draw.

## 9. Changes after the first result

- The rules, the runs and the script of the survey: none.
- Added after the result: `check_turns.py`, two checks of the flagged reads by other means (section 10). It changes no rate and no verdict.
  Its first version also flagged plain reads with an adapter at both ends (it asked for a mirrored span of 650 bp, not for an arm of 325 bp).
  This was seen on 4 of the 12 runs, corrected, and all 12 were run again.

## 10. Result (2026-12-24)

**Common in some data, a finding.** 11 of 45 main runs (24 %) have R >= 1 %; the rule of section 6 asks for 1 in 10.

| main group, 45 runs, 896,490 reads | median | middle half of the runs | highest |
|---|---|---|---|
| share of reads that are fold-backs | 0.81 % | 0.14-1.84 % | 26.6 % |
| share of bases in the returned half, R | 0.38 % | 0.10-0.97 % | 11.4 % |

- The lower end of the 95 % interval of R is >= 1 % in 9 of the 11 runs. R is 2 % or more in 6 runs and 5 % or more in 5; counting both strands
  would add 3 to 13 extra copies per 100 in those 6.
- R = 1 % or more occurs in every environment class (human 5 of 9, animal 2, soil and plant 2, water and sediment 1, engineered 1).
  R is highest in the runs published since 2025 (median 0.97 %; 0.42 % in 2023-2024; 0.11 % before). Kits, basecallers and trimming changed together
  over that time and are rarely stated, so the cause is not known.
- Stated pore: R10 median 1.19 % (8 runs, 0.10-11.4 %), R9 0.50 % (5 runs). Few runs, not matched for anything else.
- Amplified group (6 runs): median 1.36 %, highest 6.6 %. Some runs without stated amplification are above that, so it may not always be stated.
- The turn lies in the middle of the read (45 to 55 % of its length) in 81 % of 26,190 fold-backs: the whole molecule is there twice. An adapter near the turn
  is seen in 0.8 %, so few are two molecules that a splitter missed.
- **Three of the 11 runs are no ordinary metagenomes:** a clam with its symbiont (SRR28036044), an insect with *Wolbachia* (SRR30206137) and a proximity-ligation
  library (ERR18016248). The draw took them because their records say METAGENOMIC. Without the three, 8 of 42 runs (19 %) are at 1 % or more: the same answer.

**Are they artefacts?** (`check_turns.py`, the 11 runs and one amplified run, same reads; `survey_turns.tsv`)

| check | result, 11 main runs |
|---|---|
| Exact 13-mers find the same reads, without an aligner | 20,577 of 21,143 fold-backs (97.3 %) |
| Another read holds the 500 bp in front of the turn and goes on for 300 bp or more | 4,110 turns |
| ... and most of those reads run straight on: the genome has no turn there | **4,040 of 4,110 (98.3 %)** |

- This is direct evidence that most of the flagged reads are artefacts, in the 6 runs with 30 or more such turns. In the other 5 the depth is too low to tell
  (SRR37275202, SRR12959979 and ERR11596055 none, ERR16664747 3, ERR14822419 8).
- The 13-mers also flag 4,853 reads that the survey does not. Of those looked at (SRR30206137, SRR37213731), some are fold-backs with more than 500 bp of
  unmirrored sequence between the arms, which the definition leaves out, and some are plain reads with adapters at both ends and one chance match. The rates here
  are therefore low rather than high.

**What it means for gene counts.** The step is worth having: without it a quarter of these runs would get 1 to 13 % extra copies of every gene. Ratios of
genes do not change on average. It also makes R45 matter: at R = 11 %, copies per Gb are 11 % too low until the returned bases leave the denominator (they do since 2026-12-24, after this survey).

`survey_reads.tsv.gz` has one row per read with a mirrored stretch, with its ENA read name.
