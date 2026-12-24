# Outside tools against the pipeline: result (P05)

Rules, tools, versions and the wording of the verdict were fixed before any outside tool was run
([run_comparators.sh](../scripts/run_comparators.sh), header) and turned into a script before any of its scores was opened
([comparator_verdict.py](../scripts/comparator_verdict.py)). Scored on 2026-12-24 with the pipeline as it was then. The pipeline's search has changed since; the
section "With the search as it is now" has the new numbers. No verdict changes.

## Answer

- **Simulated panel (seven genes): the pipeline is not better than BATH with the loose cutoffs.** BATH, an HMM search directly on the
  reads, has the same or a higher F1 for 4 of the 7 genes (mcrA, pmoA, amoA and nirS, all four equal). Both pass 6 of the 7 gene checks
  and both fail nirK. The pipeline is better for nirK (F1 0.88 against 0.65) and norB (0.98 against 0.96). No difference is shown for nosZ.
- **Simulated panel, the other seven rows:** each has a lower F1 for more than half of the genes, and passes 0 to 4 of the 7 checks. One single gene is
  higher outside: nosZ with the marker search at half coverage, F1 0.98 against 0.97 (48 against 47 of 50 copies found).
- **Gene ratios on the panel:** the pipeline's median error is smaller than that of every outside row. For nirK this is luck in part: 102
  calls for 102 copies, but 12 of them are false and 12 copies are missed.
- **Real D6331 reads (one gene can be judged, norB): the pipeline is not better than the marker search at half coverage, metaFlye or metaMDBG, and
  not better than them for gene ratios.** All find 86 of 86 copies without a false call. It is better than BATH (16 false norB calls) and than the marker
  search at 80 % coverage (62 of 86 found).
- **Genes that D6331 does not have** (nirK, nirS, nosZ, pmoA, amoA): no false call by the pipeline or any outside row.

## Panel: precision / recall

`kofam_truth_v1`, 74,117 simulated reads, 30 genomes at about 5x. True copies in brackets. "Better": F1 of the pipeline is higher and the 95 %
intervals of precision or of recall do not overlap.

| Method | mcrA (26) | pmoA (46) | amoA (42) | nirK (102) | nirS (23) | norB (79) | nosZ (50) | Checks passed | Pipeline is better for |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| **Pipeline** | 1.00 / 1.00 | 1.00 / 1.00 | 0.95 / 1.00 | 0.88 / 0.88 | 1.00 / 1.00 | 1.00 / 0.96 | 1.00 / 0.94 | 6 of 7 |  |
| BATH, loose | 1.00 / 1.00 | 1.00 / 1.00 | 0.95 / 1.00 | 1.00 / 0.48 | 1.00 / 1.00 | 0.93 / 0.99 | 1.00 / 0.90 | 6 of 7 | nirK, norB |
| BATH, strict | 1.00 / 0.85 | 1.00 / 0.24 | 0.95 / 0.93 | 1.00 / 0.19 | 1.00 / 1.00 | 0.93 / 0.99 | 1.00 / 0.80 | 4 of 7 | mcrA, pmoA, nirK, norB |
| Marker search, half coverage | 1.00 / 1.00 | 1.00 / 0.61 | 0.94 / 0.81 | 1.00 / 0.58 | 1.00 / 1.00 | 1.00 / 0.92 | 1.00 / 0.96 | 4 of 7 | pmoA, amoA, nirK |
| Marker search, 80 % coverage | 1.00 / 1.00 | 1.00 / 0.61 | 0.94 / 0.79 | 1.00 / 0.51 | 1.00 / 0.87 | 1.00 / 0.81 | 1.00 / 0.80 | 2 of 7 | pmoA, amoA, nirK, norB |
| metaFlye, loose | 0.69 / 0.92 | 0.98 / 1.00 | 0.95 / 1.00 | 1.00 / 0.67 | 0.81 / 0.91 | 0.76 / 1.00 | 1.00 / 0.76 | 2 of 7 | mcrA, nirK, nirS, norB, nosZ |
| metaFlye, strict | 1.00 / 0.54 | 1.00 / 0.65 | 0.95 / 0.88 | 1.00 / 0.37 | 0.81 / 0.91 | 0.76 / 1.00 | 1.00 / 0.76 | 0 of 7 | mcrA, pmoA, amoA, nirK, nirS, norB |
| metaMDBG, loose | 1.00 / 1.00 | 0.96 / 1.00 | 0.76 / 1.00 | 1.00 / 0.67 | 0.79 / 1.00 | 0.81 / 0.94 | 1.00 / 0.80 | 3 of 7 | amoA, nirK, nirS, norB |
| metaMDBG, strict | 1.00 / 0.92 | 1.00 / 0.63 | 1.00 / 0.69 | 1.00 / 0.37 | 0.79 / 1.00 | 0.81 / 0.94 | 1.00 / 0.74 | 1 of 7 | pmoA, amoA, nirK, nirS, norB |
| NCycDB/MCycDB profilers | 1.00 / 0.50 | 1.00 / 0.17 | 0.90 / 0.45 | 0.47 / 0.86 | 0.22 / 0.87 | 0.83 / 0.91 | 0.64 / 0.94 | 0 of 7 | see `docs/validation_status.md`, section 11 |

F1 of the same rows:

| Method | mcrA | pmoA | amoA | nirK | nirS | norB | nosZ | Same or higher than the pipeline | Median ratio error (log2) |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| **Pipeline** | 1.00 | 1.00 | 0.98 | 0.88 | 1.00 | 0.98 | 0.97 | | 0.00 |
| BATH, loose | 1.00 | 1.00 | 0.98 | 0.65 | 1.00 | 0.96 | 0.95 | 4 of 7 | 0.07 |
| BATH, strict | 0.92 | 0.39 | 0.94 | 0.31 | 1.00 | 0.96 | 0.89 | 1 of 7 | 0.24 |
| Marker search, half coverage | 1.00 | 0.76 | 0.87 | 0.73 | 1.00 | 0.96 | 0.98 | 3 of 7 | 0.11 |
| Marker search, 80 % coverage | 1.00 | 0.76 | 0.86 | 0.68 | 0.93 | 0.90 | 0.89 | 1 of 7 | 0.30 |
| metaFlye, loose | 0.79 | 0.99 | 0.98 | 0.80 | 0.86 | 0.86 | 0.86 | 1 of 7 | 0.40 |
| metaFlye, strict | 0.70 | 0.79 | 0.91 | 0.54 | 0.86 | 0.86 | 0.86 | 0 of 7 | 0.40 |
| metaMDBG, loose | 1.00 | 0.98 | 0.87 | 0.80 | 0.88 | 0.87 | 0.89 | 1 of 7 | 0.32 |
| metaMDBG, strict | 0.96 | 0.77 | 0.82 | 0.54 | 0.88 | 0.87 | 0.85 | 0 of 7 | 0.43 |

## D6331: norB on real reads

208,451 reads of ERR15316007, 86 true copies. The one mcrA copy says nothing about a rate.

| Method | Found | False | Precision / recall | F1 | mcrA (1 copy) | Pipeline against it |
| --- | --- | --- | --- | --- | --- | --- |
| **Pipeline** | 86 of 86 | 0 | 1.00 / 1.00 | 1.00 | found |  |
| BATH, loose | 86 of 86 | 16 | 0.84 / 1.00 | 0.91 | found | better |
| BATH, strict | 86 of 86 | 16 | 0.84 / 1.00 | 0.91 | missed | better |
| Marker search, half coverage | 86 of 86 | 0 | 1.00 / 1.00 | 1.00 | found | not better |
| Marker search, 80 % coverage | 62 of 86 | 0 | 1.00 / 0.72 | 0.84 | missed | better |
| metaFlye, loose | 86 of 86 | 0 | 1.00 / 1.00 | 1.00 | missed | not better |
| metaFlye, strict | 86 of 86 | 0 | 1.00 / 1.00 | 1.00 | missed | not better |
| metaMDBG, loose | 86 of 86 | 0 | 1.00 / 1.00 | 1.00 | missed | not better |
| metaMDBG, strict | 86 of 86 | 0 | 1.00 / 1.00 | 1.00 | missed | not better |
| NCycDB/MCycDB profilers | 83 of 86 | 39 | 0.68 / 0.97 | 0.80 | missed | see section 11 |

## With the search as it is now

After this comparison the pipeline's search got the option `--max-hsps 0`, which finds similar copies side by side on one read
(`validation/max_hsps/README.md`). Both read sets were searched again on 2026-12-24 and scored against the same outside calls:

| Panel | As scored first | With `--max-hsps 0` |
| --- | --- | --- |
| norB | 76 found, 0 false, F1 0.98 | 77 found, 0 false, F1 0.99 |
| nosZ | 47 found, 0 false, F1 0.97 | 49 found, 0 false, F1 0.99 |

- Panel: the other five genes are unchanged. BATH (loose) is still the same or higher for 4 of 7 genes, so the verdict stays "not better". No outside
  row is higher for any single gene any more: nosZ is now 0.99 against 0.98 for the marker search at half coverage, a difference that the
  intervals do not separate.
- D6331: every count and every verdict is the same.
- The option was tested on this panel before it was adopted, so the panel is no judge of the gain.

Files: `pipeline_scores_max_hsps0.tsv` and `verdict_max_hsps0.tsv` in both folders. All tables above stay as first scored.

## Cost on 4 CPUs

Seconds of all steps of a finished run, and the largest memory of one step. Not a race: the marker search looks for 51 marker sets and BATH for the
models of seven genes only, while the pipeline searches all genes of NCycDB and MCycDB. The pipeline's time was not measured this way.

| Approach | Panel | D6331 | Peak memory |
| --- | --- | --- | --- |
| Marker search (DIAMOND) | 1,250 s | 2,307 s | 3.1 GB |
| BATH | 78 s | 89 s | 0.4 GB |
| metaFlye, genes, HMMs, mapping | 1,357 s | 1,205 s | 3.0 GB |
| metaMDBG, genes, HMMs, mapping | 1,004 s | 1,105 s | 2.2 GB |

## What to keep in mind

- **The label table was corrected after this panel and the public mocks had shown faults**, so the panel favours the pipeline. With the labels released as
  0.6.1 the verdicts stay: BATH (loose) is then the same or higher for 5 of 7 genes (nirK 0.85, nosZ 0.91 for the pipeline), all other rows
  stay behind, and D6331 is unchanged (`panel/verdict_labels_0.6.1.tsv`). This check was added after the scores were seen.
- **The truth is KOfam's.** BATH and the assemblies use HMMs and are closer in kind to it than a protein search. BATH's extra norB calls on
  D6331 are on 16 reads; the pipeline, the marker search and the assemblies find only the one true copy there. The calls were not examined further.
- **nirK is open for everyone.** No method passes it. The marker search, BATH and the assemblies make no false nirK call but miss 33 % to 81 % of the copies; the
  pipeline misses 12 % and has 12 false calls.
- **The assemblers meet one hard and one easy case.** The panel has only about 5x depth, and D6331 is a small community. Neither says how they do on deep samples of complex soil.
- One simulated panel and one real community; D6331 judges one gene. No outside tool was run on the four environment panels.

## Changes on the way

All before any score of an outside tool was opened, except the last one:

- metaMDBG 1.4 crashed on letters other than A, C, G and T (4 letters in 4 panel reads); it got the same reads with these letters replaced.
- metaFlye failed once on the panel, because Linux refused the memory that its sorting step reserves; `vm.overcommit_memory=1` solved it.
- The run on D6331 was stopped twice (time limit of the machine, restart of the machine). metaFlye was then started from the beginning.
- The verdict script skipped a gene without true copies when the pipeline had no call on it. Mended after the scores were opened, with a test. It changes
  no number: every such count is 0.

## Files

`panel/` and `d6331/`: `benchmark_scores.tsv`, `benchmark_copies.tsv` (called and true copies), `verdict.tsv`, `steps.tsv` (seconds, peak GB, exit code; first
tries that failed are kept) and `contigs.tsv`. A test recomputes every verdict from the scores.
