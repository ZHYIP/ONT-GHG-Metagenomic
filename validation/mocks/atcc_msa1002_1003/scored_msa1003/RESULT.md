# MSA-1003 result (run 2026-12-24, pipeline at tag `mocks-v1`)

**nirK and nirS fail, norB and nosZ pass, as on MSA-1002 and for the same reasons. The reads are below R10-class** (median identity
0.961, the rule asks for 0.975), so by the rule fixed before the run this mock counts neither for nor against the R10.4.1 claim.
Rules: `../EXPECTED.md` and `validation/mocks/README.md`; criteria: tag `criteria-v1`. Tables in this folder are the runner's own
output, unedited. Nothing in the pipeline was changed for it.

Precision counts calls on all reads. Recall counts true copies on genomes with at least the limit-of-detection coverage.

| Gene | True copies | Found | False calls | Precision (exact 95% CI) | Recall (exact 95% CI) | Needed (precision, recall) | Verdict |
| --- | --- | --- | --- | --- | --- | --- | --- |
| nirK | 74 | 6 | 0 | 1.000 (0.590-1.000) | 0.081 (0.030-0.168) | 0.90, 0.85 | **fail** (recall) |
| nirS | 29 | 29 | 26 | 0.527 (0.388-0.663) | 1.000 (0.881-1.000) | 0.95, 0.90 | **fail** (precision) |
| norB | 261 | 260 | 0 | 1.000 (0.986-1.000) | 0.996 (0.979-1.000) | 0.90, 0.85 | pass |
| nosZ | 27 | 26 | 0 | 1.000 (0.868-1.000) | 0.963 (0.810-0.999) | 0.95, 0.80 | pass |
| mcrA, pmoA, amoA | 0 | - | 0 | - | - | - | no true copy here: only shows no false call |

- **Abundance fails**: median |log2 error| 0.006 over 9 pairs (limit 0.32), but slope 0.64 (0.9 to 1.1) and Spearman 0.52 (0.95).
  One pair does this: the *B. pacificus* nirK gene below, 68 true copies and none counted. Without it slope is 0.96 and Spearman
  0.99 over 8 pairs of 1 to 231 copies. This is an explanation, not a second score.
- **Fold-back rule (R37)**: 55 regions left uncounted; no read lost a true copy.
- **Open item 2 (unsupported nirK entries as decoys)**: no effect, every score is the same. *D. radiodurans* is at 0.1x here.
- **Reference check**: *H. pylori* reads have a median identity of 0.937, below the 0.95 flag. It carries no target gene.

## The errors (explained, not rescored)

- **nirS, 26 false calls**: all on the one *P. paraeruginosa* gene (NZ_NIQD01000012.1, 150007-151590) that gives all 33 on MSA-1002: a
  third protein of the cytochrome d1 family, in NCycDB as entry `f86ba0fb1026e3b3293f920159e4f3b2` labelled nirS (R32). Whether it is a nitrite
  reductase is unsettled: see "Added after" in `../scored_msa1002/RESULT.md`.
- **nirK, 68 missed copies**: all on the one *B. pacificus* gene that KOfam calls nirK and SwissProt places nearest to multicopper oxidases,
  so the truth is probably wrong here (`../scored_msa1002/RESULT.md`). The truth stays as fixed. Without this gene 6 of 6 are found,
  which is too few to say anything.
- **nosZ, 1 missed**: the read holds 64% of the gene and runs on into the next one. Its hit is a fused NosZ-NosD entry
  (`672f7fd69b42edf88dff011532fd5a44`, 1,064 aa), which counts only when 743 aa of it align; here 590 do. This is the cost of the rule for
  fused entries (R32), one copy of 77 over both mixes.
- **norB, 1 missed**: its best hit is entry `287.DR97_3492`, a real norB labelled "amoA homolog" in the DB. The same entry costs 4 copies on
  D6322 (R32). It is one of 222 such entries, corrected after this run.

## How far this goes

- nirS and nosZ rest on one genome, *P. paraeruginosa*, at 27x. 231 of the 261 norB copies are from *C. sphaeroides*.
- MSA-1002 and MSA-1003 are the same strains from the same study, so the two are not independent tests of the database.
- The submitters did not record the chemistry. Quality filtering kept 79% of the reads and 94% of the bases.

## How it was run

As for D6322 (`../../zymo_hmw_d6322/scored/RESULT.md`): the DIAMOND search ran with the same command on consecutive blocks of
reads (9 blocks of about 0.5 Gb, all "double-indexed"), joined in read order, because one background task on the machine may last 2
hours. That limit stopped the run once, during the search; finished blocks were kept. All other steps are the tagged code.

- Subsample: 555,962 reads, 5,000,011,238 bases (`rasusa`, seed 1); 440,052 reads, 4,718,606,547 bases after cleaning.
