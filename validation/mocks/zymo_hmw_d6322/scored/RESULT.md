# D6322 result (run 2026-12-23, pipeline at tag `mocks-v1`)

**Passes.** nirS, norB and nosZ meet the criteria, and none of the seven target genes has a false call on the 752,650
aligned reads. Rules: `../EXPECTED.md` and `validation/mocks/README.md`; criteria: tag `criteria-v1`. Tables in this
folder are the runner's own output, unedited. Nothing in the pipeline was changed for it.

| Gene | True copies | Found | False calls | Precision (exact 95% CI) | Recall (exact 95% CI) | Needed (precision, recall) | Verdict |
| --- | --- | --- | --- | --- | --- | --- | --- |
| nirS | 55 | 55 | 0 | 1.000 (0.935-1.000) | 1.000 (0.935-1.000) | 0.95, 0.90 | pass |
| norB | 45 | 41 | 0 | 1.000 (0.914-1.000) | 0.911 (0.788-0.975) | 0.90, 0.85 | pass |
| nosZ | 47 | 46 | 0 | 1.000 (0.923-1.000) | 0.979 (0.887-0.999) | 0.95, 0.80 | pass |
| mcrA, pmoA, amoA, nirK | 0 | - | 0 | - | - | - | no true copy here: only shows no false call |

- **Chemistry**: median identity 0.985, R10-class by the fixed rule (>= 0.975). The headers name no basecall model.
- **Abundance**: median |log2 error| 0.031 over 3 pairs (limit 0.32). Three pairs are too few for the slope and rank tests.
- **Fold-back rule (R37)**: 285 regions left uncounted; no read lost a true copy.
- **Open item 2 (unsupported nirK entries as decoys)**: no effect here; this mock has no nirK.

## How far this goes

- All true copies come from one genome, *P. aeruginosa*, about 50 reads per gene. The verdicts use the point estimates, as
  fixed; the exact interval of norB recall reaches below its limit. The `*_ci` columns of the score tables are bootstrap
  intervals and read 1.000-1.000 when there is no error; use the exact ones above.
- The NirN decoy is the *P. aeruginosa* protein itself, so "no NirN counted as nirS" says little about other bacteria.
- Observed coverage is uneven (54x *P. aeruginosa* to 321x *S. enterica*), although the product is specified at 14% per bacterium.

## The missed copies (explained, not rescored)

- **norB, 4 reads**: the best hit of all four is DB entry `287.DR97_3492`, the NorB of *P. aeruginosa* itself (COG3256), which
  the source database labels "amoA homolog". It therefore acts as a decoy. A curation gap (R32), to be handled after all
  three mocks are scored.
- **nosZ, 1 read**: covers 57% of the gene, and its hit was shorter than half of it, so the call is `partial`.
- nirS shows 55 in the scores and 54 in `abundance.tsv`: one read joins an *S. enterica* and a *P. aeruginosa* fragment, and
  the abundance table files it under its longer part.

## How it was run

One background task on the machine used may last 2 hours, and the DIAMOND search needs about 2.5 hours there (4 CPUs). Two
attempts were stopped by that limit, neither by an error. The search was then run with the same command and arguments on
consecutive blocks of reads (first 3.0 Gb from the stopped unsplit search, then 4 blocks of about 0.5 Gb), joined in read order;
every other step is the tagged code.

- **Check, made before any score was seen**: 0.84 Gb was searched both ways. Of 57,993 reads with hits, one differs: it has 6
  fewer hits (of 2,260,858) in the split search. Its two `non_target` rows disappear; every gene count is the same. The cause
  is not established; the search result seems to depend very slightly on how DIAMOND groups the reads.
- **Side finding**: DIAMOND picks its algorithm by input size. On 3,000 of these reads, "query-indexed" (chosen for small
  inputs) gave 57,138 hits and "double-indexed" (chosen for large ones) 58,601. The split run stops if a block does not use the
  double-indexed one. Whether this matters for samples with few reads is open, to be measured after the mocks.
- Subsample: 770,625 reads, 5,000,001,345 bases (`rasusa`, seed 1); 762,583 reads, 4,988,039,085 bases after cleaning.
