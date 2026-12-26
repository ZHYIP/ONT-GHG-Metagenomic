# Result: the labels change published-style counts of nirS a lot

Readiness item P06. Rules: `../README.md`, fixed before the first read was searched and not changed since. All 60 samples of the
ten studies were searched on 2026-12-25 with 5,000,000 reads each (78 searches, 3.9 hours). No sample is missing.

**Verdict by the rule of section 5: large for nirS.** With the corrected labels the median study keeps 31% of its nirS reads.
nirK and nosZ also change by more than the limit, but the independent check does not support them as the rule asks.
They are not part of the verdict.

| Gene | Median \|log2 change\| (limit 0.32) | Range | Removed reads confirmed as the gene (limit 20%) | Kept reads confirmed (limit 80%) | Result |
| --- | --- | --- | --- | --- | --- |
| nirS | 1.69 | -3.38 to -0.79 | 3 of 400, 0.8% | 380 of 380, 100% | large |
| nirK | 0.37 | -0.78 to -0.12 | 74 of 400, 18.5% | 286 of 400, 71.5% | not supported: kept reads |
| nosZ | 0.82 | -1.36 to -0.11 | 212 of 400, 53.0% | 391 of 400, 97.8% | not supported: removed reads |

The shift of N2O_reduction_index is 0.19 (median of the studies). It goes down in some studies and up in others.

## Per study

Reads in NCycDB with the original → the corrected labels (log2 change), six samples pooled. The index column is the median of the samples.

| Study | Environment | nirS | nirK | nosZ | N2O_reduction_index |
| --- | --- | --- | --- | --- | --- |
| S01 | paddy soil | 2132 → 974 (-1.13) | 5148 → 3895 (-0.40) | 4279 → 2688 (-0.67) | -0.09 |
| S02 | soil | 882 → 132 (-2.74) | 4414 → 3501 (-0.33) | 2545 → 1127 (-1.18) | -0.63 |
| S03 | water | 1525 → 463 (-1.72) | 4757 → 3860 (-0.30) | 1537 → 599 (-1.36) | -0.81 |
| S04 | sediment | 5980 → 3457 (-0.79) | 3410 → 2591 (-0.40) | 7404 → 5725 (-0.37) | +0.26 |
| S05 | soil | 1973 → 622 (-1.67) | 5866 → 4826 (-0.28) | 4628 → 2978 (-0.64) | -0.12 |
| S06 | sediment | 2984 → 1639 (-0.86) | 954 → 554 (-0.78) | 3435 → 1903 (-0.85) | -0.01 |
| S07 | sediment | 3433 → 1878 (-0.87) | 1337 → 835 (-0.68) | 4607 → 2669 (-0.79) | +0.06 |
| S08 | soil | 574 → 55 (-3.38) | 3663 → 3060 (-0.26) | 2613 → 1447 (-0.85) | -0.54 |
| S09 | water | 1751 → 485 (-1.85) | 4444 → 3314 (-0.42) | 3610 → 1528 (-1.24) | -0.57 |
| S10 | wastewater | 656 → 90 (-2.87) | 10915 → 10079 (-0.12) | 4599 → 4268 (-0.11) | +0.08 |

The DOI of each study is in `../studies.tsv`. The subject is the database labels, not the papers: these are not their numbers.

## How firm is the nirS result

- **All ten studies** are beyond the limit. The change is alike in the first and second half of the reads.
- **The strictest count gives a much smaller change.** Removing only the contradicted reads (look-alike or other gene) gives a median of
  0.38, still above the limit. The other 58% of the removed nirS reads hit entries without support for nirS. The check finds
  no NirS domain in 274 of the 277 drawn, but no NirS look-alike either. Best models of frequent ones: cytochrome c oxidase
  subunit II, thiosulfate dehydrogenase.
- **A strict cut-off does not repair it.** With hits at 80% identity or more, the median is 0.36 for nirS. It falls to 0.12 for nirK
  and 0.13 for nosZ. This is a side result.
- **Order of samples.** 31 of 150 pairs of samples change places for nirS, 9 for nirK and 18 for nosZ. A comparison between
  samples of one study often stays as it was, but not always.
- nirS / nirK falls to between 0.12 and 0.98 of its value (median of the samples of a study).
- **One entry weighs much.** `644107.SL1157_A0200`, whose best domain model is NirN, has 2,804 of the 5,115 contradicted nirS reads.

## Why nirK and nosZ failed the check

This was looked at after the verdict. It explains the failure and changes no number.

- **nosZ, removed reads.** All 212 confirmed reads hit two fused entries. Both contain NosZ, so the check, which judges the whole
  entry, says NosZ. The reads lie elsewhere. `1051075.PDI_0609` (1,011 amino acids) is NosZ from about 426 on; 7,292 of its 7,308
  reads were removed, and they align before that, where the domain models show an aminotransferase. In
  `672f7fd69b42edf88dff011532fd5a44` the removed reads align to the NosD part. Of the 400 removed reads searched themselves,
  none is called NosZ, 12 are called look-alike and 388 have no model.
  The weakness is in the check: the entry level cannot judge a fused entry. The rule was fixed, so nosZ stays "not supported".
- **nirK, removed reads.** The 74 confirmed reads also hit fused entries. None of the 400 removed reads is called NirK when searched itself.
- **nirK, kept reads.** The 86 look-alikes hit two entries, `408404934` and `328950069`. Their best model is cd11024, a two-domain
  laccase related to nitrite reductase. They hold 7,607 of the 35,718 kept nirK reads. The correction table does not list them.
  If they are look-alikes, the corrected nirK counts are still too high. This is a finding for a later version of the
  table, not a reason to change it here. Another 28 kept reads hit entries without a model.

## Other genes

norB changes by at most 0.05 and amoA not at all where there are enough reads. pmoA has enough reads in one study only (no
change), mcrA in none, so CH4_balance_index could not be tested. In MCycDB nirS changes by -0.28 to -1.23 and nirK by -0.57
to -0.76 (three studies).

## Limits

- Section 6 of the rules holds: no published figure was recomputed, and the corrected labels are not the truth.
- The first 5 million reads of a file are not a random sample.
- The check drew 40 reads per study and group. Many share an entry, so the intervals in `check.tsv` are too narrow.
- Domain models can say that a protein lacks the NirS domain. They cannot say what a short read comes from.

## Files

`verdict.tsv`, `studies.tsv`, `samples.tsv`, `indices.tsv` (counts and changes), `check.tsv`, `judged.tsv` (independent check),
`searches.tsv` (hits and seconds per search). `tests/test_reanalysis.py` derives the verdict again from these tables.
