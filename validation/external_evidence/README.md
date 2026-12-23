# External evidence from public data: qPCR and gas flux

Two questions of the validation study need measurements that do not come from reads:

- **P08 (audit R28).** Do the counts agree with qPCR on the same DNA?
- **P14 (audit R30).** Do the counts rank with measured CH4 and N2O flux as `assets/env_hypotheses.tsv` expects?

Own samples are planned for both. This folder asks what public data can answer sooner.
No read was downloaded for this work.

## 1. Inclusion rules (written before the search)

A public dataset is usable if it passes every rule. A dataset that fails stays in the table with the reason.

| Rule | A usable dataset has |
| --- | --- |
| I1 Numbers | The measured value of every single sample in a public table: supplement, repository file or archive attribute. Not a value read off a figure, not only a group mean |
| I2 Reads | Public shotgun reads per sample. Not amplicons, probe capture, whole-genome amplification, sorted cells, RNA, or contigs and MAGs alone |
| I3 Same material | qPCR: the same DNA extract (class A), or another extract of the same homogenised sample (class B). Flux: the same plot, chamber, reactor, animal or water station, with the DNA sampled at most 7 days from the measurement (class A) or 31 days (class B) |
| I4 Mapping | The sample name of the table is found in the archive (alias, title, attribute), or a published key links the two. A match by order or by guess fails |
| I5 Sample number | Section 2: qPCR at least 20 samples per gene, flux at least 20 independent units |
| I6 Spread and depth | qPCR: the SD of log10 copies over the samples is at least 0.45, and the reads should hold at least 10 gene copies per sample (geometric mean), worked out from the published qPCR value |
| I7 Units | qPCR: copies per ng DNA, or copies per g with the DNA yield per g. Copies per g alone also carry the amount of DNA per g, so they allow a weaker test only. Flux: amount per area, reactor or animal and time |
| I8 Licence | Recorded for table and reads. A table is committed only under CC0 or CC BY; otherwise the download command and checksum are |

What does not count as flux: a gas concentration in water or soil pores, unless the authors turned it into a flux
(then class B), and a rate measured in bottles. The hypotheses are about flux, so tests on concentrations or bottle
rates would be new hypotheses.

**Technology decides what is tested, not whether a dataset is usable.** ONT R10.4.1 tests the claim as written. ONT R9 and
PacBio HiFi test the method, not the chemistry. Illumina reads cannot reach the counting unit (a read covering at
least half of the gene), so they test the database and its curation only.

**Verdicts.**

| Verdict | Meaning |
| --- | --- |
| usable now | Every rule passes on what was opened |
| usable with a request | Only a table or a key is missing, and the authors have it |
| to check | Everything opened passes, but the table is on a host this machine may not reach |
| not usable | A rule fails and no request can mend it |

## 2. Why these numbers

The criterion is fixed (`external_evidence` in `validation/acceptance_criteria.yaml`): Spearman >= 0.80 agrees, < 0.60
falsifies. The interval is the one the pipeline reports (percentile bootstrap, `bin/ghg_env_link.py`). A result is
**decisive** if the interval is on one side as well: agreement needs a lower bound >= 0.60, disagreement an upper bound < 0.80.

Simulated with `validation/scripts/spearman_sample_size.py`: two measurements with a known true Spearman correlation,
600 datasets per row, 1,000 resamples each.

| Samples | Median 95% interval if the truth is 0.90 | Decisive agreement if the truth is 0.90 | Decisive disagreement if the truth is 0.40 |
| --- | --- | --- | --- |
| 8 | 0.32 to 1.00 | 25% | 15% |
| 12 | 0.54 to 0.99 | 39% | 36% |
| 15 | 0.62 to 0.98 | 56% | 49% |
| 20 | 0.68 to 0.97 | 72% | 72% |
| 25 | 0.71 to 0.96 | 84% | 83% |
| 30 | 0.74 to 0.95 | 90% | 87% |
| 40 | 0.78 to 0.95 | 97% | 94% |

- **qPCR: 20 samples per gene.** Below that, a good and a bad pipeline both end without a decision too often. 12 to 19 samples
  are reported with their interval but cannot carry a verdict. Fewer than 12 are not usable. (`ENV_LINK` starts at 8; that is
  a floor for running, not for deciding.)
- **Flux: 20 independent units.** A two-sided test at 0.05 finds a true correlation of 0.6 in 80% of datasets with 20 units,
  0.5 in 80% with 30, 0.4 in 82% with 50, and 0.3 in 86% with 100. A meta-analysis of studies that report gene abundance and
  the matching process rate found a "significant but weak" link within studies (Rocca et al. 2015,
  doi:10.1038/ismej.2014.252, abstract; the full text could not be opened). So a null result from fewer than 50 units says
  nothing against the hypothesis.
- **Independent unit** = plot, reactor, animal, lake or station. Samples from several depths under one chamber share one flux
  value and count once.
- **Spread.** Even a perfect pipeline cannot reach 0.80 when the samples hardly differ. With a qPCR error of 0.2 log10
  (assumed) and 10 counted copies per sample, the best possible Spearman is 0.74 if the true SD is 0.3 log10, 0.82 at 0.4 and
  0.88 at 0.5. A true SD of 0.4 plus that error gives a measured SD of 0.45: rule I6. With 3 counted copies it is 0.73 at 0.4.
- **Expected copies.** 1 ng of double-stranded DNA is 9.26e11 bp (650 g/mol per bp), so
  `copies per Gb = copies per ng / 926`, and the expected count is that times the Gb per sample.
