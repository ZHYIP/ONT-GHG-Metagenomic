# Do the other genes need a length rule?

The pipeline counts a gene copy only when the hit covers at least half of the gene's usual length. Until this test, `assets/ghg_gene_lengths.tsv` held that length for the seven target genes and
their variants only. For the 300 or so other labels of NCycDB and MCycDB (acs, pfkA, narH and so on) a hit on a short fragment in the database counted as a full copy
(`docs/validation_status.md`, section 10, item 5). This test asks whether the same rule, with a length for every gene, removes wrong copies and keeps the right ones. It does, and the pipeline now uses it.

## Rules, fixed before any copy was judged

**The usual length** (`build_lengths.py`, uses no read), in two steps:

- *Which family is it?* 20 random database entries per label are searched with the 11,801 models of KOfam's own prokaryote list. A label belongs to every model that fits at least 10 % of its entries best.
- *How long is the family?* The length that 9 of 10 of its proteins reach (10th percentile, KofamScan's thresholds) in 117 complete genomes: the four environment panels of `validation/panels`, with NCBI's annotation, without
  every species that occurs in a test sample and without the one genome that NCBI has not annotated.

The usual length of a label is that of its *shortest* family. When most of its entries hit no model, or one of its families has fewer than 5 proteins in these genomes, the label gets the length that
9 of 10 of its database entries reach. That is a weak rule but a safe one: where both can be measured (195 labels) it is at most 1.07 times the median complete protein. No
length is above the one that 1 of 10 of the label's entries reaches, in case the family is the wrong one (vhuU, 50 amino acids, fits a family of 450). The table is
`lengths.tsv`, the families are in `gene_ko.tsv` and `family_lengths.tsv`. Two easier yardsticks are wrong. The median length of the entries: most narG entries are fragments (median 219 amino acids, the whole protein has about 1,240). The number of
positions of the KOfam model: 504 for narI, whose proteins have about 230.

**Samples.** Judged first: `kofam_truth_v1` (simulated, 30 genomes), MSA-1002 and D6322 (real), with the hits of `validation/strands`. **Held back: D6331** (real, hits of
`run_benchmark_d6331.sh`). It is judged once, after the length table is final.

**Two arms on the same hits**, both with `bin/ghg_read_counts.py` as the pipeline runs it: the length table as it is, and the table with the new lengths added. Half of the length, as for the seven.

**Every counted copy of the other genes is held against the annotated genomes** (`judge_copies.py`; Pyrodigal genes, KOfam models at KofamScan's own thresholds): *right* when a gene of one of the
label's families lies there and the read covers at least half of it, *part* when the read covers less than half of it, *wrong* when no such gene lies there. Reads without a unique place and labels
without a family are not judged. KOfam gives both the lengths and the truth, but the truth comes from a model's score, not from a length.

**The rule is recommended when all points hold in each of the three samples:**

1. No call of the seven target genes changes.
2. At most 1 % of the right copies are lost.
3. At least 1 % of the judged copies are removed, and at least 9 of 10 removed copies are *part* or *wrong*.

A label that loses more than 5 % of 20 or more right copies (three samples together) gets no length, and the points are judged again without it. More than 10 such labels: not recommended.

**Then D6331**, with that table and no further change: the three points must hold there too. If they do not, the rule is not recommended.

Otherwise the failed point is named. The pipeline is not changed by this test; that is a decision of its own.

**Known before the run.** 5.0 %, 10.0 % and 14.4 % of the counted copies of these genes in the three samples cover less than half of the *median entry length*. That is the reason for this test. In the test of
`validation/strands`, 91 of 111 extra copies were acs or ackA, 90 of them from two entries of 61 and 55 amino acids, and 89 lay where Pyrodigal finds no gene. On D6331, 37 of 61 extra copies were acs from the same 61
amino acid entry. No copy that the pipeline counts was judged right or wrong before.

**Changed three times, before any copy was judged.** (1) The first version of these rules said 40 entries and all 28,558 models. That search would have taken two hours. The prokaryote list holds a family of
the same KEGG symbol for 302 of the 304 labels that have one (not for NR and gs_K00264). (2) The usual length was the number of model positions. A look at the finished table, against the hand-set lengths and
the database entries, showed that many models have far more positions than the protein has amino acids (norB 747, set by hand 450; narI, narH, ureA, rnfA about twice). Half of such a length
would have removed every real narI. The length now comes from complete proteins.
(3) It was then the median, and labels of rare families got no length. The table showed families with a short and a long form (amoB of archaea has about 190 amino acids, the median is 416; hxlA is alike), and that
the 136 labels without a length hold about a third of the counted copies. Hence 9 of 10 proteins, and the database entries where the genomes have too few. These looks used the tables of lengths and the
number of counted copies per label. The table was then committed, before the first copy was judged.

## Result (2026-12-26, table frozen 01:58:39 UTC, first copy judged 01:58:45 UTC)

**Recommended: all three points hold in the three samples and in D6331.** The rule removes 3,368 of 41,299 judged copies. 40 of these are right, of 27,054 right copies in all.

| Sample | Right copies | Partial copies | Wrong copies | Judged copies removed | Of these partial or wrong |
| --- | --- | --- | --- | --- | --- |
| kofam_truth_v1 | 8,710 -> 8,696 | 82 -> 35 | 3,454 -> 3,041 | 3.9 % | 97.0 % |
| msa1002 | 4,995 -> 4,987 | 239 -> 66 | 2,323 -> 1,897 | 8.0 % | 98.7 % |
| d6322 | 5,465 -> 5,459 | 506 -> 152 | 3,312 -> 2,412 | 13.6 % | 99.5 % |
| **D6331, held back** | 7,884 -> 7,872 | 247 -> 98 | 4,082 -> 3,216 | 8.4 % | 98.8 % |

No call of the seven target genes changes. `counts.tsv` has every label, `removed.tsv` every removed copy.

- **frmB and hcp have no length.** In the first scoring they lost 12 of 31 and 11 of 177 right copies, more than 5 %, so the rules take their length away. With them the three points held too. The cause: a
  database fragment of 77 to 170 amino acids that is almost identical to the gene scores better than the complete entries, and the complete gene on the read then looks partial. Such copies could be kept by
  asking the next longer hit of the same gene. That needs a test of its own.
- **torD** lost 6 of 92 right copies when D6331 is added. It stays in the table, because the rules allow no change after D6331 was opened.
- **What the removed copies are** (`explain_wrong.py`, a look after the verdict): 43 % of the removed wrong copies lie where the genome has no gene, against 3 % of the wrong copies that stay. The rule takes away 1,124
  of the 1,412 counted copies that lie where no gene is.

**What the rule does not solve.** After it, 28.8 % of the judged copies of these genes are still not confirmed (10,566 *wrong*, 351 *partial* of 37,931). Most are not noise: 65 % lie on a gene that fits the label's own family
but stays below its threshold, so it may be a related enzyme or a true one that KOfam is too strict for. This test cannot tell. 20 labels hold 76 % of them (pta, acdA, gpmB, nmo, mdh, serA, mdh-K00024, folA, acs and
others). Of the 180 labels with 20 or more judged copies, 112 have 90 % or more right copies and 29 have less than half. **Counts of genes outside the seven should be read with `counts.tsv` at hand.**

**Limits.** Four samples of known genomes, 63 species, most of them well studied. Truth and lengths both come from KOfam. 1,794 counted copies on reads without a unique place were not judged. A label's families come from its database entries, so a
label that is wrong for most of its entries counts as right here (narW holds narI-like proteins, fdoG formate dehydrogenase N).

**Adopted 2026-12-26 (R52).** The rows of `lengths.tsv` are now in `assets/ghg_gene_lengths.tsv`, apart from the labels that already had a length set by hand. With that table the pipeline's script makes the same calls
as the arm tested here, on all 253,422 read regions of the four samples. `run_test.sh` takes only the lengths set by hand for the arm "now", so the test can still be repeated.
