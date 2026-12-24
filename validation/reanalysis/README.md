# Do the database labels change published numbers?

Readiness item P06. NCycDB ([doi:10.1093/bioinformatics/bty741](https://doi.org/10.1093/bioinformatics/bty741)) and MCycDB
are searched by many studies to count nitrogen and methane cycling genes. Some of their entries carry a gene label that
independent evidence contradicts (`assets/ghg_db_relabel.tsv`). Here reads of published studies are searched as the databases'
own profilers do it, and the same hits are counted twice: with the original labels and with the corrected ones.

The subject is the labels, not the papers. Every study listed here used the databases as published.

## 1. Which studies

Written and committed on 2026-12-23, before any paper of the pool was opened. Only the number of hits was known.
`select_studies.py` does every step that is not marked "read".

**Pool.** The union of two full-text searches on 2026-12-23, open access only:

| Source | Query |
| --- | --- |
| Europe PMC | `("NCycDB" OR "MCycDB" OR "NCyc database" OR "MCyc database" OR "NCycProfiler") AND OPEN_ACCESS:y AND IN_EPMC:y` |
| PMC (NCBI eutils) | `("NCycDB"[All Fields] OR "MCycDB"[All Fields]) AND "open access"[filter]` |

**Order.** Papers are put in the order of `md5("20261223|<doi in lower case>")`, a random order that anyone can check with
`md5sum`.

**Tests**, applied in this order; the first one that fails is the reason a paper is out.

| | A paper is in when | By |
| --- | --- | --- |
| 1 | it is a research article in a journal (no review, correction or preprint) and its full text can be opened | script |
| 2 | its text names NCycDB or MCycDB outside the abstract and the reference list | script |
| 3 | it names at least one of nirS, nirK, nosZ, mcrA, pmoA, amoA | script |
| 4 | it names an INSDC accession for which ENA has at least 6 usable samples | script |
| 5 | the authors used the database on shotgun metagenome reads, or on genes predicted from their assemblies (not only on MAGs, isolates, amplicons or transcripts) | read |
| 6 | the shotgun samples are soil, paddy soil, sediment (wetlands included), water (fresh, ground or sea), manure (compost included) or wastewater (sludge and digesters included) | read |
| 7 | the accession is the authors' own deposit of these metagenomes, and ENA's study title fits the paper | read |

A **usable** run is WGS, METAGENOMIC and PAIRED on an Illumina, BGISEQ or DNBSEQ instrument, with both FASTQ files at ENA, at
least 5 million read pairs and a mean read length of at least 100 bp. A sample with several runs counts once.

What is read for tests 5 to 7: the title, the methods and data paragraphs that name the database or an accession, and ENA's
titles. A paragraph that names the database elsewhere is shown with every digit masked. Abstracts are not read. So the choice
cannot follow what a study found.

Added on 2026-12-23, after the pool was listed and before a paper was read: a retracted paper fails test 1.

Added on 2026-12-24, after the first three excerpts, for two cases the rules did not cover. (a) When the excerpt does not say
what the database was searched with, the other methods paragraphs on assembly, gene prediction and annotation are read too; when
they do not say it either, the paper fails test 5. (b) When a data set holds several kinds of sample, more than half of them
must be of one listed environment, which is then the environment of the study; otherwise it fails test 6.

**Draw.** Down the order, a paper that passes is taken unless its environment has three studies already; stop at ten. If the
pool ends first, those left out for their environment are taken in the same order until there are ten. A data set is used
once. `considered.tsv` lists every paper of the pool with the reason it is in, out or not reached.

**Samples.** The usable samples of a study in run accession order (one run per sample, the lowest accession); six at evenly
spaced places, the middle of each sixth. Submitters list treatments in blocks, so this spreads the six over the treatments
without looking at them. They are in `studies.tsv`.
