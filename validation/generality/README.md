# Does the method work beyond CH4 and N2O genes, and beyond Nanopore?

Row P10 of `docs/publication_readiness.tsv`. Everything so far was seven genes on Oxford Nanopore reads. This test takes the same counting, unchanged, to PacBio HiFi reads and to a database of the
sulfur cycle, each with its own truth.

## Rules, fixed before a read file was fetched

**Reads.** Two real communities of strains with known genomes:

| Sample | Reads | Community | Used for |
| --- | --- | --- | --- |
| `mock001_hifi` | PacBio Sequel II HiFi, ERR9765783, all 5.4 Gb | MOCK_001 (Meslier et al. 2022, doi:10.1038/s41597-022-01762-z), 71 bacteria and archaea | verdict, both gene sets |
| `msa1003_hifi` | PacBio Sequel II HiFi, SRR9328980, a random 5 Gb of 20.5 (by a hash of the read name) | ATCC MSA-1003, 20 bacteria | verdict, second community, opened after the first is scored |
| `mock001_r9` | Oxford Nanopore MinION R9, ERR9765780, all 3.1 Gb | MOCK_001 | reported without a verdict: about 11 % errors, and the pipeline claims R10.4.1 |

57 of the 71 strains occur in no earlier test of this pipeline. `strains_mock001.tsv` has the paper's genomes and shares, `refs_mock001.tsv` the md5 of each genome.

**Gene sets.** *Seven*: mcrA, pmoA, amoA, nirK, nirS, norB, nosZ with the shipped database and settings. *Sulfur*: SCycDB (Yu et al. 2021, doi:10.1111/1755-0998.13306, 207 labels, 911,805 entries, commit f107be1), as published.
Ten markers are judged: dsrA, dsrB, aprA, aprB, sat, soxB, sqr, fccB, asrB, phsA. They stand for sulfate reduction, sulfite reduction, and the oxidation or reduction of sulfide and thiosulfate.

**Nothing is tuned for the sulfur genes.**

- The usual length of each label comes from `validation/gene_lengths/build_lengths.py`, unchanged, from 116 complete genomes without any species of the two communities (`sulfur_gene_lengths.tsv`).
- No entry is renamed or left out (`no_relabel.tsv`). The seven genes had such a curation; here the database is taken as it comes.
- Two labels are read as another one, by one rule: more than half of the label's 20 sampled entries fit the family of a marker best (`sulfur_gene_ko.tsv`). These are `rdsr` = dsrB (0.95) and `psrA` = phsA (0.53;
  KEGG has one family for both). This uses KOfam, as the truth does.

**Truth.** Pyrodigal genes of the genomes, KOfam models at KofamScan's own thresholds: 51 copies of the seven (no pmoA) and 176 of the ten in MOCK_001 (`genes_mock001_*.tsv`); 10 and 13 in MSA-1003.
A read holds a true copy when it covers at least half of the gene. Reads are aligned to the genomes with minimap2 (`map-hifi`, or `map-ont` for R9), primary alignments with MAPQ 20 or more.

**Score**, as for every mock community here: precision on all reads that align, recall on genomes with 3x or more. A gene with fewer than 10 true copies there gets no verdict.

| Point | Holds when |
| --- | --- |
| A. Another platform | in `mock001_hifi` and in `msa1003_hifi` every judged gene of the seven meets its marks in `validation/acceptance_criteria.yaml` |
| B. Another gene set | in both, every judged sulfur gene has precision of at least 0.90 and recall of at least 0.80 (`sulfur_criteria.yaml`), the lowest marks that any of the seven has |
| C. Abundance | in `mock001_hifi`, for each gene set: median error of at most 0.32 in log2, log-log slope 0.9 to 1.1, Spearman at least 0.95 |

A gene that misses its marks is named, and the claim is made without it. When more than a quarter of the judged genes of a set miss, the claim is not made for that set. No length, label, mark or
setting changes after the first score.

**Reported next to it, without a verdict:** (1) the sulfur genes counted as SCycDB's own script does it (`diamond blastx -k 1 -e 1e-4`, one count per read); (2) the same pipeline hits without the length
table; (3) all 207 labels, each counted copy held against the genomes as in `validation/gene_lengths`; (4) what every false call and every missed gene of the ten is.

**Known before the run.** The quality and length of the first 456 reads of ERR9765783 (median Q38.6) and the first 752 of SRR9328980 (median Q37.2), looked at to be sure that they are HiFi reads. No gene was
searched in any read. MSA-1003 was scored before with Nanopore reads (`validation/mocks`). SCycDB holds very many fragments: half of its dsrB entries are shorter than 126 amino acids, the
protein has about 366.

**Run.** `run_test.sh`, parts `prep`, `reads`, `run`, `profiler`, `labels`.

**After the rules were pushed, before the first real read was scored:** the script was tried once on 908 artificial reads cut from the MOCK_001 genomes, to find crashes. `explain_calls.py` (point 4) was written then.
That trial showed one true dsrA that the truth does not have: *Desulfovibrio piger* is a draft genome with 80 gaps, and one of them lies in a dsrA. Calls there count as false; the rules stay.
The searches run in blocks of reads (`validation/scripts/diamond_in_blocks.py`), as for the earlier mocks, because one search takes longer than a job may run here.
