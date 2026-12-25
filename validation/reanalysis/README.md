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
titles. A paragraph that names the database elsewhere is shown with every digit masked. Abstracts are not read. This
keeps results out of the choice as far as an excerpt allows; where it did not, see below.

Added on 2026-12-23, after the pool was listed and before a paper was read: a retracted paper fails test 1.

Added on 2026-12-24, after the first three excerpts, for cases the rules did not cover. (a) When the excerpt does not say
what the database was searched with, the other methods paragraphs on assembly, gene prediction and annotation are read too; when
they do not say it either, the paper fails test 5. (b) When a data set holds several kinds of sample, more than half of them
must be of one listed environment, which is then the environment of the study; otherwise it fails test 6.
(c) Two runs with the same number of reads and the same number of bases are the same
reads deposited twice and count as one sample. (d) A search with a chosen part of the contigs only (viral or archaeal ones) is
not a search of the community: it fails test 5. Written when papers 102 and 125 came up.

**What these rules did to the draw.** (a) put out papers 7, 33 and 88, (b) paper 18, (d) papers 102 and 125. They were written
while excerpts were read, so they are not blind to the papers they decided on. (d) changed the ten: without it paper 102
(activated sludge) would have been S10, now it is paper 140. Digits were masked, but in some excerpts a finding could be read in
words (S09 for example). Tests 5 to 7 were judged by one reader.

**Draw.** Down the order, a paper that passes is taken unless its environment has three studies already; stop at ten. If the
pool ends first, those left out for their environment are taken in the same order until there are ten. A data set is used
once. `considered.tsv` lists every paper of the pool with the reason it is in, out or not reached.

**Outcome.** Europe PMC gave 169 hits and PMC 194: 198 papers together. Out by test 1: 6, by test 2: 38, by test 3: 46, by test 4:
76. The other 32 were read: 16 pass, 16 do not. Ten were drawn (order 23 to 140), six more pass but were not needed.
`considered.tsv` has every paper, `studies.tsv` the 60 runs. The first 64 kB of each of the 60 files were fetched on 2026-12-24:
the size at ENA is the one in `studies.tsv`, byte ranges are served, and the data are FASTQ.

**Samples.** The usable samples of a study in run accession order (one run per sample, the lowest accession); six at evenly
spaced places, the middle of each sixth. Submitters list treatments in blocks, so this spreads the six over the treatments
without looking at them. They are in `studies.tsv`.

## 2. What is counted

Written and committed on 2026-12-24, before any read was searched.

**Reads.** The first 5,000,000 reads of the forward file of each sample, as they stand: no trimming, no host removal, no
merging. **Search.** The command of `NCycProfiler.PL` and `MCycDB_FunctionProfiler.PL`: `diamond blastx -k 1 -e 1e-4` against
the whole database, once per database. Only the databases a study used are searched. One read is one count for the label of its
hit; no identity, coverage or length rule is added, as the profilers have none.

**Two label sets on the same hits.** *Original*: the database's own map, `id2gene.map.2019Jul` for NCycDB (the file its profiler
reads) and `id2gene.map` for MCycDB. *Corrected*: the same map after `assets/ghg_db_relabel.tsv`:

| In the table | Class of the read | In the corrected count |
| --- | --- | --- |
| rules A and D: the entry is a named look-alike or another gene | contradicted | no |
| `min_aa:<N>`, a fused entry, and less than half of the alignment lies in the part where Swiss-Prot places the gene | contradicted | no |
| rule C: neither Swiss-Prot nor the entry's neighbours support the label | unsupported | no |
| `drop` (rules B and E) and `nirS_unresolved` (rule U): label not proven, not disproven | doubtful | yes |
| rule F: an entry without a label that Swiss-Prot shows to be the gene (a fused entry: only if half of the alignment lies in the gene) | gained | yes |
| not in the table, or judged there under another label | kept | yes |

Two more counts give the range: `only_contradicted` removes the first class only, `with_doubtful` removes the doubtful reads
too. All four are always printed.

**Genes.** nirS, nirK, nosZ, norB, amoA, pmoA in NCycDB; mcrA, pmoA, amoA, nirS, nirK in MCycDB. The databases are never added
up. The main result is nirS, nirK and nosZ in NCycDB.

**Numbers.** Per sample and per study (samples pooled): log2(corrected / original) of each gene; nirS / nirK; nosZ / (nirK +
nirS); N2O_reduction_index and CH4_balance_index from reads per Gb searched (`bin/ghg_indices.py`). Per study: the lowest and
highest sample, the Spearman correlation of the samples between the two label sets, and how many pairs of samples change places.
With six samples one exchange of neighbours gives 0.94, so the pairs say more than the correlation.

**Side results**, never used for the decision: hits at 80% identity or more only (does a strict cut-off, which some studies use,
repair the labels?); first and second half of the reads.

**Too few hits.** Under the original labels a gene needs 50 reads in a sample and 100 in a study. Below that the counts are
printed and nothing is said. An index needs 50 reads on each side of its ratio.

**Which correction table.** `assets/ghg_db_relabel.tsv` as it stands when the first read is searched; its md5 is in
`run_reanalysis.sh`, which stops at any other. A correction of the table is planned once the three public mocks are scored
(`validation/mocks/`). It goes in before the first search here, in a commit that also changes the md5, and never after it.

## 3. How many reads

nosZ was 1.4 and 2.1 of 100,000 reads in two soils (Orellana et al. 2014,
[doi:10.1128/mBio.01193-14](https://doi.org/10.1128/mBio.01193-14), Results). 5 million reads then hold 70 to 105 nosZ reads in a
sample and 420 to 630 in a study. If half of the labels were wrong, the 95% interval of the share would be 14 points either way
with 50 reads, 10 with 100 and 4 with 500. That is enough for a study and rough for a sample. A published figure for nirS was not
found, so nirS may fall below the minimum in some studies; that is then the result for them.

**Budget rule.** The search is expected to take 29 CPU-hours (section 7). S10, the smallest study, is run first. If its six
searches take more than 40 minutes on 4 CPUs, twice the estimate, every study is run with the first 2,500,000 reads instead
(`READS=2500000`, a new work folder). This is settled before anything is counted.

The start of a FASTQ file is not a random sample: it holds the first tiles of the first lane, and a sorted file would be worse.
Both label sets see the same reads, so this touches the gene counts more than the change between them. The halves of section 2
test it: a study is marked when the change of a gene differs between them by more than 0.32 (log2) and by more than three
standard errors. It stays in the decision.
In S01 to S07 the read names of the first file start at the first tile, so it is not sorted by sequence; in S08 to S10 the names
were replaced by numbers and do not tell.

## 4. An independent look at the changed labels

The corrections were made from Swiss-Prot and the databases' own neighbourhood. The check uses a third source: the domain models
of NCBI's CDD v3.21 (RPS-BLAST database of 2026-10-22), which has separate models for NirS (cd20779), NirF (cd20778), NirN
(cd20777), copper nitrite reductase (TIGR02376, cd11020, cd04208), other copper oxidases and NosZ. `cdd_models.tsv` says which
model speaks for a gene, which for a look-alike and which for neither. It was written from the names and descriptions of the
models. Domain models whose description covers both a gene and its look-alikes are "unclear". KOfam is not used.

**Sample.** Per study and gene (nirS, nirK, nosZ), 40 removed reads (contradicted and unsupported together, in the proportion
they have), 40 doubtful, 40 gained and 40 kept, drawn by `md5("20261223|run|read|gene")`. **Entry level**: the database entry each
read hit is searched against the models. **Read level**: the read itself is searched. A sequence is called for the role of its
best model; when the best model of another role is less than 5 bits behind, it is unclear.

**What it can show.** Whether the entries that lose their label are the gene according to a source that had no part in the table,
and whether the entries that keep it are. Kept reads are judged blind in the same way, so a check that confirms everything or
nothing is seen. Seven Swiss-Prot proteins (`controls.faa`) must be judged right. This is tried before the first read is
searched (part `models`); if one fails, the model table may be corrected then, in a commit of its own, and not later.

**What it cannot show.** That a read comes from a working gene, or that the organism denitrifies. CDD takes in models built by
curators who read the same literature as Swiss-Prot's, so an error shared by the field stays unseen. A read of 50 amino acids
often lies outside the part that tells NirS from NirF; the read level is printed for this reason and does not decide.

## 5. The decision, fixed now

From NCycDB, over the studies with enough reads; 0.32 is 25% up or 20% down (the tolerance of
`validation/acceptance_criteria.yaml` for abundance), 0.14 is 10% up or 9% down.

| Result | When |
| --- | --- |
| **small**, not worth a paper of its own | the median of \|log2 change\| over the studies is at most 0.14 for nirS, nirK and nosZ, the shift of N2O_reduction_index (median of the samples, then of the studies) is at most 0.14, and at most one study has a gene beyond 0.32 |
| **large** | the median of \|log2 change\| is above 0.32 for at least one of the three genes, and the check of section 4 confirms the gene in at most 20% of the removed reads and at least 80% of the kept ones (entry level, all studies together) |
| **mixed** | everything else: a paragraph with the table, not a headline |

A gene needs five studies with enough reads; if one of the three has fewer, the result is "large" for another gene or "not enough
data", never "small". `count_labels.py` applies this and prints it; nothing is decided by eye. All studies are reported,
whatever they show, under S01 to S10 with their DOI.

## 6. What this cannot say

- It does not recompute a published figure. Most studies searched genes from assemblies, some used a merged database or their own
  cut-offs. What is measured is how much the labels move the count when the same reads are searched as the profilers do it. The
  absolute numbers must not be compared with those in the papers.
- It does not say that a conclusion of a study is wrong. A change that is the same in all samples leaves a comparison between
  treatments as it was; the rank test shows how often that is so.
- The corrected labels are not the truth either. Entries that nobody has looked at stay as they were, so the change is more
  likely too small than too large. Errors that let a wrong read in although the entry is right (weak hits) are not touched.
- The pool is open-access papers that name the databases. Papers behind a paywall and data outside INSDC (many Chinese studies
  use GSA) are missing.
- Ten studies with six samples each describe the size of the effect, not its spread over all studies.

## 7. Run it

On the machine of `validation/scripts/setup_machine.sh`, after `source <dir>/activate.sh`:

```bash
R=validation/reanalysis/run_reanalysis.sh; W=<dir>/reanalysis
$R $W setup 4        # DIAMOND databases, 5 min
$R $W models 4       # CDD models (1.3 GB) and the control proteins
$R $W S10 4          # first: see the budget rule in section 3; log/searches.tsv has the seconds
for s in S01 S02 S03 S04 S05 S06 S07 S08 S09; do $R $W $s 4; done     # or one at a time
$R $W count 4        # first table, "if the independent check agrees"
$R $W check 4        # the independent look, some minutes
$R $W count 4        # final tables and verdict in $W/out
```

| Study | Database | Download | Search on 4 CPUs |
| --- | --- | --- | --- |
| S10 | NCycDB | 1.9 GB | 18 min |
| S02, S04, S05, S07, S08 | NCycDB | 1.6 to 2.1 GB each | 23 to 28 min each |
| S09 (250 bp reads) | NCycDB | 4.3 GB | 47 min |
| S01, S03, S06 | both | 1.7 to 2.2 GB each | 78 min each |

Together 22 GB of download, about 29 CPU-hours and about 9 hours on 4 CPUs: ENA gave 0.9 MB per second on 2026-12-24, so the
short parts wait for the download. The search times are scaled by bases from the search of 638 Mb of the simulated panel on 4
CPUs (NCycDB 4 min, MCycDB 7 min); those were long reads, so short reads may take longer. Memory about 4 GB (not measured on
short reads). Disk about 3 GB: two samples of reads (0.25 GB each), DIAMOND databases, 1.3 GB of CDD models; hits stay small.

A part that is stopped goes on where it was. Finished samples are skipped. Results: `out/samples.tsv`, `out/indices.tsv`,
`out/studies.tsv`, `out/verdict.tsv`, `check/check.tsv`, `check/judged.tsv`, `log/searches.tsv` (hits and seconds per search).
