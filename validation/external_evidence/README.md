# External evidence from public data: qPCR and gas flux

Two questions of the validation study need measurements that do not come from reads:

- **P08 (audit R28).** Do the counts agree with qPCR on the same DNA?
- **P14 (audit R30).** Do the counts rank with measured CH4 and N2O flux as `assets/env_hypotheses.tsv` expects?

Own samples test both directly. This folder asks what public data can answer without them.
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

## 3. The search (2026-12-23 and 2026-12-24)

Every query with its hit count is in `queries.tsv`, every dataset that was opened as a candidate in `candidates.tsv`.

- 19 Europe PMC full-text queries gave 1,258 different papers; 650 are in PubMed Central, and the text of 600 could be read. A word
  score (qPCR, gene, shotgun, flux, table) picked 233 of them; their supplements (tables, documents, PDF) were opened by script and
  searched for columns with genes or gases. Papers with hits, and the best scores without hits, were then read in excerpts.
- 8 NCBI queries (bioproject, sra, pubmed, pmc) and 16 on BioSample attribute names (`mcra`, `nosz`, `ch4 flux` and so on).
  The records with a gene copy number or a flux belong to amplicon studies (rule I2).
- **Not searched:** NEON, Dryad, Zenodo, Figshare, PANGAEA, GigaDB and publisher pages are blocked on this machine. 658 papers
  have no text that could be opened here. Of these, the titles of the 142 research papers from the closest queries (E01-E03, E05, E07,
  E08, E13-E16, E18, E19) were read, and the rest were not judged. A dataset described only there was missed.

## 4. Result

- **P08 (qPCR): no public dataset meets the rules.** One table gives copies per ng DNA for each sample with shotgun reads,
  but for 12 samples and with usable values for nirK and nirS only. No long-read dataset with per-sample qPCR was found.
- **P14 (flux): one dataset meets the rules, for N2O and with short reads.** For CH4 none does. One is to check, three need a
  request. No long-read dataset with enough units and a public flux table was found: one sewage plant has six dates
  (four with nanopore reads), and 432 cows (MinION) have CH4 only as a concentration in breath.

So P08 and P14 stay open. What follows can test the database and its curation, not the long-read count.

## 5. At most three first tests

| Rank | Dataset | Tests | Reads that are enough | Download | DIAMOND (estimate) |
| --- | --- | --- | --- | --- | --- |
| 1 | PRJEB44414, 74 wetland sites | N2O_reduction_index against N2O flux | First 0.5 Gb of R1 per run: 77 Gb, 10% of the data | 38 GB | 140 CPU-hours |
| 2 | PRJNA855145, 12 Antarctic samples | nirK and nirS against copies per ng DNA; no verdict | First 2 Gb of R1 per run: 24 Gb, 5% | 9 GB | 43 CPU-hours |
| 3 | PRJNA942440, 30 lakes, only after the checks in 6.3 | mcrA against CH4 flux | First 2 Gb of R1 per run: 60 Gb, 12% | 60 GB | 110 CPU-hours |

- Why the share is enough. Test 2: qPCR predicts 62 (nirK) and 67 (nirS) copies per sample at 2 Gb (geometric mean; lowest
  sample 5 and 8). Test 1: the medians over sites are 8.1e7 (nosZ I) and 8.9e7 (nosZ II) copies per g (sheet Fig4a). With 10 ug
  DNA per g soil (assumed, not published) that is 9 copies or about 115 reads per run. Test 3: not known before the reads.
- CPU time is scaled from the one measured run (4.88 Gb of nanopore reads: 2 h 11 min on 4 CPUs, 6.3 GB RAM with block size
  0.5, `docs/validation_status.md`). Short reads were not timed: run one run first.
- **A request is worth more than test 3.** The Australian cohort (403 cows, nanopore, CH4 in g per day) is the only set found that
  would test the long-read count against a flux.

## 6. Test rules, fixed before any read is touched

Same for all: counts and tests come from the pipeline's own scripts (`bin/ghg_read_counts.py`, `bin/ghg_env_link.py`) with the
database, curation table, criteria and hypotheses of the commit in use. Nothing is changed after the first count is seen.

**What short reads can test.** A 150-bp read can never cover half of a gene, so the pipeline's counting unit gives zero. The unit here is
the read: best hit after curation, `copies per Gb = reads per Gb x 150 / gene length`. This tests whether database, curation and
decoys pick the right genes in natural communities. It says nothing about the counting unit, fold-back reads, read
accuracy, host removal or linkage of genes on one read. Search settings: E-value 1e-5, identity >= 50% (pipeline value), read
covered >= 80%. They are a choice, not a calibration. The same counts at identity >= 70% are reported beside them, without a verdict.

### 6.1 Wetlands: N2O_reduction_index against N2O flux (P14, ecological)

| | Rule |
| --- | --- |
| Unit | Site. Reads of its samples are pooled; flux is the mean of the samples that have reads (uptake keeps its minus sign) |
| Left out | Sites with less than 0.5 Gb of R1 after the cap (7 of 74), or with fewer than 10 reads of nosZ, nirK and nirS together. List them |
| Statistic | Spearman, 95% bootstrap interval over sites, permutation p, all from `ghg_env_link.py`. No transformation: ranks |
| Zeros | A gene without reads is 0; the index adds 0.5 copies per Gb as in the pipeline. Zero or negative flux is a value |
| Support | Correlation negative, whole interval below 0 |
| Contradiction | Correlation positive, whole interval above 0. This counts against the hypothesis, not against the pipeline |
| No information | The interval contains 0. If it also lies within -0.4 to 0.4: "any link is weaker than 0.4" |

- **This is not a blind test.** The article already says that nosZ by qPCR was "positively correlated with N2O emission", and that nirK and
  nirS "showed weak or no correlation". So a contradiction is the expected outcome. It would mean that the counts
  agree with the authors' qPCR and that hypothesis `N2O_reduction_index ~ N2O_flux (-)` fails in wetland soils. Support would
  disagree with their qPCR and must be explained before it is used.
- The same run prints amoA against N2O flux. The authors report archaeal amoA as a main correlate, and only about 1 archaeal amoA read per
  run is expected at 0.5 Gb (same assumption on DNA per g). Report it without a verdict.
- The index can be worked out from the qPCR site means (sheet Fig4a) without any read. This was not done, so that these rules came
  first. Do it after this file is tagged: it is the cheapest test of the hypothesis.
- Flux was measured once per chamber. It cannot show a link that exists over a season only.

### 6.2 Antarctic samples: nirK and nirS against qPCR (P08)

| | Rule |
| --- | --- |
| Compared | Copies per Gb from reads against copies per ng / 926 from qPCR, same sample, per gene |
| Statistic | Spearman with 95% bootstrap interval over samples; bias = median of log10(reads / qPCR), bootstrap interval |
| Zeros | No read of a gene: rank lowest, and half a read for the bias. qPCR empty or above 4.6e5 copies per ng: sample left out for that gene |
| Not tested | nosZ (2 of 12 values impossible, spread of the rest 0.35), amoA (too few copies expected) |
| Verdict | None: 12 samples (rule I5). With a true correlation of 0.90 the median interval is 0.54 to 0.99 |
| Counts as a warning | Interval wholly below 0.60, or reads below qPCR by more than the criterion (nirS 0.5, nirK 1.0 log10) |
| Expected, no warning | Reads above qPCR by 0.3 to 0.8 log10: see primers below |

- The ten samples of one region (names SVL) hold eight impossible nosZ values. The two SVL samples used here come from that
  series, so give the result with and without them.

### 6.3 Lakes: mcrA against CH4 flux (P14), only if all checks pass

1. The Figshare file (doi:10.6084/m9.figshare.22743968) has a total CH4 flux per lake, and a key from lake to the archive names (numbers such as 7 and 27).
2. The authors' methods or the archive record rule out whole-genome amplification (the archive says `WGA`).
3. The flux used is the one measured within 31 days of the sediment (mid-July to mid-August 2021), diffusion plus ebullition.

Then as 6.1, with mcrA copies per Gb, expected sign +, unit = lake, at least 20 lakes. Lakes with zero mcrA reads stay in; if more than half
have zero, no test. 30 lakes find a true correlation of 0.5 in 80% of cases, so an interval that contains 0 says little.
The article compares mcrA between lake types already, so this is not blind either.

### 6.4 Primers that miss known clades

- **nosZ.** Clade II is too diverse for one universal primer set; most PCR studies looked at clade I only (doi:10.1016/j.mimet.2020.105908,
  abstract). Conventional clade I primers also "target a limited range" of clade I (doi:10.1007/s00374-021-01544-6, abstract). In six
  pasture soils clade II was about 5 times clade I in the metagenome, but 1.02 times by qPCR (doi:10.1038/srep35990). So compare with the
  sum of both assays, never with clade I alone, and expect more from reads.
- **nirK, nirS.** Conventional primers "can only detect a limited range"; newer ones found 2 to 6 times more in soils
  (doi:10.1038/ismej.2015.9, abstract). That is 0.3 to 0.8 log10.
- **mcrA.** Most of six common sets favour Methanobacteriales and Methanosarcinales and miss lineages such as
  Methanomassiliicoccaceae (doi:10.1093/jambio/lxag212, abstract). A sample rich in those can disagree without a pipeline error.
- A primer gap can lower a correlation when the missed lineages differ between samples. So before a low correlation is held
  against the pipeline, repeat it with the reads of the lineages the primers match. That second value is a diagnosis, not the verdict.

## 7. Commands (test 1; for test 2 see the end)

```bash
# DMND, ID2GENE: the DIAMOND database and id2gene table the pipeline gets. REPO: this repository. CPUS: threads
B=https://pmc-oa-opendata.s3.amazonaws.com/PMC8931052.1; F=41467_2022_29161_MOESM12_ESM.xlsx; ACC=PRJEB44414
curl -fsSO $B/$F
echo "7b984f3047401fbbd5ca62bef6ee8a9410fdaafdab96e5fc34838f49404909a5  $F" | sha256sum -c
curl -fsS -o $ACC.tsv "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=$ACC&result=read_run&format=tsv\
&fields=run_accession,sample_alias,sample_title,library_strategy,base_count,fastq_ftp"
python3 $REPO/validation/scripts/external_metadata.py wetland --table $F --runs $ACC.tsv --out meta.csv --run-list runs.tsv
mkdir -p hits; printf 'sample\tnum_seqs\tsum_len\n' > stats.tsv; N=3333333
tail -n +2 runs.tsv | while IFS=$'\t' read -r run sample url bases; do
  curl -fsS "$url" | gzip -dc 2>/dev/null | head -n $((4 * N)) > r1.fq
  got=$(awk 'NR%4==2{n++; b+=length($0)} END{print n+0 "\t" b+0}' r1.fq)
  printf '%s\t%s\t%s\t%s\n' "$run" "$got" "$bases" "$sample" >> fetched.tsv     # check: reads = N, or bases as expected
  diamond blastx -q r1.fq -d $DMND --evalue 1e-5 --id 50 --query-cover 80 -b 0.5 -c 4 --threads $CPUS \
    --outfmt 6 qseqid sseqid pident length qstart qend sstart send evalue bitscore slen >> "hits/$sample.ghg_hits.tsv"
done; rm r1.fq
awk -F'\t' '{n[$5]+=$2; b[$5]+=$3} END{for (s in n) print s "\t" n[s] "\t" b[s]}' fetched.tsv >> stats.tsv
# leave out sites below 0.5 Gb
awk -F'\t' 'NR>1 && $3<5e8{print $1}' stats.tsv | while read -r s; do echo "left out: $s"; rm "hits/$s.ghg_hits.tsv"; done
python3 $REPO/bin/ghg_read_counts.py --hits hits/*.ghg_hits.tsv --id2gene $ID2GENE --read-stats stats.tsv --min-gene-frac 0 \
  --gene-lengths $REPO/assets/ghg_gene_lengths.tsv --aliases $REPO/assets/ghg_gene_aliases.tsv \
  --relabel $REPO/assets/ghg_db_relabel.tsv --out-prefix short
python3 $REPO/validation/scripts/external_metadata.py copies --reads short_per_Gb.tsv \
  --gene-lengths $REPO/assets/ghg_gene_lengths.tsv --out copies.tsv
# leave out sites with fewer than 10 reads of nosZ + nirK + nirS (test 1 only)
python3 -c "
import pandas as pd
reads = pd.read_csv('short_counts.tsv', sep='\t', index_col=0).reindex(['nosZ', 'nirK', 'nirS']).sum()
print('left out:', *reads.index[reads < 10])
pd.read_csv('copies.tsv', sep='\t', index_col=0)[reads.index[reads >= 10]].to_csv('copies.tsv', sep='\t')"
python3 $REPO/bin/ghg_env_link.py --genes copies.tsv --metadata meta.csv --hypotheses $REPO/assets/env_hypotheses.tsv \
  --criteria $REPO/validation/acceptance_criteria.yaml --out env_associations.tsv
```

For the counts at identity >= 70%, keep the hit lines with column 3 >= 70 and repeat from `ghg_read_counts.py`.

Test 2 is the same with `B=.../PMC11014942.1`, `F=41467_2024_47392_MOESM7_ESM.xlsx`
(sha256 `0cd2726f42c793feec719e6a02bf9c91e23be501c49b2a9edc574aad239b9af9`), `ACC=PRJNA855145`, `antarctic` instead of `wetland`, and
`N=13333333`. Skip the 0.5 Gb step. The `qpcr_*` columns are in copies per Gb of DNA, so the bias is read directly from `copies.tsv` and
`meta.csv`. `ghg_env_link.py` may print a verdict for the qPCR rows (it starts at 8 samples): do not use it (rule I5). Its nosZ row is not used.

The tables are CC BY but are not committed: the command and checksum above are enough.

## 8. What no public dataset can replace

- qPCR on the **same extract** as **R10.4.1** reads, in copies per ng DNA, for mcrA, nirK, nirS and both nosZ clades, in at least 20
  samples per gene with a spread of at least 0.45 log10. Nothing public has this for any long-read technology. P08 needs own samples.
- Flux and DNA from the same plot in the same week with long reads: public only as six dates of one sewage plant.
- Extraction blanks, a spike-in and replicate extracts. None of the candidates offers them with the values.
