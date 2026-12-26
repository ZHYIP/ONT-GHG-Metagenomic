# Should the read search look at each strand by itself?

With `--long-reads`, DIAMOND 2.1.10 aligns each database protein only on the strand of its best seed hit on the read
(`docs/validation_status.md`, section 10, item 4). Two copies of a gene in opposite orientation on one read are then both found only if different
proteins fit them best. A search with `--strand plus` and one with `--strand minus`, joined, lifts the limit. This test asks what that does.

## Rules, fixed before any of these searches

**Whole samples**, the three of `validation/max_hsps`, prepared by its script: `kofam_truth_v1` (simulated, 30 genomes at 5x, KOfam truth), MSA-1002 and D6322
(real, first 600 Mb of the run's file). All were scored before, so only the difference between the two searches counts.

**`inverted_pairs_v1`**, made for this question (`make_pairs.py`): for each truth gene of `kofam_truth_v1`, a contig with 3 kb of its genome, the gene with 500 bp on either
side, the next 2 kb, the same gene block again as reverse complement, and the next 3 kb. A gene is left out when a contig ends too early or when another truth gene lies in
these parts. Badread as for the panel, 10x, seed 1. The two copies are identical, so this is the worst case and not a picture of nature.

**Two arms on the same reads**: the pipeline's command (`main.nf`, `DIAMOND_READS`), and the same run twice, with `--strand plus` and `--strand minus`, hits joined.
Everything else is the same: QC, block size 0.5, fold-back step, curation, counting. 4 CPUs, one search at a time, nothing else running. The arm that goes first
changes from sample to sample.

**Reported** per sample: right, false and missed copies of the seven genes in both arms, every call that differs, search time (sum of the two searches), peak memory, hits, fold-back
candidates and their time, and how many reads hold two true copies of one gene in opposite and in the same orientation. On the mocks only calls on reads that align to a reference are scored.

**The two-strand search is recommended when both points hold:**

- **A. It is needed and it helps.** On the reads of `inverted_pairs_v1` that hold both copies, the pipeline's search finds less than 95 % of the true copies, and the two-strand search finds at
  least half of those it misses.
- **B. It does no harm in any of the three whole samples:** (1) no gene has fewer right copies; (2) false calls of the seven genes together grow by at most 1 % of the pipeline's counted
  calls, and by no more than the right copies do; (3) no gene that meets its precision minimum in `acceptance_criteria.yaml` falls below it; (4) the search takes at most 1.5 times
  as long, and its peak memory grows by at most 20 %. These are the four points of `validation/max_hsps`.

Otherwise it is not recommended and the failed point is named. The known risk is in B2: a fold-back read whose return half is too noisy for the fold-back step shows both halves
in the two-strand search and would count twice. The pipeline is not changed by this test; that is a decision of its own.

**Known before the run:** the mini data (the tied fold-back read gives the same pair of hits in 100 of 100 two-strand searches), and that `kofam_truth_v1` has one natural pair in opposite
orientation close enough for one read (*Nitrospira moscoviensis* nirK, 11.9 kb apart).

## Result (2026-12-25, rules of 14:52 UTC, first search 15:03 UTC, DIAMOND 2.1.10)

**Recommended: point A holds, and point B holds in all three whole samples.** The search on each strand finds copies that the pipeline's search cannot see, and it changes no call of the seven
genes in the whole samples. The same zero says that such copies are rare: on these samples nothing is gained either.

**A. Made inverted pairs** (71 genes, 463 reads that hold both copies):

| | Right copies of 926 | Share |
| --- | --- | --- |
| Pipeline's search | 805 | 86.9 % |
| Each strand by itself | 890 | 96.1 % |

It finds 85 of the 121 copies that the pipeline's search misses (70 %). The other 36 are all nirK, 32 of them of the two archaea *Nitrosopumilus maritimus* and *Nitrososphaera viennensis*, whose
nirK the databases hardly hold. False calls on all reads of this sample: 4 in both arms.

**B. Whole samples:**

| Sample | Right / false / missed, both arms | Search time | Peak memory, GB | Hits |
| --- | --- | --- | --- | --- |
| kofam_truth_v1 | 353 / 14 / 15 | 913 -> 947 s (1.04) | 5.25 -> 5.96 (+14 %) | 599,261 -> 601,632 (+0.4 %) |
| msa1002 | 45 / 1 / 17 | 769 -> 799 s (1.04) | 5.10 -> 5.82 (+14 %) | 971,159 -> 973,501 (+0.2 %) |
| d6322 | 20 / 0 / 0 | 1048 -> 1127 s (1.08) | 6.46 -> 7.18 (+11 %) | 1,622,553 -> 1,642,063 (+1.2 %) |

`counts.tsv` has the genes, `pairs.tsv` the reads with two copies, `runs.tsv` the machine numbers. `changed.tsv` is empty because no call of the seven genes differs.

- **Cost**: each one-strand search takes about half the time, so two cost 4 to 8 % more. One run per arm.
- **Natural pairs**: in `kofam_truth_v1` two reads hold two copies of a gene in opposite orientation, and both searches find all four copies. The mocks have none.
- **Fold-back reads**: more are recognised, 67 -> 68, 49 -> 65 and 368 -> 584, because hits on both strands now show. The feared double count of the seven genes did not happen.
- **Genes outside the seven** (no truth here): 9, 15 and 87 counted copies more, 4, 4 and 23 fewer. Of the 111 more, 91 are acs or ackA. 90 of these come from two database entries of 61 and
  55 amino acids, and 89 lie where Pyrodigal finds no gene. They are most likely false. The pipeline's search counts such short entries too: the length rule covered only the seven
  genes when this was measured. It has covered the others since 2026-12-26 (R52), so a rerun counts fewer of them.

**Corrected after the first scoring.** The scorer took both copies of 11 of the 71 made pairs for the same orientation, because neither strand has a stop codon on the way. By construction all 71 are
inverted. It now also looks at the last and the first codon. First scoring for point A: 684 and 758 of 790 copies, 74 of 106 missed copies found, the same verdict. Nothing else changed.

**What this does not show.** How often nature has such pairs, and a gain on real reads. The made copies are identical and 3 kb apart, the worst case. Samples of 0.5 to 0.6 Gb, one DIAMOND version,
one machine.

**Adopted on 2026-12-25** (R51) in `main.nf` (`DIAMOND_READS`), `run_benchmark_panel.sh`, `run_benchmark_d6331.sh` and `run_guild_panel.sh`. "The pipeline's search" above is the one search of both
strands used until then. Scores made before, the environment and ANME panels included, stay as they are.
On the D6331 reads of `run_benchmark_d6331.sh` (real, 0.98 Gb, searched after the adoption, so not part of the rules) both searches give the same scores: norB 86 of 86, mcrA 1 of 1, no false
call. 318 -> 885 fold-back reads are recognised, and 61 counted copies of other genes come and 18 go, of 13,998; 37 of the 61 are acs from the 61 amino acid entry.
