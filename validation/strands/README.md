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
