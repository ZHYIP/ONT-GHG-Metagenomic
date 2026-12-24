# Should the read search use `--max-hsps 0`?

DIAMOND keeps one alignment per database entry and read. A read with two similar copies of a gene can lose one of them
(`validation/panels/scored_env/RESULT.md`, "New finding"). `--max-hsps 0` lifts the limit. This test asks what the option does to whole samples.

## Rules, fixed before any of these searches

**Samples**, none of them one of the four environment panels:

| Sample | Reads | Truth |
| --- | --- | --- |
| `kofam_truth_v1` | simulated, 30 genomes at 5x, all of them | KOfam, from the panel's build |
| MSA-1002, SRR25508146 | real, first 600 Mb of the file | committed `genes_msa1002.tsv`, reads placed with minimap2 as for the mock |
| D6322, SRR24893244 | real R10.4.1, first 600 Mb of the file | committed `genes_d6322.tsv`, likewise |

All three were scored before with the default search, and `kofam_truth_v1` was used to correct the pipeline. Here only the difference between two searches counts.

**Two arms on the same reads**: the pipeline's command (main.nf, `DIAMOND_READS`), and the same with `--max-hsps 0`. Everything else is the same: QC, block size 0.5,
fold-back step, curation, counting. 4 CPUs, one search at a time, nothing else running. The arm that goes first changes from sample to sample.

**Reported** per sample: right, false and missed copies of the seven genes in both arms, every call that differs, search time, peak memory, hits, time of the fold-back step.
On the mocks only calls on reads that align to a reference are scored, as in `validation/mocks/README.md`.

**The option is recommended when all of this holds in every sample:**

1. no gene has fewer right copies than with the default;
2. false calls of the seven genes together grow by at most 1% of the default's counted calls, and by no more than the right copies do;
3. no gene that meets its precision minimum in `acceptance_criteria.yaml` with the default falls below it;
4. the search takes at most 1.5 times as long, and its peak memory grows by at most 20%.

Otherwise it is not recommended and the failed point is named. The pipeline is not changed by this test; that is a decision of its own.
