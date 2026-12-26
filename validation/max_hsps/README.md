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

## Result (2026-12-24, rules at 70828fd, DIAMOND 2.1.10)

**Recommended: all four points hold in all three samples.** Three more right copies, no new false call in the seven genes, no more time or memory.

| Sample | Default: right / false / missed | `--max-hsps 0`: right / false / missed | Search time | Peak memory, GB | Hits |
| --- | --- | --- | --- | --- | --- |
| kofam_truth_v1 | 350 / 14 / 18 | 353 / 14 / 15 | 880 -> 796 s (0.90) | 5.25 -> 5.26 | 596,547 -> 599,261 (+0.5%) |
| msa1002 | 45 / 1 / 17 | 45 / 1 / 17 | 673 -> 719 s (1.07) | 5.13 -> 5.13 | 967,414 -> 971,159 (+0.4%) |
| d6322 | 20 / 0 / 0 | 20 / 0 / 0 | 945 -> 903 s (0.96) | 6.46 -> 6.46 | 1,616,825 -> 1,622,553 (+0.4%) |

`counts.tsv` has the genes, `changed.tsv` the calls that differ, `runs.tsv` the machine numbers.

- **The three copies found**, all in the simulated sample, each on a read with two copies of the gene of which the default search reported one: two reads of
  *Dechloromonas aromatica* with nosZ twice, one of *Methylomirabilis oxygeniifera* with norB twice. So the loss is not special to one organism. No call of the seven genes
  went away, and in the two mocks none changed.
- **Genes outside the seven**: counts of other genes rise by a few percent (for example acdB, torZ, nirB). Only ureB in MSA-1002 falls, from 30 to 29. Measured before the length rule covered these genes (R52).
  They have no truth here, so whether the extra calls are right was not checked.
- **Fold-back reads**: the same number is recognised in both arms, and the same number of regions left uncounted (0, 8 and 37).
- **Time**: one run per arm, so differences of some percent say nothing.

**What this does not show.** The gain is small, 3 of 368 true copies, because few reads hold two similar copies. The mocks have 62 and 20 true copies and no such pair, so on real
reads the test shows no harm but no gain. Samples of 0.5 to 0.6 Gb, one DIAMOND version, one machine. The databases' other genes were not scored.

**Adopted on 2026-12-24** in `main.nf` (`DIAMOND_READS`), `run_benchmark_panel.sh` and `run_benchmark_d6331.sh`. Scores made before, the four environment panels included, used the
default search and stay as they are.
