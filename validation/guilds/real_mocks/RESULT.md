# Guild calls on two real mocks (2026-12-25): a look, not a test with a mark

No pass mark was fixed beforehand, and one organism carries all copies, so this gives no verdict.

The counted nosZ copies of the ATCC mocks MSA-1002 and MSA-1003 (real nanopore reads, below R10 class) went through the pipeline's guild call with its default settings.
The only nosZ in both mocks is that of *Pseudomonas paraeruginosa* (`validation/mocks/atcc_msa1002_1003/genes_*.tsv`), a clade I gene. No reference is a *Pseudomonas*.

| Mock | Counted nosZ copies | clade I | clade II | Unresolved | Smallest margin (0.19 needed) |
| --- | --- | --- | --- | --- | --- |
| MSA-1002 | 50 | 50 | 0 | 0 | 0.46 |
| MSA-1003 | 26 | 26 | 0 | 0 | 0.46 |

No mock has a mcrA gene, so the methanogen and ANME calls have not been seen on real reads. D6322 was not looked at: its cleaned reads are no longer on the machine.
