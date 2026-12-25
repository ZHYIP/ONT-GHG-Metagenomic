# MSA-1002 result (run 2026-12-23/24, pipeline at tag `mocks-v1`)

**nirK and nirS fail, norB and nosZ pass. The reads are below R10-class** (median identity 0.959, the rule asks for 0.975), so by
the rule fixed before the run this mock counts neither for nor against the R10.4.1 claim. The errors are real all the same, and
the nirS one does not come from read quality. Rules: `../EXPECTED.md` and `validation/mocks/README.md`; criteria: tag
`criteria-v1`. Tables in this folder are the runner's own output, unedited. Nothing in the pipeline was changed for it.

| Gene | True copies | Found | False calls | Precision (exact 95% CI) | Recall (exact 95% CI) | Needed (precision, recall) | Verdict |
| --- | --- | --- | --- | --- | --- | --- | --- |
| nirK | 367 | 134 | 0 | 1.000 (0.973-1.000) | 0.365 (0.316-0.417) | 0.90, 0.85 | **fail** (recall) |
| nirS | 48 | 48 | 33 | 0.593 (0.478-0.701) | 1.000 (0.926-1.000) | 0.95, 0.90 | **fail** (precision) |
| norB | 218 | 217 | 8 | 0.964 (0.931-0.985) | 0.995 (0.975-1.000) | 0.90, 0.85 | pass |
| nosZ | 50 | 50 | 0 | 1.000 (0.929-1.000) | 1.000 (0.929-1.000) | 0.95, 0.80 | pass |
| mcrA, pmoA, amoA | 0 | - | 0 | - | - | - | no true copy here: only shows no false call |

- **Abundance fails**: median |log2 error| 0.092 over 10 pairs (limit 0.32), but slope -1.72 (0.9 to 1.1) and Spearman 0.15 (0.95).
  The mix is even, so most pairs hold 33 to 74 true copies and there is little range to fit a line to; the one pair outside it
  is the *B. pacificus* nirK locus below, with 207 true copies and 1 counted.
- **Fold-back rule (R37)**: 37 regions left uncounted; no read lost a true copy.
- **Open item 2 (unsupported nirK entries as decoys)**: no effect, every score is the same. *D. radiodurans* at 28x gives no
  false nirK call, with or without the rule.
- **Reference check**: *H. pylori* reads have a median identity of 0.935, below the 0.95 flag. It carries no target gene.

## The errors (explained, not rescored)

- **nirS, 33 false calls**: one gene of *P. paraeruginosa* (527 aa, contig NZ_NIQD01000012.1, 150007-151590), away from its real nirS.
  It is a third protein of the cytochrome d1 family: 31% identical to NirN (SwissProt Q9I609), 28% to the *P. aeruginosa* NirS
  (P24474), and KOfam scores it 387, under the nirS threshold of 421. NCycDB holds this very protein labelled nirS (entry
  `f86ba0fb1026e3b3293f920159e4f3b2`). It is one of the 85 unproven nirS entries of `docs/validation_status.md`, open item 3. So that
  known weakness gives false calls on real reads, and better reads would not help: the entry is the protein itself. Curation gap
  (R32), handled after all three mocks.
- **nirK, 207 missed copies**: one *B. pacificus* gene (554 aa, 182546-184210) that KOfam calls nirK (score 223, threshold 188). The
  pipeline has no hit there. Its closest SwissProt proteins are multicopper oxidases (MmcO I6WZK7 at 31%, PcoA Q47452 at 24%),
  and no NirK is among the best four, so the truth is probably wrong here. The truth stays as fixed. Without this gene recall would be
  134 of 160, 0.838 (0.771-0.891), which is still below 0.85.
- **nirK, 17 missed of 70 in *C. acnes***: the gene is a 917-aa fusion whose NirK part is aa 676 to 915. Seven of the reads do not
  hold that part, or less than a third of it; the truth counts them because they cover half of the whole gene. Ten hold all of
  it and still have no nirK hit; the cause is not established.
- **nirK, 9 missed of 33 in *S. odontolytica***: their best hit is entry `f962157e58f0888d13a7702f5465fcdc`, which the DB curation
  turned into a decoy (rule C: 34.7% identical to a proven NirK, the bar is 35%). A true gene lost to curation (R32).
- **norB, 8 false calls**: all lie on the real norB genes of *N. meningitidis* and *C. acnes*, on reads that cover 31 to 49% of the
  gene; the truth needs 50%.
- norB, 1 missed (*C. sphaeroides*): found as `partial`.

## Added after all three mocks were scored (2026-12-24)

These points change no score. They correct two explanations above.

- **nirS: "known weakness" says too much.** That protein is neither proven nor refuted as a nitrite reductase. For it: NCBI annotates the gene as
  "nitrite reductase", and its three heme d1 and catalytic histidines are those of NirS (H182, H327, H369 in *P. aeruginosa* numbering), with both
  heme c ligands. Against it: KOfam scores it 387 with a threshold of 421, and the genome has a normal nirS as well. NirN can carry the same
  histidines, so they are no proof. Its nearest relatives in the database (50 to 83% identical) are a handful of proteins from
  *Methylomonas*, *Methylobacter* and other *Pseudomonas*; no experiment on any of them was found. Such proteins are now counted in a row of their own,
  `nirS_unresolved`, and no longer as nirS (R32, rule U of `audit_ghg_db.py`).
- **nirK in *C. acnes*: the cause is known now.** The database holds the fused gene (`1051006.HMPREF1162_1504`, `765123.HMPREF9621_02692`, 912 and 914 aa),
  but our own curation had dropped both, because their NirK part is 34% identical to the nearest SwissProt NirK and the bar was 35%. Both have
  the complete active site of NirK (nine of nine residues), which now counts as proof. The same holds for the *S. odontolytica* entry.
- Rules made after seeing these errors cannot be judged on these mocks. The next test is new data (`validation/panels/README.md`, environment panels).

## How far this goes

- nirS and nosZ rest on one genome, *P. paraeruginosa*. nirK and norB rest on four each.
- The submitters did not record the chemistry. Quality filtering kept 56% of the reads and 87% of the bases.

## How it was run

As for D6322 (`../../zymo_hmw_d6322/scored/RESULT.md`): the DIAMOND search ran with the same command on consecutive blocks of
reads (9 blocks of about 0.5 Gb, all "double-indexed"), joined in read order, because one background task on the machine may last 2
hours. That limit stopped the run once, during the counting step after the search; it was resumed. All other steps are the tagged code.

- Subsample: 1,619,529 reads, 5,000,000,845 bases (`rasusa`, seed 1); 899,616 reads, 4,369,133,126 bases after cleaning.
