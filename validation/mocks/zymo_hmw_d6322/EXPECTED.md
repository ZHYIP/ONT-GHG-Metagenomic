# ZymoBIOMICS HMW DNA Standard (D6322), real R10 reads: what is scored

Rules: `validation/mocks/README.md` (fixed at tag `mocks-v1`, before any read is run).

- **Run**: SRR24893244 (PRJNA934154, GridION, study "Nanopore_R10.4.1_zymo_hmw_mock", 5 kHz, sup basecalls,
  16.3 Gb); 5 Gb random subsample, seed 1. The study's 5 kHz hac (SRR24893245) and fast (SRR24893246) runs are
  not used.
- **References**: Zymo's D6322 reference genomes (`D6322.refseq.zip`, linked from the product datasheet), md5s
  in `refs_d6322.tsv`. Composition by genomic DNA: *P. aeruginosa*, *E. coli*, *S. enterica*, *E. faecalis*,
  *S. aureus*, *L. monocytogenes*, *B. subtilis* 14% each; *S. cerevisiae* 2%.
- **Truth genes**: `genes_d6322.tsv` (KofamScan, committed before the run).

## Expectations (stated now; the committed gene table decides)

- *P. aeruginosa* is a denitrifier, so nirS, norB (cNOR) and nosZ copies are expected. If KOfam confirms them,
  these are the first real-read recall tests of the three genes; the D6331 mock has none of them.
- **What the committed table says (2026-12-23, before any read)**: *P. aeruginosa* carries one nirS, one norB and one
  nosZ; no other gene and no other genome is in the truth.
- The other strains are not denitrifiers; every counted nirS, nirK, norB or nosZ call on their reads is a false
  call, as is any mcrA, pmoA or amoA call.
- Coverage at 5 Gb should put every bacterium far above the 3x LOD, so no carrier is excluded from recall
  for depth.
