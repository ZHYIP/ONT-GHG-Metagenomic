# ATCC MSA-1002 (even) and MSA-1003 (staggered), real nanopore reads: what is scored

Rules: `validation/mocks/README.md` (fixed at tag `mocks-v1`, before any read is run).

- **Runs**: MSA-1002 = SRR25508146 (16.5 Gb), MSA-1003 = SRR25508145 (19.6 Gb); PRJNA1000750, MinION. The
  submitters did not record the flow cell or chemistry, so the README's chemistry rule decides whether these
  count as R10 evidence. 5 Gb random subsample each, seed 1.
- **References**: the RefSeq record ATCC lists for each strain (`strains.tsv`), resolved to the full assembly
  by `fetch_mock_refs.py`; assemblies and md5s in `refs_msa1002.tsv` / `refs_msa1003.tsv`. Some listed
  records are not the ATCC strain itself (e.g. *S. aureus* NC_007795.1 for BAA-1556, *P. paraeruginosa*
  NC_009656.1 for 9027). Reads from strain-specific regions then align nowhere and are not scored; each
  genome's median read identity is reported in `genomes.tsv`, and a genome below 0.95 is flagged as a
  reference mismatch.
- **Truth genes**: `genes_msa1002.tsv` (the same references serve both mixes; `genes_msa1003.tsv` is a copy).
- **Nominal coverage at 5 Gb** (DNA mass share x 5 Gb / genome size; `strains.tsv`): MSA-1002 38-150x for every
  strain; MSA-1003 0.2-443x. The observed coverage from read alignment, not the nominal, decides the LOD.

## Expectations (stated now; the committed gene tables decide)

- *P. paraeruginosa* ATCC 9027: denitrifier genes (nirS, norB, nosZ) likely.
- *N. meningitidis* BAA-335: a copper nitrite reductase (AniA, nirK family) and a qNOR (norB) likely.
- *Cereibacter sphaeroides* ATCC 17029: nitrite reductase genes possible.
- *D. radiodurans* BAA-816: no denitrifier genes expected. It belongs to the Deinococcus-Thermus group that
  many unsupported nirK-labelled DB entries come from (open item 2), and at ~76x in MSA-1002 its reads test
  whether those entries produce false nirK calls on real reads. In MSA-1003 it is ~0.3x and not informative.
- MSA-1003 tests detection near the LOD (carriers at 0.18-1.8% of DNA) and the abundance criterion across
  ~100-fold differences in carrier coverage.
