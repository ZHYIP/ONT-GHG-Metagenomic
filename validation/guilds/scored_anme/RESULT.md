# Guild calls on the ANME and alkane-oxidiser panel: result (scored once on 2026-12-25)

**ANME reaches its pass mark: 61 of 61 named copies right, 9 of 70 unresolved, 16 genomes of 4 lineages. Alkane oxidisers get no verdict: the pipeline
counts 1 of their 64 genes as mcrA, so there is almost nothing to name.**

Rules: `../README.md`, sections 5, 5a and 5b (margin 0.19, `--leave-out anme_panel_v1.tsv`). One command: `validation/scripts/run_guild_panel.sh`.
22 genomes at 5x, 33,544 reads after QC. `guild_score.tsv` and `anme_v1.guild_calls.tsv.gz` are the scripts' own output; `truth.tsv` holds every true gene with at least half
of its length on a read. A test recomputes the score from them.

| Guild | Genomes, most copies right | Copies | Accuracy among resolved (exact 95 % CI) | Share unresolved (exact 95 % CI) | Needed (accuracy, unresolved) | Verdict |
| --- | --- | --- | --- | --- | --- | --- |
| mcrA ANME | 14 of 16 | 70 | 61/61 = 1.000 (0.941-1.000) | 0.129 (0.061-0.230) | 0.90, 0.50 | pass |
| mcrA alkane oxidiser | 1 of 1 | 1 | 1/1 | 0/1 | 0.90, 0.50 | none: needs 5 genomes of 3 lineages |

| Lineage | Genomes with a copy | Copies | Named ANME | Unresolved |
| --- | --- | --- | --- | --- |
| ANME-1 | 4 | 14 | 14 | 0 |
| ANME-2a, 2b | 5 | 21 | 21 | 0 |
| ANME-2c | 2 | 9 | 0 | 9 |
| ANME-2d | 5 | 26 | 26 | 0 |

- **ANME-2c shows what a lineage without a reference does.** Both ANME-2c references are the same species as a panel genome and were left out. All 9 copies then have a methanogen
  as best guild, 6 to 10 % ahead. The margin keeps them unresolved; without it they would be 9 wrong calls. In the pipeline both references are present, and how well
  they work for other ANME-2c genomes is not tested here.
- **The mcrA count holds almost no alkane oxidisers.** All 70 true ANME genes were counted, and 1 of 64 alkane-oxidiser genes (a *Syntropharchaeum*). The others find no entry
  within the search limits (50 % identity over half of the entry). KOfam does not call any of these 64 genes mcrA either.
- One genome (ANME-1, GCA_026133975.1) has no read with half of its gene, by chance at 5x.
- Not scored, as fixed: 2 ANME calls on reads that hold just under half of the gene (*Methanoperedens*, the right guild).

What this does not show: simulated reads, 1 to 6 copies per genome that are not independent, and draft genomes from metagenomes whose names come from NCBI (checked against their
whole proteome, section 5b). ANME-3 has no genome that could be tested. DNA of an ANME is not methane oxidation (section 6 of the rules).
