# Guild calls on the environment panels: result (scored once on 2026-12-24, commit 6948377)

**nosZ clade I, nosZ clade II and mcrA methanogen reach their pass marks. The ANME guild gets no verdict: one genome.**
Rules: `../README.md`, section 5 (margin 0.19, `--leave-out env_panels_v1.tsv`). All four panels are scored together, on the calls of
`validation/panels/scored_env/`. `guild_score.tsv` and the `*.guild_calls.tsv.gz` tables are the scripts' own output.

| Gene, guild | Genomes, most copies right | Copies | Accuracy among resolved (exact 95% CI) | Share unresolved (exact 95% CI) | Needed (accuracy, unresolved) | Verdict |
| --- | --- | --- | --- | --- | --- | --- |
| nosZ clade I | 9 of 9 | 63 | 63/63 = 1.000 (0.943-1.000) | 0.000 (0.000-0.057) | 0.90, 0.20 | pass |
| nosZ clade II | 10 of 10 | 73 | 73/73 = 1.000 (0.951-1.000) | 0.000 (0.000-0.049) | 0.90, 0.20 | pass |
| mcrA methanogen | 10 of 11 | 122 | 89/89 = 1.000 (0.959-1.000) | 0.270 (0.194-0.358) | 0.95, 0.50 | pass |
| mcrA ANME | 1 of 1 | 8 | 8/8 = 1.000 (0.631-1.000) | 0.000 (0.000-0.369) | 0.90, 0.50 | none: needs 5 genomes of 3 lineages |

Genera without a reference (the harder case) give the same: nosZ clade I 48/48, clade II 72/72, mcrA methanogen 88/88 with 0.273 unresolved.

- **The 33 unresolved mcrA copies come from four genera**: *Methanothrix* 26 (17 *M. thermoacetophila*, 9 *Methanothrix* sp.), *Methanosarcina acetivorans* 6,
  *Methanobrevibacter acididurans* 1.
- **Closest call**: all 5 manure copies of *Methanosarcina acetivorans*, a methanogen, have an ANME reference as best hit. Only the margin keeps them
  unresolved. This genome is the one of 11 without a right call, and a smaller margin would have made wrong ANME calls.
- **Not scored, as fixed**: 20 nosZ copies of *Rhodobacter xanthinilyticus* (disputed genome), all called clade II; 1 mcrA call without truth
  (a *Methanosarcina* gene with 49.8% on the read), unresolved.
- Copies of one genome are not independent; the genome counts are the safer reading.
- **Not tested**: alkane oxidisers, haloarchaea, any ANME other than *Methanoperedens* BLZ2 (its genus is among the references).
