# Guild of a counted mcrA or nosZ copy (readiness row P09)

Status: in the pipeline (`bin/ghg_read_guilds.py`, audit row R47). Scored once on the environment panels ([scored_env](scored_env/RESULT.md)) and once on the add-on
panel ([scored_anme](scored_anme/RESULT.md)): methanogen, ANME and both nosZ clades reach their marks; alkane oxidisers and haloarchaea have no verdict and are not named.
Sections 1 to 4 were committed (6c2878d) before the first leave-one-out run, sections 4a to 6 before any validation run, 5a and 5b before any read of the add-on panel.

## 1. Definitions, and what decides the label

| gene | guild | who | source opened |
| --- | --- | --- | --- |
| mcrA | `methanogen` | archaea that make methane, all orders, also the mcr copy of *Ca.* Methanoliparum | NCBI taxonomy; Zhou 2022, Krukenberg 2024, Wu 2024, Nobu 2016 (abstracts) |
| mcrA | `anme` | ANME-1 (Methanophagales), 2a and 2b (Methanocomedenaceae), 2c (Methanogasteraceae), 2d (Methanoperedenaceae, *Methanoperedens*), 3 (*Methanovorans*) | Chadwick 2022, Table 1 and text |
| mcrA | `alkane_oxidiser` | the divergent mcrA-like genes (acrA) of *Syntropharchaeum*, Bathyarchaeia, GoM-Arc1 (*Argoarchaeum*, *Ethanoperedens*), Alkanophagales, Hadarchaeia and the acr copy of Methanoliparia: neither methanogen nor methanotroph | Chadwick 2022 Fig. 1 legend; Hahn 2020 Fig. 3 legend and text; Laso-Perez 2019; Zehnle 2023 Fig. 3 legend |
| nosZ | `clade_I`, `clade_II` | the two clades of the NosZ tree | Graf 2014, Figure S5: 314 full-length proteins, each strain named and shaded by clade |
| nosZ | `haloarchaea` | halophilic archaea, "outside Clade I and II" | Graf 2014, Figure S5 and Fig. 2 legend |

The label is the organism for mcrA and the place in the published tree for nosZ, never the similarity to our own references.

**mcrA groups a to f.** The letters are names of clone-library groups. Hallam 2003 (abstract) defines five new mcrA types,
four of them ANME-1 or ANME-2; Loesekann 2007 (abstract) gives group f to ANME-3. Which letter is which ANME-1 or ANME-2
cluster stands in the full texts, which could not be opened, so the lineage names are used here and not the letters.

**Tree or signal peptide?** The tree defines the clade. Jones 2013 (abstract) finds the two clades in the phylogeny and reports the
signal peptides as a structural difference "not considered in the phylogeny". Clade I is exported by Tat, clade II mostly by Sec
(Sanford 2012, abstract; Bell 2024, text). It is not a strict rule: in our own references the clade II proteins of *Sphaerobacter*,
*Thermomicrobium* and *Ferroglobus* start with a twin-arginine stretch (FNRRTVLKG, for example). Also, a read of the 3' half of the gene has no signal peptide.
So the peptide is a check and not the label.

**Not covered.** Haloarchaeal NosZ is put outside both clades by Graf 2014 and in clade I by Bernabeu 2021: it gets its own guild.
A third NosZ family (He 2025, named "clade III" in Bakken 2026) has no reference here. Lineages whose mcr has only been
inferred to be methanogenic or not (Nezhaarchaeota, mcr-bearing Archaeoglobi) are left out. A copy of any of these is
unresolved or gets the name of the nearest guild.

## 2. References: `assets/ghg_guild_refs.tsv`, `assets/ghg_guild_refs.faa`

163 proteins: mcrA 51 methanogen, 16 ANME, 15 alkane oxidiser; nosZ 34 clade I, 42 clade II, 5 haloarchaea.

1. The guild comes from the organism (table above). The pipeline's database, KOfam and similarity searches played no part in it.
2. Methanogens: complete RefSeq McrA of 480 to 640 aa, one per genus, the oldest record; a further one of the same genus only when it is less than
   85 % identical (the paralogue MrtA, or a distant species).
3. ANME: genomes of Chadwick 2022 Table 1, or records under the ANME orders and families of the NCBI taxonomy, published before 2022.
   Three of them have no annotated protein; the gene was called with pyrodigal, and `ref_id` holds contig, start, end and strand.
4. nosZ: strains named in Graf 2014 Figure S5, one per genus, the protein from the strain's own record or from the list in
   Orellana 2014 Table S1. Which genera could be filled depended on what NCBI returned for the strain, not on the sequence.
5. Within a guild, one of each pair at least 95 % identical is kept, the first in the order above.
6. Left out by genus, because a validation panel, mock or planned community holds them: *Methanobrevibacter* (and *Methanocatella*),
   *Methanosarcina*, *Methanothrix*, *Methanocella*, *Methanomassiliicoccus*, *Methanothermobacter*, *Methanobacterium*, *Methanocorpusculum*,
   *Methanoculleus*; *Paracoccus*, *Pseudomonas*, *Stutzerimonas*, *Thauera*, *Cupriavidus* (with *Ralstonia eutropha* H16), *Bradyrhizobium*,
   *Rhodanobacter*, *Roseobacter*, *Rhodobacter* and *Cereibacter*, *Neisseria*, *Zoogloea*, *Accumulibacter*, *Bacillus*, *Dechloromonas*,
   *Anaeromyxobacter*, *Gemmatimonas*, *Wolinella*, *Ignavibacterium*, *Prevotella*, *Phocaeicola*.
7. ANME-2d has one genus only, so *Methanoperedens* cannot be left out: only the species *M. nitratireducens* is.

Gaps to keep in mind: ANME-2a, 2b, 2c and 3 have one reference each (a second 2c-like one is named "ANME-2" by its source). ANME-3 is one genus
within the family Methanosarcinaceae, whose other genera are methanogens (Chadwick 2022, text): it can be told apart only because it is in the set.

## 3. The call

The copies are those `ghg_reads_counts.tsv` already counts; nothing is added or removed. Two ways were compared.

| | (a) guild of the database entry, looked up from the hit table | (b) the read segment searched against the references |
| --- | --- | --- |
| cost at run time | none | cutting out the segments, then DIAMOND against 163 proteins |
| frameshifts | the hit table comes from `-F 15`, and entries of all guilds lose the same errors | the same, with `-F 15` |
| what limits it | the entries: a guild without a long entry cannot win. Entries of at least half the gene length: 255 methanogen, 36 ANME, 1 alkane oxidiser, 23 unclear (margin below 5 %) | the references |
| entry of unclear guild | a read that hits it best is unresolved | does not arise |
| margin | at most 10 %: `--long-reads` removes a hit scoring more than 10 % below a better one over at least half of its range (DIAMOND wiki, `--top`, `--range-culling`) | free |
| another database | needs a new table | nothing to do |

(b) is the planned way, because (a) inherits the make-up of the database. (a) is run beside it in the leave-one-out test and replaces (b)
if it is at least as accurate in every guild.

The call: best bitscore per guild; margin = 1 - second best / best; the best guild is named when the margin is at least M, otherwise
`unresolved`. A copy without a hit on a reference (e-value 1e-5) is unresolved.

## 4. How M is fixed: on the references only

`guild_loo.py` turns every reference into DNA, cuts it to 50 to 100 % of its length, adds 0, 5 or 10 % random errors and searches it
against the references. Hits on the fragment's own hold-out unit (genus; for ANME-1 the genera of Chadwick 2022 Table 1; for other
lineages the lineage) are left out. 10 fragments per reference, seed 1.

- Shares are averaged per unit first and then over units, because fragments of one protein are not independent.
- For each gene, at 10 % error: the smallest M on the grid 0.00, 0.01 ... 0.20 at which the accuracy among resolved fragments, averaged over the
  guilds with at least 5 units, is at least 0.95. If no M reaches it, the one with the highest accuracy, the smaller on a tie, and it is said so.
- One M for both genes: the larger of the two.
- M is not changed after a validation run. A new M needs a new panel.

### 4a. Result on the references: M = 0.19

mcrA needs 0.19, nosZ 0.00, so M is 0.19 for both. At 10 % error, own unit left out, averaged over units:

| guild | units | way (b), M 0.19: accuracy resolved / unresolved | way (b), M 0.09 | way (a), database entries, M 0.09 |
| --- | --- | --- | --- | --- |
| methanogen | 40 | 1.00 / 0.33 | 1.00 / 0.18 | 1.00 / 0.17 |
| anme | 13 | 1.00 / 0.23 | 0.92 / 0.11 | 1.00 / 0.20 |
| alkane_oxidiser | 7 | 0.86 / 0.14 | 0.83 / 0.04 | 0.75 / 0.84 |
| nosZ clade_I, clade_II, haloarchaea | 34, 42, 5 | 1.00 / 0.00 | 1.00 / 0.00 | not run |

(b) stays: (a) is not as accurate for every guild and hardly ever resolves an alkane oxidiser. For methanogens and ANME (a) is as good
with fewer unresolved copies, because the database holds the genera our references leave out. (a) was run on mcrA only, against the 315
entries of at least 275 aa; an entry took the guild of its nearest reference (below 5 % margin: unclear).

What the averages hide:

- About three quarters of the unresolved methanogen share is Methanosarcinaceae, Methanotrichaceae, Methanocellales and Methermicoccaceae, whose fragments score almost as well on ANME-2 or ANME-3.
  *Methanosarcina*, *Methanothrix* and *Methanocella* are not in the references (section 2, rule 6), so most of their copies will be unresolved.
- ANME accuracy rests on ANME-1 and the 2c-like references. ANME-2a with 2b, 2d and 3, each left out as a whole, are 100 % unresolved. ANME-2c is not
  independent: the reference named "ANME-2" is close to it and stayed in.
- **A lineage without any reference can be called wrong.** With all of ANME-1 left out, 48 of its 80 fragments are resolved and none is right.
  The one wrong unit among the alkane oxidisers is GoM-Arc1, which has a single reference.

## 5. Validation: rules fixed before any run

Panels: `env_manure_v1`, `env_paddy_v1`, `env_sediment_v1`, `env_wastewater_v1` (made for another purpose, taken as they are). `env_panels_v1.tsv`
lists every genome with a true mcrA or nosZ: 11 methanogens and 1 ANME; 9 clade I, 10 clade II and 1 disputed.

1. **Same species: the reference is left out of the search result**, in all four panels alike (`--leave-out`): *Methanoplasma termitum*, *Methanoregula boonei*,
   *Desulfomonile tiedjei*, *Hyphomicrobium denitrificans*, *Rhodoferax ferrireducens*, and KAB2943379.1, a *Methanoperedens* whose McrA is identical to
   that of BLZ2. An unnamed species counts as the same when the protein is at least 95 % identical.
2. **Same genus: the reference stays, and results are given apart** (column `genus_in_refs`): yes for *Methanoregula boonei*, *Methanoperedens* BLZ2, *Azospira restricta*
   (reference *Dechlorosoma suillum*, now *Azospira oryzae*) and *Thiobacillus sedimenti*; no for the other 28.
3. Truth for mcrA: the genus. Truth for nosZ: the clade of the genus in Graf 2014 Figure S5 when it stands in one clade, and the signal peptide must agree; when the
   genus is absent or in both clades (*Thauera*), the signal peptide alone. Tat motif: `RR.[FLIVM][LIVMAFG]` in the first 80 residues. On the
   references it finds 33 of 34 clade I and 3 of 42 clade II. Where the two disagree the genome is `disputed` and not scored:
   *Rhodobacter xanthinilyticus*, whose genus is clade I and whose NosZ has no Tat motif.
4. The gene, not the guild, comes from KOfam (the panel's own truth). Copies without a true gene on the read are counted apart: they are errors of the gene call.
5. Reported per guild: accuracy among resolved copies and share unresolved, each with the exact 95 % interval, and genomes with most resolved copies right.

Pass marks, on "all" genomes:

| gene | accuracy among resolved | share unresolved | from |
| --- | --- | --- | --- |
| nosZ clade_I, clade_II | at least 0.90 in each | at most 0.20 in each | accuracy: `nosZ_clade_I_vs_II_min`; unresolved: proposed here |
| mcrA methanogen | at least 0.95 | at most 0.50 | proposed here (`mcr_role_accuracy_min` 0.95 is for genomes) |
| mcrA anme, alkane_oxidiser | at least 0.90 | at most 0.50 | proposed here; needs at least 5 genomes of 3 lineages |

**The four panels cannot pass or fail the ANME guild**: one genome (BLZ2). They have no alkane oxidiser and no haloarchaeon. An add-on panel of ANME and alkane
oxidiser contigs released since 2022 is needed; only one member was looked up (BAAJPY010000024.1, *Ca.* Methanophagaceae, mcrA at 28026..29765).
No nanopore run of a known ANME enrichment or clade II isolate was looked for.

Run, per panel, after `run_benchmark_panel.sh` (`N` = panel name, in its work directory; reads must not be looked at before):

```bash
R=<repo>; G=$R/validation/guilds
# read_stats.tsv: as for the pipeline; only the calls table is used here
python3 $R/bin/ghg_read_counts.py --hits hits/$N.ghg_hits.tsv --id2gene id2gene.map --read-stats read_stats.tsv --foldback hits/$N.foldback.tsv \
  --gene-lengths $R/assets/ghg_gene_lengths.tsv --aliases $R/assets/ghg_gene_aliases.tsv --relabel $R/assets/ghg_db_relabel.tsv --per-read-out $N.calls.tsv.gz
python3 $R/bin/ghg_read_guilds.py segments --calls $N.calls.tsv.gz --reads clean.fastq.gz --sample $N --out $N.seg.fna
diamond makedb --in $R/assets/ghg_guild_refs.faa -d guild_refs
diamond blastx -q $N.seg.fna -d guild_refs -F 15 --very-sensitive -k0 -e 1e-5 --max-hsps 1 --outfmt 6 qseqid sseqid pident length bitscore -o $N.guild_hits.tsv
python3 $R/bin/ghg_read_guilds.py call --calls $N.calls.tsv.gz --hits $N.guild_hits.tsv --refs $R/assets/ghg_guild_refs.tsv --margin 0.19 \
  --leave-out $G/env_panels_v1.tsv --out-prefix $N.guild
python3 $R/validation/scripts/score_guilds.py --calls $N.guild_calls.tsv.gz --truth truth/truth.tsv --panel $G/env_panels_v1.tsv --out $N.guild_score.tsv
```

`score_guilds.py` takes the calls and truth tables of all four panels at once; the pass marks apply to that joint table. The search took under 2 minutes on one
thread for 4,890 fragments, so the four panels need well under 0.5 CPU-hour, 1 GB of memory and 100 MB of disk on top of the panel runs.

### 5a. Add-on panel of ANME and alkane oxidisers: rules fixed before any sequence was opened

Written on 2026-12-25 from names, release dates and assembly sizes only. Script: `validation/scripts/pick_anme_panel.py`; it writes every
candidate with its verdict to `anme_candidates_v1.tsv` and the panel to `validation/panels/anme_v1.tsv`.

1. Candidates: NCBI assemblies released from 2022-01-01 on (the ANME references were published before 2022), contig N50 at least 10 kb (reads are 8 kb on average).
2. Guild from the NCBI taxonomy, never from a sequence: `anme` = order Methanophagales (ANME-1), families Methanocomedenaceae (ANME-2a, 2b) and
   Methanogasteraceae (ANME-2c), genus *Methanoperedens* (ANME-2d); `alkane_oxidiser` = orders Syntropharchaeales and Alkanophagales, genus
   *Ethanoperedens* (GoM-Arc1).
3. Left out: records with only the family name Methanoperedentaceae, because an ethane oxidiser is filed under it (GB37, section 2);
   Hadarchaeota and Bathyarchaeota, where a name does not say whether the genome has an mcr and which kind. ANME-3 has no candidate.
4. Per lineage, from the highest contig N50 down: a genome is taken when KOfam finds an mcrA in it (K00399 above its own threshold, at least 480 aa) and its best
   one is less than 95 % identical to that of every genome taken before and of BLZ2, which the environment panels hold. Stop at 5 per lineage.
5. Every genome at 5x, seed 1, the read model and search of `run_benchmark_panel.sh`. Truth for the gene: KOfam, as in section 5.
6. References at least 95 % identical to a McrA of the panel are left out of the search result (section 5, rule 1). `genus_in_refs` is by lineage here,
   because most records have no genus: yes when a reference of the same lineage as in `ghg_guild_refs.tsv` is left after that.
7. M stays 0.19. The pass marks are those of section 5: accuracy at least 0.90 among resolved and at most 0.50 unresolved, given only with at least 5 genomes
   of 3 lineages. The guild enters the pipeline (R47) with these marks met; a guild that misses them is reported as `unresolved`, not dropped in silence.
8. Scored once. The four environment panels stay as they were scored.

### 5b. Three corrections of 5a, made on 2026-12-25 after the genomes were annotated and before any read was simulated

1. **KOfam has no model of the alkane oxidisers' gene (acrA).** All 21 such genes in the seven correctly named genomes score 582 to 658 on K00399, whose threshold is
   741.47. By rule 4 no alkane oxidiser could enter. For the three alkane-oxidiser lineages the true gene is therefore a protein that scores 500 or more on K00399 and stays below
   the threshold. The guild call is scored on it. That KOfam does not call it mcrA is kept as a result of its own: a pipeline that counts it as mcrA counts an alkane oxidiser as if it made or used methane.
2. **NCBI names can be wrong.** Three "Alkanophagales" records of one submission (PRJNA1126655) are 78 to 80 % identical to ANME-1 genomes over all shared proteins,
   and less than 60 % to *Alkanophaga*; one "*Methanoperedens* sp." (GCA_057668225.1) is 46 % identical to its nearest *Methanoperedens*. A genome is now taken only when its mean protein identity
   (best hits, mcr-like genes left out, at least 200 proteins) to a genome of the same lineage from another BioProject is at least 60 %. The correctly named ones lie
   above 66 %. *Ethanoperedens* has one genome, so its name could not be checked this way.
3. **Alkane oxidisers carry several copies.** Rule 4 compared the best gene of each genome, so two genomes of one *Syntropharchaeum* species (96 to 98 % identical) both entered, each with
   another copy as its best. The best gene is now compared with every gene of the genomes taken before.

The files follow from these: `anme_candidates_v1.tsv` (every candidate and its verdict), `anme_panel_v1.tsv` (guild, references left out), `anme_genes_v1.tsv` (true genes, used in
place of the panel's own KOfam table), `../panels/anme_v1.tsv` (genomes).

## 6. What this can never show

- A methanogen's DNA is not methane production, and an ANME's DNA is not methane oxidation. ANME-1 may also make methane (Beulig 2019, Kevorkian 2021, abstracts),
  and the pathway is reversible with little change in the enzymes (Chadwick 2022, text).
- A nosZ clade is not a rate, and not a statement about the carrier's other genes.
- Many copies stay unresolved by design. They are not split in proportion: the unresolved share is part of the result.
- A new lineage, or the third NosZ family, has no guild of its own and may be called by its nearest neighbour.
- Fragments with random errors are not nanopore reads, and references are not a community: section 4a is no estimate of accuracy on samples.

## 7. In the pipeline

1. After `GHG_READ_TABLE`: `GUILD_SEGMENTS` cuts the counted copies out of the host_removed reads, `DIAMOND_GUILDS` searches them against the references with the settings
   of section 5, `GHG_READ_GUILDS` makes the call. No reference is left out. No other output changes.
2. `ghg/ghg_reads_guilds.tsv` (copies per sample, gene and guild; per sample and gene they add up to `ghg_reads_counts.tsv`) and
   `ghg/ghg_reads_guild_calls.tsv.gz` (one row per copy).
3. `ghg_guilds` lists the guilds that may be named: those with a passed validation. A copy whose best guild is another one is unresolved, and `best_guild` still shows it.
   A test compares the list with the committed scores.
4. Gate G4 has one read with an ANME mcrA and a clade I nosZ; all other mcrA copies of the mini data are methanogen, and the split must be exact.

## Sources

Full text opened, relevant passages read: Graf 2014 10.1371/journal.pone.0114118 (and Figure S5, Table S1); Chadwick 2022 10.1371/journal.pbio.3001508; Orellana 2014 10.1128/mbio.01193-14 (and Table S1);
Hahn 2020 10.1128/mbio.00600-20; Laso-Perez 2019 10.1128/mbio.01814-19; Zehnle 2023 10.1038/s41564-023-01400-3; Bernabeu 2021 (PMC8301774); Bell 2024 (PMC11388526); Bakken 2026 (PMC13780361).
Abstract only: Sanford 2012 10.1073/pnas.1211238109; Jones 2013 10.1038/ismej.2012.125; Hallam 2003 10.1128/AEM.69.9.5483-5491.2003; Loesekann 2007 10.1128/AEM.00016-07;
Zhou 2022 10.1038/s41586-021-04235-2; Krukenberg 2024 10.1038/s41586-024-07829-8; Wu 2024 10.1038/s41586-024-07728-y; Nobu 2016 10.1038/ismej.2016.33;
Beulig 2019 10.1038/s41396-018-0273-z; Kevorkian 2021 10.1111/1758-2229.12926. Title only: He 2025 10.1038/s41586-025-09401-4.
