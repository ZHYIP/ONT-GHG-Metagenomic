# Guild of a counted mcrA or nosZ copy (readiness row P09)

Status: rules, references and code. Nothing here has been scored on a validation genome or read.
Sections 1 to 4 were committed before the first leave-one-out run, sections 5 and 6 before any validation run.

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

## 2. References: `guild_refs.tsv`, `guild_refs.faa`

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
