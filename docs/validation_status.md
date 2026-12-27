# Validation status

What the GHG module gets right when the answer is known, scored by `validation/scripts/score_read_level.py`
against the pre-registered criteria in `validation/acceptance_criteria.yaml` (unchanged by this work).
Read level: simulated panels (sections 2-3) and one real R10 mock community (section 4); MAG level:
role logic on genomes of known lineage (section 6). None of it says how the module performs on your own
environmental samples; that needs the external evidence in section 9.

## 1. Data

| Set | What it is |
| --- | --- |
| manure, paddy, sediment, wastewater, digester | Per-environment genome sets (RefSeq representatives carrying the target genes and their homolog decoys). Badread R10.4.1 reads (error model from ZymoBIOMICS D6331 R10.4.1 reads, ENA ERR15316007 (study PRJEB88618, Warwick Medical School); section 4) in windows around every target and decoy gene |
| sealed panel3 | Genome-disjoint panel with a fresh seed, built before scoring and never used to tune or curate anything |
| MiCoDa-shaped communities | 12 communities whose genus composition is a real MiCoDa v2 16S sample (median and 90th percentile of 6 environments), simulated at 5 Gb-equivalent depth |

Truth is the gene content of the simulated reads in the counting unit (a read region covering
≥ 50% of the gene's canonical length, `assets/ghg_gene_lengths.tsv`). The search is the documented
DIAMOND command against NCyc_100 + MCycDB_2021. Each version below reuses the same reads and the same
DIAMOND hits; only counting changes.

## 2. Per environment

Precision / recall; **bold** fails the criterion. — : gene absent from that genome set.
Environment × gene checks passing: **10/32** as shipped, **21/32** with R31, **26/32** with R31 + R32.

v0.3.0 as shipped:

| Gene (criterion P / R) | manure | paddy | sediment | wastewater | digester | sealed panel3 |
| --- | --- | --- | --- | --- | --- | --- |
| mcrA (≥0.98 / ≥0.90) | **0.97** / 1.00 | 0.99 / 1.00 | **0.96** / 0.98 | — | **0.94** / 1.00 | **0.91** / 1.00 |
| pmoA (≥0.95 / ≥0.85) | — | 0.99 / 1.00 | — | — | — | **0.76** / 0.97 |
| amoA (≥0.95 / ≥0.85) | **0.88** / 1.00 | **0.92** / 1.00 | **0.86** / 1.00 | **0.91** / 1.00 | — | **0.88** / **0.79** |
| nirK (≥0.90 / ≥0.85) | **0.42** / 0.98 | **0.76** / 1.00 | 0.99 / 1.00 | **0.79** / 0.99 | — | **0.65** / 0.97 |
| nirS (≥0.95 / ≥0.90) | **0.31** / 1.00 | **0.93** / 1.00 | 1.00 / 1.00 | **0.42** / 1.00 | — | **0.43** / 1.00 |
| norB (≥0.90 / ≥0.85) | 1.00 / 1.00 | 0.94 / **0.74** | 0.98 / **0.76** | 0.99 / 0.85 | — | 1.00 / 0.93 |
| nosZ (≥0.95 / ≥0.80) | **0.38** / 1.00 | 0.97 / 0.97 | 1.00 / 1.00 | **0.90** / 1.00 | — | 0.96 / 1.00 |

With R31 (counting unit) and R32 (DB label curation):

| Gene (criterion P / R) | manure | paddy | sediment | wastewater | digester | sealed panel3 |
| --- | --- | --- | --- | --- | --- | --- |
| mcrA (≥0.98 / ≥0.90) | 1.00 / 1.00 | 0.99 / 1.00 | 0.98 / 1.00 | — | 1.00 / 1.00 | 1.00 / 1.00 |
| pmoA (≥0.95 / ≥0.85) | — | 1.00 / 1.00 | — | — | — | **0.76** / 0.97 |
| amoA (≥0.95 / ≥0.85) | 1.00 / 1.00 | 1.00 / 1.00 | 1.00 / 1.00 | 1.00 / 1.00 | — | 0.97 / **0.79** |
| nirK (≥0.90 / ≥0.85) | 1.00 / **0.67** | 1.00 / 0.97 | 1.00 / 1.00 | 0.95 / 0.95 | — | 0.92 / 0.97 |
| nirS (≥0.95 / ≥0.90) | 1.00 / 1.00 | 1.00 / 1.00 | 1.00 / 1.00 | 1.00 / 1.00 | — | 0.99 / 0.99 |
| norB (≥0.90 / ≥0.85) | 1.00 / 1.00 | 1.00 / **0.74** | 1.00 / **0.76** | 1.00 / 0.85 | — | 1.00 / 0.93 |
| nosZ (≥0.95 / ≥0.80) | **0.81** / 1.00 | 1.00 / 0.97 | 1.00 / 1.00 | 0.98 / 1.00 | — | 1.00 / 0.95 |

Remaining failures and their cause:

| Failure | Cause | Pipeline or truth? |
| --- | --- | --- |
| manure nirK recall 0.67 | All 16 missed reads come from one 203-aa *N. eutropha* C91 protein that the truth calls nirK only through a 125-aa amplicon fragment at 70% identity; no SwissProt NirK similarity. The genome's real nirK (Q0AG81) is counted | Truth doubtful; see open item 2 |
| manure nosZ precision 0.81 | The 3 "false" calls are the complete *P. aeruginosa* PAO1 nosZ (SwissProt NosZ Q9HYL2); the truth marked it partial because its best DB hit was the 1,064-aa entry R32 then removed (a NosZ-NosD fusion, kept with a minimum hit length since 2026-12-23) | Truth |
| paddy, sediment norB recall 0.74, 0.76 | NC10 *Methylomirabilis* "norB" (nod; the pipeline calls it non-target) and one *Desulfococcus* norB that the DB files as a decoy | Truth (nod) and DB (decoy) |
| panel3 pmoA precision 0.76, amoA recall 0.79 | pmoA and amoA are one copper monooxygenase family; best-hit labels confuse them at read level | Pipeline limit |

## 3. MiCoDa-shaped communities (pooled over 12 communities)

| Gene | As shipped P / R | With R31 + R32 P / R |
| --- | --- | --- |
| pmoA | 0.97 / 1.00 | 1.00 / 1.00 |
| amoA | 0.92 / 1.00 | 0.97 / 1.00 |
| nirK | 0.65 / 0.74 | 0.89 / 0.95 |
| nirS | 0.35 / 1.00 | 1.00 / 1.00 |
| norB | 0.99 / 0.96 | 1.00 / 0.96 |
| nosZ | 0.86 / 1.00 | 1.00 / 0.99 |

As shipped, the module reported 109 nirS copies where 38 were present (2.9×), nirK 1.14× and
nosZ 1.16×, so ratios such as nosZ / (nirK + nirS) were biased. Rule F of the DB curation (unlabelled
real NirK, mostly from methanotrophs) was added after these communities showed the nirK recall loss, so
they are not independent evidence for nirK recall. Remaining nirK false calls: about 70 in one lake
community, from a 202-aa *Rhodoferax* protein matched by nirK-labelled entries with no SwissProt support.

Detectability at 5 Gb (Poisson limit on MiCoDa 16S abundances): aerobic methanotrophs are detectable
in about 70% of freshwater sediment and lake samples and *Nitrospira* in 78% of agricultural soils, but
in livestock faeces and digesters these guilds are detectable in 0–2% of samples. A zero there means
below detection, not absent. MiCoDa holds no archaea, so mcrA, archaeal amoA and ANME were not assessed.

## 4. Real R10 reads: ZymoBIOMICS D6331 mock (ERR15316007, 5 Gb subset)

Reads: ZymoBIOMICS D6331 R10.4.1 reads, ENA ERR15316007 (study PRJEB88618, Warwick Medical School), 12.3 Gb, sequenced for Benoit et al. (2026), Nature Communications 17, [doi:10.1038/s41467-026-69760-y](https://doi.org/10.1038/s41467-026-69760-y). We did not sequence them.

The pipeline itself (`--stage preprocess`, host `none`, then `--stage ghg`, HEAD with R31-R35) on
a 5.0 Gb subset of that run (1,253,062 reads). QC kept 1,042,555 reads (4.88 Gb). Truth: minimap2 to the
D6331 references (MAPQ >= 20; 87% of reads map), gene table from placement-annotated references. Scoring
rules were fixed before the run (ghg-validation `realdata/EXPECTED.md`).

| Test | Result | Criterion |
| --- | --- | --- |
| mcrA (*M. smithii*, 2 copies) | 4/4 reads counted, 0 false; P 1.00, R 1.00 | P >= 0.98, R >= 0.90: pass |
| norB (qNOR, *L. fermentum*, *V. rogosae*) | 487/487 counted, 2 false; P 0.996, R 1.00 | P >= 0.90, R >= 0.85: pass |
| nirS-like / nosZ-like decoys (no real copy in D6331) | 0 of 2,770 / 0 of 2,185 decoy reads called | — |
| nirK decoy rejection (copper oxidases) | 9/9 rejected (1.00) | >= 0.95: pass |
| nirK, nirS, nosZ, pmoA, amoA false calls on mapped reads | 0 per Gb each | — |
| Calls on reads that map to no reference (not scored) | 1 nirK, 1 nosZ | — |

The 2 norB false calls: one read covering 49.9% of a qNOR copy (counted because the canonical norB
length, 450 aa, is cNOR-sized; qNOR is ~750 aa), and one fold-back read counted twice. The first scoring
showed mcrA recall 0.80 and norB 0.994 because `make_read_truth.py` counted fold-back reads twice (R35).
DIAMOND took 2 h 11 min on 4 CPUs and 6.3 GB at `--ghg_diamond_block 0.5`; the default block size ran
out of 15 GB (R34). The scoring rules name commit `a9101c2` (R31-R33); the run also needed R34 for memory and
R35 for truth. R34 changes only DIAMOND's block size and chunks, not hits or counting.

The raw scorer output (`score_real.tsv` in the validation export) counts the 2 calls on unmapped reads as
false calls and so shows nirK and nosZ as `fail`. The scoring rules fixed before the run exclude those reads;
the table above follows the rules.

After this run fold-back reads were made to count once (R37), from what this run showed. The table above is
for the version run; D6331 no longer tests that rule independently. A first version applied max(+ strand,
- strand) to every read; replayed on the stored calls of every validation set it removed 2 false calls (this
run's norB, simulated sediment mcrA) but also 3 true nirK copies on reads holding both copies of an inverted
*Nitrospira moscoviensis* nirK pair (MiCoDa-shaped agsoil_90, fwsed_50, sludge_90; recall 0.950 -> 0.942,
0.889 -> 0.867, 0.912 -> 0.904; no verdict changed). It was replaced before release by a sequence test (R38):
only a stretch that is its own reverse complement is a fold-back, so inverted pairs keep both copies. On this
run, R38 changes one read: ERR15316007.2832720/1 (3,539 bp, norB at 1-1669 and 2366-3528), the only D6331 read
with two counted copies of a scored gene. Fetched from SRA, it aligns to its own reverse complement over
3-3535 at 96% identity, so `ghg_foldback.py` flags it and one norB call is no longer counted: norB 487/1/0,
precision 0.998 (CI 0.994-1.000), recall 1.0, pass (was 487/2/0, 0.9959). The simulated sediment mcrA read
was not kept, so that case stays open. This is the read R37 was made from, so it shows the rule works as
designed, not that it generalises; the public mock communities test that. A qNOR-length rule for norB was tried and
not adopted: near the 50% boundary it would have traded this run's false call (49.9% of a qNOR copy) for a true
call in the simulated wastewater panel (50.2% covered, 372.7 aa aligned), taking wastewater norB recall from
0.853 to 0.844. Reads within about 1% of the counting unit fall either way.

## 5. Robustness

| Check | Result |
| --- | --- |
| Determinism (paddy panel) | Hits, calls and counts byte-identical at 4 and 2 threads, against the original run, and at DIAMOND block size 2 and 0.5 (175,260 hits): criterion `read_tables_identical`: pass |
| Leave-one-clade-out, sealed panel (DB entries of the same gene within 80% / 70% identity of each truth protein removed) | Recall full -> 80% -> 70%: mcrA 1.00 -> 0.94 -> 0.92, nirK 0.97 -> 0.93 -> 0.92, nosZ 0.95 -> 0.92 -> 0.89, amoA 0.79 -> 0.79 -> 0.68; **norB 0.93 -> 0.47 -> 0.40, nirS 0.99 -> 0.61 -> 0.58, pmoA 0.97 -> 0.54 -> 0.71**. mcrA held-out lineage criterion (>= 0.50): pass |
| Leave-one-clade-out, paddy | At 70%: every gene >= 0.90 except norB 0.63 (0.74 with the full DB) |
| Where novel-clade reads go | norB and nirS: to decoy homologs (called non-target; precision stays >= 0.93); pmoA: to its operon neighbour pmoC |
| No-decoy ablation (decoy hits removed before collapsing, post hoc) | 25/32 pass instead of 26/32; wastewater nirS precision 1.00 -> 0.71 without decoys |

So decoys protect precision where look-alikes are common, at the cost of recall for norB and nirS clades
without close relatives in NCycDB/MCycDB: counts of those genes from poorly characterised environments are
lower bounds.

## 6. MAG level (partial: role logic)

`bin/mag_ghg_table.py` with `assets/lineage_roles.tsv` on 24 reference genomes of known lineage
(`validation/expected/role_panel_expected.tsv`, expected roles fixed before the run). KO calls and GTDB
taxonomy are substitutes (truth genes and hand-written GTDB names): KofamScan and GTDB-Tk were not
reachable, so this tests the role logic, not the annotation.

| | v0.3.0 | with R33 |
| --- | --- | --- |
| Roles correct | 22/24 | 24/24 |
| mcr role accuracy (methanogen vs ANME), criterion >= 0.95 | 1.00 (6/6) | 1.00 |
| CuMMO role accuracy (methanotroph vs ammonia oxidiser), criterion >= 0.90 | **0.85 (11/13)** | 1.00 (13/13) |

The two misses were *Methylocapsa* (pMMO methanotroph) and *Nitrosococcus* (gammaproteobacterial AOB),
outside every lineage pattern; R33 adds both. The fixed-version number is not independent: the fix came
from this panel.

## 7. MAG level (partial: assembly and binning of the real D6331 reads)

metaMDBG 1.4 assembly of the 4.88 Gb clean reads, MetaBAT2 binning (depth from a 30% read subset), bins
scored against the D6331 references with `validation/scripts/score_mags.py` (completeness and
contamination from reference alignment, substitute for CheckM2; a carrier "has" its gene when its MAG
covers >= 90% of the gene locus, substitute for KofamScan).

| | Result |
| --- | --- |
| MAGs passing `mag_level` (>= 90% complete, <= 5% contaminated) | 9 of 21 D6331 genomes, all at >= 20x coverage (99.0-100% complete, <= 0.02% contaminated); of the non-*E. coli* genomes at >= 20x only *Prevotella corporis* (147x) misses, split into two bins (85% + 14%) |
| qNOR carriers (*L. fermentum* 62x, *V. rogosae* 402x) | Both recovered (99.0%, 99.1% complete, 0% contaminated) with their norB locus |
| mcrA carrier (*M. smithii*, 1.6x) | No MAG. Its 4 mcrA reads are all counted at read level (section 4) |
| Five *E. coli* strains (6-26x) | Merged: best bins 66-70% complete, 34-45% contaminated |

So at 5 Gb the MAG floor lies between 1.6x and 20x (no clean genome in between; `lod.assumed_mag_floor_coverage`
is 15x). Below it, a carrier is seen only by the read-level module, and its role (section 6) cannot be
assigned from its own genome.

## 8. What you can claim from read-level counts (v0.3.0 + R31 + R32)

| Gene | Claim |
| --- | --- |
| mcrA | Copies of carriers; passes everywhere tested. Not methanogenesis by itself: in paddy and marine sediment it can be methane oxidation (MAG level) |
| pmoA + amoA | Report as one copper monooxygenase family; the split is unreliable at read level |
| nirS, nosZ | Pass in every environment tested (manure nosZ failure is a truth artifact) |
| nirK | Usable in paddy, sediment, wastewater; treat with caution until open item 2 is settled |
| norB | Precision fine; correct on real qNOR reads; undercounts novel clades (paddy, sediment, leave-one-clade-out) |
| Any v0.3.0 result | Re-run: nirK, nirS and nosZ were over-counted, most in manure and wastewater |

## 9. Not verified (by audit id)

| Audit id | Not verified |
| --- | --- |
| R30 | No real environmental metadata has gone through `ENV_LINK` |
| R31, R32 | Simulated environments and one real mock community; no real environmental R10 data (ENA unreachable from the validation host) |
| R32 | Rule F is not independent of the MiCoDa-shaped communities |
| MAG level | KofamScan, GTDB-Tk and CheckM2 not run (databases unreachable); `validation/scripts/run_mag_validation.sh` runs them on your machine |

## 10. Open items

1. **Real samples.** Own manure ONT runs with a spike-in or same-extract qPCR (`external_evidence` in
   the criteria), then `--env_metadata`.
2. **Unsupported nirK-labelled entries.** 113 nirK-labelled DB entries ≥ 150 aa have no SwissProt hit
   at all (e.g. 202-aa entries `8c24c5b99b0b3d0d217b1d5166b2829a`, `9d3ca2cf0543c793fa8a6ddf8abce540`).
   A rule turning them into decoys may only be adopted after it passes on a new genome-disjoint panel
   built before scoring, never on the sets above. A simulated panel alone cannot decide it, though:
   the truth labeller would call these proteins nirK through the same DB labels, so the panel would
   score the rule as a recall loss whatever they are. Evidence so far: the entries with an eggNOG taxon
   prefix come mostly from organisms not known to denitrify (Deinococcus–Thermus, *Corynebacterium*,
   flavobacteria), and the divergent true nirK clades present in the DB (ammonia-oxidising archaea,
   *Nitrosomonas*, rhizobia) all match SwissProt NirK (archaeal at 29%), so the rule would keep them.
   Deciding evidence still needed: score the entries with the KEGG nirK profile (KOfam K00368, already
   used at MAG level) or check for two cupredoxin domains with Pfam; neither was reachable from the
   validation host.
   **Decided 2026-12-24 by the rule fixed before the mocks: the labels stay.** Adopting the decoys asked for fewer false nirK calls over
   all R10-class mocks. D6322 is the only R10-class one, it has no nirK gene and no false nirK call with or without the decoys. MSA-1002
   and MSA-1003 (below R10-class) score the same either way. So the decoys have shown no benefit, and no harm; both scores are in the
   three result folders (`nirk_rule_summary.md`).
3. **nirS entries that vouch for each other (NirN part closed 2026-12-23).** Rule C of the curation keeps an entry without
   SwissProt evidence when 5 of its 10 nearest neighbours share its label, proven or not. 108 nirS entries stayed that way
   with no proven neighbour, among them a NirN family. NirN makes heme d1 and is not a nitrite reductase; SwissProt has it as
   "Dihydro-heme d1 dehydrogenase" (Q9I609). It is now a named decoy, like NirF, and 23 more nirS entries become decoys
   (KOfam nirS scores 109 to 298 against a threshold of 421; none is KOfam-confirmed).
   **How the 40% bar was chosen.** A NirN hit counts only at >= 40% identity. The first version had no bar, and the KOfam
   check of its result showed that it also removed 5 KOfam-confirmed nirS entries (25 to 27% identical to both proteins). The
   bar was added after seeing that. Its value was not fitted: it is the one the audit already used for NirS. KOfam is also
   the benchmark's truth, so for these entries the two are not fully independent.
   Targeted check: Badread reads (nanopore2023, 2 x 15x, seeds 1 and 2, 593 clean reads) over +-15 kb around the NirS-family
   genes of *Cupriavidus metallidurans* CH34 (NC_007973.1), *Roseobacter denitrificans* OCh114 (NC_008209.1) and
   *R. litoralis* Och149 (NC_015730.1), KOfam truth, 106 nirS copies. False nirS calls fall from 43 to 1 and the same 105
   copies are found. The regions were chosen for their NirN, so this shows that the error is gone, not how common it is.
   The panel and D6331 (section 11) do not change with this fix: neither could show the error.
   **Still open:** 85 entries, 22 of them near full length: 7 confirmed by KOfam and 15 just under its threshold (384 to
   419). They are 24 to 31% identical to both NirS and NirN, so SwissProt proves neither, and they keep their nirS label.
   **Seen on real reads (2026-12-24):** one of them, `f86ba0fb1026e3b3293f920159e4f3b2`, is a cytochrome d1 protein of
   *P. paraeruginosa* whose genome also has a real nirS. It gives all 33 false nirS calls on the MSA-1002 mock
   (`validation/mocks/atcc_msa1002_1003/scored_msa1002/RESULT.md`), so nirS fails there, and all 26 on MSA-1003,
   which fails for the same reason.
   **Corrected 2026-12-24, after all three mocks were scored** (section 12; first result on new data in section 13). Calling this protein "mislabelled", as
   earlier versions of these pages did, said too much: its function is unsettled.
   The same rule is right for nosZ (KOfam confirms 133 of 133) and mostly for nirK (130 of 148), so it cannot simply be
   tightened for all genes.
4. **One strand per database protein (found and fixed 2026-12-25, R51).** With `--long-reads`, DIAMOND 2.1.10 aligns each database protein only on the
   strand of its best seed hit on the read (`Target::add` in its `banded_swipe_pipeline.cpp`). The pipeline now searches each strand by itself
   and joins the hits. What the one search of both strands did:
   - *Two real copies of a gene in opposite orientation on one read* were both found only if different database proteins fit them best. On made
     inverted pairs that search finds 805 of 926 copies (86.9 %), the search of each strand 890 (96.1 %). On the simulated panel and two real
     mocks both make the same calls of the seven genes, so such pairs are rare. The change was made by rules fixed beforehand (`validation/strands`);
     it costs 4 to 8 % more time and 11 to 14 % more memory. Results in the sections below were made with the one search. The panel and the D6331
     reads of section 11 were scored again with the new search: every method and every gene gets the same numbers.
   - *When both strands fit equally well, thread timing decided.* The mini data had such a tie. On real scale no difference was seen: every read with a
     target gene and 3,000 other reads with hits, from the panel of section 11 (3,430 reads, 97,730 hits) and from real D6331 reads (3,100 reads,
     71,838 hits), were each searched three times with 4 threads against the full database, and the hits were the same each time.
5. **No length rule for genes outside the seven (measured 2026-12-25, fixed 2026-12-26, R52).** A copy must cover half of the gene's usual length, but only the seven target genes and their variants
   had one. For every other gene (acs, pfkA, narH and so on) a hit on a short fragment in the database counted in full. `assets/ghg_gene_lengths.tsv` now has a length for 314 more labels.
   By rules fixed beforehand (`validation/gene_lengths`) it removes 4 to 14 % of the judged copies of these genes in four samples with known genomes. 97 to 99.5 % of the removed copies are wrong
   or partial, and 40 of 27,054 right copies are lost. No call of the seven genes changes, so every score on this page stays as it is. frmB and hcp have no length because they lost too many right copies,
   and 6 rare labels (dcmR, dfrA10, dfrA19, fqoA, fqoJ, hdh) have none because too few proteins are known.
6. **Many counted copies of genes outside the seven are not confirmed as the gene (measured 2026-12-26).** In the same four samples KOfam does not confirm 28.8 % of the judged copies of these genes as the label's own family (34.5 %
   before the length rule). They may be related enzymes, or true ones for which KOfam is too strict. Most lie on a gene that fits the family but stays below its threshold. 20 labels hold three quarters of them (pta, acdA, gpmB, nmo, mdh, serA and others); 112 of 180 common labels are right in 90 % or more of their
   copies. `validation/gene_lengths/counts.tsv` has every label. Do not interpret one of these genes without a look there.

## 11. Benchmark against the published profilers (simulated panel, KOfam truth)

`validation/scripts/run_benchmark_panel.sh` on `validation/panels/kofam_truth_v1.tsv`: 30 whole genomes at 5x, Badread
nanopore2023, 74,117 clean reads (638 Mb), 368 true gene copies on reads. Truth genes come from KofamScan, which shares
nothing with NCycDB/MCycDB. "Published" is NCycProfiler and MCycDB_FunctionProfiler as their authors run them.

| Gene (criterion P / R) | True copies | Pipeline P / R | Published P / R | Called / true: pipeline, published |
| --- | --- | --- | --- | --- |
| mcrA (0.98 / 0.90) | 26 | 1.00 / 1.00 pass | 1.00 / 0.50 fail | 1.00, 0.50 |
| pmoA (0.95 / 0.85) | 46 | 1.00 / 1.00 pass | 1.00 / 0.17 fail | 1.00, 0.17 |
| amoA (0.95 / 0.85) | 42 | 0.95 / 1.00 pass | 0.90 / 0.45 fail | 1.05, 0.50 |
| nirK (0.90 / 0.85) | 102 | 0.88 / 0.88 **fail** | 0.47 / 0.86 fail | 1.00, 1.85 |
| nirS (0.95 / 0.90) | 23 | 1.00 / 1.00 pass | 0.22 / 0.87 fail | 1.00, 4.04 |
| norB (0.90 / 0.85) | 79 | 1.00 / 0.96 pass | 0.83 / 0.91 fail | 0.96, 1.10 |
| nosZ (0.95 / 0.80) | 50 | 1.00 / 0.94 pass | 0.64 / 0.94 fail | 0.94, 1.48 |

- **Why the published profilers lose genes:** they give each read one gene per database, and an 8 kb read often holds several.
- **What each part adds here:** DB curation takes nirS precision from 0.51 to 1.00; the counting unit takes amoA from 0.91 to
  0.95 and nirS from 0.96 to 1.00; the fold-back rule changes nothing (these reads are simulated without that artefact).
- **The table shows the pipeline after a fix that this panel led to.** Rule B of `audit_ghg_db.py` dropped every entry longer
  than 1.5x the usual gene. As first scored, nirK recall was 0.82 (18 missed) and nosZ 0.84 (8 missed), because
  *Rhodanobacter denitrificans* has a 659-aa nirK and the closest *Pseudomonas aeruginosa* nosZ entry is a 1,064-aa
  NosZ-NosD fusion. Long entries now stay when SwissProt proves the gene in them, and only hits long enough to hold half of
  the gene count: nirK misses 12, nosZ 3, and no other number changes. **So the panel is no judge of this fix**; the public
  mocks (`validation/mocks/`) are: D6322 is scored (nosZ 46 of 47, no false call) and so is
  MSA-1002 (nosZ 50 of 50) and MSA-1003 (nosZ 26 of 27), both without a false nosZ call and with reads below R10-class. The missed copy
  is a read whose only hit is a fused entry: too little of it aligns for the rule above.
- **A looser first version was rejected.** It also accepted neighbours' labels as proof and let in one fused NirN labelled
  nirS, which made 3 false nirS calls here. The rule now asks for SwissProt evidence only.
- **What is still dropped:** 77 of the 160 long entries. KofamScan confirms 69 of them as nirK; SwissProt places them at
  30.6 to 34.9% identity, below the 35% the curation asks for.
- **nirK without curation** also fails (0.89 / 0.91): 7 of its 12 false calls are on reads with a *Nitrosopumilus* protein
  that KOfam scores at 184.1, just under its threshold of 187.87.
- **amoA:** both false calls are the real amoA of *Nitrososphaera viennensis*, which KOfam scores under its threshold
  (260.0 against 273.23). By the rule fixed before scoring, KOfam's truth stays as it is.

**Limits.** Simulated reads; the panel has been used to correct the pipeline once (above); several species were in earlier panels, so the genomes are not unseen; intervals are wide for
genes with few copies (amoA precision 0.89 to 1.00, mcrA has 26 copies); one outside method only, and it searches the
same databases as the pipeline.

**The truth was corrected once after a first scoring** in which every method failed every gene: reads on the minus strand
were misplaced (Badread 0.6.0 changed its coordinates) and amoA was absent (KOfam moved it to K28504). The corrected
places agree with minimap2 for 324 of the 326 copies checked, against 154 of 313 before. No method, threshold or read changed.

### Real R10.4.1 reads: D6331, about 1 Gb

`validation/scripts/run_benchmark_d6331.sh`: 208,451 clean reads (0.98 Gb) of ERR15316007, 205,037 of them scored (aligned
with MAPQ >= 20, or to any *E. coli* strain). KOfam truth genes: norB in *L. fermentum* and *V. rogosae*, two mcrA in
*M. smithii*, no other target gene. The rules were committed before any read was scored with this script.

| Gene | True copies | Pipeline: found / false | Published: found / false |
| --- | --- | --- | --- |
| norB | 86 | 86 / 0 | 83 / 39 |
| mcrA | 1 | 1 / 0 | 0 / 0 |
| nirK | 0 | - / 0 | - / 38 |
| nirS | 0 | - / 0 | - / 42 |
| nosZ | 0 | - / 0 | - / 22 |
| pmoA, amoA | 0 | - / 0 | - / 0 |

- The published profilers report nirK, nirS and nosZ in a community that has none of them.
- **The counting parts make no difference here.** With curation, the counting unit and the fold-back rule all off, the
  result is the same, and one best hit per read on the pipeline's own hits also has no false call (it misses 3 norB and the
  mcrA copy). On this mock the gain comes from the alignment settings (`--long-reads`, identity >= 50%, subject cover
  >= 50%, e-value 1e-10), which are ordinary DIAMOND options.
- One mcrA copy says nothing about a rate, and this mock cannot test the recall of nirK, nirS, nosZ, pmoA or amoA.
- An earlier version of the pipeline was scored on a 5 Gb subset of the same run (section 4), so this run is a check with
  independent truth, not new data.

## 12. Curation corrected after the three public mocks (2026-12-24)

The mocks showed four kinds of error in `assets/ghg_db_relabel.tsv`. The rules that repair them use SwissProt, crystal structures
and one published nirS clade; they do not use KOfam, which is the benchmarks' truth (rules in `validation/scripts/audit_ghg_db.py`).

| Error | Correction | Entries |
| --- | --- | --- |
| Fused nirK dropped because its NirK part is < 35% identical to SwissProt (seen in *Cutibacterium acnes*) | A complete active site (nine residues of *Alcaligenes faecalis* NirK) proves nirK at any identity | 68 dropped entries count again (`min_aa:<N>`), 4 rejected labels stay, 44 unlabelled nirK found (30 of them fused, some at >= 35%) |
| Real norB filed as "amoA homolog" without a label, so it acted as a decoy | Rule F covers norB: best SwissProt hit is NorB at >= 40% | 222, 52 to 100% identical |
| nirS entries that only other unproven entries support | Counted in a row of their own, `nirS_unresolved`, not in nirS and not in an index | 69 |
| NirS of denitrifying Campylobacterota rejected as NirF, because SwissProt has none of them | *Sulfurimonas denitrificans* NirS (heme d1 domain) as a literature reference (Murdock and Juniper 2017, doi:10.1128/AEM.02753-16) | 6 labels stay, 1 unlabelled found |

**Checks of the evidence.** All 11 SwissProt NirK have the complete active site and none of its 148 multicopper oxidases has. A missing
residue proves nothing (the NirK of *Thermus scotoductus* works without two of them, doi:10.1107/S2052252519000241), so the site never
rejects an entry. Of the 222 norB, 219 have all seven active-site residues of NorB; none of 202 heme-copper oxidases has. There is no
such test for nirS: 14 NirN entries carry the same three histidines.

**Effect on data already seen (this is no validation).** Simulated panel and D6331: no count changes. MSA-1002: nirK 145 instead of 134
of 367, nirS 48 of 48 with no false call, and 33 calls in `nirS_unresolved`. MSA-1003: norB 261 instead of 260 of 261, nirS 29 of 29, 26
calls in `nirS_unresolved`. The verdicts of the mocks stay as scored: nirS and nirK fail on both.

**What judges it:** the four environment panels (P04), whose genomes, truth and rules were fixed before this correction (section 13).
**Not repaired:** nirK precision on the simulated panel (0.88, criterion 0.90), and the *Bacillus pacificus* gene behind most missed nirK
copies of MSA-1002 and MSA-1003 (doubtful truth, `scored_msa1002/RESULT.md`).

## 13. Four environment panels with KOfam truth (2026-12-24)

They replace the simulated sets of sections 2 and 3, which cannot be rebuilt and took their truth from the pipeline's own database
labels. 41 to 45 complete genomes each; genomes, truth genes and rules were pushed before any read was made, and each panel was scored
once, at commit 6948377. All numbers, exact intervals and every error: `validation/panels/scored_env/RESULT.md` and `errors.tsv`.

Precision / recall (recall on carriers at 3x or more; bold = below its criterion):

| Gene | Manure | Paddy | Sediment | Wastewater |
| --- | --- | --- | --- | --- |
| mcrA | 1.00 / 1.00 | **0.95** / 1.00 | 1.00 / 1.00 | 1.00 / 1.00 |
| pmoA | 1.00 / 1.00 | 1.00 / 1.00 | 1.00 / 1.00 | 0.98 / 1.00 |
| amoA | 1.00 / 1.00 | **0.94** / 1.00 | 1.00 / 1.00 | 1.00 / 0.98 |
| nirK | 1.00 / 1.00 | **0.63** / 1.00 | **0.70** / **0.66** | 0.90 / 0.90 |
| nirS | 1.00 / 1.00 | 1.00 / 1.00 | 1.00 / 1.00 | 1.00 / 1.00 |
| norB | 1.00 / 1.00 | 0.99 / 0.93 | 0.99 / **0.81** | 0.96 / 0.97 |
| nosZ | 1.00 / 1.00 | 1.00 / 1.00 | 1.00 / 1.00 | 1.00 / 1.00 |

**Manure and wastewater pass, paddy and sediment fail.** 23 of 28 gene checks pass; on the same reads the pipeline without curation passes
17, without the counting unit 19, and the published NCycDB and MCycDB profilers 1.

- **nirK is the weak gene.** The perfect or near-perfect nirK of sections 2 and 3 in paddy and sediment is not confirmed; the old truth used the
  pipeline's own labels and could hardly show it. Two causes in sediment: a second nirK of *Nitrosopumilus* is only 39 to 44% identical to
  anything in the database (the search needs 50%), and another *Nitrosopumilus* protein scores just under KOfam's threshold (185.5 to 186.3 of
  187.87), so it counts as false. In paddy all 26 false calls lie on one gene of *Methylobacter arcticus* that is broken into two reading
  frames; the frameshift-tolerant search joins them. Its entry has been labelled nirK since 0.6.1, on SwissProt evidence, so this
  is not an effect of section 12.
- **The correction of section 12 on new data.** On the same hits, right calls go from 1,221 to 1,270, false calls from 79 to 61 and missed
  copies from 131 to 82; no gene got worse (`curation_before_after.tsv`). Most of the gain is norB (42 copies), whose real entries had acted
  as decoys. nirS has no false call in any panel. In paddy, 18 calls on a cytochrome d1 protein that KOfam
  does not call nirS went to `nirS_unresolved`; counted as nirS they would have made nirS fail there (25 of 43 right).
- **One or two genomes cause most errors of each failed check**, so the rates say little about other communities of the same type.
- **Abundance** passed in wastewater only, as first scored. The slope test itself had a fault: `mock_report.py` added 0.5 to the counted copies
  and not to the true ones, so manure failed (0.899, limit 0.9) although all 21 of its counts are exactly right. Repaired after the
  scores were seen, by the owner's decision, and both results are kept: manure 1.000 and paddy 0.912 now pass, wastewater 1.020 still passes,
  sediment still fails (rank correlation 0.910, needs 0.95). No gene verdict and no mock verdict changes.

**Guild calls** (R47; `validation/guilds/scored_env/RESULT.md`): nosZ clade I 63 of 63 and clade II 73 of 73 right, none
unresolved; methanogen mcrA 89 of 89 right with 27% unresolved. All three reach their marks. ANME has no verdict here, because only one
genome carries it (section 15 has the add-on panel). *Methanosarcina acetivorans*, a methanogen, has an ANME reference as best hit on 5 of 5 manure copies; only the margin keeps
these unresolved.

**New weakness, cause found.** On reads that hold two similar neighbouring genes on the same strand (first seen on two norB-like genes of
*Methylomirabilis oxygeniifera*, 860 bp apart), one of them can be missed. DIAMOND reports one hit region per database protein and read
unless told otherwise. Test with that locus and the full database: one gene lost on 3 of 13 reads, an error-free one among them; with
`--max-hsps 0` on none, in the same time. Two identical copies side by side: only one is found, both with `--max-hsps 0`
(small database). So tandem copies are undercounted, for any gene. In the panels this lost 12 of
1,352 true copies (0.9 %), all of that one organism (`validation/panels/scored_env/RESULT.md`); how common such reads are in real
samples is not known. A whole-sample
test with rules fixed beforehand recommends the option (`validation/max_hsps/README.md`): 3 more of 368 true copies on the panel of section 11,
two of them *Dechloromonas aromatica* nosZ, no new false call of the seven genes, and no change on two real mocks, which hold no such pair.
The pipeline uses the option since 2026-12-24 (R50). All results above were made without it. The panel of section 11 and the D6331 reads were
searched again: on the panel nosZ goes from 47 to 49 and norB from 76 to 77 found copies, and nothing else changes on either.

## 14. Outside tools on the same reads and truth (2026-12-24)

Three approaches that share neither the pipeline's databases nor the source of the truth: a marker search (DIAMOND on the Greening lab
markers), HMMs directly on the reads (BATH), and assembly with HMMs (metaFlye, metaMDBG). Tools, settings and the wording of the verdict were
fixed before any run. All tables: [validation/comparators/RESULT.md](../validation/comparators/RESULT.md).

- **Panel of section 11: not better than BATH with the loose cutoffs.** It has the same F1 for mcrA, pmoA, amoA and nirS. The pipeline is better
  for nirK (F1 0.88 against 0.65) and norB (0.98 against 0.96); for nosZ no difference is shown. Both pass 6 of 7 checks and fail nirK.
- **The other seven rows are behind on the panel** and pass 0 to 4 checks. The marker search at half coverage is higher for one gene, nosZ (0.98 against 0.97).
- **Real D6331 reads, norB only: not better than the marker search at half coverage, metaFlye or metaMDBG.** All find 86 of 86 copies without a
  false call. BATH adds 16 false norB calls; the marker search at 80 % coverage finds 62.
- **What may be claimed:** ahead of the published NCycDB and MCycDB profilers on both read sets, and of assembly at about 5x depth on the simulated
  panel. Not: better than every other tool.
- The label table was corrected after this panel had shown a fault. With the labels of 0.6.1 the verdicts are the same.
- With the search as it is now (`--max-hsps 0`) the verdicts are the same too, and nosZ is no longer lower than in the marker search (0.99 against 0.98).
- Not tested: outside tools on the environment panels of section 13, deep samples, and any gene but norB on real reads.

## 15. ANME and alkane oxidisers (2026-12-25)

An add-on panel for the guild call (R47): 17 ANME genomes of 4 lineages and 5 alkane oxidisers of 3, released since 2022, picked by rules fixed before any read was
simulated. Scored once. Result and tables: [validation/guilds/scored_anme/RESULT.md](../validation/guilds/scored_anme/RESULT.md).

- **ANME passes:** 61 of 61 named copies are right, 9 of 70 stay unresolved. With section 13, four guilds have reached their marks (methanogen, ANME, nosZ clade I and II),
  and the pipeline names only these.
- **A lineage without a reference stayed unresolved, not wrong:** all 9 copies of ANME-2c, whose references had to be left out. This is not certain for every lineage:
  with all of ANME-1 left out, more than half of its fragments got a wrong guild (`validation/guilds/README.md`, section 4a).
- **The mcrA count holds almost no alkane oxidisers:** 1 of their 64 genes was counted, against 70 of 70 of the ANME. Their own guild has no verdict for this reason.
- Four of the genomes looked at carry a wrong name at NCBI; they were found by comparing whole proteomes and left out.
- **Real reads, a look without a mark:** all 76 counted nosZ copies of the mocks MSA-1002 and MSA-1003 are named clade I, which is right; the genus has no reference
  ([validation/guilds/real_mocks/RESULT.md](../validation/guilds/real_mocks/RESULT.md)).
- Not tested: ANME-3, real reads of any mcrA carrier, clade II on real reads, haloarchaeal nosZ.

## 16. Label errors in published-style counts (2026-12-25)

Do the label errors of NCycDB change real counts? Six public samples of each of ten published studies (60 runs, 5 million reads each) were counted twice from the same hits, with the original
and with the corrected labels. NCBI's domain models judged a sample of the reads. Rules fixed before any search. Result and tables:
[validation/reanalysis/outcome/RESULT.md](../validation/reanalysis/outcome/RESULT.md).

| Gene | Median \|log2 change\| (limit 0.32) | Range over the studies | Removed reads that are the gene (limit 20 %) | Kept reads that are the gene (limit 80 %) | By the rules |
| --- | --- | --- | --- | --- | --- |
| nirS | 1.69 | -3.38 to -0.79 | 0.8 % | 100 % | large change |
| nirK | 0.37 | -0.78 to -0.12 | 18.5 % | 71.5 % | not supported |
| nosZ | 0.82 | -1.36 to -0.11 | 53.0 % | 97.8 % | not supported |

- **nirS: the median study keeps 31 % of its reads.** The careful number is smaller: 0.38 when only labels that the check contradicts are removed. The other 58 % of the removed reads hit entries
  that nothing supports as nirS, which is not proof that they are something else. Quote both numbers.
- **nosZ failed for a reason in the check:** it judges whole entries, and all 212 confirmed reads hit two fused entries, outside their NosZ part. The rule was fixed, so nosZ stays "not supported".
- **nirK failed on the kept reads:** two entries, `408404934` and `328950069`, hold 7,607 of the 35,718 kept reads and fit a laccase model best. The correction table does not list them, so nirK counts
  may still be too high. This is open.
- **A strict cut-off does not repair nirS:** at 80 % identity or more its median change is still 0.36. nirK and nosZ fall to 0.12 and 0.13.
- **Not shown:** that a published conclusion changes. No published figure was recomputed. CH4_balance_index could not be tested, because mcrA has too few reads in every study.

## 17. Another platform and another gene set (2026-12-27)

Does the counting work beyond Nanopore reads, and beyond CH4 and N2O genes? It was run unchanged on PacBio HiFi reads of two real communities with known genomes (MOCK_001, 71 strains, 5.4 Gb; ATCC MSA-1003, 20 strains, 5.0 Gb),
and with a published database of the sulfur cycle, SCycDB, taken as it is. 57 of the 71 strains occur in no earlier test. Truth, gene lengths, marks and rules were fixed before a read file was fetched.
Result and tables: [validation/generality/scored/RESULT.md](../validation/generality/scored/RESULT.md).

**PacBio HiFi, the seven genes** (copies found of true copies; false calls)

| Gene | MOCK_001 | MSA-1003 | By the rules |
| --- | --- | --- | --- |
| mcrA | 554 of 554; 0 | not present | pass |
| amoA | 116 of 116; 0 | not present | pass |
| nirK | 245 of 247; 0 | **10 of 50**; 0 | **fail** |
| nirS | 100 of 100; 0 | 35 of 35; 0 | pass |
| norB | 177 of 177; 0 | 407 of 407; 0 | pass |
| nosZ | 229 of 232; 4 | 35 of 36; 0 | pass |

- **The claim for HiFi reads is made for mcrA, amoA, nirS, norB and nosZ, not for nirK.** mcrA and amoA rest on one community. pmoA occurs in neither and is untested.
- 38 of the 40 missed nirK copies are the *Bacillus pacificus* gene that both Nanopore mocks missed as well; its truth label is doubtful (section 12).
- Abundance on MOCK_001: median error 0.000 in log2, slope 1.007, Spearman 0.994; all three marks are met.

**The sulfur cycle: SCycDB as published does not give usable counts.** 7 of the 10 judged marker genes fail on MOCK_001, and both genes that can be judged on MSA-1003 (sat, sqr). No claim is made for this gene set.

- **The database is the main cause, not the reads or the counting.** On the same reads the curated genes pass. 417 of 693 false calls on MOCK_001 and 1,607 of 1,609 on MSA-1003 lie on another protein whose entry has the wrong label.
  771 of 894 and all 443 missed copies have no close entry, or one with another label or none.
- **All 207 labels:** 42 % of 151,633 judged copies are confirmed as the gene of the label. Half of the others fit the family but stay under its threshold, so they are not proven wrong.
- **The length rule helps but does not repair labels.** It removes 84 % of the false calls in both communities. It also costs 120 copies of one short aprB, and by the marks of section 10, item 5, it would not hold for all sulfur labels on MSA-1003
  (2.1 % of the confirmed copies lost, limit 1 %).
- **Against SCycDB's own way of counting**, on the same reads and database: this pipeline makes 693 and 1,609 false calls, that way 2,751 and 6,912, and it finds 68 % and 58 % of the true copies against 42 % and 48 %.
  That script was written for short reads and counts one gene per read, so this says nothing about short reads.
- **A right total can hide two wrong answers.** In *Cereibacter sphaeroides* 412 sat copies are counted and 330 are true, which passes the abundance mark. All 412 are another protein, and all 330 are missed. Only a check of each call shows this,
  so agreement with a total, such as qPCR, is not enough by itself.

**Nanopore R9 reads of MOCK_001** (median identity 0.914; no verdict by the rules, because the pipeline claims R10.4.1). All six genes that occur of the seven would meet their marks, with 2 false calls in all. Of the sulfur genes four would, the three of
the HiFi reads and dsrA.

- **Read errors cost the genes that are far from the database.** Genes whose nearest entry is 70 % identical or more are found as well as on HiFi (1,529 of 1,543 copies). Of three genes at 50 to 60 % the R9 reads find 6 of 61 copies, the HiFi reads 137 of 145,
  because each error lowers the identity and the search asks for 50 %. Compare samples of the same chemistry only. Not measured on R10.4.1 reads, where errors are fewer.

**Open for the pipeline, not changed during this test**

- An exact tie between a labelled and an unlabelled copy of the same protein is decided by the entry's name, so the unlabelled one can win. The shipped database has such pairs, most for norB.
- One label per entry cannot name a fused protein: 350 sat copies were missed because their entry carries only the name of the second part.
- Not tested: a sulfur set with corrected labels, antibiotic resistance genes, sulfur genes on R10.4.1 reads, genomes under 3x.
