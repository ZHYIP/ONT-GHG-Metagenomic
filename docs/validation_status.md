# Validation status: read level, simulated data

What the read-level GHG module (`GHG_READ_TABLE`) gets right when the answer is known, scored by
`validation/scripts/score_read_level.py` against the pre-registered criteria in
`validation/acceptance_criteria.yaml` (unchanged by this work). **All results here come from
simulated reads.** None of them says how the module performs on your own samples; that needs the
external evidence in section 5.

## 1. Data

| Set | What it is |
| --- | --- |
| manure, paddy, sediment, wastewater, digester | Per-environment genome sets (RefSeq representatives carrying the target genes and their homolog decoys). Badread R10.4.1 reads (error model from real R10 D6331 reads) in windows around every target and decoy gene |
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
| mcrA (≥0.98 / ≥0.90) | 1.00 / 1.00 | 0.99 / 1.00 | 1.00 / 1.00 | — | 1.00 / 1.00 | 1.00 / 1.00 |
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
| manure nosZ precision 0.81 | The 3 "false" calls are the complete *P. aeruginosa* PAO1 nosZ (SwissProt NosZ Q9HYL2); the truth marked it partial because its best DB hit was the 1,064-aa entry R32 removes | Truth |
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

## 4. What you can claim from read-level counts (v0.3.0 + R31 + R32)

| Gene | Claim |
| --- | --- |
| mcrA | Copies of carriers; passes everywhere tested. Not methanogenesis by itself: in paddy and marine sediment it can be methane oxidation (MAG level) |
| pmoA + amoA | Report as one copper monooxygenase family; the split is unreliable at read level |
| nirS, nosZ | Pass in every environment tested (manure nosZ failure is a truth artifact) |
| nirK | Usable in paddy, sediment, wastewater; treat with caution until open item 2 is settled |
| norB | Precision fine; may undercount in paddy and sediment |
| Any v0.3.0 result | Re-run: nirK, nirS and nosZ were over-counted, most in manure and wastewater |

## 5. Not verified (by audit id)

| Audit id | Not verified |
| --- | --- |
| R30 | No real environmental metadata has gone through `ENV_LINK` |
| R31, R32 | Simulated reads only; no real environmental R10 data (ENA unreachable from the validation host) |
| R32 | Rule F is not independent of the MiCoDa-shaped communities |
| MAG level | Role tests not run |

## 6. Open items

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
