# P10 result: other genes, another platform

Rules: `../README.md`, pushed 2026-12-26 05:29 UTC, before a read file was fetched. The tables in the subfolders are the runner's own output, unedited. No setting, length or label was changed for a result.

| Community | Genes | Scored | Verdict |
| --- | --- | --- | --- |
| MOCK_001, HiFi | seven | 2026-12-26 09:30 UTC | points A and C hold here |
| MOCK_001, HiFi | sulfur | 2026-12-26 13:26 UTC | **point B fails**: 3 of 10 genes meet their marks; point C fails for this set |
| MSA-1003, HiFi | seven, sulfur | not yet; opened after the first community | |
| MOCK_001, Nanopore R9 | seven, sulfur | not yet; no verdict by the rules | |

## MOCK_001, HiFi, the seven genes

524,793 reads, 5.40 Gb, median identity 0.9996. Shipped database and settings.

| Gene | Right calls | False calls | True copies at 3x or more | Found | Precision (exact 95 % CI) | Recall (exact 95 % CI) | Needed | Verdict |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| mcrA | 557 | 0 | 554 | 554 | 1.000 (0.993-1.000) | 1.000 (0.993-1.000) | 0.98, 0.90 | pass |
| amoA | 116 | 0 | 116 | 116 | 1.000 (0.969-1.000) | 1.000 (0.969-1.000) | 0.95, 0.85 | pass |
| nirK | 245 | 0 | 247 | 245 | 1.000 (0.985-1.000) | 0.992 (0.971-0.999) | 0.90, 0.85 | pass |
| nirS | 100 | 0 | 100 | 100 | 1.000 (0.964-1.000) | 1.000 (0.964-1.000) | 0.95, 0.90 | pass |
| norB | 182 | 0 | 177 | 177 | 1.000 (0.980-1.000) | 1.000 (0.979-1.000) | 0.90, 0.85 | pass |
| nosZ | 229 | 4 | 232 | 229 | 0.983 (0.957-0.995) | 0.987 (0.963-0.997) | 0.95, 0.80 | pass |

pmoA does not occur in this community.

- **Abundance:** median error 0.000 in log2 over 26 pairs of genome and gene (limit 0.32), slope 1.007 (0.9 to 1.1), Spearman 0.994 (0.95).
- **The four false nosZ calls:** three are nosZ genes of which the read covers just under half. One read comes from an organism that is not among the genomes: 12 % of it aligns to *Pseudomonas putida*, and the
  nosZ lies in the rest.
- **The five missed copies:** three nosZ copies of which the read covers 51 to 66 %, with a hit just under half. Two nirK copies of one gene of *Trichormus*, whose KOfam score is just above the threshold (195 against 188).
- **Guild calls, a look without a mark:** 551 of 557 mcrA copies are named methanogen and 6 stay unresolved; every carrier here is a methanogen. nosZ: 226 clade II and 7 clade I, as published for the genera.
  104 of the 226 come from *Persephonella marina* and *Pyrobaculum calidifontis*, whose own strains are among the reference entries; only the other 129 names are an independent look.
- One run stopped after the read calls were written, at the guild step, through a fault in the stand-in for DIAMOND that cuts the search into blocks. The full run was repeated; calls and scores are the same byte for byte.

## MOCK_001, HiFi, the sulfur genes

Same reads, SCycDB as published, lengths by the automatic rule, no other curation.

| Gene | Right calls | False calls | True copies at 3x or more | Found | Precision (exact 95 % CI), needs 0.90 | Recall (exact 95 % CI), needs 0.80 | Verdict |
| --- | --- | --- | --- | --- | --- | --- | --- |
| dsrA | 251 | 37 | 247 | 247 | 0.872 (0.827-0.908) | 1.000 (0.985-1.000) | **fail** |
| dsrB | 279 | 2 | 273 | 273 | 0.993 (0.975-0.999) | 1.000 (0.987-1.000) | pass |
| aprA | 235 | 27 | 299 | 231 | 0.897 (0.854-0.931) | 0.773 (0.721-0.819) | **fail** |
| aprB | 122 | 35 | 255 | 118 | 0.777 (0.704-0.840) | 0.463 (0.400-0.526) | **fail** |
| sat | 259 | 0 | 274 | 254 | 1.000 (0.986-1.000) | 0.927 (0.890-0.955) | pass |
| soxB | 130 | 388 | 127 | 127 | 0.251 (0.214-0.291) | 1.000 (0.971-1.000) | **fail** |
| sqr | 290 | 0 | 646 | 288 | 1.000 (0.987-1.000) | 0.446 (0.407-0.485) | **fail** |
| fccB | 238 | 0 | 236 | 236 | 1.000 (0.985-1.000) | 1.000 (0.984-1.000) | pass |
| asrB | 37 | 204 | 200 | 37 | 0.154 (0.110-0.205) | 0.185 (0.134-0.246) | **fail** |
| phsA | 80 | 0 | 228 | 80 | 1.000 (0.955-1.000) | 0.351 (0.289-0.417) | **fail** |

- **The claim is not made for this gene set.** 7 of 10 genes miss, the rules allow a quarter. A second community cannot change that; it is scored as planned.
- **Abundance fails too:** median error 0.021 in log2 (limit 0.32) and slope 1.096 (0.9 to 1.1) hold, Spearman is 0.664 and needs 0.95. The genes that are missed in a whole genome cause it.

### Why (looked at after the score; it changes no verdict)

**The 894 missed copies**

| Share | Copies | What happened |
| --- | --- | --- |
| 64 % | 574 | The database has no entry within 50 % identity of that gene, the limit of the search: sqr 358, phsA 148, aprA 57, aprB 10, asrB 1. Of the 50 sqr genes in the genomes, 10 have an entry of that label that close; of the 19 phsA, 4 |
| 20 % | 182 | The best entry carries another label: 162 asrB copies are called `shyC`, 20 sat copies `cysC` |
| 14 % | 123 | The length rule: 120 of them are one short aprB of *Caldicellulosiruptor saccharolyticus* (105 amino acids, the usual length is 141), hit over less than half of the usual length |
| 2 % | 15 | An unlabelled entry took the place. In 14 of the 15 the same protein is in the database twice, once as aprA or aprB and once without a label, and the tie went to the unlabelled one |

**The 693 false calls**, with all KOfam models held against the 33 proteins behind them:

| Share | Calls | What lies there |
| --- | --- | --- |
| 60 % | 417 | Another protein, whose database entry has the wrong label. All 388 false soxB calls: RNA polymerase sigma factor (131), 5-deoxy-glucuronate isomerase (42), nucleotidases and related enzymes (215). For asrB, 29 are a subunit of dihydroorotate dehydrogenase |
| 33 % | 232 | A protein that fits the gene's own model best but stays under its threshold: asrB 170 (0.84 to 0.95 of it), aprB 35 (0.98), aprA 27 (0.78, *Pseudomonas putida*). The truth may be too strict for some; it was fixed, so they count as false |
| 5 % | 36 | dsrA in a gap of the draft genome of *Desulfovibrio piger*, known before the run (`../README.md`) |
| 1 % | 8 | 3 are true genes of which the read covers less than half; 5 fit no model |

**What this says**

- The reads and the way of counting are not the cause. On the same reads the seven curated genes pass, and most sulfur errors come from what the database holds and how it is labelled:
  771 of the 894 missed copies and 417 of the 693 false calls. Another 232 false calls lie just under the threshold of the truth. The method's own part is the length rule (the 120 copies of one short aprB).
- **A database cannot be used as published.** The seven genes needed 0.6.1's corrections as well (`docs/validation_status.md`, sections 12 and 16). For a new gene set, the labels and the missing families have to be checked first.
- **The length rule carries over in part.** Without the length table the same hits give 4,433 false calls and 2,045 right ones; with it 693 and 1,921 (`mock001_hifi/sulfur_no_lengths`). It removes 84 % of the false calls and 6 % of
  the right ones. sat fails without it and passes with it; aprB recall falls from 0.93 to 0.46 with it.
- **Open for the pipeline:** in an exact tie the unlabelled copy of a protein can win, because ties are broken by the entry's name. The shipped database has such pairs too, most for norB (105 of 1,864 different sequences).
  Not changed here; the rules allow no change during this test.
