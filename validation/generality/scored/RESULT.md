# P10 result: other genes, another platform

Rules: `../README.md`, pushed 2026-12-26 05:29 UTC, before a read file was fetched. The tables in the subfolders are the runner's own output, unedited. No setting, length or label was changed for a result.

| Community | Genes | Scored | Verdict |
| --- | --- | --- | --- |
| MOCK_001, HiFi | seven | 2026-12-26 09:30 UTC | points A and C hold here |
| MOCK_001, HiFi | sulfur | 2026-12-26 13:26 UTC | **point B fails**: 3 of 10 genes meet their marks; point C fails for this set |
| MSA-1003, HiFi | seven | 2026-12-26 17:52 UTC | nirS, norB, nosZ meet their marks, **nirK does not**: point A holds without nirK |
| MSA-1003, HiFi | sulfur | 2026-12-26 22:33 UTC | point B fails here too: sat and sqr are the two genes that can be judged, and neither meets its marks |
| MOCK_001, Nanopore R9 | seven | 2026-12-27 01:20 UTC | none, by the rules; all six genes that occur would meet their marks |
| MOCK_001, Nanopore R9 | sulfur | 2026-12-27 02:09 UTC | none, by the rules; 4 of 10 genes would meet their marks: the three of the HiFi reads and dsrA |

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

## MSA-1003, HiFi, the seven genes

588,608 reads after the filter, 5.00 Gb, median identity 0.9995. Opened after both gene sets of the first community were scored and pushed.

| Gene | Right calls | False calls | True copies at 3x or more | Found | Precision (exact 95 % CI) | Recall (exact 95 % CI) | Needed | Verdict |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| nirK | 10 | 0 | 50 | 10 | 1.000 (0.692-1.000) | 0.200 (0.100-0.337) | 0.90, 0.85 | **fail** |
| nirS | 35 | 0 | 35 | 35 | 1.000 (0.900-1.000) | 1.000 (0.900-1.000) | 0.95, 0.90 | pass |
| norB | 407 | 0 | 407 | 407 | 1.000 (0.991-1.000) | 1.000 (0.991-1.000) | 0.90, 0.85 | pass |
| nosZ | 35 | 0 | 36 | 35 | 1.000 (0.900-1.000) | 0.972 (0.855-0.999) | 0.95, 0.80 | pass |

mcrA, pmoA and amoA do not occur in this community.

- **By the rules, point A holds without nirK.** One of the four genes judged here misses; more than a quarter would have been too many. Over both communities the claim for HiFi reads is made for mcrA, amoA, nirS, norB and nosZ.
  mcrA and amoA rest on the first community alone.
- **The missed nirK copies:** 38 of the 40 are one gene of *Bacillus pacificus*. It was missed in both Nanopore mocks as well, and the doubt about it was written down then: KOfam calls it nirK (score 223, threshold 188),
  but its closest SwissProt proteins are multicopper oxidases (`../../mocks/atcc_msa1002_1003/scored_msa1002/RESULT.md`). The truth was fixed, so they count as missed. Without that gene 10 of 12 are found, still under the mark.
- **The other two** are one *Cutibacterium acnes* gene, 917 amino acids with the NirK part at 676 to 915. One read ends before that part. The other holds all of it and is a real loss: on such a fused entry the pipeline asks
  for 857 aligned amino acids, because DIAMOND does not report where in the entry a hit lies, and this read has 655. The one missed nosZ is a read that covers 53 % of its gene.
- **No false call of any of the seven genes.** The Nanopore run of this community had 26 false nirS calls on one database entry; version 0.6.1 corrected that entry.
- Abundance has no verdict here: median error 0.000, slope 0.854, Spearman 0.639. Both low values come from that one *Bacillus* gene; without it slope is 1.007 and Spearman 0.988 (8 pairs).
- All 35 nosZ copies are named clade I, as expected for *Pseudomonas*.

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
| 20 % | 182 | The best entry carries another label: 162 asrB copies are called `shyC`, 20 sat copies `cysC` (three fused proteins that hold both, so the label is half right) |
| 14 % | 123 | The length rule: 120 of them are one short aprB of *Caldicellulosiruptor saccharolyticus* (105 amino acids, the usual length is 141), hit over less than half of the usual length |
| 2 % | 15 | An unlabelled entry took the place. In 14 of the 15 the same protein is in the database twice, once as aprA or aprB and once without a label, and the tie went to the unlabelled one |

**The 693 false calls**, with all KOfam models held against the 33 proteins behind them:

| Share | Calls | What lies there |
| --- | --- | --- |
| 60 % | 417 | Another protein, whose database entry has the wrong label. All 388 false soxB calls: RNA polymerase sigma factor (131), 5-deoxy-glucuronate isomerase (42), nucleotidases and related enzymes (215). For asrB, 29 are a subunit of dihydroorotate dehydrogenase |
| 33 % | 232 | A protein that fits the gene's own model best but stays under its threshold: asrB 170 (0.84 to 0.95 of it), aprB 35 (0.98), aprA 27 (0.78, *Pseudomonas putida*). The truth may be too strict for some; it was fixed, so they count as false |
| 5 % | 36 | dsrA in a gap of the draft genome of *Desulfovibrio piger*, known before the run (`../README.md`) |
| 1 % | 8 | 3 are true genes of which the read covers less than half; 5 fit no model |

**SCycDB's own way of counting, on the same reads** (`diamond blastx -k 1 -e 1e-4`, one count per read, as its script does; no verdict by the rules; tables in `mock001_hifi/sulfur_scycdb_way`)

| | Right calls | False calls | True copies found, of 2,785 | Genes that meet their marks | Median error in log2 | Slope | Spearman |
| --- | --- | --- | --- | --- | --- | --- | --- |
| This pipeline | 1,921 | 693 | 1,891 (68 %) | 3 of 10 | 0.021 | 1.096 | 0.664 |
| The same hits without the length table | 2,045 | 4,433 | 2,014 (72 %) | 1 of 10 | 0.126 | 1.103 | 0.701 |
| SCycDB's own way | 1,199 | 2,751 | 1,181 (42 %) | 0 of 10 | 1.054 | 0.757 | 0.447 |

- That script was written for short reads. A HiFi read holds several genes and gets one count: of the 1,604 copies missed, 1,256 lie on a read that was counted for another gene, and 30 are the second copy of a gene on a read that
  was counted once. 317 lie on a read without a labelled hit, and one read was set aside because its longest alignment lies in a genome under 3x.
- 1,675 of its 2,751 false calls (61 %) are hits under 50 % identity or over less than half of the entry, which this pipeline does not count.
- The comparison shows what the way of counting adds when the database is the same. It does not say how that script does on short reads.

## MSA-1003, HiFi, the sulfur genes

The same reads as for the seven genes above; database, lengths and settings as for the first community. The claim for this gene set had failed there already; this is the second community, scored as planned.

| Gene | Right calls | False calls | True copies at 3x or more | Found | Precision (exact 95 % CI), needs 0.90 | Recall (exact 95 % CI), needs 0.80 | Verdict |
| --- | --- | --- | --- | --- | --- | --- | --- |
| sat | 202 | 422 | 531 | 201 | 0.324 (0.287-0.362) | 0.379 (0.337-0.421) | **fail** |
| sqr | 402 | 0 | 510 | 402 | 1.000 (0.991-1.000) | 0.788 (0.750-0.823) | **fail** |
| aprA | 4 | 2 | 4 | 4 | 0.667 (0.223-0.957) | 1.000 (0.398-1.000) | none, 4 true copies |
| aprB | 0 | 0 | 5 | 0 | - | 0.000 (0.000-0.522) | none, 5 true copies |
| asrB | 7 | 186 | 7 | 7 | 0.036 (0.015-0.073) | 1.000 (0.590-1.000) | none, 7 true copies |
| soxB | 0 | 999 | 0 | 0 | 0.000 (0.000-0.004) | - | none, no true copy |

dsrA, dsrB, fccB and phsA do not occur in this community, and none was called.

**Why (looked at after the score)**

- **1,607 of the 1,609 false calls are another protein, whose database entry has the wrong label.** Eleven proteins cause them: 5'-nucleotidases (soxB, 630 calls), an RNA polymerase sigma factor (soxB, 364), 5-deoxy-glucuronate isomerase (soxB, 5),
  a protein closest to galactonate dehydratase (sat, 412), adenylylsulfate kinase (sat, 8), an acyltransferase of lipid A (sat, 2) and a subunit of dihydroorotate dehydrogenase (asrB, 186). Four of these families caused false calls in the first
  community as well: nucleotidase, sigma factor, isomerase and dihydroorotate dehydrogenase. The other two calls are aprA at 0.79 of its threshold.
- **All 443 missed copies come from the database.** 330 are the sat of *Cereibacter sphaeroides*. It is a fused protein, sat in positions 9 to 387 and adenylylsulfate kinase (cysC) after it, and the database calls the entry `cysC`. That is half right:
  one label per entry cannot name both. 108 are sqr of three genera; the nearest entry of that label is at most 30 % identical. 5 are aprB, whose nearest entry (55 % identical) has no label.
- **A right total can hide two wrong answers.** *Cereibacter* has 330 true sat copies and 412 are counted, an error of 0.32 in log2, just inside the limit of 0.32. Yet every one of the 412 is the wrong protein and every one of the 330 is missed.
  Agreement of totals, with a truth or with qPCR, does not show that the right gene was counted.
- Abundance has no verdict here: median error 0.189, slope 1.173, Spearman 0.719 (10 pairs).
- **Length table:** without it the same hits give 10,359 false calls and the same 615 right ones, so it removes 84 % of the false calls and no right one (`msa1003_hifi/sulfur_no_lengths`).

**SCycDB's own way of counting, on the same reads** (as above; tables in `msa1003_hifi/sulfur_scycdb_way`)

| | Right calls | False calls | True copies found, of 1,057 | Median error in log2 | Slope | Spearman |
| --- | --- | --- | --- | --- | --- | --- |
| This pipeline | 615 | 1,609 | 614 (58 %) | 0.189 | 1.173 | 0.719 |
| The same hits without the length table | 615 | 10,359 | 614 (58 %) | 1.410 | 1.312 | 0.809 |
| SCycDB's own way | 506 | 6,912 | 505 (48 %) | 1.634 | 1.060 | 0.591 |

- None of the three brings sat or sqr to its marks. Of the 552 copies that SCycDB's own way misses, 477 lie on a read that was counted for another gene and 75 on a read without a labelled hit.
- 2,573 of its 6,912 false calls (37 %) are hits under 50 % identity or over less than half of the entry, which this pipeline does not count.

## MOCK_001, Nanopore R9, the seven genes (no verdict by the rules)

485,802 reads after the filter, 2.43 Gb, median identity 0.914 (the HiFi reads have 0.9996). Shipped database and settings. The rules give these reads no verdict, because the pipeline claims R10.4.1; the marks are shown for comparison.

| Gene | Right calls | False calls | True copies at 3x or more | Found | Precision (exact 95 % CI) | Recall (exact 95 % CI) | Marks | Met |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| mcrA | 325 | 1 | 326 | 324 | 0.997 (0.983-1.000) | 0.994 (0.978-0.999) | 0.98, 0.90 | yes |
| amoA | 68 | 1 | 69 | 68 | 0.986 (0.922-1.000) | 0.986 (0.922-1.000) | 0.95, 0.85 | yes |
| nirK | 100 | 0 | 103 | 99 | 1.000 (0.964-1.000) | 0.961 (0.904-0.989) | 0.90, 0.85 | yes |
| nirS | 52 | 0 | 51 | 51 | 1.000 (0.932-1.000) | 1.000 (0.930-1.000) | 0.95, 0.90 | yes |
| norB | 96 | 0 | 94 | 94 | 1.000 (0.962-1.000) | 1.000 (0.962-1.000) | 0.90, 0.85 | yes |
| nosZ | 86 | 0 | 79 | 79 | 1.000 (0.958-1.000) | 1.000 (0.954-1.000) | 0.95, 0.80 | yes |

- **No other gene was counted as one of the seven.** Both false calls lie on the right gene, of which the read covers just under half: 47 % of an amoA of *Nitrosomonas europaea* and 49.9 % of an mcrA of *Methanobrevibacter oralis*.
- **Read errors cost the genes that are far from the database.** Three of the seven missed copies are all the copies of one nirK of *Trichormus*, which the read covers in full. Its nearest entry is 50.0 % identical, and the search asks for 50 %.
  The HiFi reads reach that and 7 of 9 copies are found; with 9 % of errors no hit is left. The other four missed copies are reads that cover 51 to 57 % of the gene.
- Abundance: median error 0.000 in log2 over 24 pairs, slope 1.066, Spearman 0.993. On the HiFi reads of the same community: 0.000, 1.007, 0.994.
- Three amoA calls are not scored. Their reads lie in one of two nearly identical amoA regions of *Nitrosomonas europaea*, so the aligner cannot place them (MAPQ under 20).
- Guild calls, a look without a mark: 324 of 326 mcrA copies are named methanogen and 2 stay unresolved; nosZ is 84 clade II and 2 clade I.

## MOCK_001, Nanopore R9, the sulfur genes (no verdict by the rules)

The same R9 reads, SCycDB as published, lengths and settings as for the HiFi reads. SCycDB's own way of counting was not run on these reads.

| Gene | Right calls | False calls | True copies at 3x or more | Found | Precision (exact 95 % CI), mark 0.90 | Recall (exact 95 % CI), mark 0.80 | Met | On HiFi |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| dsrA | 102 | 11 | 100 | 99 | 0.903 (0.832-0.950) | 0.990 (0.946-1.000) | yes | no (precision 0.872) |
| dsrB | 115 | 1 | 116 | 114 | 0.991 (0.953-1.000) | 0.983 (0.939-0.998) | yes | yes |
| aprA | 47 | 7 | 133 | 47 | 0.870 (0.751-0.946) | 0.353 (0.273-0.441) | no | no |
| aprB | 48 | 15 | 113 | 48 | 0.762 (0.638-0.860) | 0.425 (0.332-0.521) | no | no |
| sat | 124 | 0 | 144 | 122 | 1.000 (0.971-1.000) | 0.847 (0.778-0.902) | yes | yes |
| soxB | 73 | 78 | 73 | 73 | 0.483 (0.401-0.566) | 1.000 (0.951-1.000) | no | no |
| sqr | 147 | 0 | 360 | 147 | 1.000 (0.975-1.000) | 0.408 (0.357-0.461) | no | no |
| fccB | 100 | 0 | 100 | 100 | 1.000 (0.964-1.000) | 1.000 (0.964-1.000) | yes | yes |
| asrB | 39 | 87 | 93 | 39 | 0.310 (0.230-0.398) | 0.419 (0.318-0.526) | no | no |
| phsA | 23 | 0 | 68 | 20 | 1.000 (0.852-1.000) | 0.294 (0.190-0.417) | no | no |

- **The picture is that of the HiFi reads, so the database decides here too.** All 199 false calls lie on proteins that caused false calls on the HiFi reads as well, so none of them points to read errors.
- **The one large loss is aprA of *Caldicellulosiruptor saccharolyticus*:** 6 of 57 copies are found, 129 of 135 on HiFi. Its nearest entry is 55 % identical.
- Abundance: median error 0.036 in log2 over 75 pairs, slope 0.859, Spearman 0.593 (HiFi: 0.021, 1.096, 0.664).
- The length table takes the false calls from 385 to 199 and the right ones from 820 to 818 (`mock001_r9/sulfur_no_lengths`).

**Read errors cost the genes that are far from the database** (looked at after the score, `../identity_limit.py`; tables `mock001_r9/*/identity_limit.tsv`). For every gene that the HiFi reads find at least once, both gene sets together:

| Identity to the nearest entry, seen on HiFi reads | Genes | Found on HiFi (median read identity 0.9996) | Found on R9 (0.914) |
| --- | --- | --- | --- |
| 80 % or more | 97 | 3,081 of 3,085 | 1,494 of 1,508 (99 %) |
| 70 to 80 % | 4 | 109 of 110 | 35 of 35 |
| 60 to 70 % | 0 | - | - |
| 50 to 60 % | 3 | 137 of 145 (94 %) | **6 of 61 (10 %)** |

The search asks for 50 % identity between the read and the entry, and each error in the read lowers it. So the same community, read by two platforms, can differ in a gene for no biological reason. Three genes are few, and nearly all copies in
that row are of one gene; the direction follows from how the search works, the size does not carry over. On R10.4.1 reads the effect must be smaller, because they have fewer errors. It was not measured there.

## All 207 sulfur labels, both communities (no verdict by the rules)

Every counted copy of every label held against the genomes, as in `validation/gene_lengths`. A copy is confirmed when a gene of one of the label's own KOfam families lies there and the read covers at least half of it. 167 labels have a copy
that can be judged. Tables: `all_labels/counts.tsv`, `all_labels/wrong_explained.tsv`.

| | Judged copies | Confirmed | Not confirmed |
| --- | --- | --- | --- |
| MOCK_001, HiFi | 68,728 | 32,539 (47 %) | 36,189 |
| MSA-1003, HiFi | 82,905 | 31,078 (37 %) | 51,827 |
| Both | 151,633 | 63,617 (42 %) | 88,016 |
| Both, without the length table | 490,891 | 64,521 (13 %) | 426,370 |

- **More than half of the counted copies are not confirmed as the gene that the label names.** For the labels of NCycDB and MCycDB outside the seven genes it was 29 % (`../../gene_lengths/README.md`).
- **Not confirmed is not always wrong.** 51 % of the unconfirmed copies lie on a gene that fits the label's own family but stays under its threshold: a related enzyme, or a true one that KOfam is too strict for. This test cannot tell.
  42 % lie on a gene that fits none of the families searched, 4 % on a gene of another family, 3 % where the genome has no gene.
- **It depends on the label.** Of the 148 labels with 20 or more judged copies, 53 have 90 % or more confirmed and 56 less than half. The labels with the most unconfirmed copies stand for large families with many relatives:
  betB (aldehyde dehydrogenases), glpE (rhodanese domains), cysC, mdh, ssuB and ssuC (transporters).
- **The length table removes 338,354 unconfirmed copies and 904 confirmed ones** (99.7 % of what it removes is unconfirmed). By the marks of the length test it would hold on MOCK_001 (0.7 % of the confirmed copies lost) but not on MSA-1003
  (2.1 %, limit 1 %). sulP, sreA and aprB carry 748 of the 904; no length was changed for that.
- Truth, lengths and the families of a label all come from KOfam, so a label that is wrong for most of its entries counts as right here.

## What this says

- The reads and the way of counting are not the cause. On the same reads the curated genes pass, all but nirK in the second community, and most sulfur errors come from what the database holds and how it is labelled:
  771 of the 894 missed copies and 417 of the 693 false calls in the first community, all 443 and 1,607 of 1,609 in the second. In the first, another 232 false calls lie just under the threshold of the truth, and the length rule,
  the method's own part, costs the 120 copies of one short aprB.
- **A database cannot be used as published.** The seven genes needed 0.6.1's corrections as well (`docs/validation_status.md`, sections 12 and 16). For a new gene set, the labels and the missing families have to be checked first.
- **The length rule carries over in part.** Without the length table the same hits give 4,433 false calls and 2,045 right ones; with it 693 and 1,921 (`mock001_hifi/sulfur_no_lengths`). It removes 84 % of the false calls and 6 % of
  the right ones. sat fails without it and passes with it; aprB recall falls from 0.93 to 0.46 with it.
- **Open for the pipeline:** in an exact tie the unlabelled copy of a protein can win, because ties are broken by the entry's name. The shipped database has such pairs too, most for norB (105 of 1,864 different sequences).
  Not changed here; the rules allow no change during this test.
- **Samples that are compared should come from the same chemistry.** Read errors push genes that are far from the database under the search limit (section "MOCK_001, Nanopore R9, the sulfur genes").
- **One label per entry cannot name a fused protein.** 350 sat copies of the two communities were missed because their entry carries only the name of the second part. The one nirK copy of *Cutibacterium* that is a real loss lies in a fused protein too.
