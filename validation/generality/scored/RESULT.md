# P10 result: other genes, another platform

Rules: `../README.md`, pushed 2026-12-26 05:29 UTC, before a read file was fetched. The tables in the subfolders are the runner's own output, unedited. No setting, length or label was changed for a result.

| Community | Genes | Scored | Verdict |
| --- | --- | --- | --- |
| MOCK_001, HiFi | seven | 2026-12-26 09:30 UTC | points A and C hold here |
| MOCK_001, HiFi | sulfur | not yet | |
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
