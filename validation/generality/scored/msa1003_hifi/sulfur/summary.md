# Mock community summary

Chemistry: median identity of aligned reads 0.9995 (R10-class)

| gene | tp | fp | precision | tp_lod | fn_lod | recall | precision_min | recall_min | verdict |
|---|---|---|---|---|---|---|---|---|---|
| dsrA | 0 | 0 | nan | 0 | 0 | nan | 0.9000 | 0.8000 | no_data |
| dsrB | 0 | 0 | nan | 0 | 0 | nan | 0.9000 | 0.8000 | no_data |
| aprA | 4 | 2 | 0.6667 | 4 | 0 | 1.0000 | 0.9000 | 0.8000 | too few: 4 true copies |
| aprB | 0 | 0 | nan | 0 | 5 | 0.0000 | 0.9000 | 0.8000 | too few: 5 true copies |
| sat | 202 | 422 | 0.3237 | 201 | 330 | 0.3785 | 0.9000 | 0.8000 | fail |
| soxB | 0 | 999 | 0.0000 | 0 | 0 | nan | 0.9000 | 0.8000 | no_true_copies: precision only (999 false calls) |
| sqr | 402 | 0 | 1.0000 | 402 | 108 | 0.7882 | 0.9000 | 0.8000 | fail |
| fccB | 0 | 0 | nan | 0 | 0 | nan | 0.9000 | 0.8000 | no_data |
| asrB | 7 | 186 | 0.0363 | 7 | 0 | 1.0000 | 0.9000 | 0.8000 | too few: 7 true copies |
| phsA | 0 | 0 | nan | 0 | 0 | nan | 0.9000 | 0.8000 | no_data |

Abundance: median |log2 error| 0.189 over 10 carrier genome x gene pairs (max 0.32); log-log slope 1.173 (range [0.9, 1.1]; 1.140 by the rule before 2026-12-24, 0.5 on counted only); Spearman 0.719 (min 0.95)

Fold-back rule (R37): 0 regions left uncounted as fold-back; 0 of the reads lost a true copy by it

Open item 2: D. radiodurans coverage 0.3x; 0 counted nirK calls on its reads, 0 true nirK copies on them

Counted calls on reads that align to no reference (not scored): none
