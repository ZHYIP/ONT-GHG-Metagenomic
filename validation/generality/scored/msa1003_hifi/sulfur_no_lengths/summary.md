# Mock community summary

Chemistry: median identity of aligned reads 0.9995 (R10-class)

| gene | tp | fp | precision | tp_lod | fn_lod | recall | precision_min | recall_min | verdict |
|---|---|---|---|---|---|---|---|---|---|
| dsrA | 0 | 1482 | 0.0000 | 0 | 0 | nan | 0.9000 | 0.8000 | no_true_copies: precision only (1482 false calls) |
| dsrB | 0 | 990 | 0.0000 | 0 | 0 | nan | 0.9000 | 0.8000 | no_true_copies: precision only (990 false calls) |
| aprA | 4 | 241 | 0.0163 | 4 | 0 | 1.0000 | 0.9000 | 0.8000 | too few: 4 true copies |
| aprB | 0 | 0 | nan | 0 | 5 | 0.0000 | 0.9000 | 0.8000 | too few: 5 true copies |
| sat | 202 | 5166 | 0.0376 | 201 | 330 | 0.3785 | 0.9000 | 0.8000 | fail |
| soxB | 0 | 1367 | 0.0000 | 0 | 0 | nan | 0.9000 | 0.8000 | no_true_copies: precision only (1367 false calls) |
| sqr | 402 | 46 | 0.8973 | 402 | 108 | 0.7882 | 0.9000 | 0.8000 | fail |
| fccB | 0 | 605 | 0.0000 | 0 | 0 | nan | 0.9000 | 0.8000 | no_true_copies: precision only (605 false calls) |
| asrB | 7 | 457 | 0.0151 | 7 | 0 | 1.0000 | 0.9000 | 0.8000 | too few: 7 true copies |
| phsA | 0 | 5 | 0.0000 | 0 | 0 | nan | 0.9000 | 0.8000 | no_true_copies: precision only (5 false calls) |

Abundance: median |log2 error| 1.410 over 10 carrier genome x gene pairs (max 0.32); log-log slope 1.312 (range [0.9, 1.1]; 1.275 by the rule before 2026-12-24, 0.5 on counted only); Spearman 0.809 (min 0.95)

Fold-back rule (R37): 0 regions left uncounted as fold-back; 0 of the reads lost a true copy by it

Open item 2: D. radiodurans coverage 0.3x; 0 counted nirK calls on its reads, 0 true nirK copies on them

Counted calls on reads that align to no reference (not scored): dsrA 2
