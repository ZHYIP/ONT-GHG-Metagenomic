# Mock community summary

Chemistry: median identity of aligned reads 0.9995 (R10-class)

| gene | tp | fp | precision | tp_lod | fn_lod | recall | precision_min | recall_min | verdict |
|---|---|---|---|---|---|---|---|---|---|
| dsrA | 0 | 479 | 0.0000 | 0 | 0 | nan | 0.9000 | 0.8000 | no_true_copies: precision only (479 false calls) |
| dsrB | 0 | 481 | 0.0000 | 0 | 0 | nan | 0.9000 | 0.8000 | no_true_copies: precision only (481 false calls) |
| aprA | 0 | 143 | 0.0000 | 0 | 4 | 0.0000 | 0.9000 | 0.8000 | too few: 4 true copies |
| aprB | 0 | 0 | nan | 0 | 5 | 0.0000 | 0.9000 | 0.8000 | too few: 5 true copies |
| sat | 112 | 3168 | 0.0341 | 111 | 420 | 0.2090 | 0.9000 | 0.8000 | fail |
| soxB | 0 | 2365 | 0.0000 | 0 | 0 | nan | 0.9000 | 0.8000 | no_true_copies: precision only (2365 false calls) |
| sqr | 392 | 27 | 0.9356 | 392 | 118 | 0.7686 | 0.9000 | 0.8000 | fail |
| fccB | 0 | 64 | 0.0000 | 0 | 0 | nan | 0.9000 | 0.8000 | no_true_copies: precision only (64 false calls) |
| asrB | 2 | 160 | 0.0123 | 2 | 5 | 0.2857 | 0.9000 | 0.8000 | too few: 7 true copies |
| phsA | 0 | 25 | 0.0000 | 0 | 0 | nan | 0.9000 | 0.8000 | no_true_copies: precision only (25 false calls) |

Abundance: median |log2 error| 1.634 over 10 carrier genome x gene pairs (max 0.32); log-log slope 1.060 (range [0.9, 1.1]; 1.027 by the rule before 2026-12-24, 0.5 on counted only); Spearman 0.591 (min 0.95)

Fold-back rule (R37): 0 regions left uncounted as fold-back; 0 of the reads lost a true copy by it

Open item 2: D. radiodurans coverage 0.3x; 0 counted nirK calls on its reads, 0 true nirK copies on them

Counted calls on reads that align to no reference (not scored): dsrA 2, sat 38, soxB 5
