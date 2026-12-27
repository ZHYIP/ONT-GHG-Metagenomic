# Mock community summary

Chemistry: median identity of aligned reads 0.9137 (below R10-class: not evidence for the R10.4.1 claim)

| gene | tp | fp | precision | tp_lod | fn_lod | recall | precision_min | recall_min | verdict |
|---|---|---|---|---|---|---|---|---|---|
| dsrA | 102 | 21 | 0.8293 | 99 | 1 | 0.9900 | 0.9000 | 0.8000 | fail |
| dsrB | 115 | 2 | 0.9829 | 114 | 2 | 0.9828 | 0.9000 | 0.8000 | pass |
| aprA | 47 | 18 | 0.7231 | 47 | 86 | 0.3534 | 0.9000 | 0.8000 | fail |
| aprB | 50 | 16 | 0.7576 | 50 | 63 | 0.4425 | 0.9000 | 0.8000 | fail |
| sat | 124 | 150 | 0.4526 | 122 | 22 | 0.8472 | 0.9000 | 0.8000 | fail |
| soxB | 73 | 81 | 0.4740 | 73 | 0 | 1.0000 | 0.9000 | 0.8000 | fail |
| sqr | 147 | 7 | 0.9545 | 147 | 213 | 0.4083 | 0.9000 | 0.8000 | fail |
| fccB | 100 | 3 | 0.9709 | 100 | 0 | 1.0000 | 0.9000 | 0.8000 | pass |
| asrB | 39 | 87 | 0.3095 | 39 | 54 | 0.4194 | 0.9000 | 0.8000 | fail |
| phsA | 23 | 0 | 1.0000 | 20 | 48 | 0.2941 | 0.9000 | 0.8000 | fail |

Abundance: median |log2 error| 0.066 over 75 carrier genome x gene pairs (max 0.32); log-log slope 0.846 (range [0.9, 1.1]; 0.793 by the rule before 2026-12-24, 0.5 on counted only); Spearman 0.598 (min 0.95)

Fold-back rule (R37): 19 regions left uncounted as fold-back; 0 of the reads lost a true copy by it

Open item 2: D. radiodurans not in this mock

Counted calls on reads that align to no reference (not scored): none
