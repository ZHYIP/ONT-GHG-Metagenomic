# Mock community summary

Chemistry: median identity of aligned reads 0.9137 (below R10-class: not evidence for the R10.4.1 claim)

| gene | tp | fp | precision | tp_lod | fn_lod | recall | precision_min | recall_min | verdict |
|---|---|---|---|---|---|---|---|---|---|
| dsrA | 102 | 11 | 0.9027 | 99 | 1 | 0.9900 | 0.9000 | 0.8000 | pass |
| dsrB | 115 | 1 | 0.9914 | 114 | 2 | 0.9828 | 0.9000 | 0.8000 | pass |
| aprA | 47 | 7 | 0.8704 | 47 | 86 | 0.3534 | 0.9000 | 0.8000 | fail |
| aprB | 48 | 15 | 0.7619 | 48 | 65 | 0.4248 | 0.9000 | 0.8000 | fail |
| sat | 124 | 0 | 1.0000 | 122 | 22 | 0.8472 | 0.9000 | 0.8000 | pass |
| soxB | 73 | 78 | 0.4834 | 73 | 0 | 1.0000 | 0.9000 | 0.8000 | fail |
| sqr | 147 | 0 | 1.0000 | 147 | 213 | 0.4083 | 0.9000 | 0.8000 | fail |
| fccB | 100 | 0 | 1.0000 | 100 | 0 | 1.0000 | 0.9000 | 0.8000 | pass |
| asrB | 39 | 87 | 0.3095 | 39 | 54 | 0.4194 | 0.9000 | 0.8000 | fail |
| phsA | 23 | 0 | 1.0000 | 20 | 48 | 0.2941 | 0.9000 | 0.8000 | fail |

Abundance: median |log2 error| 0.036 over 75 carrier genome x gene pairs (max 0.32); log-log slope 0.859 (range [0.9, 1.1]; 0.804 by the rule before 2026-12-24, 0.5 on counted only); Spearman 0.593 (min 0.95)

Fold-back rule (R37): 18 regions left uncounted as fold-back; 0 of the reads lost a true copy by it

Open item 2: D. radiodurans not in this mock

Counted calls on reads that align to no reference (not scored): none
