# Mock community summary

Chemistry: median identity of aligned reads 0.9996 (R10-class)

| gene | tp | fp | precision | tp_lod | fn_lod | recall | precision_min | recall_min | verdict |
|---|---|---|---|---|---|---|---|---|---|
| dsrA | 251 | 37 | 0.8715 | 247 | 0 | 1.0000 | 0.9000 | 0.8000 | fail |
| dsrB | 279 | 2 | 0.9929 | 273 | 0 | 1.0000 | 0.9000 | 0.8000 | pass |
| aprA | 235 | 27 | 0.8969 | 231 | 68 | 0.7726 | 0.9000 | 0.8000 | fail |
| aprB | 122 | 35 | 0.7771 | 118 | 137 | 0.4627 | 0.9000 | 0.8000 | fail |
| sat | 259 | 0 | 1.0000 | 254 | 20 | 0.9270 | 0.9000 | 0.8000 | pass |
| soxB | 130 | 388 | 0.2510 | 127 | 0 | 1.0000 | 0.9000 | 0.8000 | fail |
| sqr | 290 | 0 | 1.0000 | 288 | 358 | 0.4458 | 0.9000 | 0.8000 | fail |
| fccB | 238 | 0 | 1.0000 | 236 | 0 | 1.0000 | 0.9000 | 0.8000 | pass |
| asrB | 37 | 204 | 0.1535 | 37 | 163 | 0.1850 | 0.9000 | 0.8000 | fail |
| phsA | 80 | 0 | 1.0000 | 80 | 148 | 0.3509 | 0.9000 | 0.8000 | fail |

Abundance: median |log2 error| 0.021 over 79 carrier genome x gene pairs (max 0.32); log-log slope 1.096 (range [0.9, 1.1]; 1.066 by the rule before 2026-12-24, 0.5 on counted only); Spearman 0.664 (min 0.95)

Fold-back rule (R37): 1 regions left uncounted as fold-back; 0 of the reads lost a true copy by it

Open item 2: D. radiodurans not in this mock

Counted calls on reads that align to no reference (not scored): sat 1, soxB 2, sqr 2
