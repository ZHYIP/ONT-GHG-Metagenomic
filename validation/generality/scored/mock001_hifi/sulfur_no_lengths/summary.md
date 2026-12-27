# Mock community summary

Chemistry: median identity of aligned reads 0.9996 (R10-class)

| gene | tp | fp | precision | tp_lod | fn_lod | recall | precision_min | recall_min | verdict |
|---|---|---|---|---|---|---|---|---|---|
| dsrA | 251 | 570 | 0.3057 | 247 | 0 | 1.0000 | 0.9000 | 0.8000 | fail |
| dsrB | 279 | 17 | 0.9426 | 273 | 0 | 1.0000 | 0.9000 | 0.8000 | pass |
| aprA | 238 | 207 | 0.5348 | 234 | 65 | 0.7826 | 0.9000 | 0.8000 | fail |
| aprB | 243 | 37 | 0.8679 | 238 | 17 | 0.9333 | 0.9000 | 0.8000 | fail |
| sat | 259 | 2694 | 0.0877 | 254 | 20 | 0.9270 | 0.9000 | 0.8000 | fail |
| soxB | 130 | 433 | 0.2309 | 127 | 0 | 1.0000 | 0.9000 | 0.8000 | fail |
| sqr | 290 | 55 | 0.8406 | 288 | 358 | 0.4458 | 0.9000 | 0.8000 | fail |
| fccB | 238 | 215 | 0.5254 | 236 | 0 | 1.0000 | 0.9000 | 0.8000 | fail |
| asrB | 37 | 205 | 0.1529 | 37 | 163 | 0.1850 | 0.9000 | 0.8000 | fail |
| phsA | 80 | 0 | 1.0000 | 80 | 148 | 0.3509 | 0.9000 | 0.8000 | fail |

Abundance: median |log2 error| 0.126 over 79 carrier genome x gene pairs (max 0.32); log-log slope 1.103 (range [0.9, 1.1]; 1.071 by the rule before 2026-12-24, 0.5 on counted only); Spearman 0.701 (min 0.95)

Fold-back rule (R37): 37 regions left uncounted as fold-back; 0 of the reads lost a true copy by it

Open item 2: D. radiodurans not in this mock

Counted calls on reads that align to no reference (not scored): aprA 4, asrB 2, dsrA 6, dsrB 7, fccB 3, sat 37, soxB 2, sqr 3
