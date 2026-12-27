# Mock community summary

Chemistry: median identity of aligned reads 0.9996 (R10-class)

| gene | tp | fp | precision | tp_lod | fn_lod | recall | precision_min | recall_min | verdict |
|---|---|---|---|---|---|---|---|---|---|
| dsrA | 105 | 160 | 0.3962 | 103 | 144 | 0.4170 | 0.9000 | 0.8000 | fail |
| dsrB | 37 | 95 | 0.2803 | 36 | 237 | 0.1319 | 0.9000 | 0.8000 | fail |
| aprA | 129 | 349 | 0.2699 | 126 | 173 | 0.4214 | 0.9000 | 0.8000 | fail |
| aprB | 6 | 5 | 0.5455 | 5 | 250 | 0.0196 | 0.9000 | 0.8000 | fail |
| sat | 197 | 986 | 0.1665 | 192 | 82 | 0.7007 | 0.9000 | 0.8000 | fail |
| soxB | 121 | 689 | 0.1494 | 119 | 8 | 0.9370 | 0.9000 | 0.8000 | fail |
| sqr | 289 | 32 | 0.9003 | 287 | 359 | 0.4443 | 0.9000 | 0.8000 | fail |
| fccB | 214 | 61 | 0.7782 | 213 | 23 | 0.9025 | 0.9000 | 0.8000 | fail |
| asrB | 3 | 191 | 0.0155 | 3 | 197 | 0.0150 | 0.9000 | 0.8000 | fail |
| phsA | 98 | 183 | 0.3488 | 97 | 131 | 0.4254 | 0.9000 | 0.8000 | fail |

Abundance: median |log2 error| 1.054 over 79 carrier genome x gene pairs (max 0.32); log-log slope 0.757 (range [0.9, 1.1]; 0.735 by the rule before 2026-12-24, 0.5 on counted only); Spearman 0.447 (min 0.95)

Fold-back rule (R37): 0 regions left uncounted as fold-back; 0 of the reads lost a true copy by it

Open item 2: D. radiodurans not in this mock

Counted calls on reads that align to no reference (not scored): asrB 2, dsrA 2, dsrB 1, phsA 2, sat 13, soxB 3, sqr 3
