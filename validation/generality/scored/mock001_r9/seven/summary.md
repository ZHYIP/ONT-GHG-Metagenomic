# Mock community summary

Chemistry: median identity of aligned reads 0.9137 (below R10-class: not evidence for the R10.4.1 claim)

| gene | tp | fp | precision | tp_lod | fn_lod | recall | precision_min | recall_min | verdict |
|---|---|---|---|---|---|---|---|---|---|
| mcrA | 325 | 1 | 0.9969 | 324 | 2 | 0.9939 | 0.9800 | 0.9000 | pass |
| pmoA | 0 | 0 | nan | 0 | 0 | nan | 0.9500 | 0.8500 | no_data |
| amoA | 68 | 1 | 0.9855 | 68 | 1 | 0.9855 | 0.9500 | 0.8500 | pass |
| nirK | 100 | 0 | 1.0000 | 99 | 4 | 0.9612 | 0.9000 | 0.8500 | pass |
| nirS | 52 | 0 | 1.0000 | 51 | 0 | 1.0000 | 0.9500 | 0.9000 | pass |
| norB | 96 | 0 | 1.0000 | 94 | 0 | 1.0000 | 0.9000 | 0.8500 | pass |
| nosZ | 86 | 0 | 1.0000 | 79 | 0 | 1.0000 | 0.9500 | 0.8000 | pass |

Abundance: median |log2 error| 0.000 over 24 carrier genome x gene pairs (max 0.32); log-log slope 1.066 (range [0.9, 1.1]; 1.014 by the rule before 2026-12-24, 0.5 on counted only); Spearman 0.993 (min 0.95)

Fold-back rule (R37): 45 regions left uncounted as fold-back; 0 of the reads lost a true copy by it

Open item 2: D. radiodurans not in this mock

Counted calls on reads that align to no reference (not scored): amoA 3
