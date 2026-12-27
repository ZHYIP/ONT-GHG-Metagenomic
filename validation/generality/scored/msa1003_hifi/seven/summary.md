# Mock community summary

Chemistry: median identity of aligned reads 0.9995 (R10-class)

| gene | tp | fp | precision | tp_lod | fn_lod | recall | precision_min | recall_min | verdict |
|---|---|---|---|---|---|---|---|---|---|
| mcrA | 0 | 0 | nan | 0 | 0 | nan | 0.9800 | 0.9000 | no_data |
| pmoA | 0 | 0 | nan | 0 | 0 | nan | 0.9500 | 0.8500 | no_data |
| amoA | 0 | 0 | nan | 0 | 0 | nan | 0.9500 | 0.8500 | no_data |
| nirK | 10 | 0 | 1.0000 | 10 | 40 | 0.2000 | 0.9000 | 0.8500 | fail |
| nirS | 35 | 0 | 1.0000 | 35 | 0 | 1.0000 | 0.9500 | 0.9000 | pass |
| norB | 407 | 0 | 1.0000 | 407 | 0 | 1.0000 | 0.9000 | 0.8500 | pass |
| nosZ | 35 | 0 | 1.0000 | 35 | 1 | 0.9722 | 0.9500 | 0.8000 | pass |

Abundance: median |log2 error| 0.000 over 9 carrier genome x gene pairs (max 0.32); log-log slope 0.854 (range [0.9, 1.1]; 0.814 by the rule before 2026-12-24, 0.5 on counted only); Spearman 0.639 (min 0.95)

Fold-back rule (R37): 0 regions left uncounted as fold-back; 0 of the reads lost a true copy by it

Open item 2: D. radiodurans coverage 0.3x; 0 counted nirK calls on its reads, 0 true nirK copies on them

Counted calls on reads that align to no reference (not scored): none
