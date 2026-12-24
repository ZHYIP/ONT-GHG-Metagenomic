# Mock community summary

Chemistry: median identity of aligned reads 0.9587 (below R10-class: not evidence for the R10.4.1 claim)

| gene | tp | fp | precision | tp_lod | fn_lod | recall | precision_min | recall_min | verdict |
|---|---|---|---|---|---|---|---|---|---|
| mcrA | 0 | 0 | nan | 0 | 0 | nan | 0.9800 | 0.9000 | no_data |
| pmoA | 0 | 0 | nan | 0 | 0 | nan | 0.9500 | 0.8500 | no_data |
| amoA | 0 | 0 | nan | 0 | 0 | nan | 0.9500 | 0.8500 | no_data |
| nirK | 134 | 0 | 1.0000 | 134 | 233 | 0.3651 | 0.9000 | 0.8500 | fail |
| nirS | 48 | 33 | 0.5926 | 48 | 0 | 1.0000 | 0.9500 | 0.9000 | fail |
| norB | 217 | 8 | 0.9644 | 217 | 1 | 0.9954 | 0.9000 | 0.8500 | pass |
| nosZ | 50 | 0 | 1.0000 | 50 | 0 | 1.0000 | 0.9500 | 0.8000 | pass |

Abundance: median |log2 error| 0.092 over 10 carrier genome x gene pairs (max 0.32); log-log slope -1.722 (range [0.9, 1.1]); Spearman 0.146 (min 0.95)

Fold-back rule (R37): 37 regions left uncounted as fold-back; 0 of the reads lost a true copy by it

Open item 2: D. radiodurans coverage 27.9x; 0 counted nirK calls on its reads, 0 true nirK copies on them

Counted calls on reads that align to no reference (not scored): none
