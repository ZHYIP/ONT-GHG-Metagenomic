# Environment panels: result (scored once on 2026-12-24, pipeline at commit 6948377)

**Manure and wastewater pass. Paddy fails (mcrA, amoA, nirK). Sediment fails (nirK, norB).** 23 of 28 gene checks pass.
Abundance passes only in wastewater as scored, and in all but sediment after a fault in the scoring code was repaired; both are given below.
Rules: `../README.md`, pushed before the first read. Reads and searches were made at ff3b548, before the curation correction, and
scored after it. Nothing was changed because of a score. Tables in the sub-folders are the scripts' own output;
`errors.tsv` lists every false call and every missed copy.

| Environment | Gene | Right / false calls, all reads | Precision (exact 95% CI) | Found / missed, carriers >= 3x | Recall (exact 95% CI) | Recall, all carriers | Needed (P, R) | Verdict |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| manure | mcrA | 29 / 0 | 1.000 (0.881-1.000) | 28 / 0 | 1.000 (0.877-1.000) | 1.000 | 0.98, 0.90 | pass |
| manure | pmoA | 37 / 0 | 1.000 (0.905-1.000) | 28 / 0 | 1.000 (0.877-1.000) | 1.000 | 0.95, 0.85 | pass |
| manure | amoA | 43 / 0 | 1.000 (0.918-1.000) | 33 / 0 | 1.000 (0.894-1.000) | 1.000 | 0.95, 0.85 | pass |
| manure | nirK | 50 / 0 | 1.000 (0.929-1.000) | 44 / 0 | 1.000 (0.920-1.000) | 1.000 | 0.90, 0.85 | pass |
| manure | nirS | 18 / 0 | 1.000 (0.815-1.000) | 16 / 0 | 1.000 (0.794-1.000) | 1.000 | 0.95, 0.90 | pass |
| manure | norB | 36 / 0 | 1.000 (0.903-1.000) | 24 / 0 | 1.000 (0.858-1.000) | 1.000 | 0.90, 0.85 | pass |
| manure | nosZ | 32 / 0 | 1.000 (0.891-1.000) | 29 / 0 | 1.000 (0.881-1.000) | 1.000 | 0.95, 0.80 | pass |
| paddy | mcrA | 20 / 1 | 0.952 (0.762-0.999) | 14 / 0 | 1.000 (0.768-1.000) | 1.000 | 0.98, 0.90 | **fail** |
| paddy | pmoA | 58 / 0 | 1.000 (0.938-1.000) | 52 / 0 | 1.000 (0.932-1.000) | 1.000 | 0.95, 0.85 | pass |
| paddy | amoA | 32 / 2 | 0.941 (0.803-0.993) | 24 / 0 | 1.000 (0.858-1.000) | 1.000 | 0.95, 0.85 | **fail** |
| paddy | nirK | 45 / 26 | 0.634 (0.511-0.745) | 32 / 0 | 1.000 (0.891-1.000) | 0.900 | 0.90, 0.85 | **fail** |
| paddy | nirS | 25 / 0 | 1.000 (0.863-1.000) | 21 / 0 | 1.000 (0.839-1.000) | 1.000 | 0.95, 0.90 | pass |
| paddy | norB | 161 / 1 | 0.994 (0.966-1.000) | 150 / 11 | 0.932 (0.881-0.965) | 0.915 | 0.90, 0.85 | pass |
| paddy | nosZ | 30 / 0 | 1.000 (0.884-1.000) | 28 / 0 | 1.000 (0.877-1.000) | 1.000 | 0.95, 0.80 | pass |
| sediment | mcrA | 50 / 0 | 1.000 (0.929-1.000) | 50 / 0 | 1.000 (0.929-1.000) | 1.000 | 0.98, 0.90 | pass |
| sediment | pmoA | 39 / 0 | 1.000 (0.910-1.000) | 21 / 0 | 1.000 (0.839-1.000) | 1.000 | 0.95, 0.85 | pass |
| sediment | amoA | 27 / 0 | 1.000 (0.872-1.000) | 26 / 0 | 1.000 (0.868-1.000) | 1.000 | 0.95, 0.85 | pass |
| sediment | nirK | 56 / 24 | 0.700 (0.587-0.797) | 50 / 26 | 0.658 (0.540-0.763) | 0.659 | 0.90, 0.85 | **fail** |
| sediment | nirS | 37 / 0 | 1.000 (0.905-1.000) | 31 / 0 | 1.000 (0.888-1.000) | 1.000 | 0.95, 0.90 | pass |
| sediment | norB | 111 / 1 | 0.991 (0.951-1.000) | 104 / 24 | 0.812 (0.734-0.876) | 0.804 | 0.90, 0.85 | **fail** |
| sediment | nosZ | 54 / 0 | 1.000 (0.934-1.000) | 50 / 0 | 1.000 (0.929-1.000) | 1.000 | 0.95, 0.80 | pass |
| wastewater | mcrA | 31 / 0 | 1.000 (0.888-1.000) | 26 / 0 | 1.000 (0.868-1.000) | 0.969 | 0.98, 0.90 | pass |
| wastewater | pmoA | 51 / 1 | 0.981 (0.897-1.000) | 40 / 0 | 1.000 (0.912-1.000) | 1.000 | 0.95, 0.85 | pass |
| wastewater | amoA | 44 / 0 | 1.000 (0.920-1.000) | 40 / 1 | 0.976 (0.871-0.999) | 0.978 | 0.95, 0.85 | pass |
| wastewater | nirK | 28 / 3 | 0.903 (0.742-0.980) | 18 / 2 | 0.900 (0.683-0.988) | 0.933 | 0.90, 0.85 | pass |
| wastewater | nirS | 37 / 0 | 1.000 (0.905-1.000) | 28 / 0 | 1.000 (0.877-1.000) | 0.974 | 0.95, 0.90 | pass |
| wastewater | norB | 49 / 2 | 0.961 (0.865-0.995) | 30 / 1 | 0.968 (0.833-0.999) | 0.980 | 0.90, 0.85 | pass |
| wastewater | nosZ | 40 / 0 | 1.000 (0.912-1.000) | 34 / 0 | 1.000 (0.897-1.000) | 1.000 | 0.95, 0.80 | pass |

The verdicts use the point estimates, as fixed. Many intervals reach below their limit, also for genes that pass: wastewater nirK has a
precision of 0.903 against 0.90 on 31 calls, so one more false call would have failed it. Copies from one genome are not independent, so the real uncertainty is
larger than the intervals say.

**Second look, decides nothing** (no disputed copies, no `kofam_miss` calls): only paddy amoA changes, from 0.941 to 1.000 precision.

**`nirS_unresolved`** (a row of its own, never added to nirS): paddy 18 counted calls, the other three panels 0. None of the 18 lies on a
truth nirS gene. All come from one protein of *Methylobacter arcticus* (526 aa) that KOfam scores 397.4 against a threshold of 421.27.

## Why five checks failed

| Check | Cause, read by read | Pipeline or truth? |
| --- | --- | --- |
| paddy nirK, 26 false | One gene of *Methylobacter arcticus* (NZ_CP159583.1, about 2933830-2935050). Best hit: WP_051604114.1, no source label, relabelled nirK by curation rule F. In the genome the gene is broken into two reading frames (287 and 101 aa); KOfam scores them 141.1 and 96.0 against 187.87. Without the curation these 26 calls do not exist | A broken gene, which the frameshift-aware search joins. Truth follows its rule; whether the organism has a working NirK is not known |
| sediment nirK, 24 false | One protein each of *Nitrosopumilus piranensis* (12), *N. cobalaminigenes* (11) and *N. adriaticus* (1), best hit 408404934 (nirK) at about 58% read identity. KOfam scores these proteins 185.5 to 186.3 against 187.87. The same kind of protein in *N. oxyclinae* scores 190.2 and is truth | Truth's threshold cuts through one protein family. Not decided here which side is right |
| sediment nirK, 26 missed | A second, different protein of *N. cobalaminigenes* (17) and *N. piranensis* (9), KOfam 262.8 and 313.7. The nearest database entry is 39 to 44% identical; the search needs 50% | Pipeline: the database lacks this archaeal nirK |
| sediment norB, 24 missed | 13 *Marinobacter similis*: norB is split into 257 and 188 aa pieces, both truth. In 11 cases one call spans both pieces, in 2 the hit is absent or too short. 7 *Methanoperedens* BLZ2: nearest entries 39% and 51% identical. 4 *Methylomirabilis oxygeniifera*: see "New finding" | *Marinobacter*: truth counts one broken gene twice. The other 11: pipeline |
| paddy amoA, 2 false | *Nitrosotalea devaniterrae* amoA, 100% identical to an amoA entry; KOfam scores it 261.7 against 273.23. Announced in the README before the run | Truth |
| paddy mcrA, 1 false | A real mcrA of *Methanosarcina acetivorans* with 49.8% of the gene on the read; truth needs 50%. With 21 calls a single false one already fails the 0.98 limit | Edge of the counting rule |

No failure is taken back: truth stays KOfam's, and the checks stay failed.

Errors in checks that passed: paddy norB, 15 missed (10 *M. oxygeniifera*, 4 *Methanoperedens*, 1 *M. arcticus*); paddy nirK, 5 missed below 3x (*Nitrososphaera
gargensis*, nearest entries 39 to 50% identical); wastewater nirK, 3 false on a 202 aa *Rhodoferax ferrireducens* protein (best hit 266264.Rmet_4324, no
KOfam hit) and 2 missed of *Propioniciclava* (58 to 61% identical entries: one hit of 650 aa stays under the entry's minimum of 772, one read has no hit to
them); sediment nirK, 3 missed below 3x (2 *N. adriaticus*, 1 *N. oxyclinae*); sediment norB, 3 missed below 3x of *Desulfococcus multivorans*, whose own entry 1121405.dsmv_2519 has no label. The other 5 false calls
(norB 4, pmoA 1) lie on real genes with 31 to 49.9% on the read; in the 2 of *Anaeromyxobacter*, the hit also runs through the neighbouring norC.
The other 4 missed copies (wastewater amoA, mcrA, nirS, norB) have 50.2 to 51.4% of the gene on the read, and their hit is too short or absent.

## New finding: the search can lose one of two similar neighbouring genes

*M. oxygeniifera* has two similar genes 860 bp apart, both norB for KOfam and probably nod (UniProt entries named nod are close seconds). On the 18 reads
that hold both, 22 of 36 copies were counted as norB and 2 were called nod. On the 7 reads that hold one of them, 7 of 7 were counted. For four of the reads the hit table was opened: DIAMOND
reported hits for one locus only, although the database holds the other protein at 100% identity. Test on one of them: the lost gene, cut out and
searched alone, is found at 98.3% over 808 aa. 
**Measured afterwards, outside any score** (DIAMOND 2.1.10, the pipeline's search options; "lost" = no hit over at least half of the copy in the whole read, but a hit when it is searched alone):

- **In the panels: 12 of 1,352 true copies (0.9%).** All 12 are among the 71 copies that share their read with another copy of the same gene, and all are *M. oxygeniifera*.
  None of the 1,281 copies without such a neighbour is lost. The other neighbours on one read (*Methylobacter*, *Marinobacter* norB) lose nothing.
- **It depends on similarity.** 456 test reads, each with two real copies of one gene joined 1 or 5 kb apart, 2% errors. The table counts pairs whose two copies are both found alone.
  Always one copy of the two is lost, never both. The distance makes no difference (37 copies lost at 1 kb, 35 at 5 kb).

| Protein identity of the two copies | below 60% | 60-70% | 70-80% | 80-90% | 90-99% | 99-100% |
| --- | --- | --- | --- | --- | --- | --- |
| Pairs that lose one copy | 0 of 106 | 8 of 108 | 8 of 80 | 22 of 72 | 14 of 56 | 20 of 28 |

- **Cause: DIAMOND keeps one alignment per database entry and read** (`--max-hsps`, default 1). When both copies hit the same entries, one copy can be left with none.
  With `--max-hsps 0` nothing is lost: 0 of 12 in the panel reads, 0 of 72 in the joined ones.
- **Effect on counts**, same reads through the pipeline's counting: joined reads 828 of 912 right by default, 900 with `--max-hsps 0`, no false call in either. Panel reads with
  neighbours 48 and 53 of 73, again no false call (the other recovered copies are called nod). These are only the reads with neighbours: whole samples were not tested, nor was the time.
- **Not known**: how often real samples have two similar copies on one read. The joined reads are made up and say how large the loss is when they do, not how common it is.

The pipeline is unchanged. Using the option would be a change of its own, to be validated on reads other than these panels.

## Abundance

| Panel | Median abs. log2 error (max 0.32) | Spearman (min 0.95) | Slope as scored (0.9 to 1.1) | Verdict as scored | Slope repaired | Verdict repaired |
| --- | --- | --- | --- | --- | --- | --- |
| manure | 0.000 | 1.000 | 0.899 | fail | 1.000 | pass |
| paddy | 0.000 | 0.999 | 0.837 | fail | 0.912 | pass |
| sediment | 0.000 | 0.910 | 0.851 | fail | 0.910 | fail |
| wastewater | 0.000 | 0.996 | 0.915 | pass | 1.020 | pass |

**The fault was found after the scores were seen.** `mock_report.py` added 0.5 to the counted copies but not to the true ones, although its log2 error adds it to both.
With few copies this lowers the slope: in manure every count is right and the slope was still 0.899. The repair adds 0.5 on both sides, which gives exactly 1 when
all counts are right. The rules (`../README.md`) allow a repair of the scoring code when both results are reported. `mock_report.py` now prints both slopes.
The limits, the counts and all gene verdicts are the same. The files in the sub-folders (`verdicts.tsv`) stay as first scored.

- **Public mocks**, recomputed from their `abundance.tsv`: MSA-1002 slope -1.72 becomes -1.74, MSA-1003 0.64 becomes 0.68. Both still fail. D6322 has too few pairs for a slope.
- **The sediment failure is real**: *Marinobacter* norB 7 of 20 and *Methanoperedens* norB 4 of 11.

## Next to other ways of counting

Checks passed out of 28, same reads and truth, recall on all carriers (`benchmark_scores.tsv`):

| Method | Passed |
| --- | --- |
| Pipeline | **23** |
| Pipeline without the fold-back rule | 23 (same scores) |
| Pipeline without the counting unit | 19 |
| Pipeline without the database curation | 17 |
| Pipeline without all three | 14 |
| One call per read from the pipeline's hits | 7 |
| Published NCycDB and MCycDB profilers | 1 |

The profilers use no identity or length filter, and score 0.22 to 0.32 precision for nirS and 0.27 to 0.34 for nirK.  The curation costs one thing here: paddy nirK has precision 1.00 without it and 0.63 with it (recall 0.84 and 0.90).

## What the curation correction did here (second look, changes no verdict)

`curation_before_after.tsv` counts the same hits with the relabel table before the correction (commit ff3b548) and after it (6948377), all reads, all else equal.
Over the four panels, right calls go from 1,221 to 1,270, false calls from 79 to 61 and missed copies from 131 to 82. No gene got worse; 20 of 28 rows are the same.
The gain is norB (42 more found: sediment 28, wastewater 10, paddy 3, manure 1), nirK (7 more found) and 18 false nirS calls in paddy, now `nirS_unresolved`.
The false nirK calls in paddy (26) and sediment (24) were there before, so the correction did not cause those two failures.

## Against the older numbers (`docs/validation_status.md`, sections 2 and 3, "with R31 + R32")

The older sets had other genomes and a truth from the pipeline's own database labels, so this is a comparison of conclusions, not of the same reads.

- **Confirmed**: nirS at 1.00 precision and at least 0.97 recall everywhere, nosZ in paddy and sediment, pmoA in paddy, amoA in manure, sediment and wastewater; low norB recall in sediment (0.76 then, 0.81 now), with
  *Methylomirabilis* and *Desulfococcus* again among the causes; false nirK calls from a 202 aa *Rhodoferax* protein.
- **Not confirmed, now worse**: nirK in paddy (1.00 / 0.97 then, 0.63 / 1.00 now) and in sediment (1.00 / 1.00 then, 0.70 / 0.66 now). amoA in paddy (1.00 then, 0.94 now).
- **Now better**: manure nirK recall (0.67 then) and nosZ precision (0.81 then), both 1.00; paddy norB recall (0.74 then, 0.93 now).

nirK is the weak gene, above all in archaea. The old truth used the pipeline's own labels and so could hardly show it.

## Limits

- Simulated reads of complete genomes; see "What these panels cannot show" in `../README.md`.
- One or two genomes cause most errors of a failed check, so the rates say little about other communities of the same environment.
- The explanations were found after scoring, with KOfam and SwissProt searches of the loci in question. They change no number.
