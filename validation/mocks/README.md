# Public mock communities: scoring rules fixed before any read is run

Real R10-class reads from commercial mock communities test what the D6331 mock could not: real nirS, cNOR
norB, nosZ and nirK copies, a staggered community for the detection limit and abundance, and the fold-back
rule (R37), which was written from D6331 and the simulated sediment panel and so is not tested by them.

| Mock | Run (ENA) | Why |
| --- | --- | --- |
| ZymoBIOMICS HMW DNA Standard D6322 | SRR24893244 (PRJNA934154, GridION, study titled R10.4.1, 5 kHz, sup; 16.3 Gb) | *P. aeruginosa* at 14% of DNA |
| ATCC MSA-1002, 20 strains even | SRR25508146 (PRJNA1000750, MinION, chemistry not recorded; 16.5 Gb) | Every strain ~40-150x at 5 Gb, incl. *D. radiodurans*, *N. meningitidis*, *P. paraeruginosa* |
| ATCC MSA-1003, 20 strains staggered | SRR25508145 (PRJNA1000750, MinION, chemistry not recorded; 19.6 Gb) | 0.02-18% per strain: detection limit and abundance |

ENA sample records: SRR25508146 = sample `msa2`, "ATCC MSA-1002"; SRR25508145 = sample `msa3`, "ATCC MSA-1003"
(the record calls it an even mix, but MSA-1003 is ATCC's staggered product; the observed coverage in
`genomes.tsv` shows which it is and is reported).

## Order (the commit is the pre-registration)

1. `run_public_mock.sh <mock> <workdir> ...` without `RUN_READS=1`: downloads the references and builds the truth
   gene table. It stops there; no read is downloaded yet.
2. Commit, before any read is run through the pipeline: `refs/refs.tsv` as `validation/mocks/<dir>/refs_<mock>.tsv`,
   `truth/genes.tsv` as `validation/mocks/<dir>/genes_<mock>.tsv`, and `validation/mocks/nirk_unsupported.txt`
   (from `list_unsupported_nirk.py` on the DB audit's work files). Tag the commit `mocks-v1`.
3. `RUN_READS=1 run_public_mock.sh ...`: read download and subsampling, pipeline, truth, scoring, `score/summary.md`.

## Rules (all mocks)

- **Pipeline**: ont-ghg-meta at the `mocks-v1` commit (0.6.1 plus the Unreleased part of `CHANGELOG.md`), defaults, host `none`,
  `--ghg_diamond_block 0.5` (memory only). DB NCyc_100 + MCycDB_2021 with the same md5s as the D6331 run
  (`ghg_markers.dmnd` c895ecfeb382..., `id2gene.map` bc21b34bf064...). Criteria: `acceptance_criteria.yaml`, tag `criteria-v1`.
- **Reads**: the whole ENA run, then a random 5 Gb subsample (`rasusa --bases 5g --seed 1`).
- **Chemistry**: the claim under test is R10.4.1. A mock counts as R10 evidence only if the median identity of
  its aligned reads (primary, MAPQ >= 20) is >= 0.975, or the read headers name an R10.4.1 model. Otherwise its
  results are reported as below R10-class and not used for or against the claim.
- **Truth genes**: pyrodigal on the committed references; KofamScan significant hits (score above the KO's own
  threshold) for K00399 mcrA, K10944 pmoA/amoA, K00368 nirK, K15864 nirS, K04561 norB, K00376 nosZ
  (`annotate_mock_refs.py`). This shares nothing with NCycDB/MCycDB, unlike the D6331 truth.
  No K10944 carrier is expected in these mocks; if one appears, pmoA and amoA are scored as one family.
  Amended 2026-12-23, before any of these mocks was scored: KOfam of 2026-11-30 gives amoA its own KO, K28504, so
  K10944 is pmoA and K28504 is amoA, scored apart. Neither is expected here.
- **Read truth**: the pipeline's clean reads aligned with `minimap2 -c -x map-ont --secondary=no`; primary
  alignments with MAPQ >= 20; a read is true for a gene copy it covers >= 50%, once per read (`make_read_truth.py`).
- **Scoring** (`mock_report.py`, `score_read_level.py`): precision on calls on aligned reads against all truth;
  recall on genomes at >= 3x observed coverage (the criteria's LOD, carrier coverage 3x); each gene against
  `read_level`. A gene with no true copy in the mock is scored for precision only, and every counted call of it
  on an aligned read is a false call. Calls on reads that align to no reference are reported, not scored.
- **Abundance**: per carrier genome x gene above the LOD, counted vs true copies, against the criteria's
  `abundance` block (median |log2 error| <= 0.32; with >= 4 pairs also log-log slope 0.9-1.1 and Spearman >= 0.95).
- **Fold-back rule (R37)**: passes if no read loses a true copy to it.
- **No rescoring**: a false call may be explained by inspecting its locus; it is never rescored, and a failed
  gene is reported as failed. Nothing in the pipeline is changed between the `mocks-v1` tag and these results.

## Amendments of 2026-12-23, before any read of these runs was downloaded

The rules above were written for v0.4.1. Changed since then, with the reason:

- **Pipeline version.** The mocks test the pipeline as it is now, not v0.4.1. It has changed since on evidence from D6331 and
  the simulated panels (tie rule, counting unit, curation of fused entries and NirN); none of it used these mocks.
- **References of the ATCC mixes.** The RefSeq records ATCC lists are for another strain in 6 of 20 cases (AB30, NCIMB 8052,
  KPA171202, PA7, 2.4.1, NCTC 8325), and RefSeq has suppressed two more. A gene of the real strain that is missing from the
  wrong reference would count as a false call. Rule now: the assembly of the ATCC strain itself (its ATCC number, or the
  strain name it is a deposit of). A listed record that is that strain stays; otherwise the newest complete genome, or the
  draft with the highest N50; for the two suppressed records the identical GenBank copy. The `assembly` column of
  `strains.tsv` fixes the choice. It was made before the truth genes were computed.
- **Order of the runner.** Reads are now downloaded after the pre-registration stop, not before it, and checked against ENA's
  md5.
- **The runner was tried out before the tag, not on these mocks.** Download and subsampling ran on DRR270897 (3.4 Mb); pipeline
  and scoring ran on simulated reads of the three nirN bacteria of `docs/validation_status.md`, open item 3.
- **What these mocks cannot show about NirN.** *P. aeruginosa* and *P. paraeruginosa* carry nirN next to nirS, so both read
  sets test that it is not counted. But the NirN decoy is the *P. aeruginosa* PAO1 protein itself, so passing says little about
  NirN of other bacteria.

## Open item 2: the unsupported nirK entries

`nirk_unsupported.txt` lists the nirK-labelled DB entries >= 150 aa with no SwissProt hit (113 at the time of
`docs/validation_status.md`; the committed list is what counts). The runner scores the same DIAMOND hits a
second time with those entries made decoys (`nirk_rule/score/summary.md`). These mocks are genome-disjoint from
the DB curation and scored under rules fixed here, so they are the new panel the open item asks for.
**Adopt the rule** if, over all R10-class mocks together, nirK false calls fall and no KOfam-confirmed nirK copy
above the LOD is lost; otherwise keep the current labels and report both.
