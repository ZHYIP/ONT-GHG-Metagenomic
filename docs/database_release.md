# Releasing the curated database

## Decision

We share **our corrections and a script, not the sequences**. Neither source database carries a licence, so nobody but its authors
may pass on a copy, changed or not. The script downloads both databases from their authors and gives, byte for byte, the database
behind our benchmarks.

| Source | Where we looked for a licence (2026-12-24) | Found |
| --- | --- | --- |
| NCycDB, [qichao1984/NCyc](https://github.com/qichao1984/NCyc), commit 4ee9aad (2020-12-30) | list of all 8 files, README, profiler script | none. The README says the sequences come from UniProt, KEGG, COG, eggNOG and SEED |
| NCycDB paper, [10.1093/bioinformatics/bty741](https://doi.org/10.1093/bioinformatics/bty741) | Europe PMC record | not open access, no licence; the abstract gives the GitHub address for the files, no terms |
| MCycDB, [qichao1984/MCycDB](https://github.com/qichao1984/MCycDB), commit ceba218 (2026-01-12) | list of all 10 files, README, both profiler scripts | none |
| MCycDB paper, [10.1111/1755-0998.13589](https://doi.org/10.1111/1755-0998.13589) | Europe PMC record | not open access, no licence |

GitHub's own guide says of a repository without a licence: "you have no permission from the creators of the software to use, modify,
or share the software" (choosealicense.com, page "No License"). Not checked: the full text of both papers, and the terms of the five
source databases. What would change the decision: a licence file in both repositories. The owner of this repository can ask for one
with an issue there.

## What a release holds

| File | Content |
| --- | --- |
| `assets/ghg_db_relabel.tsv` | our corrections: entry id, action, reason |
| `assets/ghg_gene_lengths.tsv`, `assets/ghg_gene_aliases.tsv` | gene lengths and names used for counting |
| `assets/ghg_db_sources.md5` | checksums of the 8 downloads and of the 2 files built from them |
| `scripts/build_curated_db.sh` | downloads, checks, joins, corrects |
| `docs/database_release.md`, `LICENSE` | this page; MIT, for our files only |

```bash
git archive --format=zip -o ghg-marker-db-1.0.zip HEAD assets/ghg_db_relabel.tsv assets/ghg_gene_lengths.tsv \
    assets/ghg_gene_aliases.tsv assets/ghg_db_sources.md5 scripts/build_curated_db.sh docs/database_release.md LICENSE
```

Zenodo → New upload → this zip, type Dataset, version `1.0`, licence MIT, related identifier: the DOI of the pipeline release. Later
versions: "New version" on the same record, so that one DOI stands for all of them.

## Build it

```bash
scripts/build_curated_db.sh /data/db/ghg
```

178 MB to download, 730 MB of disk (550 MB once `sources/` is deleted), under a minute on a fast connection (18 s here). It stops if
any checksum differs. Give `NCyc_MCyc_combined.faa` to `--ghg_fasta` and `NCyc_MCyc_id2gene.map` to `--ghg_id2gene`; the pipeline
applies the corrections itself (`--ghg_relabel`).

For other programs use `NCyc_MCyc_id2gene.curated.map` (id, gene, rule). Hits to an entry with the rule `drop` are ignored; an entry
with `min_aa:<N>` counts only on hits of at least N aligned amino acids; an entry that is not in the map is a decoy: it takes reads
away from the targets and counts for nothing. Dropped entries stay in the FASTA on purpose. Taking them out would change the search,
and the benchmark results belong to this exact FASTA.

## Versions

`MAJOR.MINOR`, separate from the pipeline version.

- MAJOR: another release of NCycDB or MCycDB, or a new rule in `validation/scripts/audit_ghg_db.py`.
- MINOR: single entries corrected under the same rules.

`1.0` is NCyc_100 (file of 2020-12-30) + MCycDB_2021 with the table of 2026-12-23. Results made with different MAJOR versions should
not be compared.
