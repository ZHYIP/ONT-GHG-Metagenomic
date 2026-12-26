# Parameters

Made from `nextflow_schema.json` by `scripts/parameters_md.py`; do not edit by hand. Give a parameter as
`--name value`. `${projectDir}` is the folder of the pipeline.

## General

| Parameter | Type | Default | Description |
| --- | --- | --- | --- |
| `--stage` | string | `preprocess` | Part of the pipeline to run. 'all' is preprocess, then ghg. One of: `validate`, `preprocess`, `ghg`, `all`. |
| `--input` | string | not set | Samplesheet: sample,group,fastq,host (all, validate, preprocess) or the mag_samplesheet.csv that preprocess wrote (ghg). **Required.** |
| `--outdir` | string | `results` | Folder for the results. |
| `--help` | boolean | `false` | Show the help text and stop. |

## Read filtering and host removal

| Parameter | Type | Default | Description |
| --- | --- | --- | --- |
| `--hosts` | string | `${projectDir}/config/hosts.csv` | Table host,fasta: key used in the samplesheet, genome FASTA or minimap2 .mmi index. |
| `--default_host` | string | `none` | Host of samples without one in the samplesheet; 'none' skips host removal. |
| `--min_q` | integer | `10` | Lowest mean read quality kept (chopper). |
| `--min_len` | integer | `1000` | Shortest read kept, in bases (chopper). Below about 1 kb a read cannot span half of a 1.7 kb gene. |
| `--headcrop` | integer | `0` | Bases cut from the start of every read (chopper). |
| `--ont_platform` | string | `OXFORD_NANOPORE_HQ` | Read type: OXFORD_NANOPORE_HQ for R10.4.1 with sup basecalling, OXFORD_NANOPORE for R9, PACBIO_HIFI for PacBio HiFi reads. Sets the platform in the nf-core samplesheets and the host mapping preset. One of: `OXFORD_NANOPORE_HQ`, `OXFORD_NANOPORE`, `PACBIO_HIFI`. |

## Marker genes in reads

| Parameter | Type | Default | Description |
| --- | --- | --- | --- |
| `--read_stats` | string | not set | read_retention.tsv from preprocess. Required for --stage ghg. |
| `--ghg_fasta` | string | not set | NCycDB + MCycDB proteins, from scripts/build_curated_db.sh. This or --ghg_dmnd is required for ghg and all. |
| `--ghg_dmnd` | string | not set | DIAMOND database built before from the same FASTA; used instead of --ghg_fasta. |
| `--ghg_id2gene` | string | not set | Table entry id, gene, from scripts/build_curated_db.sh. Required for ghg and all. |
| `--ghg_evalue` | number | `1e-10` | Highest e-value of a DIAMOND hit. |
| `--ghg_min_id` | number | `50` | Lowest amino acid identity of a hit, in %. |
| `--ghg_min_scov` | number | `50` | Lowest part of the reference protein that a hit covers, in %. |
| `--ghg_diamond_block` | number | `2.0` | DIAMOND block size, in billions of letters. The default ran out of 15 GB on 5 Gb of reads; use 0.5 below about 32 GB. |
| `--ghg_diamond_chunks` | integer | `4` | DIAMOND index chunks; more need less memory. |
| `--ghg_max_overlap` | number | `0.5` | Hits that overlap by more than this fraction on a read are one gene copy. |
| `--ghg_foldback_sample` | integer | `20000` | Reads per sample tested for bases that were read twice (fold-back reads). Their share leaves the per-Gb denominator. 0 keeps all bases. |
| `--ghg_gene_lengths` | string | `${projectDir}/assets/ghg_gene_lengths.tsv` | Usual length of each gene, in amino acids. |
| `--ghg_min_gene_frac` | number | `0.5` | A region counts as a gene copy if it covers at least this fraction of the usual length. |
| `--ghg_aliases` | string | `${projectDir}/assets/ghg_gene_aliases.tsv` | Database gene names that mean the same gene. |
| `--ghg_relabel` | string | `${projectDir}/assets/ghg_db_relabel.tsv` | Corrections to the database labels. Valid for NCyc_100 + MCycDB_2021 only. |
| `--ghg_guild_refs` | string | `${projectDir}/assets/ghg_guild_refs.tsv` | Reference proteins of the guild call: which are methanogen, ANME, alkane oxidiser (mcrA), clade I, clade II, haloarchaea (nosZ). |
| `--ghg_guild_fasta` | string | `${projectDir}/assets/ghg_guild_refs.faa` | Sequences of those reference proteins. |
| `--ghg_guilds` | string | `methanogen,anme,clade_I,clade_II` | Guilds that are named in the output, comma-separated: those that passed their validation. alkane_oxidiser and haloarchaea exist too, untested; such a copy is unresolved. |
| `--ghg_guild_margin` | number | `0.19` | A guild is named when the next best one scores at least this fraction lower; otherwise the copy is unresolved. |

## Marker genes in genomes (MAGs)

| Parameter | Type | Default | Description |
| --- | --- | --- | --- |
| `--bins` | string | not set | Quoted pattern of the bins, for example 'mag/GenomeBinning/*/*.fa.gz'. Turns the MAG part on. |
| `--checkm2_report` | string | not set | CheckM2 quality report of these bins. Required with --bins. |
| `--gtdbtk_summary` | string | not set | GTDB-Tk summary table, or two separated by a comma (bac120,ar53). |
| `--kofam_profiles` | string | not set | The KOfam folder 'profiles'. Required with --bins. |
| `--kofam_ko_list` | string | not set | The KOfam file 'ko_list', unpacked. Required with --bins. |
| `--ghg_kos` | string | `${projectDir}/assets/ghg_kos.tsv` | KEGG orthologs searched, with their genes. |
| `--lineage_roles` | string | `${projectDir}/assets/lineage_roles.tsv` | Rules that turn genes and taxonomy into a role. |
| `--min_completeness` | number | `50` | Lowest completeness of a bin, in % (CheckM2). |
| `--max_contamination` | number | `10` | Highest contamination of a bin, in % (CheckM2). |
| `--derep_ani` | number | `95` | Bins at least this similar are one genome, average nucleotide identity in % (galah). |

## Genes against environment data

| Parameter | Type | Default | Description |
| --- | --- | --- | --- |
| `--env_metadata` | string | not set | CSV with sample, environment and measurements. Turns the comparison on. |
| `--env_hypotheses` | string | `${projectDir}/assets/env_hypotheses.tsv` | Expectations written down before looking at results. |
| `--env_criteria` | string | `${projectDir}/validation/acceptance_criteria.yaml` | Thresholds for the verdicts. |
