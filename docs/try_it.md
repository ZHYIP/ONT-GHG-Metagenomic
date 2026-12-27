# Try it on your own sample

For someone who has one nanopore metagenome and has never seen this repository. You get the marker genes of methane and nitrous
oxide cycling in your reads. Nothing is uploaded: everything runs on your machine.

You need Linux or Windows with WSL2, Java 17 or newer, Git, Python 3, [Nextflow](https://www.nextflow.io) 24.04 or newer, and
Docker, Singularity or Apptainer. Replace `docker` below by `singularity` or `apptainer` if you use those (without Docker see
[containers/README.md](../containers/README.md)). `conda` works too, but is slower to set up.

| | Test data | One sample of about 5 Gb |
| --- | --- | --- |
| CPUs | 2 | 4 or more |
| RAM | 6 GB | 16 GB (the search itself used 6.3 GB) |
| Disk | 4 GB for the tool images | 4 times your FASTQ.gz, and 2 GB for the database |
| Time | minutes, plus the download of the images | about 2 h 15 min on 4 CPUs for the search, plus filtering |

The search numbers are measured (4.88 Gb of clean reads, [validation_status.md](validation_status.md) section 4). The disk is an
estimate: the pipeline keeps the filtered reads once and the clean reads twice, next to your own file.

## 1. Install and test

```bash
git clone https://github.com/ZHYIP/ONT-GHG-Metagenomic
cd ONT-GHG-Metagenomic
docker build -t ghcr.io/zhyip/ont-ghg-meta-tools:1.0.0 containers    # only until this image is published
nextflow run . -profile test,docker --outdir out_test
cat out_test/ghg/ghg_reads_counts.tsv
```

The last command must print exactly this:

```
gene	S1	S2
mcrA	5	2
nirK	1	5
nirS_unresolved	0	1
nosZ	1	2
```

The test runs every step on made-up reads and genomes with known answers. It shows that your installation works. It does not show
how well the method works on real samples: that is in [validation_status.md](validation_status.md).

## 2. Get the database

```bash
scripts/build_curated_db.sh db
```

178 MB to download. It checks every file and stops if one is not the expected one.

## 3. Run your sample

One FASTQ per sample; join the files of a run first with `cat *.fastq.gz > my_sample.fastq.gz`. Write `my_samples.csv`:

```
sample,group,fastq,host
my_sample,0,/full/path/to/my_sample.fastq.gz,none
```

`none` is right for soil, sediment and water. For manure or human samples name a genome, see [usage.md](usage.md) section 2. Write
`my.config` with what your computer can give, a little less memory than it has:

```
process.resourceLimits = [cpus: 4, memory: 14.GB, time: 72.h]
```

```bash
nextflow run . -profile docker -c my.config --stage all --input my_samples.csv \
    --ghg_fasta db/NCyc_MCyc_combined.faa --ghg_id2gene db/NCyc_MCyc_id2gene.map \
    --ghg_diamond_block 0.5 --outdir out_mine
```

If it stops, fix the cause and add `-resume` to the same command: finished steps are not repeated.

## 4. Read the result

- `out_mine/ghg/report.html`: open it in a browser. Start here.
- `out_mine/preprocess/read_retention.tsv`: how many reads and bases passed. If most are lost at `qc_pass`, look at your read
  quality and length first: reads under 1 kb or under Q10 are removed.
- `out_mine/ghg/ghg_reads_per_Gb.tsv`: gene copies per Gb of clean reads. Compare samples with this table, not with the counts.
  A gene with 1 or 2 copies in `ghg_reads_counts.tsv` may be there or not: that few can be chance.
- `out_mine/ghg/ghg_reads_indices.tsv`: the balance of methane and nitrous oxide genes. What the numbers can and cannot mean:
  [usage.md](usage.md) section 6.

Genes are potential, not activity or emission.

## 5. Tell us how it went

Open a [run report](https://github.com/ZHYIP/ONT-GHG-Metagenomic/issues/new?template=run_report.yml), also when all went well. It
asks for `out_mine/pipeline_info/run_info_all.txt` and the read numbers. Issues are public: do not paste sequences, sample names,
places or results that you have not published.
