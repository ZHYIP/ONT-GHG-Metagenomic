# Containers

`-profile docker`, `-profile singularity` and `-profile apptainer` use the images below, one per process, named by the
`container` line in `main.nf`. The `conda` lines stay as they were, for `-profile conda`, `mamba` and the `wave_*` profiles.
`tests/test_containers.py` checks that both lines of a process name the same versions and that this table is complete.

| Image | Processes | Digest seen on the registry | Evidence |
| --- | --- | --- | --- |
| `quay.io/biocontainers/minimap2:2.28--h577a1d6_4` | BUILD_HOST_INDEX | `sha256:8310d4996f929c1dbde6d2b17b755d211d6e4493ce6cc3d514842cf8df27af80` | A |
| `quay.io/biocontainers/python:3.11` | VALIDATE_INPUT, GUILD_SEGMENTS, GHG_READ_GUILDS | `sha256:b322907f8e52b2055ccad4e46848d28a4a5631b403116cc80ddf61ec8601e05e` | A, C |
| `quay.io/biocontainers/diamond:2.1.10--h5ca1c30_3` | MAKE_GHG_DB, DIAMOND_READS, DIAMOND_GUILDS | `sha256:c04973fb22eb7faafd09adb9a06b0f6b027fd458038d3c1beece746e3f543f0b` | A |
| `quay.io/biocontainers/gawk:5.3.1` | PREP_KOFAM_SUBSET | `sha256:14649372ffb4ac76e26ac7357262f2cdd3d731ace344118ad0ce79fc49f03a9d` | A, B, C |
| `quay.io/biocontainers/kofamscan:1.3.0--hdfd78af_2` | KOFAMSCAN | `sha256:afc460a9bdbc6dcd00ee37e40f2b6d4f35ac87e2d8e6b93a3353d6e5fa658c66` | A, B |
| `ghcr.io/zhyip/ont-ghg-meta-tools:1.0.0` | QC_FILTER, HOST_REMOVAL, READ_RETENTION, FOLDBACK_READS, GHG_READ_TABLE, ENV_LINK, DEREPLICATE_MAGS, PRODIGAL, COVERM, MAG_GHG_TABLE, GHG_REPORT | `sha256:ce34d2df5dbc75f2f17daaadfd31c5b3230b486a9f1563d75e04075255e3b6d8` | built from [Dockerfile](Dockerfile), published 2026-12-27 |

**Tested with Docker on 2026-12-27.** The five public images were pulled and had the digests of this table, the tools image was
built from the Dockerfile, and `-profile test,docker` ran all 20 processes with the known answers: [first run](https://github.com/ZHYIP/ONT-GHG-Metagenomic/actions/runs/52095701833)
and [the run that published the image](https://github.com/ZHYIP/ONT-GHG-Metagenomic/actions/runs/52098138473).
**Singularity and Apptainer have not been run.**

The lines were written before that (2026-12-23), when quay.io was not reachable from the machine used, from second-hand evidence:
**A** the digest that the [shpc-registry](https://github.com/singularityhub/shpc-registry) bot
recorded from quay.io (commit 0335e57, 2026-12-23), **B** the same tag in a module of
[nf-core/modules](https://github.com/nf-core/modules), whose tests pull it, **C** the tag in the build list of
[multi-package-containers](https://github.com/BioContainers/multi-package-containers) (commit 5d42f62). The build strings are
those that the G4 gate ran with under conda. To check one: `docker pull <image>`, then compare the digest it prints.

## The tools image

No public image holds chopper + seqkit + pigz, minimap2 + samtools + seqkit + pigz, python + pandas + mappy + seqkit,
python + pandas + pyyaml, or galah + skani + python + pandas at our versions (searched in the build list C). One small image
serves them all. Two single tools are in it as well:

- PRODIGAL: no source shows a digest for a prodigal 2.6.3 image.
- COVERM and PRODIGAL: they unpack bins with `gzip -cdf`, which must also pass plain FASTA through. The `gzip` in the
  biocontainers images is BusyBox, and that one stops on a file that is not compressed.

The image is public: Docker fetches it by itself, without a login (654 MB, for Linux on x86-64; Docker then lists it with
2.75 GB). Singularity and Apptainer should do the same. To build it yourself under the same name:

```bash
docker build -t ghcr.io/zhyip/ont-ghg-meta-tools:1.0.0 containers
```

For a cluster without internet: `docker save ghcr.io/zhyip/ont-ghg-meta-tools:1.0.0 -o tools.tar`, copy `tools.tar` to the
cluster, and `apptainer build ghcr.io-zhyip-ont-ghg-meta-tools-1.0.0.img docker-archive://tools.tar` in the folder named by
`NXF_APPTAINER_CACHEDIR` (`NXF_SINGULARITY_CACHEDIR`), where Nextflow looks for it under that name. This way is not tested.

**Publishing (repository owner):** Actions → "Containers" → Run workflow → tick "publish". It builds the image, runs the test
profile with it, and pushes it to GitHub's registry only if the test passes. Then put its digest in the table. The first upload was
public at once; a public package cannot be made private again. **Publish each tag once:** a second upload under the same tag
replaces the image that others already use. When `environment.yml` changes, change the tag.
