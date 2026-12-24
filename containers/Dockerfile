# Tools image for the processes of main.nf that need several tools at once (list: containers/README.md).
# Build and use it on this machine, no registry needed (run from the repository root):
#   docker build -t ghcr.io/zhyip/ont-ghg-meta-tools:1.0.0 containers
# Change the tag here, in main.nf and in containers/README.md whenever environment.yml changes.
FROM mambaorg/micromamba:2.6.2-debian12-slim@sha256:32d237279e0c80a1749e18663269d35acd1c302d7e8da479f0fbed0bed90c552
LABEL org.opencontainers.image.source="https://github.com/ZHYIP/ONT-GHG-Metagenomic"
LABEL org.opencontainers.image.licenses="MIT"
USER root
COPY environment.yml /tmp/environment.yml
RUN micromamba install -y -n base -f /tmp/environment.yml \
    && micromamba clean -a -y \
    && rm /tmp/environment.yml
ENV PATH=/opt/conda/bin:$PATH
# fail the build, not the user's run, if a tool does not start
RUN chopper --version && seqkit version && pigz --version && minimap2 --version && samtools --version \
    && galah --version && skani --version && prodigal -v && coverm --version && ps --version \
    && python3 -c "import mappy, numpy, pandas, yaml"
ENTRYPOINT []
CMD ["/bin/bash"]
