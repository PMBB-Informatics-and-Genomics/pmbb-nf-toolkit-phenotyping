# Build context is docker/ only. Never COPY pipeline code here: Nextflow stages bin/ itself.
FROM mambaorg/micromamba:1.5.10
COPY --chown=$MAMBA_USER:$MAMBA_USER environment.yml /tmp/environment.yml
RUN micromamba install -y -n base -f /tmp/environment.yml && micromamba clean -afy
# Put the env on PATH in the image itself. Docker activates it through the micromamba
# entrypoint, but Singularity/Apptainer (`singularity exec`) skips the entrypoint, so without
# this Nextflow tasks find neither `python` nor `ps` (which Nextflow needs for task metrics).
ENV PATH=/opt/conda/bin:$PATH
# Smoke test, last. Exec form skips micromamba's activating SHELL, so this runs the way
# Singularity does; the shared CI runs it again without the entrypoint, as a non-root user.
COPY smoke.sh /usr/local/bin/nftk-smoke
RUN ["/bin/sh", "/usr/local/bin/nftk-smoke"]
