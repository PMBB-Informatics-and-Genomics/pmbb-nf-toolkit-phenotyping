# Build context is docker/ only. Never COPY pipeline code here: Nextflow stages bin/ itself.
FROM mambaorg/micromamba:1.5.10
COPY --chown=$MAMBA_USER:$MAMBA_USER environment.yml /tmp/environment.yml
RUN micromamba install -y -n base -f /tmp/environment.yml && micromamba clean -afy
# Put the env on PATH in the image itself. Docker activates it through the micromamba
# entrypoint, but Singularity/Apptainer (`singularity exec`) skips the entrypoint, so without
# this Nextflow tasks find neither `python` nor `ps` (which Nextflow needs for task metrics).
ENV PATH=/opt/conda/bin:$PATH
# Smoke test: every import the bin/ scripts need
RUN micromamba run -n base python -c "import pandas, numpy, yaml, scipy, data_profiling; print('ok')"
# Same tools without micromamba activation (exec form skips the activating SHELL), as Singularity runs them
RUN ["/bin/sh", "-c", "command -v python ps && python -c 'import pandas, yaml'"]
