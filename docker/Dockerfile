# Build context is docker/ only. Never COPY pipeline code here: Nextflow stages bin/ itself.
FROM mambaorg/micromamba:1.5.10
COPY --chown=$MAMBA_USER:$MAMBA_USER environment.yml /tmp/environment.yml
RUN micromamba install -y -n base -f /tmp/environment.yml && micromamba clean -afy
# Smoke test: every import the bin/ scripts need
RUN micromamba run -n base python -c "import pandas, numpy, yaml, scipy, data_profiling; print('ok')"
