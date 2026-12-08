#!/bin/sh
# Image smoke test (actions CONVENTIONS.md, Image rule): runs at build time and in CI without
# the entrypoint, as a non-root user, the way Singularity runs tasks.
set -eu
ps --version >/dev/null   # Nextflow task metrics
python --version
python -c "import pandas, numpy, yaml, scipy, data_profiling"   # every import bin/ needs
echo "smoke ok"
