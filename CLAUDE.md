# pmbb-nf-toolkit-phenotyping

## Contract
- Every process: one resource label (process_single|low|medium|high|long|high_memory) and a `stub:` block.
- Params: every param is in nextflow_schema.json with type + description. Output directory is `outdir`.
- No absolute paths, queue names, hostnames or PMBB identifiers. Site config lives in pmbb-nf-toolkit-site.
- Docker build context is docker/ only. Never COPY pipeline code into the image.
- manifest.version and process.container carry `// x-release-please-version`. Never edit versions by hand.

## Commands
- Stub: `nextflow run . -profile test -stub-run --outdir /tmp/stub`
- Tests: `nf-test test --tag core` (all: `nf-test test`)
- README tables: `python3 <actions>/actions/readme-tables/schema_to_md.py`
- Scrub: `pre-commit run --all-files`

## PRs
- Title is a Conventional Commit; use `!` for anything VERSIONING.md calls MAJOR.
- Update README prose in the same PR as behaviour/param changes.

## Pipeline notes
- Phenotype settings live in the biobank YAML (`--biobank_config`), not in params. `RESOLVE_CONFIG` writes one JSON per phenotype; downstream steps read those.
- Scripts read input tables by the absolute paths in the resolved JSONs. Any file a script opens this way must also be a declared process input (see `with_data_files` in `main.nf` and EDA_STATS's `covariates_file`), or container engines won't mount it.
- GATHER inputs are sorted by file name so the wide table's column order is stable; keep channels feeding snapshot-tested outputs sorted.
- `tests/data/ehr/filter/` holds frozen outputs checked by the extended nf-test. Regenerate them (command in `tests/data/README.txt`) when GATHER or EDA output formats change.
- Known gaps before v1.0.0 (I/O standard v0): the wide table's ID column is `sample_ID` (standard: `sample_id`); integer-coded columns are written as floats (`1.0`); no `manifest.json` is written. Each fix is a breaking output change; do them in 0.x.
