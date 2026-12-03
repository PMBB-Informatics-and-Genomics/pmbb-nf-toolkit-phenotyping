# Tests

| Layer | Command | Runs in CI |
|---|---|---|
| Unit tests for `bin/` (pytest, 428 tests) | `python -m pytest` | every PR (`pytest: true`) |
| Pipeline test, `core` tag | `nf-test test --tag core` | every PR |
| Pipeline test, EDA + filter (untagged = extended) | `nf-test test` | by hand / `extended-tests` label |
| Stub run | `nextflow run . -profile test -stub-run --outdir /tmp/stub` | every PR |

## Test data feasibility (OVERHAUL_PLAN §7a)

| Item | Value |
|---|---|
| Dataset | `SYN_EHR_PHENOTYPING` in the toolkit test-data inventory: `tests/data/ehr/` (pipeline fixture: P001–P005 person, ICD, labs, vitals, covariate tables + biobank YAML) and `tests/data/input_long_format.tsv` (unit tests, P001–P020) |
| Source and licence | Hand-written synthetic data, no real or PMBB-derived values (confirmed by the pipeline owner, 2026-12-03). MIT, like the repo |
| Size | about 70 KB |
| CI runtime | `core` nf-test about 15 s; extended about 35 s; pytest about 4 s (local, Docker) |
| §7a option used | Synthetic, in the pipeline repo (used by this pipeline only, far under 50 MB) |

`tests/data/ehr/filter/` holds frozen outputs of the EDA + filter run (see `tests/data/README.txt` for the command). The extended nf-test compares the run against them; regenerate them when GATHER or EDA output formats change.
