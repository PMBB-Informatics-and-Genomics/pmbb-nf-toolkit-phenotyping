# Phenotyping

[![CI](https://github.com/PMBB-Informatics-and-Genomics/pmbb-nf-toolkit-phenotyping/actions/workflows/ci.yml/badge.svg)](https://github.com/PMBB-Informatics-and-Genomics/pmbb-nf-toolkit-phenotyping/actions/workflows/ci.yml)
[![Release](https://img.shields.io/github/v/release/PMBB-Informatics-and-Genomics/pmbb-nf-toolkit-phenotyping)](https://github.com/PMBB-Informatics-and-Genomics/pmbb-nf-toolkit-phenotyping/releases)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25068447.svg)](https://doi.org/10.5281/zenodo.25068447)

## Overview

A Nextflow DSL2 pipeline that turns biobank EHR extracts into analysis-ready phenotype tables. You describe every phenotype and its source table in one biobank YAML. The pipeline resolves that into one config per phenotype, then preprocesses and phenotypes each one in parallel:

- **Quantitative** (labs, vitals): per-sample summary statistics (mean, median, std, first, last, …), outlier handling, scaling, quantile bins.
- **Categorical** (sex, ancestry, cohort): automatic, dictionary, one-hot or binary encoding.
- **Coded** (ICD, phecodes, CPT, …): one binary case column per code, or named case/control phenotypes built from code patterns (`advanced_coded`).

Optional steps join everything into one wide or long table (`--run_gather`), classify risk groups (`--run_risk_classification`), write an EDA/QC report (`--run_eda`) and filter the table from it (`--filter_config`). It works for any biobank whose extracts are tables with a sample ID column. Toolkit category: phenotyping.

## Quick start

```bash
nextflow run PMBB-Informatics-and-Genomics/pmbb-nf-toolkit-phenotyping -r vX.Y.Z -profile docker -params-file params.yaml
```

`params.yaml`:

```yaml
biobank_config: /path/to/my_biobank.yaml
run_gather: true
outdir: results
```

A minimal biobank YAML is in [`examples/basic_config_example.yaml`](examples/basic_config_example.yaml); the full field reference is in [docs/usage.md](docs/usage.md#biobank-config-yaml).

## Installation

- [Nextflow](https://www.nextflow.io/) >= 24.04.3
- Docker or Singularity/Apptainer. The container image is `pennbiobank/phenotyping:<version>`; the version matches the pipeline release tag.

## Inputs

- **Biobank YAML** (`--biobank_config`, required): global settings, per-data-type defaults and one entry per phenotype with its source table (`table`), sample ID column and value column. Relative table paths are resolved against the YAML's own folder. See [docs/usage.md](docs/usage.md#biobank-config-yaml) and the [`examples/`](examples/) folder.
- **Source tables**: tab- or comma-separated files named in the YAML. Read as text; one row per observation (long format) or per sample.
- **Sample list** (`--sample_list`, optional): one sample ID per line. Only these samples are processed, and coded phenotypes use it as the roster, so `missing_as_control` can write `0` for samples with no matching code.
- **Event mask YAML** (`--event_mask_config`, optional): date windows around clinical events (for example pregnancy) whose observations are removed from opted-in phenotypes. See [`community/event_mask.yaml`](community/event_mask.yaml).
- **Filter YAML** (`--filter_config`, optional): column drops and sex/cohort restrictions applied after the EDA report. Start from `{outdir}/eda/filter_suggested.yaml`.

Shared, community-maintained configs (BraVa-style advanced coded phenotypes, sex-specific code lists, EDA defaults) are in [`community/`](community/).

## Parameters

<!-- params:start -->
### Input

The biobank YAML and optional input files.

| Parameter | Type | Default | Required | Description |
|---|---|---|---|---|
| `--biobank_config` | string |  | yes | Biobank YAML: input tables, phenotypes and their settings (see examples/basic_config_example.yaml). |
| `--sample_list` | string |  |  | File with one sample ID per line. Only these samples are processed, and coded phenotypes use it as the roster for missing_as_control. |
| `--event_mask_config` | string |  |  | Event-window masking YAML (see community/event_mask.yaml). Unset = no masking. |

### Optional steps

Steps after the per-phenotype tables. All off by default.

| Parameter | Type | Default | Required | Description |
|---|---|---|---|---|
| `--run_gather` | boolean | `false` |  | Outer-join every per-phenotype table into one phenotype table. |
| `--gather_format` | string | `wide` |  | Layout of the gathered table. |
| `--run_risk_classification` | boolean | `false` |  | Classify samples into risk groups from the gathered wide table. Needs run_gather. |
| `--run_eda` | boolean | `false` |  | EDA / QC report: metrics and flags for every output column, plus profiles for a bounded subset. Settings live in the YAML's eda: block. |
| `--filter_config` | string |  |  | Filter YAML applied to the wide table, e.g. an edited copy of {outdir}/eda/filter_suggested.yaml. Needs run_gather and run_eda. Writes {outdir}/filtered/; raw outputs are never changed. |

### Performance

Parallelism settings.

| Parameter | Type | Default | Required | Description |
|---|---|---|---|---|
| `--coded_chunk_size` | integer | `500` |  | ICD codes per PREPROCESS job for coded phenotypes. 0 = one job per phenotype. |
| `--eda_batch_size` | integer | `200` |  | Result files per EDA_STATS task. |

### Output

Where results go.

| Parameter | Type | Default | Required | Description |
|---|---|---|---|---|
| `--outdir` | string | `results` |  | Output directory. |
<!-- params:end -->

## Outputs

Under `--outdir`:

| Path | When | Contents |
|---|---|---|
| `phenotype_table.wide.tsv` | `--run_gather` | `sample_id` plus every phenotype column, sorted by `sample_id` |
| `phenotype_table.long.tsv` | `--gather_format long\|both` | `sample_id`, `phenotype`, `value` |
| `phenotype_manifest.tsv` | always | one row per output column: `column_name`, `phenotype`, `data_type`, `code`, `warnings` (+ `flags` with `--run_eda`) |
| `phenotypes/` | always | one TSV per phenotype (`*.quant.tsv`, `*.cat.tsv`, `*.diag.tsv`) and per-type reports |
| `long_format/`, `configs/` | always | preprocessed long-format TSVs and the resolved per-phenotype settings |
| `risk_classification/` | `--run_risk_classification` | `risk_matrix.tsv`, `risk_report.txt` |
| `eda/`, `eda_report.zip` | `--run_eda` | QC report, flags, restriction suggestions, `filter_suggested.yaml` |
| `filtered/` | `--filter_config` | filtered wide table and manifest, `filter_log.tsv`, `filter_config_used.yaml` |
| `manifest.json` | every successful run | run manifest: pipeline, version, I/O standard, start time, params, list of output files |
| `pipeline_report.html`, `pipeline_timeline.html` | always | Nextflow execution report and timeline |

The wide tables follow the [phenotype table standard (v0)](https://github.com/PMBB-Informatics-and-Genomics/pmbb-geno-pheno-toolkit/blob/main/standards/v0/phenotype-table.md): `sample_id` first, binary and coded columns as `1`/`0`, missing values as empty cells, rows sorted by `sample_id`. Columns appear in a fixed order (by per-phenotype file name). **Coded columns and `0`:** with `missing_as_control: true` and a `--sample_list` roster, a sample with no matching code gets `0`, meaning "code not recorded", not a clinically confirmed control (the standard asks pipelines to say so). Without `missing_as_control`, those samples are empty. `advanced_coded` phenotypes apply their own control exclusions (`control_exclude`).

`manifest.json` follows [`manifest.schema.json`](https://github.com/PMBB-Informatics-and-Genomics/pmbb-geno-pheno-toolkit/blob/main/standards/v0/manifest.schema.json). It is separate from `phenotype_manifest.tsv`, which indexes every phenotype column. Details for every file: [docs/usage.md](docs/usage.md#outputs).

## Profiles and platforms

- `docker`, `singularity`: run every process in `pennbiobank/phenotyping:<version>`.
- `test`: the small synthetic fixture in `tests/data/ehr` with minimal resources.
- `slurm`, `lsf`: generic executors with no queue or account set. Add your own in a config file passed with `-c`.

Tested on: local Docker (GitHub Actions). PMBB/LPC settings live in the private `pmbb-nf-toolkit-site` repo.

## Testing

```bash
nextflow run . -profile test -stub-run --outdir /tmp/stub     # stub run
nf-test test --tag core                                         # core pipeline test (Docker)
nf-test test                                                    # all tests, incl. EDA + filter
python -m pytest                                                # unit tests for bin/
```

The test data in [`tests/data`](tests/data) is fully synthetic (made-up sample IDs P001–P020; see [`tests/README.md`](tests/README.md)). The extended nf-test checks that the EDA and filter run reproduces the frozen outputs in `tests/data/ehr/filter/`.

## Upgrading

From the legacy `pmbb-nf-toolkit-phenotyping` (versions before v1.0.0, now archived as `pmbb-nf-toolkit-phenotyping-legacy`):

- This repository replaced the legacy one under the same name at v1.0.0. Nextflow keeps the old history in its cache, so run `nextflow drop PMBB-Informatics-and-Genomics/pmbb-nf-toolkit-phenotyping` once before `nextflow run ... -r v1.0.0`.
- Pin a release with `-r vX.Y.Z`. The legacy tags remain in `pmbb-nf-toolkit-phenotyping-legacy`.
- If you ran `nextflow pull` before dropping, the pull fails and leaves merge conflicts in Nextflow's copy; after that every command, `nextflow drop` included, stops with "Project config file is malformed". Delete the copy and run again: `rm -rf ~/.nextflow/assets/PMBB-Informatics-and-Genomics/pmbb-nf-toolkit-phenotyping` (or under `$NXF_HOME/assets/` if you set it).

From the pre-release `pmbb-nf-toolkit-phenotyping-dev` versions:

- `--output_dir` is now `--outdir`. The pipeline stops with an error if `--output_dir` is set.
- `--chunk_size` was removed; it never had an effect.
- The container is `pennbiobank/phenotyping:<version>`; the local `pmbb-phenotyping` image names are gone.
- Columns of `phenotype_table.wide.tsv` now come in a fixed order instead of task-completion order.
- The sample ID column in every output is now `sample_id` (was `sample_ID`), per I/O standard v0. The default ID column of an EDA `covariates_file` is `sample_id` too; set `eda.sample_id_col` if yours differs.
- Binary and coded columns in the wide tables are written as `1`/`0` (were `1.0`/`0.0` when a column had missing values).
- Every successful run writes `manifest.json` to `--outdir`.

If this pipeline was moved to a new repository or reset (a "swap") and you previously pulled it with Nextflow, the cached copy may be stale. Clear it before running again:

```bash
nextflow drop PMBB-Informatics-and-Genomics/pmbb-nf-toolkit-phenotyping
```

## Citation

Until the first major release has a DOI, cite the repository URL and the release tag. See [CITATION.cff](CITATION.cff).

## Changelog

See [CHANGELOG.md](CHANGELOG.md) and the [GitHub releases](https://github.com/PMBB-Informatics-and-Genomics/pmbb-nf-toolkit-phenotyping/releases).
