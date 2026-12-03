import os
import sys
import pytest
import pandas as pd

sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'bin'))
from gather import run_gather


def _write_tsv(tmp_path, name, data):
    """data: dict of {col: [values]}"""
    df = pd.DataFrame(data)
    p = tmp_path / name
    df.to_csv(p, sep='\t', index=False)
    return str(p)


def test_wide_format_join(tmp_path):
    bmi = _write_tsv(tmp_path, 'BMI.quant.tsv', {
        'sample_id': ['P001', 'P002'],
        'BMI_mean': [28.4, 31.7],
    })
    sex = _write_tsv(tmp_path, 'SEX.cat.tsv', {
        'sample_id': ['P001', 'P003'],
        'SEX': [0, 1],
    })
    out_prefix = str(tmp_path / 'out')
    run_gather([bmi, sex], out_prefix, fmt='wide')
    df = pd.read_csv(out_prefix + '.wide.tsv', sep='\t')
    assert set(df.columns) == {'sample_id', 'BMI_mean', 'SEX'}
    assert len(df) == 3   # P001, P002, P003 — outer join


def test_wide_missing_filled_with_na(tmp_path):
    bmi = _write_tsv(tmp_path, 'BMI.quant.tsv', {
        'sample_id': ['P001', 'P002'],
        'BMI_mean': [28.4, 31.7],
    })
    sex = _write_tsv(tmp_path, 'SEX.cat.tsv', {
        'sample_id': ['P001'],
        'SEX': [0],
    })
    out_prefix = str(tmp_path / 'out')
    run_gather([bmi, sex], out_prefix, fmt='wide')
    df = pd.read_csv(out_prefix + '.wide.tsv', sep='\t')
    p002_sex = df[df['sample_id'] == 'P002']['SEX'].iloc[0]
    assert pd.isna(p002_sex)


def test_long_format_output(tmp_path):
    bmi = _write_tsv(tmp_path, 'BMI.quant.tsv', {
        'sample_id': ['P001', 'P002'],
        'BMI_mean': [28.4, 31.7],
    })
    out_prefix = str(tmp_path / 'out')
    run_gather([bmi], out_prefix, fmt='long')
    df = pd.read_csv(out_prefix + '.long.tsv', sep='\t')
    assert set(df.columns) == {'sample_id', 'phenotype', 'value'}
    assert set(df['phenotype'].unique()) == {'BMI_mean'}
    assert len(df) == 2


def test_both_formats(tmp_path):
    bmi = _write_tsv(tmp_path, 'BMI.quant.tsv', {
        'sample_id': ['P001'],
        'BMI_mean': [28.4],
    })
    out_prefix = str(tmp_path / 'out')
    run_gather([bmi], out_prefix, fmt='both')
    assert os.path.exists(out_prefix + '.wide.tsv')
    assert os.path.exists(out_prefix + '.long.tsv')


def test_long_format_multi_file_no_cross_nans(tmp_path):
    """Long format should only emit rows where data exists — no NaN cross-product rows."""
    bmi = _write_tsv(tmp_path, 'BMI.quant.tsv', {
        'sample_id': ['P001', 'P002'],
        'BMI_mean': [28.4, 31.7],
    })
    sex = _write_tsv(tmp_path, 'SEX.cat.tsv', {
        'sample_id': ['P001', 'P003'],
        'SEX': [0, 1],
    })
    out_prefix = str(tmp_path / 'out')
    run_gather([bmi, sex], out_prefix, fmt='long')
    df = pd.read_csv(out_prefix + '.long.tsv', sep='\t')
    # P001 has both phenotypes, P002 only BMI_mean, P003 only SEX → 4 rows
    assert len(df) == 4
    assert not df['value'].isna().any(), 'long format should not contain NaN values'


def test_single_file(tmp_path):
    bmi = _write_tsv(tmp_path, 'BMI.quant.tsv', {
        'sample_id': ['P001'],
        'BMI_mean': [28.4],
        'BMI_std': [1.2],
    })
    out_prefix = str(tmp_path / 'out')
    run_gather([bmi], out_prefix, fmt='wide')
    df = pd.read_csv(out_prefix + '.wide.tsv', sep='\t')
    assert 'BMI_mean' in df.columns
    assert 'BMI_std' in df.columns


def test_wide_keeps_integers_and_writes_blank_missing(tmp_path):
    # I/O standard v0: binary columns are 1/0/empty, never 1.0, NA or -9
    a = tmp_path / 'E11.9.diag.tsv'
    a.write_text('sample_id\tE11.9\nP001\t1\nP002\t\n')
    b = tmp_path / 'SEX.cat.tsv'
    b.write_text('sample_id\tSEX\nP001\t0\nP003\t1\n')
    out_prefix = str(tmp_path / 'out')
    run_gather([str(a), str(b)], out_prefix, fmt='wide')
    lines = open(out_prefix + '.wide.tsv').read().splitlines()
    assert lines == ['sample_id\tE11.9\tSEX', 'P001\t1\t0', 'P002\t\t', 'P003\t\t1']
