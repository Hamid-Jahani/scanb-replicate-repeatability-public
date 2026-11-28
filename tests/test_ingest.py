import gzip
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
import yaml


ROOT = Path(__file__).resolve().parents[1]
CONFIG = yaml.safe_load((ROOT / 'config/analysis.yaml').read_text())


def test_metadata_uses_each_cells_key_and_preserves_colons():
    from scanb.io_geo import read_series_rows

    metadata = read_series_rows([
        ['!Sample_title', 'F1', 'F2'],
        ['!Sample_characteristics_ch1', 'status: 0', 'other: time: 12:00'],
        ['!Sample_characteristics_ch1', 'other: NA', 'status: 1'],
    ])
    assert metadata.loc['F1', 'other'] == 'NA'
    assert metadata.loc['F2', 'other'] == 'time: 12:00'
    assert metadata['status'].tolist() == ['0', '1']


def test_step_tokenization():
    from scanb.pairs import parse_tokens

    assert parse_tokens('l.r.m2.c.lib.g.k.a.t') == [
        ('l', 1), ('r', 1), ('m', 2), ('c', 1), ('lib', 1),
        ('g', 1), ('k', 1), ('a', 1), ('t', 1),
    ]


@pytest.mark.parametrize(('primary', 'replicate', 'kind', 'later'), [
    ('m.c.lib.g', 'm2.c.lib.g', 'new_library', 'replicate'),
    ('m.c.lib.g2', 'm.c.lib.g', 'resequenced', 'primary'),
    ('m2.c.lib.g', 'm.c.lib.g2', 'new_library', 'primary'),
])
def test_pair_kind_and_direction(primary, replicate, kind, later):
    from scanb.pairs import classify_pair

    result = classify_pair('Q1.C1.S1.' + primary, 'Q1.C1.S1.' + replicate)
    assert result == (kind, later, primary.startswith('m2') and replicate.endswith('g2'))


def test_expression_reader_keeps_shared_genes_and_checks_entire_format(tmp_path):
    from scanb.io_geo import read_expression

    path = tmp_path / 'expression.csv.gz'
    with gzip.open(path, 'wt') as handle:
        handle.write(',T1,T2\nZ,3,4\nA,1,2\n')
    matrix, shape = read_expression(path, {'A'})
    assert shape == (2, 2)
    assert matrix.index.tolist() == ['A']
    assert matrix.to_numpy().dtype == np.float32
    with gzip.open(path, 'at') as handle:
        handle.write('Z,3,4\n')
    with pytest.raises(ValueError, match='duplicate gene'):
        read_expression(path, {'A'})


@pytest.fixture(scope='module')
def cohort_metadata():
    from scanb.io_geo import load_metadata

    return load_metadata(ROOT, CONFIG)


def test_development_labels(cohort_metadata):
    from scanb.labels import development_labels

    development, _ = cohort_metadata
    assert development.shape == (405, 40)
    expected = {
        'er consensus': {'0': 82, '1': 8, '2': 11, '3': 304},
        'pgr consensus': {'0': 117, '1': 21, '2': 83, '3': 184},
        'her2 consensus': {'0': 319, '1': 86},
        'nhg consensus': {'1': 48, '2': 167, '3': 190},
    }
    for key, counts in expected.items():
        assert development[key].value_counts().to_dict() == counts
    labels = development_labels(development, CONFIG)
    assert labels.sum().tolist() == [315, 267, 86, 174, 190]
    assert (1 - labels).sum().tolist() == [90, 138, 319, 231, 215]
    assert development_labels(development, CONFIG, sensitivity=True).sum().tolist() == [323, 288, 86, 174, 190]


def test_validation_metadata_primary_and_pair_labels(cohort_metadata):
    from scanb.labels import validation_labels
    from scanb.pairs import pair_table

    _, metadata = cohort_metadata
    assert metadata['platform_id'].value_counts().to_dict() == {'GPL11154': 3069, 'GPL18573': 340}
    pairs = pair_table(metadata)
    primary = metadata.loc[~metadata.index.str.endswith('repl')]
    assert len(primary) == 3273
    assert len(primary.drop(index=pairs['primary'])) == 3137
    assert primary['nhg'].value_counts().to_dict() == {'G1': 496, 'G2': 1532, 'G3': 1184, 'NA': 61}
    labels = validation_labels(primary, CONFIG)
    counts = lambda frame: [frame.eq(1).sum().tolist(), frame.eq(0).sum().tolist(), frame.isna().sum().tolist()]
    assert counts(labels) == [[2832, 2554, 420, 907, 1184], [241, 386, 2731, 643, 2028], [200, 333, 122, 1723, 61]]
    pair_labels = labels.loc[pairs['primary']]
    assert counts(pair_labels) == [[103, 90, 18, 33, 62], [13, 21, 112, 8, 70], [20, 25, 6, 95, 4]]
    assert primary.loc[pairs['primary'], 'nhg'].value_counts().to_dict() == {'G1': 9, 'G2': 61, 'G3': 62, 'NA': 4}


def test_pair_taxonomy_and_pam50(cohort_metadata):
    from scanb.pairs import pair_table

    _, metadata = cohort_metadata
    pairs = pair_table(metadata)
    assert len(pairs) == 136
    assert pairs.set_index('primary').loc['F30', 'replicate'] == 'F30repl'
    strata = pairs.groupby(['type', 'mixed', 'platform']).size().to_dict()
    assert strata == {
        ('new_library', False, 'same'): 73, ('new_library', False, 'cross'): 26,
        ('resequenced', False, 'same'): 27, ('resequenced', False, 'cross'): 9,
        ('new_library', True, 'cross'): 1,
    }
    ordinary = pairs.loc[~pairs['mixed']]
    assert ordinary.loc[ordinary['primary_is_later'], 'type'].value_counts().to_dict() == {
        'new_library': 53, 'resequenced': 32,
    }
    assert pairs['pam50_discordant'].sum() == 7


def test_ingest_writes_two_shared_float32_parquets():
    from scanb.io_geo import ingest

    receipt = ingest(ROOT, CONFIG)
    assert receipt['development_input_shape'] == [18802, 405]
    assert receipt['validation_input_shape'] == [30865, 3409]
    assert receipt['shared_genes'] == 18213
    development = pd.read_parquet(ROOT / 'work/dev.parquet')
    validation = pd.read_parquet(ROOT / 'work/val.parquet')
    assert development.shape == (18213, 405)
    assert validation.shape == (18213, 3409)
    assert development.index.equals(validation.index)
    assert validation.index.is_monotonic_increasing and validation.index.is_unique
    assert development.dtypes.eq(np.float32).all() and validation.dtypes.eq(np.float32).all()
