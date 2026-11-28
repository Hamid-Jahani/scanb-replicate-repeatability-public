import copy
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
import yaml


ROOT = Path(__file__).resolve().parents[1]
CONFIG = yaml.safe_load((ROOT / 'config/analysis.yaml').read_text())


def test_ktsp_top_pair_predicts_correct_class():
    from scanb.ktsp import fit_rules, rule_votes

    values = np.array([[1, 2, 0], [2, 4, 0], [4, 2, 0], [3, 1, 0]])
    labels = np.array([0, 0, 1, 1])
    rules = fit_rules(values, labels, 1)
    np.testing.assert_array_equal(rules, [[0, 1]])
    np.testing.assert_array_equal(rule_votes(values, rules).ravel(), labels)


def test_youden_ties_choose_closest_cut_to_zero():
    from scanb.models import youden_threshold

    assert youden_threshold([0, 1, 0, 1], [-2., -.2, -.1, .4]) == pytest.approx(-.2)


@pytest.mark.parametrize('family, parameters, tolerance', [
    ('ridge', {'C': 0.1}, 1e-8),
    ('gbt', {'max_depth': 2, 'n_estimators': 8}, 1e-4),
])
def test_model_contributions_add_to_margin_and_are_deterministic(family, parameters, tolerance):
    from scanb.attributions import contributions
    from scanb.models import fit_estimator, margin

    rng = np.random.default_rng(15)
    x = rng.normal(size=(48, 4))
    y = (x[:, 0] + .3 * x[:, 2] > 0).astype(int)
    model = fit_estimator(family, parameters, x, y, CONFIG, 100)
    first, offset = contributions(model, x)
    second, second_offset = contributions(model, x)
    np.testing.assert_array_equal(first, second)
    np.testing.assert_array_equal(offset, second_offset)
    np.testing.assert_allclose(first.sum(axis=1) + offset, margin(model, x), atol=tolerance, rtol=0)


def test_development_stage_reads_only_development_expression_and_is_reproducible(tmp_path, monkeypatch):
    from scanb.models import run_develop

    config = copy.deepcopy(CONFIG)
    config['tasks'] = {'ER': config['tasks']['ER']}
    config['features'].update(panel_size=6, representations=['R-rank'])
    config['models']['ridge']['c_grid'] = {'start': -2, 'stop': -1, 'size': 2}
    config['cross_validation'] = {'inner': {'folds': 2, 'repeats': 1}, 'outer': {'folds': 2, 'repeats': 2}}
    rng = np.random.default_rng(15)
    samples = [f'T{i}' for i in range(1, 21)]
    work = tmp_path / 'work'
    work.mkdir()
    genes = ['ESR1', *list('ABCDE')]
    values = rng.uniform(0, 2, size=(len(genes), len(samples)))
    pd.DataFrame(values, index=genes, columns=samples).to_parquet(work / 'dev.parquet')
    datasets = tmp_path / 'datasets'
    datasets.mkdir()
    import gzip

    metadata = datasets / config['inputs']['development_metadata']
    with gzip.open(metadata, 'wt') as file:
        file.write('!Sample_title\t' + '\t'.join(samples) + '\n')
        file.write('!Sample_characteristics_ch1\t' + '\t'.join(['er consensus: 0', 'er consensus: 3'] * 10) + '\n')
    read_parquet = pd.read_parquet
    accessed = []

    def restricted_reader(path, *args, **kwargs):
        accessed.append(Path(path).name)
        assert Path(path).name == 'dev.parquet'
        return read_parquet(path, *args, **kwargs)

    monkeypatch.setattr(pd, 'read_parquet', restricted_reader)
    manifest_a = run_develop(tmp_path, config, families=('ridge',), workers=1, rebuild=True)
    manifest_b = run_develop(tmp_path, config, families=('ridge',), workers=1, rebuild=True)
    assert accessed == ['dev.parquet', 'dev.parquet']
    assert manifest_a == manifest_b
    assert 'ER--ridge--R-rank--primary' in manifest_a['bundles']
