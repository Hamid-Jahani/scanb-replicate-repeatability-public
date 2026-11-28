import numpy as np
import pandas as pd
import pytest


def test_explanation_match_is_nearest_within_class_and_nonreplicated():
    from scanb.scoring import matched_explanations

    profiles = pd.Index(['F1', 'F2', 'F3', 'F4', 'F1repl'], name='sample')
    scores = np.array([.05, -.01, .7, .6, .1])
    pairs = pd.DataFrame({'primary': ['F1'], 'later': ['F1repl']})
    matches = matched_explanations(profiles, scores, 0, pairs, pd.Index(['F2', 'F3', 'F4']))
    assert matches.loc[0, 'match'] == 'F4'
    assert matches.loc[0, 'distance'] == .5


def test_accuracy_audit_excludes_missing_labels_and_uses_frozen_decisions():
    from scanb.scoring import accuracy_metrics

    scores = np.array([-.8, -.7, .2, .9, 4.])
    labels = pd.array([0, 1, 0, 1, None], dtype='Int8')
    result = accuracy_metrics(labels, scores, .3, is_vote=False)
    assert result['n'] == 4
    assert result['auc'] == .75
    assert result['sensitivity'] == .5
    assert result['specificity'] == 1.
    assert result['balanced_accuracy'] == .75
    assert result['kappa'] == .5


def test_scoring_shares_linear_attribution_inputs_without_changing_float64_results(tmp_path, monkeypatch):
    import joblib

    from scanb import cli, scoring
    from scanb.features import fit_features
    from scanb.models import Bundle, Estimator

    work, results = tmp_path / 'work', tmp_path / 'results'
    (work / 'development').mkdir(parents=True)
    (results / 'tables').mkdir(parents=True)
    profile_names = [f'F{i}' for i in range(32)] + ['F0repl']
    genes = [f'G{i:03}' for i in range(128)]
    rng = np.random.default_rng(30291)
    expression = pd.DataFrame(rng.normal(size=(128, 33)).astype('float32'), index=genes, columns=profile_names)
    development = pd.DataFrame(rng.normal(size=(128, 7)), index=genes)
    expression.to_parquet(work / 'val.parquet')
    (work / 'ingest.json').write_text('{}', encoding='utf-8')
    (results / 'frozen_manifest.json').write_text('{}', encoding='utf-8')
    pd.DataFrame({'primary': ['F0'], 'replicate': ['F0repl'], 'later': ['F0repl']}).to_csv(
        results / 'tables/pair_qc.csv', index=False,
    )
    metadata = pd.DataFrame({'er_status': ['0', '1'] * 16}, index=profile_names[:-1])
    config = {
        'features': {'representations': ['R-log', 'R-rank'], 'median_minimum': -10, 'panel_size': 128},
        'tasks': {'ER': {'validation': 'er_status', 'validation_positive': '1'}},
        'master_seed': 79,
        'scoring': {'fixed_random_primaries': 16, 'clip_probability': 1e-6, 'linear_additivity_tol': 1e-8},
        'resources': {'minimum_free_bytes': 0, 'maximum_work_bytes': 0},
    }
    basis = fit_features(development, config)
    manifest = {'bundles': {}}
    bundles = {}
    for representation in config['features']['representations']:
        for number in range(6):
            key = f'{representation}-{number}'
            family = 'ridge' if number % 2 else 'elastic_net'
            weights = rng.normal(size=128)
            weights[1] = -0.0
            model = Estimator(family, weights, intercept=0.25)
            ordered = basis.panel if number % 2 else basis.panel[::-1]
            bundle = Bundle('ER', family, representation, 'primary', basis, ordered, model, 0.0, {}, number)
            artifact = work / 'development' / f'{key}.joblib'
            joblib.dump(bundle, artifact)
            bundles[key] = bundle
            manifest['bundles'][key] = {'path': artifact.relative_to(tmp_path).as_posix()}
    baseline = sum(file.stat().st_size for file in work.rglob('*') if file.is_file())
    config['resources']['maximum_work_bytes'] = baseline + 130_000
    monkeypatch.setattr(cli, 'require_tag', lambda root, name: None)
    monkeypatch.setattr(scoring, 'verified_frozen_manifest', lambda root: manifest)
    monkeypatch.setattr(scoring, 'load_validation_metadata', lambda root, config: metadata)

    scoring.run_score(tmp_path, config)

    shared = {}
    for key, bundle in bundles.items():
        samples, values, columns, offsets = scoring.load_attributions(work / 'attributions' / f'{key}.npz', shared)
        expected = bundle.inputs(expression.loc[list(basis.genes), samples].to_numpy().T) * bundle.estimator.weights
        np.testing.assert_array_equal(values.view('uint64'), expected.view('uint64'))
        np.testing.assert_array_equal(columns, bundle.genes)
        np.testing.assert_array_equal(offsets, np.full(len(samples), bundle.estimator.intercept))
        assert {'F0', 'F0repl'}.issubset(samples)
        assert len(samples) >= 16
    assert len(shared) == 2


def test_attribution_reader_preserves_existing_dense_archive(tmp_path):
    from scanb import scoring

    archive = tmp_path / 'dense.npz'
    np.savez_compressed(archive, samples=['F1'], values=[[1.25, -0.0]], genes=['A', 'B'], reference=[0.5])

    samples, values, genes, offset = scoring.load_attributions(archive, {})

    np.testing.assert_array_equal(samples, ['F1'])
    np.testing.assert_array_equal(values.view('uint64'), np.array([[1.25, -0.0]]).view('uint64'))
    np.testing.assert_array_equal(genes, ['A', 'B'])
    np.testing.assert_array_equal(offset, [0.5])


@pytest.mark.parametrize('missing_row', [2, 5])
def test_attribution_reader_rejects_a_missing_shared_profile(tmp_path, missing_row):
    from scanb import scoring

    np.savez_compressed(tmp_path / 'inputs-R-rank.npz', rows=[1, 4], values=[[1.25], [-0.25]])
    archive = tmp_path / 'factorized.npz'
    np.savez_compressed(archive, samples=['F1'], genes=['A'], reference=[0.0],
                        shared_inputs='inputs-R-rank.npz', profile_indices=[missing_row],
                        gene_indices=[0], weights=[2.0])

    with pytest.raises(ValueError, match='missing a requested profile'):
        scoring.load_attributions(archive, {})
