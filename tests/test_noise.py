import numpy as np
import pandas as pd
import pytest


def test_unclipped_log_gene_transplant_matches_score_err():
    from scanb.noise import linear_transplant_probabilities
    from scanb.reliability import donor_matrices, reclassification_probability

    x = np.array([[1.1, 3.0], [4.1, 2.1], [2.2, 1.3]])
    d = np.array([[.4, -.8], [-.2, .4]])
    center, scale, weights = np.array([2., 2.]), np.array([1.3, .5]), np.array([.9, .3])
    observed = ((x - center) / scale) @ weights
    deltas = (d / scale) @ weights
    truth = reclassification_probability(*donor_matrices(observed, 0, deltas, [-1, 0, -1]))
    np.testing.assert_allclose(linear_transplant_probabilities(x, d, [-1, 0, -1], weights, center, scale, 0, -3.3),
                               truth, atol=1e-9)


def test_dose_zero_preserves_floor_values_and_model_decisions():
    from scanb.noise import transplant, linear_transplant_probabilities

    base = np.array([[-3.321928024, .04], [1., 3.]])
    delta = np.array([[.15, .22], [-.35, -.22]])
    zero = transplant(base[0], delta, -3.321928, dose=0)
    np.testing.assert_array_equal(zero, np.repeat(base[:1], 2, axis=0))
    probabilities = linear_transplant_probabilities(base, delta, [-1, -1], np.array([.3, .8]),
                                                    np.zeros(2), np.ones(2), 0, -3.321928, dose=0)
    np.testing.assert_array_equal(probabilities, [0, 0])


def test_joint_variance_ratio_recovers_correlated_contributions():
    from scanb.noise import variance_ratio

    terms = np.column_stack([[-1., 0, 1.], [-2., 0, 2.]])
    assert variance_ratio(terms.sum(axis=1), terms) == pytest.approx(1.8)


def test_panel_ranks_match_frozen_representation_with_ties_and_nonfinite_values():
    from scanb.features import unit_ranks
    from scanb.noise import _panel_ranks

    rng = np.random.default_rng(12)
    raw = rng.integers(-3, 4, size=(6, 16)).astype(np.float32)
    raw[0, 1] = np.nan
    raw[1, :2] = [np.inf, -np.inf]
    raw[2] = 0
    panel = [1, 3, 15, 0, 6]
    np.testing.assert_array_equal(_panel_ranks(raw, panel), unit_ranks(raw)[:, panel])


def test_variance_ratio_bootstrap_matches_explicit_paired_resamples():
    from scanb.noise import _bootstrap_variance_ratio, variance_ratio

    changes = np.array([[1., -2., 4.], [1.2, -3., 3.], [2., 4., 1.], [1., -2., 4.]])
    scores = changes.sum(axis=1)
    indices = np.array([[0, 1, 2, 3], [2, 0, 2, 2], [0, 3, 0, 3], [1, 2, 1, 0]])
    expected = np.array([variance_ratio(scores[sample], changes[sample]) for sample in indices])
    np.testing.assert_allclose(_bootstrap_variance_ratio(scores, changes, indices), expected, rtol=1e-14)


def test_projection_parallel_produces_identical_results_and_reuses_checkpoints(tmp_path):
    from types import SimpleNamespace

    from scanb.features import Basis
    from scanb.noise import FrozenSimulator, _projection

    genes = tuple('abcd')
    basis = Basis(genes, genes, genes[:2], genes[:2], np.array([0, 1]),
                  {'R-rank': np.zeros(2)}, {'R-rank': np.ones(2)})
    ridge = SimpleNamespace(family='ridge', task='ER', basis=basis, threshold=0.3,
                            estimator=SimpleNamespace(weights=np.array([0.8, -0.4]), intercept=0.))
    config = {'features': {'floor': -3.3}, 'scoring': {'clip_probability': 1e-6},
              'models': {'ktsp': {'candidate_genes': 2}}, 'noise': {'doses': (0, 1)}, 'master_seed': 42,
              'estimands': {'top_k': 1, 'err_bootstrap': 10, 'confidence': .95},
              'resources': {'maximum_work_bytes': 1_500_000_000}}
    simulator = FrozenSimulator({'ridge': ridge}, config)
    rng = np.random.default_rng(7)
    profiles = rng.uniform(-2, 2, size=(10, 4))
    donors = rng.uniform(-1, 1, size=(3, 4))
    own = np.array([0, *([-1] * 9)])
    metrics = pd.DataFrame({'bundle': ['ridge'], 'scenario': ['qc'], 'estimand': ['err'], 'estimate': [.1]})
    args = (simulator, profiles, donors, own, metrics, config)
    serial = _projection(*args, tmp_path / 'serial', tmp_path, workers=1)
    parallel = _projection(*args, tmp_path / 'parallel', tmp_path, workers=2)
    assert serial[0] == parallel[0]
    pd.testing.assert_frame_equal(serial[1], parallel[1], check_exact=True)
    assert serial[2] == parallel[2]
    checkpoints = {path: path.stat().st_mtime_ns for path in (tmp_path / 'parallel').glob('*.joblib')}
    assert len(checkpoints) == 2
    _projection(*args, tmp_path / 'parallel', tmp_path, workers=2)
    assert checkpoints == {path: path.stat().st_mtime_ns for path in checkpoints}


def test_predictive_coverage_and_pinball_resample_held_out_pairs_at_locked_counts(monkeypatch):
    from scanb import noise

    rows = []
    for metric in ('abs_score_difference', 'top_10_overlap'):
        for generator in ('G1', 'G2', 'G3'):
            for pair in (range(4) if generator != 'G2' else reversed(range(4))):
                rows.append(dict(pair=f'F{pair}', task='ER', model='ridge', generator=generator,
                                 donor_type='all', estimand=metric, nominal=.95, abs_margin=pair,
                                 covered=pair == 0, pinball=pair + 1 if generator == 'G3' else 0.,
                                 predicted_flip=0., observed_flip=0))
    data = pd.DataFrame(rows)
    config = {'master_seed': 21, 'estimands': {'confidence': .95, 'margin_strata': 3,
                                              'score_bootstrap': 11, 'gene_bootstrap': 7, 'err_bootstrap': 5}}

    def draws(n, repeats, seed):
        selected = n - 1 if repeats == 7 else 0
        return np.full((repeats, n), selected, dtype=np.int32)

    monkeypatch.setattr(noise, 'draws', draws)

    coverage, losses, _ = noise._summarize_loo(data, data, config)

    overall = [row for row in coverage if row['margin'] == 'overall']
    assert len(overall) == 6
    for row in overall:
        expected = 1. if row['estimand'] == 'abs_score_difference' else 0.
        assert (row['estimate'], row['lower'], row['upper']) == (.25, expected, expected)
    assert len(losses) == 4
    for row in losses:
        expected = 1. if row['estimand'] == 'abs_score_difference' else 4.
        assert (row['estimate'], row['lower'], row['upper']) == (2.5, expected, expected)


def test_projection_fails_when_the_zero_dose_simulator_changes_a_profile(monkeypatch):
    from types import SimpleNamespace

    from scanb import noise
    from scanb.features import Basis

    genes = ('A', 'B')
    basis = Basis(genes, genes, genes, genes, np.array([0, 1]),
                  {'R-rank': np.zeros(2)}, {'R-rank': np.ones(2)})
    ridge = SimpleNamespace(family='ridge', basis=basis, threshold=0.,
                            estimator=SimpleNamespace(weights=np.array([1., -1.]), intercept=0.))
    config = {'features': {'floor': -3.3}, 'scoring': {'clip_probability': 1e-6},
              'models': {'ktsp': {'candidate_genes': 2}}, 'estimands': {'top_k': 1}}
    simulator = noise.FrozenSimulator({'ridge': ridge}, config)
    profiles = np.array([[2., 0.], [4., 1.]])
    donors = np.array([[-3., 3.], [2., 1.], [3., 2.]])

    def broken_transplant(raw, differences, floor, *, dose):
        assert dose == 0
        assert raw.shape == profiles.shape
        assert np.shape(differences) in (donors.shape[1:], (1, donors.shape[1]))
        return raw + differences

    monkeypatch.setattr(noise, 'transplant', broken_transplant)

    with pytest.raises(ValueError, match='Dose zero did not reproduce identity'):
        noise._projection_block(simulator, profiles, donors, 0, (0,))
