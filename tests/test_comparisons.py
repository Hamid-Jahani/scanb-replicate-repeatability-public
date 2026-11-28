import numpy as np
import pytest


def test_refit_pair_overlap_uses_all_unordered_refit_pairs():
    from scanb.controls import across_refit_overlap

    indices = np.array([[[0, 1], [1, 2], [2, 3]]])
    assert across_refit_overlap(indices).item() == pytest.approx(1 / 3)


def test_discordance_gray_zone_comparison_uses_labeled_tumors_only():
    import pandas as pd

    from scanb.controls import discordance_points

    labels = pd.array([0, 0, 1, 1, None], dtype='Int8')
    score = np.array([-.1, .2, .9, -.1, 0])
    probability = np.array([0., .13, 0., .07, 1.])
    result = discordance_points(labels, score, 0, .3, probability, .05)
    assert result == {'n': 4, 'n_discordant': 2, 'n_concordant': 2,
                      'discordant_occupancy': 1., 'concordant_occupancy': .5,
                      'occupancy_ratio': 2., 'discordant_flip_above': 1.}


def test_identical_model_contrast_has_zero_width_interval():
    from scanb.compare import paired_model_contrast
    from scanb.reliability import PairedScores

    data = PairedScores(np.array([-1., .2, 1.]), np.array([-.8, -.2, 1.1]),
                        np.array([-.9, .2, 1.2]), np.array([-.9, 1.2]), np.arange(3), 0.)
    cfg = {'estimands': {'score_bootstrap': 50, 'err_bootstrap': 20, 'confidence': .95}}
    results = paired_model_contrast(data, data, cfg, 100)
    for _, lo, hi in results.values():
        assert lo == 0
        assert hi == 0


def test_ridge_path_err_reports_primaries_and_donor_pairs(tmp_path, monkeypatch):
    import joblib
    import pandas as pd

    from scanb import compare, freeze
    from scanb.features import fit_features
    from scanb.models import Bundle, Estimator

    work, results = tmp_path / 'work', tmp_path / 'results'
    tables = results / 'tables'
    work.mkdir()
    tables.mkdir(parents=True)
    (tables / 'reliability.csv').write_text('', encoding='utf-8')
    genes = ['A', 'B']
    primaries = ['F1', 'F2', 'F3', 'F4', 'F5']
    samples = primaries + ['F1repl']
    dev_samples = ['T1', 'T2', 'T3', 'T4']
    development = pd.DataFrame([[1., 2., 3., 1.], [3., 1., 1., 4.]], index=genes, columns=dev_samples)
    validation = pd.DataFrame([[1., 2., 1., 4., 2., 3.], [3., 1., 2., 1., 2., 1.]], index=genes, columns=samples)
    development.to_parquet(work / 'dev.parquet')
    validation.to_parquet(work / 'val.parquet')
    pd.DataFrame({'earlier': ['F1'], 'later': ['F1repl'], 'primary': ['F1'], 'passes_qc': [True]}).to_csv(
        tables / 'pair_qc.csv', index=False,
    )
    config = {'master_seed': 101, 'features': {'panel_size': 2, 'median_minimum': 0},
              'tasks': {'ER': {'development': 'dev_er', 'cutoff': 1, 'operator': 'ge',
                               'validation': 'val_er', 'validation_positive': '1'}},
              'estimands': {'score_bootstrap': 10, 'err_bootstrap': 5, 'gene_bootstrap': 5,
                            'top_k': 1, 'confidence': .95}}
    basis = fit_features(development, config)
    ridge = Estimator('ridge', np.array([.2, -.1]))
    path = Bundle('ER', 'ridge', 'R-rank', 'path_00', basis, basis.panel, ridge, 0., {'C': .1}, 1)
    artifact = work / 'ridge_path.joblib'
    joblib.dump(path, artifact)
    frozen = {'bundles': {'path': {'path': artifact.relative_to(tmp_path).as_posix()}}}
    frames = [pd.DataFrame(dict(bundle=model, task='ER', model=model, representation='R-rank', analysis='primary',
                               sample=samples, score=[-.8, 0., .1, -.2, .9, .7], threshold=0.))
              for model in compare.CONTRAST_FAMILIES]
    frames.append(frames[1].assign(bundle='path', analysis='path_00'))
    pd.concat(frames, ignore_index=True).to_parquet(results / 'scores.parquet', index=False)
    monkeypatch.setattr(freeze, 'verified_frozen_manifest', lambda root: frozen)
    monkeypatch.setattr(compare, 'load_development_metadata', lambda root, cfg:
                        pd.DataFrame({'dev_er': ['0', '1', '1', '0']}, index=dev_samples))
    monkeypatch.setattr(compare, 'load_validation_metadata', lambda root, cfg:
                        pd.DataFrame({'val_er': ['0', '0', '1', '0', '1']}, index=primaries))
    monkeypatch.setattr(compare, '_development_path', lambda *args: np.array([[-.8, .1, .2, -.1]]))

    compare.run_compare(tmp_path, config)

    path_err = pd.read_csv(tables / 'ridge_path.csv').set_index('estimand').loc['err']
    assert path_err['n'] == 5
    assert path_err['n_pairs'] == 1
