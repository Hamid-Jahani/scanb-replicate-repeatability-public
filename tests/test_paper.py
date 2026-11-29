import pytest


def test_paper_number_lint_catches_inline_results_and_allows_macros():
    from scanb.paper import number_lint

    assert number_lint('ERR ranged from \\res{low} to \\res{high}.') == []
    assert number_lint('ERR was 1.2\\% and ICC was 0.99.') == ['1.2', '0.99']
    assert number_lint('Ki67 and Fig.~\\ref{fig:paired}.') == []


def test_paper_refuses_citation_absent_from_verified_metadata(tmp_path):
    from scanb.paper import verify_citations

    folder = tmp_path / 'literature'
    folder.mkdir()
    (folder / 'verified.csv').write_text('key\nverified\n')
    (folder / 'claims_map.csv').write_text('source_key\nverified\n')
    section = tmp_path / 'section.tex'
    section.write_text(r'Prior study \citep{verified,unknown}.')
    with pytest.raises(ValueError, match='unknown'):
        verify_citations(tmp_path, [section])


def test_reliability_table_distinguishes_pairs_and_primary_cohort(tmp_path):
    import pandas as pd

    from scanb.numbers import NumberRegistry
    from scanb.tables import _long_estimates

    rows = pd.DataFrame([dict(task='ER', model='ridge', representation='R-rank', analysis='primary',
                              scenario='qc', estimand='err', n_pairs=8, n_primaries=32,
                              estimate=.1, lower=.08, upper=.12)])
    registry = NumberRegistry()
    _long_estimates(rows, registry, tmp_path)
    table = (tmp_path / 's1_reliability.tex').read_text()
    assert r'Pairs & Primaries & Estimate (interval)' in table
    assert registry.values['supplement_er_ridge_r_rank_primary_qc_err_n'] == 8
    assert registry.values['supplement_er_ridge_r_rank_primary_qc_err_n_primaries'] == 32


def test_main_table_two_preserves_estimates_in_two_readable_panels(tmp_path):
    import pandas as pd

    from scanb.numbers import NumberRegistry
    from scanb.tables import MAIN_MODELS, _accuracy_reliability

    def rows(metrics, n):
        return pd.DataFrame([dict(task='ER', model=model, estimand=metric, n=n,
                                  estimate=113 if metric == 'n_flips' else .84, lower=.71, upper=.91)
                             for model in MAIN_MODELS for metric in metrics])

    accuracy = rows(('auc', 'kappa', 'calibration_intercept', 'calibration_slope'), 3073)
    reliability = rows(('sigma_w', 'q95_abs_d', 'icc_pop', 'flip_rate', 'err', 'n_flips'), 135)
    registry = NumberRegistry()
    _accuracy_reliability(accuracy, reliability, registry, tmp_path, {'tasks': ['ER']})
    accuracy_panel = (tmp_path / 't2_accuracy.tex').read_text()
    reliability_panel = (tmp_path / 't2_reliability.tex').read_text()
    assert r'Labeled $n$ & AUC & $\kappa$ & Intercept & Slope' in accuracy_panel
    assert r'$\sigma_w$ & $q_{95}$ & ICC$_{\mathrm{pop}}$ & Flips & ERR' in reliability_panel
    assert r'\shortstack[r]' in accuracy_panel and r'\shortstack[r]' in reliability_panel
    assert registry.values['t2_er_ridge_labeled_n'] == 3073
    assert registry.values['t2_er_ridge_flip_count'] == 113
def test_supplement_retains_small_proxy_and_pinball_effects(tmp_path, monkeypatch):
    import pandas as pd

    from scanb import tables
    from scanb.numbers import NumberRegistry

    run_order = pd.DataFrame([dict(task=None, model=None, estimand='centroid_correlation', n=135,
                                  estimate=.000349, lower=.0000725, upper=.000732, p=.0000253)])
    pinball = pd.DataFrame([dict(task='PgR', model='gbt', estimand='top_10_overlap', comparator='G2',
                                 n=136, estimate=.000368, lower=.000074, upper=.000662)])
    sample = {'run_order': run_order, 'noise_pinball': pinball}
    monkeypatch.setattr(tables, '_read', lambda root, name: sample.get(name, pd.DataFrame()))

    registry = NumberRegistry()
    tables._supplementary_tables(tmp_path, registry, tmp_path)
    assert registry.display['sup_run_order_0_estimate'] == '0.000349'
    assert registry.display['sup_noise_pinball_0_estimate_lower'] == '7.4e-05'
