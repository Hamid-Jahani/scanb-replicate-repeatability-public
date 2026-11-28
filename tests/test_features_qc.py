import numpy as np
import pandas as pd


def test_rank_units_and_average_ties():
    from scanb.features import unit_ranks

    np.testing.assert_array_equal(unit_ranks([[3, 1, 2], [1, 1, 2]]), [[1, 0, .5], [.25, .25, 1]])


def test_filter_panel_and_scaling_use_only_supplied_development_profiles():
    from scanb.features import fit_features

    development = pd.DataFrame([[1, 2, 3], [-2, -1, 8], [0, 4, 8], [2, 4, 6]],
                               index=['A', 'B', 'C', 'D'], columns=['t1', 't2', 't3'])
    config = {'features': {'median_minimum': 0, 'panel_size': 2}}
    basis = fit_features(development, config, supplementary_genes=['A'])
    assert basis.genes == ('A', 'B', 'C', 'D')
    assert basis.filtered == ('A', 'C', 'D')
    assert basis.panel == ('C', 'D')
    expected = np.array([[-np.sqrt(1.5), -np.sqrt(1.5)], [0, 0], [np.sqrt(1.5), np.sqrt(1.5)]])
    np.testing.assert_allclose(basis.transform(development.T.to_numpy(), 'R-log'), expected)
    np.testing.assert_allclose(basis.transform([[4, 0, 4, 4]], 'R-log'), [[0, 0]])


def test_identity_qc_requires_reciprocal_unique_top_neighbor():
    from scanb.qc import identity_check

    values = pd.DataFrame({
        'a': [1, 2, 3, 4, 5], 'ar': [2, 3, 4, 5, 6],
        'b': [5, 4, 3, 2, 1], 'br': [5, 3, 4, 2, 1], 'other': [6, 5, 4, 3, 2],
    })
    pairs = pd.DataFrame({'primary': ['a', 'b'], 'replicate': ['ar', 'br']})
    quality = identity_check(values, pairs)
    assert quality['passes_qc'].tolist() == [True, False]
    assert quality['primary_neighbor'].tolist() == ['ar', 'other']
    np.testing.assert_allclose(quality['partner_spearman'], [1, .9])
