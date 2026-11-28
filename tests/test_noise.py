import numpy as np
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
