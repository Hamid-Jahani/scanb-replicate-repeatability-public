import numpy as np
import pytest


def test_within_tumor_sd_and_icc():
    from scanb.reliability import icc_one_way, within_sd

    assert within_sd(np.array([2, 0, -2])) == pytest.approx(1.154701, abs=1e-6)
    assert icc_one_way([1, 3, 5], [2, 4, 6]) == pytest.approx(.882353, abs=1e-6)


def test_simulated_inference_recovers_repeatability():
    from scanb.reliability import icc_one_way, within_sd

    rng = np.random.default_rng(49821)
    tumor = rng.normal(size=5000)
    earlier, later = tumor + rng.normal(0, .3, size=(2, len(tumor)))
    assert within_sd(later - earlier) == pytest.approx(.3, rel=.02)
    assert icc_one_way(earlier, later) == pytest.approx(.917, abs=.01)


def test_flips_and_exact_interval():
    from scanb.reliability import flip_counts

    output = flip_counts([-.1, .5], [.2, .7], 0, .95)
    assert output['n_flips'] == 1
    assert output['up'] == 1
    assert output['down'] == 0
    assert output['lower'] == pytest.approx(.012579, abs=1e-6)
    assert output['upper'] == pytest.approx(.987421, abs=1e-6)


def test_projected_reclassification_averages_signs_and_leaves_out_own_pair():
    from scanb.reliability import donor_matrices, reclassification_probability

    scores = np.array([-1, .2, 2])
    flip, weight = donor_matrices(scores, 0, [.5], [-1, -1, -1])
    assert reclassification_probability(flip, weight).mean() == pytest.approx(1 / 6)
    flip, weight = donor_matrices(scores, 0, [.5, .1], [-1, 0, -1])
    np.testing.assert_array_equal(reclassification_probability(flip, weight), [0, 0, 0])


def test_identical_pairs_have_zero_noise_and_overlap_one():
    from scanb.reliability import top_overlap, within_sd

    a = np.arange(20)[None, :]
    assert within_sd(np.array([0, 0, 0])) == 0
    assert top_overlap(a, a, 10).item() == 1
    assert top_overlap(a, 19 - a, 10).item() == 0


def test_resampled_donors_reapply_leave_one_out():
    from scanb.bootstrap import bootstrap_err
    from scanb.reliability import donor_matrices

    flip, weight = donor_matrices(np.array([.2, .2]), 0, [.5, .1], [0, -1])
    pairs = np.array([[0, 1], [1, 1], [0, 0]])
    recips = np.array([[0, 1], [0, 1], [1, 1]])
    np.testing.assert_array_equal(bootstrap_err(flip, weight, pairs, recips), [.125, 0, .5])


def test_gene_noise_shares_reconstruct_correlated_score_variance():
    from scanb.reliability import noise_shares

    differences = np.array([[-1., -2.], [0, 0], [1, 2]])
    observed, lower, upper = noise_shares(differences, differences.sum(axis=1), 100, 12, .95)
    np.testing.assert_allclose(observed, [1 / 3, 2 / 3])
    np.testing.assert_allclose(lower, observed)
    np.testing.assert_allclose(upper, observed)


def test_weighted_accuracy_reproduces_auc_and_constant_calibration():
    from scanb.accuracy import accuracy_draws

    y = np.array([0, 1, 0, 1])
    s = np.array([-1., 0., 0., 1.])
    indices = np.array([[0, 1, 2, 3], [0, 0, 3, 3]])
    result = accuracy_draws(y, s, 0, indices, is_vote=False, clip=1e-6)
    np.testing.assert_allclose(result['auc'], [.875, 1])
    np.testing.assert_allclose(result['calibration_intercept'], [0, 0], atol=1e-10)
    assert np.isnan(result['calibration_slope'][1])
