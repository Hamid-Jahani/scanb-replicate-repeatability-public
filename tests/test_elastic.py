import numpy as np
import pytest
from scipy.special import expit, logit


@pytest.mark.parametrize('c', [0.001, 0.1, 10.0])
def test_initialized_saga_satisfies_full_elastic_net_optimality(c):
    from scanb.elastic import initialized_saga

    rng = np.random.default_rng(845)
    values = rng.normal(size=(36, 58))
    labels = (values[:, 2] - values[:, 5] > 0).astype(int)
    weights, intercept, _ = initialized_saga(values, labels, c, 0.5, 4242, 10000)
    residual = expit(values @ weights + intercept) - labels
    penalty = 0.5 / c
    gradient = values.T @ residual + penalty * weights
    active = weights != 0
    np.testing.assert_allclose(gradient[active], -penalty * np.sign(weights[active]), atol=1e-6)
    assert np.max(np.abs(gradient[~active]), initial=0) <= penalty + 1e-6
    assert abs(residual.sum()) < 1e-6
    if c == 0.001:
        assert np.count_nonzero(weights) == 0
        assert intercept == pytest.approx(logit(labels.mean()), abs=1e-10)


def test_initialized_saga_regularization_path_is_deterministic():
    from scanb.elastic import initialized_saga

    rng = np.random.default_rng(845)
    values = rng.normal(size=(25, 40))
    labels = (values[:, 0] > 0).astype(int)
    first = initialized_saga(values, labels, 0.1, 0.5, 22, 10000)
    warm = initialized_saga(values, labels, 1.0, 0.5, 11, 10000, previous_dual=first[2])
    repeated = initialized_saga(values, labels, 1.0, 0.5, 11, 10000, previous_dual=first[2])
    np.testing.assert_array_equal(warm[0], repeated[0])
    assert warm[1] == repeated[1]
