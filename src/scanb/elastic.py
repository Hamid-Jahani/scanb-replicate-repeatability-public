"""Initialize the pinned SAGA solver near the elastic-net logistic optimum."""

import warnings

import numpy as np
from scipy.linalg import cho_factor, cho_solve
from scipy.special import expit, logit, xlogy
from sklearn.exceptions import ConvergenceWarning
from sklearn.linear_model._sag import sag_solver


def _soft_threshold(values, penalty):
    return np.sign(values) * np.maximum(np.abs(values) - penalty, 0)


def _entropy(probability):
    return np.sum(xlogy(probability, probability) + xlogy(1 - probability, 1 - probability))


def _initial_point(values, labels, l2, l1, previous_dual):
    # The dual has one variable per tumor and a zero-sum constraint for the intercept.
    # Its objective is Bernoulli entropy plus the squared soft-thresholded gradient.
    residual = labels.mean() - labels if previous_dual is None else previous_dual.copy()
    signs = 1 - 2 * labels
    transpose = np.ascontiguousarray(values.T)
    ones = np.ones(len(labels))
    for _ in range(70):
        probability = signs * residual
        linear_gradient = transpose @ residual
        thresholded = _soft_threshold(linear_gradient, l1)
        gradient = signs * logit(probability) + values @ thresholded / l2
        intercept = gradient.mean()
        if np.max(np.abs(gradient - intercept)) < 3e-7:
            return -thresholded / l2, intercept, residual
        objective = _entropy(probability) + thresholded @ thresholded / (2 * l2)

        active = np.ascontiguousarray(values[:, np.abs(linear_gradient) > l1])
        hessian = (active @ active.T) / l2
        hessian.ravel()[::len(labels) + 1] += 1 / (probability * (1 - probability))
        try:
            inverse = cho_solve(cho_factor(hessian, check_finite=False),
                                np.column_stack((gradient, ones)), check_finite=False)
        except np.linalg.LinAlgError:
            return None
        direction = -inverse[:, 0] + inverse[:, 1] * (inverse[:, 0].sum() / inverse[:, 1].sum())
        movement = signs * direction
        lower = (probability[movement < 0] - 1e-100) / -movement[movement < 0]
        upper = (1 - 1e-15 - probability[movement > 0]) / movement[movement > 0]
        step = min(1.0, 0.99 * min(lower.min(initial=np.inf), upper.min(initial=np.inf)))
        if step <= 0 or not np.isfinite(direction).all():
            return None
        slope = gradient @ direction
        feature_movement = transpose @ direction
        for _ in range(40):
            candidate = residual + step * direction
            trial = _soft_threshold(linear_gradient + step * feature_movement, l1)
            loss = _entropy(signs * candidate) + trial @ trial / (2 * l2)
            if loss <= objective + 1e-4 * step * slope + 1e-12:
                residual = candidate
                break
            step *= 0.5
        else:
            return None
    return None


def initialized_saga(values, labels, c, ratio, seed, max_iter, *, previous_dual=None):
    values = np.ascontiguousarray(values, dtype=np.float64)
    labels = np.asarray(labels, dtype=np.float64)
    l2, l1 = (1 - ratio) / c, ratio / c
    if l2 <= 0:
        return None
    initial = _initial_point(values, labels, l2, l1, previous_dual)
    if initial is None:
        return None
    weights, intercept, previous_dual = initial
    signs = 1 - 2 * labels
    residual = signs * expit(signs * (values @ weights + intercept))
    memory = {
        'coef': np.r_[weights, intercept][:, None],
        'gradient_memory': residual[:, None],
        'sum_gradient': (values.T @ residual)[:, None],
        'intercept_sum_gradient': np.array([residual.sum()]),
        'seen': np.ones(len(values), dtype=np.int32),
        'num_seen': len(values),
    }
    with warnings.catch_warnings(record=True) as messages:
        warnings.simplefilter('always', ConvergenceWarning)
        fit, _, _ = sag_solver(values, labels, alpha=l2, beta=l1, tol=1e-4, max_iter=max_iter,
                               random_state=seed, warm_start_mem=memory, is_saga=True)
    if any(issubclass(message.category, ConvergenceWarning) for message in messages):
        return None

    weights, intercept = fit[:-1], float(fit[-1])
    residual = signs * expit(signs * (values @ weights + intercept))
    gradient = values.T @ residual + l2 * weights
    errors = np.where(weights != 0, np.abs(gradient + l1 * np.sign(weights)),
                      np.maximum(np.abs(gradient) - l1, 0))
    if max(np.max(errors), abs(residual.sum())) > 1e-6:
        return None
    return weights, intercept, previous_dual
