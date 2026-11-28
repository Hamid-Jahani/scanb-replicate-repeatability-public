"""Tumor-level percentile resampling shared across estimands and model contrasts."""

import numpy as np


def draws(n, repeats, seed):
    if n < 1:
        raise ValueError('Cannot resample an empty cohort')
    return np.random.default_rng(seed).integers(n, size=(repeats, n), dtype=np.int32)


def percentiles(values, confidence):
    values = np.asarray(values, dtype=float)
    finite = values[np.isfinite(values)]
    if not len(finite):
        return np.nan, np.nan
    tail = (1 - confidence) / 2
    lower, upper = np.quantile(finite, [tail, 1 - tail])
    return float(lower), float(upper)


def counts(indices, n):
    weights = np.zeros((len(indices), n), dtype=float)
    rows = np.arange(len(indices))[:, None]
    np.add.at(weights, (rows, indices), 1)
    return weights


def bootstrap_err(flip, weight, donors, recipients, *, batch=64):
    result = np.empty(len(donors))
    weighted_flips = flip * weight
    for start in range(0, len(donors), batch):
        stop = min(start + batch, len(donors))
        frequency = counts(donors[start:stop], flip.shape[1])
        numerator = frequency @ weighted_flips.T
        denominator = frequency @ weight.T
        with np.errstate(divide='ignore', invalid='ignore'):
            estimates = numerator / denominator
        sample = np.take_along_axis(estimates, recipients[start:stop], axis=1)
        n = np.isfinite(sample).sum(axis=1)
        result[start:stop] = np.divide(np.nansum(sample, axis=1), n,
                                      out=np.full(len(n), np.nan), where=n > 0)
    return result
