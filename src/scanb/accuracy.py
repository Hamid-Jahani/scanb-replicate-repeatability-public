"""Tumor-bootstrap accuracy and calibration intervals without model refitting."""

import numpy as np
import pandas as pd
from scipy.special import expit, logit

from .bootstrap import counts, draws, percentiles
from .models import stable_seed
from .scoring import accuracy_metrics


def _divide(numerator, denominator):
    return np.divide(numerator, denominator, out=np.full(np.shape(numerator), np.nan), where=denominator != 0)


def _calibration(x, weight, positive, negative, y):
    n = positive + negative
    observed = _divide(positive, n)
    lo = np.full(len(weight), -50 - x.max())
    hi = np.full(len(weight), 50 - x.min())
    for _ in range(46):
        midpoint = (lo + hi) / 2
        below = (weight * expit(midpoint[:, None] + x)).sum(axis=1) < positive
        lo = np.where(below, midpoint, lo)
        hi = np.where(below, hi, midpoint)
    intercept = (lo + hi) / 2
    intercept[(positive == 0) | (negative == 0)] = np.nan

    has_positive = (weight > 0) & y
    has_negative = (weight > 0) & ~y
    mixed = ((np.where(has_positive, x, -np.inf).max(axis=1) > np.where(has_negative, x, np.inf).min(axis=1)) &
             (np.where(has_negative, x, -np.inf).max(axis=1) > np.where(has_positive, x, np.inf).min(axis=1)))
    slope = np.full(len(weight), np.nan)
    if not mixed.any() or x.std() == 0:
        return intercept, slope
    x = (x - x.mean()) / x.std()
    w = weight[mixed]
    a = logit(observed[mixed])
    b = np.zeros(len(a))
    for _ in range(60):
        probability = expit(a[:, None] + b[:, None] * x)
        residual = w * (y - probability)
        fisher = w * probability * (1 - probability)
        g0 = residual.sum(axis=1)
        g1 = residual @ x
        f0 = fisher.sum(axis=1)
        f1 = fisher @ x
        f2 = fisher @ (x ** 2)
        determinant = f0 * f2 - f1 ** 2
        da = _divide(f2 * g0 - f1 * g1, determinant)
        db = _divide(f0 * g1 - f1 * g0, determinant)
        maximum = np.maximum(np.maximum(np.abs(da), np.abs(db)), 1)
        a += da / maximum
        b += db / maximum
        if np.all(np.maximum(np.abs(da), np.abs(db)) < 1e-8):
            break
    slope[mixed] = b
    return intercept, slope


def accuracy_draws(labels, scores, threshold, indices, *, is_vote, clip, batch=128):
    labels = np.asarray(labels, dtype=bool)
    order = np.argsort(scores, kind='stable')
    x = scores[order]
    y = labels[order]
    starts = np.r_[0, np.flatnonzero(np.diff(x)) + 1]
    decision = x >= threshold
    probability = x if is_vote else expit(x)
    log_odds = logit(np.clip(probability, clip, 1 - clip))
    keys = ('auc', 'sensitivity', 'specificity', 'balanced_accuracy', 'kappa',
            'calibration_intercept', 'calibration_slope', 'brier', 'prevalence')
    result = {key: np.empty(len(indices)) for key in keys}
    for first in range(0, len(indices), batch):
        block = slice(first, first + batch)
        weight = counts(indices[block], len(x))[:, order]
        positive_weights, negative_weights = weight * y, weight * ~y
        positive, negative = positive_weights.sum(axis=1), negative_weights.sum(axis=1)
        tot = positive + negative
        positive_groups = np.add.reduceat(positive_weights, starts, axis=1)
        negative_groups = np.add.reduceat(negative_weights, starts, axis=1)
        concordance = (positive_groups * (np.cumsum(negative_groups, axis=1) - negative_groups / 2)).sum(axis=1)
        auc = _divide(concordance, positive * negative)
        tp = positive_weights[:, decision].sum(axis=1)
        tn = negative_weights[:, ~decision].sum(axis=1)
        calls = weight[:, decision].sum(axis=1)
        sensitivity = _divide(tp, positive)
        specificity = _divide(tn, negative)
        expected = (positive * calls + negative * (tot - calls)) / tot ** 2
        kappa = _divide((tp + tn) / tot - expected, 1 - expected)
        intercept, slope = _calibration(log_odds, weight, positive, negative, y)
        variation = log_odds.std()
        if variation:
            slope /= variation
        results = (auc, sensitivity, specificity, (sensitivity + specificity) / 2, kappa,
                   intercept, slope, weight @ ((probability - y) ** 2) / tot, positive / tot)
        for key, values in zip(keys, results, strict=True):
            result[key][block] = values
    return result


def interval_accuracy(frame, labels, config, task, is_vote):
    true = labels.loc[frame.index]
    score = frame['score'].to_numpy()
    threshold = float(frame['threshold'].iloc[0])
    clip = config['scoring']['clip_probability']
    settings = config['estimands']
    point = accuracy_metrics(true.array, score, threshold, is_vote=is_vote, clip=clip)
    keep = true.notna().to_numpy()
    if not keep.any():
        return []
    seed = stable_seed(config['master_seed'], 'accuracy', task)
    sample = draws(int(keep.sum()), settings['score_bootstrap'], seed)
    bootstrap = accuracy_draws(true.loc[keep].to_numpy(dtype=bool), score[keep], threshold, sample,
                               is_vote=is_vote, clip=clip)
    output = []
    for metric, values in bootstrap.items():
        lower, upper = percentiles(values, settings['confidence'])
        output.append(dict(estimand=metric, estimate=point[metric], lower=lower, upper=upper,
                           n=point['n'], positive=point['positive'], negative=point['negative']))
    return output
