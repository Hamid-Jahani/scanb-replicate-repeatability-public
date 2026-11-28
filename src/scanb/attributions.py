"""Local log-odds margin contributions and their additivity checks."""

import numpy as np

from .models import load_booster, margin


def contributions(model, inputs):
    if model.family == 'gbt':
        from xgboost import DMatrix

        output = load_booster(model).predict(DMatrix(inputs, nthread=1), pred_contribs=True).astype(np.float64)
        return output[:, :-1], output[:, -1]
    if model.family == 'ktsp':
        raise ValueError('kTSP explanations are rule votes')
    return inputs * model.weights, np.full(len(inputs), model.intercept)


def verify_additivity(model, inputs, tolerance):
    values, offset = contributions(model, inputs)
    difference = np.abs(values.sum(axis=1) + offset - margin(model, inputs))
    if difference.max(initial=0) > tolerance:
        raise ValueError(f'{model.family} attribution sum differs from margin by {difference.max()}')
    return values
