"""Reciprocal top-neighbor identity check over development-filtered genes."""

import numpy as np
import pandas as pd
from scipy.stats import rankdata
from threadpoolctl import threadpool_limits

from .features import fit_features


def identity_check(expression, pairs):
    samples = expression.columns
    primary = samples.get_indexer(pairs['primary'])
    replicate = samples.get_indexer(pairs['replicate'])
    checked = np.r_[primary, replicate]
    if (checked < 0).any():
        raise ValueError('Pair profiles are missing from the QC expression matrix')

    values = np.array(expression.to_numpy().T, order='C')
    ranks = np.empty(values.shape, dtype=np.float64)
    for start in range(0, len(values), 128):
        rank = rankdata(values[start:start + 128], axis=1)
        rank -= rank.mean(axis=1, keepdims=True)
        norm = np.linalg.norm(rank, axis=1, keepdims=True)
        if not norm.all():
            raise ValueError('A constant profile has no Spearman correlation')
        ranks[start:start + len(rank)] = rank / norm

    with threadpool_limits(limits=6, user_api='blas'):
        correlations = ranks[checked] @ ranks.T
    rows = np.arange(len(checked))
    correlations[rows, checked] = -np.inf
    best = correlations.argmax(axis=1)
    maxima = correlations[rows, best]
    unique = np.isclose(correlations, maxima[:, None], rtol=0, atol=1e-12).sum(axis=1) == 1
    n = len(pairs)
    return pairs.assign(
        primary_neighbor=samples[best[:n]],
        replicate_neighbor=samples[best[n:]],
        primary_neighbor_spearman=maxima[:n].clip(-1, 1),
        replicate_neighbor_spearman=maxima[n:].clip(-1, 1),
        partner_spearman=correlations[rows[:n], replicate].clip(-1, 1),
        passes_qc=unique[:n] & unique[n:] & (best[:n] == replicate) & (best[n:] == primary),
    )


def run_qc(root, config):
    from .cli import require_tag

    require_tag(root, 'protocol-v1')
    path = root / 'results/tables/pair_qc.csv'
    work = root / 'work'
    receipt = work / 'qc_inputs.json'
    inputs = (work / 'ingest.json').read_text(encoding='utf-8')
    if path.is_file() and receipt.is_file() and receipt.read_text(encoding='utf-8') == inputs:
        return pd.read_csv(path)
    development = pd.read_parquet(work / 'dev.parquet')
    features = fit_features(development, config)
    validation = pd.read_parquet(work / 'val.parquet')
    floor = config['features']['floor']
    for matrix in (development, validation):
        if not np.isclose(matrix.to_numpy().min(), floor, atol=5e-7, rtol=0):
            raise ValueError('Deposited expression minimum differs from the protocol floor')
    expression = validation.loc[list(features.filtered)]
    pairs = pd.read_csv(work / 'pairs.csv')
    result = identity_check(expression, pairs)
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_suffix('.tmp')
    result.to_csv(temporary, index=False, float_format='%.16g')
    temporary.replace(path)
    receipt.write_text(inputs, encoding='utf-8')
    return result
