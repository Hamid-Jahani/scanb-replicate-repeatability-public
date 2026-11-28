"""Disjoint top-scoring expression order rules."""

import numpy as np


def fit_rules(values, labels, k):
    values = np.asarray(values)
    labels = np.asarray(labels, dtype=bool)
    n_genes = values.shape[1]
    if 2 * k > n_genes or labels.all() or not labels.any():
        raise ValueError('kTSP requires both classes and two features per disjoint rule')
    weights = np.where(labels, 1 / labels.sum(), -1 / (~labels).sum())
    scores = np.empty((n_genes, n_genes), dtype=np.float64)
    for start in range(0, n_genes, 16):
        stop = min(start + 16, n_genes)
        votes = values[:, start:stop, None] > values[:, None, :]
        scores[start:stop] = np.einsum('i,ijk->jk', weights, votes)
    scores[np.diag_indices(n_genes)] = -np.inf

    used = set()
    rules = []
    for flat_index in np.argsort(-np.round(scores, 13), axis=None, kind='stable'):
        left, right = divmod(int(flat_index), n_genes)
        if left != right and left not in used and right not in used:
            rules.append((left, right))
            used.update((left, right))
            if len(rules) == k:
                return np.asarray(rules, dtype=np.int32)
    raise RuntimeError('Could not construct the requested number of disjoint rules')


def rule_votes(values, rules):
    return values[:, rules[:, 0]] > values[:, rules[:, 1]]
