"""Development feature selection and per-profile model representations."""

from dataclasses import dataclass

import numpy as np
from scipy.stats import rankdata


def unit_ranks(values):
    values = np.asarray(values)
    if values.shape[-1] < 2:
        raise ValueError('Rank representation requires at least two features')
    return (rankdata(values, method='average', axis=-1) - 1) / (values.shape[-1] - 1)


@dataclass(frozen=True)
class Basis:
    genes: tuple[str, ...]
    filtered: tuple[str, ...]
    panel: tuple[str, ...]
    modeled: tuple[str, ...]
    indices: np.ndarray
    means: dict[str, np.ndarray]
    scales: dict[str, np.ndarray]

    def transform(self, values, representation, genes=None, *, standardize=True):
        values = np.asarray(values)
        if values.shape[-1] != len(self.genes):
            raise ValueError('Input does not match the frozen shared gene universe')
        if representation not in self.means:
            raise ValueError(f'Unknown expression representation {representation!r}')
        positions = np.arange(len(self.panel))
        if genes is not None and tuple(genes) != self.panel:
            gene_positions = {gene: i for i, gene in enumerate(self.modeled)}
            positions = [gene_positions[gene] for gene in genes]
        if representation == 'R-rank':
            values = unit_ranks(values)
        selected = values[..., self.indices[positions]].astype(np.float64, copy=False)
        if standardize:
            selected = (selected - self.means[representation][positions]) / self.scales[representation][positions]
        return selected


def fit_features(development, config, supplementary_genes=()):
    settings = config['features']
    dev = development.sort_index()
    genes = tuple(dev.index)
    raw = np.array(dev.to_numpy().T, dtype=np.float64, order='C')
    filtered = np.flatnonzero(np.median(raw, axis=0) >= settings['median_minimum'])
    if len(filtered) < settings['panel_size']:
        raise ValueError('Too few genes pass the development median filter')
    order = np.argsort(-raw[:, filtered].var(axis=0), kind='stable')
    panel_indices = filtered[order[:settings['panel_size']]]
    panel = tuple(genes[i] for i in panel_indices)
    modeled = tuple(dict.fromkeys((*panel, *supplementary_genes)))
    indices = np.array([dev.index.get_loc(gene) for gene in modeled])
    development_values = {'R-rank': unit_ranks(raw)[:, indices], 'R-log': raw[:, indices]}
    means = {key: value.mean(axis=0) for key, value in development_values.items()}
    scales = {key: np.where(value.std(axis=0) > 0, value.std(axis=0), 1) for key, value in development_values.items()}
    return Basis(genes, tuple(genes[i] for i in filtered), panel, modeled, indices, means, scales)
