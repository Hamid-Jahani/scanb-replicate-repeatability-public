"""Shared-resample model contrasts and the full ridge regularization path."""

from itertools import combinations
import json

import joblib
import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score
from threadpoolctl import threadpool_limits

from .bootstrap import bootstrap_err, counts, draws, percentiles
from .io_geo import load_development_metadata, load_validation_metadata
from .labels import development_labels, validation_labels
from .models import _folds, stable_seed
from .reliability import (PairedScores, _ratio, donor_matrices, reclassification_probability,
                          top_overlap, within_sd)
from .scoring import _write_atomic_csv


CONTRAST_FAMILIES = ('single_gene', 'ridge', 'elastic_net', 'gbt')


def _contrast_samples(data, pair_indices, reference_indices, recipients, err_repeats):
    d = data.later - data.earlier
    sigma = within_sd(d[pair_indices])
    sd = np.fromiter((data.reference[index].std(ddof=1) for index in reference_indices),
                     dtype=float, count=len(reference_indices))
    flip, weight = donor_matrices(data.cohort, data.threshold, d, data.own_cohort)
    err = bootstrap_err(flip, weight, pair_indices[:err_repeats], recipients)
    point = {'sigma_w_over_sd_t': float(_ratio(within_sd(d), data.reference.std(ddof=1))),
             'err': np.nanmean(reclassification_probability(flip, weight))}
    return point, {'sigma_w_over_sd_t': _ratio(sigma, sd), 'err': err}


def _shared_indices(data, config, seed):
    settings = config['estimands']
    return (draws(len(data.earlier), settings['score_bootstrap'], stable_seed(seed, 'pairs')),
            draws(len(data.reference), settings['score_bootstrap'], stable_seed(seed, 'reference')),
            draws(len(data.cohort), settings['err_bootstrap'], stable_seed(seed, 'cohort')),
            settings['err_bootstrap'])


def paired_model_contrast(first, second, config, seed):
    shared = _shared_indices(first, config, seed)
    a, bootstrap_a = _contrast_samples(first, *shared)
    b, bootstrap_b = _contrast_samples(second, *shared)
    ci = config['estimands']['confidence']
    return {key: (a[key] - b[key], *percentiles(bootstrap_a[key] - bootstrap_b[key], ci)) for key in a}


def _paired_scores(frame, pairs, primaries, reference):
    score = frame['score']
    return PairedScores(score.loc[pairs['earlier']].to_numpy(), score.loc[pairs['later']].to_numpy(),
                        score.loc[primaries].to_numpy(), score.loc[reference].to_numpy(),
                        pd.Index(pairs['primary']).get_indexer(primaries), float(frame['threshold'].iloc[0]))


def _auc_interval(y, scores, repeats, seed, ci):
    order = np.argsort(scores, kind='stable')
    sorted_labels = y[order].astype(bool)
    starts = np.r_[0, np.flatnonzero(np.diff(scores[order])) + 1]
    samples = draws(len(y), repeats, seed)
    values = np.empty(repeats)
    for first in range(0, repeats, 128):
        block = slice(first, first + 128)
        frequency = counts(samples[block], len(y))[:, order]
        positive = np.add.reduceat(frequency * sorted_labels, starts, axis=1)
        negative = np.add.reduceat(frequency * ~sorted_labels, starts, axis=1)
        values[block] = _ratio((positive * (np.cumsum(negative, axis=1) - negative / 2)).sum(axis=1),
                               positive.sum(axis=1) * negative.sum(axis=1))
    return roc_auc_score(y, scores), *percentiles(values, ci)


def _development_path(cache, config, y, task, representation):
    seed = stable_seed(config['master_seed'], task, 'ridge', 'primary')
    directory = cache / '--'.join((task, 'ridge', representation, 'primary'))
    outer = config['cross_validation']['outer']
    n_candidates = config['models']['ridge']['c_grid']['size']
    values = np.zeros((n_candidates, len(y)))
    for fold, (_, test) in enumerate(_folds(y, outer, stable_seed(seed, 'outer'))):
        entry = json.loads((directory / f'outer-{fold:02d}.json').read_text(encoding='utf-8'))
        values[:, test] += np.asarray(entry['predicted'])
    return values / outer['repeats']


def run_compare(root, config):
    results, work = root / 'results', root / 'work'
    tables = results / 'tables'
    if not (tables / 'reliability.csv').is_file():
        raise SystemExit('Run reliability before compare')
    from .freeze import verified_frozen_manifest

    frozen = verified_frozen_manifest(root)
    scores = pd.read_parquet(results / 'scores.parquet')
    table = pd.read_csv(tables / 'pair_qc.csv')
    pairs = table.loc[table['passes_qc']]
    unique = pd.Index(scores['sample'].unique())
    primaries = unique[~unique.str.endswith('repl')]
    reference = primaries[~primaries.isin(table['primary'])]
    dev_samples = pd.read_parquet(work / 'dev.parquet').columns
    dev = development_labels(load_development_metadata(root, config), config).loc[dev_samples]
    val = validation_labels(load_validation_metadata(root, config).loc[primaries], config)
    expression = pd.read_parquet(work / 'val.parquet', columns=list(pd.Index(pairs['earlier']).union(pairs['later'])))
    contrast_rows, path_rows = [], []
    settings = config['estimands']
    master, ci = config['master_seed'], settings['confidence']
    with threadpool_limits(limits=2, user_api='blas'):
        for task, task_scores in scores.groupby('task', sort=False):
            for representation, configurations in task_scores.groupby('representation', sort=False):
                settings_key = dict(task=task, representation=representation, n_pairs=len(pairs), n_primaries=len(primaries))
                families = configurations.loc[configurations['analysis'].eq('primary') & configurations['model'].isin(CONTRAST_FAMILIES)]
                by_model = {family: _paired_scores(frame.set_index('sample'), pairs, primaries, reference)
                            for family, frame in families.groupby('model')}
                seed = stable_seed(master, 'compare', 'qc')
                shared = _shared_indices(by_model['ridge'], config, seed)
                estimates = {key: _contrast_samples(data, *shared) for key, data in by_model.items()}
                for a, b in combinations(CONTRAST_FAMILIES, 2):
                    point_a, sample_a = estimates[a]
                    point_b, sample_b = estimates[b]
                    for metric in point_a:
                        lower, upper = percentiles(sample_a[metric] - sample_b[metric], ci)
                        contrast_rows.append(dict(**settings_key, model_a=a, model_b=b, estimand=metric,
                                                  estimate=point_a[metric] - point_b[metric], lower=lower, upper=upper))

                for key, frame in configurations.loc[configurations['analysis'].str.startswith('path_')].groupby('bundle'):
                    frame = frame.set_index('sample')
                    candidate = int(frame['analysis'].iat[0].removeprefix('path_'))
                    artifact = root / frozen['bundles'][key]['path']
                    bundle = joblib.load(artifact)
                    if candidate == 0:
                        oof = _development_path(artifact.parent, config, dev[task].to_numpy(), task, representation)
                        ordered = expression.loc[list(bundle.basis.genes)]
                        early = bundle.inputs(ordered.loc[:, pairs['earlier']].to_numpy().T)
                        late = bundle.inputs(ordered.loc[:, pairs['later']].to_numpy().T)
                    data = _paired_scores(frame, pairs, primaries, reference)
                    points, simulations = _contrast_samples(data, *shared)
                    repeat = top_overlap(early * bundle.estimator.weights, late * bundle.estimator.weights, settings['top_k'])
                    overlap_idx = draws(len(repeat), settings['gene_bootstrap'], stable_seed(seed, 'overlap'))
                    all_estimates = {name: (value, *percentiles(simulations[name], ci)) for name, value in points.items()}
                    all_estimates['top_10_overlap'] = np.median(repeat), *percentiles(np.median(repeat[overlap_idx], axis=1), ci)
                    y = val[task].dropna()
                    auc_seed = stable_seed(seed, 'auc', task)
                    all_estimates['validation_auc'] = _auc_interval(y.to_numpy(dtype=int), frame.loc[y.index, 'score'].to_numpy(),
                                                                      settings['score_bootstrap'], auc_seed, ci)
                    all_estimates['development_auc'] = _auc_interval(dev[task].to_numpy(), oof[candidate],
                                                                       settings['score_bootstrap'], auc_seed, ci)
                    denominators = {'validation_auc': len(y), 'development_auc': len(dev), 'err': len(primaries)}
                    for metric, (estimate, lower, upper) in all_estimates.items():
                        n = denominators.get(metric, len(pairs))
                        path_rows.append(dict(**settings_key, c=bundle.parameters['C'], estimand=metric, n=n,
                                              estimate=estimate, lower=lower, upper=upper))
    _write_atomic_csv(pd.DataFrame(path_rows), tables / 'ridge_path.csv')
    _write_atomic_csv(pd.DataFrame(contrast_rows), tables / 'model_contrasts.csv')
    return len(path_rows), len(contrast_rows)
