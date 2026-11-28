"""Training-sample instability, pathology discordance, and context analyses."""

from itertools import combinations

import joblib
import numpy as np
import pandas as pd
from scipy.stats import wilcoxon
from sklearn.metrics import cohen_kappa_score
from threadpoolctl import threadpool_limits

from .attributions import contributions
from .bootstrap import counts, draws, percentiles
from .freeze import verified_frozen_manifest
from .io_geo import load_development_metadata, load_validation_metadata
from .labels import development_labels, validation_labels
from .models import file_hash, fit_estimator, scores as model_scores, stable_seed
from .reliability import _ratio, cosine, donor_matrices, exact_binomial, top_overlap, within_sd
from .scoring import _write_atomic_csv


def across_refit_overlap(indices):
    out = np.zeros(indices.shape[0])
    refits, k = indices.shape[1:]
    denominator = k * refits * (refits - 1) / 2
    for tumor, selections in enumerate(indices):
        frequency = np.unique(selections, return_counts=True)[1]
        out[tumor] = np.sum(frequency * (frequency - 1) / 2) / denominator
    return out


def discordance_points(labels, score, threshold, width, probability, minimum_flip_probability):
    known = ~pd.isna(labels)
    true = np.asarray(labels[known], dtype=bool)
    discordant = (score[known] >= threshold) != true
    gray = np.abs(score[known] - threshold) < width
    a, b = discordant.sum(), (~discordant).sum()
    occupy_a = float(_ratio((gray & discordant).sum(), a))
    occupy_b = float(_ratio((gray & ~discordant).sum(), b))
    above = (probability[known][discordant] >= minimum_flip_probability).sum()
    return {'n': len(true), 'n_discordant': int(a), 'n_concordant': int(b),
            'discordant_occupancy': occupy_a, 'concordant_occupancy': occupy_b,
            'occupancy_ratio': float(_ratio(occupy_a, occupy_b)), 'discordant_flip_above': float(_ratio(above, a))}


def _discordance_intervals(labels, score, tau, delta, probability, own_donor, config, seed):
    settings = config['estimands']
    minimum = settings['discordance_flip_probability']
    width = np.quantile(np.abs(delta), settings['gray_zone_quantile'])
    point = discordance_points(labels, score, tau, width, probability, minimum)
    selected = ~pd.isna(labels)
    known = np.asarray(labels[selected], dtype=bool)
    eligible = score[selected]
    discordant = (eligible >= tau) != known
    count = settings['err_bootstrap']
    pairs = draws(len(delta), count, stable_seed(seed, 'pairs'))
    samples = draws(len(known), count, stable_seed(seed, 'primaries'))
    widths = np.quantile(np.abs(delta)[pairs], settings['gray_zone_quantile'], axis=1)
    is_discordant = discordant[samples]
    occupancy = np.abs(eligible[samples] - tau) < widths[:, None]
    group_a = is_discordant.sum(axis=1)
    group_b = (~is_discordant).sum(axis=1)
    potential, weight = donor_matrices(eligible, tau, delta, own_donor[selected])
    sampled_probability = np.empty_like(occupancy, dtype=float)
    for first in range(0, count, 64):
        batch = slice(first, first + 64)
        frequency = counts(pairs[batch], len(delta))
        numer = frequency @ (potential * weight).T
        denom = frequency @ weight.T
        sampled_probability[batch] = np.take_along_axis(_ratio(numer, denom), samples[batch], axis=1)
    first = _ratio((occupancy & is_discordant).sum(axis=1), group_a)
    second = _ratio((occupancy & ~is_discordant).sum(axis=1), group_b)
    estimates = {'discordant_occupancy': first, 'concordant_occupancy': second,
                 'occupancy_ratio': _ratio(first, second),
                 'discordant_flip_above': _ratio(((sampled_probability >= minimum) & is_discordant).sum(axis=1), group_a)}
    rows = []
    for metric, values in estimates.items():
        lower, upper = percentiles(values, settings['confidence'])
        rows.append(dict(estimand=metric, estimate=point[metric], lower=lower, upper=upper,
                         n=point['n'], n_discordant=point['n_discordant'], n_concordant=point['n_concordant']))
    return rows


def _reader_labels(development, task):
    prefix = task.lower() + ' '
    if task == 'NHG':
        readings = {f'nhg reading {reader}': development[
            [f'nhg reading {reader} {component}' for component in ('tubular', 'pleomorph', 'mitotic')]
        ].apply(pd.to_numeric, errors='coerce').sum(axis=1, min_count=3)
                    for reader in range(1, 4)}
        return {key: value.ge(8).where(value.notna()) for key, value in readings.items()}
    columns = [column for column in development if column.startswith(prefix) and 'reading' in column]
    if task == 'HER2':
        columns.append('her2 clinical status')
    result = {}
    for column in columns:
        value = pd.to_numeric(development[column], errors='coerce')
        if task in ('ER', 'PgR'):
            status = value.ge(2)
        elif task == 'Ki67':
            status = value.gt(20)
        elif 'sish' in column:
            status = value.isin([1, 2, 3])
        elif 'ihc' in column:
            status = value.eq(3).where(value.ne(2))
        else:
            status = value.eq(1)
        result[column] = status.where(value.notna())
    return result


def _reader_context(dev, full_pairs, config):
    settings = config['estimands']
    ci = settings['confidence']
    results = []
    for task in config['tasks']:
        for (column_a, label_a), (column_b, label_b) in combinations(_reader_labels(dev, task).items(), 2):
            known = label_a.notna() & label_b.notna()
            a, b = label_a[known].to_numpy(dtype=bool), label_b[known].to_numpy(dtype=bool)
            if not len(a):
                continue
            index = draws(len(a), settings['score_bootstrap'], stable_seed(config['master_seed'], 'readers', len(a)))
            agreement = (a[index] == b[index]).mean(axis=1)
            fraction_a, fraction_b = a[index].mean(axis=1), b[index].mean(axis=1)
            chance = fraction_a * fraction_b + (1 - fraction_a) * (1 - fraction_b)
            lower, upper = percentiles(_ratio(agreement - chance, 1 - chance), ci)
            results.append(dict(task=task, reader_a=column_a, reader_b=column_b, n=len(a),
                                estimand='kappa', estimate=cohen_kappa_score(a, b), lower=lower, upper=upper))
    n, discordant = len(full_pairs), full_pairs['pam50_discordant'].sum()
    lower, upper = exact_binomial(discordant, n, ci)
    results.append(dict(task='PAM50', reader_a='GEO primary', reader_b='GEO replicate', n=n,
                        estimand='discordance', estimate=discordant / n, lower=lower, upper=upper))
    return results


def _representativeness(metadata, designation, config):
    output = []
    ci = config['estimands']['confidence']
    for group, cohort in metadata.groupby(designation):
        output.append(dict(group=group, characteristic='tumors', value='all', n=len(cohort), estimate=len(cohort)))
        for field in ('age at diagnosis', 'tumor size'):
            values = pd.to_numeric(cohort[field], errors='coerce').dropna().to_numpy()
            if not len(values):
                continue
            index = draws(len(values), config['estimands']['score_bootstrap'],
                          stable_seed(config['master_seed'], 'representativeness', group, field))
            lower, upper = percentiles(np.median(values[index], axis=1), ci)
            output.append(dict(group=group, characteristic=field, value='median', n=len(values),
                               estimate=np.median(values), lower=lower, upper=upper))
        fields = [spec['validation'] for spec in config['tasks'].values()]
        fields += ['lymph node status', 'pam50 subtype', 'endocrine treated', 'chemo treated']
        for field in fields:
            for value, count in cohort[field].value_counts().items():
                lower, upper = exact_binomial(count, len(cohort), ci)
                output.append(dict(group=group, characteristic=field, value=value, n=len(cohort),
                                   count=count, estimate=count / len(cohort), lower=lower, upper=upper))
    return output


def _paired_quality(expression, pairs, val_profiles, config):
    names = expression.columns
    later, earlier = names.get_indexer(pairs['later']), names.get_indexer(pairs['earlier'])
    raw = expression.to_numpy().T
    centroid = raw[names.get_indexer(val_profiles)].mean(axis=0, dtype=np.float64)
    subset = raw[np.r_[earlier, later]].astype(np.float64)
    floor = np.isclose(subset, config['features']['floor'], atol=5e-7, rtol=0).mean(axis=1)
    cor = cosine(subset - subset.mean(axis=1, keepdims=True), centroid - centroid.mean())
    deviations = {'floor_fraction': floor[len(pairs):] - floor[:len(pairs)],
                  'centroid_correlation': cor[len(pairs):] - cor[:len(pairs)]}
    rows = []
    sample = draws(len(pairs), config['estimands']['score_bootstrap'], stable_seed(config['master_seed'], 'order'))
    for proxy, difference in deviations.items():
        p = wilcoxon(difference).pvalue if np.any(difference != 0) else 1.0
        lower, upper = percentiles(np.median(difference[sample], axis=1), config['estimands']['confidence'])
        rows.append(dict(estimand=proxy, n=len(difference), estimate=np.median(difference), lower=lower, upper=upper, p=p))
    return rows


def _fit_refit(family, parameters, dev, labels, sample, config, seed):
    with threadpool_limits(limits=1, user_api='blas'):
        return fit_estimator(family, parameters, dev[sample], labels[sample], config, seed)


def _refit_context(bundle, expression, dev_expression, y, scores, pairs, config, cache):
    development = bundle.inputs(dev_expression.loc[list(bundle.basis.genes)].to_numpy().T)
    earlier = bundle.inputs(expression.loc[list(bundle.basis.genes), pairs['earlier']].to_numpy().T)
    later = bundle.inputs(expression.loc[list(bundle.basis.genes), pairs['later']].to_numpy().T)
    n_refits = config['training_refits'][bundle.family]
    master = stable_seed(config['master_seed'], 'training-refits', bundle.task)
    rng = np.random.default_rng(master)
    cases, controls = np.flatnonzero(y == 1), np.flatnonzero(y == 0)
    samples = [rng.permutation(np.r_[rng.choice(cases, len(cases), replace=True),
                                    rng.choice(controls, len(controls), replace=True)]) for _ in range(n_refits)]
    prediction, top = [], []
    for first in range(0, n_refits, 10):
        checkpoint = cache / f'{bundle.task}--{bundle.family}--{first:03d}.npz'
        if checkpoint.is_file():
            with np.load(checkpoint) as saved:
                prediction.extend(saved['scores'])
                top.extend(saved['top'])
            continue
        with joblib.parallel_config(backend='loky', inner_max_num_threads=1):
            fits = joblib.Parallel(n_jobs=4)(joblib.delayed(_fit_refit)(
                bundle.family, bundle.parameters, development, y, sample, config, stable_seed(master, 'model', i),
            ) for i, sample in enumerate(samples[first:first + 10], start=first))
        batch_scores, batch_top = [], []
        with threadpool_limits(limits=1, user_api='blas'):
            for fitted in fits:
                batch_scores.append(model_scores(fitted, later, config['scoring']['clip_probability']))
                attributed, _ = contributions(fitted, later)
                indices = np.argsort(-np.abs(attributed), axis=1, kind='stable')[:, :config['estimands']['top_k']]
                batch_top.append(indices.astype(np.int32))
        temporary = checkpoint.with_suffix('.tmp')
        with temporary.open('wb') as file:
            np.savez_compressed(file, scores=batch_scores, top=batch_top)
        temporary.replace(checkpoint)
        prediction.extend(batch_scores)
        top.extend(batch_top)
    training_sd = np.asarray(prediction).std(axis=0, ddof=1)
    training_overlap = across_refit_overlap(np.moveaxis(np.asarray(top), 0, 1))
    original_a = contributions(bundle.estimator, earlier)[0]
    original_b = contributions(bundle.estimator, later)[0]
    technical_overlap = top_overlap(original_a, original_b, config['estimands']['top_k'])
    difference = scores.loc[pairs['later'], 'score'].to_numpy() - scores.loc[pairs['earlier'], 'score'].to_numpy()
    settings = config['estimands']
    sample = draws(len(pairs), settings['score_bootstrap'], stable_seed(master, 'between-tumors'))
    score_boot = np.median(training_sd[sample], axis=1)
    tech_boot = within_sd(difference[sample])
    overlap_sample = sample[:settings['gene_bootstrap']]
    point = {'median_training_sd': np.median(training_sd), 'technical_sd': within_sd(difference),
             'training_to_technical_variance': _ratio(np.median(training_sd) ** 2, within_sd(difference) ** 2),
             'median_training_overlap': np.median(training_overlap), 'median_technical_overlap': np.median(technical_overlap)}
    distribution = {'median_training_sd': score_boot, 'technical_sd': tech_boot,
                    'training_to_technical_variance': _ratio(score_boot ** 2, tech_boot ** 2),
                    'median_training_overlap': np.median(training_overlap[overlap_sample], axis=1),
                    'median_technical_overlap': np.median(technical_overlap[overlap_sample], axis=1)}
    results = []
    for metric, value in point.items():
        lower, upper = percentiles(distribution[metric], settings['confidence'])
        results.append(dict(task=bundle.task, model=bundle.family, estimand=metric, n=len(pairs), n_refits=n_refits,
                            estimate=float(value), lower=lower, upper=upper))
    return results


def run_controls(root, config):
    results, work = root / 'results', root / 'work'
    tables = results / 'tables'
    if not (tables / 'reliability.csv').is_file():
        raise SystemExit('Complete reliability before controls')
    manifest = verified_frozen_manifest(root)
    cache = work / 'refits' / file_hash(results / 'frozen_manifest.json')
    cache.mkdir(parents=True, exist_ok=True)
    output = {'discordance': [], 'run_order': [], 'reader_context': [], 'representativeness': [], 'training_refits': []}
    pair_table = pd.read_csv(tables / 'pair_qc.csv')
    pairs = pair_table.loc[pair_table['passes_qc']]
    comparable = pairs.loc[pairs['type'].eq('new_library') & pairs['platform'].eq('same') & ~pairs['mixed']]
    validation = load_validation_metadata(root, config)
    development = load_development_metadata(root, config)
    expression = pd.read_parquet(work / 'val.parquet')
    primaries = expression.columns[~expression.columns.str.endswith('repl')]
    subset = validation.loc[primaries]
    groups = pd.Series(np.where(subset.index.isin(pair_table['primary']), 'replicated', 'non_replicated'), index=subset.index)
    output['representativeness'] = _representativeness(subset, groups, config)
    output['reader_context'] = _reader_context(development, pair_table, config)
    output['run_order'] = _paired_quality(expression, pairs, primaries, config)
    labels = validation_labels(subset, config)
    own_donor = pd.Index(pairs['primary']).get_indexer(primaries)
    scores = pd.read_parquet(results / 'scores.parquet')
    propensity = pd.read_parquet(results / 'reclassification.parquet')
    dev_expression = pd.read_parquet(work / 'dev.parquet')
    dev_labels = development_labels(development, config).loc[dev_expression.columns]
    for task in config['tasks']:
        for model in ('ridge', 'gbt'):
            key = '--'.join((task, model, 'R-rank', 'primary'))
            frame = scores.loc[scores['bundle'].eq(key)].set_index('sample')
            if model == 'ridge':
                s = frame.loc[primaries, 'score'].to_numpy()
                d = frame.loc[pairs['later'], 'score'].to_numpy() - frame.loc[pairs['earlier'], 'score'].to_numpy()
                probability = propensity.loc[propensity['bundle'].eq(key)].set_index('sample').loc[primaries, 'flip_probability']
                rows = _discordance_intervals(labels[task].array, s, frame['threshold'].iloc[0], d, probability.to_numpy(),
                                              own_donor, config, stable_seed(config['master_seed'], 'discordance', task))
                output['discordance'].extend(dict(task=task, **row) for row in rows)
            if len(comparable):
                differences = frame.loc[comparable['later'], 'score'].to_numpy() - frame.loc[comparable['earlier'], 'score'].to_numpy()
                setting = config['estimands']
                sampled = draws(len(comparable), setting['score_bootstrap'], stable_seed(config['master_seed'], 'same-platform-order'))
                lower, upper = percentiles(np.median(differences[sampled], axis=1), setting['confidence'])
                output['run_order'].append(dict(task=task, model=model, estimand='same_platform_new_library_bias',
                                                n=len(comparable), estimate=np.median(differences), lower=lower, upper=upper, p=np.nan))
            bundle = joblib.load(root / manifest['bundles'][key]['path'])
            output['training_refits'].extend(_refit_context(bundle, expression, dev_expression,
                                                           dev_labels[task].to_numpy(), frame, pairs, config, cache))
    for name, records in output.items():
        _write_atomic_csv(pd.DataFrame(records), tables / f'{name}.csv')
    return {key: len(rows) for key, rows in output.items()}
