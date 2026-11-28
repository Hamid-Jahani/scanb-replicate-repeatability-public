"""Score, decision, and explanation repeatability for fixed classifiers."""

from dataclasses import dataclass
import warnings

import numpy as np
import pandas as pd
from scipy.stats import beta, rankdata
from sklearn.model_selection import StratifiedKFold
from threadpoolctl import threadpool_limits

from .accuracy import interval_accuracy
from .bootstrap import bootstrap_err, counts, draws, percentiles
from .io_geo import load_validation_metadata
from .labels import validation_labels
from .models import stable_seed
from .scoring import _write_atomic_csv, calibration_intercept, load_attributions


def within_sd(difference):
    return np.sqrt(np.mean(np.square(difference), axis=-1) / 2)


def _ratio(numerator, denominator):
    numerator, denominator = np.broadcast_arrays(numerator, denominator)
    return np.divide(numerator, denominator, out=np.full(numerator.shape, np.nan), where=denominator != 0)


def icc_one_way(earlier, later):
    earlier, later = np.asarray(earlier), np.asarray(later)
    msb = 2 * np.var((earlier + later) / 2, axis=-1, ddof=1)
    msw = within_sd(later - earlier) ** 2
    return _ratio(msb - msw, msb + msw)


def exact_binomial(events, n, confidence):
    if n == 0:
        return np.nan, np.nan
    tail = (1 - confidence) / 2
    lower = beta.ppf(tail, events, n - events + 1) if events else 0.0
    upper = beta.ppf(1 - tail, events + 1, n - events) if events < n else 1.0
    return float(lower), float(upper)


def flip_counts(earlier, later, threshold, confidence):
    early = np.asarray(earlier) >= threshold
    late = np.asarray(later) >= threshold
    up = int((~early & late).sum())
    down = int((early & ~late).sum())
    lower, upper = exact_binomial(up + down, len(early), confidence)
    return dict(n_flips=up + down, up=up, down=down, lower=lower, upper=upper)


def donor_matrices(scores, threshold, differences, own_donor, *, pair_means=None, bandwidth=None):
    scores = np.asarray(scores)
    difference = np.asarray(differences)
    original = scores[:, None] >= threshold
    plus = ((scores[:, None] + difference) >= threshold) != original
    minus = ((scores[:, None] - difference) >= threshold) != original
    flip = (plus.astype(float) + minus) / 2
    if bandwidth is None:
        weight = np.ones_like(flip)
    elif bandwidth > 0:
        power = -.5 * ((scores[:, None] - pair_means) / bandwidth) ** 2
        matches = np.asarray(own_donor) >= 0
        rows = np.flatnonzero(matches)
        power[rows, np.asarray(own_donor)[rows]] = -np.inf
        with np.errstate(invalid='ignore'):
            weight = np.nan_to_num(np.exp(power - power.max(axis=1, keepdims=True)))
    else:
        weight = (scores[:, None] == pair_means).astype(float)
    matches = np.asarray(own_donor) >= 0
    rows = np.flatnonzero(matches)
    weight[rows, np.asarray(own_donor)[rows]] = 0
    return flip, weight


def reclassification_probability(flip, weight):
    return _ratio((flip * weight).sum(axis=-1), weight.sum(axis=-1))


def top_overlap(first, second, k):
    first, second = np.asarray(first), np.asarray(second)
    k = min(k, first.shape[-1])
    if k < 1:
        raise ValueError('Top attribution overlap requires at least one feature')
    a = np.argsort(-np.abs(first), axis=-1, kind='stable')[..., :k]
    b = np.argsort(-np.abs(second), axis=-1, kind='stable')[..., :k]
    return (a[..., :, None] == b[..., None, :]).sum(axis=(-1, -2)) / k


def cosine(first, second):
    return _ratio(np.sum(first * second, axis=-1),
                  np.linalg.norm(first, axis=-1) * np.linalg.norm(second, axis=-1))


def noise_shares(attributions, difference, repeats, seed, confidence):
    centered = difference - difference.mean()
    point = _ratio(centered @ attributions, centered @ centered)
    index = draws(len(difference), repeats, seed)
    weight = counts(index, len(difference))
    mean = (weight @ difference) / len(difference)
    covariance = (weight * (difference - mean[:, None])) @ attributions
    variance = weight @ (difference ** 2) - len(difference) * mean ** 2
    with warnings.catch_warnings():
        warnings.simplefilter('ignore', RuntimeWarning)
        tail = (1 - confidence) / 2
        lower, upper = np.nanquantile(_ratio(covariance, variance[:, None]), [tail, 1 - tail], axis=0)
    return point, lower, upper


def _rho(first, second):
    a = rankdata(first, axis=-1)
    b = rankdata(second, axis=-1)
    a -= a.mean(axis=-1, keepdims=True)
    b -= b.mean(axis=-1, keepdims=True)
    return cosine(a, b)


def score_metrics(earlier, later, reference_sd, threshold, config):
    settings = config['estimands']
    difference, means = later - earlier, (later + earlier) / 2
    absolute, margin = np.abs(difference), np.abs(means - threshold)
    median = np.median(difference, axis=-1)
    conventional = within_sd(difference)
    robust = settings['mad_scale'] * np.median(np.abs(difference - median[..., None]), axis=-1) / np.sqrt(2)
    lower, upper = np.quantile(difference, settings['limits_quantiles'], axis=-1)
    width = np.quantile(absolute, settings['gray_zone_quantile'], axis=-1)
    groups = settings['margin_strata']
    cuts = np.quantile(margin, np.arange(1, groups) / groups, axis=-1)
    group = np.sum(margin[None, ...] > cuts[..., None], axis=0)
    with warnings.catch_warnings():
        warnings.simplefilter('ignore', RuntimeWarning)
        tails = [np.nanquantile(np.where(group == g, absolute, np.nan), settings['gray_zone_quantile'], axis=-1)
                 for g in range(groups)]
        icc = icc_one_way(earlier, later)
    return {
        'sigma_w': conventional, 'sigma_w_robust': robust, 'tail_index': _ratio(robust, conventional),
        'bias': median, 'loa_lower': lower, 'loa_upper': upper,
        'q95_abs_d': np.quantile(absolute, settings['repeatability_quantile'], axis=-1),
        'sigma_w_over_sd_t': _ratio(conventional, reference_sd), 'sd_t': reference_sd,
        'icc_1_1': icc, 'icc_pop': 1 - _ratio(conventional ** 2, reference_sd ** 2),
        'margin_spearman': _rho(absolute, margin), 'gray_zone_half_width': width,
        **{f'margin_tertile_{g + 1}_q90': tail for g, tail in enumerate(tails)},
    }


@dataclass(frozen=True)
class PairedScores:
    earlier: np.ndarray
    later: np.ndarray
    cohort: np.ndarray
    reference: np.ndarray
    own_cohort: np.ndarray
    threshold: float


def pair_estimates(data, config, seed, *, bootstrap=True, kernel=False):
    earlier, later, cohort, reference, own_cohort, threshold = (
        data.earlier, data.later, data.cohort, data.reference, data.own_cohort, data.threshold,
    )
    settings = config['estimands']
    ci = settings['confidence']
    reference_sd = reference.std(ddof=1)
    n = len(earlier)
    if n == 0:
        return {}, np.full(len(cohort), np.nan)
    estimates = score_metrics(earlier, later, reference_sd, threshold, config)
    width = estimates['gray_zone_half_width']
    estimates['gray_zone_occupancy'] = (np.abs(cohort - threshold) < width).mean()
    estimates['gray_zone_width'] = 2 * width
    differences = later - earlier
    means = (later + earlier) / 2
    bandwidth = settings['donor_kernel_bandwidth_sd'] * reference_sd if kernel else None
    matrices = donor_matrices(cohort, threshold, differences, own_cohort, pair_means=means, bandwidth=bandwidth)
    probability = reclassification_probability(*matrices)
    estimates['err'] = np.mean(probability[np.isfinite(probability)]) if np.isfinite(probability).any() else np.nan
    prediction = reclassification_probability(*donor_matrices(
        earlier, threshold, differences, np.arange(n), pair_means=means, bandwidth=bandwidth,
    ))
    estimates['predicted_pair_flip_rate'] = np.mean(prediction[np.isfinite(prediction)]) if np.isfinite(prediction).any() else np.nan
    intervals = {}
    if bootstrap and n > 1:
        repeats = settings['score_bootstrap']
        pair_draw = draws(n, repeats, stable_seed(seed, 'pair'))
        ref_draw = draws(len(reference), repeats, stable_seed(seed, 'reference'))
        ref_sd = np.array([reference[index].std(ddof=1) for index in ref_draw])
        sampled = score_metrics(earlier[pair_draw], later[pair_draw], ref_sd, threshold, config)
        for key, values in sampled.items():
            intervals[key] = percentiles(values, ci)
        primary_draw = draws(len(cohort), repeats, stable_seed(seed, 'primaries'))
        occupancies = np.fromiter(((np.abs(cohort[idx] - threshold) < w).mean()
                                  for idx, w in zip(primary_draw, sampled['gray_zone_half_width'], strict=True)),
                                 dtype=float, count=repeats)
        intervals['gray_zone_occupancy'] = percentiles(occupancies, ci)
        intervals['gray_zone_width'] = percentiles(2 * sampled['gray_zone_half_width'], ci)
        err_repeats = settings['err_bootstrap']
        matched = pair_draw[:err_repeats]
        intervals['err'] = percentiles(bootstrap_err(*matrices, matched, primary_draw[:err_repeats]), ci)
        earlier_matrices = donor_matrices(earlier, threshold, differences, np.arange(n), pair_means=means, bandwidth=bandwidth)
        independent_targets = draws(n, err_repeats, stable_seed(seed, 'target-pairs'))
        intervals['predicted_pair_flip_rate'] = percentiles(bootstrap_err(
            *earlier_matrices, matched, independent_targets,
        ), ci)
    flips = flip_counts(earlier, later, threshold, ci)
    estimates.update(flip_rate=flips['n_flips'] / n, n_flips=flips['n_flips'], flips_up=flips['up'], flips_down=flips['down'])
    intervals['flip_rate'] = flips['lower'], flips['upper']
    return {key: (float(value), *intervals.get(key, (np.nan, np.nan))) for key, value in estimates.items()}, probability


def crossfit_offset(scores, labels, reference_mask, folds, seed):
    eligible = np.flatnonzero(reference_mask & labels.notna().to_numpy())
    y = labels.iloc[eligible].astype(int).to_numpy()
    calibrated = scores + calibration_intercept(y, scores[eligible])
    splitter = StratifiedKFold(n_splits=folds, shuffle=True, random_state=seed)
    for fit, holdout in splitter.split(eligible, y):
        offset = calibration_intercept(y[fit], scores[eligible[fit]])
        calibrated[eligible[holdout]] = scores[eligible[holdout]] + offset
    return calibrated


def _attribution_pairs(profiles, values, pairs, matches, k_values, config, seed, model):
    earlier = values[profiles.get_indexer(pairs['earlier'])]
    later = values[profiles.get_indexer(pairs['later'])]
    positions = profiles.get_indexer(matches.reindex(pairs['primary'])['match'])
    valid = positions >= 0
    matched = values[positions[valid]]
    observed = later[valid]
    metrics = []
    if model == 'ktsp':
        metrics.append(('rule_agreement', (earlier == later).mean(axis=1), 'replicate'))
        metrics.append(('rule_agreement', (observed == matched).mean(axis=1), 'matched'))
    else:
        metrics.append(('cosine', cosine(earlier, later), 'replicate'))
        metrics.append(('cosine', cosine(observed, matched), 'matched'))
        for k in k_values:
            repeat = top_overlap(earlier, later, k)
            floor = top_overlap(observed, matched, k)
            metrics.extend([(f'top_{k}_overlap', repeat, 'replicate'), (f'top_{k}_overlap', floor, 'matched'),
                            (f'top_{k}_overlap', repeat[valid] - floor, 'paired_contrast')])
        metrics.append(('cosine', cosine(earlier, later)[valid] - cosine(observed, matched), 'paired_contrast'))

    output = []
    for name, sample, comparison in metrics:
        observed = sample[np.isfinite(sample)]
        n = len(observed)
        if n:
            index = draws(n, config['estimands']['gene_bootstrap'], stable_seed(seed, comparison, n))
            lower, upper = percentiles(np.median(observed[index], axis=1), config['estimands']['confidence'])
            estimate = np.median(observed)
        else:
            estimate = lower = upper = np.nan
        output.append(dict(estimand=name, comparison=comparison, n_pairs=n,
                           estimate=estimate, lower=lower, upper=upper))
    return output


def _metrics_rows(frame, pairs, primaries, reference, score, threshold, seed, config, descriptors, *, kernel=False):
    pool = pd.Index(pairs['primary'])
    earliest = score[frame.index.get_indexer(pairs['earlier'])]
    latest = score[frame.index.get_indexer(pairs['later'])]
    primary_score = score[frame.index.get_indexer(primaries)]
    ref_score = score[frame.index.get_indexer(reference)]
    data = PairedScores(earliest, latest, primary_score, ref_score, pool.get_indexer(primaries), threshold)
    metrics, probability = pair_estimates(data, config, seed, kernel=kernel)
    rows = [dict(**descriptors, estimand=key, estimate=estimate, lower=lower, upper=upper,
                 n_pairs=len(pairs), n_primaries=len(primaries)) for key, (estimate, lower, upper) in metrics.items()]
    return rows, probability


def run_reliability(root, config):
    results = root / 'results'
    tables = results / 'tables'
    work = root / 'work'
    if not (work / 'score_inputs.json').is_file():
        raise SystemExit('Complete the frozen score stage before reliability')
    scores = pd.read_parquet(results / 'scores.parquet')
    pairs = pd.read_csv(tables / 'pair_qc.csv')
    passed = pairs.loc[pairs['passes_qc']]
    metadata = load_validation_metadata(root, config)
    labels = validation_labels(metadata, config)
    matches = pd.read_csv(tables / 'explanation_matches.csv')
    scenarios = [('qc', passed), ('all_pairs', pairs)]
    scenarios += [(kind, passed.loc[passed['type'].eq(kind) & ~passed['mixed']])
                  for kind in ('new_library', 'resequenced')]
    scenarios += [(platform, passed.loc[passed['platform'].eq(platform)]) for platform in ('same', 'cross')]
    scenarios.append(('mixed', passed.loc[passed['mixed']]))
    rows, descriptors, pflip, accuracies, shares = [], [], [], [], []
    master = config['master_seed']
    k = config['estimands']['top_k']
    shared_inputs = {}
    with threadpool_limits(limits=2, user_api='blas'):
        for key, frame in scores.groupby('bundle', sort=False):
            frame = frame.set_index('sample')
            current = frame.iloc[0]
            if current['analysis'].startswith('path_'):
                continue
            annot = {column: current[column] for column in ('task', 'model', 'representation', 'analysis')}
            annot['bundle'] = key
            raw = frame['score'].to_numpy()
            tau = float(current['threshold'])
            primaries = frame.index[~frame.index.str.endswith('repl')]
            reference = primaries[~primaries.isin(pairs['primary'])]
            accuracies.extend(dict(**annot, **row) for row in interval_accuracy(
                frame.loc[primaries], labels[current['task']], config, current['task'], current['model'] == 'ktsp',
            ))
            is_main = current['representation'] == 'R-rank' and current['analysis'] == 'primary'
            is_ridge = current['model'] == 'ridge'
            selections = [(name, subset, raw, tau, False) for name, subset in (scenarios if is_main else scenarios[:1])]
            if is_main and is_ridge:
                task_labels = labels.loc[frame.index, current['task']]
                calibrated = crossfit_offset(raw, task_labels, frame.index.isin(reference),
                                             config['cross_validation']['outer']['folds'], stable_seed(master, 'recalibration'))
                updated = frame.assign(score=calibrated).loc[primaries]
                accuracies.extend(dict(**{**annot, 'analysis': 'recalibrated_not_frozen'}, **row)
                                  for row in interval_accuracy(updated, labels[current['task']], config,
                                                               current['task'], False))
                selections.extend([
                    ('recalibrated_not_frozen', passed, calibrated, tau, False),
                    ('zero_threshold', passed, raw, config['scoring']['sensitivity_threshold'], False),
                    ('kernel_err', passed, raw, tau, True),
                ])
                pair_labels = labels.loc[passed['primary'], current['task']]
                for code in (0, 1):
                    selected = pair_labels.eq(code).fillna(False).to_numpy(dtype=bool)
                    selections.append((f'exploratory_pathology_{code}', passed.loc[selected], raw, tau, False))
            bundle_matches = matches.loc[matches['bundle'].eq(key)].set_index('primary')
            attributed = None
            cache = work / 'attributions' / f'{key}.npz'
            if current['model'] != 'majority' and cache.is_file():
                samples, values, genes, _ = load_attributions(cache, shared_inputs)
                attributed = pd.Index(samples), values, genes
            for scenario, subset, observed, threshold, kernel in selections:
                info = dict(**annot, scenario=scenario)
                seed = stable_seed(master, 'reliability', scenario)
                metric, probability = _metrics_rows(frame, subset, primaries, reference, observed, threshold,
                                                    seed, config, info, kernel=kernel)
                rows.extend(metric)
                if scenario == 'qc':
                    pflip.append(pd.DataFrame(dict(**annot, sample=primaries, flip_probability=probability)))
                if attributed is not None and len(subset) and scenario in ('qc', 'all_pairs'):
                    k_values = [k, *config['estimands']['sensitivity_top_k']] if is_main and is_ridge else [k]
                    index, values, _ = attributed
                    output = _attribution_pairs(index, values, subset, bundle_matches, k_values, config, seed, current['model'])
                    descriptors.extend(dict(**info, **value) for value in output)
                if scenario == 'qc' and current['model'] not in ('ktsp', 'majority'):
                    if attributed is None:
                        raise FileNotFoundError(f'Missing attribution cache for {key}: {cache}')
                    index, values, genes = attributed
                    delta = values[index.get_indexer(subset['later'])] - values[index.get_indexer(subset['earlier'])]
                    difference = frame.loc[subset['later'], 'margin'].to_numpy() - frame.loc[subset['earlier'], 'margin'].to_numpy()
                    point, lower, upper = noise_shares(delta, difference, config['estimands']['gene_bootstrap'],
                                                       stable_seed(seed, 'gene-variance'), config['estimands']['confidence'])
                    shares.append(pd.DataFrame(dict(**info, gene=genes, n_pairs=len(subset),
                                                    estimate=point, lower=lower, upper=upper)))
    _write_atomic_csv(pd.DataFrame(rows), tables / 'reliability.csv')
    _write_atomic_csv(pd.DataFrame(descriptors), tables / 'explanation_reliability.csv')
    _write_atomic_csv(pd.DataFrame(accuracies), tables / 'accuracy.csv')
    _write_atomic_csv(pd.concat(shares, ignore_index=True), tables / 'gene_noise_share.csv')
    pd.concat(pflip, ignore_index=True).to_parquet(results / 'reclassification.parquet', index=False)
    return pd.DataFrame(rows)
