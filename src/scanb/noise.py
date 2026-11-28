"""Raw-scale perturbations, held-out calibration, and exact signed transplants."""

from dataclasses import dataclass
from hashlib import sha256
import itertools
from pathlib import Path

import joblib
import numpy as np
import pandas as pd
from scipy.spatial.distance import pdist, squareform
from scipy.special import logit
from threadpoolctl import threadpool_limits

from .bootstrap import bootstrap_err, counts, draws, percentiles
from .freeze import verified_frozen_manifest
from .ktsp import rule_votes
from .models import file_hash, load_booster, stable_seed
from .reliability import _ratio, reclassification_probability, top_overlap
from .scoring import _file_bytes, _write_atomic_csv


def transplant(raw, differences, floor, *, dose=1):
    if dose == 0:
        return np.broadcast_to(raw, np.broadcast_shapes(np.shape(raw), np.shape(differences)))
    return np.maximum(raw + dose * differences, floor)


def linear_transplant_probabilities(raw, difference, own_donor, weights, center, scale, tau, floor, *, dose=1):
    result = []
    fixed = ((raw - center) / scale) @ weights >= tau
    for i, x in enumerate(raw):
        candidates = np.arange(len(difference)) != own_donor[i]
        donors = difference[candidates]
        signs = np.concatenate((donors, -donors))
        perturbed = transplant(x, signs, floor, dose=dose)
        vote = ((perturbed - center) / scale) @ weights >= tau
        result.append(np.mean(vote != fixed[i]) if len(vote) else np.nan)
    return np.array(result)


def variance_ratio(score_difference, contributions_difference):
    return float(_ratio(np.var(score_difference, ddof=1), np.var(contributions_difference, axis=0, ddof=1).sum()))


def _bootstrap_variance_ratio(score_difference, contributions_difference, indices):
    frequency = counts(indices, len(score_difference))
    # The same sample-size factor multiplies the pairwise squared distances
    # for the score and attribution variances, so it cancels in the ratio.
    score_distance = np.square(score_difference[:, None] - score_difference[None, :])
    contribution_distance = squareform(pdist(contributions_difference, metric='sqeuclidean'))
    score_sums = ((frequency @ score_distance) * frequency).sum(axis=1)
    contribution_sums = ((frequency @ contribution_distance) * frequency).sum(axis=1)
    return _ratio(score_sums, contribution_sums)


def _panel_ranks(raw, panel):
    if raw.shape[1] < 2:
        raise ValueError('Rank representation requires at least two features')
    selected = raw[:, panel]
    ordered = np.sort(raw, axis=1)
    ranks = np.empty(selected.shape, dtype=np.float64)
    for i, (row, genes) in enumerate(zip(ordered, selected)):
        if np.isnan(row[-1]):
            ranks[i] = np.nan
            continue
        # Match SciPy average ranks across the full universe, including ties.
        left = np.searchsorted(row, genes, side='left')
        right = np.searchsorted(row, genes, side='right')
        ranks[i] = ((left + right - 1) / 2) / (len(row) - 1)
    return ranks


def noise_draw(gen, donors, n, panel, rng):
    if gen == 'G3':
        return np.concatenate((donors, -donors))
    if gen == 'G1':
        sigma = np.std(donors[:, panel], ddof=1)
        return rng.normal(0, sigma, size=(n, donors.shape[1])).astype(np.float32)
    if gen == 'G2':
        donor_indices = rng.integers(len(donors), size=(n, donors.shape[1]), dtype=np.int32)
        return donors[donor_indices, np.arange(donors.shape[1])]
    raise ValueError(f'Unknown generator {gen!r}')


@dataclass
class FrozenSimulator:
    bundles: dict
    config: dict

    def __post_init__(self):
        basis = next(iter(self.bundles.values())).basis
        self.basis = basis
        self.panel = basis.indices[:len(basis.panel)]
        self.floor = self.config['features']['floor']
        self.limit = logit(1 - self.config['scoring']['clip_probability'])
        self.boosters = {key: load_booster(model.estimator) for key, model in self.bundles.items() if model.family == 'gbt'}
        self.ridge = [key for key, model in self.bundles.items() if model.family == 'ridge']

    def prepare(self, raw):
        if raw.shape[1] != len(self.basis.genes):
            raise ValueError('Input does not match the frozen shared gene universe')
        size = len(self.panel)
        ranks = _panel_ranks(raw, self.panel)
        normalized = (ranks - self.basis.means['R-rank'][:size]) / self.basis.scales['R-rank'][:size]
        # Within-row rank transformation preserves every comparison and tie.
        ordered_inputs = raw[:, self.panel[:self.config['models']['ktsp']['candidate_genes']]]
        return normalized, ordered_inputs

    def score(self, key, data, *, explain=False, clipped=True):
        bundle = self.bundles[key]
        panel, ordered = data
        classifier = bundle.estimator
        attribution = None
        if bundle.family == 'gbt':
            model = self.boosters[key]
            if explain:
                from xgboost import DMatrix

                matrix = DMatrix(panel, nthread=1)
                stats = model.predict(matrix, pred_contribs=True).astype(np.float64)
                attribution = stats[:, :-1]
                raw = model.predict(matrix, output_margin=True).astype(np.float64)
            else:
                raw = model.inplace_predict(panel, predict_type='margin').astype(np.float64)
        elif bundle.family == 'ktsp':
            votes = rule_votes(ordered, classifier.rules)
            return votes.mean(axis=1), votes if explain else None
        else:
            raw = panel @ classifier.weights + classifier.intercept
            if explain:
                attribution = panel * classifier.weights
        return raw.clip(-self.limit, self.limit) if clipped else raw, attribution


def _pinball(observed, forecast, quantile):
    difference = observed - forecast
    return np.maximum(quantile * difference, (quantile - 1) * difference)


def _loo_rows(simulator, earlier, later, pairs, config):
    settings = config['noise']
    master = config['master_seed']
    differences = later - earlier
    primary = simulator.prepare(earlier)
    replicate = simulator.prepare(later)
    keys = [key for key, bundle in simulator.bundles.items() if bundle.family in ('ridge', 'gbt')]
    source = {key: (simulator.score(key, primary, explain=True), simulator.score(key, replicate, explain=True))
              for key in keys}
    k = config['estimands']['top_k']
    types = pairs['type'].to_numpy()
    mixed = pairs['mixed'].to_numpy()
    output, predictive = [], []
    for i, pair in enumerate(pairs.itertuples(index=False)):
        remaining = np.arange(len(pairs)) != i
        variants = [(name, 'all', differences[remaining]) for name in settings['generators']]
        if not mixed[i]:
            opposite = 'new_library' if types[i] == 'resequenced' else 'resequenced'
            mask = remaining & (types == opposite) & ~mixed
            variants.append(('G3', opposite, differences[mask]))
        for name, donors_type, donors in variants:
            rng = np.random.default_rng(stable_seed(master, 'loo', pair.primary, name, donors_type))
            simulated = transplant(earlier[i], noise_draw(name, donors, 2 * len(donors), simulator.panel, rng), simulator.floor)
            prepared = simulator.prepare(simulated)
            for key in keys:
                bundle = simulator.bundles[key]
                (start, first), (end, second) = source[key]
                score, attributes = simulator.score(key, prepared, explain=True)
                measured = abs(end[i] - start[i])
                change = np.abs(score - start[i])
                repeat = top_overlap(first[i], second[i], k).item()
                overlap = top_overlap(np.broadcast_to(first[i], attributes.shape), attributes, k)
                tau = bundle.threshold
                probability = ((score >= tau) != (start[i] >= tau)).mean()
                identity = dict(pair=pair.primary, type=pair.type, task=bundle.task, model=bundle.family,
                                generator=name, donor_type=donors_type, n_donors=len(donors),
                                abs_margin=abs((start[i] + end[i]) / 2 - tau), observed_flip=int((end[i] >= tau) != (start[i] >= tau)),
                                predicted_flip=probability)
                for metric, distribution, target, larger in [('abs_score_difference', change, measured, True),
                                                             ('top_10_overlap', overlap, repeat, False)]:
                    q90 = np.quantile(distribution, settings['pinball_quantile'])
                    output.append(dict(**identity, estimand=metric, observed=target, q90=q90,
                                       pinball=_pinball(target, q90, settings['pinball_quantile'])))
                    for coverage in settings['predictive_bounds']:
                        bound = np.quantile(distribution, coverage if larger else 1 - coverage)
                        predictive.append(dict(**identity, estimand=metric, nominal=coverage, bound=bound,
                                               covered=(target <= bound if larger else target >= bound)))
    return pd.DataFrame(output), pd.DataFrame(predictive)


def _summarize_loo(detail, predictive, config):
    key = ['task', 'model', 'generator', 'donor_type', 'estimand', 'nominal']
    coverage_rows = []
    settings = config['estimands']
    master = config['master_seed']
    ci = settings['confidence']
    bins = settings['margin_strata']
    repeats = {'abs_score_difference': settings['score_bootstrap'], 'top_10_overlap': settings['gene_bootstrap']}
    for group, data in predictive.groupby(key, sort=False):
        # The same seed and pair order align resamples across generator predictions.
        data = data.sort_values('pair')
        info = dict(zip(key, group, strict=True))
        cuts = np.quantile(data['abs_margin'], np.arange(1, bins) / bins)
        strata = np.searchsorted(cuts, data['abs_margin'], side='left')
        for category in ('overall', *range(bins)):
            subset = data if category == 'overall' else data.loc[strata == category]
            n = len(subset)
            if not n:
                continue
            covered = subset['covered'].to_numpy(dtype=bool)
            sample = draws(n, repeats[info['estimand']], stable_seed(master, 'noise-coverage', n))
            lower, upper = percentiles(covered[sample].mean(axis=1), ci)
            coverage_rows.append(dict(**info, margin='overall' if category == 'overall' else category + 1,
                                      n=n, estimate=covered.mean(), lower=lower, upper=upper))

    loss_rows = []
    pooled = detail.loc[detail['donor_type'].eq('all')]
    comparisons = pooled.pivot(index=['task', 'model', 'estimand', 'pair'], columns='generator', values='pinball')
    for (task, model, metric), group in comparisons.groupby(level=[0, 1, 2], sort=False):
        sample = draws(len(group), repeats[metric], stable_seed(master, 'noise-loss', len(group)))
        for comparator in ('G1', 'G2'):
            difference = (group['G3'] - group[comparator]).to_numpy()
            lower, upper = percentiles(difference[sample].mean(axis=1), ci)
            loss_rows.append(dict(task=task, model=model, estimand=metric, comparator=comparator,
                                  n=len(group), estimate=difference.mean(), lower=lower, upper=upper))

    flip_stat = detail.loc[detail['estimand'].eq('abs_score_difference')]
    flip_rows = []
    for (task, model, generator, donor_type), group in flip_stat.groupby(['task', 'model', 'generator', 'donor_type']):
        bootstrap = draws(len(group), settings['err_bootstrap'], stable_seed(master, 'loo-flips', len(group)))
        probabilities = group['predicted_flip'].to_numpy()
        lower, upper = percentiles(probabilities[bootstrap].sum(axis=1), ci)
        flip_rows.append(dict(task=task, model=model, generator=generator, donor_type=donor_type, n=len(group),
                              predicted_flips=probabilities.sum(), predicted_lower=lower, predicted_upper=upper,
                              actual_flips=group['observed_flip'].sum()))
    return coverage_rows, loss_rows, flip_rows


def _vr_null_batch(simulator, earlier, donors, base, start, stop):
    batch = []
    for i in range(start, stop):
        rng = np.random.default_rng(stable_seed(simulator.config['master_seed'], 'variance-ratio', 'G2', i))
        simulated = transplant(earlier, noise_draw('G2', donors, len(donors), simulator.panel, rng), simulator.floor)
        features = simulator.prepare(simulated)
        draw = []
        for key, (pre, attribution0) in base.items():
            post, attribution1 = simulator.score(key, features, explain=True, clipped=False)
            draw.append(variance_ratio(post - pre, attribution1 - attribution0))
        batch.append(draw)
    return batch


def _vr_test(simulator, earlier, later, config, checkpoint, work, *, workers):
    keys = [key for key, bundle in simulator.bundles.items() if bundle.family != 'ktsp']
    a, b = simulator.prepare(earlier), simulator.prepare(later)
    donors = later - earlier
    base = {key: simulator.score(key, a, explain=True, clipped=False) for key in keys}
    observed_ratios = {}
    ci = config['estimands']['confidence']
    resamples = draws(len(earlier), config['estimands']['gene_bootstrap'],
                      stable_seed(config['master_seed'], 'variance-ratio', 'observed'))
    for key in keys:
        before, attributions = base[key]
        after, changed = simulator.score(key, b, explain=True, clipped=False)
        scores, contributions = after - before, changed - attributions
        observed_ratios[key] = (variance_ratio(scores, contributions),
                               *percentiles(_bootstrap_variance_ratio(scores, contributions, resamples), ci))
    repeats = config['noise']['vr_null_draws']
    if checkpoint.is_file():
        stored = np.load(checkpoint)
        null = stored.tolist()
        if stored.shape[1] != len(keys) or len(null) > repeats:
            raise ValueError('Variance-ratio checkpoint does not match the frozen model set')
    else:
        null = []
    batches = range(len(null), repeats, 25)
    if batches:
        with joblib.parallel_config(backend='loky', inner_max_num_threads=1):
            completed = joblib.Parallel(n_jobs=workers, return_as='generator', temp_folder=work, max_nbytes='512K')(
                joblib.delayed(_vr_null_batch)(simulator, earlier, donors, base, start, min(start + 25, repeats))
                for start in batches
            )
            for batch in completed:
                null.extend(batch)
                temporary = checkpoint.with_suffix('.tmp')
                with temporary.open('wb') as file:
                    np.save(file, np.asarray(null))
                temporary.replace(checkpoint)
                print(f'Variance-ratio simulation {len(null)}/{repeats}', flush=True)
    output = []
    for i, key in enumerate(keys):
        expected = np.asarray(null)[:, i]
        finite = expected[np.isfinite(expected)]
        observed, lower, upper = observed_ratios[key]
        if len(finite) and np.isfinite(observed):
            left = (1 + (finite <= observed).sum()) / (1 + len(finite))
            right = (1 + (finite >= observed).sum()) / (1 + len(finite))
            probability = min(1, 2 * min(left, right))
        else:
            probability = np.nan
        null_lower, null_upper = percentiles(expected, ci)
        output.append(dict(task=simulator.bundles[key].task, model=simulator.bundles[key].family,
                           n=len(earlier), estimate=observed, lower=lower, upper=upper,
                           null_lower=null_lower, null_upper=null_upper,
                           p=probability, n_g2_draws=repeats, n_g2_finite=len(finite)))
    return output


def _take_top(values, k):
    magnitude = np.abs(values)
    partition = np.argpartition(magnitude, -k, axis=1)[:, -k:]
    bound = np.take_along_axis(magnitude, partition, axis=1).min(axis=1)
    ties = (magnitude == bound[:, None]).sum(axis=1) > (np.take_along_axis(magnitude, partition, axis=1) == bound[:, None]).sum(axis=1)
    partition[ties] = np.argsort(-magnitude[ties], axis=1, kind='stable')[:, :k]
    return partition


def _projection_block(simulator, reference, differences, indices, doses):
    outputs = []
    donor_count = len(differences)
    signed = np.concatenate((differences, -differences))
    k = simulator.config['estimands']['top_k']
    original = simulator.prepare(reference)
    brief = {}
    for key, bundle in simulator.bundles.items():
        score, attributes = simulator.score(key, original, explain=bundle.family == 'ridge')
        brief[key] = (score >= bundle.threshold, _take_top(attributes, k) if attributes is not None else None)
    for dose in doses:
        keys = list(simulator.bundles) if dose == 1 else simulator.ridge
        flips = np.zeros((len(keys), len(reference), donor_count), dtype=np.float32)
        overlap = np.full((len(simulator.ridge), len(reference), donor_count), 1, dtype=np.float32)
        if dose == 0:
            # One unchanged profile per recipient is enough to verify all zero-dose donors.
            unchanged = transplant(reference, signed[0], simulator.floor, dose=dose)
            if not np.array_equal(unchanged, reference):
                raise ValueError('Dose zero did not reproduce identity for the raw profiles')
            prepared = simulator.prepare(unchanged)
            for key in keys:
                scores, attribution = simulator.score(key, prepared, explain=True)
                decision, top = brief[key]
                same_decisions = np.array_equal(scores >= simulator.bundles[key].threshold, decision)
                same_top = np.array_equal(_take_top(attribution, k), top)
                if not (same_decisions and same_top):
                    raise ValueError(f'Dose zero did not reproduce identity for {key}')
        elif dose > 0:
            for row, sample in enumerate(reference):
                input_data = simulator.prepare(transplant(sample, signed, simulator.floor, dose=dose))
                for i, key in enumerate(keys):
                    drift, attribution = simulator.score(key, input_data, explain=key in simulator.ridge)
                    tau = simulator.bundles[key].threshold
                    changed = ((drift >= tau) != brief[key][0][row]).reshape(2, donor_count)
                    flips[i, row] = changed.mean(axis=0)
                    if attribution is not None:
                        nearest = _take_top(attribution, k)
                        agreement = (nearest[:, :, None] == brief[key][1][row][None, None, :]).sum(axis=(1, 2)) / k
                        overlap[simulator.ridge.index(key), row] = agreement.reshape(2, donor_count).mean(axis=0)
        outputs.append((dose, keys, flips, overlap))
    return indices, outputs


def _projection_checkpoint(simulator, cohort, donors, start, doses, checkpoint):
    if checkpoint.is_file():
        return joblib.load(checkpoint)
    result = _projection_block(simulator, cohort, donors, start, doses)
    temporary = checkpoint.with_suffix('.tmp')
    joblib.dump(result, temporary, compress=1)
    temporary.replace(checkpoint)
    return result


def _projection(simulator, orig, donors, own, table, config, cache, work, *, workers):
    cache.mkdir(exist_ok=True)
    doses = config['noise']['doses']
    aggregate = {}
    with joblib.parallel_config(backend='loky', inner_max_num_threads=1):
        completed = joblib.Parallel(n_jobs=workers, return_as='generator', temp_folder=work, max_nbytes='8M')(
            joblib.delayed(_projection_checkpoint)(simulator, orig[start:start + 8], donors, start, doses,
                                                    cache / f'primary-{start:04d}.joblib')
            for start in range(0, len(orig), 8)
        )
        for begin, batch in completed:
            end = min(begin + 8, len(orig))
            for dose, keys, flips, overlap in batch:
                if dose not in aggregate:
                    aggregate[dose] = (keys, np.empty((len(keys), len(orig), len(donors)), dtype=np.float32),
                                       np.empty((len(simulator.ridge), len(orig), len(donors)), dtype=np.float32))
                _, all_flips, all_overlaps = aggregate[dose]
                all_flips[:, begin:end] = flips
                all_overlaps[:, begin:end] = overlap
            if begin % 128 == 0 or end == len(orig):
                print(f'Projected signed donors on {end}/{len(orig)} primaries', flush=True)
                if _file_bytes(work) > config['resources']['maximum_work_bytes']:
                    raise OSError('Working cache exceeds 1.5 GB')
    valid = np.ones((len(orig), len(donors)))
    rows = np.flatnonzero(own >= 0)
    valid[rows, own[rows]] = 0
    cfg = config['estimands']
    count = cfg['err_bootstrap']
    seed = stable_seed(config['master_seed'], 'gene-projection')
    pair_draw = draws(len(donors), count, stable_seed(seed, 'pairs'))
    tumor_draw = draws(len(orig), count, stable_seed(seed, 'primaries'))
    rows, dose_rows = [], []
    for dose, (keys, flips, overlap) in aggregate.items():
        for i, key in enumerate(keys):
            bundle = simulator.bundles[key]
            expected = reclassification_probability(flips[i], valid)
            sample = bootstrap_err(flips[i], valid, pair_draw, tumor_draw)
            lower, upper = percentiles(sample, cfg['confidence'])
            dims = dict(task=bundle.task, model=bundle.family, n=len(orig), n_donors=len(donors))
            if dose == 1:
                source = table.loc[(table['bundle'].eq(key)) & table['scenario'].eq('qc') & table['estimand'].eq('err'), 'estimate']
                rows.append(dict(**dims, estimate=expected.mean(), lower=lower, upper=upper, score_level_err=source.item()))
            if key in simulator.ridge:
                dose_rows.append(dict(**dims, dose=dose, estimand='err', estimate=expected.mean(), lower=lower, upper=upper))
                change = overlap[simulator.ridge.index(key)]
                point = reclassification_probability(change, valid).mean()
                low, high = percentiles(bootstrap_err(change, valid, pair_draw, tumor_draw), cfg['confidence'])
                dose_rows.append(dict(**dims, dose=dose, estimand='top_10_overlap', estimate=point, lower=low, upper=high))
                if dose == 0 and (expected.any() or point != 1):
                    raise ValueError('Dose zero did not reproduce identity')
    dose_tab = pd.DataFrame(dose_rows).sort_values('dose')
    checks = []
    for (task, model, metric), group in dose_tab.groupby(['task', 'model', 'estimand']):
        difference = np.diff(group['estimate'])
        monotone = (difference >= -1e-12).all() if metric == 'err' else (difference <= 1e-12).all()
        checks.append(dict(task=task, model=model, estimand=metric, monotone=bool(monotone)))
    return rows, dose_tab, checks


def run_noise(root, config, *, workers=4):
    work, results = root / 'work', root / 'results'
    tables = results / 'tables'
    frozen = verified_frozen_manifest(root)
    pair_path = tables / 'pair_qc.csv'
    validation_path = work / 'val.parquet'
    inputs = (results / 'frozen_manifest.json', pair_path, validation_path, Path(__file__))
    signature = sha256(''.join(file_hash(path) for path in inputs).encode()).hexdigest()
    cache = work / 'simulations' / signature
    cache.mkdir(parents=True, exist_ok=True)
    pairs = pd.read_csv(pair_path)
    metrics = pd.read_csv(tables / 'reliability.csv')
    keys = ['--'.join((task, family, 'R-rank', 'primary'))
            for task, family in itertools.product(config['tasks'], ('ridge', 'gbt', 'ktsp'))]
    bundles = {key: joblib.load(root / frozen['bundles'][key]['path']) for key in keys}
    simulator = FrozenSimulator(bundles, config)
    expression = pd.read_parquet(validation_path).loc[list(simulator.basis.genes)]
    earlier = np.ascontiguousarray(expression.loc[:, pairs['earlier']].to_numpy().T)
    later = np.ascontiguousarray(expression.loc[:, pairs['later']].to_numpy().T)
    passed = pairs['passes_qc'].to_numpy(dtype=bool)
    donors = later[passed] - earlier[passed]
    primaries = expression.columns[~expression.columns.str.endswith('repl')]
    own = pd.Index(pairs.loc[passed, 'primary']).get_indexer(primaries)
    raw = np.ascontiguousarray(expression.loc[:, primaries].to_numpy().T)
    bank = pd.DataFrame(donors[:, simulator.panel], columns=simulator.basis.panel)
    bank.insert(0, 'pair', pairs.loc[passed, 'primary'].to_numpy())
    bank.to_parquet(results / 'noise_bank.parquet', index=False, compression='zstd')
    with threadpool_limits(limits=1, user_api='blas'):
        loo = cache / 'loo.joblib'
        if loo.is_file():
            detail, predictive = joblib.load(loo)
        else:
            detail, predictive = _loo_rows(simulator, earlier, later, pairs, config)
            temporary = loo.with_suffix('.tmp')
            joblib.dump((detail, predictive), temporary, compress=1)
            temporary.replace(loo)
        _write_atomic_csv(detail, tables / 'noise_loo_pairs.csv')
        _write_atomic_csv(predictive, tables / 'noise_predictive_pairs.csv')
        coverage, losses, flips = _summarize_loo(detail, predictive, config)
        _write_atomic_csv(pd.DataFrame(coverage), tables / 'noise_coverage.csv')
        _write_atomic_csv(pd.DataFrame(losses), tables / 'noise_pinball.csv')
        _write_atomic_csv(pd.DataFrame(flips), tables / 'noise_flip_validation.csv')
        ratios = _vr_test(simulator, earlier[passed], later[passed], config,
                          cache / 'variance-ratio-null.npy', work, workers=workers)
        _write_atomic_csv(pd.DataFrame(ratios), tables / 'variance_ratio.csv')
        gene_err, dose, checks = _projection(simulator, raw, donors, own, metrics, config, cache / 'projection', work,
                                             workers=workers)
        _write_atomic_csv(pd.DataFrame(gene_err), tables / 'gene_level_err.csv')
        _write_atomic_csv(dose, tables / 'dose_response.csv')
        _write_atomic_csv(pd.DataFrame(checks), tables / 'dose_checks.csv')
    return len(detail)
