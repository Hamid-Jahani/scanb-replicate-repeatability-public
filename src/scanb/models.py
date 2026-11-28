"""Nested development-only fitting and deterministic model artifacts."""

from dataclasses import dataclass
from hashlib import file_digest, sha256
import itertools
import json
from pathlib import Path
import shutil
import warnings

import joblib
import numpy as np
import pandas as pd
from scipy.special import expit, logit
from sklearn.exceptions import ConvergenceWarning
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import balanced_accuracy_score, log_loss, roc_auc_score, roc_curve
from sklearn.model_selection import RepeatedStratifiedKFold
from threadpoolctl import threadpool_limits

from .elastic import initialized_saga
from .features import Basis, fit_features
from .io_geo import load_development_metadata
from .ktsp import fit_rules, rule_votes
from .labels import development_labels


FAMILIES = ('single_gene', 'ridge', 'elastic_net', 'gbt', 'ktsp')


@dataclass(frozen=True)
class Estimator:
    family: str
    weights: np.ndarray | None = None
    intercept: float = 0.0
    booster: bytes | None = None
    rules: np.ndarray | None = None


@dataclass(frozen=True)
class Bundle:
    task: str
    family: str
    representation: str
    analysis: str
    basis: Basis
    genes: tuple[str, ...]
    estimator: Estimator
    threshold: float
    parameters: dict
    seed: int

    def inputs(self, raw):
        return self.basis.transform(raw, self.representation, self.genes, standardize=self.family != 'ktsp')


def stable_seed(master, *components):
    digest = sha256(json.dumps([master, *components], separators=(',', ':')).encode()).digest()
    return int.from_bytes(digest[:4], 'little') & 0x7fffffff


def file_hash(path):
    with path.open('rb') as file:
        return file_digest(file, 'sha256').hexdigest()


def youden_threshold(labels, scores, target=0):
    fpr, tpr, cuts = roc_curve(labels, scores, drop_intermediate=False)
    difference = tpr - fpr
    candidates = cuts[np.isclose(difference, difference.max(), rtol=0, atol=1e-14)]
    candidates = candidates[np.isfinite(candidates)]
    return float(min(candidates, key=lambda threshold: (abs(threshold - target), threshold)))


def _logistic(family, parameters, values, labels, config, seed, initial=None):
    if family == 'elastic_net':
        settings = config['models'][family]
        if initial is None:
            accelerated = initialized_saga(values, labels, parameters['C'], settings['l1_ratio'], seed, settings['max_iter'])
            if accelerated is not None:
                weights, intercept, _ = accelerated
                return Estimator(family, weights=weights, intercept=intercept)
        specifications = dict(penalty='elasticnet', solver='saga', l1_ratio=settings['l1_ratio'])
        attempts = [(settings['max_iter'], 1e-4), (settings['fallback_max_iter'], 1e-4),
                    (settings['fallback_max_iter'], settings['fallback_tol'])]
    else:
        specifications = dict(penalty=None if family == 'single_gene' else 'l2', solver='lbfgs')
        attempts = [(10_000, 1e-4)]
    for iterations, tolerance in attempts:
        estimator = LogisticRegression(**specifications, **parameters, random_state=seed,
                                       max_iter=iterations, tol=tolerance, warm_start=initial is not None)
        if initial is not None:
            weights, intercept = initial
            estimator.coef_ = np.array(weights[None], copy=True)
            estimator.intercept_ = np.array([intercept])
        with warnings.catch_warnings(record=True) as messages:
            warnings.simplefilter('always', ConvergenceWarning)
            estimator.fit(values, labels)
        if not any(issubclass(message.category, ConvergenceWarning) for message in messages):
            return Estimator(family, weights=estimator.coef_[0].astype(np.float64),
                             intercept=float(estimator.intercept_[0]))
    raise RuntimeError(f'{family} did not converge after the protocol fallbacks for {parameters}')


def fit_saga_path(grid, values, labels, config, seed):
    """Warm-start the SAGA path and verify optimality over the complete panel."""
    settings = config['models']['elastic_net']
    ratio = settings['l1_ratio']
    weights = np.zeros(values.shape[1])
    intercept = float(logit(labels.mean()))
    gradient = values.T @ (labels.mean() - labels)
    previous_dual = None
    fitted = []
    for parameters in grid:
        accelerated = initialized_saga(values, labels, parameters['C'], ratio, seed, settings['max_iter'],
                                       previous_dual=previous_dual)
        if accelerated is not None:
            weights, intercept, previous_dual = accelerated
            gradient = values.T @ (expit(values @ weights + intercept) - labels)
            fitted.append(Estimator('elastic_net', weights=weights, intercept=intercept))
            continue
        previous_dual = None
        penalty = ratio / parameters['C']
        active = (weights != 0) | (np.abs(gradient) > penalty)
        if active.any():
            while True:
                fit = _logistic('elastic_net', parameters, np.ascontiguousarray(values[:, active]), labels,
                                config, seed, initial=(weights[active], intercept))
                weights = np.zeros_like(weights)
                weights[active] = fit.weights
                intercept = fit.intercept
                gradient = values.T @ (expit(values @ weights + intercept) - labels)
                missing = ~active & (np.abs(gradient) > penalty + 1e-9)
                if not missing.any():
                    break
                active |= missing
        fitted.append(Estimator('elastic_net', weights=weights.copy(), intercept=intercept))
    return fitted


def fit_estimator(family, parameters, values, labels, config, seed):
    if family == 'ktsp':
        return Estimator(family, rules=fit_rules(values, labels, parameters['k']))
    if family == 'gbt':
        import xgboost as xgb

        settings = config['models'][family]
        options = {key: settings[key] for key in ('tree_method', 'learning_rate', 'subsample',
                                                   'colsample_bytree', 'min_child_weight')}
        model = xgb.XGBClassifier(**options, **parameters, random_state=seed, n_jobs=1,
                                  objective='binary:logistic', eval_metric='logloss')
        model.fit(values, labels)
        return Estimator(family, booster=bytes(model.get_booster().save_raw(raw_format='ubj')))
    return _logistic(family, parameters, values, labels, config, seed)


def load_booster(model):
    import xgboost as xgb

    booster = xgb.Booster(params={'nthread': 1})
    booster.load_model(bytearray(model.booster))
    booster.set_param({'nthread': 1})
    return booster


def margin(model, inputs, *, tree_limit=0):
    if model.family == 'gbt':
        return load_booster(model).inplace_predict(
            inputs, predict_type='margin', iteration_range=(0, tree_limit),
        ).astype(np.float64)
    if model.family == 'ktsp':
        return rule_votes(inputs, model.rules).mean(axis=1)
    return inputs @ model.weights + model.intercept


def scores(model, inputs, clip):
    raw = margin(model, inputs)
    if model.family == 'ktsp':
        return raw
    limit = logit(1 - clip)
    return raw.clip(-limit, limit)


def _grid(family, config):
    settings = config['models'][family]
    if family == 'single_gene':
        return [{}]
    if 'c_grid' in settings:
        grid = settings['c_grid']
        return [{'C': float(c)} for c in np.logspace(grid['start'], grid['stop'], grid['size'])]
    if family == 'gbt':
        return [dict(max_depth=depth, n_estimators=trees)
                for depth, trees in itertools.product(settings['max_depth'], settings['n_estimators'])]
    return [{'k': k} for k in settings['k']]


def _features_for_family(basis, task, family, config):
    if family == 'single_gene':
        return (config['tasks'][task]['gene'],)
    if family == 'ktsp':
        return basis.panel[:config['models']['ktsp']['candidate_genes']]
    return basis.panel


def _folds(labels, settings, seed):
    splits = RepeatedStratifiedKFold(n_splits=settings['folds'], n_repeats=settings['repeats'],
                                     random_state=seed)
    return splits.split(np.zeros(len(labels)), labels)


def _grid_scores(family, grid, values, labels, evaluate, config, seed):
    clip = config['scoring']['clip_probability']
    if family == 'ktsp':
        longest = fit_rules(values, labels, max(parameters['k'] for parameters in grid))
        votes = rule_votes(evaluate, longest)
        return np.array([votes[:, :parameters['k']].mean(axis=1) for parameters in grid])
    if family == 'gbt':
        by_depth = {}
        for parameters in grid:
            depth = parameters['max_depth']
            by_depth[depth] = max(by_depth.get(depth, 0), parameters['n_estimators'])
        boosters = {depth: load_booster(fit_estimator(
            family, dict(max_depth=depth, n_estimators=rounds), values, labels, config, seed,
        )) for depth, rounds in by_depth.items()}
        limit = logit(1 - clip)
        return np.array([boosters[p['max_depth']].inplace_predict(
            evaluate, predict_type='margin', iteration_range=(0, p['n_estimators']),
        ).astype(np.float64).clip(-limit, limit) for p in grid])
    if family == 'elastic_net':
        return np.array([scores(model, evaluate, clip)
                         for model in fit_saga_path(grid, values, labels, config, seed)])
    return np.array([scores(fit_estimator(family, parameters, values, labels, config, seed), evaluate, clip)
                     for parameters in grid])


def _store_json(path, data):
    temporary = path.with_suffix('.tmp')
    temporary.write_text(json.dumps(data, sort_keys=True), encoding='utf-8')
    temporary.replace(path)


def _selection(family, grid, values, labels, config, seed, checkpoint):
    if len(grid) == 1:
        return 0
    losses = json.loads(checkpoint.read_text(encoding='utf-8')) if checkpoint.is_file() else []
    clip = config['scoring']['clip_probability']
    for fold, (fit, assess) in enumerate(_folds(labels, config['cross_validation']['inner'], seed)):
        if fold < len(losses):
            continue
        predicted = _grid_scores(family, grid, values[fit], labels[fit], values[assess], config,
                                 stable_seed(seed, 'inner-fit', fold))
        if family == 'ktsp':
            threshold = config['models']['ktsp']['threshold']
            loss = [-balanced_accuracy_score(labels[assess], score >= threshold) for score in predicted]
        else:
            loss = [log_loss(labels[assess], np.clip(expit(score), clip, 1 - clip)) for score in predicted]
        losses.append(loss)
        _store_json(checkpoint, losses)
    return int(np.sum(losses, axis=0).argmin())


def _threshold(family, labels, predicted, config):
    if family == 'ktsp':
        return config['models']['ktsp']['threshold']
    return youden_threshold(labels, predicted, config['scoring']['youden_tie_target'])


def _development_record(bundle, labels, predicted):
    probability = predicted if bundle.family == 'ktsp' else expit(predicted)
    return dict(task=bundle.task, model=bundle.family, representation=bundle.representation,
                analysis=bundle.analysis, n=len(labels), threshold=bundle.threshold,
                parameters=json.dumps(bundle.parameters, sort_keys=True), auc=roc_auc_score(labels, predicted),
                log_loss=log_loss(labels, probability),
                balanced_accuracy=balanced_accuracy_score(labels, predicted >= bundle.threshold))


def _nested_fit(task, family, representation, analysis, basis, raw, labels, config, folds):
    fit_family = 'ridge' if family == 'permuted_ridge' else family
    genes = _features_for_family(basis, task, fit_family, config)
    values = np.ascontiguousarray(basis.transform(raw, representation, genes, standardize=fit_family != 'ktsp'))
    master = config['master_seed']
    seed = stable_seed(master, task, family, analysis)
    scoring_labels = labels
    if family == 'permuted_ridge':
        labels = np.random.default_rng(stable_seed(master, 'label-permutation')).permutation(labels)
    grid = _grid(fit_family, config)
    clip = config['scoring']['clip_probability']
    selected_oof = np.zeros(len(labels))
    repetitions = np.zeros(len(labels), dtype=int)
    keep_path = family == 'ridge' and analysis == 'primary'
    path_oof = np.zeros((len(grid), len(labels))) if keep_path else None
    outer = config['cross_validation']['outer']

    for fold, (fit, assess) in enumerate(_folds(labels, outer, stable_seed(seed, 'outer'))):
        receipt = folds / f'outer-{fold:02d}.json'
        if receipt.is_file():
            saved = json.loads(receipt.read_text(encoding='utf-8'))
            predicted = np.asarray(saved['predicted'])
            selection = saved['selection']
        else:
            selection = _selection(fit_family, grid, values[fit], labels[fit], config,
                                   stable_seed(seed, 'select', fold), folds / f'inner-{fold:02d}.json')
            fold_seed = stable_seed(seed, 'outer-fit', fold)
            if keep_path:
                predicted = _grid_scores(fit_family, grid, values[fit], labels[fit], values[assess], config,
                                         fold_seed)
            else:
                model = fit_estimator(fit_family, grid[selection], values[fit], labels[fit], config, fold_seed)
                predicted = scores(model, values[assess], clip)
            _store_json(receipt, {'selection': selection, 'predicted': predicted.tolist()})
        if keep_path:
            path_oof[:, assess] += predicted
        selected_oof[assess] += predicted[selection] if keep_path else predicted
        repetitions[assess] += 1
    if not np.all(repetitions == outer['repeats']):
        raise RuntimeError('Nested cross-validation missed an out-of-fold prediction')
    selected_oof /= repetitions
    chosen = _selection(fit_family, grid, values, labels, config, stable_seed(seed, 'select-full'),
                        folds / 'inner-full.json')
    final_seed = stable_seed(seed, 'fit-full')

    def bundle_for(parameters, predicted, label):
        estimator = fit_estimator(fit_family, parameters, values, labels, config, final_seed)
        threshold = _threshold(fit_family, labels, predicted, config)
        return Bundle(task, family, representation, label, basis, genes,
                      estimator, threshold, parameters, final_seed)

    bundle = bundle_for(grid[chosen], selected_oof, analysis)
    entries = [(bundle, _development_record(bundle, scoring_labels, selected_oof))]
    if keep_path:
        for i, parameters in enumerate(grid):
            predicted = path_oof[i] / repetitions
            path_bundle = bundle_for(parameters, predicted, f'path_{i:02d}')
            entries.append((path_bundle, _development_record(path_bundle, labels, predicted)))
    if family == 'ridge' and analysis == 'primary':
        rng = np.random.default_rng(stable_seed(master, 'random-weights', task))
        weights = rng.standard_normal(len(genes))
        weights *= np.linalg.norm(bundle.estimator.weights) / np.linalg.norm(weights)
        random = Estimator('ridge', weights=weights, intercept=bundle.estimator.intercept)
        random_bundle = Bundle(task, 'norm_matched_random', representation, analysis, basis, genes,
                               random, bundle.threshold, grid[chosen], final_seed)
        entries.append((random_bundle, None))
        majority = Estimator('ridge', weights=np.zeros(len(genes)), intercept=float(logit(labels.mean())))
        majority_bundle = Bundle(task, 'majority', representation, analysis, basis, genes,
                                 majority, 0.0, {}, final_seed)
        entries.append((majority_bundle, None))
    return entries


def bundle_key(bundle):
    return '--'.join((bundle.task, bundle.family, bundle.representation, bundle.analysis))


def _write_job(cache, task, family, representation, analysis, basis, raw, labels, config):
    job = '--'.join((task, family, representation, analysis))
    receipt = cache / f'{job}.done'
    if receipt.is_file():
        return job, json.loads(receipt.read_text(encoding='utf-8'))
    folds = cache / job
    folds.mkdir(exist_ok=True)
    print(f'Developing {job}', flush=True)
    with threadpool_limits(limits=1, user_api='blas'):
        entries = _nested_fit(task, family, representation, analysis, basis, raw, labels, config, folds)
    bundles = []
    records = []
    for bundle, record in entries:
        key = bundle_key(bundle)
        path = cache / f'{key}.joblib'
        temporary = path.with_suffix('.tmp')
        joblib.dump(bundle, temporary, compress=3, protocol=5)
        temporary.replace(path)
        bundles.append(key)
        if record is not None:
            records.append(record)
    result = {'bundles': bundles, 'records': records}
    _store_json(receipt, result)
    print(f'Completed {job}', flush=True)
    return job, result


def run_develop(root, config, *, families=None, workers=10, rebuild=False):
    """Fit exclusively from the development parquet and development series matrix."""
    work = root / 'work'
    path = work / 'dev.parquet'
    metadata_path = root / 'datasets' / config['inputs']['development_metadata']
    module_dir = Path(__file__).parent
    source = {
        'matrix': file_hash(path),
        'metadata': file_hash(metadata_path),
        'config': sha256(json.dumps(config, sort_keys=True).encode()).hexdigest(),
        'implementation': {name: file_hash(module_dir / f'{name}.py')
                           for name in ('models', 'elastic', 'features', 'ktsp', 'labels', 'io_geo')},
    }
    signature = sha256(json.dumps(source, sort_keys=True).encode()).hexdigest()
    cache = work / 'development' / signature
    cache.mkdir(parents=True, exist_ok=True)
    if shutil.disk_usage(work).free < config['resources']['minimum_free_bytes']:
        raise OSError('Free workspace disk is below 1.5 GB')

    development = pd.read_parquet(path)
    metadata = load_development_metadata(root, config).loc[list(development.columns)]
    original = development_labels(metadata, config)
    alternative = development_labels(metadata, config, sensitivity=True)
    genes = [task['gene'] for task in config['tasks'].values()]
    basis = fit_features(development, config, genes)
    raw = np.ascontiguousarray(development.loc[list(basis.genes)].to_numpy().T)
    families = (*FAMILIES, 'permuted_ridge') if families is None else families
    jobs = []
    for task, spec in config['tasks'].items():
        for family in families:
            for representation in config['features']['representations']:
                jobs.append((task, family, representation, 'primary', original[task].to_numpy()))
                if 'sensitivity_cutoff' in spec and family in FAMILIES:
                    jobs.append((task, family, representation, 'er_pgr_one_percent', alternative[task].to_numpy()))

    if rebuild:
        for task, family, representation, analysis, _labels in jobs:
            key = '--'.join((task, family, representation, analysis))
            (cache / f'{key}.done').unlink(missing_ok=True)
            for checkpoint in (cache / key).glob('*.json'):
                checkpoint.unlink()

    order = {name: index for index, name in enumerate(('elastic_net', 'gbt', 'ktsp', 'ridge',
                                                       'permuted_ridge', 'single_gene'))}
    # Dispatch long jobs early so they overlap the shorter fits.
    jobs.sort(key=lambda job: order[job[1]])
    with joblib.parallel_config(backend='loky', inner_max_num_threads=1):
        completed = joblib.Parallel(n_jobs=workers, temp_folder=work, max_nbytes='8M')(
            joblib.delayed(_write_job)(cache, task, family, representation, analysis, basis, raw, labels, config)
            for task, family, representation, analysis, labels in jobs
        )
    manifest = {'inputs': source, 'bundles': {}}
    rows = []
    for _job, output in completed:
        for key in output['bundles']:
            artifact = cache / f'{key}.joblib'
            manifest['bundles'][key] = {'path': artifact.relative_to(root).as_posix(), 'sha256': file_hash(artifact)}
        rows.extend(output['records'])
    (work / 'develop_manifest.json').write_text(json.dumps(manifest, indent=2, sort_keys=True) + '\n',
                                                 encoding='utf-8')
    pd.DataFrame(rows).to_csv(work / 'development_performance.csv', index=False)
    return manifest
