"""Score frozen models and retain the profiles needed for explanation analyses."""

import json
import shutil

import joblib
import numpy as np
import pandas as pd
from scipy.optimize import brentq
from scipy.special import expit, logit
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import cohen_kappa_score, roc_auc_score
from threadpoolctl import threadpool_limits

from .attributions import contributions
from .freeze import verified_frozen_manifest
from .io_geo import load_validation_metadata
from .ktsp import rule_votes
from .labels import validation_labels
from .models import file_hash, margin, stable_seed


def matched_explanations(profiles, scores, threshold, pairs, nonreplicated):
    decisions = scores >= threshold
    eligible = profiles.get_indexer(nonreplicated)
    if np.any(eligible < 0):
        raise ValueError('Non-replicated profiles are missing from frozen scores')
    matched = []
    for pair in pairs.itertuples(index=False):
        later = profiles.get_loc(pair.later)
        candidates = eligible[decisions[eligible] == decisions[later]]
        if len(candidates) == 0:
            matched.append((pair.primary, pair.later, None, np.nan))
            continue
        gaps = np.abs(scores[candidates] - scores[later])
        nearest = gaps.argmin()
        matched.append((pair.primary, pair.later, profiles[candidates[nearest]], gaps[nearest]))
    return pd.DataFrame(matched, columns=['primary', 'later', 'match', 'distance'])


def calibration_intercept(labels, log_odds):
    if len(np.unique(labels)) != 2:
        return np.nan
    lower = -50 - max(log_odds)
    upper = 50 - min(log_odds)
    return float(brentq(lambda offset: np.mean(expit(log_odds + offset)) - labels.mean(), lower, upper))


def accuracy_metrics(labels, scores, threshold, *, is_vote, clip=1e-6):
    present = ~pd.isna(labels)
    true = np.asarray(labels[present], dtype=bool)
    score = np.asarray(scores[present], dtype=np.float64)
    predicted = score >= threshold
    positive, negative = true.sum(), (~true).sum()
    sensitivity = predicted[true].mean() if positive else np.nan
    specificity = (~predicted)[~true].mean() if negative else np.nan
    probability = score if is_vote else expit(score)
    log_odds = logit(np.clip(probability, clip, 1 - clip))
    prevalence = positive / len(true) if len(true) else np.nan
    auc = np.nan
    slope = np.nan
    kappa = np.nan
    if positive and negative:
        auc = roc_auc_score(true, score)
        kappa = cohen_kappa_score(true, predicted)
        yes, no = log_odds[true], log_odds[~true]
        variation = log_odds.std()
        if variation > 0 and yes.max() > no.min() and no.max() > yes.min():
            scaled = (log_odds - log_odds.mean()) / variation
            logistic = LogisticRegression(penalty=None, tol=1e-9, max_iter=1_000).fit(scaled[:, None], true)
            slope = float(logistic.coef_[0, 0] / variation)
    return dict(n=len(true), positive=int(positive), negative=int(negative), prevalence=prevalence,
                auc=auc, sensitivity=sensitivity, specificity=specificity,
                balanced_accuracy=(sensitivity + specificity) / 2, kappa=kappa,
                calibration_intercept=calibration_intercept(true, log_odds), calibration_slope=slope,
                brier=np.mean((probability - true) ** 2) if len(true) else np.nan)


def _write_atomic_csv(data, path):
    temporary = path.with_suffix('.tmp')
    data.to_csv(temporary, index=False, float_format='%.16g')
    temporary.replace(path)


def _write_atomic_npz(path, **arrays):
    temporary = path.with_suffix('.tmp')
    with temporary.open('wb') as stream:
        np.savez_compressed(stream, **arrays)
    temporary.replace(path)


def load_attributions(path, shared_inputs):
    """Read dense or factorized attributions, reusing inputs within a consumer run."""
    with np.load(path) as archive:
        if 'values' in archive:
            values = archive['values']
        else:
            inputs_path = path.with_name(archive['shared_inputs'].item())
            if inputs_path not in shared_inputs:
                with np.load(inputs_path) as inputs:
                    shared_inputs[inputs_path] = inputs['rows'], inputs['values']
            rows, inputs = shared_inputs[inputs_path]
            profile_indices = archive['profile_indices']
            positions = np.searchsorted(rows, profile_indices)
            if np.any(positions >= len(rows)) or not np.array_equal(rows[positions], profile_indices):
                raise ValueError(f'Attribution cache {inputs_path} is missing a requested profile for {path.name}')
            values = inputs[np.ix_(positions, archive['gene_indices'])] * archive['weights']
        return archive['samples'], values, archive['genes'], archive['reference']


def _transformed_profiles(expression, basis, config):
    raw = np.ascontiguousarray(expression.loc[list(basis.genes)].to_numpy().T)
    processed = {}
    for representation in config['features']['representations']:
        selected = np.vstack([
            basis.transform(raw[start:start + 128], representation, basis.modeled, standardize=False)
            for start in range(0, len(raw), 128)
        ])
        normalized = (selected - basis.means[representation]) / basis.scales[representation]
        processed[representation] = selected, normalized
    return processed


def _file_bytes(path):
    return sum(entry.stat().st_size for entry in path.rglob('*') if entry.is_file())


def run_score(root, config):
    from .cli import require_tag

    require_tag(root, 'protocol-v1')
    manifest = verified_frozen_manifest(root)
    work = root / 'work'
    if shutil.disk_usage(work).free < config['resources']['minimum_free_bytes']:
        raise OSError('Free workspace disk is below 1.5 GB')
    results = root / 'results'
    tables = results / 'tables'
    tables.mkdir(exist_ok=True)
    attributions = work / 'attributions'
    attributions.mkdir(exist_ok=True)
    receipt = work / 'score_inputs.json'
    signature = {
        'manifest': file_hash(results / 'frozen_manifest.json'),
        'ingest': file_hash(work / 'ingest.json'),
        'qc': file_hash(tables / 'pair_qc.csv'),
    }
    outputs = [results / 'scores.parquet', tables / 'accuracy_points.csv',
               tables / 'explanation_matches.csv', tables / 'score_checks.csv']
    if receipt.is_file() and all(path.is_file() for path in outputs):
        cached = json.loads(receipt.read_text(encoding='utf-8'))
        # Existing dense archives remain readable. New receipts include the shared input files too.
        if cached['inputs'] == signature and all((attributions / name).is_file() for name in cached['attributions']):
            return pd.read_parquet(outputs[0])
    receipt.unlink(missing_ok=True)

    matrix = pd.read_parquet(work / 'val.parquet')
    profiles = matrix.columns
    pairs = pd.read_csv(tables / 'pair_qc.csv')
    primaries = profiles[~profiles.str.endswith('repl')]
    nonreplicated = primaries[~primaries.isin(pairs['primary'])]
    labels = validation_labels(load_validation_metadata(root, config).loc[primaries], config)
    rng = np.random.default_rng(stable_seed(config['master_seed'], 'attribution-primaries'))
    sampled = rng.choice(primaries, config['scoring']['fixed_random_primaries'], replace=False)
    pair_profiles = pd.Index(pd.concat([pairs['primary'], pairs['replicate']]), dtype=str)
    sample_ids = pair_profiles.union(pd.Index(sampled))
    primary_index = profiles.get_indexer(primaries)
    clip = config['scoring']['clip_probability']
    limit = logit(1 - clip)
    score_frames, match_frames, check_rows, accuracy_rows, cache_names = [], [], [], [], []
    basis = joblib.load(root / next(iter(manifest['bundles'].values()))['path']).basis
    prepared = _transformed_profiles(matrix, basis, config)
    gene_index = pd.Index(basis.modeled)
    retained_rows = {}

    with threadpool_limits(limits=1, user_api='blas'):
        for key, entry in manifest['bundles'].items():
            bundle = joblib.load(root / entry['path'])
            model = bundle.estimator
            raw, normalized = prepared[bundle.representation]
            is_vote = model.family == 'ktsp'
            indices = gene_index.get_indexer(bundle.genes)
            if np.any(indices < 0):
                raise ValueError(f'Frozen input genes are inconsistent for {key}')
            inputs = np.ascontiguousarray((raw if is_vote else normalized)[:, indices])
            margins = margin(model, inputs)
            repeated = margin(model, inputs)
            if not np.array_equal(margins, repeated):
                raise ValueError(f'Frozen scores are not deterministic for {key}')
            scores = margins if is_vote else margins.clip(-limit, limit)
            annot = dict(bundle=key, task=bundle.task, model=bundle.family,
                         representation=bundle.representation, analysis=bundle.analysis)
            score_frames.append(pd.DataFrame(dict(**annot, sample=profiles, score=scores,
                                                  margin=margins, threshold=bundle.threshold,
                                                  decision=scores >= bundle.threshold)))
            point = accuracy_metrics(labels[bundle.task].array, scores[primary_index], bundle.threshold,
                                     is_vote=is_vote, clip=clip)
            accuracy_rows.append(dict(**annot, **point))
            check = dict(**annot, n=len(scores), n_clipped=int(np.count_nonzero(margins != scores)),
                         attribution_n=0, max_additivity_error=np.nan)
            if not bundle.analysis.startswith('path_'):
                matches = matched_explanations(profiles, scores, bundle.threshold, pairs, nonreplicated)
                match_frames.append(matches.assign(**annot))
                observed = sample_ids.union(pd.Index(matches['match'].dropna()).unique())
                target = profiles.get_indexer(observed)
                selected = inputs[target]
                if is_vote:
                    values = rule_votes(selected, model.rules)
                    reference = np.zeros(len(values))
                else:
                    values, reference = contributions(model, selected)
                    second, second_reference = contributions(model, selected)
                    if not np.array_equal(values, second) or not np.array_equal(reference, second_reference):
                        raise ValueError(f'Frozen attributions are not deterministic for {key}')
                error = np.abs((values.mean(axis=1) if is_vote else values.sum(axis=1) + reference) - margins[target])
                tolerance = config['scoring']['gbt_additivity_tol' if model.family == 'gbt' else 'linear_additivity_tol']
                if error.max() > tolerance:
                    raise ValueError(f'Attributions do not sum to the frozen margin for {key}')
                destination = attributions / f'{key}.npz'
                attribution_genes = bundle.genes
                if bundle.family == 'single_gene':
                    attribution_genes = (*bundle.genes, *(gene for gene in basis.panel if gene not in bundle.genes))
                    values = np.pad(values, ((0, 0), (0, len(attribution_genes) - len(bundle.genes))))
                if model.family in ('ridge', 'elastic_net'):
                    retained_rows.setdefault(bundle.representation, set()).update(target)
                    payload = dict(shared_inputs=f'inputs-{bundle.representation}.npz', profile_indices=target,
                                   gene_indices=indices, weights=model.weights)
                else:
                    payload = dict(values=values)
                _write_atomic_npz(destination, samples=observed.to_numpy(dtype=str), reference=reference,
                                  genes=np.asarray(attribution_genes, dtype=str), **payload)
                cache_names.append(destination.name)
                check.update(attribution_n=len(target), max_additivity_error=float(error.max()))
                if _file_bytes(work) > config['resources']['maximum_work_bytes']:
                    raise OSError('Working cache exceeds 1.5 GB')
            check_rows.append(check)

    for representation, selected_rows in retained_rows.items():
        rows = np.asarray(sorted(selected_rows), dtype=np.intp)
        destination = attributions / f'inputs-{representation}.npz'
        _write_atomic_npz(destination, rows=rows, values=prepared[representation][1][rows])
        cache_names.append(destination.name)
        if _file_bytes(work) > config['resources']['maximum_work_bytes']:
            raise OSError('Working cache exceeds 1.5 GB')

    score_data = pd.concat(score_frames, ignore_index=True)
    temporary = outputs[0].with_suffix('.tmp')
    score_data.to_parquet(temporary, index=False, compression='zstd')
    temporary.replace(outputs[0])
    _write_atomic_csv(pd.DataFrame(accuracy_rows), outputs[1])
    _write_atomic_csv(pd.concat(match_frames, ignore_index=True), outputs[2])
    _write_atomic_csv(pd.DataFrame(check_rows), outputs[3])
    receipt.write_text(json.dumps(dict(inputs=signature, attributions=cache_names)), encoding='utf-8')
    return score_data
