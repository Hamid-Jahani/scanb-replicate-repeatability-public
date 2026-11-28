"""Seal model hashes before validation scoring and verify them against Git."""

from dataclasses import replace
from hashlib import sha256
import json
import os
import shutil
import subprocess

import joblib
import numpy as np

from .cli import require_tag
from .models import file_hash, run_develop


MANIFEST = 'results/frozen_manifest.json'


def _verify_artifacts(root, manifest):
    bundles = manifest.get('bundles')
    if not bundles:
        raise SystemExit('Frozen model manifest has no bundle hashes')
    parent = (root / 'work/development').resolve()
    for key, entry in bundles.items():
        path = (root / entry['path']).resolve()
        if not path.is_relative_to(parent) or not path.is_file():
            raise SystemExit(f'Frozen model bundle is missing or outside the development cache: {key}')
        if file_hash(path) != entry.get('sha256'):
            raise SystemExit(f'Frozen model hash mismatch: {key}')


def _tag_manifest(root):
    result = subprocess.run(['git', 'show', f'models-frozen-v1:{MANIFEST}'], cwd=root, capture_output=True)
    if result.returncode:
        raise SystemExit('models-frozen-v1 does not contain the frozen model manifest')
    return json.loads(result.stdout)


def _canonical_array(values):
    if values is None:
        return None
    result = np.empty(values.shape, dtype=np.dtype(values.dtype.str))
    result[...] = values
    return result


def _canonical_manifest(root, source):
    _verify_artifacts(root, source)
    artifacts = {}
    for key, entry in source['bundles'].items():
        current = root / entry['path']
        bundle = joblib.load(current)
        basis = bundle.basis
        estimator = bundle.estimator
        # Parallel pickling may create separate dtype objects for equal arrays.
        # Reallocate through NumPy's native dtype before freezing the file bytes.
        basis = replace(basis, indices=_canonical_array(basis.indices),
                        means={name: _canonical_array(values) for name, values in basis.means.items()},
                        scales={name: _canonical_array(values) for name, values in basis.scales.items()})
        estimator = replace(estimator, weights=_canonical_array(estimator.weights), rules=_canonical_array(estimator.rules))
        # Ridge-path reporting reads the fold checkpoints beside the bundles.
        target = current.with_suffix('.frozen.joblib')
        temporary = target.with_suffix('.tmp')
        joblib.dump(replace(bundle, basis=basis, estimator=estimator), temporary, compress=3, protocol=5)
        temporary.replace(target)
        artifacts[key] = {'path': target.relative_to(root).as_posix(), 'sha256': file_hash(target)}
    return {**source, 'bundles': artifacts}


def _manifest_bytes(manifest):
    return (json.dumps(manifest, indent=2, sort_keys=True) + '\n').encode('utf-8')


def verified_frozen_manifest(root):
    require_tag(root, 'models-frozen-v1')
    file = root / MANIFEST
    if not file.is_file():
        raise SystemExit('Frozen model manifest is missing')
    manifest = json.loads(file.read_text(encoding='utf-8'))
    if manifest != _tag_manifest(root):
        raise SystemExit('Frozen model manifest differs from models-frozen-v1')
    _verify_artifacts(root, manifest)
    return manifest


def freeze(root):
    require_tag(root, 'protocol-v1')
    commit = subprocess.run(['git', 'rev-parse', '--verify', 'refs/tags/models-frozen-v1'],
                            cwd=root, capture_output=True)
    dev_manifest = root / 'work/develop_manifest.json'
    if not dev_manifest.is_file():
        raise SystemExit('Run develop before freeze')
    source = json.loads(dev_manifest.read_text(encoding='utf-8'))
    tagged = _tag_manifest(root) if commit.returncode == 0 else None
    manifest = source if tagged == source else _canonical_manifest(root, source)
    if tagged is not None and manifest != tagged:
        raise SystemExit('Development refit does not reproduce the frozen model manifest')
    _verify_artifacts(root, manifest)
    result = root / MANIFEST
    result.parent.mkdir(exist_ok=True)
    temporary = result.with_suffix('.tmp')
    temporary.write_bytes(_manifest_bytes(manifest))
    temporary.replace(result)
    tables = result.parent / 'tables'
    tables.mkdir(exist_ok=True)
    shutil.copyfile(root / 'work/development_performance.csv', tables / 'development_performance.csv')
    return manifest


def verify_cold_refit(root, config, *, workers):
    """Run a separately checkpointed fit using only hard-linked development inputs."""
    work = root / 'work'
    expected_file = work / 'develop_manifest.json'
    if not expected_file.is_file():
        raise SystemExit('Complete the first development fit before cold-refit verification')
    expected = _canonical_manifest(root, json.loads(expected_file.read_text(encoding='utf-8')))
    manifest_hash = sha256(_manifest_bytes(expected)).hexdigest()
    receipt = root / 'results/model_refit_verified.json'
    if receipt.is_file():
        prior = json.loads(receipt.read_text(encoding='utf-8'))
        if prior == {'bundle_count': len(expected['bundles']), 'manifest_sha256': manifest_hash,
                     'comparison': 'identical'}:
            return prior
    scratch = work / 'cold-refit'
    if scratch.is_symlink() or scratch.is_junction() or scratch.resolve().parent != work.resolve():
        raise ValueError('The cold-refit cache must be a dedicated directory inside work')
    metadata = config['inputs']['development_metadata']
    transfers = [(work / 'dev.parquet', scratch / 'work/dev.parquet'),
                 (root / 'datasets' / metadata, scratch / 'datasets' / metadata)]
    for source, target in transfers:
        target.parent.mkdir(parents=True, exist_ok=True)
        if not target.is_file():
            os.link(source, target)
        if file_hash(source) != file_hash(target):
            raise SystemExit(f'Cold-refit input differs from the first run: {target.name}')
    result = _canonical_manifest(scratch, run_develop(scratch, config, workers=workers))
    if result != expected:
        different = sorted(key for key in expected['bundles'] if expected['bundles'][key] != result['bundles'].get(key))
        raise SystemExit(f'Cold refit manifest mismatch for {len(different)} bundles: {different[:5]}')
    verification = {'bundle_count': len(result['bundles']), 'manifest_sha256': manifest_hash,
                    'comparison': 'identical'}
    receipt.write_text(json.dumps(verification, indent=2, sort_keys=True) + '\n', encoding='utf-8')
    try:
        shutil.rmtree(scratch)
    except OSError as error:
        print(f'Cold-refit receipt saved. Temporary cache cleanup could not finish: {error}')
    return verification
