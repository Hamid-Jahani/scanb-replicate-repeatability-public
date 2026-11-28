"""Seal model hashes before validation scoring and verify them against Git."""

import json
import os
import shutil
import subprocess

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
    manifest = json.loads(dev_manifest.read_text(encoding='utf-8'))
    if commit.returncode == 0 and manifest != _tag_manifest(root):
        raise SystemExit('Development refit does not reproduce the frozen model manifest')
    _verify_artifacts(root, manifest)
    result = root / MANIFEST
    result.parent.mkdir(exist_ok=True)
    shutil.copyfile(dev_manifest, result)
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
    expected = json.loads(expected_file.read_text(encoding='utf-8'))
    manifest_hash = file_hash(expected_file)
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
    result = run_develop(scratch, config, workers=workers)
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
