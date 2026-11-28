"""Seal model hashes before validation scoring and verify them against Git."""

import json
import shutil
import subprocess

from .cli import require_tag
from .models import file_hash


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
