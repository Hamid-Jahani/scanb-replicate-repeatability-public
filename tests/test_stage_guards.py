import subprocess
import sys

import pytest


@pytest.mark.parametrize('stage', [
    'qc', 'develop', 'freeze', 'score', 'reliability', 'compare', 'noise',
    'controls', 'figures', 'tables', 'numbers', 'paper', 'all',
])
def test_analysis_requires_protocol_before_config_or_data(stage, tmp_path):
    result = subprocess.run(
        [sys.executable, '-m', 'scanb.cli', stage], cwd=tmp_path,
        text=True, capture_output=True,
    )
    assert result.returncode != 0
    assert 'protocol-v1' in result.stderr


def test_score_requires_model_tag_after_protocol(tmp_path):
    for arguments in (['init'], ['-c', 'user.name=Test', '-c', 'user.email=test@example.org',
                              'commit', '--allow-empty', '-m', 'Test protocol'], ['tag', 'protocol-v1']):
        subprocess.run(['git', *arguments], cwd=tmp_path, capture_output=True, check=True)
    result = subprocess.run(
        [sys.executable, '-m', 'scanb.cli', 'score'], cwd=tmp_path,
        text=True, capture_output=True,
    )
    assert result.returncode != 0
    assert 'models-frozen-v1' in result.stderr


def test_score_rejects_tampered_frozen_bundle_before_validation(tmp_path):
    from hashlib import sha256
    import json

    from scanb.freeze import verified_frozen_manifest

    subprocess.run(['git', 'init'], cwd=tmp_path, capture_output=True, check=True)
    for name in ('results', 'work/development'):
        (tmp_path / name).mkdir(parents=True)
    artifact = tmp_path / 'work/development/model.joblib'
    artifact.write_bytes(b'stored bundle')
    manifest = {'bundles': {'test': {'path': 'work/development/model.joblib',
                                    'sha256': sha256(b'stored bundle').hexdigest()}}}
    (tmp_path / 'results/frozen_manifest.json').write_text(json.dumps(manifest), encoding='utf-8')
    for arguments in (['add', 'results/frozen_manifest.json'],
                      ['-c', 'user.name=Test', '-c', 'user.email=test@example.org',
                       'commit', '-m', 'Frozen model'], ['tag', 'models-frozen-v1']):
        subprocess.run(['git', *arguments], cwd=tmp_path, capture_output=True, check=True)
    assert verified_frozen_manifest(tmp_path) == manifest
    artifact.write_bytes(b'tampered bundle')
    with pytest.raises(SystemExit, match='hash mismatch'):
        verified_frozen_manifest(tmp_path)


def test_frozen_hash_depends_on_model_values_and_not_numpy_dtype_aliasing(tmp_path):
    from dataclasses import replace

    import joblib
    import numpy as np

    from scanb.features import Basis
    from scanb.freeze import _canonical_manifest
    from scanb.models import Bundle, Estimator, file_hash

    genes = ('a', 'b')
    values = [-0.0, np.nextafter(1.0, 2.0)]
    means = {key: np.array(values) for key in ('R-rank', 'R-log')}
    basis = Basis(genes, genes, genes, genes, np.array([0, 1]), means, means.copy())
    estimator = Estimator('ridge', np.array(values))
    model = Bundle('ER', 'ridge', 'R-rank', 'primary', basis, genes, estimator, 0.125, {'C': 0.25}, 5)
    separate_means = {key: np.array(values, dtype=value.dtype.newbyteorder('=')) for key, value in means.items()}
    same_model = replace(model, basis=replace(basis, means=separate_means, scales=separate_means.copy()))
    different_model = replace(same_model, threshold=0.25)

    def artifact(root, bundle):
        path = root / 'work/development/signature/ridge.joblib'
        path.parent.mkdir(parents=True)
        joblib.dump(bundle, path, compress=3, protocol=5)
        manifest = {'inputs': {}, 'bundles': {'ridge': {'path': path.relative_to(root).as_posix(), 'sha256': file_hash(path)}}}
        return manifest, _canonical_manifest(root, manifest)

    original, frozen = artifact(tmp_path / 'original', model)
    parallel, repeated = artifact(tmp_path / 'parallel', same_model)
    _, changed = artifact(tmp_path / 'changed', different_model)
    assert original != parallel
    assert frozen == repeated
    assert frozen != changed
    raw_path = tmp_path / 'parallel' / parallel['bundles']['ridge']['path']
    frozen_path = tmp_path / 'parallel' / repeated['bundles']['ridge']['path']
    assert frozen_path != raw_path
    assert frozen_path.parent == raw_path.parent
    restored = joblib.load(frozen_path)
    np.testing.assert_array_equal(restored.estimator.weights.view(np.uint64), estimator.weights.view(np.uint64))
