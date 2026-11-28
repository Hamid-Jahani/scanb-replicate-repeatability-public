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
