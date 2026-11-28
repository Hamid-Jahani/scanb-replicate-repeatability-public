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
