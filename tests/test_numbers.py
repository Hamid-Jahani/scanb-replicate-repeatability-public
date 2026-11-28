import json

import pytest


def test_number_registry_keeps_raw_values_and_formats_latex(tmp_path):
    from scanb.numbers import NumberRegistry

    registry = NumberRegistry()
    registry.add('pair_count', 136, 'fixture.csv', format='count')
    assert registry.add('flip_rate', .025, 'fixture.csv', format='percent') == r'\res{flip_rate}'
    registry.write(tmp_path)
    data = json.loads((tmp_path / 'results/numbers.json').read_text())
    assert data == {'flip_rate': .025, 'pair_count': 136}
    assert r'2.50\%' in (tmp_path / 'manuscript/generated/numbers.tex').read_text()


def test_number_registry_rejects_conflicts_and_nonfinite_values():
    from scanb.numbers import NumberRegistry

    numbers = NumberRegistry()
    numbers.add('pair_count', 136, 'fixture.csv')
    with pytest.raises(ValueError, match='conflicting'):
        numbers.add('pair_count', 135, 'fixture.csv')
    with pytest.raises(ValueError, match='finite'):
        numbers.add('missing', float('nan'), 'fixture.csv')
