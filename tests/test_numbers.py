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


def test_small_p_value_does_not_display_as_zero():
    from scanb.numbers import NumberRegistry

    numbers = NumberRegistry()
    value = 2.52632e-5
    numbers.add('run_order_p', value, 'run_order.csv', format='probability')
    numbers.add('comparison_p', .02163, 'fixture.csv', format='probability')
    assert numbers.values['run_order_p'] == value
    assert numbers.display['run_order_p'] == '2.53e-05'
    assert numbers.display['comparison_p'] == '0.0216'
