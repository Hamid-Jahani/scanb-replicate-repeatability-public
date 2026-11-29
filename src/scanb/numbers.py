"""Render traceable numeric values and a strict LaTeX result macro."""

import json
from math import isfinite
import re


FORMATS = {
    'count': lambda x: f'{int(x):,}',
    'year': lambda x: str(int(x)),
    'decimal': lambda x: f'{x:.3f}',
    'percent': lambda x: f'{100 * x:.2f}\\%',
    'percentage_points': lambda x: f'{100 * x:+.2f}',
    'probability': lambda x: f'{x:.3g}' if 0 < x < .0001 else f'{x:.4f}',
    'scientific': lambda x: f'{x:.3g}',
}


def slug(*parts):
    return '_'.join(re.sub(r'[^a-z0-9]+', '_', str(part).lower()).strip('_') for part in parts)


class NumberRegistry:
    def __init__(self):
        self.values = {}
        self.sources = {}
        self.display = {}

    def add(self, key, value, source, *, format='decimal'):
        if not re.fullmatch(r'[a-z0-9_]+', key):
            raise ValueError(f'Invalid numeric key {key!r}')
        if not isfinite(value):
            raise ValueError(f'Number {key} is not finite')
        integer = format in ('count', 'year')
        if integer and int(value) != value:
            raise ValueError(f'Number {key} is not an integer')
        raw = int(value) if integer else float(value)
        rendered = FORMATS[format](value)
        if key in self.values and (raw, rendered, source) != (self.values[key], self.display[key], self.sources[key]):
            raise ValueError(f'Number {key} has conflicting values, sources, or formats')
        self.values[key], self.display[key], self.sources[key] = raw, rendered, source
        return f'\\res{{{key}}}'

    def write(self, root):
        results = root / 'results'
        generated = root / 'manuscript/generated'
        results.mkdir(parents=True, exist_ok=True)
        generated.mkdir(parents=True, exist_ok=True)
        (results / 'numbers.json').write_text(json.dumps(self.values, indent=2, sort_keys=True, allow_nan=False) + '\n', encoding='utf-8')
        (results / 'number_sources.json').write_text(json.dumps(self.sources, indent=2, sort_keys=True) + '\n', encoding='utf-8')
        lines = [r'\makeatletter', r'\newcommand{\res}[1]{%',
                 r'  \@ifundefined{scanb@#1}{\PackageError{scanb}{Undefined result key #1}{Regenerate results/numbers.json}}{\csname scanb@#1\endcsname}}',
                 r'\makeatother']
        for key, rendered in sorted(self.display.items()):
            lines.append(f'\\expandafter\\def\\csname scanb@{key}\\endcsname{{{rendered}}}')
        (generated / 'numbers.tex').write_text('\n'.join(lines) + '\n', encoding='utf-8')


def run_numbers(root, config):
    from .tables import run_tables

    values = run_tables(root, config)
    values.write(root)
    return len(values.values)
