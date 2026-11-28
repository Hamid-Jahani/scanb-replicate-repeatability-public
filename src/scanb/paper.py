"""Lint research provenance and build the LaTeX paper and supplement."""

import csv
import json
import re
import shutil
import subprocess


CITES = re.compile(r'\\cite[apt]?(?:\[[^]]*\]){0,2}\{([^}]+)\}')
RESULT_KEYS = re.compile(r'\\res\{([a-z0-9_]+)\}')


def number_lint(source):
    source = re.sub(r'(?<!\\)%[^\n]*', '', source)
    source = RESULT_KEYS.sub('', source)
    source = re.sub(r'\\(?:ref|label|input|url|cite[apt]?)\{[^}]+\}', '', source)
    matches = re.finditer(r'(?<![\w.])(?:[+-]?\d+\.\d+|\d+(?=\s*\\%))', source)
    return [match.group() for match in matches]


def _column(path, name):
    with path.open(encoding='utf-8', newline='') as stream:
        return {row[name] for row in csv.DictReader(stream)}


def verify_citations(root, paths):
    known = _column(root / 'literature/verified.csv', 'key')
    mapped = _column(root / 'literature/claims_map.csv', 'source_key')
    output = set()
    for path in paths:
        source = path.read_text(encoding='utf-8')
        for match in CITES.finditer(source):
            output.update(key.strip() for key in match[1].split(','))
    missing = output - known
    absent = output - mapped
    if missing or absent:
        raise ValueError(f'Unverified citations: {sorted(missing)}. Missing claim map: {sorted(absent)}.')
    return output


def build_paper(root):
    manuscript = root / 'manuscript'
    executable = shutil.which('latexmk')
    if executable is None:
        raise SystemExit('latexmk is required to compile the LaTeX outputs')
    paths = sorted(manuscript.rglob('*.tex'))
    verify_citations(root, paths)
    numbers = json.loads((root / 'results/numbers.json').read_text(encoding='utf-8'))
    for path in paths:
        if path == manuscript / 'generated/numbers.tex':
            continue
        used = set(RESULT_KEYS.findall(path.read_text(encoding='utf-8')))
        if used - numbers.keys():
            raise ValueError(f'Missing numeric keys in {path.name}: {sorted(used - numbers.keys())}')
    for section in ('abstract', 'results', 'discussion'):
        source = (manuscript / f'sections/{section}.tex').read_text(encoding='utf-8')
        bare = number_lint(source)
        if bare:
            raise ValueError(f'Bare result numbers in {section}: {bare}')
    for name in ('main', 'supplement'):
        subprocess.run([executable, '-pdf', '-interaction=nonstopmode', '-halt-on-error', f'{name}.tex'],
                       cwd=manuscript, check=True)
        log = (manuscript / f'{name}.log').read_text(encoding='utf-8', errors='replace')
        if re.search(r'(Citation.+undefined|Reference.+undefined|There were undefined references|Undefined result key)', log):
            raise SystemExit(f'{name}.pdf contains an undefined citation, reference, or result')
    return [manuscript / 'main.pdf', manuscript / 'supplement.pdf']
