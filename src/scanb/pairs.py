"""Replicate pairing from the deposited SCAN-B identifiers."""

import re

import pandas as pd


TOKEN = re.compile(r'^([a-z]+)(\d*)$')


def parse_tokens(suffix):
    tokens = []
    for token in suffix.split('.'):
        match = TOKEN.fullmatch(token)
        if match is None:
            raise ValueError(f'Invalid processing token {token!r}')
        name, counter = match.groups()
        tokens.append((name, int(counter or '1')))
    return tokens


def classify_pair(primary_id, replicate_id):
    *primary_prefix, primary_suffix = primary_id.split('.', 3)
    *replicate_prefix, replicate_suffix = replicate_id.split('.', 3)
    if len(primary_prefix) != 3 or primary_prefix != replicate_prefix:
        raise ValueError(f'Inconsistent tumor prefix for {primary_id!r} and {replicate_id!r}')
    primary = dict(parse_tokens(primary_suffix))
    replicate = dict(parse_tokens(replicate_suffix))
    library = primary['m'] != replicate['m']
    sequencing = primary['g'] != replicate['g']
    if not (library or sequencing):
        raise ValueError(f'No library or sequencing counter change for {primary_id!r} and {replicate_id!r}')
    kind, step = ('new_library', 'm') if library else ('resequenced', 'g')
    later = 'primary' if primary[step] > replicate[step] else 'replicate'
    return kind, later, library and sequencing


def pair_table(metadata):
    replicates = sorted(metadata.index[metadata.index.str.endswith('repl')], key=lambda s: int(s[1:-4]))
    rows = []
    for replicate in replicates:
        primary = replicate.removesuffix('repl')
        first = metadata.loc[primary]
        second = metadata.loc[replicate]
        kind, later, mixed = classify_pair(first['scan-b external id'], second['scan-b external id'])
        primary_is_later = later == 'primary'
        rows.append({
            'primary': primary,
            'replicate': replicate,
            'earlier': replicate if primary_is_later else primary,
            'later': primary if primary_is_later else replicate,
            'primary_is_later': primary_is_later,
            'type': kind,
            'mixed': mixed,
            'platform': 'same' if first['instrument model'] == second['instrument model'] else 'cross',
            'primary_platform': first['instrument model'],
            'replicate_platform': second['instrument model'],
            'pam50_discordant': first['pam50 subtype'] != second['pam50 subtype'],
        })
    return pd.DataFrame.from_records(rows)
