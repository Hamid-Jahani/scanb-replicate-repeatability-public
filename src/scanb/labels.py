"""Pathology labels kept separate from the deposited RNA-based predictions."""

import operator

import pandas as pd


COMPARATORS = {'ge': operator.ge, 'eq': operator.eq, 'gt': operator.gt}


def development_labels(metadata, config, *, sensitivity=False):
    binary = {}
    for task, spec in config['tasks'].items():
        readings = pd.to_numeric(metadata[spec['development']], errors='raise')
        cutoff = spec.get('sensitivity_cutoff', spec['cutoff']) if sensitivity else spec['cutoff']
        binary[task] = COMPARATORS[spec['operator']](readings, cutoff).astype('int8')
    return pd.DataFrame(binary, index=metadata.index)


def validation_labels(metadata, config):
    binary = {}
    for task, spec in config['tasks'].items():
        readings = metadata[spec['validation']].astype('string').replace('NA', pd.NA)
        allowed = {'G1', 'G2', 'G3'} if task == 'NHG' else {'0', '1'}
        if not set(readings.dropna()).issubset(allowed):
            raise ValueError(f'Unexpected {task} pathology label')
        binary[task] = readings.eq(spec['validation_positive']).astype('Int8')
    return pd.DataFrame(binary, index=metadata.index)
