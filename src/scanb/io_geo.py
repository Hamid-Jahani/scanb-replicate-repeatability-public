"""Ingest the deposited GEO files without transforming expression values."""

import csv
import gzip
import json
import shutil

import numpy as np
import pandas as pd

from .pairs import pair_table


def read_series_rows(rows):
    characteristics = []
    identity_rows = {}
    identity_fields = {
        '!Sample_title': 'sample',
        '!Sample_geo_accession': 'geo_accession',
        '!Sample_platform_id': 'platform_id',
    }
    for row in rows:
        if row and row[0] in identity_fields:
            identity_rows[identity_fields[row[0]]] = row[1:]
        if row and row[0] == '!Sample_characteristics_ch1':
            characteristics.append(row[1:])

    samples = pd.Index(identity_rows.pop('sample'), name='sample')
    if not samples.is_unique:
        raise ValueError('Duplicate metadata sample IDs')
    records = [{} for _ in samples]
    for row in characteristics:
        for record, cell in zip(records, row, strict=True):
            key, separator, value = cell.partition(':')
            key = key.strip().lower()
            if not separator or not key or key in record:
                raise ValueError(f'Invalid or duplicate characteristic {cell!r}')
            record[key] = value.strip()

    metadata = pd.DataFrame.from_records(records, index=samples).fillna('NA')
    for key, values in identity_rows.items():
        metadata[key] = values
    return metadata


def read_series_matrix(path):
    with gzip.open(path, 'rt', encoding='utf-8-sig', newline='') as file:
        return read_series_rows(csv.reader(file, delimiter='\t'))


def load_development_metadata(root, config):
    return read_series_matrix(root / 'datasets' / config['inputs']['development_metadata'])


def load_validation_metadata(root, config):
    paths = config['inputs']['validation_metadata']
    return pd.concat(
        [read_series_matrix(root / 'datasets' / path) for path in paths],
        verify_integrity=True,
    )


def load_metadata(root, config):
    return load_development_metadata(root, config), load_validation_metadata(root, config)


def read_expression(path, retain=None):
    with gzip.open(path, 'rt', encoding='utf-8-sig', newline='') as file:
        gene_field, *samples = next(csv.reader(file))
    if len(samples) != len(set(samples)):
        raise ValueError(f'{path.name}: duplicate profile columns')

    gene_field = gene_field or 'gene'
    seen = set()
    frames = []
    with pd.read_csv(
        path, header=0, names=[gene_field, *samples], index_col=0,
        dtype={gene_field: str, **dict.fromkeys(samples, np.float32)},
        keep_default_na=False, na_values={sample: ['NA', 'NaN', ''] for sample in samples},
        chunksize=256,
    ) as reader:
        for chunk in reader:
            genes = set(chunk.index)
            if len(genes) != len(chunk) or genes.intersection(seen):
                raise ValueError(f'{path.name}: duplicate gene symbols')
            if '' in genes or not np.isfinite(chunk.to_numpy()).all():
                raise ValueError(f'{path.name}: missing gene or nonfinite expression value')
            seen.update(genes)
            if retain is not None:
                chunk = chunk.loc[chunk.index.isin(retain)]
            if not chunk.empty:
                frames.append(chunk)
    expression = pd.concat(frames).sort_index() if frames else pd.DataFrame(columns=samples)
    expression.index.name = 'gene'
    return expression, (len(seen), len(samples))


def _publish(frame, path):
    temporary = path.with_suffix('.tmp.parquet')
    frame.to_parquet(temporary, compression='zstd')
    temporary.replace(path)


def ingest(root, config):
    work = root / 'work'
    work.mkdir(exist_ok=True)
    if shutil.disk_usage(work).free < config['resources']['minimum_free_bytes']:
        raise OSError('Free workspace disk is below 1.5 GB')
    datasets = root / 'datasets'
    names = config['inputs']
    source_paths = [datasets / name for name in (
        names['development_expression'], names['validation_expression'],
        names['development_metadata'], *names['validation_metadata'],
    )]
    sources = {
        file.name: [file.stat().st_size, file.stat().st_mtime_ns]
        for file in source_paths
    }
    receipt_path = work / 'ingest.json'
    output = [work / name for name in ('dev.parquet', 'val.parquet', 'pairs.csv')]
    if receipt_path.is_file() and all(path.is_file() for path in output):
        receipt = json.loads(receipt_path.read_text(encoding='utf-8'))
        if receipt.get('sources') == sources:
            return receipt
    receipt_path.unlink(missing_ok=True)

    dev_metadata, val_metadata = load_metadata(root, config)
    dev, dev_shape = read_expression(source_paths[0])
    validation, val_shape = read_expression(source_paths[1], set(dev.index))
    shared = validation.index
    if len(shared) != config['features']['shared_genes']:
        raise ValueError(f'Expected {config["features"]["shared_genes"]} shared genes, found {len(shared)}')
    if set(dev.columns) != set(dev_metadata.index) or set(validation.columns) != set(val_metadata.index):
        raise ValueError('Expression profile names and GEO metadata do not match')

    _publish(dev.loc[shared], output[0])
    _publish(validation, output[1])
    pair_table(val_metadata).to_csv(output[2], index=False)
    if sum(path.stat().st_size for path in work.rglob('*') if path.is_file()) > config['resources']['maximum_work_bytes']:
        raise OSError('Working cache is above 1.5 GB')
    receipt = {
        'development_input_shape': list(dev_shape),
        'validation_input_shape': list(val_shape),
        'shared_genes': len(shared),
        'sources': sources,
    }
    temporary = receipt_path.with_suffix('.tmp')
    temporary.write_text(json.dumps(receipt, indent=2) + '\n', encoding='utf-8')
    temporary.replace(receipt_path)
    return receipt
