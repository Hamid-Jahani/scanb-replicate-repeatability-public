"""Check representation compatibility for the optional external cohort."""

import json

import pandas as pd
import requests

from .models import file_hash


DEPOSIT = 'https://data.mendeley.com/datasets/yzxtxn4nmd/4'
ANNOTATION_URL = ('https://data.mendeley.com/public-files/datasets/yzxtxn4nmd/files/'
                  '4d4f41c8-efbd-4d3e-abb0-a210701dd634/file_downloaded')


def run_external(root, config):
    """Check the representation before any external expression is downloaded."""
    work = root / 'work'
    if not (root / 'results/tables/dose_checks.csv').is_file():
        raise SystemExit('Complete P7 before executing the external-confirmation gate')
    receipt = root / 'results/external_confirmation.json'
    annotation = work / 'mendeley-gene-annotations.tsv'
    genes = pd.read_parquet(work / 'dev.parquet', columns=[]).index
    evidence = {'deposit': DEPOSIT, 'annotation_url': ANNOTATION_URL, 'shared_gene_count': len(genes)}
    if receipt.is_file():
        recorded = json.loads(receipt.read_text(encoding='utf-8'))
        if (recorded.get('reason') == 'frozen_universe_not_mapped' and
                all(recorded.get(key) == value for key, value in evidence.items()) and
                set(recorded['unmapped_genes']).issubset(genes)):
            return recorded
    try:
        if not annotation.is_file():
            response = requests.get(ANNOTATION_URL, timeout=(10, 45))
            response.raise_for_status()
            annotation.write_bytes(response.content)
    except requests.RequestException:
        evidence.update(decision='no_go', reason='metadata_unavailable')
    else:
        names = pd.read_csv(annotation, sep='\t', dtype=str, usecols=['Gene.Name', 'HGNC'])
        available = set(names['Gene.Name'].dropna()) | set(names['HGNC'].dropna())
        absent = list(genes[~genes.isin(available)])
        if not absent:
            raise RuntimeError('External annotation has changed. Verify mappings and all enrollment gates before scoring.')
        evidence.update(decision='no_go', reason='frozen_universe_not_mapped', unmapped_genes=absent,
                        unmapped_gene_count=len(absent), annotation_sha256=file_hash(annotation))
    receipt.write_text(json.dumps(evidence, indent=2, sort_keys=True) + '\n', encoding='utf-8')
    return evidence
