"""Record provenance and confirm a completed clean-clone reproduction."""

import argparse
from collections import defaultdict
import json
import math
from pathlib import Path
import re
import subprocess

from .paper import RESULT_KEYS


CLAIMS = {
    'C1': ('Decisions and continuous scores', 'ridge_sigma_w_over_sd_t', 'src/scanb/reliability.py', 'Figures 2–3 and Table 2'),
    'C2': ('Cohort reclassification and gray zone', 'ridge_err', 'src/scanb/reliability.py', 'Figure 3 and Table 3'),
    'C3': ('Model and representation contrasts', 'model_contrast_sigma_w_over_sd_t', 'src/scanb/compare.py', 'Figure 4 and Table 2'),
    'C4': ('Explanations and matched comparison', 'ridge_paired_contrast_top_10_overlap', 'src/scanb/reliability.py', 'Figure 5'),
    'C5': ('Noise structure and held-out prediction', 'g3_coverage', 'src/scanb/noise.py', 'Figure 6 and extended noise tables'),
    'C6': ('Training-sample variability and discordance', 'refit_ratio', 'src/scanb/controls.py', 'Figure 6 and Table 3'),
}

NUMBER_GENERATORS = {
    'config/analysis.yaml': 'tables',
    'literature/claims_map.csv': 'tables',
    'work/ingest.json': 'io_geo',
    'pair_qc.csv': 'qc',
    'development_performance.csv': 'models',
    'score_checks.csv': 'scoring',
    'accuracy.csv': 'reliability',
    'reliability.csv': 'reliability',
    'explanation_reliability.csv': 'reliability',
    'model_contrasts.csv': 'compare',
    'ridge_path.csv': 'compare',
    'discordance.csv': 'controls',
    'reader_context.csv': 'controls',
    'representativeness.csv': 'controls',
    'run_order.csv': 'controls',
    'training_refits.csv': 'controls',
    'dose_response.csv': 'noise',
    'gene_level_err.csv': 'noise',
    'noise_coverage.csv': 'noise',
    'noise_flip_validation.csv': 'noise',
    'noise_pinball.csv': 'noise',
    'variance_ratio.csv': 'noise',
    'external_confirmation.json': 'external',
}


def _json(path):
    return json.loads(path.read_text(encoding='utf-8'))


def _git(root, *arguments):
    return subprocess.check_output(['git', *arguments], cwd=root, text=True).strip()


def verify_numbers(root, clone):
    first = _json(root / 'results/numbers.json')
    second = _json(clone / 'results/numbers.json')
    if first.keys() != second.keys():
        raise ValueError('The two numeric manifests contain different keys')
    changed = [key for key, value in first.items()
               if (value != second[key] if isinstance(value, int) else not math.isclose(value, second[key], rel_tol=1e-6, abs_tol=0))]
    if changed:
        raise ValueError(f'Numeric reproduction mismatch for {len(changed)} keys: {changed[:10]}')
    return first


def verify_review(root):
    review = root / 'review'
    reviewers = ('statistical', 'genomics', 'explainability', 'reproducibility')
    first_round = [f'round1_{reviewer}.md' for reviewer in reviewers] + ['response_round1.md']
    for filename in first_round:
        path = review / filename
        if not path.is_file() or not path.read_text(encoding='utf-8').strip():
            raise ValueError(f'Missing first-round review record: {filename}')
    for reviewer in reviewers:
        path = review / f'round2_{reviewer}.md'
        if not path.is_file() or not re.search(r'(?mi)^open major issues\s*[:=-]\s*0\s*$', path.read_text(encoding='utf-8')):
            raise ValueError(f'Round-two review is not cleared: {reviewer}')


def section_number_trace(root, numbers, sources):
    sections_by_key = defaultdict(list)
    for section in ('abstract', 'results'):
        text = (root / 'manuscript' / 'sections' / f'{section}.tex').read_text(encoding='utf-8')
        for key in set(RESULT_KEYS.findall(text)):
            sections_by_key[key].append(section.title())
    rows = []
    for key, sections in sorted(sections_by_key.items()):
        source = sources.get(key)
        if key not in numbers or source not in NUMBER_GENERATORS:
            raise ValueError(f'No complete numeric provenance for {key} in {", ".join(sections)}')
        rows.append((key, numbers[key], ', '.join(sections), source, f'src/scanb/{NUMBER_GENERATORS[source]}.py'))
    return rows


def finalize_audit(root, clone):
    verify_review(root)
    numbers = verify_numbers(root, clone)
    reviewed = _git(root, 'rev-parse', 'HEAD')
    if _git(clone, 'rev-parse', 'HEAD') != reviewed:
        raise ValueError('The clean run must use the reviewed study commit')
    for checkout in (root, clone):
        for name in ('main.pdf', 'supplement.pdf'):
            path = checkout / 'manuscript' / name
            if not path.is_file() or path.stat().st_size == 0:
                raise ValueError(f'Missing reproduced document {path}')
    protocol = _git(root, 'rev-parse', 'protocol-v1^{commit}')
    frozen = _git(root, 'rev-parse', 'models-frozen-v1^{commit}')
    scores = _git(root, 'log', '--diff-filter=A', '--format=%H', '-1', '--', 'results/scores.parquet')
    qc = _git(root, 'log', '--diff-filter=A', '--format=%H', '-1', '--', 'results/tables/pair_qc.csv')
    if protocol == qc or frozen == scores or not qc or not scores:
        raise ValueError('Protocol, model, QC, and scoring commits require distinct ordered checkpoints')
    for before, after in ((protocol, qc), (protocol, frozen), (frozen, scores)):
        subprocess.run(['git', 'merge-base', '--is-ancestor', before, after], cwd=root, check=True)
    sources = _json(root / 'results/number_sources.json')
    if sources.keys() != numbers.keys():
        raise ValueError('Each manuscript number requires an output source')
    if sources != _json(clone / 'results/number_sources.json'):
        raise ValueError('Numeric provenance differs between the reviewed and clean checkouts')
    external_receipt = 'results/external_confirmation.json'
    if _json(root / external_receipt) != _json(clone / external_receipt):
        raise ValueError('External annotation-gate evidence differs between the reviewed and clean checkouts')
    comparison = ('The two numeric manifests were byte-for-byte identical.'
                  if (root / 'results/numbers.json').read_bytes() == (clone / 'results/numbers.json').read_bytes()
                  else 'The manifests differed in their serialized bytes and passed the numeric tolerance.')
    external = (' The clean run also regenerated the matching external gate receipt from the public annotation.'
                if (clone / 'work/committed-external-confirmation.json').is_file() else '')
    heading = ['# Final reproducibility audit', '', f'Protocol commit `{protocol}` and model freeze `{frozen}` preceded their respective validation steps.',
               '', f'A fresh clone of `{reviewed}` reproduced {len(numbers):,} registered values and rebuilt both PDFs. '
               'Integer values matched exactly and floating-point values matched within a relative tolerance of 1e-6. '
               f'The numeric source maps matched. {comparison}{external}',
               '', 'The compiled study remains a draft until the author decisions in HUMAN_TODO.md are complete.', '',
               '| Claim | Quantity | Numeric keys and values | Result source | Script | Location |',
               '|---|---|---|---|---|---|']
    for claim, (quantity, prefix, script, location) in CLAIMS.items():
        keys = (prefix + '_min', prefix + '_max')
        rendered = ', '.join(f'`{key}` = {numbers[key]:.8g}' for key in keys)
        heading.append(f'| {claim} | {quantity} | {rendered} | {sources[keys[0]]} | `{script}` | {location} |')
    heading += ['', '## Numbers in the abstract and Results', '',
                '| Registry key | Value | Manuscript section | Result source | Script |',
                '|---|---:|---|---|---|']
    for key, value, sections, source, script in section_number_trace(root, numbers, sources):
        heading.append(f'| `{key}` | {value} | {sections} | `{source}` | `{script}` |')
    result = root / 'reports/FINAL_AUDIT.md'
    result.write_text('\n'.join(heading) + '\n', encoding='utf-8')
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root', type=Path)
    parser.add_argument('clone', nargs='?', type=Path)
    parser.add_argument('--preflight', action='store_true', help='check the review records before starting a rerun')
    args = parser.parse_args()
    if args.preflight:
        verify_review(args.root)
    elif args.clone is None:
        parser.error('the reproduced clone is required for the final audit')
    else:
        print(finalize_audit(args.root, args.clone))
