"""Record provenance and confirm a completed clean-clone reproduction."""

import json
import math
from pathlib import Path
import re
import subprocess
import sys


CLAIMS = {
    'C1': ('Decisions and continuous scores', 'ridge_sigma_w_over_sd_t', 'src/scanb/reliability.py', 'Figures 2–3 and Table 2'),
    'C2': ('Cohort reclassification and gray zone', 'ridge_err', 'src/scanb/reliability.py', 'Figure 3 and Table 3'),
    'C3': ('Model and representation contrasts', 'model_contrast_sigma_w_over_sd_t', 'src/scanb/compare.py', 'Figure 4 and Table 2'),
    'C4': ('Explanations and matched comparison', 'ridge_paired_contrast_top_10_overlap', 'src/scanb/reliability.py', 'Figure 5'),
    'C5': ('Noise structure and held-out prediction', 'g3_coverage', 'src/scanb/noise.py', 'Figure 6 and extended noise tables'),
    'C6': ('Training-sample variability and discordance', 'refit_ratio', 'src/scanb/controls.py', 'Figure 6 and Table 3'),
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


def finalize_audit(root, clone):
    numbers = verify_numbers(root, clone)
    for checkout in (root, clone):
        for name in ('main.pdf', 'supplement.pdf'):
            path = checkout / 'manuscript' / name
            if not path.is_file() or path.stat().st_size == 0:
                raise ValueError(f'Missing reproduced document {path}')
    reviewers = ('statistical', 'genomics', 'explainability', 'reproducibility')
    for reviewer in reviewers:
        path = root / 'review' / f'round2_{reviewer}.md'
        if not path.is_file() or not re.search(r'(?mi)^open major issues\s*[:=-]\s*0\s*$', path.read_text(encoding='utf-8')):
            raise ValueError(f'Round-two review is not cleared: {reviewer}')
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
    heading = ['# Final reproducibility audit', '', f'Protocol commit `{protocol}` and model freeze `{frozen}` preceded their respective validation steps.',
               '', f'A fresh clone reproduced {len(numbers):,} registered values to a relative tolerance of 1e-6 and rebuilt both PDFs.',
               '', 'The compiled study remains a draft until the author decisions in HUMAN_TODO.md are complete.', '',
               '| Claim | Quantity | Numeric keys and values | Result source | Script | Location |',
               '|---|---|---|---|---|---|']
    for claim, (quantity, prefix, script, location) in CLAIMS.items():
        keys = (prefix + '_min', prefix + '_max')
        rendered = ', '.join(f'`{key}` = {numbers[key]:.8g}' for key in keys)
        heading.append(f'| {claim} | {quantity} | {rendered} | {sources[keys[0]]} | `{script}` | {location} |')
    result = root / 'reports/FINAL_AUDIT.md'
    result.write_text('\n'.join(heading) + '\n', encoding='utf-8')
    return result


if __name__ == '__main__':
    print(finalize_audit(Path(sys.argv[1]), Path(sys.argv[2])))
