"""Entry point for the staged SCAN-B analysis."""

import argparse
import json
from pathlib import Path
import subprocess

import yaml

STAGES = (
    'ingest', 'qc', 'develop', 'freeze', 'score', 'reliability', 'compare',
    'noise', 'controls', 'figures', 'tables', 'numbers', 'paper', 'all',
)


def require_tag(root, name):
    check = subprocess.run(
        ['git', 'merge-base', '--is-ancestor', f'refs/tags/{name}^{{commit}}', 'HEAD'],
        cwd=root, capture_output=True,
    )
    if check.returncode:
        raise SystemExit(f'Required Git tag {name} must identify a commit in the current history')


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('stage', choices=STAGES)
    args = parser.parse_args(argv)
    root = Path.cwd()
    if args.stage != 'ingest':
        require_tag(root, 'protocol-v1')
    if args.stage in STAGES[STAGES.index('score'):]:
        require_tag(root, 'models-frozen-v1')
    config = yaml.safe_load((root / 'config/analysis.yaml').read_text(encoding='utf-8'))
    if args.stage == 'ingest':
        from .io_geo import ingest

        print(json.dumps(ingest(root, config), indent=2))
        return
    raise SystemExit(f'Stage {args.stage} has not been implemented')


if __name__ == '__main__':
    main()
