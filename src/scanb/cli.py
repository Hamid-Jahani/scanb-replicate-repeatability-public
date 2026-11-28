"""Entry point for the staged SCAN-B analysis."""

import argparse
import json
from pathlib import Path

import yaml

from .io_geo import ingest


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('stage', choices=('ingest',))
    args = parser.parse_args(argv)
    root = Path.cwd()
    config = yaml.safe_load((root / 'config/analysis.yaml').read_text(encoding='utf-8'))
    if args.stage == 'ingest':
        print(json.dumps(ingest(root, config), indent=2))


if __name__ == '__main__':
    main()
