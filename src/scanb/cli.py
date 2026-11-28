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
    parser.add_argument('--rebuild', action='store_true', help='refit development bundles from scratch')
    parser.add_argument('--workers', type=int, default=4, choices=range(1, 11), help='concurrent development fits or noise batches')
    parser.add_argument('--verify-refit', action='store_true', help='verify freeze with a separate cold refit')
    parser.add_argument('--verify-literature', action='store_true', help='verify source metadata before the manuscript build')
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
    if args.stage == 'qc':
        from .qc import run_qc

        pairs = run_qc(root, config)
        print(f'Identity QC passed for {pairs["passes_qc"].sum()} of {len(pairs)} pairs')
        return
    if args.stage == 'develop':
        from .models import run_develop

        manifest = run_develop(root, config, workers=args.workers, rebuild=args.rebuild)
        print(f'Developed {len(manifest["bundles"])} model bundles')
        return
    if args.stage == 'freeze':
        from .freeze import freeze, verify_cold_refit

        if args.verify_refit:
            print(json.dumps(verify_cold_refit(root, config, workers=args.workers), indent=2))
        manifest = freeze(root)
        print(f'Frozen manifest contains {len(manifest["bundles"])} model bundles')
        return
    if args.stage == 'score':
        from .scoring import run_score

        scores = run_score(root, config)
        print(f'Scored {scores["sample"].nunique()} profiles for {scores["bundle"].nunique()} bundles')
        return
    if args.stage == 'reliability':
        from .reliability import run_reliability

        rows = run_reliability(root, config)
        print(f'Wrote {len(rows)} reliability estimates')
        return
    if args.stage == 'compare':
        from .compare import run_compare

        path, contrasts = run_compare(root, config)
        print(f'Wrote {path} ridge path estimates and {contrasts} model contrasts')
        return
    if args.stage == 'controls':
        from .controls import run_controls

        print(json.dumps(run_controls(root, config), indent=2))
        return
    if args.stage == 'noise':
        from .noise import run_noise

        print(f'Wrote {run_noise(root, config, workers=min(args.workers, 4))} held-out noise records')
        return
    if args.stage == 'tables':
        from .tables import run_tables

        run_tables(root, config)
        print('Generated LaTeX tables from frozen results')
        return
    if args.stage == 'figures':
        from .figures import run_figures

        print(f'Rendered {run_figures(root, config)} vector figures with PNG previews')
        return
    if args.stage == 'numbers':
        from .numbers import run_numbers

        print(f'Registered {run_numbers(root, config)} traceable manuscript numbers')
        return
    if args.stage == 'paper':
        from .paper import build_paper

        if args.verify_literature:
            from .literature import verify_literature

            verify_literature(root)
        for path in build_paper(root):
            print(path)
        return
    if args.stage == 'all':
        from .external import run_external

        for stage in ('ingest', 'qc', 'develop', 'freeze', 'score', 'reliability', 'compare', 'controls', 'noise'):
            main([stage, '--workers', str(args.workers)])
        print(json.dumps(run_external(root, config), indent=2))
        for stage in ('figures', 'tables', 'numbers', 'paper'):
            main([stage])
        return
    raise SystemExit(f'Stage {args.stage} has not been implemented')


if __name__ == '__main__':
    main()
