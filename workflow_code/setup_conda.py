#!/usr/bin/env python3
"""Install module environments locally, without running the workflow."""
import argparse
import json
import os
import platform
from pathlib import Path
import shutil
import subprocess


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--prefix', required=True, type=Path)
    parser.add_argument('--conda', default=shutil.which('conda'))
    parser.add_argument('--platform', help='Optional Conda subdir, e.g. osx-64 (requires Rosetta on Apple Silicon)')
    parser.add_argument('--only', nargs='+', help='Environment stems to install')
    args = parser.parse_args()
    if not args.conda:
        parser.error('Conda not found; supply --conda /path/to/conda')
    recipes = sorted((Path(__file__).resolve().parent / 'envs').glob('*.yml'))
    if args.only:
        unknown = set(args.only) - {p.stem for p in recipes}
        if unknown:
            parser.error('Unknown environments: ' + ', '.join(sorted(unknown)))
        recipes = [p for p in recipes if p.stem in args.only]
    root = args.prefix.expanduser().resolve()
    root.mkdir(parents=True, exist_ok=True)
    logs = root / 'setup-logs'
    logs.mkdir(exist_ok=True)
    env = os.environ.copy()
    env['CONDA_CHANNEL_PRIORITY'] = 'strict'
    if args.platform:
        env['CONDA_SUBDIR'] = args.platform
    target_platform = args.platform or os.environ.get('CONDA_SUBDIR', '')
    is_macos = target_platform.startswith('osx-') if target_platform else platform.system() == 'Darwin'
    if is_macos:
        recipes = [p.parent / 'macos' / p.name if p.stem == 'ucsc' else p for p in recipes]
    status_file = logs / 'status.json'
    results = json.loads(status_file.read_text()) if status_file.exists() else {}
    for recipe in recipes:
        target = root / recipe.stem
        if results.get(recipe.stem, '').startswith(('failed', 'blocked')) and target.exists():
            results[recipe.stem] = 'blocked: previous installation failed; inspect prefix before retrying'
            continue
        if (target / 'conda-meta/history').exists():
            results[recipe.stem] = 'existing (not modified)'
            print(recipe.stem + ': existing (not modified)', flush=True)
            continue
        if target.exists() and any(target.iterdir()):
            results[recipe.stem] = 'blocked: incomplete prefix; inspect before retrying'
            continue
        install_env = env.copy()
        print(recipe.stem + ': installing', flush=True)
        with (logs / (recipe.stem + '.log')).open('w') as log:
            result = subprocess.run([args.conda, 'env', 'create', '--yes', '--prefix', str(target), '--file', str(recipe)], env=install_env, stdout=log, stderr=subprocess.STDOUT)
        results[recipe.stem] = 'installed' if result.returncode == 0 else 'failed; see setup-logs/' + recipe.stem + '.log'
        print(recipe.stem + ': ' + results[recipe.stem], flush=True)
        (logs / 'status.json').write_text(json.dumps(results, indent=2) + '\n')
    (logs / 'status.json').write_text(json.dumps(results, indent=2) + '\n')
    return int(any(v.startswith(('failed', 'blocked')) for v in results.values()))


if __name__ == '__main__':
    raise SystemExit(main())
