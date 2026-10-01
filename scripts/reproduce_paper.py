#!/usr/bin/env python3
"""Reproduce paper Figures 1 and 2, using only the explicitly selected runs."""
import argparse
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys

from analyze_figure1 import analyze, config
from simulation_paths import simulation_root

ROOT = Path(__file__).resolve().parents[1]


def selected_runs():
    return json.loads((ROOT / 'data/paper_runs.json').read_text())['runs']


def simulation_command(entry, destination, threads):
    c = entry['config']
    if entry['target'] == 'gaussian':
        driver = 'simulate_figure1.jl'
        keys = ('move', 'd', 'L', 'tuning', 'nsweeps', 'nrep', 'seed')
    elif entry['target'] == 'bimodal':
        driver = 'simulate_bimodal.jl'
        keys = ('move', 'nsweeps', 'nrep', 'seed')
    else:
        driver = 'simulate_rosenbrock.jl'
        keys = ('move', 'L', 'sigma', 'nsweeps', 'nrep', 'seed')
    return ['julia', '--project=.', f'--threads={threads}',
            str(ROOT / 'scripts' / driver), *[c[k] for k in keys], str(destination)]


def check_run(entry, root):
    run = root / entry['path']
    if not (run / 'COMPLETE').is_file():
        raise RuntimeError(f'Missing/incomplete run: {run}')
    if config(run / 'config.txt') != entry['config']:
        raise RuntimeError(f'Configuration differs from paper manifest: {run}')
    c = entry['config']
    nrep = int(c['nrep'])
    ncols = int(c['d']) if entry['target'] == 'gaussian' else 3
    size = 4 * int(c['nsweeps']) * ncols
    expected = {f'rep_{i:04d}.bin' for i in range(1, nrep + 1)}
    if {p.name for p in run.glob('rep_*.bin')} != expected:
        raise RuntimeError(f'Replica set differs: {run}')
    for name in expected:
        if (run / name).stat().st_size != size:
            raise RuntimeError(f'Trace size mismatch: {run / name}')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, default=ROOT / 'outputs/reproduced_paper')
    parser.add_argument('--check-data', action='store_true', help='Validate all selected raw runs and exit')
    parser.add_argument('--simulate', action='store_true', help='Generate missing selected runs, then analyze; expensive')
    parser.add_argument('--analyze', action='store_true', help='Recompute ACFs/IATs from raw runs or their replica caches')
    parser.add_argument('--curve', action='store_true', help='Recompute the MP curve and quadrature convergence checks')
    parser.add_argument('--threads', type=int, default=8)
    args = parser.parse_args()
    if args.threads < 1: parser.error('--threads must be positive')
    raw = simulation_root()
    entries = selected_runs()
    if args.simulate:
        for entry in entries:
            run = raw / entry['path']
            if not (run / 'COMPLETE').exists():
                if run.exists(): raise RuntimeError(f'Refusing to overwrite incomplete run: {run}')
                run.parent.mkdir(parents=True, exist_ok=True)
                subprocess.run(simulation_command(entry, run, args.threads), cwd=ROOT, check=True)
            check_run(entry, raw)
        args.analyze = True
    if args.check_data or args.analyze:
        for entry in entries: check_run(entry, raw)
        print(f'Validated {len(entries)} selected runs and {sum(int(e["config"]["nrep"]) for e in entries)} raw replicas.', flush=True)
    if args.check_data and not args.simulate: return
    out = args.output.resolve()
    if out == (ROOT / 'outputs').resolve():
        parser.error('Choose a reconstruction directory, not the canonical outputs directory')
    out.mkdir(parents=True, exist_ok=True)
    for folder, names in {
        'figure1_20260907': ('points.csv', 'clock.json', 'analytical_curve.csv', 'quadrature_convergence.csv'),
        'bimodal_20260908': ('acf.csv',),
        'rosenbrock_20260908': ('acf.csv',),
    }.items():
        (out / folder).mkdir(exist_ok=True)
        for name in names: shutil.copy2(ROOT / 'outputs' / folder / name, out / folder / name)
    env = {**os.environ, 'EMCEE_SIMULATION_DATA': str(raw), 'OPENBLAS_NUM_THREADS': '1'}
    def call(command):
        subprocess.run(command, cwd=ROOT, env=env, check=True)
    if args.analyze:
        analyses = out / 'gaussian_analysis'
        for entry in entries:
            if entry['target'] == 'gaussian':
                analyze(raw / entry['path'], analyses / entry['path'])
        call([sys.executable, str(ROOT / 'scripts/collect_figure1.py'), '--data-root', str(raw),
              '--analysis-root', str(analyses), '--output', str(out / 'figure1_20260907'),
              '--clock-from', str(ROOT / 'outputs/figure1_20260907/clock.json')])
        for target in ('bimodal', 'rosenbrock'):
            call([sys.executable, str(ROOT / f'scripts/analyze_{target}.py'),
                  '--output', str(out / f'{target}_20260908')])
    if args.curve:
        call(['julia', '--project=.', str(ROOT / 'scripts/figure1_curve.jl'), str(out / 'figure1_20260907')])
    call(['Rscript', str(ROOT / 'scripts/plot_figure1.R'), str(out / 'figure1_20260907')])
    call(['Rscript', str(ROOT / 'scripts/plot_figure2.R'), str(out)])
    print(f'Figures written under {out}', flush=True)


if __name__ == '__main__':
    main()
