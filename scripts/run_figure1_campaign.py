#!/usr/bin/env python3
"""Resumable, immutable runs for Fig. 1 at the paper's DE/SM tunings."""
import argparse
import json
from pathlib import Path
import subprocess
import sys
from analyze_figure1 import analyze
from simulation_paths import simulation_root

ROOT=Path(__file__).resolve().parents[1]

def main():
    p=argparse.ArgumentParser(); p.add_argument('--threads',type=int,default=8)
    mode=p.add_mutually_exclusive_group()
    mode.add_argument('--large-l',action='store_true',help='Add d=100, l=5,10 for both moves')
    mode.add_argument('--intermediate-dims',action='store_true',help='Add d=20,50 for both moves')
    p.add_argument('--root',type=Path,default=simulation_root()/'figure1_20260907')
    a=p.parse_args(); a.root.mkdir(parents=True,exist_ok=True)
    grids={10:[12,13,15,20,30,60,110],30:[33,36,39,45,60,90,180],
           100:[105,110,120,130,150,200,300]}
    if a.large_l: grids={100:[600,1100]}
    if a.intermediate_dims:
        grids={20:[22,24,26,30,40,60,120,220],50:[55,60,65,75,100,150,300,550]}
    cases=[]
    # Start at small gaps; all cases predetermined independently of observed IAT.
    for d,Ls in grids.items():
        for L in Ls:
            for move in ('DE','SM'):
                l=(L-d)/d
                n=65536 if l<=0.3 else 32768
                if d==100: n*=2
                if a.intermediate_dims: n=131072 if l<=0.3 else 65536
                seed_base=802609080000 if a.intermediate_dims else (502609070000 if a.large_l else 202609070000)
                cases.append(dict(move=move,d=d,L=L,tuning=2.38 if move=='DE' else 2.151,
                                  nsweeps=n,nrep=64,seed=seed_base+len(cases)*1000000000))
    campaign_name='campaign_large_l' if a.large_l else 'campaign'
    if a.intermediate_dims: campaign_name='campaign_d20_d50'
    plan=a.root/f'{campaign_name}.json'
    if plan.exists() and json.loads(plan.read_text())!=cases: raise RuntimeError('Existing plan differs')
    plan.write_text(json.dumps(cases,indent=2)+'\n')
    for i,c in enumerate(cases):
        run=a.root/f"{c['move']}_d{c['d']}_L{c['L']}"
        if not (run/'COMPLETE').exists():
            print(f'RUN {i+1}/{len(cases)} {run.name}',flush=True)
            subprocess.run(['julia','--project=.',f'--threads={a.threads}',
                'scripts/simulate_figure1.jl',*[str(c[k]) for k in ('move','d','L','tuning','nsweeps','nrep','seed')],str(run)],cwd=ROOT,check=True)
        analyze(run,run/'analysis')
    (a.root/f'{campaign_name}_COMPLETE').write_text('All simulations and analyses completed.\n')
    print('CAMPAIGN COMPLETE',flush=True)

if __name__=='__main__': main()
