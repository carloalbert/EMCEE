#!/usr/bin/env python3
"""Collect completed runs; calibrate only at d=100,l=1,2, or retain a saved clock."""
import argparse
import csv
import json
from pathlib import Path
import numpy as np
from analyze_figure1 import write_csv
from simulation_paths import simulation_root

ROOT=Path(__file__).resolve().parents[1]

def main():
    p=argparse.ArgumentParser()
    p.add_argument('--data-root',type=Path,default=simulation_root())
    p.add_argument('--analysis-root',type=Path,help='Read freshly recomputed Gaussian analyses from this directory')
    p.add_argument('--output',type=Path,default=ROOT/'outputs/figure1_20260907')
    p.add_argument('--clock-from',type=Path,help='Retain a previously calibrated clock unchanged')
    a=p.parse_args();a.output.mkdir(parents=True,exist_ok=True)
    sources={}
    manifest=json.loads((ROOT/'data/paper_runs.json').read_text())
    for entry in manifest['runs']:
        if entry['target']!='gaussian': continue
        run=a.data_root/entry['path']
        if not (run/'COMPLETE').exists(): raise RuntimeError(f'Incomplete selected run: {run}')
        analysis=(a.analysis_root/entry['path']) if a.analysis_root else run/'analysis'
        f=analysis/'summary.json'
        r=json.loads(f.read_text()); cfg=entry['config']
        for name in ('d','L','nsweeps','nrep'):
            if int(r[name])!=int(cfg[name]): raise ValueError(f'Wrong {name} in {f}')
        if r['move']!=cfg['move'] or float(r['tuning'])!=float(cfg['tuning']):
            raise ValueError(f'Wrong move/tuning in {f}')
        key=(r['move'],r['d'],r['L'])
        if key in sources: raise ValueError(f'Duplicate point: {key}')
        sources[key]=f
    if len(sources)!=78: raise ValueError('Expected exactly 78 selected Gaussian runs')
    rows=[]
    for f in sources.values():
        row=json.loads(f.read_text())
        with (f.parent/'windows.csv').open() as stream:
            chosen=next(r for r in csv.DictReader(stream) if r['factor']=='16')
        for key in ('iat','iat_se','first_half_iat','last_half_iat','half_difference_se'):
            row[key]=float(chosen[key]) if chosen[key] else None
        row['factor']=16;row['window']=int(chosen['window'])
        row['relative_se']=row['iat_se']/row['iat']
        rows.append(row)
    rows.sort(key=lambda r:(r['d'],r['l'],r['move']))
    lookup={(r['move'],r['d'],r['L']):r for r in rows}
    pairs=[]
    for sm in rows:
        de=lookup.get(('DE',sm['d'],sm['L']))
        if sm['move']=='SM' and de and sm['l']>=1:
            ratio=sm['iat']/de['iat']
            se=ratio*np.hypot(sm['relative_se'],de['relative_se'])
            pairs.append({'d':sm['d'],'L':sm['L'],'l':sm['l'],'ratio':ratio,'se':se})
    dcal=max(r['d'] for r in pairs)
    selected=[r for r in pairs if r['d']==dcal and r['l'] in (1.,2.)]
    weights=np.array([1/r['se']**2 for r in selected])
    c=float(np.dot(weights,[r['ratio'] for r in selected])/weights.sum())
    cse=float(1/np.sqrt(weights.sum()))
    clock={'c_DE':1.,'c_SM':c,'c_SM_se':cse,'calibration_d':dcal,
           'calibration_l_min':1.,'calibration_points':len(selected),
           'calibration_l_values':[1.,2.],
           'method':'inverse-variance mean of independent matched SM/DE IAT ratios at d=100,l=1,2',
           'SM_rho':2.151,'DE_ell':2.38,'completed_points':len(rows),'planned_points':78,
           'error_bars':'one standard error across independent replicas; coordinate averaging within each replica',
           'clock_uncertainty':'common multiplicative uncertainty, excluded from individual error bars'}
    if a.clock_from:
        saved=json.loads(a.clock_from.read_text())
        c,cse=saved['c_SM'],saved['c_SM_se']
        clock.update(c_SM=c,c_SM_se=cse,calibration_d=saved['calibration_d'],
                     calibration_points=saved['calibration_points'],clock_source=str(a.clock_from),
                     validation_l_values=[5.,10.],refitted=False)
    (a.output/'clock.json').write_text(json.dumps(clock,indent=2)+'\n')
    write_csv(a.output/'clock_pairs.csv',pairs)
    for r in rows:
        cs=1 if r['move']=='DE' else c
        r.update(c_s=cs,y=r['iat']/(r['d']*cs),y_se=r['iat_se']/(r['d']*cs))
    write_csv(a.output/'points.csv',rows)
    allwindows=[]
    for summary in sources.values():
        f=summary.parent/'windows.csv'
        with f.open() as stream: allwindows.extend(csv.DictReader(stream))
    write_csv(a.output/'window_diagnostics.csv',allwindows)
    print(json.dumps(clock,indent=2))

if __name__=='__main__': main()
