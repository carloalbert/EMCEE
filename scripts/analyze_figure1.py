#!/usr/bin/env python3
"""Replica-based errors for coordinate-averaged population-mean ACFs.

Coordinates share the same Markov trajectory and are never counted as
independent samples for uncertainty estimation. No empirical mean subtraction,
curve smoothing, fitted tail extrapolation, or measured-acceptance rescaling.
"""
import argparse
import csv
import json
from pathlib import Path
import numpy as np
from simulation_paths import simulation_input


def config(path):
    return dict(line.split("=", 1) for line in path.read_text().splitlines() if "=" in line)


def coordinate_acf(x, L, maxlag):
    n, d = x.shape
    nfft = 1 << (2*n-1).bit_length()
    total = np.zeros(maxlag+1)
    for first in range(0, d, 8):
        transformed = np.fft.rfft(np.asarray(x[:,first:first+8],dtype=float), n=nfft, axis=0)
        total += np.fft.irfft(np.sum(abs(transformed)**2,axis=1),n=nfft)[:maxlag+1]
    return L*total/(d*(n-np.arange(maxlag+1)))


def window(acf, factor):
    running = 1+2*np.cumsum(acf[1:])
    hits = np.flatnonzero((running>0)&(np.arange(1,len(acf))>=factor*running))
    return int(hits[0]+1) if len(hits) else None


def mean_se(x):
    return float(np.mean(x)), float(np.std(x,ddof=1)/np.sqrt(len(x)))


def write_csv(path, rows):
    with Path(path).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)


def analyze(run, out):
    run=simulation_input(run); out=Path(out)
    if not (run/'COMPLETE').exists():
        raise RuntimeError(f'Incomplete run: {run}')
    out.mkdir(parents=True,exist_ok=True)
    cfg=config(run/'config.txt')
    d,L,n,nrep=(int(cfg[k]) for k in ('d','L','nsweeps','nrep'))
    cache=out/'replica_acfs.npz'
    if cache.exists():
        data=np.load(cache); acfs=data['full']; first=data['first']; last=data['last']
    else:
        acfs=[]; first=[]; last=[]
        for rep in range(1,nrep+1):
            path=run/f'rep_{rep:04d}.bin'
            if path.stat().st_size != 4*n*d: raise RuntimeError(f'Trace size mismatch: {path}')
            x=np.memmap(path,dtype='<f4',mode='r',shape=(n,d))
            acfs.append(coordinate_acf(x,L,n//2))
            first.append(coordinate_acf(x[:n//2],L,n//4))
            last.append(coordinate_acf(x[n//2:],L,n//4))
        acfs=np.asarray(acfs); first=np.asarray(first); last=np.asarray(last)
        # Derived replica-level data, retained beside raw data rather than in Git.
        np.savez_compressed(cache,full=acfs,first=first,last=last)
    acf=acfs.mean(axis=0)
    base={'move':cfg['move'],'d':d,'L':L,'l':(L-d)/d,'delta_L':(L-d)/d,
          'delta_frac':(L-d)/L,'q':d/L,'centered_k':L-1-d,'tuning':float(cfg['tuning']),
          'nsweeps':n,'nrep':nrep,'ncoordinates':d}
    windows=[]
    for factor in (4,6,8,10,12,16,20):
        lag=window(acf,factor)
        row={**base,'factor':factor,'window':lag,'iat':None,'iat_se':None,
             'first_half_iat':None,'last_half_iat':None,'half_difference_se':None}
        if lag is not None:
            tau,se=mean_se(1+2*acfs[:,1:lag+1].sum(axis=1))
            row.update(iat=tau,iat_se=se)
            if lag<first.shape[1]:
                t1=1+2*first[:,1:lag+1].sum(axis=1)
                t2=1+2*last[:,1:lag+1].sum(axis=1)
                row.update(first_half_iat=float(t1.mean()),last_half_iat=float(t2.mean()),
                           half_difference_se=mean_se(t2-t1)[1])
        windows.append(row)
    write_csv(out/'windows.csv',windows)
    chosen=next(r for r in windows if r['factor']==8)
    with (run/'replicas.csv').open() as f: meta=list(csv.DictReader(f))
    summary={**chosen,'relative_se':chosen['iat_se']/chosen['iat'] if chosen['iat'] else None,
             'lag0':float(acf[0]),'lag0_se':mean_se(acfs[:,0])[1],
             'acceptance':float(np.mean([float(r['acceptance']) for r in meta])),
             'target_second_moment':float(np.mean([float(r['target_second_moment']) for r in meta])),
             'max_mean_tracking_error':max(float(r['mean_tracking_error']) for r in meta),
             'source':str(run),'iat_convention':'two-sided discrete, population sweeps'}
    (out/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    # A compact ACF diagnostic grid; integrations use every lag in the NPZ.
    indices=np.unique(np.r_[np.arange(min(101,len(acf))),
                             np.geomspace(1,len(acf)-1,400).astype(int)])
    write_csv(out/'acf.csv',[{'lag':int(i),'acf':float(acf[i]),'se':mean_se(acfs[:,i])[1]} for i in indices])
    print(json.dumps({k:summary[k] for k in ('move','d','L','iat','iat_se','relative_se','lag0')}),flush=True)
    return summary


if __name__=='__main__':
    p=argparse.ArgumentParser(); p.add_argument('run',type=Path); p.add_argument('out',type=Path)
    a=p.parse_args(); analyze(a.run,a.out)
