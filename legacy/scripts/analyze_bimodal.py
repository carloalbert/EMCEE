#!/usr/bin/env python3
"""Known-moment population ACFs and descriptive two-exponential fits."""
import csv,json,math
from pathlib import Path
import numpy as np
from analyze_figure1 import config,mean_se,window,write_csv
ROOT=Path(__file__).resolve().parents[1]
raw=ROOT/'simulation_data/bimodal_20260908';out=ROOT/'outputs/bimodal_20260908';out.mkdir(exist_ok=True)
p_right=.2+.6*.5*math.erfc(4/math.sqrt(2))
means=np.array([-2.4,0,p_right]);variances=np.array([11.24,1,p_right*(1-p_right)])
def acf(x,L,maxlag):
 n=len(x);z=np.asarray(x,dtype=float)-means;nfft=1<<(2*n-1).bit_length()
 f=np.fft.rfft(z,n=nfft,axis=0)
 c=np.fft.irfft(abs(f)**2,n=nfft,axis=0)[:maxlag+1]
 return (L*c/((n-np.arange(maxlag+1))[:,None]*variances)).T

def fit_exp(t,y,se):
 # Deterministic log-spaced fit grid; only resolved positive x-ACF points.
 use=(t>=1)&(t<=20000)&(y>3*se)&(y>.002)
 t=t[use];y=y[use];se=se[use]
 scales=np.geomspace(1,100000,220);E=np.exp(-t[None,:]/scales[:,None])
 # Relative errors floored to prevent a few early lags dominating a descriptive fit.
 w=1/np.maximum(se,.02*y)**2
 best=None
 for i in range(len(scales)-1):
  diff=E[i]-E[i+1:];base=E[i+1:]
  a=np.clip(np.sum(w*diff*(y-base),axis=1)/np.maximum(np.sum(w*diff**2,axis=1),1e-30),0,1)
  loss=np.sum(w*(base+a[:,None]*diff-y)**2,axis=1);j=int(np.argmin(loss))
  if best is None or loss[j]<best['objective']:
   best=dict(weight_fast=float(a[j]),tau_fast=float(scales[i]),tau_slow=float(scales[i+1+j]),objective=float(loss[j]),fit_lag_min=int(t.min()),fit_lag_max=int(t.max()),fit_points=len(t))
 return best
allrows=[];fitrows=[];reports=[];windows=[]
for move in ('DE','SM'):
 run=raw/move;assert (run/'COMPLETE').exists();cfg=config(run/'config.txt')
 n=int(cfg['nsweeps']);nr=int(cfg['nrep']);L=int(cfg['L']);maxlag=n//4
 cache=run/'acf_cache.npz'
 if cache.exists():
  z=np.load(cache);full=z['full'];first=z['first'];last=z['last']
 else:
  full=[];first=[];last=[]
  for r in range(1,nr+1):
   p=run/f'rep_{r:04d}.bin';assert p.stat().st_size==4*3*n
   x=np.memmap(p,dtype='<f4',mode='r',shape=(n,3))
   full.append(acf(x,L,maxlag));first.append(acf(x[:n//2],L,maxlag));last.append(acf(x[n//2:],L,maxlag))
  full=np.asarray(full);first=np.asarray(first);last=np.asarray(last)
  np.savez_compressed(cache,full=full,first=first,last=last)
 avg=full.mean(axis=0);err=full.std(axis=0,ddof=1)/math.sqrt(nr)
 idx=np.unique(np.r_[0,np.geomspace(1,maxlag,650).astype(int)])
 for j,name in enumerate(('x','y','occupancy')):
  for k in idx:allrows.append(dict(move=move,observable=name,lag=int(k),acf=float(avg[j,k]),se=float(err[j,k])))
  for fac in (4,8,12,16,20):
   W=window(avg[j],fac);r=dict(move=move,observable=name,factor=fac,window=W,iat=None,se=None,half_z=None)
   if W:
    r['iat'],r['se']=mean_se(1+2*full[:,j,1:W+1].sum(axis=1))
    d=2*(last[:,j,1:W+1]-first[:,j,1:W+1]).sum(axis=1);m,s=mean_se(d);r['half_z']=m/s
   windows.append(r)
 fit=fit_exp(idx,avg[0,idx],err[0,idx]);fitrows.append(dict(move=move,**fit))
 meta=list(csv.DictReader((run/'replicas.csv').open()))
 stats={k:dict(zip(('mean','se'),mean_se([float(r[k]) for r in meta]))) for k in ('acceptance','crossing_rate','collapsed_fraction','right_fraction','x_second_moment','y_second_moment')}
 stats['total_collapse_episodes']=sum(int(r['collapse_episodes']) for r in meta)
 stats['longest_collapse_sweeps']=max(int(r['max_collapse_sweeps']) for r in meta)
 stats['mean_observed_collapse_length']=sum(float(r['collapsed_fraction'])*n for r in meta)/max(stats['total_collapse_episodes'],1)
 reports.append(dict(move=move,config=cfg,statistics=stats,lag_zero=[float(v) for v in avg[:,0]],lag_zero_se=[float(v) for v in err[:,0]]))
 print(move,json.dumps(stats),flush=True)
write_csv(out/'acf.csv',allrows);write_csv(out/'windows.csv',windows);write_csv(out/'exponential_fits.csv',fitrows)
(out/'diagnostics.json').write_text(json.dumps(dict(target=dict(left_mass=.8,separation=8,sigma=1,mean_x=-2.4,var_x=11.24,right_half_mass=p_right,expected_collapsed_fraction=(1-p_right)**20+p_right**20),runs=reports),indent=2)+'\n')
print('Fits',fitrows);print('IATs',[r for r in windows if r['factor']==16])
