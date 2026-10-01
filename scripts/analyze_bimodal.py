#!/usr/bin/env python3
"""Known-moment population ACFs and descriptive two-exponential fits."""
import argparse,csv,json,math
from pathlib import Path
import numpy as np
from analyze_figure1 import config,mean_se,window,write_csv
from simulation_paths import simulation_root
ROOT=Path(__file__).resolve().parents[1]
parser=argparse.ArgumentParser()
parser.add_argument('--output',type=Path,default=ROOT/'outputs/bimodal_20260908')
args=parser.parse_args()
raw=simulation_root()/'bimodal_20260908';out=args.output;out.mkdir(parents=True,exist_ok=True)
p_right=.2+.6*.5*math.erfc(4/math.sqrt(2))
means=np.array([-2.4,0,p_right]);variances=np.array([11.24,1,p_right*(1-p_right)])
def acf(x,L,maxlag):
 n=len(x);z=np.asarray(x,dtype=float)-means;nfft=1<<(2*n-1).bit_length()
 f=np.fft.rfft(z,n=nfft,axis=0)
 c=np.fft.irfft(abs(f)**2,n=nfft,axis=0)[:maxlag+1]
 return (L*c/((n-np.arange(maxlag+1))[:,None]*variances)).T

allrows=[];reports=[];windows=[]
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
 meta=list(csv.DictReader((run/'replicas.csv').open()))
 stats={k:dict(zip(('mean','se'),mean_se([float(r[k]) for r in meta]))) for k in ('acceptance','crossing_rate','collapsed_fraction','right_fraction','x_second_moment','y_second_moment')}
 stats['total_collapse_episodes']=sum(int(r['collapse_episodes']) for r in meta)
 stats['longest_collapse_sweeps']=max(int(r['max_collapse_sweeps']) for r in meta)
 stats['mean_observed_collapse_length']=sum(float(r['collapsed_fraction'])*n for r in meta)/max(stats['total_collapse_episodes'],1)
 reports.append(dict(move=move,config=cfg,statistics=stats,lag_zero=[float(v) for v in avg[:,0]],lag_zero_se=[float(v) for v in err[:,0]]))
 print(move,json.dumps(stats),flush=True)
write_csv(out/'acf.csv',allrows);write_csv(out/'windows.csv',windows)
(out/'diagnostics.json').write_text(json.dumps(dict(target=dict(left_mass=.8,separation=8,sigma=1,mean_x=-2.4,var_x=11.24,right_half_mass=p_right,expected_collapsed_fraction=(1-p_right)**20+p_right**20),runs=reports),indent=2)+'\n')
print('IATs',[r for r in windows if r['factor']==16])
