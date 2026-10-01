#!/usr/bin/env python3
"""Replica ACFs using exact target moments, half-run and window diagnostics."""
import argparse,csv,hashlib,json,math
from pathlib import Path
import numpy as np
from analyze_figure1 import config,mean_se,window,write_csv
from simulation_paths import simulation_root

ROOT=Path(__file__).resolve().parents[1]
raw=simulation_root()/'rosenbrock_20260908'
parser=argparse.ArgumentParser()
parser.add_argument('--output',type=Path,default=ROOT/'outputs/rosenbrock_20260908')
args=parser.parse_args()
out=args.output;out.mkdir(parents=True,exist_ok=True)

def acf(x,L,means,variances,maxlag):
 n=len(x);z=np.asarray(x,dtype=float)-means;nfft=1<<(2*n-1).bit_length()
 f=np.fft.rfft(z,n=nfft,axis=0)
 c=np.fft.irfft(abs(f)**2,n=nfft,axis=0)[:maxlag+1]
 return (L*c/((n-np.arange(maxlag+1))[:,None]*variances)).T

rows=[];windows=[];reports=[];manifest=[]
for name in ('DE_L10_sigma0.1','DE_L50_sigma0.1','SM_L10_sigma0.1','SM_L50_sigma0.1'):
 run=raw/name
 if not (run/'COMPLETE').exists():raise RuntimeError(f'Missing paper run: {run}')
 cfg=config(run/'config.txt');n=int(cfg['nsweeps']);nr=int(cfg['nrep']);L=int(cfg['L'])
 sigma=float(cfg['sigma']);move=cfg['move'];means=np.array([1.,2.,0.]);variances=np.array([1.,6+sigma*sigma,1.])
 maxlag=n//4;cache=run/'acf_cache.npz'
 if cache.exists():
  z=np.load(cache);full=z['full'];first=z['first'];last=z['last'];samplemeans=z['samplemeans']
 else:
  full=[];first=[];last=[];samplemeans=[]
  for rep in range(1,nr+1):
   p=run/f'rep_{rep:04d}.bin';assert p.stat().st_size==12*n
   x=np.memmap(p,dtype='<f4',mode='r',shape=(n,3))
   full.append(acf(x,L,means,variances,maxlag));first.append(acf(x[:n//2],L,means,variances,maxlag));last.append(acf(x[n//2:],L,means,variances,maxlag))
   samplemeans.append(np.array([x[:n//2].mean(axis=0,dtype=float),x[n//2:].mean(axis=0,dtype=float)]))
   if rep==1:
    for k in (0,1,20,500):
     direct=L*((np.asarray(x[:n-k],float)-means)*(np.asarray(x[k:],float)-means)).mean(axis=0)/variances
     np.testing.assert_allclose(full[-1][:,k],direct,rtol=1e-10,atol=1e-10)
  full=np.asarray(full);first=np.asarray(first);last=np.asarray(last);samplemeans=np.asarray(samplemeans)
  np.savez_compressed(cache,full=full,first=first,last=last,samplemeans=samplemeans)
 avg=full.mean(axis=0);err=full.std(axis=0,ddof=1)/math.sqrt(nr)
 idx=np.unique(np.r_[0,np.geomspace(1,maxlag,700).astype(int)])
 for j,name in enumerate(('x','y','residual')):
  for k in idx:rows.append(dict(move=move,L=L,sigma=sigma,observable=name,lag=int(k),acf=float(avg[j,k]),se=float(err[j,k])))
  for fac in (4,8,12,16,20):
   W=window(avg[j],fac);r=dict(move=move,L=L,sigma=sigma,observable=name,factor=fac,window=W,iat=None,se=None,half_z=None)
   if W:
    r['iat'],r['se']=mean_se(1+2*full[:,j,1:W+1].sum(axis=1))
    m,se=mean_se(2*(last[:,j,1:W+1]-first[:,j,1:W+1]).sum(axis=1));r['half_z']=m/se if se else None
   windows.append(r)
 meta=list(csv.DictReader((run/'replicas.csv').open()))
 stats={k:dict(zip(('mean','se'),mean_se([float(r[k]) for r in meta]))) for k in ('acceptance','mean_x','mean_y','x_second_moment','residual_second_moment')}
 for region in ('bulk','tail'):
  stats[region+'_acceptance']=sum(int(r[region+'_accepted']) for r in meta)/sum(int(r[region+'_attempts']) for r in meta)
 stats['longest_rejection_streak']=max(int(r['longest_rejection_streak']) for r in meta)
 stats['mean_shift_half_z']=[(lambda ms:ms[0]/ms[1])(mean_se(samplemeans[:,1,j]-samplemeans[:,0,j])) for j in range(3)]
 reports.append(dict(move=move,L=L,sigma=sigma,config=cfg,statistics=stats,lag_zero=avg[:,0].tolist(),lag_zero_se=err[:,0].tolist()))
 for p in sorted(run.iterdir()):
  if p.suffix=='.npz':continue
  h=hashlib.sha256()
  with p.open('rb') as f:
   for block in iter(lambda:f.read(8*1024*1024),b''):h.update(block)
  manifest.append(dict(path=str(Path('simulation_data/rosenbrock_20260908')/run.name/p.name),bytes=p.stat().st_size,sha256=h.hexdigest()))
 print(move,L,sigma,json.dumps(stats),flush=True)
write_csv(out/'acf.csv',rows);write_csv(out/'windows.csv',windows)
(out/'diagnostics.json').write_text(json.dumps(reports,indent=2)+'\n')
(out/'raw_manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')
print('IATs',json.dumps([r for r in windows if r['factor']==16 and r['observable']=='x']),flush=True)
