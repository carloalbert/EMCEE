#!/usr/bin/env python3
"""Independent long-run and batch-mean checks for the d=10 SM upturn."""
import csv,json,math
from pathlib import Path
import numpy as np
from analyze_figure1 import config,write_csv,mean_se
ROOT=Path(__file__).resolve().parents[1]
out=ROOT/'outputs/figure1_validation_20260907';out.mkdir(exist_ok=True)
summary=[];windows=[];batches=[];tail=[]
for campaign,subdir in [('original','figure1_20260907'),('validation','figure1_validation_20260907')]:
 for L in (60,110):
  run=ROOT/'simulation_data'/subdir/f'SM_d10_L{L}'
  assert (run/'COMPLETE').exists()
  cfg=config(run/'config.txt');n=int(cfg['nsweeps']);nrep=int(cfg['nrep']);d=int(cfg['d'])
  rs=list(csv.DictReader((run/'analysis/windows.csv').open()))
  for r in rs:windows.append(dict(campaign=campaign,**r))
  chosen=next(r for r in rs if r['factor']=='16')
  s=json.loads((run/'analysis/summary.json').read_text())
  for key in ('iat','iat_se','first_half_iat','last_half_iat','half_difference_se'):s[key]=float(chosen[key]) if chosen[key] else None
  s.update(campaign=campaign,factor=16,window=int(chosen['window']),relative_se=s['iat_se']/s['iat'])
  s['half_z']=(s['last_half_iat']-s['first_half_iat'])/s['half_difference_se']
  data=np.load(run/'analysis/replica_acfs.npz')['full']
  limits={int(r['factor']):int(r['window']) for r in rs}
  for lo,hi in [(8,16),(16,20)]:
   val=2*data[:,limits[lo]+1:limits[hi]+1].sum(axis=1)
   m,se=mean_se(val);tail.append(dict(campaign=campaign,L=L,l=(L-10)/10,from_factor=lo,to_factor=hi,change=m,se=se,z=m/se))
  # Fixed windows much longer than the selected window, evaluated independently.
  for lag in (4096,8192,16384):
   m,se=mean_se(1+2*data[:,1:lag+1].sum(axis=1))
   tail.append(dict(campaign=campaign,L=L,l=(L-10)/10,from_factor=0,to_factor=f'fixed_lag_{lag}',change=m,se=se,z=None))
  rep_taus=1+2*data[:,1:limits[16]+1].sum(axis=1)
  s['replica_iat_min']=float(rep_taus.min());s['replica_iat_max']=float(rep_taus.max())
  s['largest_leave_one_out_shift_se']=float(np.max(abs(rep_taus-rep_taus.mean()))/(nrep-1)/s['iat_se'])
  blocks={B:[] for B in (4096,8192,16384)}
  for rep in range(1,nrep+1):
   p=run/f'rep_{rep:04d}.bin';assert p.stat().st_size==4*n*d
   x=np.memmap(p,dtype='<f4',mode='r',shape=(n,d))
   for B,vals in blocks.items():
    means=np.asarray(x).reshape(n//B,B,d).mean(axis=1,dtype=np.float64)
    vals.append(float(L*B*np.mean(means**2)))
  for B,vals in blocks.items():
   m,se=mean_se(vals)
   batches.append(dict(campaign=campaign,L=L,l=(L-10)/10,block_length=B,iat=m,se=se))
  summary.append(s)
differences=[]
for campaign in ('original','validation'):
 rs=[s for s in summary if s['campaign']==campaign];a,b=sorted(rs,key=lambda r:r['L'])
 delta=b['iat']-a['iat'];se=math.hypot(a['iat_se'],b['iat_se'])
 differences.append(dict(campaign=campaign,delta_tau_l10_minus_l5=delta,se=se,z=delta/se,ci95=[delta-1.96*se,delta+1.96*se]))
write_csv(out/'windows.csv',windows);write_csv(out/'batch_means.csv',batches);write_csv(out/'tail_checks.csv',tail)
(out/'diagnostics.json').write_text(json.dumps(dict(runs=summary,differences=differences),indent=2)+'\n')
print(json.dumps(dict(runs=[{k:r[k] for k in ('campaign','L','iat','iat_se','half_z','largest_leave_one_out_shift_se')} for r in summary],differences=differences),indent=2))
print('Batch means:',batches)
print('Tail checks:',tail)
