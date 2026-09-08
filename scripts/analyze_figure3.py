#!/usr/bin/env python3
"""Nonstationary distribution snapshots; finite-sample null floors and paired cluster bootstraps."""
import os
os.environ.setdefault('OPENBLAS_NUM_THREADS','1')
import csv,hashlib,json,math
from pathlib import Path
import numpy as np
from analyze_figure1 import config,write_csv,mean_se
from simulation_paths import simulation_root
from figure3_metrics import directions,normal_reference,empirical_reference,sliced_w2,per_ensemble_sw2,ridge_coordinates,physical_coordinates
ROOT=Path(__file__).resolve().parents[1];raw=simulation_root()/'figure3_20260908'
out=ROOT/'outputs/figure3_20260908';out.mkdir(exist_ok=True)
K=32;B=64;R=256;dirs=directions(K);rng=np.random.default_rng(930908)
counts=rng.multinomial(R,np.ones(R)/R,size=B).T.astype(np.int16)
reference_file=raw/'reference_data.npz';floors_file=raw/'reference_floors.json'
if reference_file.exists():
 z=np.load(reference_file);refs={(s,L):(z[f'p_{s}_{L}'],z[f'm_{s}_{L}']) for s in (.1,.03) for L in (10,50)}
 floors=json.loads(floors_file.read_text())
else:
 zr=rng.normal(size=(409600,2));refs={};save={};floors=[]
 for s in (.1,.03):
  for L in (10,50):
   refs[s,L]=empirical_reference(physical_coordinates(zr,s),R*L,dirs)
   save[f'p_{s}_{L}'],save[f'm_{s}_{L}']=refs[s,L]
 for L in (10,50):
  vals={'ridge':[],'native_0.1':[],'native_0.03':[]};individual=[]
  for b in range(256):
   z=rng.normal(size=(R,L,2))
   vals['ridge'].append(sliced_w2(z,normal_reference(R*L,K),dirs)[0])
   for s in (.1,.03):vals[f'native_{s}'].append(sliced_w2(physical_coordinates(z,s),refs[s,L],dirs)[0])
   if b<16:individual.extend(per_ensemble_sw2(z,dirs).tolist())
  for metric,v in vals.items():
   floors.append(dict(L=L,metric=metric,mean=float(np.mean(v)),q025=float(np.quantile(v,.025)),q975=float(np.quantile(v,.975)),draws=256,pooled_particles=R*L))
  floors.append(dict(L=L,metric='individual',mean=float(np.mean(individual)),q025=float(np.quantile(individual,.025)),q975=float(np.quantile(individual,.975)),draws=len(individual),pooled_particles=L))
  print('Stationary reference floor',L,flush=True)
 np.savez(reference_file,**save);floors_file.write_text(json.dumps(floors,indent=2)+'\n')
write_csv(out/'reference_floors.csv',floors)
allrows=[];boot={};initials={};manifest=[];refinement=[]
for s in (.1,.03):
 for L in (10,50):
  for move in ('DE','SM'):
   run=raw/f'{move}_L{L}_sigma{s}';assert (run/'COMPLETE').exists()
   cfg=config(run/'config.txt');assert int(cfg['nrep'])==R
   times=np.loadtxt(run/'times.csv',skiprows=1,dtype=int);nt=len(times)
   snapshots=[]
   for rep in range(1,R+1):
    p=run/f'rep_{rep:04d}.bin';assert p.stat().st_size==8*nt*L*2
    x=np.fromfile(p,dtype='<f8').reshape(nt,L,2);assert np.isfinite(x).all();snapshots.append(x)
   snapshots=np.asarray(snapshots)
   np.testing.assert_allclose(snapshots[:,0].mean(axis=1),np.ones((R,2)),atol=1e-13)
   if move=='DE':initials[s,L]=snapshots[:,0].copy()
   else:assert np.array_equal(initials[s,L],snapshots[:,0]),'Unpaired initial populations'
   cache=run/'distance_analysis.npz'
   if cache.exists():
    z=np.load(cache);bs=z['bootstrap'];rows=json.loads((run/'distance_analysis.json').read_text())
   else:
    rows=[];bs=[]
    for i,t in enumerate(times):
     points=snapshots[:,i];z=ridge_coordinates(points,s)
     dist,b=sliced_w2(z,normal_reference(R*L,K),dirs,counts);bs.append(b)
     native,_=sliced_w2(points,refs[s,L],dirs)
     indiv=per_ensemble_sw2(z,dirs);iv,ise=mean_se(indiv)
     u=z[:,:,0];v=z[:,:,1];umean=u.mean(axis=1);vmean=v.mean(axis=1)
     row=dict(move=move,L=L,sigma=s,sweep=int(t),ridge_sw2=dist,bootstrap_se=float(np.std(b,ddof=1)),
              native_sw2=native,individual_sw2=iv,individual_se=ise,
              mean_u=float(u.mean()),mean_v=float(v.mean()),second_u=float(np.mean(u*u)),second_v=float(np.mean(v*v)),
              scaled_variance_mean_u=float(L*np.var(umean,ddof=1)),scaled_variance_mean_v=float(L*np.var(vmean,ddof=1)),
              within_variance_u=float(np.mean(np.var(u,axis=1,ddof=1))),within_variance_v=float(np.mean(np.var(v,axis=1,ddof=1))))
     for field,val in (('mean_u',umean),('mean_v',vmean),('second_u',np.mean(u*u,axis=1)),('second_v',np.mean(v*v,axis=1))):
      row[field+'_se']=float(np.std(val,ddof=1)/np.sqrt(R))
     rows.append(row)
     if i%24==0:print(move,L,s,'checkpoint',i,'/',nt,'sweep',t,'SW2',dist,flush=True)
    bs=np.asarray(bs);np.savez(cache,bootstrap=bs)
    (run/'distance_analysis.json').write_text(json.dumps(rows,indent=2)+'\n')
   allrows.extend(rows);boot[s,L,move]=bs
   # Angular integration check at the initial, intermediate, and last snapshots.
   for i in (0,int(np.argmin(abs(times-10000))),nt-1):
    z=ridge_coordinates(snapshots[:,i],s)
    fine,_=sliced_w2(z,normal_reference(R*L,64),directions(64))
    refinement.append(dict(move=move,L=L,sigma=s,sweep=int(times[i]),sw32=rows[i]['ridge_sw2'],sw64=fine,difference=fine-rows[i]['ridge_sw2']))
   print('Finished',move,L,s,flush=True)
   for p in run.rglob('*'):
    if not p.is_file():continue
    h=hashlib.sha256(p.read_bytes());manifest.append(dict(path=str(p.relative_to(ROOT)),bytes=p.stat().st_size,sha256=h.hexdigest()))
write_csv(out/'distances.csv',allrows);write_csv(out/'angular_refinement.csv',refinement)
pairs=[]
for s in (.1,.03):
 for L in (10,50):
  a=[r for r in allrows if r['sigma']==s and r['L']==L and r['move']=='DE']
  b=[r for r in allrows if r['sigma']==s and r['L']==L and r['move']=='SM']
  for i,(x,y) in enumerate(zip(a,b)):
   ds=boot[s,L,'DE'][i]-boot[s,L,'SM'][i]
   pairs.append(dict(sigma=s,L=L,sweep=x['sweep'],DE_minus_SM=x['ridge_sw2']-y['ridge_sw2'],paired_bootstrap_se=float(np.std(ds,ddof=1))))
write_csv(out/'paired_comparison.csv',pairs)
for p in (raw/'campaign.json',raw/'CAMPAIGN_COMPLETE',reference_file,floors_file):
 manifest.append(dict(path=str(p.relative_to(ROOT)),bytes=p.stat().st_size,sha256=hashlib.sha256(p.read_bytes()).hexdigest()))
(out/'raw_manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')
print('Finished all eight cases; raw manifest:',len(manifest),flush=True)
