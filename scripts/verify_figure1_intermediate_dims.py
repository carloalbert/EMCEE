#!/usr/bin/env python3
"""Verify and archive the completed d20/d50 extension without refitting clocks."""
import csv,hashlib,json
from pathlib import Path
import numpy as np
from analyze_figure1 import config,mean_se,write_csv
from simulation_paths import simulation_root
ROOT=Path(__file__).resolve().parents[1];raw=simulation_root()/'figure1_20260907'
out=ROOT/'outputs/figure1_20260907';baseline=out/'baseline_46_points_before_d20_d50_20260908'
plan=json.loads((raw/'campaign_d20_d50.json').read_text());assert len(plan)==32
assert (raw/'campaign_d20_d50_COMPLETE').exists()
checks=[];files=[]
for case in plan:
 run=raw/f"{case['move']}_d{case['d']}_L{case['L']}";assert (run/'COMPLETE').exists()
 cfg=config(run/'config.txt')
 for k in ('d','L','nrep','nsweeps','seed'):assert int(cfg[k])==case[k]
 assert float(cfg['tuning'])==case['tuning']
 bins=list(run.glob('rep_*.bin'));assert len(bins)==64
 assert all(p.stat().st_size==4*case['d']*case['nsweeps'] for p in bins)
 summary=json.loads((run/'analysis/summary.json').read_text())
 windows={int(r['factor']):r for r in csv.DictReader((run/'analysis/windows.csv').open())}
 r=windows[16];W=int(r['window']);W20=int(windows[20]['window'])
 with np.load(run/'analysis/replica_acfs.npz') as z:
  f=z['full'];first=z['first'];last=z['last']
  assert f.shape==(64,case['nsweeps']//2+1)
  assert np.isfinite(f).all() and np.isfinite(first).all() and np.isfinite(last).all()
  tau,se=mean_se(1+2*f[:,1:W+1].sum(axis=1))
  assert np.isclose(tau,float(r['iat']),rtol=1e-12)
  assert np.isclose(se,float(r['iat_se']),rtol=1e-12)
  delta,dse=mean_se(2*f[:,W+1:W20+1].sum(axis=1))
  if W<first.shape[1]:
   hm,hs=mean_se(2*(last[:,1:W+1]-first[:,1:W+1]).sum(axis=1));hz=hm/hs
  else:hz=None
 checks.append(dict(move=case['move'],d=case['d'],L=case['L'],l=(case['L']-case['d'])/case['d'],
                    iat=tau,iat_se=se,relative_se=se/tau,window=W,window20=W20,
                    change_16_to_20=delta,change_se=dse,change_z=delta/dse,
                    half_z=hz,lag0=summary['lag0'],lag0_se=summary['lag0_se'],
                    target_second_moment=summary['target_second_moment'],max_mean_tracking_error=summary['max_mean_tracking_error']))
 files.extend(p for p in run.rglob('*') if p.is_file())
old=list(csv.DictReader((baseline/'points.csv').open()));new=list(csv.DictReader((out/'points.csv').open()))
key=lambda r:(r['move'],r['d'],r['L'])
lookup={key(r):r for r in new};assert len(old)==46 and len(new)==78 and len(lookup)==78
assert all(lookup[key(r)]==r for r in old),'An existing point record changed'
assert (baseline/'point_overrides.json').read_bytes()==(out/'point_overrides.json').read_bytes()
clock=json.loads((out/'clock.json').read_text());assert clock['c_SM']==4.530289395983128 and clock['c_DE']==1
assert clock['refitted'] is False
write_csv(out/'d20_d50_verification.csv',checks)
manifest=json.loads((baseline/'raw_manifest.json').read_text());records={r['path']:r for r in manifest['files']}
files.extend(raw/name for name in ('campaign_d20_d50.json','campaign_d20_d50_COMPLETE','d20_d50_background.log','d20_d50_background_job.json'))
for p in files:
 h=hashlib.sha256()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(8*1024*1024),b''):h.update(b)
 name=str(p.relative_to(ROOT));records[name]=dict(path=name,bytes=p.stat().st_size,sha256=h.hexdigest())
manifest.update(completed_points=78,baseline_preserved=str((baseline/'raw_manifest.json').relative_to(out)),
                files=sorted(records.values(),key=lambda r:r['path']),new_campaign='simulation_data/figure1_20260907/campaign_d20_d50.json',
                point_overrides='point_overrides.json',existing_point_records_unchanged=46,
                clock_refitted=False,overleaf_uploaded=False)
manifest.update(total_files=len(manifest['files']),total_bytes=sum(r['bytes'] for r in manifest['files']))
(out/'raw_manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')
print(json.dumps(dict(verified_cases=32,verified_new_traces=2048,existing_records_unchanged=46,
                     max_relative_se=max(r['relative_se'] for r in checks),
                     max_abs_half_z=max(abs(r['half_z']) for r in checks if r['half_z'] is not None),
                     max_abs_window_z=max(abs(r['change_z']) for r in checks),
                     flagged=[r for r in checks if abs(r['change_z'])>2 or (r['half_z'] is not None and abs(r['half_z'])>2)]),indent=2))
