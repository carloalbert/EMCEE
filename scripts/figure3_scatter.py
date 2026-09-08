#!/usr/bin/env python3
"""Export final snapshots, without subsampling or selecting replicas by outcome."""
import csv,hashlib,json
from pathlib import Path
import numpy as np
from simulation_paths import simulation_root
root=Path(__file__).resolve().parents[1];out=root/'outputs/figure3_20260908'
raw=simulation_root()/'figure3_20260908'
manifest={r['path']:r for r in json.loads((out/'raw_manifest.json').read_text())}
n=0
with (out/'final_populations.csv').open('w',newline='') as f:
 w=csv.writer(f);w.writerow(['sigma','L','move','replica','walker','sweep','x1','x2','u','v'])
 for sigma in (.1,.03):
  for L in (10,50):
   for move in ('DE','SM'):
    run=raw/f'{move}_L{L}_sigma{sigma}';times=np.loadtxt(run/'times.csv',skiprows=1,dtype=int)
    assert times[-1]==262144
    for rep in range(1,257):
     p=run/f'rep_{rep:04d}.bin';data=p.read_bytes()
     expected=manifest[f'simulation_data/figure3_20260908/{run.name}/{p.name}']
     assert len(data)==expected['bytes'] and hashlib.sha256(data).hexdigest()==expected['sha256']
     x=np.frombuffer(data,dtype='<f8').reshape(len(times),L,2)[-1]
     assert np.isfinite(x).all()
     for i,(x1,x2) in enumerate(x,1):
      w.writerow([sigma,L,move,rep,i,int(times[-1]),x1,x2,x1-1,(x2-x1*x1)/sigma]);n+=1
print('Exported',n,'final particles from 2048 verified snapshots.')
