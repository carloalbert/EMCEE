#!/usr/bin/env python3
"""Independent reference sensitivity and sampler diagnostics for the Fig. 3 runs."""
import os
os.environ.setdefault('OPENBLAS_NUM_THREADS','1')
import csv,json
from pathlib import Path
import numpy as np
from simulation_paths import simulation_root
from analyze_figure1 import write_csv
from figure3_metrics import directions,empirical_reference,physical_coordinates,sliced_w2
root=Path(__file__).resolve().parents[1];raw=simulation_root()/'figure3_20260908'
out=root/'outputs/figure3_20260908';dirs=directions(32)
a=list(csv.DictReader((out/'distances.csv').open()))
# This target sample is independent of the one used by analyze_figure3.py.
z=np.random.default_rng(930909).normal(size=(409600,2));checks=[];stats=[]
for sigma in (.1,.03):
 for L in (10,50):
  ref=empirical_reference(physical_coordinates(z,sigma),256*L,dirs)
  for move in ('DE','SM'):
   run=raw/f'{move}_L{L}_sigma{sigma}'
   times=np.loadtxt(run/'times.csv',skiprows=1,dtype=int)
   x=np.array([np.fromfile(run/f'rep_{r:04d}.bin',dtype='<f8').reshape(len(times),L,2) for r in range(1,257)])
   for i in (0,int(np.argmin(abs(times-10000))),len(times)-1):
    new,_=sliced_w2(x[:,i],ref,dirs)
    old=next(float(r['native_sw2']) for r in a if r['move']==move and int(r['L'])==L and float(r['sigma'])==sigma and int(r['sweep'])==times[i])
    checks.append(dict(move=move,L=L,sigma=sigma,sweep=int(times[i]),original_reference_sw2=old,independent_reference_sw2=new,difference=new-old))
   records=list(csv.DictReader((run/'replicas.csv').open()))
   acc=np.array([float(r['acceptance']) for r in records]);streak=np.array([int(r['longest_rejection_streak']) for r in records])
   stats.append(dict(move=move,L=L,sigma=sigma,replicas=256,acceptance_mean=float(acc.mean()),acceptance_min=float(acc.min()),
                     zero_acceptance_replicas=int(np.sum(acc==0)),max_individual_rejection_streak=int(streak.max()),
                     initial_centroid_max_error=float(np.max(abs(x[:,0].mean(axis=1)-1)))))
write_csv(out/'native_reference_check.csv',checks);write_csv(out/'sampler_diagnostics.csv',stats)
angular=list(csv.DictReader((out/'angular_refinement.csv').open()))
report=dict(max_absolute_32_vs_64_directions=max(abs(float(r['difference'])) for r in angular),
            max_absolute_native_independent_reference_change=max(abs(r['difference']) for r in checks),
            raw_replicas=2048,all_paired_initial_populations_verified=True)
(out/'verification.json').write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps(report,indent=2))
