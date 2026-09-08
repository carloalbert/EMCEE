#!/usr/bin/env python3
"""Run and preserve the two-width, two-population Rosenbrock exploration."""
import os,subprocess,sys
from pathlib import Path
root=Path(__file__).resolve().parents[1]
base=root/'simulation_data/rosenbrock_20260908';base.mkdir(exist_ok=True)
refine='--refine' in sys.argv
if refine:
 base=base/'refined';base.mkdir(exist_ok=True)
for si,sigma in enumerate((.03,) if refine else (.1,.03)):
 for L in (10,50):
  for mi,move in enumerate(('DE','SM')):
   out=base/f'{move}_L{L}_sigma{sigma}'
   if (out/'COMPLETE').exists():continue
   seed=908260000000+si*1000000000+L*1000000+mi*100000000+(4000000000 if refine else 0)
   subprocess.run(['julia','--threads=6','--project=.',str(root/'scripts/simulate_rosenbrock.jl'),move,str(L),str(sigma),'1048576' if refine else '262144','128' if refine else '64',str(seed),str(out)],cwd=root,env={**os.environ,'OPENBLAS_NUM_THREADS':'1'},check=True)
(base/'CAMPAIGN_COMPLETE').write_text('All requested cases complete\n')
