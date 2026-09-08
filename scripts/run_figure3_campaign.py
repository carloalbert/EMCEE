#!/usr/bin/env python3
import json,os,subprocess
from pathlib import Path
from simulation_paths import simulation_root
root=Path(__file__).resolve().parents[1];base=simulation_root()/'figure3_20260908';base.mkdir(exist_ok=True)
plan=[]
for si,sigma in enumerate((.1,.03)):
 for L in (10,50):
  for mi,move in enumerate(('DE','SM')):
   initial_seed=930000000000+si*1000000000+L*1000000
   proposal_seed=940000000000+si*1000000000+L*1000000+mi*100000000
   plan.append(dict(move=move,L=L,sigma=sigma,nsweeps=262144,nrep=256,initial_seed=initial_seed,proposal_seed=proposal_seed))
p=base/'campaign.json'
if p.exists():assert json.loads(p.read_text())==plan
else:p.write_text(json.dumps(plan,indent=2)+'\n')
for c in plan:
 out=base/f"{c['move']}_L{c['L']}_sigma{c['sigma']}"
 if (out/'COMPLETE').exists():continue
 cmd=['julia','--threads=6','--project=.','scripts/simulate_figure3.jl']+[str(c[k]) for k in ('move','L','sigma','nsweeps','nrep','initial_seed','proposal_seed')]+[str(out)]
 subprocess.run(cmd,cwd=root,env={**os.environ,'OPENBLAS_NUM_THREADS':'1'},check=True)
(base/'CAMPAIGN_COMPLETE').write_text('All eight cases complete\n')
