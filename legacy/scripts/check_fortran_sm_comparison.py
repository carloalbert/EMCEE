#!/usr/bin/env python3
"""Verify archived comparison, prepare plot data, and test curve agreement."""
from pathlib import Path
import hashlib
import json
import sys
import numpy as np

root = Path(__file__).resolve().parents[1]
name = sys.argv[1] if len(sys.argv)>1 else 'fortran_sm_comparison_20260914_v3'
raw = root/'simulation_data'/name
out = root/'outputs'/name
meta = json.loads((raw/'metadata.json').read_text())
n, nrep = meta['nsweeps'], meta['nrep']
x = np.genfromtxt(out/'acf_comparison.csv', delimiter=',', names=True)
maxlag = len(x)-1
idx = np.unique(np.r_[np.arange(1,min(101,maxlag+1)),
                      np.geomspace(min(101,maxlag),maxlag,1800).astype(int)])
cols = [x[n][idx] for n in x.dtype.names]
checks = {}
arrays = []
for label in ['fortran','julia']:
    acfs = np.load(raw/f'{label}_replica_acfs.npy')
    arrays.append(acfs)
    integral = 1+2*np.cumsum(acfs[:,1:],axis=1)
    cols.extend([integral.mean(0)[idx-1],integral.std(0,ddof=1)[idx-1]/np.sqrt(nrep)])
    path = next(raw.glob('fortran_*/mean_*.bin')) if label=='fortran' else raw/'julia/trace_delta_0p1.bin'
    trace = np.fromfile(path,dtype='<f8',count=n)
    transform = np.fft.rfft(trace,n=2*n)
    fft = 11*np.fft.irfft(transform*transform.conj(),n=2*n)
    error = max(abs(fft[t]/(n-t)-11*np.dot(trace[:n-t],trace[t:])/(n-t))
                for t in [0,1,10,min(1000,maxlag),maxlag])
    assert error < 1e-12
    checks[label+'_fft_direct_max_error'] = error
checks['unchanged_sampler_modules'] = all(
    hashlib.sha256((raw/'fortran_source'/p).read_bytes()).hexdigest()==h
    for p,h in meta['source_sha256'].items() if not p.startswith('drivers/'))
assert checks['unchanged_sampler_modules']
checks['largest_pointwise_difference_in_se'] = float(np.max(abs(x['difference']/x['difference_se'])))
checks['note'] = 'Pointwise SEs across independent replicas; lags are correlated, not independent tests.'
np.savetxt(out/'plot_data.csv',np.column_stack(cols),delimiter=',',
           header=','.join(x.dtype.names)+',f_iat,f_iat_se,j_iat,j_iat_se',comments='')
a,b = arrays
idx = np.unique(np.r_[0,np.geomspace(1,maxlag,1024).astype(int)])
pool = np.concatenate([a[:,idx],b[:,idx]])
se = np.sqrt((a[:,idx].var(0,ddof=1)+b[:,idx].var(0,ddof=1))/nrep)
observed = np.max(abs((a[:,idx].mean(0)-b[:,idx].mean(0))/se))
rng = np.random.default_rng(20260914)
weights = np.full((2000,2*nrep),-1/nrep)
for row in weights:
    row[rng.choice(2*nrep,nrep,replace=False)] = 1/nrep
null = np.max(abs((weights@pool)/se),axis=1)
checks['exploratory_global_permutation'] = dict(
    lag_count=len(idx),permutations=2000,max_standardized_difference=observed,
    p_value=(1+sum(null>=observed))/2001,seed=20260914,
    method='Whole-replica label permutation, fixed observed SE denominator, logarithmic lag grid including zero; tests finite-run ACF curve agreement.')
(out/'validation.json').write_text(json.dumps(checks,indent=2))
print(json.dumps(checks,indent=2))
