#!/usr/bin/env python3
"""Compare one-clock fits without altering the published Fig. 1 data."""
import csv,json,shutil
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
src=ROOT/'outputs/figure1_20260907'
out=ROOT/'outputs/figure1_clock_tuning_20260907'
out.mkdir(exist_ok=True)
rows=list(csv.DictReader((src/'points.csv').open()))
curve=list(csv.DictReader((src/'analytical_curve.csv').open()))
old=json.loads((src/'clock.json').read_text())['c_SM']
sm=[r for r in rows if r['move']=='SM']
def arrays(rs):
    g=np.array([float(next(c['G'] for c in curve if abs(float(c['l'])-float(r['l']))<1e-10)) for r in rs])
    y=np.array([float(r['iat'])/int(r['d']) for r in rs])
    se=np.array([float(r['iat_se'])/int(r['d']) for r in rs])
    return g,y,se
def fit(name,rs):
    g,y,se=arrays(rs)
    c=float(np.sum(g*y/se**2)/np.sum(g*g/se**2))
    chi=lambda v:float(np.sum(((y-v*g)/se)**2))
    rms=lambda v:float(np.sqrt(np.mean((y/(v*g)-1)**2)))
    return dict(subset=name,n=len(rs),c_SM=c,formal_se=float(1/np.sqrt(np.sum(g*g/se**2))),
        chi2=chi(c),dof=len(rs)-1,chi2_current=chi(old),rms_relative_current=rms(old),rms_relative_fit=rms(c))
fits=[fit('all',sm),fit('l >= 1',[r for r in sm if float(r['l'])>=1])]
fits += [fit(f'd = {d}',[r for r in sm if int(r['d'])==d]) for d in (10,30,100)]
fits += [fit('d = 100, l >= 1',[r for r in sm if int(r['d'])==100 and float(r['l'])>=1])]
c=fits[0]['c_SM']
# Matching SM directly to DE is a distinct objective, allowing for both errors.
lookup={(r['d'],r['L']):r for r in rows if r['move']=='DE'}
a=np.array([float(r['iat']) for r in sm]); sa=np.array([float(r['iat_se']) for r in sm])
b=np.array([float(lookup[(r['d'],r['L'])]['iat']) for r in sm]); sb=np.array([float(lookup[(r['d'],r['L'])]['iat_se']) for r in sm])
def objective(v):return float(np.sum((a-v*b)**2/(sa**2+v*v*sb**2)))
lo,hi=2.,6.
for _ in range(120):
    x=lo+(hi-lo)/3;y=hi-(hi-lo)/3
    if objective(x)<objective(y):hi=y
    else:lo=x
match=(lo+hi)/2
report=dict(current_clock=old,objective='Weighted least squares in raw tau/d: tau_SM/d = c_SM G(l); one scalar, no intercept',
    caveat='Formal errors and chi-square use replica sampling errors only. Model discrepancies, finite windows and quadrature error are not modeled; fits reuse evaluation data.',
    fits=fits,matched_DE_fit=dict(c_SM=match,chi2=objective(match),chi2_current=objective(old),dof=len(sm)-1))
(out/'fits.json').write_text(json.dumps(report,indent=2)+'\n')
with (out/'fit_summary.csv').open('w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=list(fits[0]));w.writeheader();w.writerows(fits)
diagnostics=[]
for r,g in zip(sm,arrays(sm)[0]):
    diagnostics.append(dict(d=r['d'],L=r['L'],l=r['l'],effective_clock=float(r['iat'])/(int(r['d'])*g),se=float(r['iat_se'])/(int(r['d'])*g)))
with (out/'effective_clocks.csv').open('w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=list(diagnostics[0]));w.writeheader();w.writerows(diagnostics)
for r in rows:
    if r['move']=='SM':r.update(c_s=c,y=float(r['iat'])/(int(r['d'])*c),y_se=float(r['iat_se'])/(int(r['d'])*c))
with (out/'points.csv').open('w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
shutil.copy2(src/'analytical_curve.csv',out/'analytical_curve.csv')
print(json.dumps(report,indent=2))
