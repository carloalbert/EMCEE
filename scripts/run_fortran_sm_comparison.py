#!/usr/bin/env python3
"""Run original Fortran SM and Julia with explicit matching settings.

Only a preserved copy of the Fortran driver is adapted: tuning, binary mean
trace export, removal of the initial (zero-sweep) sample from that export,
and bypassing its legacy FFT analysis.
The original sampler modules are unchanged. Requires numpy, gfortran and Julia.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path
import shutil
import subprocess

import numpy as np

ROOT = Path(__file__).resolve().parents[1]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--source', type=Path, default=Path('/Users/albertca/Documents/montecarlo_temp'))
    ap.add_argument('--name', default='fortran_sm_comparison_20260914_v3')
    ap.add_argument('--power', type=int, default=18)
    ap.add_argument('--replicas', type=int, default=128)
    args = ap.parse_args()
    raw = ROOT / 'simulation_data' / args.name
    out = ROOT / 'outputs' / args.name
    raw.mkdir(parents=True, exist_ok=False)
    out.mkdir(parents=True, exist_ok=False)
    src = raw / 'fortran_source'
    shutil.copytree(args.source / 'src', src)
    hashes = {str(p.relative_to(src)): hashlib.sha256(p.read_bytes()).hexdigest()
              for p in src.rglob('*.f90')}
    driver = src / 'drivers/main_calcAcfSum.f90'
    original = driver.read_text()
    (src / 'drivers/main_calcAcfSum.original.f90').write_text(original)
    edited = original.replace('smeth=smeth_numeric; allocate(smeth_par(0))',
        'smeth=smeth_numeric; allocate(smeth_par(1))\n  smeth_par(1)=1._mrk+2.151_mrk/sqrt(real(ndim,mrk))')
    anchor = '    if(writeAcfAll.or.writeAcfSum)then'
    edited = edited.replace(anchor, '''    write(fname,'(a,i4.4,a)')"mean_",irep,".bin"
    open(unit=777,file=fname,access="stream",form="unformatted",status="new")
    write(777)pop_chain(1,1,2:niter)
    close(777)

''' + anchor)
    # Analyze binary traces with one common estimator; do not compile the
    # legacy FFT, whose complex swap interface fails with modern gfortran.
    edited = edited.replace('use autocorrel_kit,only:autocorrel_1d', '')
    start = edited.index(anchor)
    end = edited.index('\n  enddo', start)
    edited = edited[:start] + edited[end:]
    assert edited != original
    driver.write_text(edited)
    build = raw / 'build'
    build.mkdir()
    paths = [src / 'utils' / (n + '.f90') for n in
             ['kinds_dmsl_kit','rangen_dmsl_kit','uniran1_dmsl_mod','utilities_kit']]
    paths += [src / 'samplers' / (n + '.f90') for n in
              ['probdist_kit','mcsamplers_kit','mcsamplers_wrap_kit']]
    exe = build / 'sm.exe'
    sdk = subprocess.check_output(['xcrun', '--show-sdk-path'], text=True).strip()
    compile_cmd = ['gfortran', '-O3', '-ffree-line-length-none', '-isysroot', sdk,
                   '-L' + sdk + '/usr/lib', *map(str, paths), str(driver), '-o', str(exe)]
    with (raw / 'build.log').open('w') as log:
        subprocess.run(compile_cmd, cwd=build, stdout=log, stderr=subprocess.STDOUT, check=True)
    commands = []
    def fortran_batch(bounds):
        a, b = bounds
        dest = raw / f'fortran_{a}_{b}'
        dest.mkdir()
        # writeAcfSum triggers population averaging in the original driver.
        command = [str(exe), f'specs=1 10 "distPar=2, 0 1" 2 11 {args.power} -666 F F F T -1 1 1 {a} {b} 1 1000 1500 70000 T']
        commands.append(command)
        with (dest / 'run.log').open('w') as log:
            subprocess.run(command, cwd=dest, stdout=log, stderr=subprocess.STDOUT, check=True)
        print(f'Fortran completed replicas {a}–{b}', flush=True)
    n = 2**args.power
    jcmd = ['julia','--project=.','--threads=4','scripts/simulate_sm_stream.jl',
            '10','11','2.151',str(n),str(args.replicas),'16','20260914',str(raw / 'julia')]
    commands.append(jcmd)
    with (raw / 'julia.log').open('w') as log, ThreadPoolExecutor(max_workers=4) as pool:
        jp = subprocess.Popen(jcmd, cwd=ROOT, stdout=log, stderr=subprocess.STDOUT)
        bounds = [(a, min(a+31,args.replicas)) for a in range(1,args.replicas+1,32)]
        list(pool.map(fortran_batch, bounds))
        if jp.wait():
            raise RuntimeError('Julia failed; see julia.log')
    meta = dict(d=10,L=11,delta_L=.1,delta_frac=1/11,a=1+2.151/np.sqrt(10),
                nsweeps=n,nrep=args.replicas,mean=0,sigma=1,clock='ordered in-place population sweeps',
                source=str(args.source),source_sha256=hashes,commands=commands,
                compile_command=compile_cmd,
                compiler=subprocess.check_output(['gfortran','--version'],text=True),
                trace_format='little-endian Float64; Fortran one replica per file; Julia replica-major')
    (raw / 'metadata.json').write_text(json.dumps(meta,indent=2))
    maxlag = min(n//4,65536)
    lag = np.arange(maxlag+1)
    results = {}
    for label in ['fortran','julia']:
        if label == 'fortran':
            traces = [np.fromfile(p,dtype='<f8') for p in sorted(raw.glob('fortran_*/mean_*.bin'))]
        else:
            traces = np.memmap(raw/'julia/trace_delta_0p1.bin',dtype='<f8',mode='r',shape=(args.replicas,n))
        assert len(traces) == args.replicas
        acfs = []
        for trace in traces:
            assert len(trace) == n and np.isfinite(trace).all()
            f = np.fft.rfft(trace,n=2*n)
            acfs.append(11*np.fft.irfft(f*f.conj(),n=2*n)[:maxlag+1]/(n-lag))
        acfs = np.array(acfs)
        np.save(raw/f'{label}_replica_acfs.npy',acfs)
        cumulative = 1+2*np.cumsum(acfs[:,1:],axis=1)
        results[label] = (acfs.mean(0),acfs.std(0,ddof=1)/np.sqrt(args.replicas))
        rows = [(t,cumulative[:,t-1].mean(),cumulative[:,t-1].std(ddof=1)/np.sqrt(args.replicas))
                for t in [256,1024,4096,16384,65536] if t<=maxlag]
        np.savetxt(out/f'{label}_truncated_iat.csv',rows,delimiter=',',header='cutoff_sweeps,two_sided_truncated_iat,se',comments='')
    fm,fs=results['fortran']; jm,js=results['julia']
    se=np.hypot(fs,js)
    np.savetxt(out/'acf_comparison.csv',np.column_stack([lag,fm,fs,jm,js,fm-jm,se]),delimiter=',',
               header='lag,fortran_acf,fortran_se,julia_acf,julia_se,difference,difference_se',comments='')
    checkpoints=[0,1,10,100,1000,10000,maxlag]
    summary=dict(metadata=meta,checkpoints=[dict(lag=t,fortran=fm[t],julia=jm[t],difference_se_units=(fm[t]-jm[t])/se[t]) for t in checkpoints])
    (out/'summary.json').write_text(json.dumps(summary,indent=2))
    print(json.dumps(summary['checkpoints'],indent=2),flush=True)


if __name__ == '__main__':
    main()
