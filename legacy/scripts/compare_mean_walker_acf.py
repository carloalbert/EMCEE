#!/usr/bin/env python3

"""Compare the mean of individual-walker ACFs with the supplied curve."""

import argparse
import csv
import os
from pathlib import Path
import subprocess
import tempfile
import numpy as np


def read_exact(stream, nbytes):
    pieces, remaining = [], nbytes
    while remaining:
        piece = stream.read(remaining)
        if not piece:
            raise EOFError(f"missing {remaining} streamed bytes")
        pieces.append(piece); remaining -= len(piece)
    return b"".join(pieces)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--d", type=int, default=10); p.add_argument("--L", type=int, default=12)
    p.add_argument("--ell", type=float, default=2.38)
    p.add_argument("--nsweeps", type=int, default=2**18)
    p.add_argument("--nrep", type=int, default=128); p.add_argument("--batch-size", type=int, default=8)
    p.add_argument("--max-lag", type=int, default=32767); p.add_argument("--seed", type=int, default=20260828)
    p.add_argument("--julia-threads", type=int, default=8); p.add_argument("--output-dir", type=Path, required=True)
    args = p.parse_args(); root = Path(__file__).resolve().parents[1]
    args.output_dir.mkdir(parents=True, exist_ok=True)
    nfft = 1 << (2*args.nsweeps-1).bit_length()
    denominator = args.nsweeps - np.arange(args.max_lag+1)
    pooled_sum = np.zeros(args.max_lag+1)
    normalized_sum = np.zeros(args.max_lag+1)
    normalized_square_sum = np.zeros(args.max_lag+1)
    nseries = args.nrep * args.L
    with tempfile.TemporaryDirectory(prefix="walker-acf-") as temporary:
        fifo = Path(temporary)/"walkers.fifo"; os.mkfifo(fifo)
        command = ["julia", "--project=.", f"--threads={args.julia_threads}",
                   "scripts/simulate_de_walker_stream.jl", str(args.d), str(args.L),
                   str(args.ell), str(args.nsweeps), str(args.nrep), str(args.batch_size),
                   str(args.seed), str(fifo)]
        process = subprocess.Popen(command, cwd=root); completed = 0
        try:
            with fifo.open("rb", buffering=0) as stream:
                while completed < args.nrep:
                    batch = min(args.batch_size, args.nrep-completed)
                    raw = read_exact(stream, args.nsweeps*args.L*batch*8)
                    traces = np.frombuffer(raw, dtype=np.float64).reshape(
                        (args.nsweeps, args.L*batch), order="F")
                    transformed = np.fft.rfft(traces, n=nfft, axis=0)
                    correlations = np.fft.irfft(
                        transformed*np.conjugate(transformed), n=nfft, axis=0
                    )[:args.max_lag+1] / denominator[:,None]
                    pooled_sum += correlations.sum(axis=1)
                    normalized = correlations/correlations[0,:]
                    normalized_sum += normalized.sum(axis=1)
                    normalized_square_sum += np.square(normalized).sum(axis=1)
                    completed += batch; print(f"acf_processed={completed}/{args.nrep}", flush=True)
        finally:
            code = process.wait()
            if code: raise RuntimeError(f"Julia simulator exited with {code}")
    pooled = pooled_sum/nseries; pooled /= pooled[0]
    mean_acf = normalized_sum/nseries
    variance = (normalized_square_sum-nseries*mean_acf**2)/(nseries-1)
    se = np.sqrt(np.maximum(variance,0)/nseries)
    supplied = np.loadtxt(root/"data/acfSum_gauss10_de_npop12_nrep10k_2p18_zm.txt"); supplied /= supplied[0]
    count = min(len(supplied),len(mean_acf)); difference = mean_acf[:count]-supplied[:count]
    with (args.output_dir/"acf_comparison.csv").open("w",newline="") as stream:
        w=csv.writer(stream); w.writerow(("lag","mean_walker_acf","mean_walker_acf_se",
                                          "pooled_walker_acf","acf_supplied","difference"))
        for lag in range(count): w.writerow((lag,mean_acf[lag],se[lag],pooled[lag],supplied[lag],difference[lag]))
    resolved=(supplied[:count]>=.04)&(supplied[:count]<=.95)
    summary={"d":args.d,"L":args.L,"nrep":args.nrep,"walker_series":nseries,
             "nsweeps":args.nsweeps,"ell":args.ell,"z":args.ell/np.sqrt(2*args.d),
             "rmse_supplied_0p04_to_0p95":np.sqrt(np.mean(difference[resolved]**2))}
    with (args.output_dir/"summary.csv").open("w",newline="") as stream:
        w=csv.DictWriter(stream,fieldnames=summary);w.writeheader();w.writerow(summary)
    print(summary)


if __name__ == "__main__": main()
