#!/usr/bin/env python3

"""Stream a large DE ensemble from Julia and accumulate exact-mean-zero ACFs."""

import argparse
import csv
import os
from pathlib import Path
import subprocess
import tempfile

import numpy as np


def read_exact(stream, nbytes):
    chunks = []
    remaining = nbytes
    while remaining:
        chunk = stream.read(remaining)
        if not chunk:
            raise EOFError(f"stream ended with {remaining} bytes still expected")
        chunks.append(chunk)
        remaining -= len(chunk)
    return b"".join(chunks)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--d", type=int, default=10)
    parser.add_argument("--L", type=int, default=12)
    parser.add_argument("--ell", type=float, default=2.38)
    parser.add_argument("--nsweeps", type=int, default=2**18)
    parser.add_argument("--nrep", type=int, default=10_000)
    parser.add_argument("--batch-size", type=int, default=64)
    parser.add_argument("--max-lag", type=int, default=32767)
    parser.add_argument("--seed", type=int, default=20260827)
    parser.add_argument("--julia-threads", type=int, default=8)
    parser.add_argument("--output-dir", type=Path, required=True)
    args = parser.parse_args()

    root = Path(__file__).resolve().parents[1]
    args.output_dir.mkdir(parents=True, exist_ok=True)
    nfft = 1 << (2 * args.nsweeps - 1).bit_length()
    denominator = args.nsweeps - np.arange(args.max_lag + 1)
    covariance_sum = np.zeros(args.max_lag + 1)
    covariance_square_sum = np.zeros(args.max_lag + 1)

    with tempfile.TemporaryDirectory(prefix="de-acf-") as temporary:
        fifo = Path(temporary) / "traces.fifo"
        os.mkfifo(fifo)
        command = [
            "julia", "--project=.", f"--threads={args.julia_threads}",
            "scripts/simulate_de_stream.jl", str(args.d), str(args.L),
            str(args.ell), str(args.nsweeps), str(args.nrep),
            str(args.batch_size), str(args.seed), str(fifo),
        ]
        process = subprocess.Popen(command, cwd=root)
        completed = 0
        try:
            with fifo.open("rb", buffering=0) as stream:
                while completed < args.nrep:
                    current_batch = min(args.batch_size, args.nrep - completed)
                    byte_count = args.nsweeps * current_batch * 8
                    raw = read_exact(stream, byte_count)
                    traces = np.frombuffer(raw, dtype=np.float64).reshape(
                        (args.nsweeps, current_batch), order="F"
                    )
                    transformed = np.fft.rfft(traces, n=nfft, axis=0)
                    correlations = np.fft.irfft(
                        transformed * np.conjugate(transformed), n=nfft, axis=0
                    )[: args.max_lag + 1]
                    covariances = correlations / denominator[:, None]
                    covariance_sum += covariances.sum(axis=1)
                    covariance_square_sum += np.square(covariances).sum(axis=1)
                    completed += current_batch
                    print(f"acf_processed={completed}/{args.nrep}", flush=True)
        finally:
            return_code = process.wait()
            if return_code:
                raise RuntimeError(f"Julia simulator exited with {return_code}")

    covariance_mean = covariance_sum / args.nrep
    covariance_variance = (
        covariance_square_sum - args.nrep * covariance_mean**2
    ) / (args.nrep - 1)
    acf = covariance_mean / covariance_mean[0]
    acf_se = np.sqrt(np.maximum(covariance_variance, 0.0) / args.nrep) / covariance_mean[0]

    supplied = np.loadtxt(root / "data/acfSum_gauss10_de_npop12_nrep10k_2p18_zm.txt")
    supplied /= supplied[0]
    compare_count = min(len(supplied), len(acf))
    difference = acf[:compare_count] - supplied[:compare_count]
    with (args.output_dir / "acf_comparison.csv").open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(("lag", "acf_reproduction", "acf_reproduction_se",
                         "acf_supplied", "difference"))
        for lag in range(compare_count):
            writer.writerow((lag, acf[lag], acf_se[lag], supplied[lag], difference[lag]))

    resolved = (supplied[:compare_count] >= 0.04) & (supplied[:compare_count] <= 0.95)
    summary = {
        "d": args.d, "L": args.L, "delta_L": (args.L-args.d)/args.d,
        "delta_frac": (args.L-args.d)/args.L, "ell": args.ell,
        "z": args.ell / np.sqrt(2*args.d), "nsweeps": args.nsweeps,
        "nrep": args.nrep, "max_lag": args.max_lag,
        "variance_ratio_to_exact": args.L * covariance_mean[0],
        "rmse_supplied_0p04_to_0p95": np.sqrt(np.mean(difference[resolved]**2)),
    }
    with (args.output_dir / "summary.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=summary)
        writer.writeheader(); writer.writerow(summary)
    print(summary)


if __name__ == "__main__":
    main()
