#!/usr/bin/env python3

"""Compare independently averaged SM ACF curves without loading all FFTs at once."""

import argparse
import csv
from pathlib import Path

import numpy as np
from simulation_paths import simulation_input


def self_consistent_window(acf, factor):
    running = 1.0 + 2.0 * np.cumsum(acf[1:])
    for lag, tau in enumerate(running, start=1):
        if tau > 0.0 and lag >= factor * tau:
            return lag, tau
    return len(acf) - 1, running[-1]


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--trace", type=Path, required=True)
    parser.add_argument("--old-acf", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--nsweeps", type=int, required=True)
    parser.add_argument("--nrep", type=int, required=True)
    parser.add_argument("--population", type=int, required=True)
    parser.add_argument("--groups", type=int, default=4)
    parser.add_argument("--fft-batch", type=int, default=32)
    parser.add_argument("--max-lag", type=int, default=32768)
    args = parser.parse_args()

    args.trace = simulation_input(args.trace)
    args.old_acf = simulation_input(args.old_acf)

    args.output_dir.mkdir(parents=True, exist_ok=True)
    traces = np.memmap(args.trace, dtype="<f8", mode="r").reshape(
        (args.nsweeps, args.nrep), order="F"
    )
    max_lag = min(args.max_lag, args.nsweeps - 1)
    nfft = 1 << (2 * args.nsweeps - 1).bit_length()
    denominator = args.nsweeps - np.arange(max_lag + 1)
    total = np.zeros(max_lag + 1)
    total_sq = np.zeros(max_lag + 1)
    group_sum = np.zeros((args.groups, max_lag + 1))
    group_count = np.zeros(args.groups, dtype=int)
    group_size = args.nrep // args.groups

    for start in range(0, args.nrep, args.fft_batch):
        stop = min(start + args.fft_batch, args.nrep)
        block = np.asarray(traces[:, start:stop])
        transformed = np.fft.rfft(block, n=nfft, axis=0)
        corr = np.fft.irfft(
            transformed * np.conjugate(transformed), n=nfft, axis=0
        )[: max_lag + 1]
        rep_acf = args.population * corr / denominator[:, None]
        total += rep_acf.sum(axis=1)
        total_sq += np.square(rep_acf).sum(axis=1)
        for column, rep in enumerate(range(start, stop)):
            group = min(rep // group_size, args.groups - 1)
            group_sum[group] += rep_acf[:, column]
            group_count[group] += 1

    mean = total / args.nrep
    variance = np.maximum(
        (total_sq - args.nrep * np.square(mean)) / (args.nrep - 1), 0.0
    )
    se = np.sqrt(variance / args.nrep)
    group_acf = group_sum / group_count[:, None]

    old_lag, old_mean, old_se = [], [], []
    with args.old_acf.open() as stream:
        for row in csv.DictReader(stream):
            if float(row["delta_L"]) == 0.1:
                old_lag.append(int(row["lag_population_sweeps"]))
                old_mean.append(float(row["acf_exact_mean_zero"]))
                old_se.append(float(row["acf_se"]))
    old_lag = np.asarray(old_lag)
    old_mean = np.asarray(old_mean)
    old_se = np.asarray(old_se)

    log_lags = np.unique(np.rint(np.geomspace(1, max_lag, 320)).astype(int))
    rows = []
    for lag in log_lags:
        rows.append({
            "series": "new_1024",
            "lag": lag,
            "acf": mean[lag],
            "acf_se": se[lag],
        })
        for group in range(args.groups):
            rows.append({
                "series": f"new_group_{group + 1}",
                "lag": lag,
                "acf": group_acf[group, lag],
                "acf_se": "",
            })
        if lag < len(old_mean):
            rows.append({
                "series": "old_256",
                "lag": lag,
                "acf": old_mean[lag],
                "acf_se": old_se[lag],
            })

    with (args.output_dir / "acf_log_grid.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)

    summary = []
    for name, acf in [("new_1024", mean)] + [
        (f"new_group_{i + 1}", group_acf[i]) for i in range(args.groups)
    ] + [("old_256", old_mean)]:
        for factor in (4.0, 6.0, 8.0, 10.0, 12.0, 16.0, 20.0, 24.0):
            lag, tau = self_consistent_window(acf, factor)
            summary.append({
                "series": name,
                "window_factor": factor,
                "window_lag": lag,
                "iat_two_sided_sweeps": tau,
            })
    with (args.output_dir / "iat_window_convergence.csv").open(
        "w", newline=""
    ) as stream:
        writer = csv.DictWriter(stream, fieldnames=summary[0].keys())
        writer.writeheader()
        writer.writerows(summary)

    for row in summary:
        if row["series"] in ("new_1024", "old_256"):
            print(
                row["series"], row["window_factor"], row["window_lag"],
                row["iat_two_sided_sweeps"]
            )


if __name__ == "__main__":
    main()
