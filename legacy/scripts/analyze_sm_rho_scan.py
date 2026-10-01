#!/usr/bin/env python3

"""Analyze an equal-budget scan of the dimension-scaled stretch parameter."""

import argparse
import csv
import math
from pathlib import Path

import numpy as np
from simulation_paths import simulation_input


def sm_acceptance(rho):
    b = math.sqrt(3.0 / 8.0)
    x = b * rho
    return math.erfc(x) - math.expm1(-(x * x)) / (x * math.sqrt(math.pi))


def sm_mobility(rho):
    b = math.sqrt(3.0 / 8.0)
    x = b * rho
    y = x * x
    tail = 1.0 - (1.0 + y) * math.exp(-y)
    return (
        rho * rho * math.erfc(x) / 3.0
        + tail / (3.0 * b**3 * math.sqrt(math.pi) * rho)
    )


def window_iat(acf, factor):
    running = 1.0 + 2.0 * np.cumsum(acf[1:])
    for lag, tau in enumerate(running, start=1):
        if tau > 0.0 and lag >= factor * tau:
            return lag, tau
    return len(acf) - 1, running[-1]


def acf_from_trace(path, nsweeps, nrep, population, max_lag, groups, batch):
    traces = np.memmap(path, dtype="<f8", mode="r").reshape(
        (nsweeps, nrep), order="F"
    )
    nfft = 1 << (2 * nsweeps - 1).bit_length()
    denom = nsweeps - np.arange(max_lag + 1)
    total = np.zeros(max_lag + 1)
    group_sums = np.zeros((groups, max_lag + 1))
    group_counts = np.zeros(groups, dtype=int)
    group_size = int(math.ceil(nrep / groups))
    for start in range(0, nrep, batch):
        stop = min(start + batch, nrep)
        block = np.asarray(traces[:, start:stop])
        ft = np.fft.rfft(block, n=nfft, axis=0)
        corr = np.fft.irfft(ft * np.conjugate(ft), n=nfft, axis=0)
        rep_acf = population * corr[: max_lag + 1] / denom[:, None]
        total += rep_acf.sum(axis=1)
        for column, rep in enumerate(range(start, stop)):
            group = min(rep // group_size, groups - 1)
            group_sums[group] += rep_acf[:, column]
            group_counts[group] += 1
    return total / nrep, group_sums / group_counts[:, None]


def read_metadata(path):
    with path.open() as stream:
        rows = list(csv.DictReader(stream))
    return rows


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--input-dir", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--groups", type=int, default=8)
    parser.add_argument("--fft-batch", type=int, default=32)
    parser.add_argument("--max-lag", type=int, default=16384)
    args = parser.parse_args()
    args.input_dir = simulation_input(args.input_dir)
    args.output_dir.mkdir(parents=True, exist_ok=True)

    results = []
    acfs = {}
    for directory in args.input_dir.glob("rho_*"):
        rows = read_metadata(directory / "metadata.csv")
        rho = float(rows[0]["rho"])
        d = int(rows[0]["d"])
        population = int(rows[0]["L"])
        nsweeps = int(rows[0]["nsweeps"])
        nrep = len(rows)
        max_lag = min(args.max_lag, nsweeps - 1)
        trace_paths = list(directory.glob("trace_delta_*.bin"))
        if len(trace_paths) != 1:
            raise RuntimeError(f"expected one trace in {directory}, found {trace_paths}")
        acf, group_acfs = acf_from_trace(
            trace_paths[0],
            nsweeps,
            nrep,
            population,
            max_lag,
            args.groups,
            args.fft_batch,
        )
        acfs[rho] = acf
        row = {
            "rho": rho,
            "stretch_a": float(rows[0]["alpha"]),
            "d": d,
            "L": population,
            "nsweeps": nsweeps,
            "nrep": nrep,
            "acceptance": np.mean([float(r["acceptance"]) for r in rows]),
            "accepted_u2": np.mean(
                [float(r["accepted_u2_per_attempt"]) for r in rows]
            ),
            "half_jump_norm2": np.mean(
                [float(r["half_jump_norm2_per_attempt"]) for r in rows]
            ),
            "acceptance_infinity": sm_acceptance(rho),
            "mobility_infinity": sm_mobility(rho),
            "acf_lag1": acf[1],
            "initial_decrement": 1.0 - acf[1],
        }
        for cutoff in (2048, 4096, 8192, 16384):
            if cutoff <= max_lag:
                row[f"iat_fixed_{cutoff}"] = 1.0 + 2.0 * acf[1 : cutoff + 1].sum()
        for factor in (6, 8, 10, 12):
            lag, tau = window_iat(acf, factor)
            group_tau = np.array([window_iat(x, factor)[1] for x in group_acfs])
            row[f"window_lag_{factor}"] = lag
            row[f"iat_window_{factor}"] = tau
            row[f"iat_window_{factor}_group_se"] = group_tau.std(ddof=1) / math.sqrt(
                len(group_tau)
            )
        results.append(row)

    results.sort(key=lambda row: row["rho"])
    reference = min(results, key=lambda row: abs(row["rho"] - 1.0))
    for row in results:
        row["relative_slow_mobility_window8"] = (
            reference["iat_window_8"]
            * reference["mobility_infinity"]
            / (row["iat_window_8"] * row["mobility_infinity"])
        )

    with (args.output_dir / "summary.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=results[0].keys())
        writer.writeheader()
        writer.writerows(results)

    selected = sorted(acfs, key=lambda rho: abs(rho - 2.1363532557))[:1]
    selected += [min(acfs, key=lambda x: abs(x - target)) for target in (1.0, 1.5, 2.5, 3.0)]
    selected = sorted(set(selected))
    lags = np.unique(np.rint(np.geomspace(1, args.max_lag, 300)).astype(int))
    with (args.output_dir / "acf_selected.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=("rho", "lag", "acf"))
        writer.writeheader()
        for rho in selected:
            for lag in lags:
                writer.writerow({"rho": rho, "lag": lag, "acf": acfs[rho][lag]})

    for row in results:
        print(
            f"rho={row['rho']:.6g} acceptance={row['acceptance']:.4f} "
            f"m={row['mobility_infinity']:.6f} "
            f"tau8={row['iat_window_8']:.2f}+/-{row['iat_window_8_group_se']:.2f} "
            f"tau4096={row['iat_fixed_4096']:.2f} "
            f"eta_rel={row['relative_slow_mobility_window8']:.3f}"
        )


if __name__ == "__main__":
    main()
