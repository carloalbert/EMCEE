#!/usr/bin/env python3

from pathlib import Path
import csv
import math
import os

import numpy as np
from simulation_paths import simulation_input, simulation_root

ROOT = Path(__file__).resolve().parents[1]
TRACE_DIR = simulation_input(os.environ.get(
    "EMCEE_DE_TRACE_DIR", simulation_root() / "archive/de_dynamic_traces"
))
OUT = Path(os.environ.get("EMCEE_ANALYSIS_OUT", ROOT / "outputs"))
OUT.mkdir(parents=True, exist_ok=True)
DELTAS = (0.1, 1.0, 10.0)
D = 20
ELL = 2.38
MAX_LAG = 20_000
SEGMENT_LENGTH = 50_000
BATCH_SIZES = (50, 100, 200, 500, 1000, 2000, 5000, 10000, 20000, 50000)


def averaged_acf(traces, L, max_lag=MAX_LAG):
    n, reps = traces.shape
    max_lag = min(max_lag, n - 1)
    nfft = 1 << (2 * n - 1).bit_length()
    total = np.zeros(max_lag + 1)
    for r in range(reps):
        x = traces[:, r]
        fx = np.fft.rfft(x, nfft)
        raw = np.fft.irfft(fx * np.conjugate(fx), nfft)[: max_lag + 1]
        total += raw / (n - np.arange(max_lag + 1))
    # Exact equilibrium variance of the population mean component is 1/L.
    return L * total / reps


def sokal_window(rho, c=5.0):
    tau = 1.0 + 2.0 * np.cumsum(rho[1:])
    indices = np.arange(1, len(rho))
    good = np.flatnonzero(indices >= c * tau)
    if len(good) == 0:
        m = len(rho) - 1
    else:
        m = int(indices[good[0]])
    return float(tau[m - 1]), m


def geyer_ips(rho):
    n_pairs = (len(rho) - 1) // 2
    pairs = np.array([rho[2*k] + rho[2*k+1] for k in range(n_pairs)])
    stop = np.flatnonzero(pairs <= 0)
    m = int(stop[0]) if len(stop) else len(pairs)
    positive = pairs[:m]
    if len(positive):
        positive = np.minimum.accumulate(positive)
    return float(-1.0 + 2.0 * positive.sum()), 2*m - 1


def batch_estimates(traces, L, block):
    n, reps = traces.shape
    estimates = []
    for r in range(reps):
        nb = n // block
        bmeans = traces[: nb * block, r].reshape(nb, block).mean(axis=1)
        # The exact target mean is zero; do not subtract an estimated chain mean.
        estimates.append(block * L * np.mean(bmeans**2))
    estimates = np.asarray(estimates)
    return estimates.mean(), estimates.std(ddof=1) / math.sqrt(reps)


def split_into_segments(traces, segment_length=SEGMENT_LENGTH):
    n, reps = traces.shape
    nsegments = n // segment_length
    pieces = []
    for r in range(reps):
        pieces.extend(np.split(traces[: nsegments * segment_length, r], nsegments))
    return np.column_stack(pieces)


def normal_cdf(x):
    return 0.5 * (1.0 + math.erf(x / math.sqrt(2.0)))


rows = []
acfs = {}
batch_rows = []

for delta in DELTAS:
    label = str(delta).replace(".", "p")
    traces = np.loadtxt(TRACE_DIR / f"trace_delta_{label}.csv", delimiter=",")
    if traces.ndim == 1:
        traces = traces[:, None]
    L = round(D * (1 + delta))
    segmented = split_into_segments(traces)
    rho = averaged_acf(segmented, L)
    acfs[delta] = rho
    tau_sokal, window_sokal = sokal_window(rho)
    tau_geyer, window_geyer = geyer_ips(rho)
    variance_ratio = float(L * np.mean(traces**2))

    batch = {}
    for b in BATCH_SIZES:
        estimate, se = batch_estimates(traces, L, b)
        batch[b] = (estimate, se)
        batch_rows.append((delta, D, L, b, estimate, se))

    # A long-block summary for scale conversion. Full block-size dependence is
    # retained because a marginal tail need not exhibit a clean plateau.
    selected = np.array([batch[b][0] for b in (5000, 10000, 20000)])
    tau_batch = float(selected.mean())
    tau_batch_spread = float(selected.std(ddof=1))

    acceptance = np.loadtxt(TRACE_DIR / "metadata.csv", delimiter=",", skiprows=1)
    mask = np.isclose(acceptance[:, 0], delta)
    acc = float(acceptance[mask, 6].mean())
    a_asymptotic = 2.0 * normal_cdf(-ELL / 2.0)
    theta_from_tau = (tau_batch / D) * (ELL**2 * a_asymptotic / 4.0)

    rows.append({
        "delta_draft": delta,
        "d": D,
        "L": L,
        "nreps": traces.shape[1],
        "acf_segments": segmented.shape[1],
        "nsweeps_per_rep": traces.shape[0],
        "acceptance": acc,
        "variance_ratio_to_exact": variance_ratio,
        "tau_sokal": tau_sokal,
        "sokal_window": window_sokal,
        "tau_geyer": tau_geyer,
        "geyer_window": window_geyer,
        "tau_batch": tau_batch,
        "tau_batch_window_spread": tau_batch_spread,
        "tau_over_d": tau_batch / D,
        "Theta_dynamic_clock_mapped": theta_from_tau,
    })


with (OUT / "de_dynamic_d20_summary.csv").open("w", newline="") as f:
    writer = csv.DictWriter(f, fieldnames=list(rows[0]))
    writer.writeheader()
    writer.writerows(rows)

with (OUT / "de_dynamic_d20_batch_convergence.csv").open("w", newline="") as f:
    writer = csv.writer(f)
    writer.writerow(("delta_draft", "d", "L", "batch_size", "tau_batch", "replicate_se"))
    writer.writerows(batch_rows)

with (OUT / "de_dynamic_d20_acf.csv").open("w", newline="") as f:
    writer = csv.writer(f)
    writer.writerow(("lag",) + tuple(f"acf_delta_{d}" for d in DELTAS))
    for lag in range(MAX_LAG + 1):
        writer.writerow((lag,) + tuple(acfs[d][lag] for d in DELTAS))


for row in rows:
    print(row)
