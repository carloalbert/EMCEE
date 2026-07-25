#!/usr/bin/env python3
"""Adaptive high-dimensional Ornstein-Uhlenbeck simulations.

The simulated process is the overdamped Langevin / OU equation

    dX_t = -K_t X_t dt + sqrt(2 K_t) dW_t,

which has N(0, I) as the invariant law whenever K_t is held fixed and
positive semidefinite.  Here K_t is periodically replaced by a regularized
empirical covariance of the recent trajectory over a rolling time window T.

The main experiment sweeps T and estimates integrated autocorrelation times
(IATs) of selected coordinates and random projections.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Iterable, Optional

import numpy as np


@dataclass(frozen=True)
class SimulationConfig:
    dim: int
    dt: float
    thermalize_time: float
    total_time: float
    burn_in_time: float
    adapt_every_time: float
    sample_every_time: float
    ridge: float
    shrinkage: float
    determinant_floor: Optional[float]
    min_eig: Optional[float]
    max_eig: Optional[float]
    normalize_trace: bool
    seed: int
    iat_coords: int
    projections: int


def parse_T_values(raw: str) -> list[float]:
    values = [float(part.strip()) for part in raw.split(",") if part.strip()]
    if not values:
        raise argparse.ArgumentTypeError("at least one T value is required")
    if any(value <= 0 for value in values):
        raise argparse.ArgumentTypeError("all T values must be positive")
    return values


def nearest_step_count(time_value: float, dt: float, *, minimum: int = 1) -> int:
    return max(minimum, int(round(time_value / dt)))


def ordered_history(
    history: np.ndarray,
    history_count: int,
    history_pos: int,
) -> np.ndarray:
    if history_count < history.shape[0]:
        return history[:history_count]
    return np.concatenate([history[history_pos:], history[:history_pos]], axis=0)


def empirical_mobility(
    history: np.ndarray,
    *,
    ridge: float,
    shrinkage: float,
    determinant_floor: Optional[float],
    min_eig: Optional[float],
    max_eig: Optional[float],
    normalize_trace: bool,
) -> tuple[np.ndarray, np.ndarray, dict[str, float]]:
    """Return K, sqrt(K), and diagnostic statistics from a history window."""

    dim = history.shape[1]
    if history.shape[0] < 2:
        cov = np.eye(dim)
    else:
        centered = history - history.mean(axis=0, keepdims=True)
        cov = centered.T @ centered / (history.shape[0] - 1)

    if normalize_trace:
        trace = float(np.trace(cov))
        if trace > 0.0:
            cov = cov * (dim / trace)

    if shrinkage > 0.0:
        diag_mean = float(np.trace(cov) / dim)
        cov = (1.0 - shrinkage) * cov + shrinkage * diag_mean * np.eye(dim)

    cov = cov + ridge * np.eye(dim)
    cov = 0.5 * (cov + cov.T)

    eigvals, eigvecs = np.linalg.eigh(cov)
    eig_scale = max(1.0, float(np.max(np.abs(eigvals))))
    negative_tol = 1e-12 * eig_scale
    if float(np.min(eigvals)) < -negative_tol:
        raise ValueError(
            "mobility covariance has a materially negative eigenvalue; "
            "check the adaptation rule or regularization settings"
        )

    nonnegative_eigvals = np.maximum(eigvals, 0.0)
    determinant_regularization = 0.0
    if determinant_floor is not None:
        log_target = math.log(determinant_floor)

        def log_geomean(alpha: float) -> float:
            shifted = nonnegative_eigvals + alpha
            if np.any(shifted <= 0.0):
                return float("-inf")
            return float(np.mean(np.log(shifted)))

        if log_geomean(0.0) < log_target:
            low = 0.0
            high = max(determinant_floor, 1.0)
            while log_geomean(high) < log_target:
                high *= 2.0
            for _ in range(80):
                mid = 0.5 * (low + high)
                if log_geomean(mid) < log_target:
                    low = mid
                else:
                    high = mid
            determinant_regularization = high

    mobility_eigvals = nonnegative_eigvals + determinant_regularization
    if min_eig is not None:
        mobility_eigvals = np.maximum(mobility_eigvals, min_eig)
    if max_eig is not None:
        mobility_eigvals = np.minimum(mobility_eigvals, max_eig)

    K = (eigvecs * mobility_eigvals) @ eigvecs.T
    sqrt_K = (eigvecs * np.sqrt(mobility_eigvals)) @ eigvecs.T
    positive = mobility_eigvals[mobility_eigvals > 0.0]
    mobility_cond = (
        float(np.max(mobility_eigvals) / np.min(positive))
        if positive.size == mobility_eigvals.size
        else float("inf")
    )
    stats = {
        "mobility_trace": float(np.sum(mobility_eigvals)),
        "mobility_min_eig": float(np.min(mobility_eigvals)),
        "mobility_max_eig": float(np.max(mobility_eigvals)),
        "mobility_rank": float(np.sum(mobility_eigvals > 0.0)),
        "mobility_raw_min_eig": float(np.min(eigvals)),
        "mobility_det_regularization": float(determinant_regularization),
        "mobility_geomean_eig": float(np.exp(np.mean(np.log(mobility_eigvals)))),
        "mobility_negative_tol": float(negative_tol),
        "mobility_cond": mobility_cond,
    }
    return K, sqrt_K, stats


def euler_ou_step(
    x: np.ndarray,
    K: np.ndarray,
    sqrt_K: np.ndarray,
    dt: float,
    rng: np.random.Generator,
) -> np.ndarray:
    noise = math.sqrt(2.0 * dt) * (sqrt_K @ rng.normal(size=x.shape[0]))
    return x - dt * (K @ x) + noise


def autocorr_fft(series: np.ndarray) -> np.ndarray:
    values = np.asarray(series, dtype=float)
    values = values - values.mean()
    n = values.size
    variance = float(np.dot(values, values) / n)
    if variance <= 0.0:
        return np.ones(1)

    fft_len = 1 << (2 * n - 1).bit_length()
    spectrum = np.fft.rfft(values, n=fft_len)
    acov = np.fft.irfft(spectrum * np.conjugate(spectrum), n=fft_len)[:n]
    acov /= np.arange(n, 0, -1)
    return acov / acov[0]


def estimate_iat(series: np.ndarray, *, max_lag: int | None = None) -> float:
    """Estimate IAT with Geyer's initial-positive sequence truncation."""

    rho = autocorr_fft(series)
    if max_lag is not None:
        rho = rho[: max(1, min(max_lag + 1, rho.size))]
    if rho.size == 1:
        return 1.0

    total = 0.0
    lag = 1
    while lag < rho.size:
        if lag + 1 < rho.size:
            pair_sum = rho[lag] + rho[lag + 1]
            if pair_sum <= 0.0:
                break
            total += pair_sum
            lag += 2
        else:
            if rho[lag] <= 0.0:
                break
            total += rho[lag]
            break

    return max(1.0, 1.0 + 2.0 * total)


def summarize_iats(
    samples: np.ndarray,
    *,
    rng: np.random.Generator,
    coord_count: int,
    projection_count: int,
) -> dict[str, float]:
    dim = samples.shape[1]
    coord_count = min(coord_count, dim)
    coord_iats = [
        estimate_iat(samples[:, j], max_lag=samples.shape[0] // 2)
        for j in range(coord_count)
    ]

    projection_iats: list[float] = []
    for _ in range(projection_count):
        direction = rng.normal(size=dim)
        direction /= np.linalg.norm(direction)
        projection_iats.append(
            estimate_iat(samples @ direction, max_lag=samples.shape[0] // 2)
        )

    all_iats = np.asarray(coord_iats + projection_iats, dtype=float)
    return {
        "iat_mean": float(np.mean(all_iats)),
        "iat_median": float(np.median(all_iats)),
        "iat_max": float(np.max(all_iats)),
        "iat_coords_mean": float(np.mean(coord_iats)),
        "iat_proj_mean": float(np.mean(projection_iats))
        if projection_iats
        else float("nan"),
    }


def marginal_variance_stats(samples: np.ndarray) -> dict[str, float]:
    marginal_var = np.var(samples, axis=0, ddof=1)
    return {
        "sample_var_mean": float(np.mean(marginal_var)),
        "sample_var_min": float(np.min(marginal_var)),
        "sample_var_max": float(np.max(marginal_var)),
        "sample_var_rmse": float(np.sqrt(np.mean((marginal_var - 1.0) ** 2))),
    }


def simulate_one(
    T: float,
    replicate: int,
    config: SimulationConfig,
) -> dict[str, float]:
    rng = np.random.default_rng(config.seed + 10_000 * replicate + int(round(T / config.dt)))
    dim = config.dim
    thermalize_steps = nearest_step_count(config.thermalize_time, config.dt, minimum=0)
    total_steps = nearest_step_count(config.total_time, config.dt)
    burn_steps = nearest_step_count(config.burn_in_time, config.dt, minimum=0)
    adapt_every_steps = nearest_step_count(config.adapt_every_time, config.dt)
    sample_every_steps = nearest_step_count(config.sample_every_time, config.dt)
    sample_interval_time = sample_every_steps * config.dt
    window_steps = nearest_step_count(T, config.dt, minimum=2)

    x = rng.normal(size=dim)
    K = np.eye(dim)
    sqrt_K = np.eye(dim)
    latest_stats = {
        "mobility_trace": float(dim),
        "mobility_min_eig": 1.0,
        "mobility_max_eig": 1.0,
        "mobility_rank": float(dim),
        "mobility_raw_min_eig": 1.0,
        "mobility_det_regularization": 0.0,
        "mobility_geomean_eig": 1.0,
        "mobility_negative_tol": 0.0,
        "mobility_cond": 1.0,
    }

    history = np.empty((window_steps, dim), dtype=float)
    history_count = 0
    history_pos = 0
    retained: list[np.ndarray] = []

    for _ in range(thermalize_steps):
        x = euler_ou_step(x, K, sqrt_K, config.dt, rng)
        history[history_pos] = x
        history_pos = (history_pos + 1) % window_steps
        history_count = min(history_count + 1, window_steps)

    if history_count >= 2:
        K, sqrt_K, latest_stats = empirical_mobility(
            ordered_history(history, history_count, history_pos),
            ridge=config.ridge,
            shrinkage=config.shrinkage,
            determinant_floor=config.determinant_floor,
            min_eig=config.min_eig,
            max_eig=config.max_eig,
            normalize_trace=config.normalize_trace,
        )

    for step in range(total_steps):
        x = euler_ou_step(x, K, sqrt_K, config.dt, rng)

        history[history_pos] = x
        history_pos = (history_pos + 1) % window_steps
        history_count = min(history_count + 1, window_steps)

        if (step + 1) % adapt_every_steps == 0:
            K, sqrt_K, latest_stats = empirical_mobility(
                ordered_history(history, history_count, history_pos),
                ridge=config.ridge,
                shrinkage=config.shrinkage,
                determinant_floor=config.determinant_floor,
                min_eig=config.min_eig,
                max_eig=config.max_eig,
                normalize_trace=config.normalize_trace,
            )

        if step >= burn_steps and (step - burn_steps) % sample_every_steps == 0:
            retained.append(x.copy())

    samples = np.asarray(retained)
    iat_rng = np.random.default_rng(config.seed + 97_531 * (replicate + 1))
    iat_stats = summarize_iats(
        samples,
        rng=iat_rng,
        coord_count=config.iat_coords,
        projection_count=config.projections,
    )
    variance_stats = marginal_variance_stats(samples)
    sample_mean = np.mean(samples, axis=0)
    sample_cov = np.asarray(np.cov(samples, rowvar=False, ddof=1))
    if sample_cov.ndim == 0:
        sample_cov = sample_cov.reshape(1, 1)
    identity = np.eye(dim)
    cov_error = sample_cov - identity
    offdiag_mask = ~np.eye(dim, dtype=bool)
    offdiag_abs_mean = (
        float(np.mean(np.abs(sample_cov[offdiag_mask])))
        if np.any(offdiag_mask)
        else 0.0
    )

    row = {
        "T": float(T),
        "replicate": float(replicate),
        "dim": float(dim),
        "dt": float(config.dt),
        "thermalize_steps": float(thermalize_steps),
        "window_steps": float(window_steps),
        "sample_every_steps": float(sample_every_steps),
        "sample_interval_time": float(sample_interval_time),
        "post_burn_samples": float(samples.shape[0]),
        "mean_norm": float(np.linalg.norm(sample_mean)),
        "mean_abs_max": float(np.max(np.abs(sample_mean))),
        **variance_stats,
        "cov_fro_error": float(np.linalg.norm(cov_error, ord="fro")),
        "cov_rel_fro_error": float(np.linalg.norm(cov_error, ord="fro") / math.sqrt(dim)),
        "cov_offdiag_abs_mean": offdiag_abs_mean,
        **latest_stats,
        **iat_stats,
    }
    for key, value in list(iat_stats.items()):
        row[f"{key}_time"] = value * sample_interval_time
    if samples.shape[0] >= 4:
        split = samples.shape[0] // 2
        first_half = samples[:split]
        second_half = samples[split:]
        for prefix, block in (("first_half", first_half), ("second_half", second_half)):
            block_iats = summarize_iats(
                block,
                rng=iat_rng,
                coord_count=config.iat_coords,
                projection_count=config.projections,
            )
            block_vars = marginal_variance_stats(block)
            row[f"{prefix}_sample_var_mean"] = block_vars["sample_var_mean"]
            row[f"{prefix}_sample_var_rmse"] = block_vars["sample_var_rmse"]
            row[f"{prefix}_iat_mean_time"] = (
                block_iats["iat_mean"] * sample_interval_time
            )
    return row


def geometric_T_values(start: float, stop: float, count: int) -> list[float]:
    if count < 2:
        return [start]
    return list(np.geomspace(start, stop, count))


def write_csv(path: Path, rows: Iterable[dict[str, float]]) -> None:
    rows = list(rows)
    if not rows:
        raise ValueError("no rows to write")
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Sweep rolling-history lengths T for adaptive OU IAT scaling."
    )
    parser.add_argument("--dim", type=int, default=64)
    parser.add_argument("--dt", type=float, default=0.01)
    parser.add_argument("--thermalize-time", type=float, default=0.0)
    parser.add_argument("--total-time", type=float, default=800.0)
    parser.add_argument("--burn-in-time", type=float, default=100.0)
    parser.add_argument("--adapt-every-time", type=float, default=0.25)
    parser.add_argument("--sample-every-time", type=float, default=0.0)
    parser.add_argument("--T-values", type=parse_T_values, default=None)
    parser.add_argument("--T-min", type=float, default=0.5)
    parser.add_argument("--T-max", type=float, default=64.0)
    parser.add_argument("--T-count", type=int, default=8)
    parser.add_argument("--replicates", type=int, default=4)
    parser.add_argument("--ridge", type=float, default=0.0)
    parser.add_argument("--shrinkage", type=float, default=0.0)
    parser.add_argument("--determinant-floor", type=float, default=None)
    parser.add_argument("--min-eig", type=float, default=None)
    parser.add_argument("--max-eig", type=float, default=None)
    parser.add_argument("--normalize-trace", action="store_true")
    parser.add_argument("--seed", type=int, default=1234)
    parser.add_argument("--iat-coords", type=int, default=16)
    parser.add_argument("--projections", type=int, default=8)
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=Path("outputs/adaptive_ou/runs/default"),
    )
    args = parser.parse_args()

    if args.dim <= 0:
        raise SystemExit("--dim must be positive")
    if args.dt <= 0.0:
        raise SystemExit("--dt must be positive")
    if args.thermalize_time < 0.0:
        raise SystemExit("--thermalize-time must be nonnegative")
    if args.total_time <= args.burn_in_time:
        raise SystemExit("--total-time must be greater than --burn-in-time")
    if args.sample_every_time < 0.0:
        raise SystemExit("--sample-every-time must be nonnegative")
    if not (0.0 <= args.shrinkage <= 1.0):
        raise SystemExit("--shrinkage must be in [0, 1]")
    if args.ridge < 0.0:
        raise SystemExit("--ridge must be nonnegative")
    if args.determinant_floor is not None and args.determinant_floor <= 0.0:
        raise SystemExit("--determinant-floor must be positive")
    if args.min_eig is not None and args.min_eig < 0.0:
        raise SystemExit("--min-eig must be nonnegative")
    if args.max_eig is not None and args.max_eig < 0.0:
        raise SystemExit("--max-eig must be nonnegative")

    T_values = (
        args.T_values
        if args.T_values is not None
        else geometric_T_values(args.T_min, args.T_max, args.T_count)
    )
    config = SimulationConfig(
        dim=args.dim,
        dt=args.dt,
        thermalize_time=args.thermalize_time,
        total_time=args.total_time,
        burn_in_time=args.burn_in_time,
        adapt_every_time=args.adapt_every_time,
        sample_every_time=args.sample_every_time or args.dt,
        ridge=args.ridge,
        shrinkage=args.shrinkage,
        determinant_floor=args.determinant_floor,
        min_eig=args.min_eig,
        max_eig=args.max_eig,
        normalize_trace=args.normalize_trace,
        seed=args.seed,
        iat_coords=args.iat_coords,
        projections=args.projections,
    )

    args.output_dir.mkdir(parents=True, exist_ok=True)
    rows: list[dict[str, float]] = []
    for T in T_values:
        for replicate in range(args.replicates):
            row = simulate_one(T, replicate, config)
            rows.append(row)
            print(
                "T={T:.4g} rep={replicate:.0f} "
                "IAT_time={iat_mean_time:.3g} cond={mobility_cond:.3g}".format(**row),
                flush=True,
            )

    write_csv(args.output_dir / "iat_scaling.csv", rows)
    with (args.output_dir / "config.json").open("w") as handle:
        json.dump(
            {
                "config": asdict(config),
                "T_values": [float(value) for value in T_values],
                "replicates": args.replicates,
            },
            handle,
            indent=2,
            sort_keys=True,
        )

    grouped: dict[float, list[float]] = {}
    for row in rows:
        grouped.setdefault(row["T"], []).append(row["iat_mean_time"])
    print("\nMean physical-time IAT by T")
    for T in T_values:
        values = np.asarray(grouped[float(T)])
        stderr = float(values.std(ddof=1) / math.sqrt(values.size)) if values.size > 1 else 0.0
        print(f"{T:10.4g}  {values.mean():12.5g}  +/- {stderr:.3g}")


if __name__ == "__main__":
    main()
