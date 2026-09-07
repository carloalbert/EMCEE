#!/usr/bin/env python3

"""Fit the common clock gamma between a direct DE ACF and dynamic FK ACF."""

import argparse
import csv
from pathlib import Path

import numpy as np
from simulation_paths import simulation_input


def per_rep_acfs(traces, population, max_lag):
    """Stationary ACFs normalized by the exact Var(population mean)=1/L."""
    n, nrep = traces.shape
    max_lag = min(max_lag, n - 1)
    nfft = 1 << (2 * n - 1).bit_length()
    result = np.empty((max_lag + 1, nrep))
    denominator = n - np.arange(max_lag + 1)
    for rep in range(nrep):
        x = traces[:, rep]
        transformed = np.fft.rfft(x, nfft)
        covariance = np.fft.irfft(
            transformed * np.conjugate(transformed), nfft
        )[: max_lag + 1]
        result[:, rep] = population * covariance / denominator
    return result


def fit_gamma(lags, de_acf, fk_time, fk_acf, gamma_lo, gamma_hi):
    # Log-spaced lags prevent the many late-lag points from dominating. Restrict
    # the comparison to the resolved main decay, where both curves are positive.
    candidates = np.unique(
        np.rint(np.geomspace(1, len(lags) - 1, 500)).astype(int)
    )
    keep = (de_acf[candidates] >= 0.04) & (de_acf[candidates] <= 0.95)
    fit_lags = candidates[keep]
    if len(fit_lags) < 12:
        raise RuntimeError("too few resolved DE ACF points for a clock fit")

    gammas = np.geomspace(gamma_lo, gamma_hi, 4001)
    objectives = np.empty_like(gammas)
    for index, gamma in enumerate(gammas):
        predicted = np.interp(
            gamma * gamma * fit_lags, fk_time, fk_acf, left=np.nan, right=np.nan
        )
        valid = np.isfinite(predicted)
        if valid.sum() < 12:
            objectives[index] = np.inf
        else:
            objectives[index] = np.mean(
                (de_acf[fit_lags[valid]] - predicted[valid]) ** 2
            )
    best_index = int(np.argmin(objectives))
    return gammas[best_index], objectives[best_index], fit_lags


def integrated_positive(acf):
    """One-sided trapezoidal integral through the first nonpositive ACF."""
    stop = np.flatnonzero(acf[1:] <= 0)
    last = int(stop[0] + 1) if len(stop) else len(acf) - 1
    return 0.5 * acf[0] + acf[1:last].sum() + 0.5 * acf[last], last


def write_svg(path, sweeps, de_acf, fk_acf, xmax=1200):
    """Write a dependency-free comparison plot."""
    width, height = 760, 500
    left, right, top, bottom = 75, 25, 25, 65
    plot_width = width - left - right
    plot_height = height - top - bottom
    keep = sweeps <= xmax

    def points(values):
        xp = left + plot_width * sweeps[keep] / xmax
        yp = top + plot_height * (1.0 - np.clip(values[keep], 0.0, 1.0))
        return " ".join(f"{x:.2f},{y:.2f}" for x, y in zip(xp, yp))

    lines = [
        '<svg xmlns="http://www.w3.org/2000/svg" width="760" height="500" viewBox="0 0 760 500">',
        '<rect width="100%" height="100%" fill="white"/>',
        '<g font-family="sans-serif" font-size="13" fill="#222">',
    ]
    for value in np.linspace(0, 1, 6):
        y = top + plot_height * (1 - value)
        lines.append(f'<line x1="{left}" y1="{y:.1f}" x2="{width-right}" y2="{y:.1f}" stroke="#ddd"/>')
        lines.append(f'<text x="{left-10}" y="{y+4:.1f}" text-anchor="end">{value:.1f}</text>')
    for value in range(0, xmax + 1, 200):
        x = left + plot_width * value / xmax
        lines.append(f'<line x1="{x:.1f}" y1="{top}" x2="{x:.1f}" y2="{height-bottom}" stroke="#eee"/>')
        lines.append(f'<text x="{x:.1f}" y="{height-bottom+22}" text-anchor="middle">{value}</text>')
    lines.extend([
        f'<polyline points="{points(de_acf)}" fill="none" stroke="#2166ac" stroke-width="2.5"/>',
        f'<polyline points="{points(fk_acf)}" fill="none" stroke="#b2182b" stroke-width="2.5" stroke-dasharray="8 5"/>',
        f'<text x="{left+plot_width/2:.1f}" y="{height-16}" text-anchor="middle">DE sweeps</text>',
        f'<text x="18" y="{top+plot_height/2:.1f}" text-anchor="middle" transform="rotate(-90 18 {top+plot_height/2:.1f})">normalized population-mean ACF</text>',
        f'<line x1="{width-230}" y1="45" x2="{width-190}" y2="45" stroke="#2166ac" stroke-width="2.5"/><text x="{width-180}" y="50">direct DE</text>',
        f'<line x1="{width-230}" y1="70" x2="{width-190}" y2="70" stroke="#b2182b" stroke-width="2.5" stroke-dasharray="8 5"/><text x="{width-180}" y="75">dynamic finite-d FK</text>',
        '</g></svg>',
    ])
    path.write_text("\n".join(lines))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--trace", type=Path, required=True)
    parser.add_argument("--metadata", type=Path, required=True)
    parser.add_argument("--fk-acf", type=Path, required=True)
    parser.add_argument("--fk-summary", type=Path, required=True)
    parser.add_argument("--max-lag", type=int, default=5000)
    parser.add_argument("--gamma-lo", type=float, default=0.06)
    parser.add_argument("--gamma-hi", type=float, default=0.14)
    parser.add_argument("--output-dir", type=Path, required=True)
    args = parser.parse_args()

    args.trace = simulation_input(args.trace)
    args.metadata = simulation_input(args.metadata)
    args.fk_acf = simulation_input(args.fk_acf)
    args.fk_summary = simulation_input(args.fk_summary)

    traces = np.loadtxt(args.trace, delimiter=",")
    if traces.ndim == 1:
        traces = traces[:, None]
    with args.metadata.open() as stream:
        metadata = list(csv.DictReader(stream))
    d = int(metadata[0]["d"])
    population = int(metadata[0]["L"])
    ell = float(metadata[0]["ell"])
    z = ell / np.sqrt(2.0 * d)
    acceptance = np.mean([float(row["acceptance"]) for row in metadata])

    rep_acf = per_rep_acfs(traces, population, args.max_lag)
    raw_de_acf = rep_acf.mean(axis=1)
    variance_ratio = raw_de_acf[0]
    # Use the conventional unit-at-zero ACF for curve fitting, while retaining
    # the exact-variance normalization as a separate equilibrium diagnostic.
    de_acf = raw_de_acf / variance_ratio
    de_se = (
        rep_acf.std(axis=1, ddof=1) / np.sqrt(rep_acf.shape[1]) / variance_ratio
    )
    lags = np.arange(len(de_acf))
    fk_data = np.genfromtxt(args.fk_acf, delimiter=",", names=True)
    fk_time = fk_data["time"]
    fk_acf = fk_data["acf"]

    gamma_fit, mse, fit_lags = fit_gamma(
        lags, de_acf, fk_time, fk_acf, args.gamma_lo, args.gamma_hi
    )
    de_integral, de_stop = integrated_positive(de_acf)
    with args.fk_summary.open() as stream:
        fk_summary = next(csv.DictReader(stream))
    theta_dynamic = float(fk_summary["theta_dynamic"])
    theta_se = float(fk_summary["theta_dynamic_se"])
    gamma_iat = np.sqrt(theta_dynamic / de_integral)

    predicted_fit = np.interp(gamma_fit**2 * lags, fk_time, fk_acf)
    fit_mask = np.zeros(len(lags), dtype=bool)
    fit_mask[fit_lags] = True
    args.output_dir.mkdir(parents=True, exist_ok=True)
    with (args.output_dir / "acf_comparison.csv").open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(
            ("sweep", "scaled_time", "de_acf", "de_acf_se", "fk_acf", "used_in_fit")
        )
        for lag in range(len(lags)):
            writer.writerow(
                (lag, gamma_fit**2 * lag, de_acf[lag], de_se[lag],
                 predicted_fit[lag], int(fit_mask[lag]))
            )

    summary = {
        "d": d,
        "L": population,
        "z": z,
        "ell": ell,
        "nreps_de": traces.shape[1],
        "nsweeps_de": traces.shape[0],
        "acceptance_de": acceptance,
        "variance_ratio_to_exact": variance_ratio,
        "gamma_theory": z,
        "gamma_acceptance_heuristic": z * np.sqrt(acceptance),
        "gamma_acf_fit": gamma_fit,
        "gamma_acf_fit_over_z": gamma_fit / z,
        "acf_fit_rmse": np.sqrt(mse),
        "acf_fit_points": len(fit_lags),
        "de_one_sided_iat_sweeps": de_integral,
        "de_positive_cutoff_lag": de_stop,
        "fk_theta_one_sided": theta_dynamic,
        "fk_theta_se": theta_se,
        "gamma_iat_match": gamma_iat,
        "gamma_iat_match_over_z": gamma_iat / z,
    }
    with (args.output_dir / "summary.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=summary.keys())
        writer.writeheader()
        writer.writerow(summary)
    write_svg(
        args.output_dir / "acf_comparison.svg", lags, de_acf, predicted_fit
    )
    with (args.output_dir / "config.txt").open("w") as stream:
        stream.write("model_comparison=direct discrete DE vs reversible finite-d dynamic spectral FK closure\n")
        stream.write("acf_normalization=unit at lag zero; pre-normalization variance ratio is reported\n")
        stream.write("clock_mapping=t_FK=gamma^2*sweeps_DE\n")
        stream.write("iat_convention=one-sided trapezoidal continuum-style integral\n")

    for key, value in summary.items():
        print(f"{key}={value}")


if __name__ == "__main__":
    main()
