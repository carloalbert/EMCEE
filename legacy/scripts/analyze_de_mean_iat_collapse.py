#!/usr/bin/env python3

"""Estimate population-mean DE IATs and compare them with the MP/FK curve."""

import argparse
import csv
import math
from pathlib import Path

import numpy as np
from simulation_paths import simulation_input


def self_consistent_window(acf, factor):
    running = 1.0 + 2.0 * np.cumsum(acf[1:])
    for lag, tau in enumerate(running, start=1):
        if tau > 0.0 and lag >= factor * tau:
            return lag, tau
    raise RuntimeError("maximum lag is too short for the IAT window")


def batch_means_iat(traces, population, block_size):
    ntime, nrep = traces.shape
    blocks_per_rep = ntime // block_size
    used = blocks_per_rep * block_size
    block_means = traces[:used, :].reshape(
        blocks_per_rep, block_size, nrep
    ).mean(axis=1)
    contributions = population * block_size * np.square(block_means).ravel()
    return (
        contributions.mean(),
        contributions.std(ddof=1) / np.sqrt(len(contributions)),
        len(contributions),
    )


def read_metadata(trace_dirs):
    grouped = {}
    for trace_dir in trace_dirs:
        with (trace_dir / "metadata.csv").open() as stream:
            rows = list(csv.DictReader(stream))
        for row in rows:
            delta = float(row["delta_draft"])
            if delta in grouped and grouped[delta][0] != trace_dir:
                raise RuntimeError(
                    f"delta_L={delta} appears in more than one trace directory"
                )
            grouped.setdefault(delta, (trace_dir, []))[1].append(row)
    return grouped


def trace_path(trace_dir, delta):
    label = str(delta).replace(".", "p")
    return trace_dir / f"trace_delta_{label}.csv"


def write_rows(path, rows):
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--trace-dir", type=Path, action="append", required=True,
        help="trace directory; repeat to combine disjoint delta_L cases",
    )
    parser.add_argument("--fk-curve", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--max-lag", type=int, default=2048)
    parser.add_argument("--window-factor", type=float, default=8.0)
    parser.add_argument("--block-size", type=int, default=2048)
    args = parser.parse_args()
    args.trace_dir = [simulation_input(path) for path in args.trace_dir]

    args.output_dir.mkdir(parents=True, exist_ok=True)
    metadata = read_metadata(args.trace_dir)
    fk = np.genfromtxt(args.fk_curve, delimiter=",", names=True)
    fk_delta = np.asarray(fk["delta_draft"])

    # Preserve the deterministic curve used for the comparison, including both
    # gap conventions and both dimensionless and DE-clock normalizations.
    fk_rows = []
    for row in fk:
        fk_rows.append({
            "delta_L": float(row["delta_draft"]),
            "delta_frac": float(row["delta_frac"]),
            "q": float(row["q"]),
            "Theta_one_sided": float(row["Theta"]),
            "tau_DE_over_d_two_sided": float(row["tau_DE_over_d"]),
            "ngrid": int(row["ngrid"]),
        })
    write_rows(args.output_dir / "fk_curve.csv", fk_rows)

    summary_rows = []
    acf_rows = []
    window_rows = []
    batch_rows = []
    for delta in sorted(metadata):
        trace_dir, rows = metadata[delta]
        d = int(rows[0]["d"])
        population = int(rows[0]["L"])
        ell = float(rows[0]["ell"])
        nsweeps = int(rows[0]["nsweeps"])
        acceptances = np.array([float(row["acceptance"]) for row in rows])
        mean_acceptance = acceptances.mean()
        acceptance_se = acceptances.std(ddof=1) / np.sqrt(len(acceptances))
        acceptance_infinity = math.erfc(ell / (2.0 * math.sqrt(2.0)))

        traces = np.loadtxt(trace_path(trace_dir, delta), delimiter=",")
        if traces.ndim == 1:
            traces = traces[:, None]
        ntime, nrep = traces.shape
        max_lag = min(args.max_lag, ntime - 1)
        nfft = 1 << (2 * ntime - 1).bit_length()
        transformed = np.fft.rfft(traces, n=nfft, axis=0)
        correlations = np.fft.irfft(
            transformed * np.conjugate(transformed), n=nfft, axis=0
        )[: max_lag + 1]
        denominator = ntime - np.arange(max_lag + 1)
        # The target mean is exactly zero and Var(population mean)=1/L.
        rep_acf = population * correlations / denominator[:, None]
        acf = rep_acf.mean(axis=1)
        acf_se = rep_acf.std(axis=1, ddof=1) / np.sqrt(nrep)

        window_lag, _ = self_consistent_window(acf, args.window_factor)
        rep_iat = 1.0 + 2.0 * rep_acf[1 : window_lag + 1].sum(axis=0)
        tau = rep_iat.mean()
        tau_se = rep_iat.std(ddof=1) / np.sqrt(nrep)
        batch_tau, batch_tau_se, nblocks = batch_means_iat(
            traces, population, args.block_size
        )
        for factor in (4.0, 6.0, 8.0, 10.0, 12.0):
            sensitivity_lag, _ = self_consistent_window(acf, factor)
            sensitivity_rep = (
                1.0
                + 2.0 * rep_acf[1 : sensitivity_lag + 1].sum(axis=0)
            )
            window_rows.append({
                "delta_L": delta,
                "delta_frac": (population - d) / population,
                "q": d / population,
                "window_factor": factor,
                "window_lag": sensitivity_lag,
                "iat_sweeps": sensitivity_rep.mean(),
                "iat_sweeps_se": sensitivity_rep.std(ddof=1) / np.sqrt(nrep),
            })
        for block_size in (512, 1024, 2048, 4096):
            sensitivity_tau, sensitivity_se, sensitivity_count = (
                batch_means_iat(traces, population, block_size)
            )
            batch_rows.append({
                "delta_L": delta,
                "delta_frac": (population - d) / population,
                "q": d / population,
                "block_size": block_size,
                "block_count": sensitivity_count,
                "iat_sweeps": sensitivity_tau,
                "iat_sweeps_se": sensitivity_se,
            })

        nearest = int(np.argmin(np.abs(fk_delta - delta)))
        if not np.isclose(fk_delta[nearest], delta, rtol=1e-10, atol=1e-12):
            raise RuntimeError(f"FK curve has no anchor at delta_L={delta}")
        theta_fk = float(fk["Theta"][nearest])
        tau_over_d_fk = float(fk["tau_DE_over_d"][nearest])

        asym_scale = ell**2 * acceptance_infinity / (4.0 * d)
        measured_scale = ell**2 * mean_acceptance / (4.0 * d)
        theta_asym = asym_scale * tau
        theta_asym_se = asym_scale * tau_se
        theta_measured = measured_scale * tau
        theta_measured_se = measured_scale * tau_se

        summary_rows.append({
            "d": d,
            "L": population,
            "centered_n": population - 1,
            "centered_q_c": d / (population - 1),
            "centered_k": (population - 1) - d,
            "delta_L": delta,
            "delta_frac": (population - d) / population,
            "q": d / population,
            "ell": ell,
            "z": ell / math.sqrt(2.0 * d),
            "nsweeps": nsweeps,
            "nrep": nrep,
            "mean_acceptance": mean_acceptance,
            "acceptance_se": acceptance_se,
            "acceptance_infinity": acceptance_infinity,
            "variance_ratio_L_Var_mean": acf[0],
            "iat_convention": "two-sided_discrete",
            "iat_window_factor": args.window_factor,
            "iat_window_lag": window_lag,
            "iat_sweeps": tau,
            "iat_sweeps_se": tau_se,
            "batch_size": args.block_size,
            "batch_iat_sweeps": batch_tau,
            "batch_iat_sweeps_se": batch_tau_se,
            "batch_count": nblocks,
            "Theta_FK_one_sided": theta_fk,
            "tau_DE_over_d_FK": tau_over_d_fk,
            "tau_DE_over_d_simulation": tau / d,
            "Theta_from_asymptotic_clock": theta_asym,
            "Theta_from_asymptotic_clock_se": theta_asym_se,
            "ratio_asymptotic_clock_to_FK": theta_asym / theta_fk,
            "Theta_from_measured_acceptance": theta_measured,
            "Theta_from_measured_acceptance_se": theta_measured_se,
            "ratio_measured_acceptance_to_FK": theta_measured / theta_fk,
        })

        for lag in range(max_lag + 1):
            acf_rows.append({
                "delta_L": delta,
                "delta_frac": (population - d) / population,
                "q": d / population,
                "lag_population_sweeps": lag,
                "acf_exact_mean_zero": acf[lag],
                "acf_se": acf_se[lag],
                "used_in_iat": int(1 <= lag <= window_lag),
            })

    write_rows(args.output_dir / "simulation_summary.csv", summary_rows)
    write_rows(args.output_dir / "acf_curves.csv", acf_rows)
    write_rows(args.output_dir / "window_sensitivity.csv", window_rows)
    write_rows(args.output_dir / "batch_sensitivity.csv", batch_rows)
    collapse_rows = []
    subsets = (
        ("all", summary_rows),
        ("delta_L_ge_1", [row for row in summary_rows if row["delta_L"] >= 1.0]),
    )
    for subset_name, subset_rows in subsets:
        ratios = np.array([
            row["ratio_asymptotic_clock_to_FK"] for row in subset_rows
        ])
        ratio_errors = np.array([
            row["Theta_from_asymptotic_clock_se"] / row["Theta_FK_one_sided"]
            for row in subset_rows
        ])
        weights = 1.0 / np.square(ratio_errors)
        fitted_ratio = np.sum(weights * ratios) / np.sum(weights)
        fitted_ratio_se = 1.0 / np.sqrt(np.sum(weights))
        collapse_rows.append({
            "subset": subset_name,
            "npoints": len(ratios),
            "weighted_mean_simulation_over_FK": fitted_ratio,
            "weighted_mean_se": fitted_ratio_se,
            "chi_square_to_parameter_free_unity": np.sum(
                np.square((ratios - 1.0) / ratio_errors)
            ),
            "dof_parameter_free": len(ratios),
            "chi_square_about_fitted_ratio": np.sum(
                np.square((ratios - fitted_ratio) / ratio_errors)
            ),
            "dof_fitted_ratio": len(ratios) - 1,
        })
    write_rows(args.output_dir / "collapse_summary.csv", collapse_rows)
    with (args.output_dir / "normalization.txt").open("w") as stream:
        stream.write("observable=one coordinate of the population average\n")
        stream.write("target_mean=exact zero; no empirical mean subtraction\n")
        stream.write("exact_variance=1/L\n")
        stream.write("one recorded step=one ordered sequential population sweep\n")
        stream.write("iat_simulation=1+2*sum_{lag=1}^M R(lag)\n")
        stream.write(f"window_rule=M>={args.window_factor}*tau(M)\n")
        stream.write("Theta_FK=<1,Hhat^-1 1>, one-sided continuous-time\n")
        stream.write("asymptotic_rescaling=Theta_hat=tau*ell^2*a_infinity/(4d)\n")
        stream.write("acceptance_rescaling=Theta_hat=tau*ell^2*a_measured/(4d)\n")

    for row in summary_rows:
        print(
            f"delta_L={row['delta_L']:g} L={row['L']} "
            f"tau={row['iat_sweeps']:.5f}+/-{row['iat_sweeps_se']:.5f} "
            f"Theta_FK={row['Theta_FK_one_sided']:.6f} "
            f"Theta_hat={row['Theta_from_asymptotic_clock']:.6f} "
            f"ratio={row['ratio_asymptotic_clock_to_FK']:.4f}"
        )


if __name__ == "__main__":
    main()
