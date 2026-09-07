#!/usr/bin/env python3

"""Estimate population-mean SM IATs for a_d=1+rho/sqrt(d)."""

import argparse
import csv
import math
from pathlib import Path

import numpy as np
from simulation_paths import simulation_input

from analyze_de_mean_iat_collapse import (
    batch_means_iat,
    self_consistent_window,
    write_rows,
)


def scaled_sm_acceptance(rho):
    b = math.sqrt(3.0 / 8.0)
    x = b * rho
    return math.erfc(x) + (1.0 - math.exp(-x * x)) / (
        x * math.sqrt(math.pi)
    )


def scaled_sm_mobility(rho):
    b = math.sqrt(3.0 / 8.0)
    x = b * rho
    return rho * rho * math.erfc(x) / 3.0 + (
        1.0 - (1.0 + x * x) * math.exp(-x * x)
    ) / (3.0 * b**3 * math.sqrt(math.pi) * rho)


def read_metadata(trace_dirs):
    grouped = {}
    for trace_dir in trace_dirs:
        with (trace_dir / "metadata.csv").open() as stream:
            rows = list(csv.DictReader(stream))
        for row in rows:
            delta = float(row["delta_draft"])
            if delta in grouped and grouped[delta][0] != trace_dir:
                raise RuntimeError(f"delta_L={delta} appears more than once")
            grouped.setdefault(delta, (trace_dir, []))[1].append(row)
    return grouped


def trace_path(trace_dir, delta):
    label = str(delta).replace(".", "p")
    return trace_dir / f"trace_delta_{label}.bin"


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--trace-dir", type=Path, action="append", required=True)
    parser.add_argument("--fk-curve", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--max-lag", type=int, default=4096)
    parser.add_argument("--window-factor", type=float, default=8.0)
    parser.add_argument("--block-size", type=int, default=4096)
    args = parser.parse_args()
    args.trace_dir = [simulation_input(path) for path in args.trace_dir]

    args.output_dir.mkdir(parents=True, exist_ok=True)
    metadata = read_metadata(args.trace_dir)
    fk = np.genfromtxt(args.fk_curve, delimiter=",", names=True)
    fk_delta = np.asarray(fk["delta_draft"])
    fk_rows = [{
        "delta_L": float(row["delta_draft"]),
        "delta_frac": float(row["delta_frac"]),
        "q": float(row["q"]),
        "Theta_one_sided": float(row["Theta"]),
        "ngrid": int(row["ngrid"]),
    } for row in fk]
    write_rows(args.output_dir / "fk_curve.csv", fk_rows)

    summary_rows = []
    acf_rows = []
    window_rows = []
    batch_rows = []
    for delta in sorted(metadata):
        trace_dir, rows = metadata[delta]
        d = int(rows[0]["d"])
        population = int(rows[0]["L"])
        rho = float(rows[0]["rho"])
        alpha = float(rows[0]["alpha"])
        nsweeps = int(rows[0]["nsweeps"])
        nrep = len(rows)
        acceptance = np.array([float(row["acceptance"]) for row in rows])
        accepted_u2 = np.array([
            float(row["accepted_u2_per_attempt"]) for row in rows
        ])
        measured_mobility = np.array([
            float(row["half_jump_norm2_per_attempt"]) for row in rows
        ])
        mean_acceptance = acceptance.mean()
        acceptance_se = acceptance.std(ddof=1) / math.sqrt(nrep)
        mean_accepted_u2 = accepted_u2.mean()
        analytic_acceptance = scaled_sm_acceptance(rho)
        analytic_mobility = scaled_sm_mobility(rho)

        flat = np.fromfile(trace_path(trace_dir, delta), dtype="<f8")
        if flat.size != nsweeps * nrep:
            raise RuntimeError("trace size does not match metadata")
        traces = flat.reshape((nsweeps, nrep), order="F")
        max_lag = min(args.max_lag, nsweeps - 1)
        nfft = 1 << (2 * nsweeps - 1).bit_length()
        transformed = np.fft.rfft(traces, n=nfft, axis=0)
        correlations = np.fft.irfft(
            transformed * np.conjugate(transformed), n=nfft, axis=0
        )[: max_lag + 1]
        denominator = nsweeps - np.arange(max_lag + 1)
        rep_acf = population * correlations / denominator[:, None]
        acf = rep_acf.mean(axis=1)
        acf_se = rep_acf.std(axis=1, ddof=1) / math.sqrt(nrep)

        window_lag, _ = self_consistent_window(acf, args.window_factor)
        rep_iat = 1.0 + 2.0 * rep_acf[1 : window_lag + 1].sum(axis=0)
        tau = rep_iat.mean()
        tau_se = rep_iat.std(ddof=1) / math.sqrt(nrep)
        batch_tau, batch_tau_se, nblocks = batch_means_iat(
            traces, population, args.block_size
        )
        for factor in (4.0, 6.0, 8.0, 10.0, 12.0):
            lag, _ = self_consistent_window(acf, factor)
            estimates = 1.0 + 2.0 * rep_acf[1 : lag + 1].sum(axis=0)
            window_rows.append({
                "delta_L": delta,
                "delta_frac": (population - d) / population,
                "q": d / population,
                "window_factor": factor,
                "window_lag": lag,
                "iat_sweeps": estimates.mean(),
                "iat_sweeps_se": estimates.std(ddof=1) / math.sqrt(nrep),
            })
        for block_size in (512, 1024, 2048, 4096):
            value, error, count = batch_means_iat(
                traces, population, block_size
            )
            batch_rows.append({
                "delta_L": delta,
                "delta_frac": (population - d) / population,
                "q": d / population,
                "block_size": block_size,
                "block_count": count,
                "iat_sweeps": value,
                "iat_sweeps_se": error,
            })

        nearest = int(np.argmin(np.abs(fk_delta - delta)))
        if not np.isclose(fk_delta[nearest], delta, rtol=1e-10, atol=1e-12):
            raise RuntimeError(f"FK curve has no anchor at delta_L={delta}")
        theta_fk = float(fk["Theta"][nearest])
        analytic_scale = analytic_mobility / (2.0 * d)
        theta = analytic_scale * tau
        theta_se = analytic_scale * tau_se
        empirical_mobility = measured_mobility.mean()
        empirical_scale = empirical_mobility / (2.0 * d)

        summary_rows.append({
            "move": "SM",
            "d": d,
            "L": population,
            "centered_n": population - 1,
            "centered_q_c": d / (population - 1),
            "centered_k": (population - 1) - d,
            "delta_L": delta,
            "delta_frac": (population - d) / population,
            "q": d / population,
            "rho_sqrt_d_times_alpha_minus_1": rho,
            "stretch_alpha": alpha,
            "nsweeps": nsweeps,
            "nrep": nrep,
            "mean_acceptance": mean_acceptance,
            "acceptance_se": acceptance_se,
            "acceptance_infinity": analytic_acceptance,
            "mean_accepted_u2_per_attempt": mean_accepted_u2,
            "mobility_infinity": analytic_mobility,
            "mobility_measured_half_jump_norm2": empirical_mobility,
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
            "tau_SM_over_d_FK": 2.0 * theta_fk / analytic_mobility,
            "tau_SM_over_d_simulation": tau / d,
            "Theta_from_asymptotic_clock": theta,
            "Theta_from_asymptotic_clock_se": theta_se,
            "ratio_asymptotic_clock_to_FK": theta / theta_fk,
            "Theta_from_measured_mobility": empirical_scale * tau,
            "Theta_from_measured_mobility_se": empirical_scale * tau_se,
            "ratio_measured_mobility_to_FK": empirical_scale * tau / theta_fk,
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
    for subset_name, subset_rows in (
        ("all", summary_rows),
        ("delta_L_ge_1", [r for r in summary_rows if r["delta_L"] >= 1.0]),
    ):
        ratios = np.array([
            r["ratio_asymptotic_clock_to_FK"] for r in subset_rows
        ])
        errors = np.array([
            r["Theta_from_asymptotic_clock_se"] / r["Theta_FK_one_sided"]
            for r in subset_rows
        ])
        weights = 1.0 / errors**2
        fitted = np.sum(weights * ratios) / np.sum(weights)
        collapse_rows.append({
            "subset": subset_name,
            "npoints": len(ratios),
            "weighted_mean_simulation_over_FK": fitted,
            "weighted_mean_se": 1.0 / math.sqrt(np.sum(weights)),
            "chi_square_to_parameter_free_unity": np.sum(
                ((ratios - 1) / errors)**2
            ),
            "dof_parameter_free": len(ratios),
            "chi_square_about_fitted_ratio": np.sum(
                ((ratios - fitted) / errors)**2
            ),
            "dof_fitted_ratio": len(ratios) - 1,
        })
    write_rows(args.output_dir / "collapse_summary.csv", collapse_rows)
    with (args.output_dir / "normalization.txt").open("w") as stream:
        stream.write("move=Goodman-Weare stretch move, sequential in-place updates\n")
        stream.write("stretch_scaling=alpha_d=1+rho/sqrt(d)\n")
        stream.write("observable=one coordinate of the population average\n")
        stream.write("target_mean=exact zero; no empirical mean subtraction\n")
        stream.write("exact_variance=1/L\n")
        stream.write("one recorded step=one ordered sequential population sweep\n")
        stream.write("iat_simulation=1+2*sum_{lag=1}^M R(lag)\n")
        stream.write(f"window_rule=M>={args.window_factor}*tau(M)\n")
        stream.write("Theta_FK=<1,Hhat^-1 1>, one-sided continuous-time\n")
        stream.write("mobility=m(rho)=E[u^2*accept(u)], u=sqrt(d)*(z-1)\n")
        stream.write("gamma_SM^2=m(rho)/d\n")
        stream.write("asymptotic_rescaling=Theta_hat=tau*m(rho)/(2d)\n")

    for row in summary_rows:
        print(
            f"delta_L={row['delta_L']:g} L={row['L']} "
            f"accept={row['mean_acceptance']:.4f} "
            f"tau={row['iat_sweeps']:.4f}+/-{row['iat_sweeps_se']:.4f} "
            f"Theta={row['Theta_from_asymptotic_clock']:.5f} "
            f"FK={row['Theta_FK_one_sided']:.5f} "
            f"ratio={row['ratio_asymptotic_clock_to_FK']:.4f}"
        )


if __name__ == "__main__":
    main()
