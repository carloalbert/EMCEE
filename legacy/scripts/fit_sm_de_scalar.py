#!/usr/bin/env python3

"""Fit one scalar multiplier that collapses scaled-SM IATs onto direct DE."""

import argparse
import csv
import math
from pathlib import Path


def read_rows(path):
    with path.open() as stream:
        return {float(row["delta_L"]): row for row in csv.DictReader(stream)}


def write_rows(path, rows):
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)


def theta(row):
    return float(row["Theta_from_asymptotic_clock"])


def theta_se(row):
    return float(row["Theta_from_asymptotic_clock_se"])


def fit_ratio(rows):
    weights = [1.0 / row["ratio_se"] ** 2 for row in rows]
    amplitude = sum(
        weight * row["ratio"] for weight, row in zip(weights, rows)
    ) / sum(weights)
    amplitude_se = 1.0 / math.sqrt(sum(weights))
    multiplier = 1.0 / amplitude
    multiplier_se = amplitude_se / amplitude**2
    return {
        "npoints": len(rows),
        "amplitude_SM_over_DE": amplitude,
        "amplitude_se": amplitude_se,
        "multiplier_DE_over_SM": multiplier,
        "multiplier_se": multiplier_se,
        "chi_square_about_fitted_amplitude": sum(
            ((row["ratio"] - amplitude) / row["ratio_se"]) ** 2
            for row in rows
        ),
        "dof_fitted_amplitude": len(rows) - 1,
        "chi_square_for_exact_amplitude_2": sum(
            ((row["ratio"] - 2.0) / row["ratio_se"]) ** 2
            for row in rows
        ),
        "dof_exact_amplitude_2": len(rows),
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--de-d10", type=Path, required=True)
    parser.add_argument("--de-d30", type=Path, required=True)
    parser.add_argument("--sm-d10", type=Path, required=True)
    parser.add_argument("--sm-d30", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    args = parser.parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)

    datasets = {
        ("DE", 10): read_rows(args.de_d10),
        ("DE", 30): read_rows(args.de_d30),
        ("SM", 10): read_rows(args.sm_d10),
        ("SM", 30): read_rows(args.sm_d30),
    }
    matched = []
    for d in (10, 30):
        deltas = sorted(
            set(datasets[("DE", d)]) & set(datasets[("SM", d)])
        )
        for delta in deltas:
            de = datasets[("DE", d)][delta]
            sm = datasets[("SM", d)][delta]
            ratio = theta(sm) / theta(de)
            ratio_se = ratio * math.sqrt(
                (theta_se(sm) / theta(sm)) ** 2
                + (theta_se(de) / theta(de)) ** 2
            )
            matched.append({
                "d": d,
                "delta_L": delta,
                "ratio": ratio,
                "ratio_se": ratio_se,
            })

    global_fit = fit_ratio(matched)
    fit_rows = []
    for subset, rows in (
        ("all_matched", matched),
        ("d10", [row for row in matched if row["d"] == 10]),
        ("d30", [row for row in matched if row["d"] == 30]),
    ):
        fit_rows.append({"subset": subset, **fit_ratio(rows)})
    write_rows(args.output_dir / "fit_summary.csv", fit_rows)

    multiplier = global_fit["multiplier_DE_over_SM"]
    multiplier_se = global_fit["multiplier_se"]
    comparison = []
    for d in (10, 30):
        de_rows = datasets[("DE", d)]
        for delta, sm in sorted(datasets[("SM", d)].items()):
            de = de_rows.get(delta)
            sm_value = theta(sm)
            sm_error = theta_se(sm)
            scaled = multiplier * sm_value
            scaled_stat_se = multiplier * sm_error
            scaled_total_se = math.hypot(
                scaled_stat_se, multiplier_se * sm_value
            )
            de_value = theta(de) if de is not None else math.nan
            de_error = theta_se(de) if de is not None else math.nan
            residual_z = (
                (scaled - de_value)
                / math.hypot(scaled_stat_se, de_error)
                if de is not None else math.nan
            )
            theta_fk = float(sm["Theta_FK_one_sided"])
            comparison.append({
                "d": d,
                "L": int(sm["L"]),
                "centered_n": int(sm["centered_n"]),
                "centered_k": int(sm["centered_k"]),
                "delta_L": delta,
                "delta_frac": float(sm["delta_frac"]),
                "q": float(sm["q"]),
                "Theta_FK_one_sided": theta_fk,
                "Theta_DE": de_value,
                "Theta_DE_se": de_error,
                "Theta_SM": sm_value,
                "Theta_SM_se": sm_error,
                "SM_over_DE": sm_value / de_value if de is not None else math.nan,
                "SM_over_DE_se": next(
                    (row["ratio_se"] for row in matched
                     if row["d"] == d and row["delta_L"] == delta),
                    math.nan,
                ),
                "global_SM_multiplier": multiplier,
                "global_SM_multiplier_se": multiplier_se,
                "scaled_Theta_SM": scaled,
                "scaled_Theta_SM_stat_se": scaled_stat_se,
                "scaled_Theta_SM_total_marginal_se": scaled_total_se,
                "scaled_SM_over_DE": scaled / de_value if de is not None else math.nan,
                "scaled_SM_over_FK": scaled / theta_fk,
                "DE_over_FK": de_value / theta_fk if de is not None else math.nan,
                "scaled_SM_minus_DE_z": residual_z,
            })
    write_rows(args.output_dir / "comparison.csv", comparison)

    print(
        f"SM/DE amplitude={global_fit['amplitude_SM_over_DE']:.6f}"
        f"+/-{global_fit['amplitude_se']:.6f}; "
        f"SM multiplier={multiplier:.6f}+/-{multiplier_se:.6f}; "
        f"chi2={global_fit['chi_square_about_fitted_amplitude']:.3f}/"
        f"{global_fit['dof_fitted_amplitude']}"
    )
    print(
        "exact factor two: "
        f"chi2={global_fit['chi_square_for_exact_amplitude_2']:.3f}/"
        f"{global_fit['dof_exact_amplitude_2']}"
    )


if __name__ == "__main__":
    main()
