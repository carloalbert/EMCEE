#!/usr/bin/env python3
"""Trace the smallest adaptive mobility eigenvalue from adaptation time zero."""

from __future__ import annotations

import argparse
import csv
import math
import os
from pathlib import Path

import numpy as np

from adaptive_ou import (
    empirical_mobility,
    euler_ou_step,
    nearest_step_count,
    ordered_history,
)


def finite_condition_number(min_eig: float, max_eig: float) -> float:
    if min_eig <= 0.0:
        return float("inf")
    return max_eig / min_eig


def write_csv(path: Path, rows: list[dict[str, float]]) -> None:
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)


def svg_polyline(points: list[tuple[float, float]], color: str) -> str:
    encoded = " ".join(f"{x:.2f},{y:.2f}" for x, y in points)
    return (
        f'<polyline points="{encoded}" fill="none" stroke="{color}" '
        'stroke-width="1.8" stroke-linejoin="round" stroke-linecap="round" />'
    )


def make_svg_plot(
    rows: list[dict[str, float]],
    output_path: Path,
    *,
    title: str,
    max_points: int = 2500,
) -> None:
    width, height = 1000, 620
    left, right, top, bottom = 90, 35, 55, 85
    plot_w = width - left - right
    plot_h = height - top - bottom

    if len(rows) > max_points:
        stride = math.ceil(len(rows) / max_points)
        plot_rows = rows[::stride]
        if plot_rows[-1] is not rows[-1]:
            plot_rows.append(rows[-1])
    else:
        plot_rows = rows

    times = np.asarray([row["adapt_time"] for row in plot_rows])
    min_eigs = np.asarray([row["mobility_min_eig"] for row in plot_rows])
    max_eigs = np.asarray([row["mobility_max_eig"] for row in plot_rows])
    raw_min = np.asarray([row["mobility_raw_min_eig"] for row in plot_rows])

    positive_values = min_eigs[min_eigs > 0.0]
    floor = max(1e-18, float(np.min(positive_values)) / 10.0) if positive_values.size else 1e-18
    y_values = np.maximum(min_eigs, floor)
    y_raw = np.maximum(raw_min, floor)
    y_max = max(float(np.max(max_eigs)), 1.0)
    y_min_log = math.floor(math.log10(floor))
    y_max_log = math.ceil(math.log10(y_max))

    x0, x1 = float(times[0]), float(times[-1])
    if x1 <= x0:
        x1 = x0 + 1.0

    def sx(t: float) -> float:
        return left + (t - x0) / (x1 - x0) * plot_w

    def sy(value: float) -> float:
        log_value = math.log10(max(value, floor))
        return top + (y_max_log - log_value) / (y_max_log - y_min_log) * plot_h

    min_points = [(sx(float(t)), sy(float(v))) for t, v in zip(times, y_values)]
    raw_points = [(sx(float(t)), sy(float(v))) for t, v in zip(times, y_raw)]

    x_ticks = np.linspace(x0, x1, 6)
    y_ticks = [10.0**k for k in range(y_min_log, y_max_log + 1)]

    parts = [
        '<svg xmlns="http://www.w3.org/2000/svg" '
        f'width="{width}" height="{height}" viewBox="0 0 {width} {height}">',
        '<rect width="100%" height="100%" fill="#ffffff" />',
        f'<text x="{left}" y="30" font-family="Arial, sans-serif" '
        f'font-size="20" font-weight="700">{title}</text>',
        f'<line x1="{left}" y1="{height-bottom}" x2="{width-right}" '
        f'y2="{height-bottom}" stroke="#222" stroke-width="1" />',
        f'<line x1="{left}" y1="{top}" x2="{left}" y2="{height-bottom}" '
        'stroke="#222" stroke-width="1" />',
    ]

    for tick in x_ticks:
        x = sx(float(tick))
        parts.extend(
            [
                f'<line x1="{x:.2f}" y1="{height-bottom}" x2="{x:.2f}" '
                f'y2="{height-bottom+6}" stroke="#222" />',
                f'<text x="{x:.2f}" y="{height-bottom+25}" '
                'font-family="Arial, sans-serif" font-size="12" '
                f'text-anchor="middle">{tick:.0f}</text>',
            ]
        )

    for tick in y_ticks:
        y = sy(tick)
        exponent = int(round(math.log10(tick)))
        parts.extend(
            [
                f'<line x1="{left-6}" y1="{y:.2f}" x2="{width-right}" '
                f'y2="{y:.2f}" stroke="#e5e5e5" />',
                f'<text x="{left-12}" y="{y+4:.2f}" '
                'font-family="Arial, sans-serif" font-size="12" '
                f'text-anchor="end">1e{exponent}</text>',
            ]
        )

    parts.extend(
        [
            svg_polyline(raw_points, "#9ca3af"),
            svg_polyline(min_points, "#0f766e"),
            f'<text x="{left + plot_w / 2:.2f}" y="{height-28}" '
            'font-family="Arial, sans-serif" font-size="14" '
            'text-anchor="middle">adaptation time</text>',
            f'<text x="22" y="{top + plot_h / 2:.2f}" '
            'font-family="Arial, sans-serif" font-size="14" '
            'text-anchor="middle" transform="rotate(-90 22 '
            f'{top + plot_h / 2:.2f})">lowest eigenvalue, log scale</text>',
            f'<rect x="{width-320}" y="{top+8}" width="275" height="56" '
            'fill="#ffffff" stroke="#d4d4d4" />',
            f'<line x1="{width-300}" y1="{top+28}" x2="{width-250}" '
            'y2="{top+28}" stroke="#0f766e" stroke-width="2" />',
            f'<text x="{width-240}" y="{top+32}" font-family="Arial, sans-serif" '
            'font-size="13">mobility min eigenvalue</text>',
            f'<line x1="{width-300}" y1="{top+50}" x2="{width-250}" '
            'y2="{top+50}" stroke="#9ca3af" stroke-width="2" />',
            f'<text x="{width-240}" y="{top+54}" font-family="Arial, sans-serif" '
            'font-size="13">raw min eigenvalue, floored for log</text>',
            '</svg>',
        ]
    )
    output_path.write_text("\n".join(parts))


def trace_min_eigenvalue(args: argparse.Namespace) -> list[dict[str, float]]:
    rng = np.random.default_rng(args.seed)
    dim = args.dim
    window_steps = nearest_step_count(args.T, args.dt, minimum=2)
    thermalize_steps = nearest_step_count(args.thermalize_time, args.dt, minimum=0)
    total_steps = nearest_step_count(args.total_time, args.dt)
    adapt_every_steps = nearest_step_count(args.adapt_every_time, args.dt)

    x = rng.normal(size=dim)
    K = np.eye(dim)
    sqrt_K = np.eye(dim)
    history = np.empty((window_steps, dim), dtype=float)
    history_count = 0
    history_pos = 0

    for _ in range(thermalize_steps):
        x = euler_ou_step(x, K, sqrt_K, args.dt, rng)
        history[history_pos] = x
        history_pos = (history_pos + 1) % window_steps
        history_count = min(history_count + 1, window_steps)

    rows: list[dict[str, float]] = []

    def adapt_and_record(adapt_time: float, step: int) -> None:
        nonlocal K, sqrt_K
        K, sqrt_K, stats = empirical_mobility(
            ordered_history(history, history_count, history_pos),
            ridge=args.ridge,
            shrinkage=args.shrinkage,
            determinant_floor=args.determinant_floor,
            min_eig=args.min_eig,
            max_eig=args.max_eig,
            normalize_trace=args.normalize_trace,
        )
        rows.append(
            {
                "adapt_time": float(adapt_time),
                "step": float(step),
                "mobility_min_eig": stats["mobility_min_eig"],
                "mobility_raw_min_eig": stats["mobility_raw_min_eig"],
                "mobility_max_eig": stats["mobility_max_eig"],
                "mobility_trace": stats["mobility_trace"],
                "mobility_rank": stats["mobility_rank"],
                "mobility_det_regularization": stats["mobility_det_regularization"],
                "mobility_geomean_eig": stats["mobility_geomean_eig"],
                "mobility_cond": finite_condition_number(
                    stats["mobility_min_eig"], stats["mobility_max_eig"]
                ),
            }
        )

    if history_count >= 2:
        adapt_and_record(0.0, 0)

    for step in range(total_steps):
        x = euler_ou_step(x, K, sqrt_K, args.dt, rng)
        history[history_pos] = x
        history_pos = (history_pos + 1) % window_steps
        history_count = min(history_count + 1, window_steps)

        if (step + 1) % adapt_every_steps == 0:
            adapt_and_record((step + 1) * args.dt, step + 1)

    return rows


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Trace the lowest eigenvalue of adaptive K over time."
    )
    parser.add_argument("--dim", type=int, default=16)
    parser.add_argument("--dt", type=float, default=0.0025)
    parser.add_argument("--T", type=float, default=32.0)
    parser.add_argument("--thermalize-time", type=float, default=256.0)
    parser.add_argument("--total-time", type=float, default=5000.0)
    parser.add_argument("--adapt-every-time", type=float, default=1.0)
    parser.add_argument("--ridge", type=float, default=0.0)
    parser.add_argument("--shrinkage", type=float, default=0.0)
    parser.add_argument("--determinant-floor", type=float, default=None)
    parser.add_argument("--min-eig", type=float, default=None)
    parser.add_argument("--max-eig", type=float, default=None)
    parser.add_argument("--normalize-trace", action="store_true")
    parser.add_argument("--seed", type=int, default=1234)
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=Path("outputs/adaptive_ou/runs/eigenvalue_trace"),
    )
    parser.add_argument(
        "--trace-dir", type=Path,
        help="Raw CSV destination; default is simulation_data/adaptive_ou/runs/<output-dir name>.",
    )
    args = parser.parse_args()

    args.output_dir.mkdir(parents=True, exist_ok=True)
    rows = trace_min_eigenvalue(args)
    data_root = Path(os.environ.get(
        "EMCEE_SIMULATION_DATA", Path(__file__).resolve().parents[1] / "simulation_data"
    ))
    trace_dir = args.trace_dir or data_root / "adaptive_ou/runs" / args.output_dir.name
    trace_dir.mkdir(parents=True, exist_ok=True)
    csv_path = trace_dir / "min_eigenvalue_trace.csv"
    svg_path = args.output_dir / "min_eigenvalue_trace.svg"
    write_csv(csv_path, rows)
    make_svg_plot(
        rows,
        svg_path,
        title=(
            f"Lowest eigenvalue of K, T={args.T:g}, "
            f"dt={args.dt:g}, dim={args.dim}"
        ),
    )
    print(f"wrote {csv_path}")
    print(f"wrote {svg_path}")
    print(
        "initial min eig={:.6g}, final min eig={:.6g}, final cond={:.6g}".format(
            rows[0]["mobility_min_eig"],
            rows[-1]["mobility_min_eig"],
            rows[-1]["mobility_cond"],
        )
    )


if __name__ == "__main__":
    main()
