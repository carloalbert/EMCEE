#!/usr/bin/env python3
"""Digitize vector markers from Fig. 2 and compare them with Theta(q)."""

from pathlib import Path
import csv
import math
import re
import xml.etree.ElementTree as ET

import numpy as np
try:
    import matplotlib.pyplot as plt
    HAVE_MATPLOTLIB = True
except ModuleNotFoundError:
    HAVE_MATPLOTLIB = False

ROOT = Path(__file__).resolve().parents[1]
SVG = ROOT / "work/fig2_vector/page7.svg"
CURVE = ROOT / "outputs/universal_curve.csv"
OUT = ROOT / "outputs"

# Exact axes read from the vector paths in the PDF.
X_LEFT = 0.3819 * 89.995336 + 0.955
X_RIGHT = 0.3819 * 629.996809 + 0.955
Y_TOP = 0.3819 * 52.504746 + 0.8
Y_BOTTOM = 0.3819 * 472.495663 + 0.8
XMIN, XMAX = 0.01, 50.0
YMIN, YMAX = 1.65, 2.65

COLORS = {
    "77.645874": "SM",
    "18.431091": "DE",
}
DIMENSIONS = {
    "SM": {"circle": 100, "square": 50, "triangle": 30, "diamond": 20},
    "DE": {"circle": 100, "square": 50, "diamond": 20, "triangle": 10},
}


def shape_of(path_d):
    if " C " in path_d:
        return "circle"
    nline = path_d.count(" L ")
    if nline == 2:
        return "triangle"
    nums = np.array([float(x) for x in re.findall(r"-?\d+(?:\.\d+)?", path_d)])
    xs = nums[0::2]
    # Axis-aligned square starts at a corner; diamond starts at top midpoint.
    return "diamond" if abs(xs[0] - (xs.min() + xs.max()) / 2) < 0.2 else "square"


def digitize():
    text = SVG.read_text()
    rows = []
    for color, move in COLORS.items():
        paths = re.findall(
            r'<path[^>]*fill="rgb\(' + re.escape(color) + r'%[^>]* d="([^"]+)"[^>]*/>',
            text,
        )
        for d in paths:
            nums = np.array([float(x) for x in re.findall(r"-?\d+(?:\.\d+)?", d)])
            xs, ys = nums[0::2], nums[1::2]
            px, py = (xs.min() + xs.max()) / 2, (ys.min() + ys.max()) / 2
            # Excludes the four legend markers of each color outside the axes.
            if not (X_LEFT < px < X_RIGHT and Y_TOP < py < Y_BOTTOM):
                continue
            shape = shape_of(d)
            log_delta = math.log10(XMIN) + (px - X_LEFT) / (X_RIGHT - X_LEFT) * (
                math.log10(XMAX) - math.log10(XMIN)
            )
            delta = 10**log_delta
            y = YMIN + (Y_BOTTOM - py) / (Y_BOTTOM - Y_TOP) * (YMAX - YMIN)
            rows.append(
                dict(
                    move=move,
                    dimension=DIMENSIONS[move][shape],
                    marker=shape,
                    svg_x=px,
                    svg_y=py,
                    delta_draft=delta,
                    delta_frac=delta / (1 + delta),
                    q=1 / (1 + delta),
                    rescaled_tau=y,
                )
            )
    return sorted(rows, key=lambda r: (r["move"], r["dimension"], r["delta_draft"]))


def read_curve():
    a = np.genfromtxt(CURVE, delimiter=",", names=True)
    order = np.argsort(a["delta_draft"])
    return a["delta_draft"][order], a["Theta"][order]


def interp_log(x, gx, gy):
    return np.interp(np.log(x), np.log(gx), gy)


def fit_factor(theta, y):
    a = float(theta @ y / (theta @ theta))
    pred = a * theta
    return a, pred


def metrics(y, pred, npar):
    resid = y - pred
    rss = float(resid @ resid)
    rmse = math.sqrt(rss / len(y))
    r2 = 1 - rss / float(((y - y.mean()) ** 2).sum())
    aic = len(y) * math.log(rss / len(y)) + 2 * npar
    return dict(n=len(y), rss=rss, rmse=rmse, r2=r2, aic=aic, max_abs=float(abs(resid).max()))


def main():
    rows = digitize()
    gx, gy = read_curve()
    x = np.array([r["delta_draft"] for r in rows])
    y = np.array([r["rescaled_tau"] for r in rows])
    moves = np.array([r["move"] for r in rows])
    theta = interp_log(x, gx, gy)
    for r, th in zip(rows, theta):
        r["Theta"] = th

    summaries = []
    pred_factor = np.zeros_like(y)
    pred_affine = np.zeros_like(y)
    for move in ("DE", "SM"):
        mask = moves == move
        fac, pred = fit_factor(theta[mask], y[mask])
        pred_factor[mask] = pred
        X = np.column_stack([np.ones(mask.sum()), theta[mask]])
        coef = np.linalg.lstsq(X, y[mask], rcond=None)[0]
        pred_affine[mask] = X @ coef
        summaries.append({"model": "factor", "move": move, "intercept": 0.0, "scale": fac, **metrics(y[mask], pred, 1)})
        summaries.append({"model": "affine", "move": move, "intercept": coef[0], "scale": coef[1], **metrics(y[mask], X @ coef, 2)})

    for r, pf, pa in zip(rows, pred_factor, pred_affine):
        r["prediction_factor"] = pf
        r["residual_factor"] = r["rescaled_tau"] - pf
        r["prediction_affine"] = pa
        r["residual_affine"] = r["rescaled_tau"] - pa

    with (OUT / "fig2_digitized.csv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader(); w.writerows(rows)
    with (OUT / "fig2_fit_summary.csv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(summaries[0]))
        w.writeheader(); w.writerows(summaries)

    # Small-delta empirical fits, matching the manuscript's delta < 0.3 domain.
    small = x < 0.3
    xs, ys = x[small], y[small]
    Xlog = np.column_stack([np.ones(len(xs)), np.log(1 / xs)])
    blog = np.linalg.lstsq(Xlog, ys, rcond=None)[0]
    plog = Xlog @ blog
    Xpow = np.column_stack([np.ones(len(xs)), np.log(xs)])
    bp = np.linalg.lstsq(Xpow, np.log(ys), rcond=None)[0]
    ppow = np.exp(Xpow @ bp)
    small_summary = [
        {"model": "A+B*log(1/delta)", "A_or_C": blog[0], "B_or_exponent": blog[1], **metrics(ys, plog, 2)},
        {"model": "C*delta^(-p)", "A_or_C": math.exp(bp[0]), "B_or_exponent": -bp[1], **metrics(ys, ppow, 2)},
    ]
    with (OUT / "fig2_small_delta_fit.csv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(small_summary[0])); w.writeheader(); w.writerows(small_summary)

    print(f"digitized {len(rows)} points: DE={(moves=='DE').sum()}, SM={(moves=='SM').sum()}")
    for s in summaries: print(s)
    for s in small_summary: print(s)
    if not HAVE_MATPLOTLIB:
        print("matplotlib unavailable; CSV outputs written (plots generated separately).")
        return

    colors = {"SM": "#c65a3a", "DE": "#2f806a"}
    markers = {"circle": "o", "square": "s", "triangle": "^", "diamond": "D"}
    fig, ax = plt.subplots(figsize=(7.1, 4.6), constrained_layout=True)
    for move in ("SM", "DE"):
        for dim in sorted(set(r["dimension"] for r in rows if r["move"] == move), reverse=True):
            idx = np.array([(r["move"] == move and r["dimension"] == dim) for r in rows])
            shape = next(r["marker"] for r in rows if r["move"] == move and r["dimension"] == dim)
            ax.scatter(x[idx], y[idx], s=28, marker=markers[shape], color=colors[move], alpha=.9, label=f"{move}, d={dim}")
        mask = moves == move
        fac = next(s["scale"] for s in summaries if s["move"] == move and s["model"] == "factor")
        ax.plot(gx, fac * gy, color=colors[move], lw=2.0, label=f"{move}: best factor × Θ")
    ax.set_xscale("log"); ax.set_xlim(.01, 50); ax.set_ylim(1.65, 2.68)
    ax.set_xlabel(r"$\delta_{\rm draft}=L/d-1$"); ax.set_ylabel(r"rescaled $\tau$")
    ax.grid(alpha=.22); ax.legend(ncol=2, fontsize=7.5, frameon=False)
    fig.savefig(OUT / "fig2_digitized_theta_fit.png", dpi=300)
    fig.savefig(OUT / "fig2_digitized_theta_fit.svg")
    plt.close(fig)

    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(7.0, 6.2), sharex=True, constrained_layout=True)
    for move in ("SM", "DE"):
        mask = moves == move
        ax1.scatter(x[mask], y[mask] / theta[mask], s=20, color=colors[move], label=move, alpha=.85)
        ax2.scatter(x[mask], y[mask] - pred_factor[mask], s=20, color=colors[move], label=move, alpha=.85)
    ax1.set_xscale("log"); ax1.set_ylabel(r"data / $\Theta$"); ax1.legend(frameon=False)
    ax2.axhline(0, color="black", lw=.8); ax2.set_ylabel("factor-fit residual"); ax2.set_xlabel(r"$\delta_{\rm draft}$")
    for ax in (ax1, ax2): ax.grid(alpha=.22)
    fig.savefig(OUT / "fig2_shape_diagnostics.png", dpi=300)
    fig.savefig(OUT / "fig2_shape_diagnostics.svg")
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(6.4, 4.2), constrained_layout=True)
    ax.scatter(xs, ys, s=26, c=[colors[m] for m in moves[small]], alpha=.85, label="digitized Fig. 2")
    xx = np.geomspace(xs.min()*.9, .3, 300)
    ax.plot(xx, blog[0] + blog[1]*np.log(1/xx), color="#222222", lw=2, label="log fit")
    ax.plot(xx, math.exp(bp[0])*xx**bp[1], color="#777777", lw=2, ls="--", label=f"power fit, p={-bp[1]:.3f}")
    ax.set_xscale("log"); ax.set_xlabel(r"$\delta_{\rm draft}$"); ax.set_ylabel(r"rescaled $\tau$")
    ax.grid(alpha=.22); ax.legend(frameon=False)
    fig.savefig(OUT / "fig2_small_delta_log_vs_power.png", dpi=300)
    fig.savefig(OUT / "fig2_small_delta_log_vs_power.svg")
    plt.close(fig)

if __name__ == "__main__":
    main()
