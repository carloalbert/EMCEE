#!/usr/bin/env python3

"""Plot direct SM IAT tuning scans against the large-d mobility prediction."""

import argparse
import csv
import math
from pathlib import Path

import numpy as np
from PIL import Image, ImageDraw, ImageFont


def read_summary(path):
    with path.open() as stream:
        rows = list(csv.DictReader(stream))
    get = lambda name: np.array([float(row[name]) for row in rows])
    return {
        "rho": get("rho"),
        "tau": get("iat_window_8"),
        "se": get("iat_window_8_group_se"),
        "acceptance": get("acceptance"),
    }


def sm_acceptance(rho):
    b = math.sqrt(3.0 / 8.0)
    return np.array([
        math.erfc(b * x)
        - math.expm1(-(b * x) ** 2) / (b * x * math.sqrt(math.pi))
        for x in rho
    ])


def sm_mobility(rho):
    b = math.sqrt(3.0 / 8.0)
    values = []
    for value in rho:
        x = b * value
        y = x * x
        tail = 1.0 - (1.0 + y) * math.exp(-y)
        values.append(
            value * value * math.erfc(x) / 3.0
            + tail / (3.0 * b**3 * math.sqrt(math.pi) * value)
        )
    return np.array(values)


def quadratic_optimum(data, lower, upper):
    mask = (data["rho"] >= lower) & (data["rho"] <= upper)
    x, y, se = data["rho"][mask], data["tau"][mask], data["se"][mask]
    design = np.column_stack((np.ones(len(x)), x, x * x))
    weight = np.diag(1.0 / np.square(se))
    coef = np.linalg.solve(design.T @ weight @ design, design.T @ weight @ y)
    rho = -coef[1] / (2.0 * coef[2])
    tau = coef[0] + coef[1] * rho + coef[2] * rho * rho
    return rho, tau, coef


def font(size, bold=False):
    name = "Arial Bold.ttf" if bold else "Arial.ttf"
    return ImageFont.truetype(f"/System/Library/Fonts/Supplemental/{name}", size)


def draw_panel(draw, box, xlim, ylim, xlabel, ylabel, title):
    left, top, right, bottom = box
    draw.rectangle(box, fill="#ffffff", outline="#cbd5e1", width=2)
    for value in np.linspace(xlim[0], xlim[1], 6):
        x = left + (value - xlim[0]) / (xlim[1] - xlim[0]) * (right - left)
        draw.line((x, top, x, bottom), fill="#e5e7eb", width=1)
        draw.text((x, bottom + 10), f"{value:.1f}", fill="#334155",
                  font=font(19), anchor="ma")
    for value in np.linspace(ylim[0], ylim[1], 6):
        y = bottom - (value - ylim[0]) / (ylim[1] - ylim[0]) * (bottom - top)
        draw.line((left, y, right, y), fill="#e5e7eb", width=1)
        draw.text((left - 12, y), f"{value:.2f}", fill="#334155",
                  font=font(19), anchor="rm")
    draw.text(((left + right) / 2, bottom + 48), xlabel, fill="#0f172a",
              font=font(23), anchor="ma")
    draw.text((left + 12, top + 12), ylabel, fill="#475569",
              font=font(18), anchor="la")
    draw.text(((left + right) / 2, top - 35), title, fill="#0f172a",
              font=font(27, True), anchor="ma")

    def transform(xs, ys):
        xs = np.asarray(xs)
        ys = np.asarray(ys)
        xp = left + (xs - xlim[0]) / (xlim[1] - xlim[0]) * (right - left)
        yp = bottom - (ys - ylim[0]) / (ylim[1] - ylim[0]) * (bottom - top)
        return xp, yp

    return transform


def dashed_line(draw, points, fill, width=3, dash=10):
    for index in range(len(points) - 1):
        if index % 2 == 0:
            draw.line((points[index], points[index + 1]), fill=fill, width=width)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--d10", type=Path, required=True)
    parser.add_argument("--d30", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.output.parent.mkdir(parents=True, exist_ok=True)

    d10, d30 = read_summary(args.d10), read_summary(args.d30)
    opt10 = quadratic_optimum(d10, 2.6, 3.7)
    opt30 = quadratic_optimum(d30, 2.3, 2.75)
    rho_theory = 2.1363532557129705
    rho_grid = np.linspace(1.4, 4.0, 500)
    m_grid = sm_mobility(rho_grid)
    relative_theory = m_grid.max() / m_grid

    image = Image.new("RGB", (1800, 760), "#f8fafc")
    draw = ImageDraw.Draw(image)
    draw.text((900, 30), "Stretch-move tuning away from the hard edge (delta_L = 1)",
              fill="#0f172a", font=font(32, True), anchor="ma")
    left_map = draw_panel(draw, (120, 120, 865, 650), (1.4, 4.0), (0.97, 1.32),
                          "scaled stretch range rho", "IAT / fitted minimum",
                          "Direct two-sided IAT")
    right_map = draw_panel(draw, (1010, 120, 1755, 650), (1.4, 4.0), (0.25, 0.62),
                           "scaled stretch range rho", "mean acceptance",
                           "Optimum acceptance is about 0.42")
    colors = {"d10": "#2563eb", "d30": "#dc2626"}
    for data, color, optimum, fit_bounds in (
        (d10, colors["d10"], opt10, (2.6, 3.7)),
        (d30, colors["d30"], opt30, (2.3, 2.75)),
    ):
        fit_x = np.linspace(fit_bounds[0], fit_bounds[1], 250)
        fit_y = optimum[2][0] + optimum[2][1] * fit_x + optimum[2][2] * fit_x**2
        xp, yp = left_map(fit_x, fit_y / optimum[1])
        draw.line(list(zip(xp, yp)), fill=color, width=4)
        x, y = left_map(data["rho"], data["tau"] / optimum[1])
        _, ylo = left_map(data["rho"], (data["tau"] - data["se"]) / optimum[1])
        _, yhi = left_map(data["rho"], (data["tau"] + data["se"]) / optimum[1])
        for px, py, lo, hi in zip(x, y, ylo, yhi):
            draw.line((px, lo, px, hi), fill=color, width=2)
            draw.ellipse((px - 6, py - 6, px + 6, py + 6), fill=color)
        x, y = right_map(data["rho"], data["acceptance"])
        draw.line(list(zip(x, y)), fill=color, width=4)
        for px, py in zip(x, y):
            draw.ellipse((px - 6, py - 6, px + 6, py + 6), fill=color)
    xp, yp = left_map(rho_grid, relative_theory)
    visible = (relative_theory >= 0.97) & (relative_theory <= 1.32)
    dashed_line(draw, list(zip(xp[visible], yp[visible])), "#111827", width=3)
    xline, _ = left_map([rho_theory], [1.0])
    draw.line((xline[0], 120, xline[0], 650), fill="#111827", width=2)
    xp, yp = right_map(rho_grid, sm_acceptance(rho_grid))
    dashed_line(draw, list(zip(xp, yp)), "#111827", width=3)
    _, yline = right_map([rho_theory], [0.4176685])
    draw.line((1010, yline[0], 1755, yline[0]), fill="#111827", width=2)

    legend = ((150, 145, colors["d10"], "d=10, L=20"),
              (150, 177, colors["d30"], "d=30, L=60"),
              (150, 209, "#111827", "large-d local mobility"))
    for x, y, color, label in legend:
        draw.line((x, y, x + 35, y), fill=color, width=4)
        draw.text((x + 45, y), label, fill="#0f172a", font=font(18), anchor="lm")
    image.save(args.output)
    print(f"d10 rho*={opt10[0]:.6f} tau*={opt10[1]:.3f}")
    print(f"d30 rho*={opt30[0]:.6f} tau*={opt30[1]:.3f}")


if __name__ == "__main__":
    main()
