# Figure 2 digitization and continuum-curve comparison

## Extraction

Figure 2 on page 7 of `Dreambusta_part_I-2.pdf` was digitized from the PDF's
vector paths, not from raster pixels. The marker centers, colors, and shapes are
therefore recovered in the original plot coordinate system. The axes were read
from their vector paths and transformed using

- `delta_draft = L/d - 1`, logarithmic from 0.01 to 50;
- rescaled IAT, linear from 1.65 to 2.65.

The output contains 126 points: 58 DE and 68 SM. Marker shapes identify the
dimensions exactly as stated in the legend.

## Test of the continuum shape

The primary theoretical test permits one sampler-dependent clock factor,

`rescaled_tau = A_s * Theta(delta_draft)`.

| move | fitted A | RMSE | R² | maximum absolute residual |
|---|---:|---:|---:|---:|
| DE | 1.56861 | 0.19299 | 0.0763 | 0.70665 |
| SM | 1.50819 | 0.24843 | 0.1684 | 0.82418 |

This is a poor fit. The ratio `data/Theta` rises systematically from roughly
1.2 near the smallest plotted gaps to roughly 1.7 at large gaps. The discrepancy
is therefore a shape discrepancy, not a sampler clock discrepancy.

For diagnosis only, allowing an additive intercept gives

`rescaled_tau = b_s + A_s * Theta(delta_draft)`.

| move | intercept b | slope A | RMSE | R² |
|---|---:|---:|---:|---:|
| DE | 0.96669 | 0.80833 | 0.04931 | 0.9397 |
| SM | 0.95007 | 0.80396 | 0.07346 | 0.9273 |

The near-identical affine coefficients for DE and SM are striking, but an
additive term of about 0.95 is not part of the proposed clock-only asymptotic
formula. It may indicate a convention/baseline term, finite-dimensional effects,
or that the continuum closure overestimates the hard-edge enhancement. Raw data
at larger dimensions are needed to distinguish these possibilities.

## Small-gap fit in the plotted data

Using all digitized points with `delta_draft < 0.3`:

| model | coefficients | RSS | R² |
|---|---|---:|---:|
| `A + B log(1/delta)` | A=2.08005, B=0.15457 | 0.03144 | 0.7244 |
| `C delta^(-p)` | C=2.10092, p=0.063995 | 0.03115 | 0.7270 |

The digitized power exponent reproduces the caption's quoted value (about
0.067), validating the extraction. Over this short range, the log and shallow
power fits are statistically indistinguishable: their RSS differs by less than
1%. The figure alone therefore cannot decide between them.

## Files

- `fig2_digitized.csv`: all recovered points plus continuum values and residuals.
- `fig2_fit_summary.csv`: factor-only and affine fit statistics.
- `fig2_small_delta_fit.csv`: empirical log-versus-power comparison.
- `fig2_digitized_theta_fit.png`: primary one-factor theory comparison.
- `fig2_shape_diagnostics.png`: data/Theta and residual trends.
- `fig2_small_delta_log_vs_power.png`: small-gap empirical comparison.

