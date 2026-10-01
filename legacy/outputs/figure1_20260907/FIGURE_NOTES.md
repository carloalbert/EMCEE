# Fig. 1: analytical curve and new DE/SM data

## Current local styling preview, 2026-09-09

The curve label now reads "Marchenko-Pastur approx.". DE uses a blue gradient
and SM an orange gradient, ordered light to dark for d=10,20,30,50,100. Filled
circles (DE) are retained. SM triangles are now filled and about 14% smaller
in linear marker size than the preceding preview, including in the legend.
That preview is preserved in `before_filled_triangles_20260909/`. The paired legend shows
both move colors for each dimension. The five shades interpolate evenly
between #8CBCE0 and #084594 for DE, and #F2B277 and #A63603 for SM.
Only rendering changed: SHA-256 checks confirm points.csv, analytical_curve.csv,
clock.json, and point_overrides.json are unchanged. The preceding PDF, PNG,
plotting script, and notes are retained in `before_gradient_20260909/`.
After user approval, the filled-triangle version replaced `figures/figure1.pdf`
on Overleaf on 2026-09-09. Compilation succeeded (build
`1a08567225e-f3fef3cff2b8b442`); the new legend, five dimensions, gradients, and
filled smaller triangles were visually verified on page 5. A rendered check
is saved as `overleaf_verified_20260909.png`. No LaTeX source was changed in
this upload. Historical local-only statements below describe earlier stages.

This experiment record accompanies the current mathematical account in the
root README. Figure files are `figure1.pdf` (vector) and `figure1.png` (rendered
from that PDF). The figure was inserted into Overleaf as `figures/figure1.pdf`.

## Design and estimators

- Gaussian target, independent product-Gaussian initialization, ordered
  sequential walker updates, one stored population-mean vector per sweep.
- DE: raw difference multiplier `2.38/sqrt(2d)`.
- SM: stretch bound `a=1+2.151/sqrt(d)`.
- For each move, d=10 uses l=0.2,0.3,0.5,1,2,5,10; d=30 uses
  l=0.1,0.2,0.3,0.5,1,2,5; d=100 uses l=0.05,0.1,0.2,0.3,0.5,1,2,5,10.
- Each point has 64 independent replicas, except the two replacement SM
  d=10,l=5,10 points, which have 128 replicas and 131072 sweeps each. For l<=0.3 use 65536 sweeps,
  otherwise 32768; double those lengths at d=100.
- Compute the ACF of each mean coordinate using the known mean zero and
  variance 1/L. Average coordinates within each replica, then replicas.
  Do not count d coordinates as d independent runs. FFT correlation is
  unbiased at each lag through division by the number of available pairs.
- Plot the two-sided discrete IAT `1+2 sum R(t)` with window W>=16*tau(W).
  Errors are one standard error of replica contributions at that common W.
  The factor-8 pilot summaries and factors 4,6,8,10,12,16,20 are retained.
- The wider window was selected to resolve the positive tail contribution
  at DE d=100,l=0.05, not to improve agreement with the analytical curve.
  That contribution between the factor-8 and factor-16 windows was
  18.52 +/- 4.19 sweeps (2.62% of the factor-8 IAT).
- Half-run checks use the same window when it fits within the retained
  half-run lag range; empty fields mean that check is unavailable, not passed.
  Finite-window precision does not prove convergence of an infinite-time tail.

## Normalization and interpretation

The ordinate is tau/(d*c_s). The curve is
G(l)=4*Theta(l)/(2.38^2*erfc(2.38/(2*sqrt(2))))=3.0172001914*Theta(l).
Thus c_DE=1. The curve uses q=d/L=1/(1+l) and the exact continuum hopping
factor 4q. It is computed by Cholesky solves at 1024 quadrature nodes;
512/1024/2048-node checks at 12 anchors give a maximum 1024-to-2048 relative
change of 0.098%, smaller than the simulation uncertainties.

The SM clock c_SM=4.5302894 +/- 0.0566579 is an inverse-variance average of
matched SM/DE IAT ratios at d=100,l=1,2. It is not calibrated at small l,
and no separate dimension-dependent or gap-dependent factors are fitted.
Its uncertainty is shared by all SM points and excluded from individual
statistical error bars. Calibration-point residuals are consequently correlated.
At the new tuning, lower-dimensional SM points do not collapse exactly under
this single clock. These discrepancies are retained rather than smoothed away.

Median relative standard errors are 0.93% (DE) and 1.86% (SM), with ranges
0.52--1.27% and 0.70--2.80%, respectively. Existing single-coordinate,
rho=1 SM results are preserved and not mixed into this campaign.

## Verification and provenance

- All 249 Julia assertions and 12 Python tests passed after the simulator
  addition. Tests include Gaussian stationary moments, population-mean
  normalization, mean tracking, trace precision, direct-vs-FFT covariance,
  and protection against treating duplicate coordinates as independent data.
- Recorded lag-zero ACFs range from 0.99486 to 1.00414; the maximum error
  in incremental mean tracking is 5.01e-14.
- Three Julia runs emitted a shutdown signal after their completed-run
  messages (SM d100 L110, DE d100 L120, DE d100 L130). The campaign received
  successful exit codes and every expected trace had its full byte count.
  Independent reruns of replica 1 for each affected case reproduced the
  stored traces byte-for-byte; `scripts/verify_figure1_replays.jl` records
  the reproducible check. No signal was observed in those replay checks.
- Raw data, configuration, seeds, diagnostics, and replica ACF caches are
  retained under `simulation_data/figure1_20260907/`. `raw_manifest.json`
  inventories this campaign separately from the original transfer manifest.
- The original 42-point payload comprised 2994 files (44,760,961,162 bytes), including
  the retained benchmark. All 350 scientific files in the original
  preservation baseline verified byte-for-byte. The unfiltered legacy audit
  stops on a missing `outputs/.DS_Store` macOS metadata file; its original
  baseline entry remains unchanged, and no scientific result was missing.
- The original transfer ZIP does not include these new runs. Git tracks
  figure summaries and code; raw trajectories remain local-only.

## Suggested Overleaf insertion

Upload figure1.pdf to figures/figure1.pdf and fill the existing empty
includegraphics argument in the figure labelled fig:dataCollapse. Suggested
caption:

> Population-mean IATs for Gaussian-target DE (circles) and SM (triangles),
> rescaled as tau/(d c_s), versus l=(L-d)/d. Colors distinguish dimensions.
> The solid line is the deterministic MP/Feynman-Kac prediction, with
> c_DE=1. The single SM factor c_SM=4.53 is calibrated at d=100,l=1,2 and
> used throughout. DE uses z=2.38/sqrt(2d); SM uses a=1+2.151/sqrt(d).
> Error bars denote one standard error across 64 independent replicas,
> using coordinate-averaged ACFs and a self-consistent IAT window factor 16.
> Finite-dimensional departures are visible at small l and for SM at
> lower d; error bars exclude common clock uncertainty and tail truncation.

The current draft's derivation separately contains normalization issues:
q is written L/d while the 4q operator uses q=d/L; its displayed gamma^2
formula has an extra factor 1/2 relative to the quoted 0.66/d; and the
two-sided continuum IAT requires 2<1,H^-1 1>. Figure generation uses the
repository's consistent conventions above. Those paper equations were not
edited as part of generating this preview.

## Large-l extension, 7 September 2026

Four completed runs add both moves at d=100, L=600 and 1100 (l=5,10),
each with 64 replicas and 65536 sweeps. The figure now has 46 points.
All 42 existing point records are exactly unchanged. The previous figure,
curve, clock, manifest and summaries are in `baseline_42_points_20260907/`.
The collector retains that baseline clock explicitly with `--clock-from`;
new points do not participate in calibration.

| Move | l | IAT (sweeps) | Standard error | Rescaled IAT |
|---|---:|---:|---:|---:|
| DE | 5 | 325.077 | 2.059 | 3.25077 |
| SM | 5 | 1435.564 | 20.382 | 3.16881 |
| DE | 10 | 313.005 | 2.495 | 3.13005 |
| SM | 10 | 1359.564 | 21.033 | 3.00105 |

All 256 new raw traces have their expected byte counts. Lag-zero ACFs are
0.999706--1.002623; target second moments are 0.999944--1.000083.
Changes from window factor 16 to 20, with paired replica standard errors,
are +0.84 +/- 1.25, -13.88 +/- 11.49, +0.13 +/- 1.00, and
-10.70 +/- 12.17 sweeps in the table's order. None resolves an extra tail
contribution. SM factor-16 half-run checks are unavailable because the
window exceeds the retained half-run lag range; factor-8 half checks are
consistent. DE l=5 has a 2.07-standard-error half difference at factor 16;
this isolated diagnostic is retained, without declaring infinite-tail
convergence.

At l=10, the SM point is 3.63% below the analytical curve, about 1.9
standard errors when combining point error and the shared clock uncertainty.
This is not decisive evidence for a changed large-l clock. The DE point
is consistent with the curve. Raw trajectories remain local-only.

The 46-point PDF replaced `figures/figure1.pdf` in Overleaf on 7 September
2026. Compilation completed successfully (build `1a07c54d353-aacb76947082a52b`),
and page 5 was visually checked for the new green points at l=5 and 10.
The mathematical source and existing caption were not changed by this update.

## Local replacement after d=10 SM convergence check

Replaced only SM d=10,L=60 and 110 with the independently simulated
128-replica, 131072-sweep estimates in the validation campaign. The IATs
are 129.623463 +/- 0.991467 and 126.169744 +/- 0.885320 sweeps.
The other 44 point records and c_SM=4.530289395983128 are unchanged.
The two shorter-run estimates are preserved in
`baseline_46_points_before_d10_validation_20260907/`, together with the
previous PDF, PNG, summaries, diagnostics, clock and raw manifest.
`point_overrides.json` makes source selection reproducible on future collector
runs; its raw_manifest field points to hashes for the additional trajectories.
No pooling or new clock fitting was performed. The old tuning comparison is
a historical diagnostic based on the previous estimates.

This revision is LOCAL ONLY: the user explicitly requested no Overleaf upload.
The preceding Overleaf verification applies to the preserved prior version.
The historical caption suggestion should now mention the 128-replica exception.

## Local d=20 and d=50 extension, completed 2026-09-08

The current local figure has 78 points: the previous 46, plus DE and SM at
d=20,50 and l=0.1,0.2,0.3,0.5,1,2,5,10. The 32 new cases use 64 independent
exact-product-equilibrium replicas each, with 131072 sweeps for l<=0.3
and 65536 otherwise. All 2048 new trace files have the expected byte counts;
completion markers and configuration values match campaign_d20_d50.json.
Replica ACF arrays are finite and their factor-16 IATs/errors were recomputed
and checked against the saved summaries.

All 46 previous point records are unchanged, including the two longer d=10
SM runs selected by point_overrides.json. That override file is byte-for-byte
unchanged. The previous local figure and data are preserved in
baseline_46_points_before_d20_d50_20260908/.

c_DE=1 and c_SM=4.530289395983128 are unchanged. The collector was called
with --clock-from the preserved baseline's clock.json; no calibration was
refitted. The original d=10,30,100 colors are retained; d=20 is purple and
d=50 is dark gold. Markers still distinguish DE and SM, with exact l
coordinates and one-standard-error bars.

All 32 new factor-16 and factor-20 windows close. All 32 factor-16
first/second-half comparisons are available. New relative SEs range from
0.63% to 1.86%. No paired factor-16-to-20 change exceeds two SE
(maximum absolute z=1.964). Three half comparisons exceed two SE:

| Move | d | l | Last-minus-first difference / SE |
|---|---:|---:|---:|
| SM | 20 | 10 | -2.284 |
| SM | 50 | 0.5 | 2.028 |
| DE | 50 | 1 | -2.642 |

These isolated comparisons among 32 cases are recorded without claiming
complete convergence of unobserved tails. Lag-zero estimates range from
0.99512 to 1.00372; target second moments from 0.99945 to 1.00064.
Detailed diagnostics are in d20_d50_verification.csv. The updated raw
manifest includes the new campaign's trajectories, analysis caches,
configurations, log and completion metadata, while retaining all previous
manifest entries and the reference to the separate d=10 override manifest.

The actual vector PDF was rendered and visually inspected. Neither this
PDF nor any source edit was uploaded to Overleaf. Raw trajectories remain
local-only; the original transfer archive has not been regenerated.
