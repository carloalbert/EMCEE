# Fig. 1: analytical curve and new DE/SM data

This experiment record accompanies the current mathematical account in the
root README. Figure files are `figure1.pdf` (vector) and `figure1.png` (rendered
from that PDF). No Overleaf source has been changed during the preview request.

## Design and estimators

- Gaussian target, independent product-Gaussian initialization, ordered
  sequential walker updates, one stored population-mean vector per sweep.
- DE: raw difference multiplier `2.38/sqrt(2d)`.
- SM: stretch bound `a=1+2.151/sqrt(d)`.
- For each move, d=10 uses l=0.2,0.3,0.5,1,2,5,10; d=30 uses
  l=0.1,0.2,0.3,0.5,1,2,5; d=100 uses l=0.05,0.1,0.2,0.3,0.5,1,2.
- Each point has 64 independent replicas. For l<=0.3 use 65536 sweeps,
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

Median relative standard errors are 0.94% (DE) and 2.00% (SM), with ranges
0.52--1.27% and 1.45--2.80%, respectively. Existing single-coordinate,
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
- This new payload comprises 2994 files (44,760,961,162 bytes), including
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
