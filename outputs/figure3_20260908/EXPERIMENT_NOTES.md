# Figure 3: Rosenbrock convergence from an underdispersed start

Local experiment, 2026-09-08. These figures have not been uploaded to Overleaf.

## Final-population scatter comparison

The additional `figure3_final_scatter.pdf` shows all 61440 particles saved at
sweep 262144, with DE and SM side by side for all four target/population settings.
Page 1 uses the original coordinates; page 2 expands the ridge coordinates
u=x1-1 and v=(x2-x1^2)/sigma2. Each panel pools all 256 populations, without
subsampling or jitter. L=10 panels contain 2560 particles; L=50 panels contain
12800, so their higher visual density does not imply a narrower distribution.
Axes and opacity match across moves and settings within each coordinate view.

`figure3_individual_populations.pdf` has one page per setting, showing the first
three replica IDs with DE above SM. This selection is independent of outcomes;
matched columns share their initial cloud. Every walker is shown. Common axes
include all selected particles and the target contours; they are tighter than
the pooled view, which also includes the much rarer extremes among 61440 points.

Contours enclose 50%, 95%, and 99% of the exact target: in ridge coordinates
these are circles with radius sqrt(-2 log(1-p)), mapped back to physical
coordinates for the original view. The coordinate map has constant Jacobian,
so these also define joint-density level sets in physical space. Plot aspect
ratios are not constrained to one; the ridge contours can appear elliptical.

The final pooled clouds look broadly similar between moves, consistent with
the distance curves having reached their sampling-resolution range by this
time. This endpoint view does not display the intermediate convergence
advantage found earlier, and an individual L=10 population is intrinsically
sparse. Visual resemblance is not evidence that every joint population has
fully equilibrated.

`final_populations.csv` preserves every plotted coordinate, replica ID, walker
ID, and sweep. Export verified the SHA-256 hashes of all 2048 source snapshot
files against the existing raw manifest. Reproduce using
`python3 scripts/figure3_scatter.py` then `Rscript scripts/plot_figure3_scatter.R`.
No simulation was rerun and the previous metric figures remain unchanged.

## Result

DE initially expands the population faster in all four settings. SM subsequently
overtakes it for both populations at sigma2=0.1, and for L=10 at sigma2=0.03.
For L=50, sigma2=0.03, DE has the early advantage and the later differences are
not clearly resolved. The experiment therefore supports a setting-dependent
SM advantage during approach to equilibrium, not a universal ordering.

Selected recorded checkpoints (distances are in standardized ridge coordinates):

| sigma2 | L | sweeps | DE SW2 | SM SW2 | DE minus SM / paired bootstrap SE |
|---|---:|---:|---:|---:|---:|
| 0.1 | 10 | 1045 | 0.0789 | 0.0508 | 3.35 |
| 0.1 | 50 | 1045 | 0.0382 | 0.0265 | 3.48 |
| 0.03 | 10 | 9752 | 0.0928 | 0.0507 | 5.33 |
| 0.03 | 50 | 9752 | 0.0278 | 0.0279 | -0.02 |

These are descriptive, post-inspection comparisons, not a preregistered
multiple-testing procedure. All 97 checkpoints, including noise-dominated
ones, remain in the plots and exported data.

The clearest case, L=10 and sigma2=0.03 at 9752 sweeps, also has original-coordinate
SW2 distances 0.430 (DE) and 0.259 (SM). Its along-ridge second moment E[u^2]
is 0.754 +/- 0.019 (DE) versus 0.889 +/- 0.022 (SM), where the errors are Monte
Carlo SEs and the target value is 1. The transverse second moments are already
0.973 +/- 0.027 and 0.998 +/- 0.030. Thus the difference includes genuinely
incomplete exploration along the ridge; it is not just a narrow-width artifact
of the transformed distance.

At the final checkpoint the main distances are within the iid equilibrium
reference ranges for all cases. This limits the experiment's resolution; it
does not establish exact convergence or exclude rarer, longer-lived states.
For example the original-coordinate L=10 narrow-target distance remains near
the top of its reference range. No burn-in length is certified by this plot.

The connection with Fig. 2 is empirical: the long stationary DE ACF tail and
the slower intermediate relaxation here are consistent, but an ACF for one
observable does not by itself determine convergence from this particular
initial law. In particular, the initial cloud need not strongly excite every
slow mode. No fitted asymptotic rate or causal attribution to one spectral
mechanism is claimed.

## Target, kernels, and clock

The settings match the local Fig. 2 Rosenbrock exploration:

    x1 ~ N(1,1),  x2 = x1^2 + sigma2 Z,  Z ~ N(0,1) independently,
    sigma2 in {0.1, 0.03},  L in {10, 50},  d = 2.

The joint density is

    pi(x1,x2) = exp[-(x1-1)^2/2 - (x2-x1^2)^2/(2 sigma2^2)] / (2 pi sigma2),

with unique maximum (1,1). DE proposes Xi + (2.38/sqrt(2d))(Xj-Xk), with
ordered distinct partners excluding i. SM has a=1+2.151/sqrt(d), the standard
z^(-1/2) stretch distribution, and MH Jacobian factor z^(d-1).
Both use ordered sequential population updates. One sweep is L proposals,
with exactly the same target-evaluation budget for DE and SM at a given L.
There is no fitted clock rescaling. Here l=(L-d)/d is 4 or 24; delta_frac is
0.8 or 0.96. Both are saved in the run configurations.

Each of the eight cases has 256 independent replicas, 262144 sweeps, and 97
full-population snapshots, including sweep zero. Checkpoints are every sweep
0--10 followed by 86 rounded logarithmic points from 12 to 262144. No burn-in
is discarded and no moving-time average is used in the distance curves.

## Underdispersed initialization

Let two rows of iid standard normals be demeaned over their L entries and
multiplied by sqrt(L/(L-1)); call the resulting rows Z1 and Z2. With epsilon=0.05:

    x1_i = 1 + epsilon Z1_i,
    x2_i = 1 + 2 epsilon Z1_i + epsilon sigma2 Z2_i.

Every initial population has physical centroid exactly (1,1), up to roundoff.
The individual local covariance is epsilon^2 times the inverse Hessian of
minus log pi at the mode. Thus 5% refers to standard deviations in the local
tangent/normal Gaussian approximation, not the global x2 standard deviation.
The population has nonzero two-dimensional spread, avoiding an affine-degenerate
initialization. Centering introduces initial inter-walker dependence deliberately.

The curvature means the standardized residual v initially equals
epsilon Z2 - epsilon^2 Z1^2/sigma2, so its mean is slightly negative. Physical
centering at the mode and exact centering in nonlinear ridge coordinates are
different conditions. We use the former, as requested.

DE and SM use byte-identical initial clouds within each (sigma2,L) pair,
and distinct proposal RNG seeds. Independent initial/proposal RNGs and the
explicit seed schedule are recorded in campaign.json and replicas.csv.

## Distance and uncertainty

The main figure uses **sliced Wasserstein-2**, not full 2D Wasserstein-2, in
the invertible coordinates

    u=x1-1,  v=(x2-x1^2)/sigma2.

The exact target becomes N(0,I2). This puts motion along and across the ridge
on comparable scales. It changes the metric only; the Markov chain still runs
in the original x1,x2 coordinates. The companion figure uses the original
Euclidean coordinates without this transformation.

At a given sweep, pool the L particles from R=256 independent populations to
form an empirical measure with N=RL atoms. For directions theta_j spaced
uniformly over [0,pi), we calculate

    SW2^2 = (1/K) sum_j W2^2(projected empirical law, projected target law), K=32.

This is deterministic angular quadrature for sliced W2. See the
[ICLR 2024 paper on sliced Wasserstein estimation](https://proceedings.iclr.cc/paper_files/paper/2024/hash/08f628998ca37c9df8c6a0df3570db86-Abstract-Conference.html)
for the projection-based definition. Our one-dimensional integrals against
the normal target are evaluated exactly: for sorted projected atoms s_i,

    W2^2 = mean(s_i^2) - 2 sum_i s_i [P(i/N)-P((i-1)/N)] + 1,
    P(p) = -phi(Phi^(-1)(p)), P(0)=P(1)=0.

There is no target Monte Carlo error for the main plot. The original-coordinate
companion instead uses an independent reference of 409600 exact target samples;
transport to this empirical reference is integrated exactly in each direction.

Colored bands in the main figure are +/-1.96 bootstrap SE using 64 whole-population
resamples. All walkers of a population stay together. The same bootstrap counts
are used across time and between DE and SM, retaining the paired initialization
for distance-difference SEs. These are approximate pointwise Monte Carlo error
bands, not simultaneous intervals, and do not have guaranteed nominal coverage
near the zero-distance boundary. The positive finite-sample distance bias is
not subtracted.

Gray bands are the central 95% of distances from 256 independent draws of N
exact iid target points, with the same reference and distance calculation.
The ridge-coordinate means (ranges) are:

* L=10, N=2560: 0.03647 (0.02720--0.05268).
* L=50, N=12800: 0.01683 (0.01284--0.02326).

These bands show the resolution of a pooled empirical distance at product
equilibrium. They are not a test of convergence: finite-sample bias can differ
away from equilibrium, where walkers remain correlated.

The plotted distance concerns the **pooled two-dimensional particle marginal**,
not the full 2L-dimensional joint population law. The diagnostic figure therefore
also shows E[u^2], E[v^2], L Var(mean u), and L Var(mean v), each with equilibrium
value 1. Per-population SW2 and within-population variances are retained in
distances.csv, although the large per-population finite-sample floors make that
distance less sensitive to small distributional errors. None of these checks
alone identifies the entire joint law.

## Validation and provenance

* The Julia suite passed all 291 assertions, including 15 for the new start and
  snapshot implementation. Stationary-start checks cover both moves and the
  population-mean variances in physical and residual coordinates.
* Four Python metric tests passed: exact point-mass normal distance, cluster
  bootstrap versus explicit replicated ensembles, empirical-reference transport
  versus repeated sorted atoms, and invertible coordinate mapping.
* All 2048 raw snapshots files have the expected Float64 size and finite entries.
  All paired starts are identical; the largest initial-centroid error is 6.7e-16.
* Doubling 32 to 64 directions at sweep zero, near 10000, and the final sweep
  changes the main distance by at most 1.06e-5.
* A second independent 409600-point original-coordinate reference changes those
  selected companion distances by at most 0.00828. This is small compared with
  the resolved L=10 narrow-target intermediate difference, but relevant to small
  late fluctuations. No precise ordering is inferred from those fluctuations.
* No replica had zero accepted proposals throughout this campaign. The longest
  individual rejection streak was 45661 sweeps for DE at L=10, sigma2=0.03,
  versus 2199 for SM in that setting. This does not rule out the rarer frozen
  populations observed in the longer stationary Fig. 2 campaign.

The 2100-file SHA-256 raw manifest includes all simulation snapshots, configurations,
replica statistics, analysis caches, and primary reference data. Raw data remain
local-only in simulation_data/figure3_20260908 (or EMCEE_SIMULATION_DATA); a Git
push alone does not back them up. No previous simulation results were removed.

## Reproduction and files

Run from the repository root using a Python environment with NumPy:

```sh
python3 scripts/run_figure3_campaign.py
python3 scripts/analyze_figure3.py
python3 scripts/verify_figure3.py
Rscript scripts/plot_figure3.R
```

The campaign skips completed cases and refuses to overwrite raw directories.
The analysis caches assume unchanged analysis settings; preserve existing
results and use a separate output/campaign if changing the estimator.

* figure3.pdf/png: proposed Fig. 3, standardized ridge-coordinate distance.
* figure3_native.pdf/png: original-coordinate distance cross-check.
* figure3_diagnostics.pdf/png: moments and population-mean variances.
* distances.csv: all distances, uncertainty summaries, and moments.
* paired_comparison.csv: matched DE-minus-SM distances and bootstrap SEs.
* reference_floors.csv: empirical equilibrium distance ranges.
* angular_refinement.csv, native_reference_check.csv, sampler_diagnostics.csv,
  verification.json: numerical and simulation checks.
* raw_manifest.json: retained-data provenance.

Suggested caption: **Convergence from an underdispersed population on a narrow
2D Rosenbrock target.** Populations of L=10 (top) or 50 (bottom) start with their
centroids at the density maximum (1,1) and 5% of the local Gaussian widths.
The ridge width is sigma2=0.1 (left) or 0.03 (right). Curves show sliced
Wasserstein-2 distance of particles pooled across 256 independent populations
to the exact target in standardized ridge coordinates. Orange: DE; blue: SM,
with the Fig. 2 tunings and time measured in population sweeps. Colored bands
show +/-1.96 whole-population bootstrap SE; gray bands show the central 95%
range of distances for equally sized iid equilibrium samples. The horizontal
coordinate is log(1+t), retaining the initial snapshot. SM has a resolved
intermediate advantage in three settings; the narrowest L=50 case shows no
clear late advantage before reaching the finite-sample resolution limit.
