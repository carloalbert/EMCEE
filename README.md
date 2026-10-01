# Reproducing the figures in Scaling of Interactive Particle Samplers

This repository's active code and data reproduce **Figures 1 and 2 of the paper**.
The older research branches, superseded figures, original code, and historical
notes are preserved in [legacy/](legacy/README.md). Figure 3 was an exploratory
burn-in experiment and is archived because it is not in the current manuscript.

## Active layout

| Location | Contents |
|---|---|
| `src/HardEdgeFK.jl` | MP quadrature/operator, DE clock, and the three paper samplers |
| `scripts/` | Simulation, ACF analysis, collection, plotting, and preservation tools |
| [data/paper_runs.json](data/paper_runs.json) | All 84 selected run configurations, including original seeds |
| [outputs/figure1_20260907/](outputs/figure1_20260907/) | Current 78-point Gaussian collapse, clock, analytical curve, diagnostics |
| [outputs/figure2_20260909/](outputs/figure2_20260909/) | Current bimodal/Rosenbrock figure |
| `outputs/{bimodal,rosenbrock}_20260908/` | Paper ACFs and their diagnostics |
| `outputs/figure1_validation_20260907/` | Evidence for the two longer SM replacement runs |
| `simulation_data/` | Only the selected paper runs, raw traces, and replica-level analysis caches; ignored by Git |
| `test/` | Tests for the retained samplers, estimators, and continuum operator |
| `legacy/` | All other experiments, data, code, reports, and older figure versions |

Canonical PDF/PNG assets are retained unchanged. Dated names are kept to preserve
provenance. The current paper's Overleaf source is maintained on Overleaf; old
caption snippets beside figures are historical snapshots, not the current text.

## Reproduce

Run commands from the repository root. Requirements: Julia >=1.10 (standard
libraries only), Python with NumPy, and base R. PNG rendering additionally needs
`pypdfium2` and Pillow; see `requirements-figures.txt`.

```bash
python3 -m pip install -r requirements-figures.txt
# Fast: redraw both vector PDFs from the Git-tracked figure inputs.
python3 scripts/reproduce_paper.py
# Also recompute the analytical curve and its quadrature convergence checks.
python3 scripts/reproduce_paper.py --curve
# Check every selected configuration and raw replica file without changing data.
python3 scripts/reproduce_paper.py --check-data
# Recompute Gaussian ACFs and non-Gaussian analyses (replica caches may be reused).
python3 scripts/reproduce_paper.py --analyze --curve
# Full simulation reproduction if runs are absent; potentially very expensive.
python3 scripts/reproduce_paper.py --simulate --curve --threads 8
```

Reconstructions go to `outputs/reproduced_paper/`; `--output` selects another
scratch directory. The canonical paper outputs are not overwritten. Simulation
runs are immutable: completed runs are validated and reused; partial runs are
never overwritten. The manifest includes d=20,50, the d=100 large-l additions,
and the two longer d=10 SM replacements, which the original single campaign
command did not all reproduce. It records the original base seeds; replica
seeds equal `base_seed + 1000003 * replica_index`.

For raw data on another volume, set `EMCEE_SIMULATION_DATA` to a directory
containing the four selected campaign folders. The archived September 7 ZIP
predates these paper campaigns and is **not** a backup of the paper data. Git
contains the figure inputs and run manifest, but not the raw trajectories.

```bash
julia --project=. test/runtests.jl
python3 -m unittest discover -s test -p 'test_*.py'
python3 scripts/audit_repository.py verify outputs/housekeeping_preservation.json
python3 scripts/audit_repository.py inventory outputs/repository_inventory.csv
```

## Numerical conventions

A time step is one ordered sequential population sweep, including rejections.
All paper ACF runs start at exact product equilibrium, with no burn-in or
thinning. The observable is the population mean, not the mean of individual
walker ACFs. For a coordinate with known target mean mu and variance v,

`R_hat(k) = L / [v (N-k)] * sum_n (mean_X(n)-mu)(mean_X(n+k)-mu)`.

Lag products use zero-padded FFTs (length at least `2N-1`). We use known target
moments, not an estimated time-series mean or a forced empirical lag-zero
normalization. Gaussian coordinate ACFs are averaged within each replica;
errors treat whole replicas as independent. The two-sided IAT is
`tau(W)=1+2*sum_{k=1}^W R_hat(k)`. The Gaussian plot selects the first positive
self-consistent window with `W >= 16*tau(W)`; factor and half-run diagnostics
are retained. Error bars do not cover a tail beyond the chosen window.

The gap is `l=(L-d)/d`, and `q=d/L`. For finite centered covariances the Wishart
degrees of freedom are `L-1`, not `L`. The analytical curve is the fixed-spectrum
MP approximation, not exact finite-population DE/SM dynamics. Its dimensionless
operator has angular prefactor `4q`; positive Gauss–Legendre weights and a
symmetric Cholesky solve give `Theta=<1,Hhat^-1 1>`. The plotted curve is
`G(l)=2*Theta/0.662866`, evaluated with 1024 nodes and checked against 512/2048.
The continuum integral approximates the discrete IAT on the slow diffusive
scale; the exact sampled-surrogate expression is `<1,coth(H/2)1>`.

The saved relative clock is `c_DE=1`, `c_SM=4.530289395983128` with SE
`0.056657865764893296`. It is the inverse-variance mean of matched SM/DE ratios
at d=100, l=1,2, held fixed for all other points. Individual bars exclude this
shared clock uncertainty. The calibrated clock is empirical, not a theorem.

## Fig. 1: numerical protocol and run counts

This section specifies the simulations selected for the **current local
78-point Fig. 1**, completed on 2026-09-08. The table is taken from
[points.csv](outputs/figure1_20260907/points.csv) and checked against every
selected run's `config.txt`, completion marker, replica records, and raw trace
count. It includes the longer replacement SM runs selected by
[point_overrides.json](outputs/figure1_20260907/point_overrides.json), rather
than superseded shorter estimates. The manifest selects these runs explicitly.

**Target and initialization.** The target is the d-dimensional standard
Gaussian, `N(0,I_d)`. Each replica starts with L independent draws from this
target, so the population starts at exact product equilibrium. There is no
discarded burn-in. Replicas have separate random seeds; the saved per-replica
seed is the campaign base seed plus `1,000,003 * replica_index`.

**Moves and time unit.** DE uses the difference multiplier
`z=2.38/sqrt(2d)` with distinct ordered partner walkers, excluding the walker
being updated. SM uses `a=1+2.151/sqrt(d)` and the standard stretch proposal
with density proportional to `z^(-1/2)` on `[1/a,a]`, including its
`z^(d-1)` Metropolis-Hastings Jacobian factor. A **population update**, or
**sweep**, means one complete ordered sequential pass over all L walkers:
exactly L proposals, including rejected proposals. It does not mean one
single-walker proposal or one accepted move.

In the table, **T is the number of population updates per replica** and
**R is the number of independent replicas**. Thus a move's total work for
one `(d,L)` entry is `R*T` population updates, or `R*T*L` individual-walker
proposals. The gap is `l=(L-d)/d`; the alternative convention is
`delta_frac=(L-d)/L=l/(1+l)` and both are saved in the configurations.

| d | L | l | DE: T per replica | DE: R | SM: T per replica | SM: R |
|---:|---:|---:|---:|---:|---:|---:|
| 10 | 12 | 0.2 | 65,536 | 64 | 65,536 | 64 |
| 10 | 13 | 0.3 | 65,536 | 64 | 65,536 | 64 |
| 10 | 15 | 0.5 | 32,768 | 64 | 32,768 | 64 |
| 10 | 20 | 1 | 32,768 | 64 | 32,768 | 64 |
| 10 | 30 | 2 | 32,768 | 64 | 32,768 | 64 |
| 10 | 60 | 5 | 32,768 | 64 | 131,072 | 128 |
| 10 | 110 | 10 | 32,768 | 64 | 131,072 | 128 |
| 20 | 22 | 0.1 | 131,072 | 64 | 131,072 | 64 |
| 20 | 24 | 0.2 | 131,072 | 64 | 131,072 | 64 |
| 20 | 26 | 0.3 | 131,072 | 64 | 131,072 | 64 |
| 20 | 30 | 0.5 | 65,536 | 64 | 65,536 | 64 |
| 20 | 40 | 1 | 65,536 | 64 | 65,536 | 64 |
| 20 | 60 | 2 | 65,536 | 64 | 65,536 | 64 |
| 20 | 120 | 5 | 65,536 | 64 | 65,536 | 64 |
| 20 | 220 | 10 | 65,536 | 64 | 65,536 | 64 |
| 30 | 33 | 0.1 | 65,536 | 64 | 65,536 | 64 |
| 30 | 36 | 0.2 | 65,536 | 64 | 65,536 | 64 |
| 30 | 39 | 0.3 | 65,536 | 64 | 65,536 | 64 |
| 30 | 45 | 0.5 | 32,768 | 64 | 32,768 | 64 |
| 30 | 60 | 1 | 32,768 | 64 | 32,768 | 64 |
| 30 | 90 | 2 | 32,768 | 64 | 32,768 | 64 |
| 30 | 180 | 5 | 32,768 | 64 | 32,768 | 64 |
| 50 | 55 | 0.1 | 131,072 | 64 | 131,072 | 64 |
| 50 | 60 | 0.2 | 131,072 | 64 | 131,072 | 64 |
| 50 | 65 | 0.3 | 131,072 | 64 | 131,072 | 64 |
| 50 | 75 | 0.5 | 65,536 | 64 | 65,536 | 64 |
| 50 | 100 | 1 | 65,536 | 64 | 65,536 | 64 |
| 50 | 150 | 2 | 65,536 | 64 | 65,536 | 64 |
| 50 | 300 | 5 | 65,536 | 64 | 65,536 | 64 |
| 50 | 550 | 10 | 65,536 | 64 | 65,536 | 64 |
| 100 | 105 | 0.05 | 131,072 | 64 | 131,072 | 64 |
| 100 | 110 | 0.1 | 131,072 | 64 | 131,072 | 64 |
| 100 | 120 | 0.2 | 131,072 | 64 | 131,072 | 64 |
| 100 | 130 | 0.3 | 131,072 | 64 | 131,072 | 64 |
| 100 | 150 | 0.5 | 65,536 | 64 | 65,536 | 64 |
| 100 | 200 | 1 | 65,536 | 64 | 65,536 | 64 |
| 100 | 300 | 2 | 65,536 | 64 | 65,536 | 64 |
| 100 | 600 | 5 | 65,536 | 64 | 65,536 | 64 |
| 100 | 1100 | 10 | 65,536 | 64 | 65,536 | 64 |

These selected runs total **5,120 replica trajectories**, **402,653,184
population updates**, and **51,711,574,016 individual-walker proposals**.
These totals exclude pilots, replay checks, older tunings, and superseded
trajectories. In particular, SM `(d,L)=(10,60)` and `(10,110)` use only the
128-replica, 131,072-update validation runs; they are not pooled with their
original 64-replica, 32,768-update runs.

**Recording and estimation.** Julia performs the simulation in Float64 and
records all d coordinates of the population mean as Float32 after every
sweep, with no thinning. The known equilibrium mean zero and variance `1/L`
normalize each coordinate's ACF. FFT lag products are divided by the number
of available time pairs. Coordinate ACFs are averaged **within each replica**,
then across replicas; d coordinates are not counted as d independent runs.
The plotted two-sided discrete IAT is `tau(W)=1+2*sum_{t=1}^W R(t)`, using
a self-consistent window factor 16 (`W >= 16*tau(W)`). Error bars are one
standard error across independent replica contributions at that common window.
Window-factor and half-run diagnostics are retained separately. The run
length T is distinct from the selected correlation window W; finite-window
error bars do not include possible unobserved-tail bias.

The plotted ordinate is `tau/(d*c_s)`, with `c_DE=1` and the single saved
`c_SM=4.530289395983128`; this rescaling does not change the update counts.
Its calibration and the analytical-curve quadrature checks are described
above and in the [figure notes](outputs/figure1_20260907/FIGURE_NOTES.md).
The driver is [simulate_figure1.jl](scripts/simulate_figure1.jl), with analysis
in [analyze_figure1.py](scripts/analyze_figure1.py). The selected raw runs are
under `simulation_data/figure1_20260907/`, except the two SM replacements in
`simulation_data/figure1_validation_20260907/`. Raw traces and their hashes
are retained locally; they are excluded from Git and are not backed up by
a Git push.

## Fig. 2: numerical protocol and run counts

Both panels use DE tuning 2.38 and SM tuning 2.151, with the same sweep and
replica conventions as Fig. 1. Simulation arithmetic is Float64; the three
recorded population observables are Float32, sampled every sweep.

| Target | Move | L | Sweeps per replica | Replicas |
|---|---|---:|---:|---:|
| Bimodal | DE | 20 | 262144 | 128 |
| Bimodal | SM | 20 | 262144 | 128 |
| Rosenbrock, sigma2=0.1 | DE | 10 | 262144 | 64 |
| Rosenbrock, sigma2=0.1 | SM | 10 | 262144 | 64 |
| Rosenbrock, sigma2=0.1 | DE | 50 | 262144 | 64 |
| Rosenbrock, sigma2=0.1 | SM | 50 | 262144 | 64 |

The bimodal target has masses 0.8 and 0.2, means (-4,0) and (4,0), and unit
covariance in both components. The x1 population-mean ACF uses mu=-2.4 and
v=11.24. The Rosenbrock target has x1~N(1,1), x2=x1^2+0.1*Z for independent
standard normal Z; its x1 ACF uses mu=v=1. The narrower sigma2=0.03 runs are
archived and are not selected by the paper workflow.

Analyses retain signed ACFs out to N/4 with whole-replica standard errors and
window/half-run diagnostics. Figure 2 displays the bimodal ACF for lags 0–200.
For Rosenbrock, points with R<=2*SE are omitted; each curve stops after six
consecutive unresolved points on the plotted grid. Bands are pointwise
mean +/- 1.96*SE, not simultaneous confidence bands. Display truncation is
not evidence that the remaining tail vanishes. These stationary experiments
do not measure burn-in rates or establish an asymptotic decay exponent.

## Preservation and historical work

No research data were deleted. [data/consolidation_moves.json](data/consolidation_moves.json)
records old-to-new paths and checksums; the refreshed inventory covers active
and archived material. The complete pre-consolidation code and research README
are retained under `legacy/`, including Dyson/spectral dynamics, static Wishart
experiments, adaptive OU, Fortran comparison summaries, Figure 3, old tunings,
and older figure versions. Legacy raw data and ZIPs remain ignored by Git.
The Fortran comparison raw directory was already absent on this computer;
its available tracked reports and summaries have been preserved.
