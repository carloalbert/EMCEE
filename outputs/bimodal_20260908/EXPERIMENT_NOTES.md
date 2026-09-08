# Local reproduction of the bimodal panel, 8 September 2026

This is a newly specified experiment qualitatively reproducing the left panel
of Fig. 2, not a reconstruction of the draft's unspecified mixture parameters.
The current theoretical account remains the root README. No Overleaf file was
changed.

## Target and protocol

pi(x) = 0.8 N_2(x; (-4,0), I_2) + 0.2 N_2(x; (4,0), I_2).

The components have masses 80:20, equal standard deviation sigma=1 along each
axis, and center separation D=8 sigma. There are L=20 walkers, updated in a
fixed sequential sweep using updated partners. DE uses z=2.38/sqrt(2d)=1.19;
SM uses a=1+2.151/sqrt(d)=2.521 at d=2, the reciprocal stretch interval,
g(z) proportional to z^(-1/2), and the z^(d-1) acceptance correction.
Both moves use the exact mixture log density, evaluated with log-sum-exp.

Each move has 128 independent replicas of 262144 sweeps, initialized from
independent exact product-mixture draws. The retained Float32 records contain
the population means of x1 and x2 and the fraction of walkers in x1>0 after
every sweep; the simulation arithmetic is Float64. Seeds and all parameters
are recorded beside the raw traces.

The plotted observable is the population mean of x1, along the line joining
the modes. Use the exact target mean -2.4 and single-walker variance 11.24:
R(t) = L E[(bar_x1(0)+2.4)(bar_x1(t)+2.4)]/11.24.
The transverse mean and occupancy ACFs are retained as diagnostics. Because
Gaussian tails overlap, the exact right-half mass is 0.2000190 rather than
exactly 0.2; occupancy normalization accounts for that difference.

## Results

| Quantity | DE | SM |
|---|---:|---:|
| Mean-x1 IAT, factor 16 | 31.389 +/- 0.444 | 343.610 +/- 9.690 |
| Mean-x2 IAT, factor 16 | 10.242 +/- 0.048 | 39.225 +/- 0.322 |
| Occupancy IAT, factor 16 | 35.142 +/- 0.493 | 365.432 +/- 10.691 |
| Acceptance fraction | 0.27269 | 0.49980 |
| Accepted x1=0 crossings per walker proposal | 0.03044 | 0.002743 |
| Mean right-half occupancy | 0.200008 +/- 0.000089 | 0.200355 +/- 0.000297 |
| Fraction of sweeps with one half-plane empty | 0.01129 +/- 0.00024 | 0.01143 +/- 0.00020 |

All uncertainties in this table are one standard error across replicas.
The IAT convention is two-sided discrete time, measured in complete population
sweeps. The self-consistent factor-16 window is 503 sweeps for DE and 5498
for SM. DE's early/late IAT difference is 1.20 standard errors; SM's is 0.10.
DE needs the wider window: factor 4 gives 27.80, factor 8 gives 30.58, and
factors 12,16,20 give 31.30,31.39,31.31. All window diagnostics are saved.

The mean-x1 IAT is about 10.95 times larger for SM in this particular target.
Its higher overall acceptance does not imply faster mode mixing. This result
does not imply distance-independent DE mode switching or universality over
mixture parameters.

Both samplers have the expected equilibrium probability, approximately
0.8^20=0.01153, of all walkers being in the dominant half-plane. DE records
5818 empty-mode episodes, with mean observed length 65 sweeps and maximum
663; SM records 14106, mean 27 and maximum 325. Episode lengths can be
censored by trajectory endpoints. These observations document rare ensemble
configurations; they do not by themselves prove that those episodes entirely
explain the fitted slow component.

## Plot and fits

bimodal_acf.pdf is the vector ACF plot; bimodal_acf.png is its rendered preview.
The target.pdf/png files show the target's contours. The y axis is logarithmic,
and the lag is in population sweeps. Bands are approximate 95% pointwise
Monte Carlo intervals from independent replicas; they are not simultaneous
bands or uncertainty about model error. For a readable semilog plot, central
estimates below two standard errors are omitted and band lower bounds are
clipped at the plotted lower limit. Full signed ACF estimates and errors,
including unresolved lags, remain in acf.csv and the raw ACF caches. Missing
plotted segments must not be interpreted as exactly zero correlation.

Green curves are descriptive fits A exp(-t/t_fast)+(1-A) exp(-t/t_slow).
The deterministic search uses 220 logarithmically spaced scales from 1 to
100000 sweeps, optimizes A in [0,1], and includes log-spaced lags up to 20000
where R>0.002 and R>3 SE. Weights use max(SE,0.02 R) as a scale. Correlation
between lag estimates is not modeled; the objective is not a chi-square test.
The fits use the same data as the displayed curves and are not independent
validation or estimates of exact transition eigenvalues.

DE: A=0.9116, t_fast=10.11, t_slow=78.52 (fit lags 1--363).
SM: A=0.0815, t_fast=13.14, t_slow=191.91 (fit lags 1--868).
The DE fit has visible deviations in the low-amplitude tail; two exponentials
are an illustration, not a complete spectral description. No fitted curve
was used to extrapolate or modify the reported IATs.

## Verification and reproduction

All 262 Julia assertions passed, including 13 new checks of the mixture
log density and invariant population moments under both moves. The FFT ACF
was independently compared against direct lag products at lags 0,1,20,500
for all three observables in replica 1 of each move. All raw files have their
expected sizes, and both simulations and analysis completed successfully.
Both PDFs were rendered with pypdfium2 and visually inspected.

Run scripts/simulate_bimodal.jl, then scripts/analyze_bimodal.py, then
scripts/plot_bimodal.R. The simulation commands use 262144 sweeps, 128 replicas,
and base seeds 902609080000 (DE) and 903609080000 (SM). The raw data and ACF
caches are in simulation_data/bimodal_20260908 and remain local-only; they
are not backed up by the original transfer ZIP or a Git push. raw_manifest.json
contains hashes for this separate campaign.
