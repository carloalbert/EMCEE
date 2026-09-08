# Narrow-ridge 2D Rosenbrock exploration, 2026-09-08

This is a new, reproducible experiment inspired by the right panel of Fig. 2,
not a reconstruction of its unspecified RB100 parameters. All figures are
local; nothing was uploaded to Overleaf.

## Target and moves

The normalized density is

\[
\pi(x_1,x_2)=\frac1{2\pi\sigma_2}
\exp\left[-\frac{(x_1-1)^2}{2}
-\frac{(x_2-x_1^2)^2}{2\sigma_2^2}\right].
\]

We compare sigma2=0.1 and 0.03, each at L=10 and 50, for both DE and SM.
Thus d=2, mu1=1, sigma1=1, and l=(L-d)/d is 4 or 24; the alternative
(L-d)/L is 0.8 or 0.96. The vertical conditional ridge width is sigma2;
the local normal width is approximately sigma2/sqrt(1+4*x1^2).

DE uses z=2.38/sqrt(2*d)=1.19 and distinct ordered partner particles. SM
uses a=1+2.151/sqrt(d), z distributed proportionally to z^-1/2 on [1/a,a],
and the d=2 acceptance Jacobian z. Updates are ordered sequentially and
time is measured in full population sweeps. No Gaussian clock rescaling
is applied to these non-Gaussian results.

All replicas start independently from the exact product target:
x1=1+Z1, x2=x1^2+sigma2*Z2. Hence these are equilibrium ACFs, not burn-in
experiments. Computation is Float64; every sweep's three population means
is retained in Float32 binary files.

## Runs and retained results

The initial campaign has 64 replicas of 262144 sweeps for each of eight
cases. Its figures, diagnostics, and raw manifest are preserved in
initial_64x262144/. All four sigma2=0.03 cases were then rerun independently
with 128 replicas of 1048576 sweeps. Current plots use these longer runs
for sigma2=0.03 and the initial runs for sigma2=0.1.

Raw traces and their configurations are under
simulation_data/rosenbrock_20260908/, with longer runs in refined/.
The current raw_manifest.json hashes all selected raw files. The preserved
initial manifest also covers the superseded short sigma2=0.03 runs.
Traces and ACF caches are local-only and are not backed up by a Git push.

- rosenbrock_acf.pdf/png: main comparison, ACF of population-mean x1.
- rosenbrock_y_acf.pdf/png: corresponding second-coordinate comparison.
- rosenbrock_target.pdf/png: analytic contours at density ratios
  exp(-c/2), c=1,4,9, relative to the target maximum.
- acf.csv: signed, unfiltered, log-spaced ACF estimates and replica SEs.
- windows.csv: two-sided discrete IAT estimates with self-consistency
  factors 4,8,12,16,20; null entries mean no window closed in the available
  lag range and are not finite IAT estimates.
- diagnostics.json: acceptance, exact-moment checks, first/second-half
  comparisons, lag-zero normalization, and rejection-streak diagnostics.

## Estimator and validation

For each replica and observable f,

\[
\widehat R_r(t)=\frac{L}{(N-t)\operatorname{Var}_\pi(f)}
\sum_{s=0}^{N-t-1}
(\bar f_s-\mathbb E_\pi f)(\bar f_{s+t}-\mathbb E_\pi f).
\]

The observable means are (1,2,0) and the single-particle variances are
(1,6+sigma2^2,1) for x1, x2, and the standardized residual
(x2-x1^2)/sigma2. Known target moments avoid subtracting a noisy sample mean
and suppressing long-lag correlations. The residual observable is the
average of particle residuals, not the residual of the population mean.

ACFs use FFTs, with direct summation checks at lags 0,1,20,500 for the first
replica of each newly analyzed case. SEs are calculated across independent
replicas; coordinates and lag estimates are not treated as independent
replicates. Shaded bands are pointwise mean +/-1.96 SE and do not account
for multiple-lag selection or heavy-tail limitations of normal intervals.

Figures show positive estimates above two SE, ending a curve at the first
six consecutive log-spaced estimates that fail that criterion. Signed
values remain in the CSV and full-lag arrays remain in the raw caches.
No power-law exponent or asymptotic decay form is fitted.

The complete Julia test suite passed 276 assertions, including 14 new
Rosenbrock checks: target-density values and short-run ensemble mean and
variance preservation from 3000 independent exact starts per move.
During the longer campaign a Julia segmentation-fault diagnostic appeared
between the L=50 runs. Both runs nevertheless returned complete files and
the campaign returned exit status zero. A separate one-thread replay check
was therefore added for replicas 1,64,128 of both longer L=50 cases; its
outcome is recorded in verification.txt. These checks compare every saved
Float32 trace entry, not only summary moments.

## Reproduction

Run from the repository root:

```
julia --project=. test/runtests.jl
python3 scripts/run_rosenbrock_campaign.py
python3 scripts/run_rosenbrock_campaign.py --refine
julia --threads=1 --project=. scripts/verify_rosenbrock_replays.jl
python3 scripts/analyze_rosenbrock.py
Rscript scripts/plot_rosenbrock.R
```

The analysis needs NumPy. Existing complete campaigns are reused; the
simulation driver refuses to overwrite a run directory. PDF previews were
rendered from the actual vector PDFs using pypdfium2.

These experiments can establish the observed ordering of ACFs over resolved
lags. They do not by themselves prove an asymptotic power law, non-geometric
ergodicity of DE/SM, or a burn-in advantage.

## A verified long-lived DE configuration

Refined DE, L=10, sigma2=0.03, replica 123 accepted no proposals in all
1048576 sweeps. This replica is retained in every estimate. Its seed is
912393000369. A fresh serial replay reproduced the entire trace and zero
acceptance exactly.

Enumerating every ordered partner choice in its exact initial ensemble
gives a probability 1.06811659446e-6 of any acceptance in an unchanged
sweep. The expected time to the first acceptance is 936227 sweeps, and
the exact probability of no acceptance in the observed run length is
0.326279. This provides a direct explanation for this stalled replica
within the implemented fixed-scale DE algorithm. It is not a damaged
trace or an initialization outside the target. Another DE replica has
an individual rejection streak of 434717 sweeps.

The calculation and initial particles are in stall_diagnostic.txt;
scripts/diagnose_rosenbrock_stall.jl reproduces it. The probability is
conditional on this particular ensemble, not an estimate of how often
such ensembles occur. These rare configurations limit the precision of
long-lag averages and discourage interpreting a finite window as an
asymptotic power-law fit.

## Observed comparison

For both widths, DE decorrelates the first-coordinate population mean
faster at short lags; SM has a lower ACF at later resolved lags for a
matched population size. The largest persistent tail is DE with L=10
at sigma2=0.03. The second-coordinate comparison shows the same broad
ordering. These statements describe the plotted lag ranges, not an
asymptotic exponent or a universal IAT ordering.

For the longer sigma2=0.03 runs, window-factor-16 two-sided x1 IAT estimates
are:

| Move | L | IAT | Replica SE | Window | First/second-half difference, SE units |
|---|---:|---:|---:|---:|---:|
| DE | 10 | not resolved | -- | no closure by lag 262144 | -- |
| DE | 50 | 5920.4 | 712.0 | 94727 | 0.68 |
| SM | 10 | 9648.4 | 956.5 | 154375 | 0.47 |
| SM | 50 | 7476.7 | 470.7 | 119628 | 0.96 |

These are window estimates, with other factors retained in windows.csv.
In particular, a smaller late-lag ACF does not necessarily imply a smaller
total IAT: DE benefits from its faster initial decay. No finite IAT is
reported for the unresolved narrow L=10 DE case.
