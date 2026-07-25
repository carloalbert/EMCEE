# Dynamic hard-edge Feynman–Kac simulation (`d = 20`)

## Model simulated

The simulation keeps the finite-`d` Wishart eigenvalues random and time dependent.  For centered Gaussian particles, `C = Z Z'/L` with `Z` of size `d x (L-1)`.  The stationary ordered-eigenvalue density is

\[
p(\lambda)\propto
\prod_i\lambda_i^{(L-d-2)/2}e^{-L\lambda_i/2}
\prod_{i<j}(\lambda_j-\lambda_i).
\]

The eigenvalues are evolved with a reversible log-eigenvalue diffusion, implemented by MALA so that this density is invariant at finite time step.  Conditional on each evolving spectrum, the Rao–Blackwellized FK weights obey

\[
\dot w_i=\sum_{j\ne i}r_{ij}(w_j-w_i)-\lambda_iw_i,
\qquad
r_{ij}=\frac4L\frac{\lambda_i\lambda_j}{(\lambda_i-\lambda_j)^2}.
\]

The dimensionless IAT is

\[
\Theta_{\rm dynamic}=\int_0^\infty\sum_iw_i(t)\,dt.
\]

This is the minimal reversible finite-`d` spectral closure.  It includes moving hard-edge eigenvalues and the exact angular prefactor, but it is not yet the exact finite-`L` DE diffusion: the latter uses particle-dependent leave-one-out proposal covariances and does not close in the common covariance matrix alone.

## Main result

| `delta_L=(L-d)/d` | `L` | `k=(L-1)-d` | dynamic `Theta` | standard error | MP continuum `Theta` | frozen median |
|---:|---:|---:|---:|---:|---:|---:|
| 0.05 | 21 | 0 | 3.996 | 0.166 | 2.265 | 4.241 |
| 0.10 | 22 | 1 | 2.548 | 0.049 | 1.964 | 2.666 |
| 0.15 | 23 | 2 | 2.221 | 0.033 | 1.802 | 2.386 |
| 0.20 | 24 | 3 | 1.992 | 0.018 | 1.695 | 2.172 |
| 0.25 | 25 | 4 | 1.864 | 0.016 | 1.617 | 1.972 |
| 0.30 | 26 | 5 | 1.756 | 0.011 | 1.556 | 1.859 |
| 0.50 | 30 | 9 | 1.547 | 0.007 | 1.405 | 1.621 |
| 1.00 | 40 | 19 | 1.314 | 0.005 | 1.247 | 1.340 |

Eigenvalue motion does anneal the frozen random environment: the dynamic IAT is below the frozen-spectrum median in every case.  However, finite-`d` hard-edge fluctuations increase the IAT relative to the deterministic MP continuum, rather than producing the observed low-`delta_L` flattening.

The clock factors fitted only to the soft-edge points (`delta_L >= 1`) are

\[
A_{DE}=1.69694,
\qquad A_{SM}=1.68586.
\]

At `delta_L=0.1`, the dynamic closure therefore predicts rescaled IATs 4.324 (DE) and 4.295 (SM), while the digitized `d=20` values are 2.375 and 2.487.  At `delta_L=0.05`, it predicts 6.737 for SM, versus the digitized value 2.592.  Moving eigenvalues do not close the discrepancy.

## ACF behavior

The dynamic FK ACF does show the expected sequence:

1. an initial common, approximately exponential decorrelation;
2. a broad slow tail as hard-edge modes take over;
3. a final finite-`d` exponential cutoff.

For `delta_L=0.05`, the median local log–log slope in the resolved tail is approximately 1.04, consistent with the marginal `t^{-1}` mechanism.  The final ACF at the integration cutoff is `6.5e-4`; the omitted tail is about one percent of the reported IAT.

## Numerical validation

- 128 independent stationary eigenvalue paths were used per production point.
- MALA acceptance ranges from 0.74 to 0.79.
- The time-averaged trace agrees with its exact target `(L-1)/L` to roughly `10^-3` or better.
- Initial and time-averaged minimum eigenvalues agree within Monte Carlo uncertainty.
- Coarse, standard and fine time steps agree within their Monte Carlo errors; at `delta_L=0.2` the spread is about 1.3%.
- Unit tests verify the Wishart log-density gradient, hopping mass conservation, equality of linear-solve and spectral FK integrals, and exact-Wishart initialization.

## Eigenvalue-clock sensitivity

Artificially speeding the eigenvalue process relative to the FK weights reduces the IAT, as expected, but does not make the closure agree with the data:

| `delta_L` | 1x clock | 4x clock | 16x clock |
|---:|---:|---:|---:|
| 0.05 | 3.996 | 3.087 | 2.887 |
| 0.10 | 2.548 | 2.301 | 2.270 |
| 0.20 | 1.992 | 1.923 | 1.882 |

Even the artificial 16x clock, multiplied by the soft-edge fit, remains well above the low-`delta_L` observations.  The most plausible missing ingredient is therefore not merely a modest radial-eigenvalue clock correction.  The leading candidate is the non-closed finite-`L` leave-one-out structure (plus sampler-specific acceptance coupling), which is strongest precisely when `L-d=O(1)`.

## Files

- `summary.csv`: production statistics.
- `comparison.csv`: continuum, dynamic, frozen and Fig. 2 comparisons.
- `acf_delta_*.csv`: mean ACFs and Monte Carlo errors.
- `timestep_convergence.csv`: discretization checks.
- `eigenvalue_speed_sensitivity.csv`: relative-clock experiment.
- `dynamic_fk_vs_continuum_and_fig2.{png,pdf}`: principal comparison.
- `dynamic_fk_acfs.{png,pdf}`: ACF curves.
- `eigenvalue_speed_sensitivity.{png,pdf}`: relative-clock sensitivity.
