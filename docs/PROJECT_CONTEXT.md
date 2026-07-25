# Research context and current state

## Scientific objective

We study `L>d` particles in `R^d` targeting independent standard Gaussians.
A differential-evolution update selects particle `i`, selects distinct partners
`j,k`, proposes

\[
X_i' = X_i + z(X_j-X_k),
\]

and applies a Metropolis accept/reject step. The main observable is one
component of the population mean

\[
\bar X_\alpha(t)=L^{-1}\sum_i X_{i,\alpha}(t).
\]

The empirical problem is to explain its ACF and IAT when `L` is only slightly
larger than `d`, and to understand the proposed scaling

\[
\tau_s(d,L)\simeq d^{\kappa_s}G_s(\delta_L),
\qquad \delta_L=(L-d)/d.
\]

## Langevin and covariance approximation

For small symmetric proposals and a Gaussian target, random-walk Metropolis
has an OU diffusion limit. Replacing the DE partner-difference covariance by a
common empirical covariance gives schematically

\[
dX_i=-\gamma^2 C_tX_i\,dt+
\sqrt{2\gamma^2C_t}\,dW_i.
\]

This has the correct fixed-`C` Gaussian fluctuation--dissipation structure, but
at finite `L` the exact DE mobility for particle `i` is a leave-one-out
covariance `M_i`. Replacing every `M_i` by `C_t` is not a uniform approximation
when `L-d=O(1)`.

## Feynman--Kac reduction

The population-mean propagator is approximated by

\[
\dot U_t=-\gamma^2C_tU_t.
\]

In the instantaneous covariance eigenbasis, eigenvector rotations transfer
surviving response weight among eigenvalue labels. Conditional on the spectrum,
the Rao--Blackwellized weights obey

\[
\dot w_i=\sum_{j\ne i}r_{ij}(w_j-w_i)
-\gamma^2\lambda_iw_i,
\]

with exact angular rate

\[
r_{ij}=\frac{4\gamma^2}{L}
\frac{\lambda_i\lambda_j}{(\lambda_i-\lambda_j)^2}.
\]

The normalized ACF is approximated by `R(t)=sum_i w_i(t)`.

## Deterministic finite-gap continuum

At fixed `q=d/L<1` and large `d`, replace the spectrum by the MP density. The
dimensionless killed operator is

\[
(\widehat H_qf)(\lambda)=\lambda f(\lambda)
+4q\int\rho_q(\eta)
\frac{\lambda\eta}{(\lambda-\eta)^2}
[f(\lambda)-f(\eta)]\,d\eta.
\]

The universal spectral curve is

\[
\Theta(q)=\langle1,\widehat H_q^{-1}1\rangle_{\rho_q}.
\]

The implementation calculates it both by a linear solve and a full spectral
sum. Their relative discrepancy is normally near machine precision.

At `q->0`, `Theta->1`. Near `q->1`, the hard-edge coordinate
`x=sqrt(lambda)` has finite density and the effective FK energy scales as
`E~x`. Consequently `R(t)~t^-1` and

\[
\Theta\sim A\log(1/\delta_L)+B.
\]

For a small positive MP gap, this is an intermediate power law followed by an
exponential cutoff at time `O(delta_L^-1)`.

## Sampler clocks

For DE with `z=ell/sqrt(2d)`, the high-dimensional acceptance is

\[
a_{DE}(\ell)=2\Phi(-\ell/2),
\]

and the two-sided manuscript convention gives

\[
\tau_{DE}/d=4\Theta(q)/(\ell^2a_{DE}(\ell)).
\]

Thus `kappa_DE=1`. A fixed-range stretch proposal samples the shrinking
acceptance window with probability `O(d^-1/2)`, giving
`kappa_SM=3/2`.

## Static hard-edge result

Frozen Wishart spectra were used to construct the discrete killed operator and
the observable-weighted cumulative spectral measure

\[
N_1(E)=\sum_{E_n\le E}|\langle1,\psi_n\rangle|^2.
\]

Annealed and typical double-scaling diagnostics support `N_1(E)~E`. Static
local-gap randomness therefore changes the coefficient and finite-size
crossover but gives no clear surviving anomalous exponent.

## Dynamic hard-edge result at d=20

The reversible dynamic spectral closure evolves exact stationary centered
Wishart eigenvalues and the FK weights together. Production results include:

| `delta_L` | dynamic `Theta` | MP continuum `Theta` | frozen median |
|---:|---:|---:|---:|
| 0.05 | 3.996 +/- 0.166 | 2.265 | 4.241 |
| 0.10 | 2.548 +/- 0.049 | 1.964 | 2.666 |
| 0.20 | 1.992 +/- 0.018 | 1.695 | 2.172 |
| 0.50 | 1.547 +/- 0.007 | 1.405 | 1.621 |
| 1.00 | 1.314 +/- 0.005 | 1.247 | 1.340 |

Eigenvalue motion anneals frozen traps but finite-`d` hard-edge effects still
increase the IAT relative to deterministic MP. After applying clock factors
fitted at `delta_L>=1`, this worsens rather than explains the low-gap mismatch
with the manuscript points.

## Empirical comparison and current hypothesis

A clock-only fit `G_s=A_s Theta` matches the soft regime but rises too steeply
at small `delta_L`. An affine fit over the digitized points is substantially
better and nearly sampler-independent:

\[
G_{DE}\simeq0.967+0.808\Theta,
\qquad
G_{SM}\simeq0.950+0.804\Theta.
\]

This suggests a fast intracloud contribution plus a reduced overlap `Z` with
the slow cloud/FK sector:

\[
R(t)\simeq(1-Z)R_{fast}(t)+Z R_{cloud}(t),
\qquad
G\simeq A_{fast}+Z\Theta.
\]

The leading missing mechanism is likely the exact finite-`L` response of the
population mean under particle-dependent leave-one-out covariances, including
its correlations with Metropolis acceptance. A positive limiting `Z` changes
the visible coefficient and curvature but preserves the logarithmic divergence.

## Recommended next steps

1. Derive the leave-one-out Langevin generator without replacing `M_i` by a
   common covariance.
2. Derive the linear response of the ensemble mean and identify its projection
   onto fast and slow sectors.
3. Simulate that finite-`L` diffusion at the same `(d,L)` values as the
   manuscript and compare the full ACF, not only its IAT.
4. Measure the slow-tail amplitude `Z(d,delta_L)` directly from empirical ACFs.
5. Test whether `Z` approaches a positive constant in the large-`d`, fixed-gap
   limit; if so, retain the logarithmic asymptotic with a corrected coefficient.

## Important files

- `src/HardEdgeFK.jl`: continuum and static hard-edge library.
- `scripts/run_universal_curve.jl`: deterministic MP curve.
- `scripts/run_static_analysis.jl`: quenched hard-edge calculation.
- `scripts/simulate_dynamic_hard_edge_fk.jl`: dynamic spectral closure.
- `scripts/simulate_de_dynamic.jl`: direct DE checks.
- `outputs/dynamic_hard_edge_fk/FINDINGS.md`: detailed dynamic-run report.
- `outputs/fig2_digitized.csv`: digitized manuscript points and derived fields.
- `reference/Dreambusta_part_I-2.pdf`: manuscript used in the comparison.
