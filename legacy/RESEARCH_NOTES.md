# EMCEE: ensemble MCMC, covariance spectra, and Feynman–Kac dynamics

This is the **single current research reference** for humans and agents. It
consolidates the mathematics, numerical evidence, implementation map, and open
questions as of **2026-09-07**. Read it before interpreting an old plot.
[AGENTS.md](AGENTS.md) contains working rules. Earlier notes remain verbatim in
[docs/history/](docs/history/) for provenance; their claims and links may be
superseded here. Reports beside saved results are historical experiment records.

Later experiments are recorded in dated additions below, including the
[2026-09-14 matched Fortran–Julia SM comparison](outputs/fortran_sm_comparison_20260914_v3/REPORT.md).

We study how the population-mean autocorrelation time of Gaussian-target
differential evolution (DE) and stretch-whemove (SM) samplers grows as the number
of walkers approaches the dimension. Our main approximation is a killed
spectral-label process, with a deterministic Marchenko–Pastur (MP) spectrum in
the large-dimension, fixed-population-ratio limit.

Navigation: [conventions](#2-conventions-and-observables) ·
[models and clocks](#3-model-hierarchy-and-sampler-clocks) ·
[covariance SDE](#4-reversible-particle-diffusion-and-covariance-sde) ·
[FK derivation](#5-eigenvalues-rotations-and-the-fk-hamiltonian) ·
[MP numerics](#6-mp-continuum-and-numerical-diagonalization) ·
[hard edge](#7-hard-edge-tails-and-universality-hypotheses-versus-results) ·
[findings](#8-numerical-evidence-and-qualifications) ·
[result/code map](#9-data-result-inventory-and-implementation) ·
[adaptive OU](#10-adaptive-ou-branch-a-separate-feedback-model) ·
[running and maintenance](#11-reproduction-and-maintenance).

## 1. Current conclusions and limits

- The deterministic MP/FK operator provides a useful **spectral-shape
  prediction**. Computing its IAT curve needs a linear solve, not FK Monte Carlo.
- Direct sequential DE at `z=2.38/sqrt(2d)` agrees well with the clock-rescaled
  curve away from the finite-dimensional hard edge. At fixed positive gap,
  discrepancies generally shrink as dimension grows.
- Dimension-scaled SM approximately collapses onto DE with an additional
  empirical clock multiplier near **one half**, at the tuning used in those
  comparisons. This is neither the one-/two-sided IAT factor nor a missing
  `2.38`, and is not a proved universal constant.
- Averaging individual-walker ACFs is **not** taking the ACF of the population
  average. The former reproduced the supplied `gauss10` reference much better.
- Our critical MP/FK working prediction is an intermediate `1/t` mean ACF
  and logarithmically growing IAT. A universal ultimate `t^-3` tagged-walker
  tail has **not** been established.
- At centered excess dimension `k=(L-1)-d=O(1)`, fluctuating hard-edge
  eigenvalues matter at leading order. A common stationary Wishart law does
  not imply common dynamics after one scalar time rescaling.
- The SM `d=10,L=11` IAT near 639 sweeps is a **finite-window estimate**, not
  proof of a finite, converged infinite-time IAT. Its final tail remains open.

## 2. Conventions and observables

The target is the product Gaussian law for `L` walkers `X_i` in `R^d`. Set

$$
\bar X=L^{-1}\sum_iX_i,\quad Y_i=X_i-\bar X,\quad
C=L^{-1}\sum_iY_iY_i^{\mathsf T}.
$$

$$
\delta_L=\frac{L-d}{d},\qquad
\delta_{\rm frac}=\frac{L-d}{L}=1-q
=\frac{\delta_L}{1+\delta_L},\qquad q=\frac dL.
$$

For **finite centered** covariance use `n=L-1`, `q_c=d/(L-1)`, and
`k=n-d=d*delta_L-1`. Do not replace these silently by `L`, `q`, or `L-d`.
New curve data must carry both gap conventions; some historical files predate
this rule. Convert them with these formulas without changing their raw data.

For one coordinate, using the correct mean zero,

$$
R_{\rm mean}(t)=L\,\mathbb E[\bar X_\alpha(t)\bar X_\alpha(0)],\qquad
R_{\rm self}(t)=\frac1L\sum_i\mathbb E[X_{i\alpha}(t)X_{i\alpha}(0)].
$$

The second is the mean of individual-walker ACFs. With
`R_contrast=(L-1)^(-1) sum_i E[Y_iα(t)Y_iα(0)]`, the exact identity is

$$
R_{\rm self}(t)=\frac1L R_{\rm mean}(t)
+\frac{L-1}{L}R_{\rm contrast}(t).
$$

All three have theoretical lag-zero value one. Known-variance normalization
need not give exactly one in a finite sample. Recent direct analyses use the
known mean zero; empirical mean subtraction can bias long lags. Check the
estimator of each historical curve before comparing normalizations.

One recorded direct-sampler time step is **one complete ordered population
sweep**: walkers update sequentially using already updated partners. It is
neither one walker proposal nor a simultaneous frozen-population update.
`2p18` in supplied filenames means `2^18=262144` population updates.

We distinguish the two-sided discrete IAT from the one-sided continuum integral:

$$
\tau=1+2\sum_{t=1}^{\infty}R(t),\qquad
\Theta=\int_0^\infty R_{\rm FK}(s)\,ds,\qquad s=\gamma^2t.
$$

On a slow diffusive scale, `tau ≈ 2*Theta/gamma^2`; this is not an exact
discrete-time identity. Window estimates truncate at a self-consistent
`W >= c*tau_W` (often `c=8`). Replica/group errors describe sampling uncertainty
over that window, not unobserved-tail bias. Check several windows, longer runs,
and late-time ACFs; log-log plots alone cannot establish asymptotic exponents.

## 3. Model hierarchy and sampler clocks

| Level | Model | Scope |
|---|---|---|
| 1 | Deterministic MP continuum | Frozen limiting density; numerical integral operator |
| 2 | Frozen/quenched finite-d Wishart | Spectrum drawn once; angular label dynamics retained |
| 3 | Reversible dynamic finite-d spectral closure | Moving Wishart eigenvalues and FK weights |
| 4 | Common-covariance interacting Langevin approximation | Reversible particle diffusion closing in `C` |
| 5 | Exact leave-one-out small-jump DE diffusion | Particle-specific mobilities; no single-`C` closure |
| 6 | Original discrete Metropolis particle system | Direct DE/SM with finite accepted/rejected jumps |

Levels 2–4 are **not exact finite-L DE**. Levels 1–3 have numerical routines;
level 4 supplies the theoretical covariance closure. Dedicated, separately
validated direct particle simulators of levels 4 and 5 are not established
parts of this repository. The adaptive-OU code is a different model (section 10).

### DE

For distinct partners `j,k`, both different from `i`,

$$
X_i'=X_i+z(X_j-X_k),\qquad z=\frac\ell{\sqrt{2d}}.
$$

Gaussian Metropolis acceptance is `min(1,exp(-X_i·Δ-|Δ|²/2))`. At
`d=10,ell=2.38`, the raw-difference multiplier is `z≈0.532184`.
The large-d Gaussian calculation gives

$$
a_{\rm DE}(\ell)=2\Phi(-\ell/2),\qquad
\gamma_{\rm DE}^2=\frac{\ell^2a_{\rm DE}(\ell)}{2d},\qquad
\frac\tau d\simeq\frac4{\ell^2a_{\rm DE}(\ell)}\Theta.
$$

`ell` is dimensionless tuning, `gamma²` is mobility per sweep, and `gamma`
is its square root. At `ell=2.38`, `gamma²≈0.662866/d`. If spectral shape is
tuning-independent, minimizing IAT maximizes `ell²*a_DE(ell)`. Its condition
`4*Phi(-ell/2)=ell*phi(ell/2)` gives `ell≈2.381`, acceptance `≈0.234`.
This is asymptotic; no comparable direct DE tuning scan has been performed here.

The exact conditional partner geometry is

$$
M_i=\frac1{L-2}\sum_{j\ne i}
(X_j-\bar X_{-i})(X_j-\bar X_{-i})^{\mathsf T},\quad
\mathbb E[(X_j-X_k)(X_j-X_k)^{\mathsf T}\mid X]=2M_i,
$$

$$
M_i=\frac L{L-2}C-\frac{L}{(L-1)(L-2)}Y_iY_i^{\mathsf T}.
$$

The fixed-d small-`z` diffusion has mobility `z² M_i` and Gaussian drift
`-z² M_i X_i`; `M_i` excludes `X_i`, so its divergence in that walker is zero.
Replacing it by `C` changes both geometry and the reversible drift. The
finite-acceptance, optimally scaled clock above is an additional large-d
approximation, not the fixed-d small-`z` identity.

At `L=d+1`, DE preserves the oriented population-simplex volume and is
non-ergodic for the full Gaussian ensemble. The old `d=10,L=11` DE point was
excluded from collapse fits, but its results remain. `L>=d+2` removes that
particular obstruction, not every possible mixing problem.

### SM

SM proposes `X_i'=X_j+z(X_i-X_j)`, with

$$
g(z)=\frac{z^{-1/2}}{2(\sqrt a-1/\sqrt a)},\quad z\in[1/a,a],\qquad
\log A=(d-1)\log z-X_i\cdot\Delta-\tfrac12|\Delta|^2.
$$

For `a=1+rho/sqrt(d)`, `u=sqrt(d)*(z-1)` approaches uniform on `[-rho,rho]`.
Conditional log acceptance tends to `N(-3u²/2,3u²)`. With `b=sqrt(3/8)`,
acceptance at fixed `u` is `alpha(u)=erfc(b*abs(u))`. The mobility coefficient
is the accepted second moment:

$$
m(\rho)=\frac1\rho\int_0^\rho u^2\operatorname{erfc}(bu)\,du
=\frac{\rho^2}{3}\operatorname{erfc}(b\rho)
+\frac{1-(1+b^2\rho^2)e^{-b^2\rho^2}}{3b^3\sqrt\pi\rho}.
$$

The local common-covariance calibration is `gamma_SM²=m(rho)/d`, limiting
expected squared jump distance is `2*m(rho)`, and mean acceptance is

$$
\bar\alpha(\rho)=\operatorname{erfc}(b\rho)
+\frac{1-e^{-b^2\rho^2}}{b\rho\sqrt\pi}.
$$

At `rho=1`, `m≈0.17384897`, acceptance `≈0.674582`. Maximizing `m` gives
`m(rho)=rho²*alpha(rho)`, hence `rho_*≈2.13635`, `m_*≈0.293438`, acceptance
`≈0.417669`. An optimum quoted near 2.15 is practically indistinguishable by
this objective: at 2.151, `2m≈0.586846`, versus `≈0.586876` at the maximum.
That flatness does not establish why another study quotes a different optimum.

Fixed `a>1` is a different limit: the accepted window shrinks inside a fixed
proposal range, giving local `gamma²=O(d^-3/2)` instead of `O(d^-1)`.
The respective fixed-positive-gap clock predictions are `tau=O(d^3/2)` and
`O(d)`. Do not mix their normalizations.

The exact **unweighted** SM partner geometry is

$$
\mathbb E_j[(Y_i-Y_j)(Y_i-Y_j)^{\mathsf T}\mid Y]
=\frac L{L-1}(C+Y_iY_i^{\mathsf T}).
$$

The self-dependent rank-one term motivates our clock intuition: not all local
displacement need relax the slow mean sector efficiently. Replacing acceptance
weights by `m(rho)` is itself approximate. **This is not a derivation of one
half.** Finite-d acceptance corrections can also shift optimal tuning. There
is no derived or implemented snooker/simplex clock factor in this repository.

## 4. Reversible particle diffusion and covariance SDE

Use **Itô** conventions throughout. Since `div_{X_i} C=(d+1)Y_i/L`,

$$
dX_i=\left[-\gamma^2CX_i+\gamma^2\frac{d+1}{L}Y_i\right]dt
+\sqrt{2\gamma^2C}\,dW_i.
$$

The mobility-divergence drift is essential for reversibility. It sums to zero,
so the mean satisfies

$$
d\bar X=-\gamma^2C\bar X\,dt+\sqrt{2\gamma^2C/L}\,dW_0.
$$

With `P=I-11ᵀ/L`,
`dY=(-gamma² C+gamma²(d+1)I/L)Y dt+sqrt(2gamma² C)dW P`.
Itô's formula for `C=YYᵀ/L` includes the quadratic variation
`2gamma²(L-1)C dt/L`, yielding

$$
\boxed{dC=2\gamma^2\left[\frac{L+d}{L}C-C^2\right]dt
+\sqrt{\frac{2\gamma^2}{L}}C^{1/2}(dB+dB^{\mathsf T})C^{1/2}.}
$$

The entries of `B` are independent Brownian motions. The stationary law is
`C=ZZᵀ/L`, with `Z` a `d × (L-1)` standard Gaussian matrix. For positive
ordered eigenvalues,

$$
p(\lambda)\propto\prod_i\lambda_i^{(k-1)/2}
e^{-(L/2)\sum_i\lambda_i}\prod_{i<j}(\lambda_j-\lambda_i).
$$

Stratonovich notation simplifies product rules but does not erase the physical
drift. Given noise fields `B_a`, the conversion is
`b_S=b_I-(1/2)sum_a(DB_a)B_a`. This depends on the chosen noise factorization
and is not generally the whole mobility-divergence drift. Explicitly transform
the noise fields if changing convention; the Itô equations above are canonical.

## 5. Eigenvalues, rotations, and the FK Hamiltonian

For `C=O Lambda Oᵀ`, the matrix model gives

$$
d\lambda_i=2\gamma^2\left[\frac{L+d}{L}\lambda_i-\lambda_i^2\right]dt
+\frac{4\gamma^2}{L}\sum_{j\ne i}
\frac{\lambda_i\lambda_j}{\lambda_i-\lambda_j}\,dt
+\sqrt{\frac{8\gamma^2}{L}}\lambda_i\,d\beta_i.
$$

For ordered `u_i=log(lambda_i)`,
`du_i=(4gamma²/L) ∂_i log(p_u) dt+sqrt(8gamma²/L)dβ_i`, with
`p_u(u)=p_lambda(exp(u))*prod_i exp(u_i)`. The dynamic driver uses MALA to
approximate this diffusion. MALA corrects its stationary law, not its
finite-step path dynamics; time-step convergence remains necessary.

`O` is the orthogonal eigenvector matrix; `dOmega=Oᵀ ◦ dO` is its
antisymmetric infinitesimal rotation. In the instantaneous eigenbasis,

$$
d\Omega_{ij}=\frac{d\widetilde C_{ij}}{\lambda_j-\lambda_i}
\quad\text{to martingale order},\qquad
\mathbb E[|d\widetilde C_{ij}|^2\mid C]
=\frac{4\gamma^2}{L}\lambda_i\lambda_j\,dt\quad(i\ne j).
$$

Indeed `dCtilde_ij=sqrt(2gamma²/L)*sqrt(lambda_i lambda_j)*(dB_ij+dB_ji)`;
the two independent Brownian entries contribute two variances. For rank-one
projectors `Pi_i=|i><i|`, to martingale order,

$$
\Pi_i d\Pi_j\Pi_j=\frac{\Pi_i dC\Pi_j}{\lambda_j-\lambda_i},\qquad
r_{ij}=\lim_{dt\downarrow0}\frac1{dt}
\mathbb E[\|\Pi_i d\Pi_j\Pi_j\|_{\rm HS}^2\mid C]
=\frac{4\gamma^2}{L}\frac{\lambda_i\lambda_j}{(\lambda_i-\lambda_j)^2}.
$$

`||A||_HS²=Tr(A†A)` is the Hilbert–Schmidt norm. Equivalently,
`E[Tr(Pi_i(t)Pi_j(t+dt))|C]=r_ij dt+o(dt)`. The squared gap comes from
squaring first-order eigenvector perturbations. Drift amplitudes are `O(dt)`
and do not contribute to this quadratic-variation rate. These are stochastic
or conditional-expectation identities, not pathwise substitutions `dW²=dt`.

### From the mean ACF to a propagator

Let `U_0=I`, `dU/dt=-gamma² C_t U`. Then

$$
U_t=\mathcal T\exp\left[-\gamma^2\int_0^tC_s\,ds\right],\qquad
R_{\rm mean}(t)=\frac1d\mathbb E\operatorname{Tr}_{\mathbb R^d}U_t.
$$

Why? In the stationary common-covariance model the Gaussian initial mean is
independent of deviations. Deviations evolve autonomously with noise orthogonal
to mean noise. Conditional on their covariance history,
`E[barX_t barX_0ᵀ|C_history]=U_t/L`. The independence structure matters;
a formal linear equation with arbitrary random `C_t` is not enough.

Angular averaging transfers diagonal response weight between labels:

$$
\dot w_i=\sum_{j\ne i}r_{ij}(w_j-w_i)-\gamma^2\lambda_iw_i,
\quad w_i(0)=1/d,\quad R(t)=\sum_iw_i(t).
$$

Equivalently, a label chain `I_t` hops at `r_ij` and is killed at rate
`gamma² lambda_i`:

$$
R(t)=\mathbb E_{\Lambda,I}
\exp\left[-\int_0^t\gamma^2\lambda_{I_s}(s)\,ds\right].
$$

The auxiliary label randomness represents the angular average, not another
physical Metropolis update. Define `Q_ij=r_ij` off diagonal,
`Q_ii=-sum_{j!=i}r_ij`, and `H=-Q+V`, `V=gamma² diag(lambda)`.
**V comes from mean OU relaxation**, not the `-C²` covariance drift. That
quadratic drift governs the eigenvalue generator instead.

### Fixed spectrum, Hilbert space, and resolvent

Use `<f,g>=(1/d)sum_i conjugate(f_i)g_i`, so the constant vector `|1>` has
norm one. Within the angular model,

$$
\boxed{\frac1d\operatorname{Tr}_{\mathbb R^d}\mathbb E_OU_t
=\langle1,e^{-tH}1\rangle
=\operatorname{Tr}_{\mathcal H}(\varrho_0e^{-tH}),
\qquad\varrho_0=|1\rangle\langle1|.}
$$

In Euclidean coordinates the vector is `1/sqrt(d)`. The state is **rank one**,
not `I/d`; the latter would discard observable overlaps. This is positive
imaginary-time evolution, not unitary quantum dynamics. Jump paths suggest an
unravelling analogy, but no physical quantum master equation is derived here.

Writing `H=V+K`, `K=-Q`, the Dyson series begins

$$
e^{-tH}=e^{-tV}-\int_0^t e^{-(t-s)V}K e^{-sV}\,ds+\cdots.
$$

Diagonalizing the complete `H` is **not** truncating that series. For positive
fixed spectrum, `integral_0^infty exp(-tH)dt=H^-1`, so the one-sided IAT is
`<1,H^-1 1>`. This directly connects the time-ordered covariance propagator to
an inverse Hamiltonian.

For a moving eigenvalue path, use `T exp(-integral_0^t H(Lambda_s)ds)` **and
then average over paths**. Time ordering alone does not perform that average.
Alternatively the joint spectral/label process has

$$
H_{\rm joint}=-\mathcal L_\Lambda-Q(\Lambda)+V(\Lambda)
$$

on `L²(p_lambda × uniform labels)`. In the reversible closure,
`R(t)=<1,exp(-t H_joint)1>` and its integral is the inverse quadratic form
**when finite**. It is not the inverse of the average instantaneous `H`.
Relative eigenvalue, hopping and killing clocks affect the answer.

## 6. MP continuum and numerical diagonalization

Take `d,L→infinity` at fixed `q=d/L<1`; centered corrections become subleading.

$$
\rho_q(\lambda)=\frac{\sqrt{(\lambda_+-\lambda)(\lambda-\lambda_-)}}
{2\pi q\lambda},\qquad \lambda_\pm=(1\pm\sqrt q)^2.
$$

Factor `H=gamma² Hhat`. The finite prefactor `4/L` becomes exactly `4q`:

$$
\boxed{(\widehat H_qf)(\lambda)=\lambda f(\lambda)
+4q\,\mathrm{PV}\!\int\rho_q(\eta)
\frac{\lambda\eta}{(\lambda-\eta)^2}[f(\lambda)-f(\eta)]\,d\eta.}
$$

The singular integral is understood via its principal-value/quadratic-form
definition. In `H_q=L²(rho_q(lambda)d lambda)`,
`<f,g>=integral conjugate(f)g rho_q` and `||1||=1`, with

$$
\langle f,\widehat H_qf\rangle
=\int\lambda|f|^2\rho_q\,d\lambda
+2q\iint\rho_q(\lambda)\rho_q(\eta)
\frac{\lambda\eta}{(\lambda-\eta)^2}|f(\lambda)-f(\eta)|^2\,d\lambda d\eta.
$$

Thus `R(s)=<1,exp(-s Hhat_q)1>=Tr(|1><1|exp(-s Hhat_q))` and
`Theta=<1,Hhat_q^-1 1>`. The rank-one trace is meaningful in continuum; it is
not an unweighted trace over eigenvalues. At positive gap we use the
**finite-gap MP density**, not merely the critical `q=1` density. `Theta→1`
as `q→0`.

The implementation uses Gauss–Legendre quadrature under

$$
\lambda(\theta)=1+q-2\sqrt q\cos\theta,\quad
\rho_q(\lambda)\,d\lambda=\frac{2\sin^2\theta}{\pi\lambda(\theta)}d\theta,
\quad0<\theta<\pi.
$$

For normalized masses `mu_i`, define `K_ij=4q lambda_i lambda_j/gap_ij²`
and `S=D_mu^(1/2) Hhat D_mu^(-1/2)`:

$$
S_{ij}=-\sqrt{\mu_i\mu_j}K_{ij}\ (i\ne j),\qquad
S_{ii}=\lambda_i+\sum_{j\ne i}\mu_jK_{ij}.
$$

Solve `Sx=sqrt(mu)` by Cholesky, then `Theta=sqrt(mu)ᵀx`; do not explicitly
invert `S`. Or diagonalize `S v_n=E_n v_n`, set `b_n=v_nᵀsqrt(mu)`, and use

$$
R(s)=\sum_nb_n^2e^{-E_ns},\qquad \Theta=\sum_n b_n^2/E_n.
$$

Solve/spectral agreement checks algebra, not quadrature convergence. Increase
resolution independently near criticality. The older square-Wishart static
routine in `src/HardEdgeFK.jl` uses `4/d`; the finite-centered drivers use
`4/L`. These represent different setups, not interchangeable conventions.

## 7. Hard-edge tails and universality: hypotheses versus results

At critical MP, `x=sqrt(lambda)` has finite density near zero. Our collective
FK scaling hypothesis is `E~x` with nonvanishing mean-observable overlap,
giving constant observable-weighted low-energy density `dN_1/dE`. Therefore

$$
R(s)=\int e^{-Es}\,dN_1(E)\sim A/s.
$$

A small gap suggests `E_cut~sqrt(lambda_-)=1-sqrt(q)=O(delta_L)`. Integrating
the intermediate regime to `s~1/delta_L` gives

$$
\Theta\sim A\log(1/\delta_L)+B.
$$

This is our scaling/numerical-supported working hypothesis, not a rigorous
proof of all prefactors or interchanges of limits. A positive FK gap gives an
eventual exponential envelope (a continuum threshold may add an algebraic
prefactor). The **weighted FK spectrum**, not the bare covariance density,
determines the mean ACF exponent.

For frozen finite-d centered Wishart, a different limit takes an isolated
`lambda_1=s→0` with the other eigenvalues bounded away from zero. Then
`p(s)~s^((k-1)/2)`, and the frozen killed operator has

$$
E_0\sim s\left(1+\frac4L\sum_{j>1}\lambda_j^{-1}\right),\qquad
|\langle1,\psi_0\rangle|^2\longrightarrow1/d.
$$

This motivates an ultimate frozen/annealed rare-event tail
`R_frozen(t)~t^(-(k+1)/2)`. Annealed frozen inverse moments diverge for `k<=1`
even though every nonsingular frozen sample has finite IAT. Finite-sample
means and medians can hide the distinction. This does **not** prove divergence
for moving spectra or the original SM/DE samplers.

A typical mode-counting estimate `sum_{j<=d}1/(k+j)~log[d/(k+1)]` concerns a
different double-limit sector from that ultimate rare-event tail. Static tests
excluding the lowest levels cannot decide the latter. The ACF of the smallest
eigenvalue itself is yet another observable; its one-time density cannot fix
its dynamical exponent. A [joint-operator derivation dated 2026-09-08](outputs/gaussian_acf_hard_edge_20260908/DERIVATION.md)
identifies the isolated-smallest-eigenvalue continuum threshold
`E_*=gamma²(L-d)²/(4L)` in the common-covariance diffusion. Regular,
nonresonant matching with nonzero mean-observable overlap predicts a
`t^-3/2 exp(-E_*t)` continuum contribution. An exact positive-supersolution
bound excludes spectrum below this threshold for `L-d=1,2`; a variational
bound puts the spectral bottom below it for `L-d>=5`. The threshold power
still requires a scattering/matching argument, and must not be asserted
as the leading tail for every fixed gap or for the original samplers.
Matching a continuum-controlled tail to the collective `1/s` regime suggests
`R(t)~d^-1 F_(L-d)(gamma²t/L)` and retains the logarithmic dimensionless IAT.

At fixed positive `delta_L`, direct data support scalar-clock DE/SM
universality subject to diffusion and finite-d corrections. At fixed `k=O(1)`,
matching the mean clock need not match eigenvalue motion, rotations, acceptance
correlations, and rare near-degenerate excursions. Leave-one-out DE and
self-dependent SM differ there. Universality remains **open**. A useful next
test is fixed `k`, increasing `d`, comparing full ACFs and spectral dynamics
under an independently calibrated clock—not a new fitted factor at every gap.

## 8. Numerical evidence and qualifications

Unless explicitly about walker ACFs, direct IATs below concern the population
mean, use full sweeps, and are two-sided. Numbers are rounded navigation aids;
saved CSVs and metadata retain precision and run settings.

### Small jumps and reference reproduction

- At `z=0.1`, 128-replica, 150000-sweep DE checks fitted **gamma** `≈0.09387`
  for `(d,L)=(5,7)` and `≈0.09063` for `(10,12)`; ACF RMSEs were `≈0.0071`
  and `≈0.0045`. These support an effective clock, not an exact finite-L
  closure. See [small_jump_d5_l7](outputs/small_jump_d5_l7/) and
  [small_jump_d10_l12](outputs/small_jump_d10_l12/).
- For the supplied `gauss10_de_npop12` reference, averaging individual-walker
  ACFs gave RMSE `≈0.000189` over reference ACF `0.04–0.95`, versus `≈0.0551`
  for the 10000-replica mean-process reproduction. The large discrepancy was
  mainly an observable mismatch. Sequential/frozen checks, reproductions and
  [per-lag relative errors](outputs/de_d10_l12_ell238/acf_relative_errors.csv)
  remain in [de_d10_l12_ell238](outputs/de_d10_l12_ell238/). Relative errors
  near a zero reference are unstable.
- The supplied Fortran comparison code was
  [carloalbert/montecarlo_temp](https://github.com/carloalbert/montecarlo_temp).
  This local repository is EMCEE, not that codebase. Local scripts and results
  record what was tested; no current remote-code audit is implied.

### Fig. 1: numerical protocol and run counts

This section specifies the simulations selected for the **current local
78-point Fig. 1**, completed on 2026-09-08. The table is taken from
[points.csv](outputs/figure1_20260907/points.csv) and checked against every
selected run's `config.txt`, completion marker, replica records, and raw trace
count. It includes the longer replacement SM runs selected by
[point_overrides.json](outputs/figure1_20260907/point_overrides.json), rather
than the superseded shorter estimates or the older Overleaf version.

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
below and in the [figure notes](outputs/figure1_20260907/FIGURE_NOTES.md).
The driver is [simulate_figure1.jl](scripts/simulate_figure1.jl), with analysis
in [analyze_figure1.py](scripts/analyze_figure1.py). The selected raw runs are
under `simulation_data/figure1_20260907/`, except the two SM replacements in
`simulation_data/figure1_validation_20260907/`. Raw traces and their hashes
are retained locally; they are excluded from Git and are not backed up by
a Git push.

### Mean-IAT collapse

**Fig. 1 refresh, 2026-09-07.** The paper-facing figure is now in
[outputs/figure1_20260907/](outputs/figure1_20260907/). The local revision
completed on 2026-09-08 contains 78 fresh points for DE and SM at
`d=10,20,30,50,100`, using the paper's notation
`l=(L-d)/d` and SM tuning `a=1+2.151/sqrt(d)`. These SM runs must not be
pooled with the older `rho=1` results below. The plotted analytical curve is
`G(l)=4*Theta(l)/(2.38^2*a_DE(2.38))`, with `c_DE=1`. One empirical SM
clock `c_SM=4.5303 +/- 0.0567` is calibrated only from matched `d=100`
DE/SM IAT ratios at `l=1,2`, then used at every dimension and gap.
This is a ratio of IAT clocks in `tau/(d*c_s)`, not the earlier mobility
multiplier near one half. Lower-dimensional SM points show resolved offsets;
one clock does not yield an exact collapse at every finite dimension.
The added `d=100,l=5,10` points use the unchanged clock as validation.
At `l=10`, DE gives `tau/d=3.130 +/- 0.025`, while SM gives
`tau/(d*c_SM)=3.001 +/- 0.046`, compared with the curve value 3.114.
The original 42-point figure and summaries are preserved in
`outputs/figure1_20260907/baseline_42_points_20260907/`.
The local figure replaces SM `d=10,l=5,10` with the independent longer-run
estimates `129.623 +/- 0.991` and `126.170 +/- 0.885` sweeps. Sources are
recorded in `point_overrides.json` and the validation campaign manifest.
The previous 46-point version is preserved in
`baseline_46_points_before_d10_validation_20260907/`; Overleaf was subsequently
updated to the full 78-point figure on 2026-09-09.
The 32 added d=20,50 points use 64 replicas each, with 131072 sweeps for
l<=0.3 and 65536 otherwise. All 46 previous point records and both clock
factors are unchanged; their baseline is preserved in
`baseline_46_points_before_d20_d50_20260908/`. All 32 new window-factor-16
and factor-20 windows close. No paired 16-to-20 change exceeds two standard
errors; three early/late checks reach 2.0--2.6 standard errors, retained in
`d20_d50_verification.csv`. This 78-point update was uploaded on 2026-09-09.

The local styling revision of 2026-09-09 labels the curve "Marchenko-Pastur
approx." and uses blue shades for DE and orange shades for SM, darkening with
dimension. DE retains filled circles and SM uses smaller filled triangles; the legend pairs
both palettes with each dimension. All point values, uncertainties, and clock
factors are unchanged. The approved filled-triangle version was uploaded to
Overleaf and verified on page 5 (build `1a08567225e-f3fef3cff2b8b442`). The
previous local styling is preserved in `before_gradient_20260909/` beside the
figure.

Each point uses 64 independent stationary replicas (128 for SM d=10,l=5,10),
32768--131072 complete
ordered sweeps, and the coordinate average of population-mean ACFs. Coordinates
are combined **within** a replica; all reported errors use independent replicas.
The figure uses two-sided IATs with a self-consistent window factor 16.
An initial factor-8 preview was replaced after a resolved 2.6% extra tail
contribution at DE `d=100,l=0.05`; factors 4--20 are retained in the diagnostics.
Median final relative standard errors are 0.78% (DE) and 1.66% (SM).
They do not include unobserved-tail bias or the common SM-clock uncertainty.
The 1024-node curve differs from the 2048-node checks by less than 0.10%
over the checked range. Raw Float32 mean traces (Float64 simulation arithmetic)
and per-replica ACFs are in `simulation_data/figure1_20260907/`, with a separate
SHA-256 manifest beside the figure. The original 190-file transfer manifest
and ZIP describe the earlier data only; they do not back up this new campaign.

DE uses `ell=2.38`. The original scaled-SM collapse uses **rho=1**, not the
later optimized tuning. Seven matched `d=10,30` points gave

$$
\Theta_{\rm SM,local}/\Theta_{\rm DE}=2.0169\pm0.0517,\qquad
c_{\rm SM}=0.49581\pm0.01271,
$$

where `Theta_measured=gamma²*tau/2`. See
[fit_summary.csv](outputs/sm_de_scalar_collapse/fit_summary.csv).
The empirical corrected SM clock is
`gamma_eff²=c_SM*m(1)/d≈0.0862/d`, separate from the IAT convention factor.

| DE d | delta_L | delta_frac | Measured/FK after clock rescaling |
|---:|---|---|---|
| 10 | 1, 10, 50 | 1/2, 10/11, 50/51 | 1.016, 1.012, 1.031 |
| 30 | 0.1, 1, 10, 50 | 1/11, 1/2, 10/11, 50/51 | 1.151, 1.015, 0.979, 0.991 |
| 100 | 0.1, 1 | 1/11, 1/2 | 1.068, 1.014 |

The later `delta_L=0.2`, `delta_frac=1/6` points, using the previous SM factor:

| d | DE tau | SM tau | DE/FK | corrected SM/FK |
|---:|---:|---:|---:|---:|
| 10 | 62.93 ± 1.01 | 457.49 ± 20.18 | 1.231 | 1.163 |
| 30 | 165.55 ± 4.03 | 1352.04 ± 100.50 | 1.079 | 1.146 |
| 100 | 521.03 ± 23.31 | 3974.22 ± 332.79 | 1.019 | 1.011 |

See [delta_0p2_additions/summary.csv](outputs/delta_0p2_additions/summary.csv).
That run used `Theta_FK≈1.69483`; last-digit differences between saved curves
can reflect quadrature settings.

### SM tuning and the near-singular convergence check

At `delta_L=1`, `delta_frac=1/2`, the direct SM minima were shallow:

| d, L | fitted rho | a=1+rho/sqrt(d) | tau near minimum | observed acceptance |
|---|---:|---:|---:|---:|
| 10, 20 | 3.14 | 1.994 | 140.1 | 0.419 |
| 30, 60 | 2.58 | 1.471 | 448.5 | 0.424 |

Final scans used 32768 sweeps, respectively 1024 and 512 replicas per point.
Interpret `rho` only to a few tenths. The shift toward the asymptotic optimum
is encouraging, but two dimensions do not prove universal optimal acceptance.
Finite-d acceptance and slow-mode corrections are not separated by these scans;
a shifted optimum alone does not prove tuning dependence of a long-time clock.
All scans, including pathological `L=11` pilots, remain in the repo. See
[sm_rho_tuning_summary](outputs/sm_rho_tuning_summary/).

For SM `(d,L)=(10,11)`, `delta_L=0.1`, `delta_frac=1/11`, 1024 replicas of
65536 sweeps gave IATs about 624, 637, 640, 639, 638, 639 at window factors
8, 10, 12, 16, 20, 24. This improves finite-window stability but does **not**
demonstrate a final exponential tail or exclude a divergent infinite integral.
The old report's claim of convergence near 639 is too strong. See
[sm_d10_delta0p1_convergence](outputs/sm_d10_delta0p1_convergence/) and the
[interactive ACF plot](outputs/interactive_plots/sm-d10-delta0p1-acf-convergence.html).

### Tagged tails and static/dynamic FK

Tagged-data power fits gave approximately 3.23 (DE `d=10,L=12`), 4.48 (DE
`d=20,L=24`), and 3.01 (SM `d=20,L=22`) in selected finite windows. Exponents
are window-dependent; rescaled shoulders near three are not an ultimate-tail
result, and exponential alternatives fit those shoulders at least as well.
Do not infer universal `t^-3` or link it to an unproved smallest-eigenvalue
`3/2`. See [tagged_acf_tail](outputs/tagged_acf_tail/).

Square-Wishart static tests at `d=96…384` found intermediate cumulative
weighted-spectrum slopes approaching one (`≈1.051` to `≈1.019`). They excluded
the lowest levels and thus support the MP scaling sector, not every ultimate
annealed finite-d tail. Replication/grid checks are retained; see
[LARGE_STATIC_FINDINGS.md](outputs/LARGE_STATIC_FINDINGS.md).

Dynamic centered-Wishart closure at `d=20`:

| delta_L | delta_frac | k | dynamic Theta | MP Theta | frozen median |
|---:|---:|---:|---:|---:|---:|
| 0.05 | 1/21 | 0 | 3.996 ± 0.166 | 2.265 | 4.241 |
| 0.10 | 1/11 | 1 | 2.548 ± 0.049 | 1.964 | 2.666 |
| 0.20 | 1/6 | 3 | 1.992 ± 0.018 | 1.695 | 2.172 |
| 0.50 | 1/3 | 9 | 1.547 ± 0.007 | 1.405 | 1.621 |
| 1.00 | 1/2 | 19 | 1.314 ± 0.005 | 1.247 | 1.340 |

Stationary-law and time-step checks accompany the runs. Artificial eigenvalue
speed factors 4 and 16 changed the first row to about 3.087 and 2.887 at the
same stationary spectrum, illustrating the importance of relative clocks.
Finite-horizon exponential fits and small estimated omitted areas do not prove
a global spectral gap. See [dynamic_hard_edge_fk](outputs/dynamic_hard_edge_fk/).

### Manuscript digitization: separate from the direct collapse

The 126 vector-digitized Fig. 2 points (58 DE, 68 SM) in
[fig2_digitized.csv](outputs/fig2_digitized.csv) came from page 7 of
[Dreambusta_part_I-2.pdf](reference/Dreambusta_part_I-2.pdf). Their historical
normalizations/tuning differ from the direct `rho=1` mean-IAT collapse.
Exploratory affine fits were

$$
G_{\rm DE}\simeq0.967+0.808\Theta,\qquad
G_{\rm SM}\simeq0.950+0.804\Theta.
$$

They improve substantially on clock-only fits for those points. A fast term
plus reduced slow-sector overlap, `G=A_fast+Z*Theta`, is a possible
interpretation, not a derived decomposition. Positive limiting `Z` preserves
a logarithmic divergence. Shallow power and logarithmic fits were nearly
indistinguishable over the sampled range. Exploratory effective-angular fits
do **not** replace the exact `4q` and `4/L` factors. See the
[digitization report](outputs/FIG2_DIGITIZATION_REPORT.md).

## 9. Data, result inventory, and implementation

No simulation result, author dataset, FK result, or experiment report was
deleted in consolidation. Git-tracked results retain their paths; all 190
local-only simulation/result files (12.835 GB) now live in **`simulation_data/`**.
The per-file size, SHA-256, and Git/local status inventory is
[repository_inventory.csv](outputs/repository_inventory.csv); the pre-cleanup
snapshot is [housekeeping_preservation.json](outputs/housekeeping_preservation.json).
The baseline covers the original `data/`, `outputs/`, and `reference/` files;
the inventory additionally records the former loose `Rplots.pdf`, now under
`simulation_data/loose/`. The baseline audit resolves relocated paths without
changing the original checksum record.

| Material | Location |
|---|---|
| Author ACFs: DE d10/L12, DE d20/L24, SM d20/L22 | [data/](data/), `acfSum_*_zm.txt` |
| Empirical input interface | [data/fig2_empirical.csv](data/fig2_empirical.csv) |
| Deterministic curve and predictions | [outputs/universal_curve/](outputs/universal_curve/), root `universal_curve.csv` and SVGs |
| Static Wishart and convergence | `outputs/{smoke,moderate_static,large_static,convergence_n25,convergence_n50,convergence_n200}/` |
| Dynamic finite-d FK | [outputs/dynamic_hard_edge_fk/](outputs/dynamic_hard_edge_fk/) |
| Small-z DE/FK, replica and continuum comparisons | `outputs/small_jump_d5_l7/`, `outputs/small_jump_d10_l12/` |
| Reference reproductions and observable comparisons | [outputs/de_d10_l12_ell238/](outputs/de_d10_l12_ell238/) |
| Direct collapse | `outputs/de_mean_iat_collapse_d{10,30,100}/`, `outputs/sm_mean_iat_collapse_d{10,30}/` |
| Added gaps and scalar fit | `outputs/delta_0p2_additions/`, `outputs/sm_de_scalar_collapse/` |
| Tagged-tail diagnostics | [outputs/tagged_acf_tail/](outputs/tagged_acf_tail/) |
| SM hard-edge convergence | [outputs/sm_d10_delta0p1_convergence/](outputs/sm_d10_delta0p1_convergence/) |
| SM tuning and pilots | `outputs/sm_rho_tuning_*/` |
| Digitized figures, angular fits, d20 diagnostics | `outputs/fig2_*`, `effective_angular_*`, `finite_d20_*`, `de_dynamic_d20_*` |
| Distribution bundles | `outputs/*.zip` (retained, not presumed redundant) |
| Adaptive-OU simulations | [outputs/adaptive_ou/runs/](outputs/adaptive_ou/runs/) |
| All local-only data (raw traces, run metadata and archived FK results) | [simulation_data/](simulation_data/) |
| Earlier raw DE/FK archives | [simulation_data/archive/](simulation_data/archive/) |
| Rescued temporary DE/SM traces and DE benchmark | [simulation_data/archive/rescued_2026-09-07/](simulation_data/archive/rescued_2026-09-07/) |
| Adaptive-OU raw eigenvalue traces | [simulation_data/adaptive_ou/runs/](simulation_data/adaptive_ou/runs/) |
| Raw small-jump and reference-reproduction DE traces | `simulation_data/{small_jump_d5_l7,small_jump_d10_l12,de_d10_l12_ell238}/` |
| Former chat-only HTML plots | [outputs/interactive_plots/](outputs/interactive_plots/) |
| Copy provenance and checksums | [outputs/preservation_imports/](outputs/preservation_imports/) |

**Local preservation is not a GitHub backup.** `simulation_data/` and
`transfers/` are ignored by Git. The complete local-only payload is packaged in
[EMCEE-simulation-data-2026-09-07.zip](transfers/EMCEE-simulation-data-2026-09-07.zip),
with an adjacent `.zip.sha256` checksum. This ZIP64 archive contains one
`simulation_data/` folder, including `MANIFEST.json` and `TRANSFER.txt`.
Each payload is checked by SHA-256 before packaging and again after decompression
from the ZIP. The archive includes no `.git`, credentials, caches or code.

The tracked [simulation_data_manifest.json](data/simulation_data_manifest.json)
maps each old location to its new relative path. Raw DE/SM metadata and FK
configs remain alongside their data. The 14 rescued temporary run trees are
now inside this folder; external `/tmp` copies are untouched. Tracked reports
and the nine interactive plots remain in `outputs/` and travel with Git.

On another computer, use the **updated repository code from this consolidation**
(not just the earlier commit recorded as data provenance). From a fresh checkout
without an existing `simulation_data/` folder:

```bash
python3 -m zipfile -e /path/to/EMCEE-simulation-data-2026-09-07.zip .
python3 scripts/package_simulation_data.py verify
```

Alternatively extract elsewhere and set `EMCEE_SIMULATION_DATA` to the extracted
`simulation_data` directory. Python readers, the R FK analysis and the DE raw
writer honor that setting. Old `outputs/...`, `work/de_dynamic_traces`, and
known rescued `/tmp/...` input paths resolve to the new folder, with relocated
data preferred over stale temporary copies. No compatibility symlinks are needed.

The archived SM `.bin` streams contain **little-endian Float64** values, column-major
`(nsweeps,nrep)`, with `metadata.csv` carrying dimensions, seeds and settings.
Read metadata rather than guessing from filenames. Other historical formats
vary; use their corresponding reader/configuration.

| Task | Implementation |
|---|---|
| MP/FK operator, solve/eigendecomposition, clocks, static spectra | [src/HardEdgeFK.jl](src/HardEdgeFK.jl) |
| Continuum curve / ACF | [run_universal_curve.jl](scripts/run_universal_curve.jl), [generate_continuum_acf.jl](scripts/generate_continuum_acf.jl) |
| Quenched / finite-centered spectra | [run_static_analysis.jl](scripts/run_static_analysis.jl), [finite_d_centered_wishart.jl](scripts/finite_d_centered_wishart.jl) |
| Dynamic eigenvalue MALA/FK | [simulate_dynamic_hard_edge_fk.jl](scripts/simulate_dynamic_hard_edge_fk.jl) |
| Direct DE update-schedule comparisons | [simulate_de_dynamic.jl](scripts/simulate_de_dynamic.jl) |
| DE streamed mean / walker traces | [simulate_de_stream.jl](scripts/simulate_de_stream.jl), [simulate_de_walker_stream.jl](scripts/simulate_de_walker_stream.jl) |
| SM streamed mean, acceptance/displacement diagnostics | [simulate_sm_stream.jl](scripts/simulate_sm_stream.jl) |
| Reference and small-jump ACF checks | `scripts/{analyze_small_jump_de_fk,compare_mean_walker_acf,reproduce_fortran_acf}.py` |
| Collapse / scalar fit | `scripts/analyze_{de,sm}_mean_iat_collapse.py`, `scripts/fit_sm_de_scalar.py` |
| SM convergence and tuning | `scripts/{analyze_sm_acf_convergence,analyze_sm_rho_scan,plot_sm_rho_tuning}.py` |
| Tagged tails | [analyze_tagged_acf_tail.jl](scripts/analyze_tagged_acf_tail.jl) |
| Digitization and exploratory fits | `scripts/digitize_fig2.py`, `scripts/fit_effective_angular.jl`, R analysis/plot drivers |
| Adaptive feedback | [adaptive_ou.py](python/adaptive_ou.py), [trace_min_eigenvalue.py](python/trace_min_eigenvalue.py) |
| Regression tests | [runtests.jl](test/runtests.jl), [test_dynamic_hard_edge_fk.jl](test/test_dynamic_hard_edge_fk.jl) |
| Preservation / portable inputs / ZIP64 packaging | [audit_repository.py](scripts/audit_repository.py), [simulation_paths.py](scripts/simulation_paths.py), [package_simulation_data.py](scripts/package_simulation_data.py) |

Raw-data readers use the portable paths above. Historical reports retain their
original path strings as provenance. The separate digitization script still
requires `work/fig2_vector/page7.svg`, an intermediate generated from the tracked
manuscript PDF; that SVG was already absent before data consolidation and is
not simulation data in the ZIP. The rho-scan analysis chooses a reference from sampled values, so
do not assume a rho=1 reference if it is absent. Its `1-acf[1]` initial
decrement also differs from `acf[0]-acf[1]` under finite-sample known-variance
normalization. Historical outputs are preserved as produced, not recomputed.

## 10. Adaptive-OU branch: a separate feedback model

These experiments evolve `dX=-K_t X dt+sqrt(2K_t)dW`, with `K_t` estimated
periodically from a rolling **temporal** window of length `T`, not an ensemble
of walkers. For `n=round(T/dt)` history samples, the input is centered sample
covariance with denominator `n-1`. Optional processing is trace normalization,
isotropic shrinkage, ridge, a minimal isotropic lift to a geometric-mean
determinant floor, then explicit eigenvalue bounds.

Shrinkage, ridge and lower floor are off by default. Roundoff-negative
eigenvalues are clipped before square roots; materially negative values raise
an error. This is not an implicit positive mobility floor. Fixed-`K=I`
thermalization seeds history but is excluded from adaptive diagnostics.
Saved-sample and physical-time IATs differ by sample spacing; physical-time
columns end in `_time`.

Fixed positive `K` has a standard Gaussian continuous-time invariant law.
History-dependent feedback does **not automatically** preserve it, and Euler
discretization can add bias. These experiments address history-length scaling,
covariance collapse and regularization, not exact validation of the reversible
ensemble SDE. All configs, summaries, plots and long eigenvalue traces remain.
The minimum-eigenvalue simulator now writes its raw CSV to
`simulation_data/adaptive_ou/runs/<output-directory-name>/` by default, while
the SVG stays in `--output-dir`; `--trace-dir` can override the raw destination.

## 11. Reproduction and maintenance

Core Julia calculations use standard libraries (Julia compatibility starts at
1.10). Python analysis requires NumPy, listed in
[requirements-python.txt](requirements-python.txt); R drivers specify their own
requirements. Use fresh output directories to avoid overwriting results.

To reproduce the new Fig. 1 (Julia, Python/NumPy, and base R; optional PNG
rendering also requires `pypdfium2`, listed in `requirements-figures.txt`):

```bash
python3 scripts/run_figure1_campaign.py --threads 8
julia --project=. scripts/figure1_curve.jl
python3 scripts/collect_figure1.py
Rscript scripts/plot_figure1.R
python3 scripts/render_figure1.py
```

The campaign resumes completed immutable runs; it refuses to overwrite a
partially written run. Replica ACF caches are retained with the raw data.
The collector selects window factor 16 from the full window diagnostics;
the individual run summaries retain the initial factor-8 analysis for provenance.

```bash
julia --project=. test/runtests.jl
python3 -m unittest discover -s test -p test_repository_audit.py
python3 -m unittest discover -s test -p test_simulation_transfer.py
julia --project=. scripts/run_universal_curve.jl \
  --ngrid 144 --ndelta 72 --out outputs/new_universal_curve
julia --project=. scripts/run_static_analysis.jl \
  --dimensions 64,96,128 --samples 100 --grid-size 240 \
  --out outputs/new_static_spectrum
```

Dynamic spectral closure:

```bash
D=20 DELTAS=0.05,0.1,0.2,0.5,1 NPATHS=128 \
EIG_DT=0.002 FK_DT=0.02 OUTDIR=outputs/new_dynamic_fk \
julia --project=. --threads=8 scripts/simulate_dynamic_hard_edge_fk.jl
```

Example direct SM run at `d=10,L=20,rho=1`, and its analysis:

```bash
julia --project=. --threads=8 scripts/simulate_sm_stream.jl \
  10 20 1.0 32768 128 16 20260907 simulation_data/new_runs/sm/rho_1.0
python3 scripts/analyze_sm_rho_scan.py \
  --input-dir simulation_data/new_runs/sm --output-dir outputs/new_sm/analysis
```

Direct streams start from independent product-Gaussian populations and record
one mean coordinate unless using the walker driver. DE mean-stream positional
arguments are `d L ell nsweeps nrep batch_size seed fifo`; it needs a consumer,
unlike the SM directory writer. Inspect its caller before running a large job.

Small adaptive-OU experiment:

```bash
python3 python/adaptive_ou.py --dim 16 --thermalize-time 64 \
  --total-time 30 --burn-in-time 5 --sample-every-time 0.01 \
  --T-values 0.5,1,2,4 --replicates 1 \
  --output-dir outputs/adaptive_ou/runs/new_run
```

Verify all pre-cleanup results and refresh the inventory:

```bash
python3 scripts/audit_repository.py verify outputs/housekeeping_preservation.json
python3 scripts/audit_repository.py inventory outputs/repository_inventory.csv
```

The inventory excludes itself and the baseline preservation manifest to avoid
self-referential hashes. Git status is recorded **at audit time**, not a claim
that new files were committed or pushed. The utility never deletes source
files and refuses to overwrite a different import destination.

Future work should preserve raw data with metadata before clearing temporary
space; keep clocks separate from spectral shape; label model level, observable
and IAT convention; and test stationary laws, normalization, grid/time-step
convergence and observable overlaps. Do not promote window fits to asymptotics.

### Historical material retained pending review

The previous root overview, derivation, project context and adaptive-OU notes
are in [docs/history/](docs/history/), not competing current READMEs.
`Rplots.pdf` is retained in `simulation_data/loose/`; editor settings and
historical distribution ZIPs have not been removed.
With user approval on 2026-09-07, the empty `docs/fk-derivation/.Rhistory` and
the two PDF-inspection images `tmp/pdfs/chen_sm/page-08.png` and `page-09.png`
were moved to macOS Trash, where they remain recoverable until Trash is emptied.
Other material may be disposable, but none is presumed redundant
without checking contents and obtaining approval. All adaptive-OU simulation
results remain protected even if that branch is no longer active.

### Bimodal panel reproduction, 2026-09-08

A new 2D experiment uses an 80:20 mixture of unit-covariance Gaussians at
(-4,0) and (4,0), with L=20 and the paper's DE/SM tunings. From 128 exact-start
replicas of 262144 sweeps per move, the population-mean x1 IATs are
31.389 +/- 0.444 (DE) and 343.610 +/- 9.690 (SM). The local
[plot and experiment record](outputs/bimodal_20260908/EXPERIMENT_NOTES.md)
include occupancy diagnostics, window checks, and descriptive exponential
fits; those fits are not exact eigenmode identifications. The original Fig. 2
parameters remain unspecified, so this is a qualitative reproduction. Raw
traces and caches remain local-only in simulation_data/bimodal_20260908.
A shorter-lag companion, `outputs/bimodal_20260908/bimodal_acf_short.pdf`,
now shows both moves at lags 0--20 and 0--200 on semilog axes. The left panel
includes the descriptive three-exponential DE fit and the same fit with its
fastest term omitted, highlighting the 3.65-sweep contribution. It reuses the
same data and exposes the gentle initial SM crossover: the existing descriptive
two-exponential fit has about 8% fast amplitude and decay times of 13 and 192
sweeps. These are fit scales, not exact eigenmode identifications. The original
longer-range figure remains unchanged.
A subsequent DE early-lag check resolves additional curvature: descriptive
three-exponential fits give a 3.5--3.7-sweep component, a roughly 13-sweep
component, and a slower tail. Fit-range sensitivity is recorded in the bimodal
experiment notes. These fits do not prove three isolated spectral modes;
the user independently identifies the DE slow tail with mode collapse.

### Narrow Rosenbrock panel exploration, 2026-09-08

**Overleaf Fig. 2 update, 2026-09-09:** the published figure now combines
the bimodal 0--200-sweep comparison on the left with the sigma2=0.1 Rosenbrock
ACFs for L=10,50 on the right. The early-lag zoom and exponential-fit overlays
are omitted. The caption specifies the targets, replica counts, and sweep
convention. Only the Fig. 2 environment was changed; compilation and page 8
were verified. The [figure record](outputs/figure2_20260909/FIGURE_NOTES.md)
contains the new PDF, source block, and previous figure block.
The subsequent styling update uses blue for DE and orange for SM in both
panels, with solid/dashed lines for L=50/10 on the right, and omits panel
headers. It was uploaded and verified on page 8 (build
`1a0856b59ea-51d8ef86c2a6ffac`). Caption edits, including its old color
descriptions, are left to the user as requested.

A [new 2D experiment](outputs/rosenbrock_20260908/EXPERIMENT_NOTES.md)
compares DE and SM at L=10,50 for x1~N(1,1) and
x2|x1~N(x1²,sigma2²), with sigma2=0.1 and 0.03 and the paper's tunings.
The main figure shows population-mean x1 ACFs; a companion checks x2.
Runs start at exact product equilibrium and use replica-based uncertainty.
The narrower target was extended to 128 replicas of 1048576 sweeps per
case. Signed ACFs, window diagnostics, and original shorter runs are
preserved. This is a local qualitative exploration of Fig. 2's right panel;
the original RB100 parameters remain unspecified. No asymptotic power-law
fit or burn-in claim is made. Raw files remain local-only in
simulation_data/rosenbrock_20260908.
One narrower L=10 DE replica accepted no proposals in 1048576 sweeps.
Exact replay and enumeration of all initial partner choices verify this
behavior: its conditional mean wait to first acceptance is about 936227
sweeps. This replica is retained in the ACF and uncertainty estimates.

### Figure 3: Rosenbrock convergence from the mode, 2026-09-08

A [new nonstationary experiment](outputs/figure3_20260908/EXPERIMENT_NOTES.md)
uses the same Rosenbrock targets, L=10,50, and DE/SM tunings as the local Fig. 2,
starting from paired populations centered exactly at (1,1) with 5% of the
local Gaussian widths. Each of eight cases has 256 replicas of 262144 sweeps.
The figure tracks pooled-particle sliced Wasserstein-2 distance to the exact
target in standardized ridge coordinates; companions check original coordinates
and population moments. DE spreads faster initially. SM overtakes it for both
populations at sigma2=0.1 and for L=10 at sigma2=0.03; the narrowest L=50 case
does not show a resolved late SM advantage. At 9752 sweeps in the narrow L=10
case, the main distances are 0.0928 (DE) and 0.0507 (SM), with a paired difference
of 5.33 bootstrap SEs. This is an exploratory comparison, not a universal
burn-in or asymptotic-rate claim. Bootstrap bands resample whole populations;
iid target distance bands indicate the finite-sample resolution limit and do
not certify convergence of the full population law. All figures remain local.
Raw snapshots and analysis caches are local-only in simulation_data/figure3_20260908.
Final-population scatter companions show all particles at sweep 262144 in
physical and standardized ridge coordinates, plus the first three individual
replicas per setting. Exact target contours and common axes support visual
comparison without selecting replicas by outcome. The final pooled clouds
look broadly similar; this endpoint comparison does not show the intermediate
relaxation differences documented by the time-dependent curves.

### Matched Fortran–Julia SM comparison, 2026-09-14

The [matched comparison](outputs/fortran_sm_comparison_20260914_v3/REPORT.md)
uses a standard Gaussian target, d=10, L=11 and a=1+2.151/sqrt(10), with
128 exact-start replicas of 262144 ordered in-place sweeps per implementation.
Both original discrete Metropolis samplers give statistically compatible
population-mean ACFs. A common known-mean-zero, known-variance estimator gives
two-sided truncated IATs at cutoff 4096 of 327.82 +/- 8.96 (Fortran) and
332.32 +/- 9.28 (Julia), with one-SE replica errors. A whole-replica permutation
curve comparison finds no resolved discrepancy (exploratory p=0.448).
The final tail and infinite-time IAT remain unresolved. The copied Fortran
driver supplies explicit target/tuning parameters and exports binary mean
traces; the sampler modules are unchanged. Raw traces, source snapshots and
replica ACF caches are local-only under
simulation_data/fortran_sm_comparison_20260914_v3 and are absent from the older
transfer ZIP. Failed build snapshots are also retained.
