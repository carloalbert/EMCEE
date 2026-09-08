# Mathematical audit of “Scaling of Interactive Particle Samplers”

Reviewed 7 September 2026 against the 527-line Overleaf source after insertion of Fig. 1, at https://www.overleaf.com/project/67092d921423f781edd16d71. Locations below refer to that source, not PDF line numbers. This is a review of correctness and evidential support, not a replacement mathematical account or a prose-polishing pass. The manuscript was not edited during this review. The repository's root README remains its current mathematical account.

The common-covariance Gaussian SDE, its covariance SDE, and the finite angular hopping prefactor are consistent. The main corrections concern the aspect ratio, IAT/clock normalization, the status of the closure approximation, and explanations of non-Gaussian mixing. Several empirical conclusions also need narrower scope.

## 1. Definite normalization errors in the universal-curve derivation

**Source lines 395–426.** Three displayed conventions need to be made consistent.

1. The text defines `q=L/d>1`, but the Hamiltonian contains the prefactor `4 gamma² q`. Summing the finite rates `4 gamma²/L` over `d` labels gives `4 gamma² d/L`. Therefore use

   \[
   q=d/L=(1+l)^{-1}<1,
   \qquad
   \lambda_\pm=(1\pm\sqrt q)^2,
   \]

   with the probability-normalized MP density on this support. Alternatively retain `q=L/d`, replace the prefactor by `4 gamma²/q`, and use the corresponding inverse-aspect-ratio MP convention throughout.

2. The manuscript defines a **two-sided discrete** IAT earlier, but writes

   \[
   \tau=\langle1,H^{-1}1\rangle.
   \]

   This resolvent is the **one-sided continuous** integral. With time in population sweeps, the slow-diffusion approximation is

   \[
   \tau\simeq2\langle1,H^{-1}1\rangle
   =\frac{2\Theta}{\gamma^2},\qquad
   \Theta=\langle1,\widehat H^{-1}1\rangle,\quad H=\gamma^2\widehat H.
   \]

   For the surrogate ACF sampled at integer times, the exact discrete expression is instead

   \[
   \tau=\langle1,\coth(H/2)1\rangle,
   \]

   whenever the relevant integrals converge. This reduces to the preceding formula at small decay rates. It is not an exact formula for the original Metropolis chain.

3. The printed mobility `2.38² Phi(-2.38/2)/(2d)` evaluates to **0.331433/d**, not 0.66/d. The intended standard Gaussian diffusion calibration is

   \[
   a_{\rm DE}=2\Phi(-2.38/2)=0.2340464,
   \quad
   \gamma_{\rm DE}^2=\frac{2.38^2a_{\rm DE}}{2d}
   =\frac{2.38^2\Phi(-2.38/2)}d
   =\frac{0.6628662}d.
   \]

Together these give

\[
G(l)=\tau_{\rm DE}/d\simeq3.01720019\,\Theta((1+l)^{-1}).
\]

**Effect on Fig. 1:** the new figure's analytical-curve implementation already uses this corrected aspect ratio and normalization. These manuscript errors do not require rescaling the new figure. The two factor-of-two errors can cancel in an IAT calculation if both are used, but would still give the wrong time-dependent ACF.

The standard diffusion speed and 0.234 limit originate in a specified high-dimensional product-target setting; they are not universal finite-dimensional identities. See [Roberts, Gelman and Gilks (1997)](https://faculty.wcas.northwestern.edu/lchrist/course/Gerzensee_2011/The%20Annals%20of%20Applied%20Probability%201997%20Roberts.pdf).

## 2. The covariance calculation is correct, but is a model closure

**Source lines 320–424.** For the proposed common-covariance Gaussian diffusion, direct differentiation gives

\[
\operatorname{div}_{X_i} C=\frac{d+1}{L}(X_i-\bar X).
\]

Thus the additional drift is the mobility-divergence term needed for reversibility with respect to the Gaussian product law. Merely choosing an Itô interpretation of state-dependent noise does not automatically specify this drift.

Centering the noise gives its covariance factor `(L-1)/L`. Applying Itô's formula yields exactly the stated equation

\[
dC=2\gamma^2\left[\frac{L+d}{L}C-C^2\right]dt
+\sqrt{\frac{2\gamma^2}{L}}\,C^{1/2}(dB+dB^T)C^{1/2}.
\]

The off-diagonal increment in the eigenbasis has variance `4 gamma² lambda_a lambda_b dt/L`. Hence

\[
r_{ab}=\frac{4\gamma^2}{L}
\frac{\lambda_a\lambda_b}{(\lambda_a-\lambda_b)^2}
\]

is correct. Write the short-time expectation **conditional on the current covariance**, since its eigenvalues are random; use `r_ab dt+o(dt)` unless a stronger remainder is established. Define the Brownian normalization when changing from `dB+dB^T` to a single symbol in the calculation.

The mean propagator identity also holds in this model: at Gaussian product equilibrium, the initial mean is independent of the deviations, the deviations evolve autonomously, and their driving noise is orthogonal to the mean noise. Those facts justify conditioning on the covariance history. A linear mean equation with an arbitrary random covariance would not suffice by itself.

**The missing qualification is the connection to the actual samplers.** In the fixed-dimension small-jump DE limit, the exact partner mobility is

\[
M_i=\frac1{L-2}\sum_{j\ne i}(X_j-\bar X_{-i})(X_j-\bar X_{-i})^T
=\frac L{L-2}C-\frac L{(L-1)(L-2)}Y_iY_i^T,
\quad Y_i=X_i-\bar X.
\]

The diffusion has mobility `z² M_i`; its Gaussian drift is `-z² M_i X_i`. Since `M_i` excludes `X_i`, its divergence in that walker is zero. Replacing all these mobilities by `C` and supplying the reversible correction produces a different finite-ensemble diffusion.

For SM, even the unweighted partner geometry is

\[
E_j[(X_i-X_j)(X_i-X_j)^T\mid X]
=\frac L{L-1}(C+Y_iY_i^T).
\]

Acceptance weighting introduces further structure. Neither identity establishes that the two samplers have identical spectral dynamics up to one clock constant.

The defensible chain of reasoning is: propose the common-covariance approximation; derive its covariance and angular dynamics; introduce the MP continuum closure; then test the resulting curve against discrete sampler data. Deterministic convergence of the empirical eigenvalue density alone is not a proof that the gap-sensitive angular generator converges, or that eigenvalue dynamics may be neglected over all relevant correlation times.

At finite size the stationary centered covariance is `ZZ^T/L` with `L-1` Gaussian columns. Use `q_c=d/(L-1)` and hard-edge excess `k=L-1-d` when discussing finite-size corrections. The fixed-positive-l limit and fixed-k limit are different; the latter cannot be justified by simply freezing an MP spectrum.

## 3. “Universal” needs an asymptotic and observable-specific scope

**Source lines 291–309 and conclusion line 508.** The derivation concerns a Gaussian target and the population mean of a linear coordinate. Affine invariance extends the Gaussian statement to nonsingular affine transforms, not to arbitrary target shapes or observables. Existence of one observable's IAT does not imply a spectral gap, and neither condition alone yields this Gaussian closure for non-Gaussian targets.

The 42-point Fig. 1 data also resolve finite-dimension differences. At `l=1`, independently simulated SM/DE IAT ratios are:

| d | SM/DE ratio | Approximate standard error |
|---|---:|---:|
| 10 | 3.8883 | 0.0879 |
| 30 | 4.2602 | 0.1288 |
| 100 | 4.5979 | 0.0793 |

These are calculated from `outputs/figure1_20260907/points.csv`, using the replica-based errors and first-order independent-ratio propagation. They are not a formal goodness-of-fit test. The fixed plotted clock `c_SM=4.5302894` was calibrated using the `d=100, l=1,2` data; agreement at those calibration points is not independent validation. The evidence supports an approximate high-dimensional collapse with finite-dimension corrections, not an exact common curve across all displayed dimensions.

The chosen `a=1+2.151/sqrt(d)` is correctly attributable to the numerical ESJD optimization in [Chen, Section 3.5](https://arxiv.org/html/2505.02987v3). It is an asymptotic tuning prescription, not a demonstrated optimizer of the finite-ensemble population-mean IAT.

Likewise, “best scaling any random-walk Metropolis can achieve” requires a specified algorithm/target/observable class and cost unit. The standard optimal-scaling result does not establish a lower bound over every algorithm called random-walk Metropolis. The practical claim that additional particles offer no value beyond `l≈10` needs a cost convention: sweeps, target evaluations, wall time, and available parallelism give different comparisons.

## 4. The bimodal mode-switching explanation is incorrect

**Source lines 452–456.** Let the mode centers be `mu_A` and `mu_B`, separated by `D=mu_B-mu_A`, and consider narrow modes.

For DE, a walker near `mu_A` and an appropriately ordered pair from opposite modes propose

\[
X'\simeq\mu_A+zD.
\]

At `z=1.19` the displacement from the destination center is `0.19D`. Thus cross-mode acceptance is **not independent of separation**. With equal isotropic widths, the destination Gaussian contribution to the center-proposal acceptance behaves as

\[
\exp[-0.19^2\|D\|^2/(2\sigma^2)]
\]

at large separation. For separations `10,20,50` standard deviations this factor is approximately `0.164`, `7.32e-4`, and `2.53e-20`. This is a concrete counterexample to the distance-independent claim, not an estimate for the paper's unspecified mixture parameters. Partner-selection probability `w(1-w)` must be distinguished from the probability of an accepted mode switch. A multiplier `z=1` has different geometry.

For SM with the partner near `mu_B`,

\[
X'\simeq\mu_B+z(\mu_A-\mu_B)=\mu_A+(1-z)D.
\]

Reaching the partner's mode from these centers requires `z≈0`. With `z≥1/a`, the proposal remains at least `||D||/a` from that center. Also:

- the range of `z-1` is **`[1/a-1,a-1]`**, not `[1/a,a]`;
- the opposite-mode probability is `w` or **`1-w`**, not `w-1`;
- in high dimension, both the DE multiplier and the SM **increment multiplier** `z-1` are `O(d^-1/2)`. Concentration of SM's `z` around one means a small displacement; it does not establish improved mode switching.

The proposal formulas and stretch acceptance rule are consistent with [Goodman and Weare](https://cims.nyu.edu/~weare/papers/d13.pdf). The corrections above follow directly from those formulas.

**Source line 457:** a small slow ACF component does not identify occasional complete mode collapse as its cause. Verify that interpretation with the mode-occupancy time series and durations of all-in-one-mode events. Two exponential fits likewise do not, by themselves, identify two isolated transition eigenmodes.

## 5. Rosenbrock: correct density, incorrect geometric explanation, unproved tails

**Source lines 483–495.** The density and exact sampler are correctly normalized: the change of variables `(x_1,x_2) -> (x_1,x_2-x_1²)` has unit Jacobian and yields independent Gaussian variables.

The parabola's ordinary geometric curvature is

\[
\kappa(x)=\frac2{(1+4x^2)^{3/2}},
\]

which is bounded and tends to zero. The relevant difficulty is the narrowing transverse scale, approximately `sigma_2/sqrt(1+4x²)`, and the growing transverse Hessian of the negative log density. If “curvature” means the Hessian, that distinction needs to be explicit.

There is a direct argument for **fixed, symmetric, absolutely continuous additive random-walk proposals**. At `(x,x²)`, an increment `(u,v)` changes log density by

\[
-\frac{(x-\mu_1)u+u^2/2}{\sigma_1^2}
-\frac{(v-2xu-u^2)^2}{2\sigma_2^2}.
\]

For every fixed `u≠0`, this tends to minus infinity as `|x|` grows. Bounded convergence gives acceptance tending to zero; continuity supplies positive-target-measure neighborhoods. The rejection-probability obstruction therefore rules out geometric ergodicity for this proposal class. The obstruction is stated and used in [Roberts and Tweedie, Section 4.2](https://www2.stat.duke.edu/~scs/Courses/Stat376/Papers/ConvergeRates/GeneralState/RobertsTweedie1996.pdf).

This argument is not a proof for the state-dependent DE/SM full-ensemble transition. That requires a separate argument on ensemble state space. Nor does non-geometric ergodicity establish a power law for a particular observable, much less its exponent or an ordering of DE and SM tail exponents.

The observed long-lag comparison may be reported as empirical behavior over the measured lag range. Establishing asymptotic powers needs parameter provenance, fit ranges, uncertainty, longer-run/window stability, and comparison against competing decay forms. The explanation by higher ridge acceptance needs conditional-acceptance evidence. The burn-in advantage needs nonstationary-start experiments; equilibrium ACFs cannot establish it.

## 6. Autocorrelation and equilibrium qualifications

**Source line 83:** invariance of the product target establishes simultaneous walker independence **at product equilibrium**, not independence between trajectories, and not convergence from every initial ensemble. Ergodicity is a separate requirement. A degenerate affine hull remains an obstruction for affine-combination moves.

**Variance/IAT derivation, source approximately 180–221:** with `c_t=Cov(F_0,F_t)`, the exact stationary finite-sample formula is

\[
\operatorname{Var}\left(N^{-1}\sum_{i=1}^N F_i\right)
=\frac1N\left[c_0+2\sum_{t=1}^{N-1}(1-t/N)c_t\right].
\]

The asserted `O(N^-2)` remainder requires additional decay, for example `sum t|c_t|<infinity`. Stationarity alone is insufficient; absolute summability gives the leading asymptotic variance with an `o(N^-1)` remainder. This qualification matters when discussing long tails.

The identity `tau=bar_tau+(L-1)kappa` is correct when kappa is the **average over ordered distinct walker pairs** of their integrated cross-correlation. Claiming it is the same for any pair needs a symmetry argument for the update schedule. A fixed ordered sweep does not automatically have the same path-level permutation symmetry as a randomized schedule. Defining the pair average makes the identity valid without that assumption.

The population-mean IAT is the appropriate quantity for estimating the variance of an average over all walkers. Calling it “unbiased” should not imply that a finite-window estimated IAT is unbiased. Similarly, lower variance of the average single-walker estimator is an empirical observation, not a general theorem. Negligibility of the cross-walker correction needs a specified large-L regime and measurements of that correction.

**Source line 221:** one observable's IAT does not determine burn-in. For a two-coordinate chain with an independent fast first coordinate and arbitrarily slow second coordinate, the first coordinate can have IAT one while the full chain takes arbitrarily long to equilibrate. Burn-in depends on initialization and slow modes; even a relaxation time is not generally an initialization-independent multiple of one IAT.

## 7. Remaining empirical checks and suggested order of correction

The bimodal mixture weights, centers and widths are missing, as are the definitive Rosenbrock parameter values and observable specification. Those are required to verify that the plotted experiments correspond to the written distributions. The appendix's computational details remain incomplete. Consequently this audit does not certify the non-Gaussian numerical figures or their tail fits.

First correct the aspect-ratio and clock/IAT equations. Next state the model hierarchy and limit assumptions explicitly. Then replace the bimodal explanation and separate the Rosenbrock rejection result from empirical tail observations. Finally qualify the equilibrium, IAT and universality claims, and supply the missing experiment metadata. These are substantive corrections; prose polishing can follow afterward.
