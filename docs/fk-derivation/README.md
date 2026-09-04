# Covariance-to-Feynman--Kac derivation

This note derives the deterministic Marchenko--Pastur/Feynman--Kac (MP/FK)
approximation used for the autocorrelation function and integrated
autocorrelation time of the population mean in differential-evolution (DE)
ensemble MCMC.

The derivation follows the hierarchy

\[
\text{DE moves}
\longrightarrow
\text{small-jump diffusion}
\longrightarrow
\text{common-covariance closure}
\longrightarrow
\text{covariance spectrum and eigenvector rotations}
\longrightarrow
\text{Feynman--Kac label process}
\longrightarrow
\text{deterministic MP operator}
\longrightarrow
\text{spectral decomposition}.
\]

The result is an analytical prediction for the *shape* of the slow
population-mean ACF. Sampler-specific proposal and acceptance factors enter
only through the clock that maps Markov-chain sweeps to dimensionless FK time.

## 1. Model hierarchy and scope

Consider \(L>d\) particles \(X_i\in\mathbb R^d\) targeting independent
standard Gaussians. A DE proposal for particle \(i\) is

\[
X_i'=X_i+z(X_j-X_k),
\]

where \(j\) and \(k\) are distinct partners different from \(i\). We study one
coordinate of the population average

\[
\bar X=\frac1L\sum_{i=1}^L X_i.
\]

There are two important approximations before the analytical MP/FK operator is
reached:

1. The discrete Metropolis chain is replaced by its small-jump diffusion.
2. The particle-dependent leave-one-out mobility of exact small-jump DE is
   replaced by one common centered population covariance.

The second step is a closure, not an identity. At finite \(L\), exact DE does
not close in a single covariance matrix. The closure is expected to become
accurate at large \(d,L\) with fixed \(q=d/L<1\), but it is not uniform in the
hard-edge regime \(L-d=O(1)\).

## 2. Reversible common-covariance diffusion

Define centered particles and their empirical covariance by

\[
Y_i=X_i-\bar X,
\qquad
C=\frac1L\sum_{i=1}^L Y_iY_i^{\mathsf T}.
\]

The schematic common-covariance Langevin equation is

\[
dX_i=-\gamma^2CX_i\,dt+\sqrt{2\gamma^2C}\,dW_i.
\]

Because \(C\) depends on the particle positions, the reversible Itô equation
also contains the mobility-divergence drift. For the centered covariance,

\[
\nabla_{X_i}\!\cdot C=\frac{d+1}{L}Y_i,
\]

so the reversible common-covariance closure is

\[
\boxed{
dX_i=
\left[-\gamma^2CX_i+\gamma^2\frac{d+1}{L}Y_i\right]dt
+\sqrt{2\gamma^2C}\,dW_i.
}
\]

The divergence terms sum to zero because \(\sum_iY_i=0\). Consequently, the
population mean obeys

\[
\boxed{
d\bar X=-\gamma^2C\bar X\,dt
+\sqrt{\frac{2\gamma^2C}{L}}\,dW_0,
}
\]

where \(W_0=L^{-1/2}\sum_iW_i\) is a standard \(d\)-dimensional Brownian
motion. Thus the same covariance eigenvalue is both the mobility and the OU
relaxation rate of a mean-process component.

## 3. Covariance-matrix SDE

Let \(Y\) denote the \(d\times L\) matrix with columns \(Y_i\), and let

\[
P=I_L-\frac1L\mathbf 1\mathbf 1^{\mathsf T}
\]

be the centering projection. The deviation process can be written as

\[
dY=
\left[-\gamma^2C+\gamma^2\frac{d+1}{L}I_d\right]Y\,dt
+\sqrt{2\gamma^2C}\,dW\,P.
\]

Applying Itô's formula to \(C=YY^{\mathsf T}/L\) gives

\[
dC=\frac1L\left(dY\,Y^{\mathsf T}+Y\,dY^{\mathsf T}
+dY\,dY^{\mathsf T}\right).
\]

Since \(\operatorname{tr}P=L-1\), the quadratic-variation term contributes

\[
\frac1L dY\,dY^{\mathsf T}
=2\gamma^2\frac{L-1}{L}C\,dt.
\]

Combining the drift and noise terms yields the autonomous symmetric-matrix
diffusion

\[
\boxed{
dC=
2\gamma^2\left[\frac{L+d}{L}C-C^2\right]dt
+\sqrt{\frac{2\gamma^2}{L}}
C^{1/2}(dB+dB^{\mathsf T})C^{1/2},
}
\]

where the entries of \(B\) are independent standard Brownian motions.

The stationary covariance has the centered Wishart representation

\[
C\overset{\mathrm{stat}}{=}\frac1LZZ^{\mathsf T},
\qquad
Z\in\mathbb R^{d\times(L-1)},
\qquad
Z_{ai}\sim N(0,1).
\]

At finite dimension, the appropriate centered parameters are therefore

\[
n=L-1,
\qquad
q_c=\frac{d}{L-1},
\qquad
k=(L-1)-d.
\]

The ordered stationary eigenvalue density is

\[
p(\lambda)\propto
\prod_{i=1}^d\lambda_i^{(L-d-2)/2}
\exp\left(-\frac L2\sum_i\lambda_i\right)
\prod_{i<j}(\lambda_j-\lambda_i).
\]

## 4. Eigenvalue and eigenvector dynamics

Diagonalize the covariance as

\[
C=O\Lambda O^{\mathsf T},
\qquad
\Lambda=\operatorname{diag}(\lambda_1,\ldots,\lambda_d).
\]

Standard perturbation theory for symmetric matrix diffusions gives

\[
\begin{aligned}
d\lambda_i={}&
2\gamma^2
\left[\frac{L+d}{L}\lambda_i-\lambda_i^2\right]dt\\
&+\frac{4\gamma^2}{L}
\sum_{j\ne i}\frac{\lambda_i\lambda_j}{\lambda_i-\lambda_j}\,dt
+\sqrt{\frac{8\gamma^2}{L}}\lambda_i\,d\beta_i.
\end{aligned}
\]

The singular drift is the real-Wishart/Dyson eigenvalue repulsion. In log
eigenvalues \(u_i=\log\lambda_i\), the same process has the reversible form

\[
du_i=
\frac{4\gamma^2}{L}\frac{\partial\log p_u}{\partial u_i}\,dt
+\sqrt{\frac{8\gamma^2}{L}}\,d\beta_i,
\]

where

\[
p_u(u)=p_\lambda(e^u)\prod_i e^{u_i}.
\]

This log-eigenvalue diffusion is used in the reversible dynamic finite-\(d\)
spectral closure.

The off-diagonal covariance noise rotates the eigenvectors. If
\(d\Omega_{ij}\) is the infinitesimal rotation between eigendirections \(i\)
and \(j\), first-order perturbation theory gives

\[
d\Omega_{ij}\simeq\frac{dC_{ij}}{\lambda_j-\lambda_i}.
\]

The off-diagonal quadratic variation of the matrix SDE is

\[
d\langle C_{ij},C_{ij}\rangle
=\frac{4\gamma^2}{L}\lambda_i\lambda_j\,dt,
\]

and hence

\[
d\langle\Omega_{ij},\Omega_{ij}\rangle
=\frac{4\gamma^2}{L}
\frac{\lambda_i\lambda_j}{(\lambda_i-\lambda_j)^2}\,dt.
\]

The corresponding response-weight hopping rate is therefore

\[
\boxed{
r_{ij}=\frac{4\gamma^2}{L}
\frac{\lambda_i\lambda_j}{(\lambda_i-\lambda_j)^2}.
}
\]

This is the origin of the exact finite-label angular prefactor \(4/L\). It is
not a fitted parameter.

## 5. Population-mean propagator

Conditional on a covariance history, the deterministic part of the mean
process has propagator

\[
\dot U_t=-\gamma^2C_tU_t,
\qquad
U_0=I_d.
\]

The additive mean noise after time zero is independent of \(\bar X(0)\), so the
normalized mean-process ACF is

\[
R(t)=\frac1d\,\mathbb E\operatorname{tr}U_t.
\]

If the covariance matrices at different times commuted, a response component
would simply decay as

\[
\exp\left[-\gamma^2\int_0^t\lambda_i(s)\,ds\right].
\]

They do not commute because their eigenvectors rotate. Angular Brownian motion
transfers response weight among the instantaneous eigenvalue labels.

## 6. Feynman--Kac label process

Let \(w_i(t)\) be the surviving response weight carried by eigenvalue label
\(i\). Averaging over the angular Brownian motion gives

\[
\boxed{
\dot w_i=
\sum_{j\ne i}r_{ij}(w_j-w_i)
-\gamma^2\lambda_iw_i,
\qquad
w_i(0)=\frac1d.
}
\]

The hopping term conserves total weight, while the local OU relaxation kills
weight at rate \(\gamma^2\lambda_i\). The ACF is

\[
R(t)=\sum_iw_i(t).
\]

Equivalently, if \(I_t\) is the label process with rates \(r_{ij}\), then

\[
\boxed{
R(t)=
\mathbb E\left[
\exp\left(-\gamma^2\int_0^t\lambda_{I_s}(s)\,ds\right)
\right].
}
\]

This is the Feynman--Kac representation.

## 7. Finite-spectrum killed Hamiltonian

For a fixed spectrum, define the label generator \(Q\) by

\[
Q_{ij}=r_{ij}\quad(i\ne j),
\qquad
Q_{ii}=-\sum_{j\ne i}r_{ij}.
\]

The killed Hamiltonian is

\[
H=-Q+\gamma^2\operatorname{diag}(\lambda).
\]

Its matrix entries are

\[
H_{ij}=-r_{ij}\quad(i\ne j),
\qquad
H_{ii}=\gamma^2\lambda_i+\sum_{j\ne i}r_{ij}.
\]

The operator is symmetric and positive definite because

\[
v^{\mathsf T}Hv
=\gamma^2\sum_i\lambda_iv_i^2
+\sum_{i<j}r_{ij}(v_i-v_j)^2>0.
\]

The frozen-spectrum ACF and its one-sided integral are

\[
R(t)=\frac1d\mathbf1^{\mathsf T}e^{-tH}\mathbf1,
\]

\[
\int_0^\infty R(t)\,dt
=\frac1d\mathbf1^{\mathsf T}H^{-1}\mathbf1.
\]

Factoring \(H=\gamma^2\widehat H\) separates the sampler clock from the
spectral shape.

## 8. Deterministic Marchenko--Pastur limit

Take \(d,L\to\infty\) with

\[
q=\frac dL=\frac1{1+\delta_L}<1
\]

fixed. The difference between \(L\) and the centered degrees of freedom
\(L-1\) is then subleading. The empirical spectrum converges to the
Marchenko--Pastur density

\[
\rho_q(\lambda)=
\frac{\sqrt{(\lambda_+-\lambda)(\lambda-\lambda_-)}}
{2\pi q\lambda},
\qquad
\lambda_\pm=(1\pm\sqrt q)^2.
\]

The finite-label sum becomes

\[
\frac4L\sum_j
\longrightarrow
4q\int\rho_q(\eta)\,d\eta.
\]

After \(\gamma^2\) is factored out, the continuum killed operator is

\[
\boxed{
(\widehat H_qf)(\lambda)
=\lambda f(\lambda)
+4q\int\rho_q(\eta)
\frac{\lambda\eta}{(\lambda-\eta)^2}
[f(\lambda)-f(\eta)]\,d\eta.
}
\]

It is self-adjoint and positive in \(L^2(\rho_q)\). Its quadratic form is

\[
\begin{aligned}
\langle f,\widehat H_qf\rangle_{\rho_q}
={}&\int\rho_q(\lambda)\lambda f(\lambda)^2\,d\lambda\\
&+2q\iint\rho_q(\lambda)\rho_q(\eta)
\frac{\lambda\eta}{(\lambda-\eta)^2}
[f(\lambda)-f(\eta)]^2\,d\lambda\,d\eta.
\end{aligned}
\]

The universal dimensionless one-sided IAT is

\[
\boxed{
\Theta(q)=
\langle1,\widehat H_q^{-1}1\rangle_{\rho_q}.
}
\]

At this stage the moving finite-\(d\) eigenvalues have been replaced by their
deterministic equilibrium density. This self-averaging step is valid at fixed
positive \(\delta_L\) in the large-\(d\) limit, but it is not uniform when
\(k=(L-1)-d=O(1)\).

## 9. Numerical symmetrization and diagonalization

The MP support is parameterized as

\[
\lambda(\theta)=1+q-2\sqrt q\cos\theta,
\qquad
0\leq\theta\leq\pi.
\]

Under this transformation,

\[
\rho_q(\lambda(\theta))\,d\lambda
=\frac{2\sin^2\theta}{\pi\lambda(\theta)}\,d\theta,
\]

which removes both square-root endpoint singularities. Gauss--Legendre
quadrature in \(\theta\) gives eigenvalue nodes \(\lambda_i\) and normalized
probability masses \(\mu_i\).

The direct quadrature representation of \(\widehat H_q\) is self-adjoint in
the weighted inner product

\[
\langle f,g\rangle_\mu=\sum_i\mu_if_ig_i.
\]

Let \(D_\mu=\operatorname{diag}(\mu_1,\ldots,\mu_N)\). The similarity
transformation

\[
S=D_\mu^{1/2}\widehat H_qD_\mu^{-1/2}
\]

produces a real symmetric matrix. Its entries are

\[
S_{ij}=-\sqrt{\mu_i\mu_j}\,
4q\frac{\lambda_i\lambda_j}{(\lambda_i-\lambda_j)^2},
\qquad i\ne j,
\]

with the corresponding hopping sums and killing term \(\lambda_i\) on the
diagonal.

Diagonalize

\[
Sv_n=E_nv_n,
\qquad
b_n=v_n^{\mathsf T}\sqrt\mu.
\]

The dimensionless ACF is then

\[
\boxed{
R(s)=\sum_n b_n^2e^{-E_ns},
\qquad s=\gamma^2t,
}
\]

and

\[
\boxed{
\Theta(q)=\sum_n\frac{b_n^2}{E_n}
=\sqrt\mu^{\mathsf T}S^{-1}\sqrt\mu.
}
\]

The implementation calculates \(\Theta\) in two independent ways:

1. a Cholesky solve of \(Sx=\sqrt\mu\);
2. the complete spectral sum \(\sum_nb_n^2/E_n\).

Their relative discrepancy is normally near machine precision.

## 10. Critical hard-edge behavior

As \(q\to1\), introduce the hard-edge coordinate

\[
x=\sqrt\lambda.
\]

The MP measure has a finite nonzero density in \(x\), and the low FK energy
scales as

\[
E\sim x.
\]

For the population-mean observable, the overlap with these low-energy states
does not vanish. Hence the observable-weighted density approaches a constant,

\[
\frac{dN_1}{dE}\longrightarrow\text{constant},
\]

which gives

\[
R(s)\sim\int_0^\infty e^{-Es}\,dE\sim s^{-1}.
\]

For \(q<1\), the lower MP edge is

\[
\lambda_-=(1-\sqrt q)^2,
\]

so the effective low-energy cutoff is

\[
E_{\min}\sim\sqrt{\lambda_-}=1-\sqrt q=O(\delta_L).
\]

The \(s^{-1}\) regime therefore persists until
\(s=O(\delta_L^{-1})\), after which the finite gap produces an exponential
cutoff. Integrating the intermediate tail gives

\[
\boxed{
\Theta(q)\sim A\log\frac1{\delta_L}+B.
}
\]

## 11. Mapping back to the DE sampler clock

Use the high-dimensional DE scaling

\[
z=\frac{\ell}{\sqrt{2d}}.
\]

At stationarity, one proposed coordinate increment has variance

\[
\operatorname{Var}\{z(X_j-X_k)\}=\frac{\ell^2}{d}.
\]

The asymptotic Gaussian-target acceptance probability is

\[
a_{\mathrm{DE}}(\ell)=2\Phi(-\ell/2).
\]

Matching the accepted squared displacement to the Langevin convention gives

\[
2\gamma_{\mathrm{DE}}^2
=\frac{\ell^2a_{\mathrm{DE}}(\ell)}{d},
\qquad
\gamma_{\mathrm{DE}}^2
=\frac{\ell^2a_{\mathrm{DE}}(\ell)}{2d}.
\]

Here one discrete time step is one ordered population sweep, so every walker
receives one proposal per step. The continuum \(\Theta\) is a one-sided
integral, whereas the manuscript and direct simulations use the two-sided
discrete IAT

\[
\tau=1+2\sum_{t\geq1}R(t).
\]

On the slow diffusive scale,

\[
\tau_{\mathrm{DE}}\simeq\frac{2}{\gamma_{\mathrm{DE}}^2}\Theta(q),
\]

and therefore

\[
\boxed{
\frac{\tau_{\mathrm{DE}}}{d}
=\frac{4}{\ell^2a_{\mathrm{DE}}(\ell)}\Theta(q).
}
\]

Thus \(\Theta(q)\) is the universal spectral-shape prediction, while
\(\ell^2a_{\mathrm{DE}}(\ell)\) is only a sampler-clock factor.

## 12. Validity and failure modes

The deterministic MP/FK curve relies on all of the following:

- a small-jump diffusion approximation to discrete Metropolis DE;
- replacement of particle-dependent leave-one-out covariances by one common
  covariance;
- large \(d,L\) at fixed \(q=d/L<1\);
- self-averaging of the covariance spectrum;
- separation of the sampler clock from the spectral shape;
- negligible leading correlations between acceptance decisions and the slow
  spectral sector.

At finite centered dimension, the useful diagnostic is

\[
k=(L-1)-d=d\,\delta_L-1.
\]

When \(k=O(1)\), hard-edge/Bessel fluctuations are leading and the
deterministic MP replacement is not controlled. The minimal case \(L=d+1\)
has \(k=0\) and is additionally non-ergodic for DE: every DE proposal is an
affine shear that preserves the oriented volume of the population simplex.

The approximation should recover at fixed positive \(\delta_L\) as \(d\)
increases, because then \(k=d\delta_L-1\) grows. This fixed-\(\delta_L\)
limit must be distinguished from the hard-edge double scaling
\(L-d=O(1)\).

## Implementation

- [`src/HardEdgeFK.jl`](../../src/HardEdgeFK.jl) constructs and solves the
  deterministic MP/FK operator and the frozen finite-spectrum operator.
- [`scripts/run_universal_curve.jl`](../../scripts/run_universal_curve.jl)
  generates the universal \(\Theta(q)\) curve and sampler-clock predictions.
- [`scripts/simulate_dynamic_hard_edge_fk.jl`](../../scripts/simulate_dynamic_hard_edge_fk.jl)
  evolves the reversible finite-\(d\) Wishart eigenvalue closure together with
  its FK weights.
- [`docs/PROJECT_CONTEXT.md`](../PROJECT_CONTEXT.md) summarizes the model
  hierarchy, empirical comparisons, and current limitations.
- [`reference/Dreambusta_part_I-2.pdf`](../../reference/Dreambusta_part_I-2.pdf)
  contains the original DE/SM definitions, population-mean IAT convention,
  and empirical scaling problem.
