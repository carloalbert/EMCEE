# Population-mean ACF with moving Gaussian hard-edge eigenvalues

Derived 2026-09-08. This note supports section 7 of the root README. It concerns
the reversible common-covariance Gaussian diffusion and its dynamic spectral
representation, not an exact finite-population DE or SM theorem.

## Result and qualifications

In the regime where the lowest continuum of the joint Feynman--Kac (FK)
operator controls the mean ACF, a generic nonresonant, single-small-eigenvalue
channel gives

\[
R_{\rm edge}(t)\sim B\,t^{-3/2}e^{-E_*t},\qquad
E_*={\gamma^2(L-d)^2\over4L}.
\]

The exponent is derived from the *observable-weighted spectrum of the joint
operator*. It is not obtained by multiplying the mean ACF by the ACF of the
smallest eigenvalue. The latter two-point correlation alone does not determine
the FK path functional.

The threshold calculation below is an asymptotic channel calculation. The
square-root spectral density additionally assumes regular, nonresonant
matching to the other eigenvalues and labels, and nonzero observable overlap.
It does not constitute a full multichannel spectral theorem. A discrete mode
below this continuum, if present, instead controls the ultimate tail. Exact
operator identities below exclude spectrum below E_* for L-d=1,2 and provide
a variational obstruction to claiming this continuum tail as the leading
answer for every fixed L-d.

## 1. Conventions and the correct operator

Set m=L-d=d*l, k=(L-1)-d=m-1, a=m/2, and D=4*gamma^2/L. The stationary
centered covariance is C=ZZ^T/L, with Z a d by (L-1) standard real Gaussian
matrix. Its ordered eigenvalue law is

\[
p(\lambda)\propto\prod_i\lambda_i^{a-1}
e^{-L\sum_i\lambda_i/2}\prod_{i<j}(\lambda_j-\lambda_i).
\]

For the normalized stationary population-mean ACF,

\[
R(t)=\langle 1,e^{-t\mathcal H}1\rangle,
\quad\mathcal H=-\mathcal L_\Lambda-Q+V,
\quad V_i=\gamma^2\lambda_i,
\]

where the inner product is expectation under p times the uniform label
measure 1/d. The label jump rates are

\[
r_{ij}=D\frac{\lambda_i\lambda_j}{(\lambda_i-\lambda_j)^2}.
\]

Equivalently,

\[
R(t)=\mathbb E\exp\left[-\gamma^2\int_0^t
\lambda_{I_s}(s)\,ds\right].
\]

The fixed-spectrum operator lacks -L_Lambda. Adding this differential
operator couples to the same eigenvalues already appearing in Q and V;
it is not an independent tensor factor.

## 2. The isolated small-eigenvalue channel

Put u=log(lambda_1), with the other eigenvalues positive and separated from
zero. The exact log-coordinate diffusion has the asymptotics

\[
\mathcal L_u=D\{\partial_u^2+[a+O(e^u)]\partial_u\},
\qquad p_u\propto e^{au}[1+O(e^u)].
\]

For label 1, both killing and escape rates vanish as u tends to -infinity:

\[
V_1=O(e^u),\qquad
\sum_{j>1}r_{1j}=D e^u\sum_{j>1}\lambda_j^{-1}+O(e^{2u}).
\]

The remaining-eigenvalue stationary density in this limit acquires an extra
factor product(lambda_j), from repulsion against lambda_1. Its reversible
generator has a zero-energy stationary transverse mode. Thus it adds no
constant to the lowest channel threshold.

Conjugating by sqrt(p_u), the longitudinal part becomes

\[
\widetilde{\mathcal H}_{\rm edge}
=-D\partial_u^2+\frac{Da^2}{4}+O(e^u),
\qquad E_*=\frac{Da^2}{4}=\frac{\gamma^2m^2}{4L}.
\]

This is the log-diffusion/Schrodinger transformation used for exponential
Brownian functionals; see Matsumoto and Yor, section 8:
https://arxiv.org/abs/math/0511517. The application to this joint operator and
the conditions on its leading ACF are the derivation here, not a theorem
quoted from that source.

## 3. Why the continuum contribution has power 3/2

With regular nonresonant scattering from the bulk, the delta-in-wavenumber normalized
state at finite u is proportional to h as h tends to zero, where
E=E_*+D*h^2. The transformed observable sqrt(p) is localized in this channel.
With nonzero leading overlap,

\[
|\langle\sqrt p,\psi_h\rangle|^2\sim c h^2,
\quad
R_{\rm edge}(t)\sim c e^{-E_*t}
\int_0^\infty h^2e^{-Dh^2t}\,dh
=\frac{c\sqrt\pi}{4(Dt)^{3/2}}e^{-E_*t}.
\]

Equivalently the weighted density is proportional to sqrt(E-E_*).
A zero-energy resonance changes the small-h overlap and can give power 1/2
instead. An additional overlap cancellation can increase the power.

An elementary model makes the cancellation responsible for power 3/2
explicit. Replace matching to the bulk by absorption at y=0, with y=-u>0.
The conjugated heat kernel is

\[
K_t(y,z)=\frac{e^{-E_*t}}{\sqrt{4\pi Dt}}
\left[e^{-(y-z)^2/(4Dt)}-e^{-(y+z)^2/(4Dt)}\right].
\]

At fixed y,z, the bracket is yz/(Dt)+O(t^-2), adding one inverse power of
time to the free heat-kernel power 1/2. This illustrates the channel law;
absorption at a sharp wall is a matching approximation, not the full model.

The general spectral answer allows both point and continuous spectrum:

\[
R(t)=\sum_{E_j<E_*}b_j^2e^{-E_jt}
+B t^{-3/2}e^{-E_*t}[1+o(1)]+\cdots.
\]

Calling the continuum contribution the *leading* tail requires the sum to
be empty (and no lower spectral channel).

## 4. Exact checks on the possible lower modes

For f_i=lambda_i^-p, direct application of the full finite-dimensional joint
operator gives the identity

\[
\frac{(\mathcal H f)_i}{f_i}
=D p(a-p)+(1-2p)\gamma^2\lambda_i
+D\sum_{j\ne i}
\frac{p+(1-p)r-r^{1-p}}{(1-r)^2},
\quad r=\lambda_j/\lambda_i.
\]

For 0<=p<=1 the numerator in the sum is nonnegative by concavity of
r^(1-p). For m=1,2, choose p=a/2=m/4<=1/2. Every remaining term is then
nonnegative, so the positive-supersolution/ground-state-transform bound gives

\[
\mathcal H\ge E_*.
\]

This excludes a slower discrete mode for these two gaps. Together with a
localized trial sequence far down the u channel, it identifies the bottom
of the spectrum as E_*. The power still uses the matching condition above;
in particular the scalar d=1,m=2 model is an exceptional threshold-resonance
case, so dimension and matching cannot be omitted altogether.

For larger m, there is a concrete obstruction to a universal leading
3/2 law. At p=1 the sum vanishes exactly:

\[
(\mathcal H f)_i=\frac{2\gamma^2(k-1)}{L}f_i-\gamma^2.
\]

For k>3 (m>=5), f belongs to the quadratic-form domain. Standard real
inverse-Wishart moments give

\[
\langle1,f\rangle=\frac{L}{k-1},\qquad
\langle f,f\rangle=
\frac{L^2(L-2)}{k(k-1)(k-3)}.
\]

Consequently its Rayleigh quotient is

\[
\frac{\langle f,\mathcal H f\rangle}{\langle f,f\rangle}
=\frac{\gamma^2}{L}\left[
2(k-1)-\frac{k(k-3)}{L-2}\right]
<\frac{\gamma^2(k+1)^2}{4L}=E_*.
\]

Thus the bottom lies below the isolated-smallest-eigenvalue threshold for
these gaps. If that threshold is the lowest essential threshold, this is a
discrete mode. One cannot use the 3/2 continuum contribution as a universal
leading answer for arbitrary fixed m. This note does not claim a full
classification of m=3,4 or a theorem for all other escape channels.

For inverse-Wishart moment formulas see Matsumoto, appendix A:
https://arxiv.org/abs/1004.4717.

The general operator identity was checked against direct drift, diffusion,
hopping and killing evaluation in Julia at 2304 components: d=1,2,5,10;
m=1,2,3,5; p=1/4,1/2,3/4,1; eight random spectra per combination, seed
20260908. Maximum absolute discrepancy divided by (1+abs(formula)) was
7.23e-12. This checks algebra and prefactors, not the spectral matching law.

## 5. Matching to the existing collective 1/t regime

Write s=gamma^2*t and T=s/L. For d,L tending to infinity with fixed m,
the typical smallest covariance eigenvalues are order L^-2, whereas the
collective frozen FK relaxation rates scale as their square roots and are
order L^-1. Eigenvalue diffusion also evolves on s=O(L). Thus the proposed
hard-edge crossover scaling is

\[
R(t)\simeq\frac1d\mathcal F_m(T),\qquad
\mathcal F_m(T)\sim
\begin{cases}
A/T,&T\ll1,\quad 1\ll s,\\
B_mT^{-3/2}e^{-m^2T/4},&T\gg1,
\end{cases}
\]

where the second line assumes the nonresonant continuum is leading.
Since L/d tends to 1, the first line reproduces A/s. These are matched
asymptotic sectors, not a calculated complete crossover function or its
prefactor. The old 1/t sector is itself the collective weighted-spectrum
scaling hypothesis described in the root README.

The predicted crossover time is O(L/gamma^2); the exponential time of the
continuum is 4L/(gamma^2*m^2). For the DE clock gamma^2=O(1/d), both are
O(d^2) at fixed m. In the continuum-controlled case,

\[
\int_0^\infty R(t)\,dt
=\gamma^{-2}[A\log d+O_m(1)].
\]

This is one-sided. The leading slow-mode contribution to the two-sided
discrete IAT is twice it. Because l=m/d, log(d)=log(1/l)+log(m).

Multiplying independent factors t^-1 and t^-3/2 would give t^-5/2. Such a
result would require an additional independent continuum: a tensor-sum
operator with factorized observable measure. The finite-d joint eigenvalue
and label operator above has no such factorization.

For a numerical test at a fixed eligible m, plot d*R(t) against
T=gamma^2*t/L at increasing d, and check whether
T^(3/2)*exp(m^2*T/4)*d*R(t) reaches a plateau within resolved errors. The
closure's eigenvalue dynamics, angular clock, and time-step convergence
must be checked independently before transferring the prediction to DE/SM.
