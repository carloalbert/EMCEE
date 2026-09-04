# Population-mean DE IAT collapse at d=30

The direct sampler used `ell=2.38`, hence `z=ell/sqrt(2d)=0.307257`, with
ordered sequential in-place walker updates. The `delta_L=0.1` case contains
256 independent stationary replicas of 32768 population sweeps; the other
cases contain 64 replicas each. The ACF is that of one coordinate of the
population average. The correct target mean zero was used, without empirical
mean subtraction, and the exact variance is `1/L`.

The simulation IAT uses the two-sided discrete convention

\[
\tau=1+2\sum_{t=1}^{M}R(t),
\]

with the self-consistent window `M >= 8 tau(M)`. The deterministic MP/FK
quantity is the one-sided dimensionless integral

\[
\Theta(q)=\langle1,\widehat H_q^{-1}1\rangle.
\]

The parameter-free large-d DE clock maps the measured IAT to

\[
\widehat\Theta_{DE}
=\frac{\ell^2 a_\infty(\ell)}{4d}\tau,
\qquad
a_\infty(\ell)=2\Phi(-\ell/2)=0.2340464.
\]

| `delta_L` | `delta_frac` | `L` | centered `k` | measured two-sided IAT | rescaled `Theta_DE` | FK `Theta(q)` | simulation / FK |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.1 | 0.090909 | 33 | 2 | 204.601 +/- 5.486 | 2.26038 +/- 0.06061 | 1.96443 | 1.1507 |
| 1 | 0.5 | 60 | 29 | 114.605 +/- 4.067 | 1.26613 +/- 0.04493 | 1.24728 | 1.0151 |
| 10 | 0.90909 | 330 | 299 | 91.454 +/- 4.225 | 1.01037 +/- 0.04668 | 1.03217 | 0.9789 |
| 50 | 0.980392 | 1530 | 1499 | 90.337 +/- 3.536 | 0.99803 +/- 0.03907 | 1.00663 | 0.9914 |

For the three points with `delta_L >= 1`, the weighted mean ratio is

\[
\widehat\Theta_{DE}/\Theta_{FK}=0.9977\pm0.0228.
\]

The parameter-free value one has chi-square 0.44 for three points. Thus the
large-gap `d=30` points lie on the deterministic analytical curve without a
fitted vertical normalization.

The `delta_L=0.1` point is ergodic because `L=33>d+1`, but it remains in the
finite-dimensional hard-edge regime:

\[
n=L-1=32,\qquad q_c=d/(L-1)=0.9375,\qquad k=(L-1)-d=2.
\]

Its nominal rescaled IAT is 15.1 percent above the MP/FK prediction. Changing
the self-consistent ACF window factor from 4 to 12 moves the raw IAT from
193.21 to 209.54 sweeps, corresponding to ratios 1.087 to 1.178. The excess
therefore remains under the resolved window systematic, but it is much smaller
than the discarded non-ergodic `d=10`, `L=11` boundary result.

The empirical finite-`d` acceptance is approximately 0.2434, compared with the
asymptotic clock value 0.2340. Substituting the measured acceptance would move
all points upward and is not used here: the comparison retains the prescribed
large-`d` DE clock.
