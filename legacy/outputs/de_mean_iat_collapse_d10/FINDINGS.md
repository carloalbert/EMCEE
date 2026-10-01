# Population-mean DE IAT collapse at d=10

The direct sampler used `ell=2.38`, hence `z=ell/sqrt(2d)=0.532184`, with
ordered sequential in-place walker updates. Each case contains 64 independent
stationary replicas of 32768 population sweeps. The ACF is that of one
coordinate of the population average. The correct target mean zero was used,
without empirical mean subtraction, and the exact variance is `1/L`.

The simulation IAT uses the two-sided discrete convention

\[
\tau=1+2\sum_{t=1}^{M}R(t),
\]

with the self-consistent window `M >= 8 tau(M)`.  The deterministic MP/FK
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

| `delta_L` | `delta_frac` | `L` | measured two-sided IAT | rescaled `Theta_DE` | FK `Theta(q)` | simulation / FK |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | 0.5 | 20 | 38.227 +/- 0.854 | 1.26697 +/- 0.02832 | 1.24728 | 1.0158 |
| 10 | 0.90909 | 110 | 31.530 +/- 0.694 | 1.04500 +/- 0.02300 | 1.03217 | 1.0124 |
| 50 | 0.98039 | 510 | 31.321 +/- 0.645 | 1.03808 +/- 0.02137 | 1.00663 | 1.0312 |

The weighted mean ratio is

\[
\widehat\Theta_{DE}/\Theta_{FK}=1.0203\pm0.0127.
\]

The parameter-free value one has chi-square 2.96 for three points. Thus all
three points are statistically consistent with the analytical curve; their
central values lie 1--3 percent above it.

Window factors from 4 to 12 and independent block-mean estimates give shifts
of a few percent, comparable to or somewhat larger than the quoted fixed-window
statistical errors. These estimator systematics do not change the collapse
conclusion, but should be reduced with more replicas in a precision run.

The empirical finite-d acceptance is about 0.2615. Replacing the analytical
large-d acceptance by this measured acceptance over-corrects the clock and
puts the points 13--15 percent above the FK curve. The comparison above
therefore uses the prescribed asymptotic DE clock rather than fitting or
retuning the vertical normalization.
