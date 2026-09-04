# Tagged-walker ACF tail test

The supplied `acfSum` files are normalized by their lag-zero values.  They are
the mean of the exact-mean-zero ACFs of the individual walkers, not the ACF of
the population mean.  For each curve the clock-free lag is

\[
x=t/t_{1/2},
\]

where `t_half` is obtained by linear interpolation at `R(t)=1/2`.  The late
noise scale is estimated by `1.4826 MAD` over the final half of the reported
lags.  Power and exponential fits use approximately uniform weighting in
`log(t)`.

| data | centered `k=(L-1)-d` | `delta_L` | `delta_frac` | `t_half` | candidate tail window | power exponent | assessment |
|---|---:|---:|---:|---:|---:|---:|---|
| DE, `d=10,L=12` | 1 | 0.20 | 0.1667 | 13.18 | 75--250 | 3.233 | supportive crossover |
| DE, `d=20,L=24` | 3 | 0.20 | 0.1667 | 25.80 | 200--500 | 4.478 | inconsistent with a stable `t^-3` tail |
| SM, `d=20,L=22` | 1 | 0.10 | 0.0909 | 125.98 | 1600--2500 | 3.012 | strongest support for `t^-3` |

## Shared shoulder

All three curves pass through a similar shoulder on `5 <= x <= 8`.  Free
power fits give exponents 2.968, 3.311, and 3.041.  This is not by itself
evidence for a power law: a decaying exponential also passes through local
slope three, and over this short interval the exponential log residual is
smaller for every curve.

## Resolved tails

- The original `d=10,L=12` DE curve maintains a power-like decay with exponent
  about 3.2 over its resolved tail, but the available range is short and the
  trivial population-mean sector begins to leak into the self-ACF.
- The high-statistics `d=20,L=24` DE curve does not plateau at local exponent
  three.  Its exponent rises from about 3.1 near lag 150 to about 4.6 near lag
  300.  Over lags 200--500, `t^4.48` is much flatter than `t^3`; the latter is
  therefore only a cutoff shoulder.
- The `d=20,L=22` stretch-move curve develops a later plateau after the fast
  crossover.  On lags 1600--2500, the fitted exponent is 3.012.  A fixed
  `t^-3` fit has raw RMS residual `2.84e-5`, versus `5.14e-5` for a simple
  exponential.  The pointwise tail noise is about `1.2e-4`, but it is strongly
  correlated between nearby lags, so this is supportive rather than a precise
  exponent measurement.

## Interpretation

The data support `t^-3` as an intermediate, mesoscopic hard-edge sector for
`k=1`, across both DE and stretch moves.  They do not support it as a universal
tail for every `(d,L)` sequence.  The `d=20,L=24` case keeps positive
`delta_L=0.2` and has `k=3`; it is visibly dominated by a finite-gap/microscopic
crossover.

Every supplied self-ACF still mixes the permutation-trivial and tagged
contrast sectors:

\[
R_{\mathrm{self}}(t)=\frac1L R_0(t)+\frac{L-1}{L}R_1(t).
\]

The clean test is to calculate `R_0` from the population-average process using
the same replicas and then form

\[
R_1(t)=\frac{L R_{\mathrm{self}}(t)-R_0(t)}{L-1}.
\]

Without this subtraction none of the files establishes the ultimate
`t -> infinity` exponent.
