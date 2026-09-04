# Scalar collapse of dimension-scaled SM onto direct DE

The fit compares the dimensionless population-mean IATs at every point where
direct DE and scaled-SM simulations exist for the same `d` and `delta_L`.
There are seven matched points: three at `d=10` and four at `d=30`.  The
`d=10, delta_L=0.1` SM point is not fitted because the corresponding minimal
DE population was removed as non-ergodic.

For each matched point, the ratio `Theta_SM/Theta_DE` was formed and its error
was propagated from both simulations.  A one-parameter weighted fit gives

```text
Theta_SM / Theta_DE = 2.0169 +/- 0.0517,
Theta_SM multiplier = 0.49581 +/- 0.01271.
```

The scatter about the fitted common ratio is chi-square `2.53` for six degrees
of freedom.  The simpler exact factor two is equally successful: its
chi-square is `2.63` for seven points.  After multiplication by `0.49581`, all
seven SM points lie within one statistical standard deviation of their direct
DE counterparts.

Separate fits give

```text
d=10: Theta_SM/Theta_DE = 1.9550 +/- 0.0710,
d=30: Theta_SM/Theta_DE = 2.0869 +/- 0.0755.
```

Their difference is only about 1.3 combined standard deviations, so the data
do not require a dimension-dependent factor.  A single factor of one half is
therefore the economical collapse.

This changes the interpretation of the previous SM comparison: for
`delta_L>=1`, the SM curve already had the same shape as DE and differed almost
entirely by a sampler-clock factor.  The `d=30, delta_L=0.1` point also
collapses (`scaled SM / DE = 1.029`).  The unmatched minimal SM point at
`d=10, L=11` remains 41% above the deterministic FK curve after rescaling, but
it cannot be compared with an ergodic DE point at the same population size.

