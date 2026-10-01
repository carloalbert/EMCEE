# Dimension-scaled SM population-mean IAT at `d=10`

These runs use the sequential in-place Goodman--Weare stretch move.  The
dimension-dependent stretch range is defined explicitly by

```text
rho = sqrt(d) * (a_d - 1) = 1,
a_d = 1 + 1/sqrt(d) = 1.3162278.
```

Thus it is the excess of the usual stretch parameter above one that shrinks as
`d^(-1/2)`.  Each trace contains 32,768 ordered population sweeps.  The
`delta_L=0.1` case uses 256 replicas; the other cases use 64.  The ACF is for
one coordinate of the population average, using the exact target mean zero and
the exact normalization `Var(mean)=1/L`.

For this scaling, `u=sqrt(d)(z-1)` becomes uniform on `[-rho,rho]`.  Its
large-`d` conditional acceptance is

```text
alpha(u) = erfc(sqrt(3/8)*abs(u)),
```

and the dimensionless mobility is

```text
m(rho) = E[u^2 alpha(u)] = 0.1738489726  (rho=1).
```

The common-covariance small-jump prediction would therefore identify the
one-sided FK integral through

```text
Theta_hat_SM = tau_SM * m(rho)/(2d),
```

where `tau_SM` is the two-sided discrete IAT in population sweeps.

| `delta_L` | `delta_frac` | `L` | centered `k` | acceptance | raw IAT | `Theta_hat_SM` | FK `Theta` | SM/FK |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.1 | 0.09091 | 11 | 0 | 0.72025 | 642.3 +/- 39.7 | 5.583 +/- 0.345 | 1.964 | 2.842 +/- 0.176 |
| 1 | 0.5 | 20 | 9 | 0.72026 | 280.8 +/- 19.3 | 2.441 +/- 0.168 | 1.247 | 1.957 +/- 0.135 |
| 10 | 0.90909 | 110 | 99 | 0.72022 | 228.0 +/- 13.7 | 1.982 +/- 0.119 | 1.032 | 1.920 +/- 0.115 |
| 50 | 0.98039 | 510 | 499 | 0.72019 | 241.7 +/- 12.5 | 2.101 +/- 0.108 | 1.007 | 2.087 +/- 0.108 |

The dimension-scaled proposal removes the fixed-range `d^(3/2)` clock: its
predicted clock is now proportional to `d`.  At `d=10`, however, the direct SM
points do not collapse onto the DE-derived MP/FK curve under this parameter-free
mobility.  The three points with `delta_L>=1` share an approximately factor-two
excess, while the minimal population `L=d+1` (`k=0`) has an additional hard-edge
enhancement.

The discrepancy is not an IAT-window artifact.  Varying the window factor from
4 to 12 gives SM/FK ranges `2.446--3.062`, `1.859--2.044`, `1.866--1.962`, and
`2.087--2.142` in increasing `delta_L` order.  It is evidence that the direct
stretch-move generator cannot at this dimension be reduced to the DE
common-covariance closure by changing only a scalar sampler clock.

