# Dimension-scaled SM population-mean IAT at `d=30`

These direct Goodman--Weare stretch-move runs use ordered sequential in-place
updates and

```text
rho = sqrt(d) * (a_d - 1) = 1,
a_d = 1 + 1/sqrt(d) = 1.1825742.
```

Each of the four cases contains 256 independent stationary replicas of 32,768
population sweeps.  The ACF is for one coordinate of the population mean, with
the exact target mean zero and normalization `Var(mean)=1/L`.  The raw IAT is
the two-sided discrete quantity, while the displayed continuum quantity is

```text
Theta_hat_SM = tau_SM * m(1)/(2d),
m(1) = 0.1738489726.
```

| `delta_L` | `delta_frac` | `L` | centered `k` | acceptance | raw IAT | `Theta_hat_SM` | FK `Theta` | SM/FK |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.1 | 0.09091 | 33 | 2 | 0.70083 | 1619.1 +/- 146.5 | 4.691 +/- 0.425 | 1.964 | 2.388 +/- 0.216 |
| 1 | 0.5 | 60 | 29 | 0.70086 | 890.3 +/- 51.8 | 2.580 +/- 0.150 | 1.247 | 2.068 +/- 0.120 |
| 10 | 0.90909 | 330 | 299 | 0.70084 | 730.0 +/- 37.8 | 2.115 +/- 0.110 | 1.032 | 2.049 +/- 0.106 |
| 50 | 0.98039 | 1530 | 1499 | 0.70085 | 736.2 +/- 39.1 | 2.133 +/- 0.113 | 1.007 | 2.119 +/- 0.113 |

For the three points with `delta_L>=1`, the weighted SM/FK ratio is
`2.078 +/- 0.065`; their scatter about this common factor has chi-square
`0.21` for two degrees of freedom.  Thus the bulk points have the same FK
shape to the present precision but a vertical clock discrepancy extremely
close to a factor two.  The `delta_L=0.1` point has a further hard-edge excess,
although it is less pronounced than at `d=10` (`2.39` rather than `2.84`).

Changing the self-consistent IAT window factor from 4 to 12 gives SM/FK ranges
`2.249--2.388`, `2.007--2.189`, `2.014--2.144`, and `2.070--2.129` in
increasing `delta_L` order.  These ranges preserve the factor-two bulk result.

