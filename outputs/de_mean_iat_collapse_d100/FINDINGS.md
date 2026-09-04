# Direct-DE population-mean IAT at `d=100`

The direct DE runs use `ell=2.38`, hence `z=ell/sqrt(2d)=0.1682914`, with
32,768 ordered sequential population sweeps and 256 independent replicas per
point.  The autocorrelation uses the known target mean zero.  Reported raw IATs
are two-sided discrete-time quantities; `Theta_hat` is the corresponding
one-sided dimensionless continuum IAT after applying the asymptotic sampler
clock `ell^2 a_infinity/(4d)`.

| `delta_L` | `delta_frac` | `L` | centered `k=(L-1)-d` | raw IAT (sweeps) | `Theta_hat` | MP/FK `Theta` | ratio |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.1 | 0.09091 | 110 | 9 | 633.04 +/- 32.70 | 2.0981 +/- 0.1084 | 1.9644 | 1.0680 +/- 0.0552 |
| 1 | 0.5 | 200 | 99 | 381.71 +/- 15.49 | 1.2651 +/- 0.0513 | 1.2473 | 1.0143 +/- 0.0412 |

Both points are statistically compatible with the parameter-free MP/FK curve.
The weighted ratio is `1.0335 +/- 0.0330`, with chi-square `1.64` for two
points relative to unity.  In particular, the finite-dimensional excess at
`delta_L=0.1` has fallen to about 6.8% at `d=100`, compared with about 15.1% at
`d=30`.

The long-tail point at `delta_L=0.1` remains the more window-sensitive result.
Changing the self-consistent window factor from 4 to 12 gives
`Theta_hat=1.9351--2.1815`, or a ratio `0.9851--1.1105`.  At `delta_L=1` the
corresponding ratio range is `0.9963--1.0359`.

