# Static hard-edge disorder study

## Calculation

- Square real Wishart spectra (`q=1`) were sampled at
  `d = 96, 128, 192, 256, 384`.
- 100 independent spectra were used at each dimension.
- For every spectrum, the killed label operator was diagonalized with

  `r_ij = (4 gamma^2/d) lambda_i lambda_j/(lambda_i-lambda_j)^2`

  and killing `gamma^2 lambda_i` (`gamma=1`).
- The ACF-weighted cumulative spectral measure was computed as

  `N1(E) = sum_{E_n <= E} |<1,psi_n>_mu|^2`.
- Annealed and median-typical statistics were evaluated separately.

## Robust windowed exponents

The fit `N1(E) ~ E^beta` used the controlled window

`max(5/d, N1=0.01) < E < min(0.3, N1=0.5)`.

| d | annealed beta | typical beta |
|---:|---:|---:|
| 96 | 1.051 | approximately 1 |
| 128 | 1.047 | approximately 1 |
| 192 | 1.032 | approximately 1 |
| 256 | 1.031 | approximately 1 |
| 384 | 1.019 | approximately 1 |

The annealed exponent moves toward one as `d` increases. Annealed and typical
curves show no persistent separation suggesting rare-spectrum domination.

Changing the infrared exclusion from `E>3/d` to `E>8/d` gave:

| d | beta, E>3/d | beta, E>5/d | beta, E>8/d |
|---:|---:|---:|---:|
| 96 | 0.998 | 1.051 | 1.046 |
| 128 | 1.015 | 1.047 | 1.080 |
| 192 | 0.983 | 1.032 | 1.077 |
| 256 | 1.024 | 1.031 | 1.041 |
| 384 | 1.019 | 1.019 | 1.037 |

This stability indicates that the result is not an artifact of one chosen
cutoff, provided the last few microscopic levels are excluded.

## Disorder sample-count convergence at d=256

All runs used the same seed and analysis window `E>5/d`.

| samples | annealed beta | typical beta |
|---:|---:|---:|
| 25 | 1.0556 | 1.0820 |
| 50 | 1.0330 | 1.0629 |
| 200 | 1.0080 | 1.0094 |

The 200-sample result is essentially linear for both statistics.

## Interpretation

The static quenched calculation supports

`N1(E) ~ A_quenched E`, hence `R(t) ~ A_quenched/t`.

There is no evidence here for a limiting quenched anomaly
`N1(E) ~ E^(1-epsilon)` with nonzero `epsilon`. Local gap randomness appears to
renormalize the amplitude and finite-size crossover, rather than the exponent.
Under a finite hard-edge gap, this supports the logarithmic IAT law

`tau_IAT(delta) ~ A_quenched log(1/delta) + O(1)`.

This conclusion applies to the static random-gap environment. A fully dynamic
eigenvalue calculation remains the final test of whether temporal
eigenvalue--label correlations can generate behavior absent in the quenched
problem, although the static result makes that less likely.
