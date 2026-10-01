# Population-mean IAT additions at delta_L=0.2

The direct DE and scaled-stretch SM samplers were run at all three dimensions
in the collapse study, `d=10`, `d=30`, and `d=100`. At `delta_L=0.2`, these
correspond to `(d,L,k)=(10,12,1)`, `(30,36,5)`, and `(100,120,19)`, where
`k=(L-1)-d`. Every case contains 256 independent stationary replicas. DE and
the `d=10,30` SM cases use 32,768 ordered sequential population sweeps; the
slower `d=100` SM case uses 65,536. The ACF uses the exact target mean zero and
`Var(mean)=1/L`; raw IATs use the two-sided discrete convention.

The analytical fixed-spectrum value is `Theta_FK=1.69482772`.  DE uses the
parameter-free asymptotic clock with `ell=2.38`.  SM uses `rho=1`, followed by
the previously fitted, out-of-sample multiplier `0.49581437`; the multiplier
was not refitted after adding these points.

| sampler | d | L | k | raw IAT | plotted Theta | plotted/FK |
|---|---:|---:|---:|---:|---:|---:|
| DE | 10 | 12 | 1 | 62.93 +/- 1.01 | 2.0858 +/- 0.0334 | 1.2307 |
| SM | 10 | 12 | 1 | 457.49 +/- 20.18 | 1.9717 +/- 0.0870 | 1.1634 |
| DE | 30 | 36 | 5 | 165.55 +/- 4.03 | 1.8289 +/- 0.0446 | 1.0791 |
| SM | 30 | 36 | 5 | 1352.04 +/- 100.50 | 1.9424 +/- 0.1444 | 1.1461 |
| DE | 100 | 120 | 19 | 521.03 +/- 23.31 | 1.7269 +/- 0.0773 | 1.0189 |
| SM | 100 | 120 | 19 | 3974.22 +/- 332.79 | 1.7128 +/- 0.1434 | 1.0106 |

The new SM/DE clock ratios before applying the scalar multiplier are 1.907 at
`d=10`, 2.142 at `d=30`, and 2.0005 at `d=100`. The last point is an especially
clean out-of-sample confirmation of the earlier factor-two relation. Both
samplers approach the deterministic MP/FK value as dimension increases: after
the fixed `0.49581437` SM correction, the `d=100` ratios are 1.019 for DE and
1.011 for SM.
