# SM ACF convergence at d=10, delta_L=0.1

Parameters: `d=10`, `L=11`, scaled stretch parameter `rho=1`, 65,536
recorded full-population sweeps per replica.  The new calculation averages 1,024
independent stationary replicas and compares four disjoint groups of 256 replicas
with the earlier 256-replica result.

The two-sided discrete-time IAT of the new averaged ACF is stable once the
self-consistent integration window is wide enough:

| window factor | cutoff lag | IAT (sweeps) |
|---:|---:|---:|
| 8 | 4,993 | 624.014 |
| 10 | 6,366 | 636.564 |
| 12 | 7,685 | 640.393 |
| 16 | 10,218 | 638.578 |
| 20 | 12,761 | 638.021 |
| 24 | 15,347 | 639.433 |

Thus the converged central estimate is about 639 full-population sweeps.  The
earlier factor-8 estimate, 642.297 sweeps, differs by only about 0.5%, although
the earlier 256-replica ACF is too noisy for integrations extending far beyond
that window: its cumulative estimate drifts upward as long-lag noise is added.

The new mean ACF is about 0.0685 at lag 1,000, 0.0166 at lag 3,000, and 0.00572
at lag 5,000.  By roughly lag 8,000 it is about 0.00196 and comparable to the
between-group noise; individual 256-replica group averages then begin crossing
zero.  There is no statistically resolved additional positive tail that would
materially increase the IAT.

Data are in `acf_log_grid.csv` and `iat_window_convergence.csv`.
