# Check of the apparent d=10 SM upturn, 7 September 2026

The original l=10 point is not significantly higher than l=5. At the plotted
window factor 16, the two-sided population-sweep IATs are 126.526 +/- 2.332
and 129.422 +/- 2.487. Their difference is +2.897 +/- 3.410, only 0.85
standard errors; a normal-approximation 95% interval is [-3.79, 9.58].
All errors are across independent replicas, with coordinates averaged within
each replica. The common c_SM scaling cancels from the significance of this
comparison. No tuning of c_SM can change the ordering of these two points.

## Independent validation

Fresh seeds, 128 replicas per point, 131072 sweeps per replica, same SM tuning
rho=2.151, d=10, and ordered sequential updates. This is four times the original
length and twice the replica count, or eight times its total sampling effort.
The protocol uses the original factor-16 IAT estimator without retuning windows
to obtain a preferred ordering. Original runs remain preserved and separate.

| l | Original IAT | Independent longer-run IAT |
|---|---:|---:|
| 5 | 126.526 +/- 2.332 | 129.623 +/- 0.991 |
| 10 | 129.422 +/- 2.487 | 126.170 +/- 0.885 |

The new difference l=10 minus l=5 is -3.454 +/- 1.329, with approximate 95%
interval [-6.06,-0.85]. Thus the apparent increase does not reproduce. Each new
estimate differs from its original estimate by only about 1.2 standard errors
of their independent difference. There is no inconsistency with the original
reported sampling uncertainty.

## Diagnostics

- The original l=10 early/late difference is 2.6 standard errors at window
  factor 8, but 1.43 at factor 16. These correlated, multiple diagnostics
  should not be interpreted as independent significant detections.
- New factor-16 early/late discrepancies are 0.06 standard errors (l=5) and
  -0.37 (l=10).
- New factor-16 to factor-20 changes, with paired errors, are -0.358 +/- 0.399
  and +0.019 +/- 0.403 sweeps.
- Fixed-lag integrations at W=4096,8192,16384 show no persistent upward drift.
  At W=16384 they give 130.98 +/- 2.82 and 126.64 +/- 2.68. At l=10, W=4096
  gives a higher intermediate estimate, 128.04 +/- 1.28; the subsequent
  extensions return toward the factor-16 value.
- An independent estimator formulation based on squared block means, using
  the known mean zero, gives 128.35 +/- 1.28 and 126.12 +/- 1.17 with block
  length 8192. Block-length 16384 gives 127.61 +/- 1.84 and 126.92 +/- 1.84.
  These use the same trajectories, so they are not independent replications.
  At finite block length this estimator integrates the ACF with triangular
  weights, rather than exactly estimating the untruncated IAT.
- Removing any one new replica shifts an estimate by less than 0.29 of its
  reported standard error; no individual replica dominates the result.
- Every new raw trace has the expected size; there are 128 traces per point.
  Both simulator and analysis completed without reported failure.

All runs start from independent exact product-Gaussian draws. There is no
ordinary initial burn-in bias under the invariant sampler; finite-run IAT
estimation can nevertheless fluctuate and miss sufficiently weak slow modes.
These checks provide no evidence that an unaccounted convergence failure
caused the original upturn. They do not prove absence of an arbitrarily weak
infinite-time tail. The observed upturn is explained by the already reported
Monte Carlo errors, which are one-standard-error bars, not 95% intervals.

No current Fig. 1 or Overleaf file was overwritten during this diagnostic.
The root README remains the current mathematical account. The validation
outputs and raw data are kept separate from the original campaign; the new
raw data remain local-only and are not included in the original transfer ZIP.

Reproduction: run scripts/simulate_figure1.jl with the arguments saved in
simulation_data/figure1_validation_20260907/plan.json, then analyze_figure1.py,
and scripts/check_figure1_sm_convergence.py. Complete window, paired-tail,
block-mean, and replica diagnostics are retained beside this note.
