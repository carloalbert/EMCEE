# Adaptive Ornstein-Uhlenbeck IAT Experiments

This document preserves the detailed instructions from the former `EMCEE`
workspace. The code now lives in `python/`, and its archived runs live in
`outputs/adaptive_ou/runs/`.

This workspace simulates a high-dimensional Ornstein-Uhlenbeck process whose
mobility matrix and Gaussian noise covariance are the same adaptive matrix
`K`.

The model is

```text
dX_t = -K_t X_t dt + sqrt(2 K_t) dW_t,
```

so, when `K_t` is fixed and positive semidefinite, the target distribution is
the standard Gaussian `N(0, I)`. The adaptive rule replaces `K_t` every
`adapt_every_time` units by a regularized empirical covariance of the recent
trajectory over a rolling physical-time window `T`.

The key question is how the integrated autocorrelation time (IAT) scales with
the history length `T`, especially when `T` is short compared with the process
autocorrelation time.

Before adaptation starts, the simulator can run a fixed standard OU
thermalization phase with `K = I`. Set this with `--thermalize-time`. The
thermalization samples are not retained for IAT estimates, but they do fill the
rolling history window used to initialize the first adaptive mobility matrix.
After this phase, the adaptive clock starts and `--total-time` measures only
the adaptive run.

## How `K` Is Calculated

At each adaptation time, the simulator looks at the most recent trajectory
history

```text
x_1, x_2, ..., x_n
```

contained in the rolling window of physical length `T`, where
`n = round(T / dt)`. It then computes the centered empirical covariance

```text
C = (1 / (n - 1)) sum_i (x_i - xbar)(x_i - xbar)^T.
```

This covariance is turned into the mobility matrix through the following
pipeline:

```text
C0 = empirical covariance of the rolling history
C1 = trace-normalized C0, optional
C2 = (1 - shrinkage) C1 + shrinkage * (trace(C1) / dim) * I, optional
C3 = C2 + ridge * I, optional
C4 = C3 + alpha * I, optional determinant regularization
K  = C4
```

By default, `shrinkage = 0`, `ridge = 0`, and no lower eigenvalue floor is
applied. This is intentional: for short windows in high dimension, the
empirical covariance may be low-rank or have very small eigenvalues, and that
is part of the scaling behavior being studied.

The same `K` is used in both parts of the OU step:

```text
drift:  -K X_t dt
noise:  sqrt(2 K) dW_t
```

In the code, `sqrt(K)` is computed from the eigendecomposition of `K`, so the
noise covariance over one Euler step is `2 K dt`. Positive eigenvalues are kept
even when they are tiny. Negative eigenvalues within a small roundoff tolerance
are set to zero before taking the square root; a materially negative eigenvalue
raises an error. This cleanup is not a lower mobility floor.

The optional pieces are off by default and should be treated as controlled
perturbations:

- `--normalize-trace` rescales the raw covariance so `trace(C) = dim` before
  shrinkage and ridge. This studies the effect of covariance shape without
  allowing short windows to shrink the overall mobility scale.
- `--shrinkage` mixes the covariance toward an isotropic matrix with the same
  trace, reducing noisy high-dimensional eigenstructure.
- `--ridge` adds diagonal regularization.
- `--determinant-floor` adds the smallest isotropic diagonal lift `alpha * I`
  needed to make the geometric mean of the eigenvalues at least this value.
  For example, `--determinant-floor 1` enforces `det(K) >= 1` in geometric
  mean units without directly clipping individual eigenvalues.
- `--min-eig` adds an explicit lower eigenvalue floor. This is disabled by
  default because it injects artificial mobility into poorly sampled directions
  and can spoil the small-`T` scaling.
- `--max-eig` clips the largest final eigenvalues of `K`.

## Run

Use the bundled Codex Python runtime, which has NumPy available:

```bash
python3 python/adaptive_ou.py
```

This writes:

```text
outputs/adaptive_ou/runs/new_run/iat_scaling.csv
outputs/adaptive_ou/runs/new_run/config.json
```

A faster smoke test:

```bash
python3 python/adaptive_ou.py \
  --dim 16 \
  --thermalize-time 64 \
  --total-time 30 \
  --burn-in-time 5 \
  --sample-every-time 0.01 \
  --T-values 0.5,1,2,4 \
  --replicates 1 \
  --output-dir outputs/adaptive_ou/runs/smoke_new
```

## Important Parameters

- `--dim`: dimension of the OU process.
- `--thermalize-time`: fixed-`K=I` pre-run before adaptation starts. Its
  samples seed the rolling covariance history but are not included in output
  diagnostics.
- `--T-values`: comma-separated rolling history lengths to sweep.
- `--T-min`, `--T-max`, `--T-count`: geometric sweep used when `--T-values` is
  omitted.
- `--ridge`: diagonal regularization added to the empirical covariance. Default
  is `0`.
- `--shrinkage`: shrinkage toward an isotropic covariance with the same trace.
  Default is `0`.
- `--determinant-floor`: optional geometric-mean eigenvalue floor applied by an
  isotropic diagonal lift.
- `--normalize-trace`: rescales the raw empirical covariance to trace `dim`
  before shrinkage and ridge. Leave this off if you want the mobility magnitude
  itself to reflect the short-window covariance estimate.
- `--adapt-every-time`: how often to refresh `K`.
- `--sample-every-time`: spacing between retained post-burn samples. This can
  be larger than `dt` for long low-`dt` runs. The CSV reports IATs both in
  retained-sample units and in physical-time units using columns ending in
  `_time`.
- `--min-eig`: optional lower eigenvalue floor. Default is disabled.

The CSV includes per-replicate IAT summaries, Gaussian convergence diagnostics
for the retained samples, and diagnostics for the final adapted mobility
matrix.
