# Matched Fortran–Julia SM comparison, 2026-09-14

The original Fortran SM sampler and the Julia SM sampler give statistically
compatible population-mean ACFs in this experiment. This is a comparison of
the original discrete Metropolis particle systems, not a diffusion or FK closure.

Both use d=10, L=11, a=1+2.151/sqrt(10)=1.6802059..., and a standard Gaussian
target with exact mean zero. Each code has 128 replicas of 262144 ordered,
in-place population sweeps, starting from exact product-Gaussian populations.
Here delta_L=0.1, delta_frac=1/11, q=10/11; centered n=10, q_c=1, k=0.
The random-number generators and replica seeds differ between codes.

![Comparison](comparison.png)

The observable is the first coordinate of the population mean. We estimate
R(t)=11 E[mean_x1(s) mean_x1(s+t)] using all N-t pairs, exact mean zero and
known variance 1/11. There is no empirical mean subtraction or per-replica
variance normalization. SEs use independent whole replicas; plot bands are
pointwise mean +/- 1.96 SE, not simultaneous bands.

The ACF differences at lags 0, 1, 10, 100, 1000, 10000 and 65536 are all
within 1.00 combined SE. Across all 65537 lags, the largest pointwise
standardized difference is 3.49; those correlated, numerous comparisons must
not be treated as individual independent tests. An exploratory whole-replica
label permutation comparison of the maximum difference on 698 logarithmically
spaced lags gives p=0.448 (2000 permutations, seed 20260914). This finds no
resolved discrepancy on the tested curve; it is not proof of code equivalence.

The **two-sided truncated IAT**, in sweeps, is 1+2 sum_{t=1}^T R(t):

| Cutoff T | Fortran | Julia |
|---:|---:|---:|
| 256 | 179.71 +/- 1.16 | 181.64 +/- 1.51 |
| 1024 | 274.80 +/- 3.55 | 279.85 +/- 4.65 |
| 4096 | 327.82 +/- 8.96 | 332.32 +/- 9.28 |
| 16384 | 347.83 +/- 16.68 | 330.29 +/- 14.78 |
| 65536 | 361.38 +/- 38.71 | 346.86 +/- 34.11 |

Errors in this table are one SE. They describe replica sampling uncertainty,
not omitted tail area. The late ACF becomes noise dominated and no final
exponential cutoff or bound on the remaining integral has been established.
These are not converged infinite-time IATs. They should not be compared
directly to the historical estimate near 639 without matching its tuning.

## Source adaptations and verification

The external repository `/Users/albertca/Documents/montecarlo_temp` was left
unchanged. All its original Fortran source files were copied to the durable
raw-data directory, with original SHA-256 hashes in `metadata.json`.
The sampler and utility modules used in the successful build match those hashes.
Only the copied driver was adapted:

- Explicit stretch parameter a above; the original default was 2.
- Explicit Gaussian parameters mean 0, standard deviation 1 via its input
  interface; the original default standard deviation was 0.3.
- Binary export of the population-mean coordinate, excluding the initial
  zero-sweep sample so both codes record exactly N post-sweep observations.
- Bypass of the original FFT/ACF calls. Its legacy complex swap interface
  fails with the installed gfortran. Both codes instead use the same NumPy
  FFT analysis of their mean traces.

The successful build used gfortran -O3 -ffree-line-length-none and the macOS
SDK returned by `xcrun --show-sdk-path`, supplied through -isysroot and -L
SDK/usr/lib. No fast-math option was used. Earlier unsuccessful build logs
and source snapshots are preserved in the unsuffixed and `_v2` raw directories.

Fortran replicas use the original seed progression: initial exact sampling
seed 0 with batch skipping, and sampler seed (1500-replica)*70000.
Julia replicas use 20260914+1000003*replica. All 256 traces have the expected
length and finite values. FFT covariances agree with direct dot-product
calculations at five lags to within 2.3e-16 on a trace from each code.
No core Julia code was changed.

## Reproduction and preservation

From the repository root, with NumPy, Julia, gfortran and R available:

```sh
python3 scripts/run_fortran_sm_comparison.py --name NEW_UNIQUE_RUN_NAME
python3 scripts/check_fortran_sm_comparison.py NEW_UNIQUE_RUN_NAME
Rscript scripts/plot_fortran_sm_comparison.R outputs/NEW_UNIQUE_RUN_NAME
```

The runner refuses to overwrite existing run directories. It defaults to the
external source path above; `--source` can select another preserved checkout.
The R plot's title describes the default 128 x 262144 configuration.

Raw binary traces, replica ACF caches, original/adapted Fortran source,
executable and logs are retained under
`simulation_data/fortran_sm_comparison_20260914_v3/` with settings and hashes.
The full ACF summary, truncated-integral tables, plot, validation and this
report are in `outputs/fortran_sm_comparison_20260914_v3/`.
Raw data are ignored by Git and are **not backed up by a Git push**. The older
September 7 transfer ZIP does not include this new experiment.
