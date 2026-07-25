# Particle-system field theory

This project develops analytical and numerical descriptions of Gaussian-target
ensemble MCMC, especially differential-evolution (DE) updates when the number
of particles `L` is only slightly larger than the dimension `d`.

The central approximation is a covariance-driven Langevin process. Its
eigenvalues form a Wishart/Laguerre-type random environment, while eigenvector
rotation becomes a killed label process through a Feynman--Kac representation.
The project contains:

- the deterministic finite-gap Marchenko--Pastur continuum calculation;
- static quenched hard-edge Wishart calculations;
- the finite-`d` dynamic hard-edge eigenvalue/FK simulation;
- digitized manuscript data and fits to the proposed universal curve;
- direct DE simulations used as checks;
- the current manuscript in `reference/`.

## Notation

The manuscript convention is used throughout:

```text
delta_L    = (L-d)/d = L/d - 1
q          = d/L = 1/(1+delta_L)
delta_frac = 1-q = (L-d)/L
```

For a centered sample covariance, the exact finite-population degrees of
freedom are `n=L-1`, with centered rectangularity

```text
k = (L-1)-d = d*delta_L - 1.
```

## Julia environment

The package module is `HardEdgeFK`; it currently uses only Julia standard
libraries.

```bash
julia --project=. test/runtests.jl
```

Compute the deterministic universal curve:

```bash
julia --project=. scripts/run_universal_curve.jl \
  --ngrid 144 --ndelta 72 --out outputs/universal_curve
```

Run a finite-`d` dynamic hard-edge calculation:

```bash
D=20 DELTAS=0.05,0.1,0.2,0.3,0.5,1 \
NPATHS=128 EIG_DT=0.002 FK_DT=0.02 \
julia --project=. --threads=8 scripts/simulate_dynamic_hard_edge_fk.jl
```

Run the quenched static-spectrum diagnostic:

```bash
julia --project=. scripts/run_static_analysis.jl \
  --dimensions 64,96,128,192,256 \
  --samples 100 --grid-size 240 \
  --out outputs/static_spectrum
```

## Main results so far

1. The deterministic large-`d` continuum gives

   ```text
   Theta(q) = <1, Hhat_q^-1 1>_rhoq
   ```

   and predicts `Theta ~ A log(1/delta_L)+B` near the critical edge.

2. Static hard-edge gap randomness preserves the weighted low-energy exponent
   `N1(E) ~ E`; it changes amplitudes and finite-size crossover rather than
   producing a clear anomalous exponent.

3. Dynamic finite-`d` eigenvalue fluctuations anneal the frozen-spectrum
   slowdown, but still increase the IAT relative to the deterministic MP
   continuum. They do not explain the unexpectedly flat low-`delta_L`
   manuscript data.

4. The empirical curve is described much better by an affine projection

   ```text
   G_s(delta_L) ~= A_fast + Z*Theta(q)
   ```

   than by a clock-only multiple of `Theta`. The next analytical target is the
   exact response of the population mean under particle-dependent leave-one-out
   proposal covariances.

See [docs/PROJECT_CONTEXT.md](docs/PROJECT_CONTEXT.md) for the derivation state,
numerical evidence, and next research steps.

## Repository layout

```text
src/        Julia library code
scripts/    simulation, analysis, digitization, and plotting drivers
test/       regression and mathematical-consistency tests
data/       empirical-data interfaces
docs/       durable research context and conventions
reference/  manuscript PDF
outputs/    generated CSVs, plots, and findings reports
```

Generated outputs are retained when they document a published comparison or a
numerically expensive result. Large transient trajectories and rendered PDF
pages are deliberately excluded.
