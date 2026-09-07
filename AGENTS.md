# Project guidance

## Scope

This repository studies DE/SM ensemble MCMC, its small-jump Langevin limit,
Wishart covariance spectra, and Feynman--Kac representations of population-mean
autocorrelation.

Read the root `README.md` for the single current mathematical account,
observable/clock conventions, result map, and qualifications to older findings.
`docs/history/` and reports beside saved results are historical records; do not
silently promote their older claims over the current README.

## Preservation

- Keep simulation results, author data, and all FK results, including ignored
  local raw traces. Ask the user before deleting possible legacy material.
- All local-only simulation payloads live in `simulation_data/`, optionally
  relocated through `EMCEE_SIMULATION_DATA`. Tracked summaries stay in `outputs/`.
  Python raw-data readers use `scripts/simulation_paths.py` for legacy aliases.
- `data/simulation_data_manifest.json` maps old paths to portable paths with
  SHA-256 hashes. ZIP64 transfer archives and archive checksums live in
  ignored `transfers/`; never add raw trajectories or ZIPs to Git accidentally.
- Keep one current README at the repository root. Archive superseded notes
  with provenance instead of maintaining competing mathematical summaries.
- The baseline `outputs/housekeeping_preservation.json` records pre-cleanup
  result hashes; `scripts/audit_repository.py verify` checks them.
- Update `outputs/repository_inventory.csv` after adding results. Ignored
  trajectories are not backed up by a Git push; report that distinction.
- Copy temporary trajectories needed for retained results, with metadata,
  into a durable archive before temporary storage is cleared.

## Mathematical conventions

- Use `delta_L = (L-d)/d = L/d-1` unless explicitly discussing the alternative
  `delta_frac=(L-d)/L=1-q`.
- Always output both gap conventions when generating curve data.
- Use `q=d/L` for the uncentered large-`d` MP limit.
- For finite centered covariances use `n=L-1`, `q_c=d/(L-1)`, and
  `k=(L-1)-d`; do not silently replace these by `L` and `L-d`.
- State whether an IAT is one-sided or two-sided. `Theta` denotes the one-sided
  dimensionless continuum integral. The manuscript uses the two-sided
  discrete-time convention.
- The exact dimensionless angular hopping prefactor is `4q` in the continuum
  and `4/L` in the finite-label rates after factoring out `gamma^2`.
- Keep sampler clock factors separate from spectral-shape calculations.

## Model hierarchy

Keep these distinct in prose, code, and filenames:

1. deterministic MP continuum;
2. frozen/quenched finite-`d` Wishart spectrum;
3. reversible dynamic finite-`d` spectral closure;
4. common-covariance interacting Langevin approximation;
5. exact leave-one-out small-jump DE diffusion;
6. original discrete Metropolis particle system.

Do not describe levels 2--4 as exact finite-`L` DE dynamics. The leave-one-out
system does not close in a single empirical covariance matrix.

## Implementation and verification

- Use Julia for core simulation and operator calculations.
- Prefer standard-library implementations unless a dependency materially
  improves numerical stability or performance.
- Put reusable mathematics in `src/HardEdgeFK.jl`; put command-line drivers in
  `scripts/`.
- Add or update tests for analytical prefactors, normalization, stationary
  laws, direct-vs-spectral IAT equality, and time-step convergence.
- Run `julia --project=. test/runtests.jl` after relevant Julia changes.
- Write user-facing results to `outputs/`; use temporary directories for heavy
  trajectories and intermediate renders.
- Do not overwrite digitized or author-provided empirical data without keeping
  the source and extraction method explicit.

## Interpretation

- A `t^-1` ACF regime corresponds to a constant observable-weighted low-energy
  FK density. Distinguish it from the final finite-gap exponential cutoff.
- At fixed positive `delta_L`, finite-`d` corrections should vanish as `d`
  grows. At `k=O(1)`, hard-edge/Bessel fluctuations are leading.
- An affine empirical relation `A_fast + Z*Theta` changes the visible slope and
  prefactor but preserves a logarithmic divergence if `Z` has a positive limit.
- Treat any claimed anomalous exponent as a double-limit statement and test it
  against logarithmic corrections and finite-size crossover.
