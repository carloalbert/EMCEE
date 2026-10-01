# Paper reproduction guidance

The active repository reproduces Figures 1 and 2 of *Scaling of Interactive
Particle Samplers*. Read README.md and data/paper_runs.json first. Historical
mathematics, experiments, and original code are in legacy/; their older claims
and settings are not the current paper protocol.

- Preserve all raw data and historical results. Move obsolete work to legacy/
  with provenance; do not delete it without explicit authorization.
- Active raw data are in simulation_data/ (or EMCEE_SIMULATION_DATA). Archived
  raw data are in legacy/simulation_data/. Both are ignored by Git.
- Retain original configuration/seed records, byte formats and replica order.
  Never overwrite partially completed simulation runs.
- Keep the canonical figure PDFs/inputs unchanged while testing reproduction;
  use outputs/reproduced_paper/ or another scratch destination.
- Use scripts/reproduce_paper.py and data/paper_runs.json for the full selected
  run set, including the d=10 SM long-run replacements.
- Use Julia for simulations and MP calculations, Python/NumPy for ACF analysis,
  and R for figures. Shared active mathematics is in src/HardEdgeFK.jl.
- One time unit is one full ordered population sweep. Use population-mean
  ACFs, independent replica errors, known target moments, and two-sided IATs.
- Use l=(L-d)/d and q=d/L. Finite centered spectra instead have L-1 degrees of
  freedom. Keep empirical clock factors separate from the MP spectral shape.
- The covariance diffusion and fixed-spectrum MP model are approximations to
  the discrete moves. Do not promote finite-window estimates to asymptotic or
  burn-in claims. The dimensionless angular prefactor is 4q.
- Run julia --project=. test/runtests.jl and the relevant Python tests after
  numerical or workflow changes. Verify reproduced figures against canonical
  inputs before replacing paper assets.
- Keep data/consolidation_moves.json as an immutable relocation ledger. Update
  outputs/repository_inventory.csv after new results. The baseline preservation
  audit uses that ledger to find original bytes in legacy/.
- A Git push is not a backup of ignored raw data or distribution ZIPs.
