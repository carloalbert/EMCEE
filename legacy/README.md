# Legacy research archive

Material moved out of the active paper workflow on 2026-10-01. Nothing was
deleted. The current Figures 1 and 2 are reproduced from the repository root;
see [../README.md](../README.md).

| Material | Location |
|---|---|
| Pre-consolidation mathematical/research account | [RESEARCH_NOTES.md](RESEARCH_NOTES.md) |
| Original complete Julia module and drivers | `src/`, `scripts/`, `Project.toml` |
| Original tests, including spectral dynamics and Figure 3 | `test/` |
| Dyson/Wishart spectral dynamics and static FK experiments | `outputs/dynamic_hard_edge_fk/`, `outputs/{smoke,moderate_static,large_static,convergence_*}/` |
| Fortran comparison | `outputs/fortran_sm_comparison_20260914_v3/`, associated `scripts/*fortran*` |
| Figure 3 burn-in and scatter exploration | `outputs/figure3_20260908/`, `simulation_data/figure3_20260908/` |
| Narrower Rosenbrock runs and initial/refined experiments | `simulation_data/rosenbrock_20260908/`, original mixed summaries in `outputs/rosenbrock_20260908/` |
| Older Fig. 1/2 versions and styling | Dated `baseline_*` and `before_*` folders under `outputs/figure*_*/` |
| Adaptive OU, earlier DE/SM tunings, digitization, author data | `python/`, `outputs/`, `data/`, `reference/` |
| Earlier raw trajectories and transfer bundle | `simulation_data/`, `EMCEE-simulation-data-2026-09-07.zip` |
| Reviews and historical notes | `docs/`, `outputs/paper_math_review_2026-09-07.md` |

The archive mirrors the old relative layout. Shared original code and small
outputs were copied where needed to preserve pre-consolidation versions;
legacy raw payloads were renamed within the same filesystem. The relocation
ledger [../data/consolidation_moves.json](../data/consolidation_moves.json)
records exact old/new paths, sizes and hashes. Its `copy` entries denote
original versions preserved before edits, not selected paper inputs.

Historical scripts and reports are preserved as written. Their commands may
refer to original absolute paths, temporary inputs or paper runs now retained
only in the active tree; they are not the supported reproduction entry point.
The archived test suite can be run from this directory with
`julia --project=. test/runtests.jl`.

Raw traces, caches, and the transfer ZIP remain local-only and ignored by Git.
The Fortran raw payload was already absent on this machine before consolidation;
only the available summaries, code, and reports could be archived. The September
7 transfer ZIP predates the selected paper campaigns and is not their backup.
