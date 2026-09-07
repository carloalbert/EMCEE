"""Portable input paths for local-only simulation data (standard library only)."""

import os
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def simulation_root():
    """Default to the checkout; optionally keep the transferred data elsewhere."""
    configured = Path(os.environ.get("EMCEE_SIMULATION_DATA", ROOT / "simulation_data"))
    return configured.expanduser().resolve()


def simulation_input(value, *, root=None, data_root=None):
    """Resolve current paths and known pre-consolidation input names.

    Prefer relocated data to old temporary copies or output directories containing
    only tracked plots. Never use this resolver for output destinations.
    """
    root = Path(root or ROOT).resolve()
    data_root = Path(data_root or simulation_root()).resolve()
    path = Path(value).expanduser()
    absolute = path.resolve()
    try:
        relative = absolute.relative_to(root)
    except ValueError:
        relative = path if not path.is_absolute() else None
    candidates = []
    if relative is not None:
        parts = relative.parts
        if parts and parts[0] in ("outputs", "simulation_data"):
            candidates.append(data_root.joinpath(*parts[1:]))
        if relative == Path("Rplots.pdf"):
            candidates.append(data_root / "loose" / "Rplots.pdf")
        if len(parts) >= 2 and parts[0] == "work":
            if parts[1] == "de_dynamic_traces":
                candidates.append(data_root / "archive" / Path(*parts[1:]))
            elif parts[1].startswith("hard_edge_"):
                candidates.append(data_root / "archive/dynamic_hard_edge_runs" / Path(*parts[1:]))
    for temporary in (Path("/tmp"), Path("/private/tmp")):
        try:
            suffix = path.relative_to(temporary)
        except ValueError:
            continue
        candidates.append(data_root / "archive/rescued_2026-09-07" / suffix)
    for candidate in candidates:
        if candidate.exists():
            return candidate
    if path.exists():
        return path
    expected = candidates[0] if candidates else path
    raise FileNotFoundError(
        f"Simulation input not found: {value}. Expected {expected}. "
        "Extract the simulation-data ZIP into the repository, or set EMCEE_SIMULATION_DATA."
    )
