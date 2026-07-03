from __future__ import annotations

"""Reusable surface-geometry validation and sanity checks.

These helpers are deliberately independent of the Kim workflow.  Kim uses the
same reports as one validation policy, while future surface-builder presets can
reuse them before/after cleavage, termination, annealing, and process sampling.
"""

import math
from typing import Any, Iterable

import numpy as np
from ase import Atoms

from asdkit.surfaces.bonds import classify_bonds, connectivity_from_bonds


def minimum_pair_distance_A(atoms: Atoms, *, mic: bool | None = None) -> float:
    """Return the minimum interatomic distance in Å, or ``math.inf`` for <2 atoms."""

    if len(atoms) < 2:
        return math.inf
    use_mic = any(atoms.pbc) if mic is None else bool(mic)
    mins: list[float] = []
    for i in range(len(atoms) - 1):
        ds = atoms.get_distances(i, list(range(i + 1, len(atoms))), mic=use_mic)
        if len(ds):
            mins.append(float(np.min(ds)))
    return min(mins) if mins else math.inf


def min_distance_report(atoms: Atoms, *, min_allowed_A: float = 0.55, mic: bool | None = None) -> dict[str, Any]:
    min_pair = minimum_pair_distance_A(atoms, mic=mic)
    passed = (not math.isfinite(min_pair)) or min_pair >= min_allowed_A
    return {
        "passed": bool(passed),
        "min_pair_A": None if math.isinf(min_pair) else float(min_pair),
        "min_allowed_A": float(min_allowed_A),
    }


def coordination_histogram(atoms: Atoms, *, elements: Iterable[str] | None = None) -> dict[str, dict[str, int]]:
    """Histogram relevant-bond coordination by element."""

    symbols = atoms.get_chemical_symbols()
    wanted = set(elements or sorted(set(symbols)))
    bonds = classify_bonds(atoms)
    coord: dict[str, list[int]] = {el: [] for el in wanted}
    for i, sym in enumerate(symbols):
        if sym in wanted:
            coord.setdefault(sym, []).append(sum(1 for pair in bonds if i in pair))
    return {el: {str(v): vals.count(v) for v in sorted(set(vals))} for el, vals in sorted(coord.items()) if vals}


def z_span_report(atoms: Atoms, *, max_z_span_A: float | None = None, max_cell_z_ratio: float | None = None) -> dict[str, Any]:
    z_span = float(np.ptp(atoms.positions[:, 2])) if len(atoms) else 0.0
    cell_z = float(np.linalg.norm(atoms.cell.array[2])) if atoms.cell.rank else 0.0
    failures: list[str] = []
    if max_z_span_A is not None and z_span > max_z_span_A:
        failures.append(f"z_span {z_span:.3f} A > {max_z_span_A:.3f} A")
    if max_cell_z_ratio is not None and cell_z > 1.0e-12 and z_span / cell_z > max_cell_z_ratio:
        failures.append(f"z_span/cell_z {z_span / cell_z:.3f} > {max_cell_z_ratio:.3f}")
    return {
        "passed": not failures,
        "z_span_A": z_span,
        "cell_z_A": cell_z,
        "z_span_cell_z_ratio": None if cell_z <= 1.0e-12 else float(z_span / cell_z),
        "failures": failures,
    }


def h_valence_report(atoms: Atoms) -> dict[str, Any]:
    """Check that every H has exactly one non-H bond under the shared classifier."""

    symbols = atoms.get_chemical_symbols()
    bonds = classify_bonds(atoms)
    conn = connectivity_from_bonds(bonds, len(atoms))
    h_heavy_counts: dict[int, int] = {}
    failures: list[dict[str, Any]] = []
    for i, sym in enumerate(symbols):
        if sym != "H":
            continue
        heavy = [j for j in conn[i] if symbols[j] != "H"]
        h_heavy_counts[i] = len(heavy)
        if len(heavy) != 1:
            failures.append({"kind": "bad_H_valence", "atom": i, "heavy_bonds": len(heavy)})
    return {"passed": len(failures) == 0, "h_heavy_counts": h_heavy_counts, "n_failures": len(failures), "failures": failures}


def passivation_sanity_report(atoms: Atoms, *, min_nonbonded_A: float = 1.0) -> dict[str, Any]:
    """Check passivated X-H geometry without rejecting valid direct X-H bonds.

    Direct O-H/N-H/Si-H bonds are allowed at their normal covalent lengths, but H
    atoms must have exactly one heavy-atom bond and nonbonded contacts must not be
    pathologically short.
    """

    symbols = atoms.get_chemical_symbols()
    bonds = classify_bonds(atoms)
    conn = connectivity_from_bonds(bonds, len(atoms))
    h_heavy_counts: dict[int, int] = {}
    failures: list[dict[str, Any]] = []
    for i, sym in enumerate(symbols):
        if sym != "H":
            continue
        heavy = [j for j in conn[i] if symbols[j] != "H"]
        h_heavy_counts[i] = len(heavy)
        if len(heavy) != 1:
            failures.append({"kind": "bad_H_valence", "atom": i, "heavy_bonds": len(heavy)})

    min_pair = math.inf
    min_nonbonded = math.inf
    direct_xh_min = {"O-H": 0.72, "N-H": 0.72, "Si-H": 1.05}
    bad_pairs: list[dict[str, Any]] = []
    for i in range(len(atoms) - 1):
        for j in range(i + 1, len(atoms)):
            d = float(atoms.get_distance(i, j, mic=True))
            min_pair = min(min_pair, d)
            key = (i, j)
            label = bonds[key].label if key in bonds else None
            h_idx = i if symbols[i] == "H" else j if symbols[j] == "H" else None
            allowed_direct_xh = h_idx is not None and label in direct_xh_min and h_heavy_counts.get(h_idx) == 1
            if allowed_direct_xh:
                if d < direct_xh_min[str(label)]:
                    bad_pairs.append({"kind": "short_direct_xh", "i": i, "j": j, "label": label, "distance_A": d})
                continue
            min_nonbonded = min(min_nonbonded, d)
            if d < min_nonbonded_A:
                bad_pairs.append({"kind": "short_nonbonded", "i": i, "j": j, "label": label, "distance_A": d})

    failures.extend(bad_pairs[:20])
    return {
        "passed": len(failures) == 0,
        "min_pair_A": None if math.isinf(min_pair) else float(min_pair),
        "min_nonbonded_A": None if math.isinf(min_nonbonded) else float(min_nonbonded),
        "n_failures": len(failures),
        "failures": failures[:20],
    }


def phase_sanity_report(
    atoms: Atoms,
    *,
    phase: str,
    min_pair_A: float = 0.55,
    min_nonbonded_A: float | None = None,
    max_z_span_A: float | None = None,
    max_cell_z_ratio: float | None = None,
    coordination_elements: Iterable[str] | None = ("Si", "O", "N", "H"),
) -> dict[str, Any]:
    """Composite reusable sanity report for builder phases."""

    checks: dict[str, Any] = {
        "min_distance": min_distance_report(atoms, min_allowed_A=min_pair_A),
        "z_span": z_span_report(atoms, max_z_span_A=max_z_span_A, max_cell_z_ratio=max_cell_z_ratio),
        "coordination_histogram": coordination_histogram(atoms, elements=coordination_elements),
    }
    if min_nonbonded_A is not None:
        checks["passivation"] = passivation_sanity_report(atoms, min_nonbonded_A=min_nonbonded_A)
    passed = all(v.get("passed", True) if isinstance(v, dict) else True for v in checks.values())
    return {"phase": phase, "passed": bool(passed), "natoms": len(atoms), "checks": checks}


# Backward-compatible aliases used by Kim tests and internal workflow code.
minimum_pair_distance = minimum_pair_distance_A
