from __future__ import annotations

"""Kim-protocol native unconstrained amorphous-surface workflow.

This module deliberately does *not* call the target-density surface builder. It
builds bulk-like SiO2/SiON compositions at the Kim densities, cleaves slabs,
passivates dangling bonds by Kim's rules, optionally runs practical ASE/UMA
relaxation/sampling, and classifies the reactive site densities that emerge.

UMA must be run from an isolated fairchem/numpy-compatible environment, e.g.::

    uv run --no-project --python 3.12 \
      --with 'numpy<2.5' \
      --with 'fairchem-core==2.21.0' \
      --with 'ase>=3.29.0' \
      --with 'pydantic>=2.13.4' \
      python -m asdkit.surfaces.kim_workflow --preset smoke ...

If UMA is unavailable, records are explicitly labelled as fallback/smoke rather
than exact Kim DFT/AIMD reproduction.
"""

import argparse
import json
import math
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Iterable, Literal

import numpy as np
from ase import Atoms
from ase.calculators.calculator import Calculator
from ase.data import atomic_masses, atomic_numbers, covalent_radii
from ase.io import read, write
from ase.optimize import FIRE

from asdkit.core.ledger import sha256_json
from asdkit.core.schemas import KimSurfaceWorkflowSpec
from asdkit.surfaces.bonds import DEFAULT_CUTOFF_ON_SCALE, classify_bonds, connectivity_from_bonds, covalent_cutoff_A, pair_label
from asdkit.surfaces.md import BackendUnavailable, uma_calculator
from asdkit.surfaces.passivation import HEAVY_BOND_LABELS, detect_dangling_bonds
from asdkit.surfaces.restarts import write_restart_artifacts
from asdkit.surfaces.thermostat import (
    initialize_thermal_velocities,
    kinetic_temperature_K,
    make_langevin_dynamics,
    rng_from_seed,
)
from asdkit.surfaces.validation import minimum_pair_distance_A as _minimum_pair_distance
from asdkit.surfaces.validation import passivation_sanity_report

KIM_SIO2_COMPOSITION = {"Si": 54, "O": 108}
KIM_SION_COMPOSITION = {"Si": 72, "O": 8, "N": 80}
KIM_REFERENCES = {
    "sio2_total_oh_nm2": 6.1,
    "sio2_accessible_oh_expt_nm2": 4.5,
    "sio2_vicinal_oh_nm2": 3.9,
    "sio2_isolated_oh_nm2": 2.2,
    "sinx_nh2_nm2": 4.0,
    "sinx_nh_nm2": 4.0,
}
ALPHA_QUARTZ_COD_ID = "1011172"
ALPHA_QUARTZ_CIF_CANDIDATES = (
    Path("data/raw/structures/cod_1011172_alpha_quartz.cif"),
    Path("data/processed/kim_alpha_quartz_seed/cod_1011172_alpha_quartz.cif"),
)

@dataclass
class KimWorkflowResult:
    spec: KimSurfaceWorkflowSpec
    rows: list[dict[str, Any]]
    summary: dict[str, Any]
    output_dir: Path
    table_path: Path
    summary_path: Path
    figure_pdf: Path | None = None
    figure_png: Path | None = None


@dataclass
class _MDOutcome:
    atoms: Atoms
    snapshots: list[Atoms] = field(default_factory=list)
    snapshot_steps: list[int] = field(default_factory=list)
    messages: list[str] = field(default_factory=list)
    fallback_reason: str | None = None


@dataclass
class CleavagePassivationResult:
    slab: Atoms
    passivated: Atoms
    cut_fractional_z: float
    broken_bonds: list[dict[str, Any]] = field(default_factory=list)
    additions: dict[str, int] = field(default_factory=dict)
    sanity: dict[str, Any] = field(default_factory=dict)
    method: str = "unknown"
    messages: list[str] = field(default_factory=list)


def _defaulted_spec(spec: KimSurfaceWorkflowSpec) -> KimSurfaceWorkflowSpec:
    data = spec.model_dump()
    if not data["composition"]:
        data["composition"] = dict(KIM_SIO2_COMPOSITION if spec.material == "SiO2" else KIM_SION_COMPOSITION)
    if data["density_g_cm3"] is None:
        data["density_g_cm3"] = 2.2 if spec.material == "SiO2" else 2.6
    if data["pre_melt_T_K"] is None:
        data["pre_melt_T_K"] = 6000.0 if spec.material == "SiO2" else 5000.0
    if data["melt_T_K"] is None:
        data["melt_T_K"] = 3000.0 if spec.material == "SiO2" else 4000.0
    if data["melt_ps"] is None:
        data["melt_ps"] = 10.0
    if data["quench_ps"] is None:
        data["quench_ps"] = 15.0
    return KimSurfaceWorkflowSpec.model_validate(data)


def cell_area_nm2(atoms: Atoms) -> float:
    cell = atoms.cell.array
    area_A2 = float(np.linalg.norm(np.cross(cell[0], cell[1])))
    if not math.isfinite(area_A2) or area_A2 <= 1e-9:
        span = np.ptp(atoms.positions[:, :2], axis=0) + 8.0
        area_A2 = float(span[0] * span[1])
    return area_A2 / 100.0


def _volume_A3(composition: dict[str, int], density_g_cm3: float) -> float:
    mass_amu = sum(atomic_masses[atomic_numbers[el]] * n for el, n in composition.items())
    mass_g = float(mass_amu) * 1.66053906660e-24
    return mass_g / density_g_cm3 * 1.0e24


def _density_g_cm3(atoms: Atoms) -> float:
    mass_amu = sum(atomic_masses[atomic_numbers[s]] for s in atoms.get_chemical_symbols())
    mass_g = float(mass_amu) * 1.66053906660e-24
    return mass_g / (float(atoms.get_volume()) * 1.0e-24)


def _rescale_to_density(atoms: Atoms, density_g_cm3: float) -> Atoms:
    out = atoms.copy()
    scale = (_density_g_cm3(out) / density_g_cm3) ** (1.0 / 3.0)
    out.set_cell(out.cell * scale, scale_atoms=True)
    out.info["density_target_g_cm3"] = float(density_g_cm3)
    out.info["density_scale_factor"] = float(scale)
    return out


def _load_alpha_quartz_unit_cell() -> Atoms:
    for path in ALPHA_QUARTZ_CIF_CANDIDATES:
        if path.exists():
            atoms = read(path)
            atoms.info["source_database"] = "Crystallography Open Database"
            atoms.info["cod_id"] = ALPHA_QUARTZ_COD_ID
            atoms.info["source_cif_path"] = str(path)
            return atoms
    candidates = ", ".join(str(p) for p in ALPHA_QUARTZ_CIF_CANDIDATES)
    raise FileNotFoundError(
        "Kim-style SiO2 workflow now requires a real alpha-quartz CIF instead of the old synthetic network. "
        f"Expected COD {ALPHA_QUARTZ_COD_ID} CIF at one of: {candidates}. "
        "Fetch from https://www.crystallography.net/cod/1011172.cif."
    )


def generate_alpha_quartz_kim_bulk(spec: KimSurfaceWorkflowSpec, bulk_index: int = 0) -> Atoms:
    """Build Kim's crystalline SiO2 starting point from a real alpha-quartz CIF.

    Kim et al. start a-SiO2 generation from a 3x3x2 alpha-quartz supercell
    (Si54O108) scaled to 2.2 g/cm3.  This replaces the previous synthetic
    composition/density-only network, which could contain unphysical atom
    overlaps before any dynamics.
    """

    spec = _defaulted_spec(spec)
    if dict(spec.composition) != KIM_SIO2_COMPOSITION:
        raise ValueError("alpha-quartz Kim bulk is defined for Si54O108 only")
    unit = _load_alpha_quartz_unit_cell()
    atoms = unit.repeat((3, 3, 2))
    atoms.pbc = [True, True, True]
    atoms = _rescale_to_density(atoms, float(spec.density_g_cm3))
    atoms.wrap()
    atoms.info.update(
        {
            "traj_index": int(bulk_index),
            "bulk_index": int(bulk_index),
            "starting_crystal": "alpha-quartz",
            "source_database": "Crystallography Open Database",
            "cod_id": ALPHA_QUARTZ_COD_ID,
            "supercell_repeat": "3x3x2",
            "kim_starting_point": "Si54O108 alpha-quartz scaled to 2.2 g/cm3 before melt-quench",
        }
    )
    min_d = _minimum_pair_distance(atoms)
    if min_d < 1.0:
        raise ValueError(f"alpha-quartz starting bulk has unphysical close contact: min distance {min_d:.3f} A")
    return atoms


def _grid_points(n: int, box_length_A: float, rng: np.random.Generator) -> np.ndarray:
    m = int(math.ceil(n ** (1 / 3)))
    xs = np.linspace(0.12, 0.88, m) * box_length_A
    pts = np.array([(x, y, z) for x in xs for y in xs for z in xs], dtype=float)[:n]
    jitter = min(box_length_A / max(m, 1) * 0.12, 0.35)
    pts += rng.normal(0.0, jitter, size=pts.shape)
    return np.mod(pts, box_length_A)


def _nearest_with_capacity(seed: int, positions: np.ndarray, capacity: list[int], k: int, rng: np.random.Generator) -> list[int]:
    available = [i for i, c in enumerate(capacity) if c > 0 and i != seed]
    if len(available) < k - 1:
        available = [i for i, c in enumerate(capacity) if c > 0]
    d = np.linalg.norm(positions[available] - positions[seed], axis=1)
    ordered = [available[i] for i in np.argsort(d)]
    chosen = [seed]
    for idx in ordered:
        if len(chosen) >= k:
            break
        if idx not in chosen:
            chosen.append(idx)
    while len(chosen) < k:
        choices = [i for i, c in enumerate(capacity) if c > 0 and i not in chosen]
        if not choices:
            break
        chosen.append(int(rng.choice(choices)))
    return chosen


def generate_equivalent_bulk(spec: KimSurfaceWorkflowSpec, bulk_index: int = 0) -> Atoms:
    """Generate the Kim-protocol initial bulk.

    For SiO2 at Kim composition, this uses a real COD alpha-quartz CIF and
    constructs Kim's reported 3x3x2 Si54O108 starting crystal at 2.2 g/cm3.
    The older synthetic density/composition-only network is retained only for
    non-Kim toy compositions and SiON/SiNx fallback runs.
    """

    spec = _defaulted_spec(spec)
    if spec.material == "SiO2" and dict(spec.composition) == KIM_SIO2_COMPOSITION:
        return generate_alpha_quartz_kim_bulk(spec, bulk_index=bulk_index)

    rng = np.random.default_rng(spec.random_seed + 7919 * bulk_index)
    composition = dict(spec.composition)
    n_si = composition.get("Si", 0)
    if n_si <= 0:
        raise ValueError("Kim workflow requires Si-containing compositions")
    L = float(_volume_A3(composition, float(spec.density_g_cm3)) ** (1 / 3))
    si_pos = _grid_points(n_si, L, rng)
    symbols: list[str] = ["Si"] * n_si
    positions: list[np.ndarray] = [p.copy() for p in si_pos]
    capacity = [4] * n_si

    def add_anion(symbol: str, coord: int) -> None:
        viable = [i for i, c in enumerate(capacity) if c > 0]
        if not viable:
            seed = int(rng.integers(0, n_si))
            chosen = [seed]
        else:
            seed = int(rng.choice(viable))
            chosen = _nearest_with_capacity(seed, si_pos, capacity, coord, rng)
        for idx in chosen:
            capacity[idx] = max(0, capacity[idx] - 1)
        pos = np.mean(si_pos[chosen], axis=0) + rng.normal(0.0, 0.12, size=3)
        symbols.append(symbol)
        positions.append(np.mod(pos, L))

    # Add anions with their nominal bulk coordination. The remaining unfilled Si
    # valence appears as dangling bonds after cleavage and is passivated by Kim's
    # table, never density-fitted.
    for _ in range(composition.get("O", 0)):
        add_anion("O", 2)
    for _ in range(composition.get("N", 0)):
        add_anion("N", 3)

    atoms = Atoms(symbols=symbols, positions=np.array(positions), cell=np.diag([L, L, L]), pbc=[True, True, True])
    min_d = _minimum_pair_distance(atoms)
    atoms.info["synthetic_equivalent_bulk_min_distance_A"] = float(min_d)
    if min_d < 0.75:
        atoms.info["geometry_warning"] = "synthetic composition/density fallback has severe close contacts; do not use for production physics"
    return atoms


_CALCULATOR_CACHE: dict[tuple[str, str | None], Calculator] = {}


def _calculator(backend: Literal["none", "uma", "lj_smoke"], checkpoint: str | None) -> Calculator:
    key = (backend, checkpoint)
    if key in _CALCULATOR_CACHE:
        return _CALCULATOR_CACHE[key]
    if backend == "uma":
        calc = uma_calculator(checkpoint)
    elif backend == "lj_smoke":
        from ase.calculators.lj import LennardJones

        calc = LennardJones(epsilon=0.02, sigma=2.1, rc=7.0)
    else:
        raise BackendUnavailable("no MD backend selected")
    _CALCULATOR_CACHE[key] = calc
    return calc


def _run_practical_md(
    atoms: Atoms,
    spec: KimSurfaceWorkflowSpec,
    *,
    phase: str,
    temperature_K: float,
    steps: int,
    snapshots: bool = False,
    rng_seed: int | None = None,
) -> _MDOutcome:
    if steps <= 0 or spec.md_backend == "none":
        return _MDOutcome(atoms=atoms.copy(), messages=[f"{phase}: static/no-MD shortcut ({steps} requested steps)"])
    work = atoms.copy()
    snaps: list[Atoms] = []
    snap_steps: list[int] = []
    t_initial = 0.0
    try:
        work.calc = _calculator(spec.md_backend, spec.uma_checkpoint_path)
        if phase.endswith("relax") or temperature_K <= 0:
            maxstep = 0.04 if phase == "pre_anneal_relax" else 0.08
            fmax = 0.25 if phase == "pre_anneal_relax" else 0.35
            opt = FIRE(work, logfile=None, maxstep=maxstep)
            opt.run(fmax=fmax, steps=steps)
        else:
            rng = rng_from_seed(rng_seed)
            t_initial = initialize_thermal_velocities(work, temperature_K, rng=rng, exact_temperature=True)
            dyn = make_langevin_dynamics(
                work,
                timestep_fs=spec.md_timestep_fs,
                temperature_K=temperature_K,
                friction_timescale_fs=spec.md_friction_timescale_fs,
                rng=rng,
                logfile=None,
            )
            interval = max(1, spec.process_md_snapshot_interval)
            for step in range(1, steps + 1):
                dyn.run(1)
                if snapshots and (step % interval == 0 or step == steps):
                    snap = work.copy()
                    snap.calc = None
                    snaps.append(snap)
                    snap_steps.append(int(step))
        out = work.copy()
        out.calc = None
        return _MDOutcome(
            atoms=out,
            snapshots=snaps,
            snapshot_steps=snap_steps,
            messages=[
                f"{phase}: {spec.md_backend} {steps} steps at {temperature_K:g} K "
                f"(dt={spec.md_timestep_fs:g} fs, Langevin tau={spec.md_friction_timescale_fs:g} fs, "
                f"initial kinetic T={t_initial:.1f} K, final kinetic T={kinetic_temperature_K(out):.1f} K)"
            ],
        )
    except Exception as exc:  # pragma: no cover - optional backend dependent
        fallback = f"{phase}: {spec.md_backend} unavailable/failed ({exc}); retained pre-MD geometry"
        return _MDOutcome(atoms=atoms.copy(), messages=[fallback], fallback_reason=fallback)


def condition_bulk_by_protocol(atoms: Atoms, spec: KimSurfaceWorkflowSpec, bulk_index: int) -> tuple[Atoms, list[str], str | None]:
    rng = np.random.default_rng(spec.random_seed + 1009 * bulk_index)
    work = atoms.copy()
    messages: list[str] = [
        f"composition={ {str(k): int(v) for k, v in zip(*np.unique(work.get_chemical_symbols(), return_counts=True), strict=True)} }",
        f"density={spec.density_g_cm3} g/cm3",
        f"pre-melt={spec.pre_melt_T_K:g} K; melt={spec.melt_T_K:g} K for {spec.melt_ps:g} ps; quench={spec.quench_ps:g} ps",
    ]
    fallback: str | None = None
    max_steps = int(spec.max_md_steps_per_phase)
    # A static perturbation is used even when MD is skipped, so different bulks
    # are not identical and downstream ensemble variance is meaningful.
    work.positions += rng.normal(0.0, 0.08, size=work.positions.shape)
    work.wrap()
    for phase_i, (phase, temp) in enumerate(
        (
            ("pre_melt", float(spec.pre_melt_T_K or 0)),
            ("melt", float(spec.melt_T_K or 0)),
            ("quench", 0.5 * float(spec.melt_T_K or 0)),
        )
    ):
        md = _run_practical_md(
            work,
            spec,
            phase=phase,
            temperature_K=temp,
            steps=max_steps,
            rng_seed=spec.random_seed + 1009 * bulk_index + 37 * phase_i,
        )
        work = md.atoms
        messages.extend(md.messages)
        fallback = fallback or md.fallback_reason
    return work, messages, fallback


def remove_isolated_n2_like_molecules(atoms: Atoms) -> tuple[Atoms, int]:
    bonds = classify_bonds(atoms)
    conn = connectivity_from_bonds(bonds, len(atoms))
    symbols = atoms.get_chemical_symbols()
    remove: set[int] = set()
    for i, sym in enumerate(symbols):
        if sym != "N" or i in remove:
            continue
        neigh = [j for j in conn[i] if symbols[j] == "N"]
        if len(neigh) == 1:
            j = neigh[0]
            if all(symbols[k] == "N" for k in conn[i]) and all(symbols[k] == "N" for k in conn[j]):
                remove.update([i, j])
    out = atoms.copy()
    for idx in sorted(remove, reverse=True):
        del out[idx]
    return out, len(remove) // 2


def select_cleavage_fractional_z(atoms: Atoms, spec: KimSurfaceWorkflowSpec, bulk_index: int, cleavage_index: int) -> float:
    """Choose the fractional-z cut plane using the material-specific Kim policy."""

    rng = np.random.default_rng(spec.random_seed + 4241 * bulk_index + 199 * cleavage_index)
    scaled = atoms.get_scaled_positions(wrap=True)
    if spec.material in {"SiNx", "SiON"} and any(s == "O" for s in atoms.get_chemical_symbols()):
        # Kim's SiON construction uses sparse O impurities.  Selecting one O z
        # coordinate as the cut seed enriches oxidized/impurity environments near
        # the surface without changing the subsequent cut-bond passivation rule.
        o_fracs = [scaled[i, 2] for i, s in enumerate(atoms.get_chemical_symbols()) if s == "O"]
        return float(o_fracs[int(rng.integers(0, len(o_fracs)))]) if o_fracs else float(rng.random())
    return float(rng.random())


def cleave_slab_at_fractional_z(atoms: Atoms, spec: KimSurfaceWorkflowSpec, cut_fractional_z: float) -> Atoms:
    """Cleave a periodic bulk at a specified fractional-z cut without reordering atoms."""

    work = atoms.copy()
    scaled = work.get_scaled_positions(wrap=True)
    cut = float(cut_fractional_z) % 1.0
    scaled[:, 2] = np.mod(scaled[:, 2] - cut, 1.0)
    work.set_scaled_positions(scaled)
    z_span = float(np.ptp(work.positions[:, 2]))
    cell = work.cell.array.copy()
    cell[2] = [0.0, 0.0, z_span + spec.vacuum_A]
    work.set_cell(cell, scale_atoms=False)
    work.center(axis=2)
    work.pbc = [True, True, False]
    return work


def cleave_slab(atoms: Atoms, spec: KimSurfaceWorkflowSpec, bulk_index: int, cleavage_index: int) -> tuple[Atoms, float]:
    cut = select_cleavage_fractional_z(atoms, spec, bulk_index, cleavage_index)
    return cleave_slab_at_fractional_z(atoms, spec, cut), cut


def _cut_bond_labels_for_material(material: str) -> set[str]:
    if material == "SiO2":
        return {"Si-O"}
    if material == "SiNx":
        return {"Si-N"}
    if material == "SiON":
        return {"Si-N", "Si-O"}
    raise ValueError(f"unsupported material for cut-bond passivation: {material!r}")


def broken_bonds_for_cleaved_slab(bulk: Atoms, slab: Atoms, *, labels: set[str] | None = None) -> list[dict[str, Any]]:
    """Return bulk network bonds that were broken by removing z periodicity.

    ``slab`` must preserve atom order relative to ``bulk``.  Bonds are
    classified in the fully periodic bulk and re-measured in the z-nonperiodic
    slab.  If the slab distance is long, that bond crossed the cleavage plane.
    This is the conservative passivation target for SiNx/SiON: cap only the
    sites created by the cut, not intrinsic amorphous-bulk undercoordination.
    """

    if len(bulk) != len(slab):
        raise ValueError("bulk and slab must preserve atom count/order for cut-bond detection")
    allowed = labels or _cut_bond_labels_for_material("SiON")
    bonds = classify_bonds(bulk)
    broken: list[dict[str, Any]] = []
    for (i, j), rec in bonds.items():
        if rec.label not in allowed:
            continue
        d_slab = float(slab.get_distance(i, j, mic=True))
        if d_slab > max(2.8, 1.35 * rec.cutoff_off_A):
            broken.append(
                {
                    "i": int(i),
                    "j": int(j),
                    "label": rec.label,
                    "bulk_distance_A": float(rec.distance_A),
                    "slab_distance_A": d_slab,
                }
            )
    return broken


def _unit_vector(vector: np.ndarray, fallback: np.ndarray | None = None) -> np.ndarray:
    norm = float(np.linalg.norm(vector))
    if norm > 1e-12:
        return vector / norm
    if fallback is not None:
        fallback_norm = float(np.linalg.norm(fallback))
        if fallback_norm > 1e-12:
            return fallback / fallback_norm
    return np.array([0.0, 0.0, 1.0])


def _outward_direction(atoms: Atoms, index: int) -> np.ndarray:
    zmid = float(np.median(atoms.positions[:, 2]))
    return np.array([0.0, 0.0, 1.0 if atoms.positions[index, 2] >= zmid else -1.0])


def _orthogonal_vector(v: np.ndarray) -> np.ndarray:
    d = _unit_vector(v)
    base = np.array([1.0, 0.0, 0.0]) if abs(d[0]) < 0.8 else np.array([0.0, 1.0, 0.0])
    return _unit_vector(np.cross(d, base), np.array([1.0, 0.0, 0.0]))


def _perpendicular_basis(axis: np.ndarray, reference: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    a = _unit_vector(axis, reference)
    ref = reference - a * float(np.dot(reference, a))
    e1 = _unit_vector(ref, _orthogonal_vector(a))
    e2 = _unit_vector(np.cross(a, e1), _orthogonal_vector(e1))
    return e1, e2


def _heavy_neighbor_directions(index: int, atoms: Atoms, symbols: list[str], bonds: dict[tuple[int, int], Any]) -> list[np.ndarray]:
    dirs: list[np.ndarray] = []
    for (i, j), rec in bonds.items():
        if i != index and j != index:
            continue
        if rec.label not in HEAVY_BOND_LABELS:
            continue
        other = j if i == index else i
        if symbols[other] == "H":
            continue
        dirs.append(_unit_vector(atoms.positions[other] - atoms.positions[index]))
    return dirs


def _tetrahedral_missing_directions(existing_dirs: list[np.ndarray], missing: int, outward: np.ndarray) -> list[np.ndarray]:
    """Return separated missing valence directions around a tetrahedral Si center."""

    outward = _unit_vector(outward)
    existing = [_unit_vector(v, outward) for v in existing_dirs if float(np.linalg.norm(v)) > 1e-12]
    if missing <= 0:
        return []
    if not existing:
        axis = outward
        e1, e2 = _perpendicular_basis(axis, np.array([1.0, 0.0, 0.0]))
        cos_beta = -1.0 / 3.0
        sin_beta = 2.0 * math.sqrt(2.0) / 3.0
        dirs = [axis]
        dirs.extend(_unit_vector(cos_beta * axis + sin_beta * (math.cos(a) * e1 + math.sin(a) * e2), outward) for a in (0.0, 2.0 * math.pi / 3.0, 4.0 * math.pi / 3.0))
        return dirs[:missing]
    if len(existing) == 1:
        axis = _unit_vector(-existing[0], outward)
        e1, e2 = _perpendicular_basis(axis, outward)
        cos_beta = 1.0 / 3.0
        sin_beta = 2.0 * math.sqrt(2.0) / 3.0
        dirs = [_unit_vector(cos_beta * axis + sin_beta * (math.cos(a) * e1 + math.sin(a) * e2), outward) for a in (0.0, 2.0 * math.pi / 3.0, 4.0 * math.pi / 3.0)]
    elif len(existing) == 2:
        axis = _unit_vector(-(existing[0] + existing[1]), outward)
        if float(np.dot(axis, outward)) < -0.25:
            axis = outward
        e1, _ = _perpendicular_basis(axis, outward)
        cos_half = 1.0 / math.sqrt(3.0)
        sin_half = math.sqrt(2.0 / 3.0)
        dirs = [_unit_vector(cos_half * axis + sin_half * e1, outward), _unit_vector(cos_half * axis - sin_half * e1, outward)]
    else:
        direction = _unit_vector(-np.sum(np.asarray(existing), axis=0), outward)
        if float(np.dot(direction, outward)) < -0.25:
            direction = outward
        dirs = [direction]
    dirs = sorted(dirs, key=lambda v: float(np.dot(v, outward)), reverse=True)
    return dirs[:missing]


def _tetrahedral_missing_direction_sets(existing_dirs: list[np.ndarray], missing: int, outward: np.ndarray) -> list[list[np.ndarray]]:
    """Generate rotated tetrahedral alternatives for clearance-based passivation."""

    outward = _unit_vector(outward)
    existing = [_unit_vector(v, outward) for v in existing_dirs if float(np.linalg.norm(v)) > 1e-12]
    if missing == 2 and len(existing) == 2:
        axis = _unit_vector(-(existing[0] + existing[1]), outward)
        if float(np.dot(axis, outward)) < -0.25:
            axis = outward
        e1, e2 = _perpendicular_basis(axis, outward)
        cos_half = 1.0 / math.sqrt(3.0)
        sin_half = math.sqrt(2.0 / 3.0)
        out: list[list[np.ndarray]] = []
        for phi in np.linspace(0.0, math.pi, 12, endpoint=False):
            w = math.cos(float(phi)) * e1 + math.sin(float(phi)) * e2
            dirs = [_unit_vector(cos_half * axis + sin_half * w, outward), _unit_vector(cos_half * axis - sin_half * w, outward)]
            out.append(sorted(dirs, key=lambda v: float(np.dot(v, outward)), reverse=True))
        return out
    if missing == 3 and len(existing) == 1:
        axis = _unit_vector(-existing[0], outward)
        e1, e2 = _perpendicular_basis(axis, outward)
        cos_beta = 1.0 / 3.0
        sin_beta = 2.0 * math.sqrt(2.0) / 3.0
        out = []
        for phi in np.linspace(0.0, 2.0 * math.pi, 12, endpoint=False):
            dirs = [
                _unit_vector(cos_beta * axis + sin_beta * (math.cos(float(phi) + a) * e1 + math.sin(float(phi) + a) * e2), outward)
                for a in (0.0, 2.0 * math.pi / 3.0, 4.0 * math.pi / 3.0)
            ]
            out.append(sorted(dirs, key=lambda v: float(np.dot(v, outward)), reverse=True))
        return out
    if missing == 1:
        base = _tetrahedral_missing_directions(existing, 1, outward)[0]
        e1, e2 = _perpendicular_basis(base, outward)
        out = [[base]]
        for theta in (math.radians(10.0), math.radians(20.0), math.radians(30.0), math.radians(40.0), math.radians(50.0)):
            for phi in np.linspace(0.0, 2.0 * math.pi, 24, endpoint=False):
                d = _unit_vector(math.cos(theta) * base + math.sin(theta) * (math.cos(float(phi)) * e1 + math.sin(float(phi)) * e2), base)
                if float(np.dot(d, outward)) > -0.2:
                    out.append([d])
        return out
    return [_tetrahedral_missing_directions(existing, missing, outward)]


def _away_from_heavy_neighbors_direction(index: int, atoms: Atoms, symbols: list[str], bonds: dict[tuple[int, int], Any]) -> np.ndarray:
    outward = _outward_direction(atoms, index)
    neighbor_dirs = _heavy_neighbor_directions(index, atoms, symbols, bonds)
    if neighbor_dirs:
        direction = _unit_vector(-np.sum(np.asarray(neighbor_dirs), axis=0), outward)
        if float(np.dot(direction, outward)) < -0.35:
            direction = _unit_vector(direction + 2.0 * outward, outward)
        return direction
    return outward


def _append_atom(atoms: Atoms, symbol: str, pos: np.ndarray) -> int:
    atoms.append(symbol)
    atoms.positions[-1] = pos
    return len(atoms) - 1


def _candidate_clearance_A(atoms: Atoms, pos: np.ndarray, ignore_indices: set[int]) -> float:
    keep = [i for i in range(len(atoms)) if i not in ignore_indices]
    if not keep:
        return math.inf
    probe = atoms.copy()
    probe.append("H")
    probe.positions[-1] = pos
    distances = probe.get_distances(len(probe) - 1, keep, mic=True)
    return float(np.min(distances)) if len(distances) else math.inf


def _candidate_h_safety_score(atoms: Atoms, pos: np.ndarray, ignore_indices: set[int]) -> tuple[float, float]:
    keep = [i for i in range(len(atoms)) if i not in ignore_indices]
    if not keep:
        return math.inf, math.inf
    probe = atoms.copy()
    probe.append("H")
    probe.positions[-1] = pos
    distances = probe.get_distances(len(probe) - 1, keep, mic=True)
    symbols = atoms.get_chemical_symbols()
    min_margin = math.inf
    min_distance = math.inf
    for idx, distance in zip(keep, distances, strict=True):
        d = float(distance)
        min_distance = min(min_distance, d)
        if symbols[idx] != "H" and pair_label("H", symbols[idx]) is not None:
            margin = d - covalent_cutoff_A("H", symbols[idx], DEFAULT_CUTOFF_ON_SCALE)
        else:
            margin = d - 1.0
        min_margin = min(min_margin, margin)
    return min_margin, min_distance


def _best_direction_index_by_clearance(
    atoms: Atoms,
    anchor: int,
    length_A: float,
    candidate_dirs: list[np.ndarray],
    *,
    ignore_indices: set[int] | None = None,
    prefer: np.ndarray | None = None,
) -> int:
    ignore = set(ignore_indices or set()) | {anchor}
    preference = _unit_vector(prefer if prefer is not None else candidate_dirs[0])
    best_index = 0
    best_score = (-math.inf, -math.inf, -math.inf)
    for idx, cand in enumerate(candidate_dirs):
        d = _unit_vector(cand, preference)
        pos = atoms.positions[anchor] + d * length_A
        margin, clearance = _candidate_h_safety_score(atoms, pos, ignore)
        score = (margin, clearance, float(np.dot(d, preference)))
        if score > best_score:
            best_score = score
            best_index = idx
    return best_index


def _select_direction_by_clearance(
    atoms: Atoms,
    anchor: int,
    length_A: float,
    candidate_dirs: list[np.ndarray],
    *,
    ignore_indices: set[int] | None = None,
    prefer: np.ndarray | None = None,
) -> np.ndarray:
    preference = _unit_vector(prefer if prefer is not None else candidate_dirs[0])
    best_index = _best_direction_index_by_clearance(atoms, anchor, length_A, candidate_dirs, ignore_indices=ignore_indices, prefer=preference)
    return _unit_vector(candidate_dirs[best_index], preference)


def _new_atom_clearance_A(atoms: Atoms, anchor: int, length_A: float, direction: np.ndarray, ignore_indices: set[int] | None = None) -> float:
    ignore = set(ignore_indices or set()) | {anchor}
    d = _unit_vector(direction)
    return _candidate_clearance_A(atoms, atoms.positions[anchor] + d * length_A, ignore)


def _new_h_safety_A(atoms: Atoms, anchor: int, length_A: float, direction: np.ndarray, ignore_indices: set[int] | None = None) -> float:
    ignore = set(ignore_indices or set()) | {anchor}
    d = _unit_vector(direction)
    margin, distance = _candidate_h_safety_score(atoms, atoms.positions[anchor] + d * length_A, ignore)
    return distance if margin >= 0.0 else margin


def _add_h(atoms: Atoms, anchor: int, length_A: float, direction: np.ndarray, *, candidate_dirs: list[np.ndarray] | None = None, ignore_indices: set[int] | None = None) -> int:
    dirs = candidate_dirs if candidate_dirs else [direction]
    d = _select_direction_by_clearance(atoms, anchor, length_A, [_unit_vector(v, direction) for v in dirs], ignore_indices=ignore_indices, prefer=direction)
    return _append_atom(atoms, "H", atoms.positions[anchor] + d * length_A)


def _add_oh_on_si(atoms: Atoms, si: int, direction: np.ndarray) -> tuple[int, int]:
    d = _unit_vector(direction)
    pos_o = atoms.positions[si] + d * 1.62
    o = _append_atom(atoms, "O", pos_o)
    o_existing_dirs = [_unit_vector(atoms.positions[si] - atoms.positions[o], -d)]
    h_candidates = _tetrahedral_missing_directions(o_existing_dirs, 3, d) + [d]
    h = _add_h(atoms, o, 0.98, d, candidate_dirs=h_candidates, ignore_indices={si, o})
    return o, h


def _add_nh_on_si(atoms: Atoms, si: int, direction: np.ndarray, h_count: int) -> tuple[int, list[int]]:
    d = _unit_vector(direction)
    pos_n = atoms.positions[si] + d * 1.74
    n = _append_atom(atoms, "N", pos_n)
    hs = []
    if h_count == 1:
        hs.append(_append_atom(atoms, "H", pos_n + d * 1.02))
    elif h_count >= 2:
        h_dirs = _tetrahedral_missing_directions([-d], 3, d)
        for h_dir in h_dirs[:2]:
            hs.append(_append_atom(atoms, "H", pos_n + h_dir * 1.02))
    return n, hs


def _candidate_dirs_around(direction: np.ndarray, *, max_angle_deg: float = 65.0) -> list[np.ndarray]:
    """Generate deterministic directions around a preferred outward vector."""

    primary = _unit_vector(direction)
    e1, e2 = _perpendicular_basis(primary, np.array([1.0, 0.0, 0.0]))
    dirs = [primary]
    for theta_deg in (15.0, 30.0, 45.0, 60.0, max_angle_deg):
        theta = math.radians(theta_deg)
        for phi in np.linspace(0.0, 2.0 * math.pi, 12, endpoint=False):
            dirs.append(_unit_vector(math.cos(theta) * primary + math.sin(theta) * (math.cos(float(phi)) * e1 + math.sin(float(phi)) * e2), primary))
    return dirs


def _add_h_safe(atoms: Atoms, anchor: int, length_A: float, direction: np.ndarray) -> int:
    return _add_h(atoms, anchor, length_A, direction, candidate_dirs=_candidate_dirs_around(direction), ignore_indices={anchor})


def _add_nh_on_si_safe(atoms: Atoms, si: int, direction: np.ndarray, h_count: int) -> tuple[int, list[int]]:
    d = _select_direction_by_clearance(atoms, si, 1.74, _candidate_dirs_around(direction), ignore_indices={si}, prefer=direction)
    n = _append_atom(atoms, "N", atoms.positions[si] + d * 1.74)
    n_existing_dirs = [_unit_vector(atoms.positions[si] - atoms.positions[n], -d)]
    h_candidates = _tetrahedral_missing_directions(n_existing_dirs, 3, d) + _candidate_dirs_around(d)
    hs = []
    for _ in range(h_count):
        hs.append(_add_h(atoms, n, 1.02, d, candidate_dirs=h_candidates, ignore_indices={si, n}))
    return n, hs


def _empty_passivation_counts() -> dict[str, int]:
    return {
        "SiOH_from_Si": 0,
        "SiH_from_Si": 0,
        "O_H": 0,
        "SiNH_from_Si": 0,
        "SiNH2_from_Si": 0,
        "N_H": 0,
    }


def passivate_cut_bond_dangling_sites(
    slab: Atoms,
    broken_bonds: list[dict[str, Any]],
    material: Literal["SiO2", "SiNx", "SiON"],
) -> tuple[Atoms, dict[str, int]]:
    """Passivate only dangling sites created by explicitly broken cut bonds.

    This is the default for amorphous SiNx/SiON slabs.  Global nominal-valence
    completion can over-passivate intrinsic undercoordinated sites already
    present in the amorphous bulk.  The cut-bond variant instead uses the
    periodic bulk as the reference and caps only Si--N/Si--O bonds that crossed
    the new vacuum boundary.
    """

    out = slab.copy()
    symbols = slab.get_chemical_symbols()
    z = slab.positions[:, 2]
    z_mid = float(0.5 * (np.min(z) + np.max(z)))
    grouped: dict[int, list[dict[str, Any]]] = {}
    for rec in broken_bonds:
        grouped.setdefault(int(rec["i"]), []).append(rec)
        grouped.setdefault(int(rec["j"]), []).append(rec)
    additions = _empty_passivation_counts()
    for idx in sorted(grouped):
        sym = symbols[idx]
        dangling = len(grouped[idx])
        outward = np.array([0.0, 0.0, 1.0 if slab.positions[idx, 2] >= z_mid else -1.0])
        if material == "SiO2":
            if sym == "Si":
                if dangling >= 3:
                    _add_oh_on_si(out, idx, outward)
                    _add_oh_on_si(out, idx, outward)
                    _add_h_safe(out, idx, 1.48, outward)
                    additions["SiOH_from_Si"] += 2
                    additions["SiH_from_Si"] += 1
                elif dangling == 2:
                    _add_oh_on_si(out, idx, outward)
                    _add_h_safe(out, idx, 1.48, outward)
                    additions["SiOH_from_Si"] += 1
                    additions["SiH_from_Si"] += 1
                elif dangling == 1:
                    _add_oh_on_si(out, idx, outward)
                    additions["SiOH_from_Si"] += 1
            elif sym == "O" and dangling >= 1:
                _add_h_safe(out, idx, 0.98, outward)
                additions["O_H"] += 1
        else:
            if sym == "Si":
                if dangling >= 3:
                    _add_nh_on_si_safe(out, idx, outward, 1)
                    _add_h_safe(out, idx, 1.48, outward)
                    additions["SiNH_from_Si"] += 1
                    additions["SiH_from_Si"] += 1
                elif dangling == 2:
                    _add_nh_on_si_safe(out, idx, outward, 1)
                    additions["SiNH_from_Si"] += 1
                elif dangling == 1:
                    _add_nh_on_si_safe(out, idx, outward, 2)
                    additions["SiNH2_from_Si"] += 1
            elif sym == "N" and dangling > 0:
                for _ in range(min(dangling, 2)):
                    _add_h_safe(out, idx, 1.02, outward)
                    additions["N_H"] += 1
            elif sym == "O" and dangling > 0:
                _add_h_safe(out, idx, 0.98, outward)
                additions["O_H"] += 1
    _assert_passivation_sane(out, stage="cut-bond post-passivation")
    return out, additions


def cleave_and_passivate_cut_bonds(atoms: Atoms, spec: KimSurfaceWorkflowSpec, cut_fractional_z: float) -> CleavagePassivationResult:
    slab = cleave_slab_at_fractional_z(atoms, spec, cut_fractional_z)
    labels = _cut_bond_labels_for_material(spec.material)
    broken = broken_bonds_for_cleaved_slab(atoms, slab, labels=labels)
    passivated, additions = passivate_cut_bond_dangling_sites(slab, broken, spec.material)
    sanity = passivation_sanity_report(passivated)
    return CleavagePassivationResult(
        slab=slab,
        passivated=passivated,
        cut_fractional_z=float(cut_fractional_z) % 1.0,
        broken_bonds=broken,
        additions=additions,
        sanity=sanity,
        method="cut_bond_only",
        messages=[
            f"passivated {len(broken)} explicit cut-crossing network bonds by cut-bond-only {spec.material} rule",
            "intrinsic amorphous-bulk undercoordination was left unchanged by this passivator",
        ],
    )


def cleave_and_passivate_surface(atoms: Atoms, spec: KimSurfaceWorkflowSpec, bulk_index: int, cleavage_index: int) -> CleavagePassivationResult:
    """Cleave and passivate using material-specific policies.

    SiO2 keeps the established global Kim dangling-bond completion because the
    silica OH-count benchmark expects all exposed undercoordinated Si/O valences
    to be hydroxylated/hydrogenated.  SiNx/SiON uses the cut-bond passivator to
    avoid corrupting amorphous nitride bulk defects that were not created by the
    slab cut.
    """

    cut = select_cleavage_fractional_z(atoms, spec, bulk_index, cleavage_index)
    if spec.material in {"SiNx", "SiON"}:
        return cleave_and_passivate_cut_bonds(atoms, spec, cut)

    slab = cleave_slab_at_fractional_z(atoms, spec, cut)
    passivated, additions = passivate_dangling_bonds(slab, spec.material)
    sanity = passivation_sanity_report(passivated)
    return CleavagePassivationResult(
        slab=slab,
        passivated=passivated,
        cut_fractional_z=float(cut) % 1.0,
        broken_bonds=broken_bonds_for_cleaved_slab(atoms, slab, labels=_cut_bond_labels_for_material(spec.material)),
        additions=additions,
        sanity=sanity,
        method="global_dangling_bond_completion",
        messages=["passivated SiO2 by global Kim dangling-bond completion after cleavage"],
    )


def _assert_passivation_sane(atoms: Atoms, *, stage: str) -> dict[str, Any]:
    report = passivation_sanity_report(atoms)
    if not report["passed"]:
        raise ValueError(f"{stage} passivation sanity gate failed: {json.dumps(report, sort_keys=True)}")
    return report


def passivate_dangling_bonds(atoms: Atoms, material: Literal["SiO2", "SiNx", "SiON"]) -> tuple[Atoms, dict[str, int]]:
    """Passivate all dangling bonds using Kim's lookup table and tetrahedral geometry."""

    out = atoms.copy()
    bonds = classify_bonds(out)
    symbols0 = out.get_chemical_symbols()
    additions = _empty_passivation_counts()
    candidates = detect_dangling_bonds(out, material, bonds=bonds)
    for site in candidates:
        i, sym, dangling = site.atom_index, site.element, site.dangling_bonds
        if dangling <= 0:
            continue
        outward = _outward_direction(out, i)
        if sym == "Si":
            existing_dirs = _heavy_neighbor_directions(i, out, symbols0, bonds)
            missing_dir_sets = _tetrahedral_missing_direction_sets(existing_dirs, dangling, outward)
            missing_dirs = missing_dir_sets[0]
        else:
            direction = _away_from_heavy_neighbors_direction(i, out, symbols0, bonds)
        if material == "SiO2":
            if sym == "Si":
                if dangling == 3:
                    best: tuple[tuple[float, float], list[np.ndarray], int] | None = None
                    for dirs in missing_dir_sets:
                        o_clear = [_new_atom_clearance_A(out, i, 1.62, d, {i}) for d in dirs]
                        h_clear = [_new_h_safety_A(out, i, 1.48, d, {i}) for d in dirs]
                        h_idx_i = max(range(len(dirs)), key=lambda n: (min(h_clear[n], min(o_clear[m] for m in range(len(dirs)) if m != n)), h_clear[n]))
                        score = (min(h_clear[h_idx_i], min(o_clear[m] for m in range(len(dirs)) if m != h_idx_i)), sum(o_clear) + sum(h_clear))
                        if best is None or score > best[0]:
                            best = (score, dirs, h_idx_i)
                    assert best is not None
                    _, missing_dirs, h_idx = best
                    oh_dirs = [d for n, d in enumerate(missing_dirs) if n != h_idx]
                    _add_oh_on_si(out, i, oh_dirs[0])
                    _add_oh_on_si(out, i, oh_dirs[1])
                    _add_h(out, i, 1.48, missing_dirs[h_idx])
                    additions["SiOH_from_Si"] += 2
                    additions["SiH_from_Si"] += 1
                elif dangling == 2:
                    best2: tuple[tuple[float, float], list[np.ndarray], int] | None = None
                    for dirs in missing_dir_sets:
                        o_clear = [_new_atom_clearance_A(out, i, 1.62, d, {i}) for d in dirs]
                        h_clear = [_new_h_safety_A(out, i, 1.48, d, {i}) for d in dirs]
                        h_idx_i = max(range(len(dirs)), key=lambda n: (min(h_clear[n], o_clear[1 - n]), h_clear[n]))
                        score = (min(h_clear[h_idx_i], o_clear[1 - h_idx_i]), sum(o_clear) + sum(h_clear))
                        if best2 is None or score > best2[0]:
                            best2 = (score, dirs, h_idx_i)
                    assert best2 is not None
                    _, missing_dirs, h_idx = best2
                    oh_dir = missing_dirs[1 - h_idx]
                    _add_oh_on_si(out, i, oh_dir)
                    _add_h(out, i, 1.48, missing_dirs[h_idx])
                    additions["SiOH_from_Si"] += 1
                    additions["SiH_from_Si"] += 1
                elif dangling == 1:
                    missing_dirs = max(missing_dir_sets, key=lambda dirs: _new_atom_clearance_A(out, i, 1.62, dirs[0], {i}))
                    _add_oh_on_si(out, i, missing_dirs[0])
                    additions["SiOH_from_Si"] += 1
            elif sym == "O" and dangling >= 1:
                h_dirs = _tetrahedral_missing_directions(_heavy_neighbor_directions(i, out, symbols0, bonds), 3, direction) + [direction]
                _add_h(out, i, 0.98, direction, candidate_dirs=h_dirs, ignore_indices={i})
                additions["O_H"] += 1
        else:
            if sym == "Si":
                if dangling == 3:
                    best3: tuple[tuple[float, float], list[np.ndarray], int] | None = None
                    for dirs in missing_dir_sets:
                        n_clear = [_new_atom_clearance_A(out, i, 1.74, d, {i}) for d in dirs]
                        h_clear = [_new_h_safety_A(out, i, 1.48, d, {i}) for d in dirs]
                        h_idx_i = max(range(len(dirs)), key=lambda n: (min(h_clear[n], max(n_clear[m] for m in range(len(dirs)) if m != n)), h_clear[n]))
                        score = (min(h_clear[h_idx_i], max(n_clear[m] for m in range(len(dirs)) if m != h_idx_i)), sum(n_clear) + sum(h_clear))
                        if best3 is None or score > best3[0]:
                            best3 = (score, dirs, h_idx_i)
                    assert best3 is not None
                    _, missing_dirs, h_idx = best3
                    n_dir = next(d for n, d in enumerate(missing_dirs) if n != h_idx)
                    _add_nh_on_si(out, i, n_dir, 1)
                    _add_h(out, i, 1.48, missing_dirs[h_idx])
                    additions["SiNH_from_Si"] += 1
                    additions["SiH_from_Si"] += 1
                elif dangling == 2:
                    _add_nh_on_si(out, i, missing_dirs[0], 1)
                    additions["SiNH_from_Si"] += 1
                elif dangling == 1:
                    missing_dirs = max(missing_dir_sets, key=lambda dirs: _new_atom_clearance_A(out, i, 1.74, dirs[0], {i}))
                    _add_nh_on_si(out, i, missing_dirs[0], 2)
                    additions["SiNH2_from_Si"] += 1
            elif sym == "N" and dangling > 0:
                if dangling >= 2:
                    h_dirs = _tetrahedral_missing_directions(_heavy_neighbor_directions(i, out, symbols0, bonds), 2, direction)
                    _append_atom(out, "H", out.positions[i] + h_dirs[0] * 1.02)
                    _append_atom(out, "H", out.positions[i] + h_dirs[1] * 1.02)
                    additions["N_H"] += 2
                elif dangling == 1:
                    h_dirs = _tetrahedral_missing_directions(_heavy_neighbor_directions(i, out, symbols0, bonds), 2, direction) + [direction]
                    _add_h(out, i, 1.02, direction, candidate_dirs=h_dirs, ignore_indices={i})
                    additions["N_H"] += 1
            elif sym == "O" and dangling >= 1:
                h_dirs = _tetrahedral_missing_directions(_heavy_neighbor_directions(i, out, symbols0, bonds), 3, direction) + [direction]
                _add_h(out, i, 0.98, direction, candidate_dirs=h_dirs, ignore_indices={i})
                additions["O_H"] += 1
    _assert_passivation_sane(out, stage="post-passivation")
    return out, additions


def kim_projected_surface_indices(atoms: Atoms, candidates: Iterable[int] | None = None, *, side: Literal["top", "bottom"] = "top") -> list[int]:
    """Kim projected O/N surface classifier.

    A candidate O/N atom is exposed on the top surface if no non-bonded atom
    with z > z_i projects into its xy covalent-radius circle. For the bottom
    side the rule is evaluated after inverting z.

    Bonded H atoms on OH/NHx groups are ignored as blockers; otherwise the
    functional group's own H would cap the O/N anchor and erase silanols/amines,
    contradicting the Kim surface-site counts this classifier is meant to test.
    """

    symbols = atoms.get_chemical_symbols()
    if candidates is None:
        candidates = [i for i, s in enumerate(symbols) if s in {"O", "N"}]
    bonds = classify_bonds(atoms)
    conn = connectivity_from_bonds(bonds, len(atoms))
    pos = atoms.positions
    exposed: list[int] = []
    for i in candidates:
        radius = float(covalent_radii[atomic_numbers[symbols[i]]])
        if side == "top":
            above = [j for j in range(len(atoms)) if j != i and pos[j, 2] > pos[i, 2]]
        else:
            above = [j for j in range(len(atoms)) if j != i and pos[j, 2] < pos[i, 2]]
        blocked = False
        for j in above:
            if symbols[j] == "H" and j in conn[i]:
                continue
            dxdy = pos[j, :2] - pos[i, :2]
            if float(np.linalg.norm(dxdy)) <= radius:
                blocked = True
                break
        if not blocked:
            exposed.append(int(i))
    return exposed


def kim_projected_surface_set(atoms: Atoms, *, expose_sides: Literal["top_only", "top+bottom"] = "top+bottom") -> set[int]:
    top = set(kim_projected_surface_indices(atoms, side="top"))
    if expose_sides == "top_only":
        return top
    return top | set(kim_projected_surface_indices(atoms, side="bottom"))


def _neighbor_indices(anchor: int, symbols: list[str], bonds: dict[tuple[int, int], Any], symbol: str | None = None) -> list[int]:
    out = []
    for i, j in bonds:
        if i == anchor or j == anchor:
            other = j if i == anchor else i
            if symbol is None or symbols[other] == symbol:
                out.append(other)
    return out


def _angle_deg(a: np.ndarray, b: np.ndarray, c: np.ndarray) -> float:
    v1 = a - b
    v2 = c - b
    den = float(np.linalg.norm(v1) * np.linalg.norm(v2))
    if den <= 1e-12:
        return 0.0
    return float(np.degrees(np.arccos(np.clip(float(np.dot(v1, v2) / den), -1.0, 1.0))))


def classify_kim_sites(atoms: Atoms, *, expose_sides: Literal["top_only", "top+bottom"] = "top+bottom", previous_bonds: Any = None) -> dict[str, Any]:
    bonds = classify_bonds(atoms, previous_bonds=previous_bonds)
    conn = connectivity_from_bonds(bonds, len(atoms))
    symbols = atoms.get_chemical_symbols()
    exposed = kim_projected_surface_set(atoms, expose_sides=expose_sides)

    oh: list[int] = []
    oh_h: dict[int, int] = {}
    oh_si: dict[int, list[int]] = {}
    nh: list[int] = []
    nh2: list[int] = []
    sih: list[int] = []
    bridge: list[int] = []
    for i, sym in enumerate(symbols):
        neigh = conn[i]
        h_neighbors = [j for j in neigh if symbols[j] == "H"]
        si_neighbors = [j for j in neigh if symbols[j] == "Si"]
        if sym == "O":
            if h_neighbors and si_neighbors:
                oh.append(i)
                oh_h[i] = h_neighbors[0]
                oh_si[i] = si_neighbors
            elif len(si_neighbors) >= 2:
                bridge.append(i)
        elif sym == "N":
            if len(h_neighbors) >= 2 and si_neighbors:
                nh2.append(i)
            elif len(h_neighbors) == 1 and si_neighbors:
                nh.append(i)
            elif len(si_neighbors) >= 2:
                bridge.append(i)
        elif sym == "Si" and h_neighbors:
            sih.append(i)

    # Kim's reported densities are surface-site densities, so restrict O/N
    # functional groups to the projected-exposed anchors before taxonomy. This
    # avoids counting buried OH/NHx generated by a proxy static network.
    oh = [i for i in oh if i in exposed]
    nh = [i for i in nh if i in exposed]
    nh2 = [i for i in nh2 if i in exposed]
    bridge = [i for i in bridge if i in exposed]

    si_to_oh: dict[int, list[int]] = {}
    for o in oh:
        for si in oh_si.get(o, []):
            si_to_oh.setdefault(si, []).append(o)
    geminal = {o for group in si_to_oh.values() if len(group) >= 2 for o in group}

    vicinal: set[int] = set()
    for n, o1 in enumerate(oh):
        for o2 in oh[n + 1 :]:
            if float(atoms.get_distance(o1, o2, mic=True)) >= 4.5:
                continue
            sis1 = oh_si.get(o1, [])
            sis2 = oh_si.get(o2, [])
            if not sis1 or not sis2:
                continue
            if min(float(atoms.get_distance(a, b, mic=True)) for a in sis1 for b in sis2) >= 5.5:
                continue
            h1 = oh_h.get(o1)
            h2 = oh_h.get(o2)
            angle_ok = False
            if h1 is not None:
                angle_ok = angle_ok or _angle_deg(atoms.positions[o1], atoms.positions[h1], atoms.positions[o2]) >= 110.0
            if h2 is not None:
                angle_ok = angle_ok or _angle_deg(atoms.positions[o2], atoms.positions[h2], atoms.positions[o1]) >= 110.0
            if angle_ok:
                vicinal.update([o1, o2])

    isolated = [o for o in oh if o not in vicinal and o not in geminal]
    counts = {
        "total_OH": len(oh),
        "vicinal_OH": len(vicinal),
        "isolated_OH": len(isolated),
        "geminal_OH": len(geminal),
        "SiH": len(sih),
        "NH2": len(nh2),
        "NH": len(nh),
        "OH_on_SiON": len(oh),
        "bridge_sites": len(bridge),
        "projected_exposed_ON": len(exposed),
    }
    indices = {
        "total_OH": oh,
        "vicinal_OH": sorted(vicinal),
        "isolated_OH": isolated,
        "geminal_OH": sorted(geminal),
        "SiH": sih,
        "NH2": nh2,
        "NH": nh,
        "bridge_sites": bridge,
        "projected_exposed_ON": sorted(exposed),
    }
    return {"counts": counts, "indices": indices, "bonds": bonds, "exposed": exposed}


def _blocked_by_footprint(atoms: Atoms, anchor: int, radius_A: float, *, side: Literal["top", "bottom"], bonds: dict[tuple[int, int], Any] | None = None) -> bool:
    pos = atoms.positions
    symbols = atoms.get_chemical_symbols()
    bonds = bonds if bonds is not None else classify_bonds(atoms)
    bonded = set(_neighbor_indices(anchor, symbols, bonds))
    for j in range(len(atoms)):
        if j == anchor or j in bonded or symbols[j] == "H":
            continue
        dz = pos[j, 2] - pos[anchor, 2]
        # Projection already catches direct caps. The footprint test is a more
        # permissive inhibitor-scale blockage test: only atoms meaningfully
        # outside the surface in the approach direction block the site.
        if side == "top" and dz <= 1.5:
            continue
        if side == "bottom" and dz >= -1.5:
            continue
        if float(np.linalg.norm(pos[j, :2] - pos[anchor, :2])) < radius_A:
            return True
    return False


def accessibility_filter(
    atoms: Atoms,
    site_indices: Iterable[int],
    *,
    snapshots: list[Atoms] | None = None,
    footprint_radius_A: float = 3.0,
    persistence_threshold: float = 0.8,
    expose_sides: Literal["top_only", "top+bottom"] = "top+bottom",
) -> dict[str, Any]:
    site_indices = sorted(set(int(i) for i in site_indices))
    top_exposed = set(kim_projected_surface_indices(atoms, candidates=site_indices, side="top"))
    bottom_exposed = set() if expose_sides == "top_only" else set(kim_projected_surface_indices(atoms, candidates=site_indices, side="bottom"))
    exposed = top_exposed | bottom_exposed
    structurally_accessible = []
    bonds = classify_bonds(atoms)
    for i in site_indices:
        top_ok = i in top_exposed and not _blocked_by_footprint(atoms, i, footprint_radius_A, side="top", bonds=bonds)
        bottom_ok = i in bottom_exposed and not _blocked_by_footprint(atoms, i, footprint_radius_A, side="bottom", bonds=bonds)
        if top_ok or bottom_ok:
            structurally_accessible.append(i)
    persistence: dict[int, float] = {i: 1.0 for i in structurally_accessible}
    if snapshots:
        # Precompute snapshot site/exposure sets once. The naive nested version
        # reclassified every snapshot for every site and dominated GPU UMA runs.
        snapshot_present_sets: list[set[int]] = []
        for snap in snapshots:
            snap_sites = classify_kim_sites(snap, expose_sides=expose_sides)["indices"]
            snap_all = set(snap_sites.get("total_OH", []) + snap_sites.get("NH2", []) + snap_sites.get("NH", []))
            snapshot_present_sets.append(snap_all & kim_projected_surface_set(snap, expose_sides=expose_sides))
        for i in structurally_accessible:
            present = sum(1 for present_set in snapshot_present_sets if i in present_set)
            persistence[i] = present / max(1, len(snapshots))
    accessible = [i for i in structurally_accessible if persistence.get(i, 0.0) >= persistence_threshold]
    return {
        "accessible_indices": accessible,
        "structurally_accessible_indices": structurally_accessible,
        "persistence": persistence,
        "accessible_count": len(accessible),
        "structural_count": len(structurally_accessible),
    }


def _termination_count(counts: dict[str, int], material: str) -> int:
    if material == "SiO2":
        return int(counts.get("total_OH", 0))
    return int(counts.get("NH2", 0) + counts.get("NH", 0) + counts.get("OH_on_SiON", 0))


def _row_from_surface(
    atoms: Atoms,
    spec: KimSurfaceWorkflowSpec,
    bulk_index: int,
    cleavage_index: int,
    cut_fractional_z: float,
    messages: list[str],
    passivation_counts: dict[str, int],
    fallback_reason: str | None,
    output_dir: Path,
    snapshots: list[Atoms],
    snapshot_steps: list[int] | None = None,
) -> dict[str, Any]:
    classification = classify_kim_sites(atoms, expose_sides=spec.expose_sides)
    counts = classification["counts"]
    indices = classification["indices"]
    area = cell_area_nm2(atoms)
    exposure_area = area * (2.0 if spec.expose_sides == "top+bottom" else 1.0)
    reactive = indices["total_OH"] if spec.material == "SiO2" else sorted(set(indices["NH2"] + indices["NH"] + indices["total_OH"]))
    snapshots_for_analysis = [] if spec.defer_snapshot_analysis else snapshots
    acc = accessibility_filter(
        atoms,
        reactive,
        snapshots=snapshots_for_analysis,
        footprint_radius_A=spec.inhibitor_footprint_radius_A,
        persistence_threshold=spec.persistence_threshold,
        expose_sides=spec.expose_sides,
    )
    surface_hash = sha256_json({
        "spec": spec.model_dump(mode="json"),
        "bulk_index": bulk_index,
        "cleavage_index": cleavage_index,
        "symbols": atoms.get_chemical_symbols(),
        "positions": np.round(atoms.positions, 5).tolist(),
        "cell": np.round(atoms.cell.array, 5).tolist(),
    })[:16]
    structure_dir = output_dir / "structures"
    structure_dir.mkdir(parents=True, exist_ok=True)
    structure_path = structure_dir / f"kim_native_{spec.material.lower()}_b{bulk_index}_c{cleavage_index}_{surface_hash}.extxyz"
    write(structure_path, atoms)
    snapshot_paths: list[str] = []
    snapshot_velocity_paths: list[str] = []
    logged_snapshot_steps: list[int] = []
    snapshot_restart_manifest_path: str | None = None
    trajectory_path: str | None = None
    velocities_path: str | None = None
    if snapshots:
        artifact_log = write_restart_artifacts(
            snapshots,
            structure_dir / f"{surface_hash}_process_restarts",
            stem=surface_hash,
            timestep_fs=spec.md_timestep_fs,
            snapshot_interval=spec.process_md_snapshot_interval,
            snapshot_steps=snapshot_steps,
        )
        snapshot_paths = artifact_log.snapshot_paths
        snapshot_velocity_paths = artifact_log.velocity_paths
        logged_snapshot_steps = artifact_log.snapshot_steps
        snapshot_restart_manifest_path = artifact_log.manifest_path
        if spec.defer_snapshot_analysis:
            traj = structure_dir / f"{surface_hash}_process_trajectory.extxyz"
            write(traj, snapshots)
            trajectory_path = str(traj)
            vel = structure_dir / f"{surface_hash}_process_velocities.npz"
            np.savez_compressed(
                vel,
                momenta=np.array([snap.get_momenta() for snap in snapshots]),
                velocities=np.array([snap.get_velocities() for snap in snapshots]),
                timestep_fs=spec.md_timestep_fs,
                snapshot_interval=spec.process_md_snapshot_interval,
                snapshot_steps=np.array(artifact_log.snapshot_steps, dtype=int),
            )
            velocities_path = str(vel)
    term_after = _termination_count(counts, spec.material)
    # Passivation creates initial terminations immediately before anneal; with no
    # exact pre-anneal classifier persisted, survival is a conservative structural
    # ratio relative to all passivation-added X-H groups.
    initial_terms = passivation_counts.get("SiOH_from_Si", 0) + passivation_counts.get("O_H", 0) + passivation_counts.get("SiNH_from_Si", 0) + passivation_counts.get("SiNH2_from_Si", 0) + passivation_counts.get("N_H", 0)
    survival = min(1.0, term_after / max(1, initial_terms)) if initial_terms else None
    row: dict[str, Any] = {
        "workflow_label": spec.label,
        "material": spec.material,
        "surface_id": surface_hash,
        "bulk_index": bulk_index,
        "cleavage_index": cleavage_index,
        "cut_fractional_z": cut_fractional_z,
        "composition": json.dumps(spec.composition, sort_keys=True),
        "density_g_cm3": spec.density_g_cm3,
        "area_nm2": area,
        "exposure_area_nm2": exposure_area,
        "natoms": len(atoms),
        "structure_path": str(structure_path),
        "n_process_snapshots": len(snapshots),
        "snapshot_paths": json.dumps(snapshot_paths),
        "snapshot_velocity_paths": json.dumps(snapshot_velocity_paths),
        "snapshot_steps": json.dumps(logged_snapshot_steps),
        "snapshot_restart_manifest_path": snapshot_restart_manifest_path,
        "trajectory_path": trajectory_path,
        "velocities_path": velocities_path,
        "snapshot_analysis_deferred": spec.defer_snapshot_analysis,
        "fallback_reason": fallback_reason,
        "protocol_messages": " | ".join(messages),
        "passivation_counts": json.dumps(passivation_counts, sort_keys=True),
        "termination_survival_fraction": survival,
        "accessible_total_count": acc["accessible_count"],
        "accessible_total_density_nm2": acc["accessible_count"] / exposure_area,
        "accessible_structural_count": acc["structural_count"],
        "accessible_structural_density_nm2": acc["structural_count"] / exposure_area,
        "accessible_total_ratio": acc["accessible_count"] / max(1, len(reactive)),
    }
    for key, value in counts.items():
        row[f"count_{key}"] = int(value)
        row[f"density_{key}_nm2"] = float(value) / exposure_area
    return row


def build_kim_surface_ensemble(spec: KimSurfaceWorkflowSpec, output_dir: str | Path = "state/kim_native_benchmark") -> list[dict[str, Any]]:
    spec = _defaulted_spec(spec)
    outdir = Path(output_dir)
    outdir.mkdir(parents=True, exist_ok=True)
    rows: list[dict[str, Any]] = []
    for b in range(spec.n_bulks):
        bulk = generate_equivalent_bulk(spec, b)
        bulk, bulk_messages, bulk_fallback = condition_bulk_by_protocol(bulk, spec, b)
        if spec.material in {"SiNx", "SiON"} and spec.remove_isolated_n2:
            bulk, n_removed = remove_isolated_n2_like_molecules(bulk)
            bulk_messages.append(f"removed {n_removed} isolated N2-like molecules")
        for c in range(spec.cleavages_per_bulk):
            cleavage_passivation = cleave_and_passivate_surface(bulk, spec, b, c)
            cut = cleavage_passivation.cut_fractional_z
            passivated = cleavage_passivation.passivated
            pass_counts = cleavage_passivation.additions
            pass_sanity = _assert_passivation_sane(passivated, stage="post-passivation")
            messages = list(bulk_messages) + [
                f"cleaved along z at fractional cut {cut:.4f}",
                f"vacuum={spec.vacuum_A:g} A",
                f"passivation_method={cleavage_passivation.method}",
                *cleavage_passivation.messages,
                f"broken_cut_bonds={len(cleavage_passivation.broken_bonds)}",
                f"post-passivation sanity passed: min_nonbonded_A={pass_sanity['min_nonbonded_A']}",
            ]
            fallback = bulk_fallback
            pre_relax = _run_practical_md(passivated, spec, phase="pre_anneal_relax", temperature_K=0.0, steps=spec.pre_anneal_relax_steps)
            relaxed = pre_relax.atoms
            messages.extend(pre_relax.messages)
            fallback = fallback or pre_relax.fallback_reason
            pre_relax_sanity = _assert_passivation_sane(relaxed, stage="pre-anneal relaxation")
            messages.append(f"pre-anneal sanity passed: min_nonbonded_A={pre_relax_sanity['min_nonbonded_A']}")
            pre_anneal_safe = relaxed.copy()
            anneal = _run_practical_md(
                relaxed,
                spec,
                phase="anneal",
                temperature_K=spec.anneal_T_K,
                steps=spec.max_md_steps_per_phase,
                rng_seed=spec.random_seed + 1000003 * b + 10007 * c + 401,
            )
            relaxed = anneal.atoms
            messages.extend(anneal.messages)
            fallback = fallback or anneal.fallback_reason
            if spec.max_md_steps_per_phase > 0:
                anneal_sanity = passivation_sanity_report(relaxed)
                if anneal_sanity["passed"]:
                    messages.append(f"post-anneal sanity passed: min_nonbonded_A={anneal_sanity['min_nonbonded_A']}")
                else:
                    reason = f"post-anneal UMA stability check failed; falling back to pre-anneal relaxed surface: {json.dumps(anneal_sanity, sort_keys=True)}"
                    messages.append(reason)
                    fallback = fallback or reason
                    relaxed = pre_anneal_safe
            relax = _run_practical_md(relaxed, spec, phase="final_relax", temperature_K=0.0, steps=spec.final_relax_steps)
            relaxed = relax.atoms
            messages.extend(relax.messages)
            fallback = fallback or relax.fallback_reason
            process = _run_practical_md(
                relaxed,
                spec,
                phase="process_md",
                temperature_K=473.0,
                steps=spec.process_md_steps,
                snapshots=True,
                rng_seed=spec.random_seed + 1000003 * b + 10007 * c + 503,
            )
            relaxed = process.atoms
            messages.extend(process.messages)
            fallback = fallback or process.fallback_reason
            rows.append(_row_from_surface(relaxed, spec, b, c, cut, messages, pass_counts, fallback, outdir, process.snapshots, process.snapshot_steps))
    return rows


def _ci95(values: list[float]) -> tuple[float | None, float | None]:
    vals = np.array([v for v in values if v is not None and math.isfinite(float(v))], dtype=float)
    if len(vals) == 0:
        return None, None
    if len(vals) == 1:
        return float(vals[0]), float(vals[0])
    sem = float(np.std(vals, ddof=1) / math.sqrt(len(vals)))
    mean = float(np.mean(vals))
    return max(0.0, mean - 1.96 * sem), mean + 1.96 * sem


def summarize_rows(rows: list[dict[str, Any]], spec: KimSurfaceWorkflowSpec) -> dict[str, Any]:
    metrics = [
        "density_total_OH_nm2",
        "density_vicinal_OH_nm2",
        "density_isolated_OH_nm2",
        "density_geminal_OH_nm2",
        "density_SiH_nm2",
        "density_NH2_nm2",
        "density_NH_nm2",
        "density_bridge_sites_nm2",
        "accessible_total_density_nm2",
        "accessible_total_ratio",
        "termination_survival_fraction",
    ]
    by_material: dict[str, Any] = {}
    for material in sorted({r["material"] for r in rows}):
        group = [r for r in rows if r["material"] == material]
        stats: dict[str, Any] = {"n_independent_surfaces": len(group), "surface_to_surface_variance": {}}
        for m in metrics:
            vals = [float(r[m]) for r in group if m in r and r[m] is not None and str(r[m]) != "nan"]
            if not vals:
                continue
            lo, hi = _ci95(vals)
            stats[m] = {
                "mean": float(np.mean(vals)),
                "median": float(np.median(vals)),
                "ci95_low": lo,
                "ci95_high": hi,
                "variance": float(np.var(vals, ddof=1)) if len(vals) > 1 else 0.0,
            }
            stats["surface_to_surface_variance"][m] = stats[m]["variance"]
        by_material[material] = stats
    return {
        "workflow_label": spec.label,
        "claim_discipline": "unconstrained Kim-protocol UMA-native ensemble; not exact Kim DFT/AIMD reproduction unless run with equivalent DFT/AIMD structures",
        "target_density_absent": True,
        "spec": spec.model_dump(mode="json"),
        "kim_reference_values": KIM_REFERENCES,
        "n_surfaces": len(rows),
        "materials": by_material,
        "outperformance_tests": {
            "sio2_total_oh_vs_kim_6p1_nm2": "compare after generation only; no fitting",
            "sio2_accessible_oh_vs_expt_4p5_nm2": "accessibility-filter comparison after generation only; no fitting",
            "sio2_vicinal_isolated_geminal_vs_kim": "Kim/IUPAC classifier",
            "sinx_nh2_nh_vs_kim_approx_4_4_nm2": "emergent values from composition/cleavage/passivation",
        },
    }


def write_results_csv(rows: list[dict[str, Any]], path: str | Path) -> None:
    import csv

    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    fieldnames = sorted({k for r in rows for k in r})
    with path.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        for r in rows:
            writer.writerow(r)


def analyze_saved_trajectory(
    trajectory_path: str | Path,
    *,
    material: Literal["SiO2", "SiNx", "SiON"],
    output_json: str | Path | None = None,
    output_csv: str | Path | None = None,
    expose_sides: Literal["top_only", "top+bottom"] = "top+bottom",
    footprint_radius_A: float = 3.0,
) -> dict[str, Any]:
    """Post-process a saved multi-frame trajectory after MD is complete."""

    frames = read(trajectory_path, index=":")
    rows: list[dict[str, Any]] = []
    for frame_i, atoms in enumerate(frames):
        cls = classify_kim_sites(atoms, expose_sides=expose_sides)
        counts = cls["counts"]
        indices = cls["indices"]
        area = cell_area_nm2(atoms)
        exposure_area = area * (2.0 if expose_sides == "top+bottom" else 1.0)
        reactive = indices["total_OH"] if material == "SiO2" else sorted(set(indices["NH2"] + indices["NH"] + indices["total_OH"]))
        acc = accessibility_filter(atoms, reactive, snapshots=None, footprint_radius_A=footprint_radius_A, expose_sides=expose_sides)
        row = {
            "frame": frame_i,
            "natoms": len(atoms),
            "area_nm2": area,
            "exposure_area_nm2": exposure_area,
            "accessible_count": acc["accessible_count"],
            "accessible_density_nm2": acc["accessible_count"] / exposure_area,
        }
        for key, value in counts.items():
            row[f"count_{key}"] = int(value)
            row[f"density_{key}_nm2"] = float(value) / exposure_area
        rows.append(row)
    summary = {
        "trajectory_path": str(trajectory_path),
        "material": material,
        "n_frames": len(rows),
        "frame_rows": rows,
        "means": {k: float(np.mean([r[k] for r in rows])) for k in rows[0] if k.startswith("density_") or k == "accessible_density_nm2"} if rows else {},
    }
    if output_csv is not None:
        write_results_csv(rows, output_csv)
    if output_json is not None:
        out = Path(output_json)
        out.parent.mkdir(parents=True, exist_ok=True)
        out.write_text(json.dumps(summary, indent=2), encoding="utf-8")
    return summary


def make_kim_native_figure(rows: list[dict[str, Any]], output_stem: str = "kim_native_vs_reference", output_dir: str | Path = "state/kim_native_benchmark/figures") -> tuple[Path, Path]:
    import matplotlib.pyplot as plt

    try:
        import sys

        style_path = Path(".agents/skills/paper-figure-style/scripts").resolve()
        if str(style_path) not in sys.path:
            sys.path.append(str(style_path))
        from paper_style import apply_paper_style, get_palette, save_paper_figure

        apply_paper_style()
        palette = get_palette()
        save_func = save_paper_figure
    except Exception:  # pragma: no cover - style helper is repo-local
        palette = {"blue": "#0072B2", "vermillion": "#D55E00", "teal": "#009E73", "gray": "#666666", "black": "#000000"}
        save_func = None

    def vals(material: str, key: str) -> list[float]:
        return [float(r.get(key, 0.0)) for r in rows if r.get("material") == material]

    fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.0), constrained_layout=True)
    ax = axes[0]
    sio2_total = vals("SiO2", "density_total_OH_nm2")
    sio2_acc = vals("SiO2", "accessible_total_density_nm2")
    data = [sio2_total, sio2_acc]
    labels = [f"Total OH\n(n={len(sio2_total)})", f"Accessible OH\n(n={len(sio2_acc)})"]
    for i, arr in enumerate(data):
        if arr:
            ax.scatter(np.full(len(arr), i) + np.linspace(-0.08, 0.08, len(arr)), arr, color=palette["blue" if i == 0 else "teal"], s=26, alpha=0.75, zorder=3)
            ax.errorbar(i, np.mean(arr), yerr=[[np.mean(arr) - _ci95(arr)[0]], [_ci95(arr)[1] - np.mean(arr)]], color="black", capsize=3, marker="_", ms=16, lw=1.1)
    ax.axhline(KIM_REFERENCES["sio2_total_oh_nm2"], color=palette["vermillion"], ls="--", lw=1.0, label="Kim total OH 6.1")
    ax.axhline(KIM_REFERENCES["sio2_accessible_oh_expt_nm2"], color=palette["gray"], ls=":", lw=1.0, label="Expt accessible ~4.5")
    ax.set_xticks(range(len(labels)), labels)
    ax.set_ylabel("Density (nm$^{-2}$)")
    ax.text(-0.12, 1.04, "A", transform=ax.transAxes, weight="bold")
    ax.legend(frameon=False, fontsize=7)

    ax = axes[1]
    nh2 = vals("SiNx", "density_NH2_nm2") + vals("SiON", "density_NH2_nm2")
    nh = vals("SiNx", "density_NH_nm2") + vals("SiON", "density_NH_nm2")
    data = [nh2, nh]
    labels = [f"NH$_2$\n(n={len(nh2)})", f"NH\n(n={len(nh)})"]
    for i, arr in enumerate(data):
        if arr:
            ax.scatter(np.full(len(arr), i) + np.linspace(-0.08, 0.08, len(arr)), arr, color=palette["purple"] if "purple" in palette and i == 0 else palette["blue"], s=26, alpha=0.75, zorder=3)
            ax.errorbar(i, np.mean(arr), yerr=[[np.mean(arr) - _ci95(arr)[0]], [_ci95(arr)[1] - np.mean(arr)]], color="black", capsize=3, marker="_", ms=16, lw=1.1)
    ax.axhline(KIM_REFERENCES["sinx_nh2_nm2"], color=palette["vermillion"], ls="--", lw=1.0, label="Kim ~4")
    ax.set_xticks(range(len(labels)), labels)
    ax.set_ylabel("Density (nm$^{-2}$)")
    ax.text(-0.12, 1.04, "B", transform=ax.transAxes, weight="bold")
    ax.legend(frameon=False, fontsize=7)

    figure_dir = Path(output_dir)
    figure_dir.mkdir(parents=True, exist_ok=True)
    if save_func is not None:
        save_func(fig, output_stem, output_dir=str(figure_dir))
    else:
        fig.savefig(figure_dir / f"{output_stem}.pdf", bbox_inches="tight")
        fig.savefig(figure_dir / f"{output_stem}.png", dpi=300, bbox_inches="tight")
    plt.close(fig)
    return figure_dir / f"{output_stem}.pdf", figure_dir / f"{output_stem}.png"


def _write_kim_outputs(rows: list[dict[str, Any]], summary: dict[str, Any], output_dir: str | Path, make_figure: bool) -> tuple[Path, Path, Path | None, Path | None]:
    outdir = Path(output_dir)
    outdir.mkdir(parents=True, exist_ok=True)
    table_path = outdir / "kim_native_surface_results.csv"
    summary_path = outdir / "kim_native_surface_summary.json"
    write_results_csv(rows, table_path)
    summary_path.write_text(json.dumps(summary, indent=2), encoding="utf-8")
    fig_pdf = fig_png = None
    if make_figure:
        fig_pdf, fig_png = make_kim_native_figure(rows, output_dir=outdir / "figures")
    (outdir / "run_manifest.json").write_text(json.dumps({"summary": summary, "table": str(table_path), "figure_pdf": str(fig_pdf) if fig_pdf else None}, indent=2), encoding="utf-8")
    return table_path, summary_path, fig_pdf, fig_png


def run_kim_workflow(spec: KimSurfaceWorkflowSpec, output_dir: str | Path = "state/kim_native_benchmark", make_figure: bool = True) -> KimWorkflowResult:
    spec = _defaulted_spec(spec)
    rows = build_kim_surface_ensemble(spec, output_dir=output_dir)
    summary = summarize_rows(rows, spec)
    table_path, summary_path, fig_pdf, fig_png = _write_kim_outputs(rows, summary, output_dir, make_figure)
    return KimWorkflowResult(spec, rows, summary, Path(output_dir), table_path, summary_path, fig_pdf, fig_png)


def run_kim_native_benchmark(specs: list[KimSurfaceWorkflowSpec], output_dir: str | Path = "state/kim_native_benchmark", make_figure: bool = True) -> KimWorkflowResult:
    if not specs:
        raise ValueError("at least one KimSurfaceWorkflowSpec is required")
    defaulted = [_defaulted_spec(s) for s in specs]
    rows: list[dict[str, Any]] = []
    for spec in defaulted:
        material_dir = Path(output_dir) / spec.material.lower()
        rows.extend(build_kim_surface_ensemble(spec, output_dir=material_dir))
    summary = summarize_rows(rows, defaulted[0])
    summary["specs"] = [s.model_dump(mode="json") for s in defaulted]
    summary["spec"] = "multiple Kim-native material specs; see specs[]"
    table_path, summary_path, fig_pdf, fig_png = _write_kim_outputs(rows, summary, output_dir, make_figure)
    return KimWorkflowResult(defaulted[0], rows, summary, Path(output_dir), table_path, summary_path, fig_pdf, fig_png)


def _spec_for_preset(args: argparse.Namespace) -> KimSurfaceWorkflowSpec:
    material = args.material
    if args.preset == "smoke":
        n_bulks, cleavages, max_steps, final_relax, process = 1, 2, args.max_md_steps_per_phase, args.final_relax_steps, args.process_md_steps
    elif args.preset == "kim-scale":
        n_bulks, cleavages, max_steps, final_relax, process = 3, 2, args.max_md_steps_per_phase, args.final_relax_steps, args.process_md_steps
    elif args.preset == "ensemble":
        n_bulks, cleavages, max_steps, final_relax, process = max(20, args.n_bulks), args.cleavages_per_bulk, args.max_md_steps_per_phase, args.final_relax_steps, args.process_md_steps
    else:
        n_bulks, cleavages, max_steps, final_relax, process = args.n_bulks, args.cleavages_per_bulk, args.max_md_steps_per_phase, args.final_relax_steps, args.process_md_steps
    composition = json.loads(args.composition) if args.composition else {}
    return KimSurfaceWorkflowSpec(
        material=material,
        composition=composition,
        density_g_cm3=args.density_g_cm3,
        n_bulks=n_bulks,
        cleavages_per_bulk=cleavages,
        vacuum_A=args.vacuum_A,
        random_seed=args.random_seed,
        md_backend=args.md_backend,
        uma_checkpoint_path=args.uma_checkpoint,
        md_timestep_fs=args.md_timestep_fs,
        md_friction_timescale_fs=args.md_friction_timescale_fs,
        max_md_steps_per_phase=max_steps,
        final_relax_steps=final_relax,
        pre_anneal_relax_steps=args.pre_anneal_relax_steps,
        process_md_steps=process,
        process_md_snapshot_interval=args.process_md_snapshot_interval,
        defer_snapshot_analysis=args.defer_snapshot_analysis,
        inhibitor_footprint_radius_A=args.inhibitor_footprint_radius_A,
        persistence_threshold=args.persistence_threshold,
        label="Kim-protocol UMA-native" if args.md_backend == "uma" else f"Kim-protocol {args.md_backend} smoke/fallback",
        provenance={"runner": "asdkit.surfaces.kim_workflow", "preset": args.preset},
    )


def main() -> None:
    parser = argparse.ArgumentParser(description="Run Kim-protocol unconstrained native surface workflow (no target densities)")
    parser.add_argument("--analyze-trajectory", help="post-process an existing multi-frame extxyz trajectory and exit")
    parser.add_argument("--analyze-material", choices=["SiO2", "SiNx", "SiON"], default="SiO2")
    parser.add_argument("--analysis-output-json", default="state/kim_native_benchmark/kim_native_snapshot_analysis.json")
    parser.add_argument("--analysis-output-csv", default="state/kim_native_benchmark/kim_native_snapshot_analysis.csv")
    parser.add_argument("--preset", choices=["smoke", "kim-scale", "ensemble", "custom"], default="smoke")
    parser.add_argument("--material", choices=["SiO2", "SiNx", "SiON", "both"], default="SiO2")
    parser.add_argument("--composition", help='JSON composition override, e.g. {"Si":2,"O":4}')
    parser.add_argument("--density-g-cm3", type=float)
    parser.add_argument("--n-bulks", type=int, default=1)
    parser.add_argument("--cleavages-per-bulk", type=int, default=2)
    parser.add_argument("--vacuum-A", type=float, default=15.0)
    parser.add_argument("--random-seed", type=int, default=0)
    parser.add_argument("--md-backend", choices=["none", "uma", "lj_smoke"], default="uma")
    parser.add_argument("--uma-checkpoint")
    parser.add_argument("--md-timestep-fs", type=float, default=0.25)
    parser.add_argument(
        "--md-friction-timescale-fs",
        type=float,
        default=1000.0,
        help="Langevin damping timescale tau; friction gamma=1/tau. Default 1000 fs = 1 ps; use 500 fs for stronger coupling in short melt-quench runs.",
    )
    parser.add_argument("--max-md-steps-per-phase", type=int, default=0, help="shortening knob; 0 records protocol but skips high-T MD")
    parser.add_argument("--final-relax-steps", type=int, default=0)
    parser.add_argument("--pre-anneal-relax-steps", type=int, default=50, help="short 0 K FIRE/UMA relaxation after passivation and before 1000 K anneal")
    parser.add_argument("--process-md-steps", type=int, default=0)
    parser.add_argument("--process-md-snapshot-interval", type=int, default=5, help="write one coordinate snapshot and one mapped velocities restart file every N MD steps")
    parser.add_argument("--defer-snapshot-analysis", action="store_true", help="write one trajectory/velocity file during MD and skip expensive snapshot persistence analysis until post-processing")
    parser.add_argument("--inhibitor-footprint-radius-A", type=float, default=3.0)
    parser.add_argument("--persistence-threshold", type=float, default=0.8)
    parser.add_argument("--output-dir", default="state/kim_native_benchmark")
    parser.add_argument("--no-figure", action="store_true")
    args = parser.parse_args()
    if args.analyze_trajectory:
        summary = analyze_saved_trajectory(
            args.analyze_trajectory,
            material=args.analyze_material,
            output_json=args.analysis_output_json,
            output_csv=args.analysis_output_csv,
            footprint_radius_A=args.inhibitor_footprint_radius_A,
        )
        print(json.dumps({"trajectory": args.analyze_trajectory, "n_frames": summary["n_frames"], "json": args.analysis_output_json, "csv": args.analysis_output_csv}, indent=2))
        return
    if args.material == "both":
        specs = []
        for material in ("SiO2", "SiON"):
            args.material = material
            specs.append(_spec_for_preset(args))
        result = run_kim_native_benchmark(specs, output_dir=args.output_dir, make_figure=not args.no_figure)
    else:
        spec = _spec_for_preset(args)
        result = run_kim_workflow(spec, output_dir=args.output_dir, make_figure=not args.no_figure)
    print(json.dumps({"label": result.spec.label, "n_surfaces": len(result.rows), "table": str(result.table_path), "summary": str(result.summary_path), "figure_pdf": str(result.figure_pdf) if result.figure_pdf else None}, indent=2))


if __name__ == "__main__":
    main()
