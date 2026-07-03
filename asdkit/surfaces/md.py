from __future__ import annotations

from dataclasses import dataclass, field
import os
from pathlib import Path

import numpy as np
from ase import Atoms
from ase.calculators.calculator import Calculator
from ase.constraints import FixAtoms
from ase.optimize import BFGS

from asdkit.core.schemas import SurfaceSpec
from asdkit.surfaces.bonds import classify_bonds, oh_nh_termination_count, site_class_counts, termination_survival_fraction
from asdkit.surfaces.thermostat import (
    DEFAULT_LANGEVIN_TAU_FS,
    initialize_thermal_velocities,
    kinetic_temperature_K,
    make_langevin_dynamics,
    rng_from_seed,
)


class BackendUnavailable(RuntimeError):
    pass


@dataclass
class MDSamplingResult:
    final_atoms: Atoms
    snapshots: list[Atoms]
    initial_counts: dict[str, int]
    final_counts: dict[str, int]
    snapshot_counts: list[dict[str, int]] = field(default_factory=list)
    snapshot_steps: list[int] = field(default_factory=list)
    termination_survival_fraction: float | None = None
    messages: list[str] = field(default_factory=list)


def uma_calculator(checkpoint_path: str | None) -> Calculator:
    """Construct a fairchem-core>=2.21 UMA ASE calculator lazily.

    fairchem is intentionally *not* a main-project dependency because this repo's
    default numpy pin is newer than fairchem currently allows. Run UMA jobs from
    an isolated environment containing fairchem-core==2.21.0 and numpy<2.5.
    Set ``ASDKIT_UMA_DEVICE=cuda`` to use a GPU in that isolated environment.
    """

    if checkpoint_path is None:
        raise BackendUnavailable("UMA backend requested but no checkpoint path was supplied")
    ckpt = Path(checkpoint_path)
    if not ckpt.exists():
        raise BackendUnavailable(f"UMA checkpoint does not exist: {ckpt}")
    try:
        from fairchem.core import FAIRChemCalculator, pretrained_mlip  # type: ignore
    except Exception as exc:  # pragma: no cover - depends on optional isolated fairchem env
        raise BackendUnavailable(
            "fairchem-core>=2.21.0 is not installed in this interpreter; run UMA from an isolated env "
            "with fairchem-core==2.21.0 and numpy<2.5"
        ) from exc

    device = os.environ.get("ASDKIT_UMA_DEVICE", "cpu")
    try:
        predict_unit = pretrained_mlip.load_predict_unit(str(ckpt), device=device)
    except TypeError:
        try:
            predict_unit = pretrained_mlip.load_predict_unit(checkpoint_path=str(ckpt), device=device)
        except TypeError:
            predict_unit = pretrained_mlip.load_predict_unit(str(ckpt))
    try:
        return FAIRChemCalculator(predict_unit, task_name="omat")  # type: ignore[no-any-return]
    except TypeError:
        return FAIRChemCalculator(predict_unit=predict_unit, task_name="omat")  # type: ignore[no-any-return]


def calculator_from_spec(spec: SurfaceSpec) -> Calculator:
    if spec.md_backend == "uma":
        return uma_calculator(spec.uma_checkpoint_path)
    if spec.md_backend == "lj_smoke":
        from ase.calculators.lj import LennardJones

        return LennardJones(epsilon=0.05, sigma=2.3, rc=8.0)
    raise BackendUnavailable("no MD backend selected; set md_backend='uma' for UMA or 'lj_smoke' for smoke tests")


def _bottom_third_indices(atoms: Atoms) -> list[int]:
    if len(atoms) == 0:
        return []
    z = atoms.positions[:, 2]
    zmin = float(np.min(z))
    zmax = float(np.max(z))
    cutoff = zmin + (zmax - zmin) / 3.0
    return [int(i) for i, zi in enumerate(z) if float(zi) <= cutoff]


def _apply_bottom_freeze(atoms: Atoms) -> list[int]:
    frozen = _bottom_third_indices(atoms)
    if frozen:
        atoms.set_constraint(FixAtoms(indices=frozen))
    return frozen


def _enforce_timestep_policy(spec: SurfaceSpec, initial_counts: dict[str, int]) -> None:
    if oh_nh_termination_count(initial_counts) > 0 and spec.md_timestep_fs > 0.5:
        raise BackendUnavailable(
            f"H-terminated surface requested md_timestep_fs={spec.md_timestep_fs:.3g}; "
            "Surface Builder v2 policy requires <=0.5 fs"
        )


def run_relaxation_and_md(atoms: Atoms, spec: SurfaceSpec) -> MDSamplingResult:
    """Run real ASE relaxation/finite-T sampling when an explicit backend exists.

    UMA is used only through an optional fairchem ASE calculator in an isolated
    fairchem/numpy-compatible env. The LJ backend is deliberately labelled
    smoke-test only; it exercises trajectory/stability plumbing, not physics.
    """

    work = atoms.copy()
    work.calc = calculator_from_spec(spec)
    initial_bonds = classify_bonds(work)
    initial_counts = site_class_counts(work, initial_bonds)
    _enforce_timestep_policy(spec, initial_counts)
    frozen = _apply_bottom_freeze(work)
    messages: list[str] = [f"md_backend={spec.md_backend}", f"frozen_bottom_third_atoms={len(frozen)}"]

    if spec.anneal_steps > 0:
        opt = BFGS(work, logfile=None)
        opt.run(fmax=0.25, steps=min(spec.anneal_steps, 100))
        messages.append(f"relaxed with BFGS for <= {min(spec.anneal_steps, 100)} steps")

    snapshots: list[Atoms] = []
    snapshot_counts: list[dict[str, int]] = []
    snapshot_steps: list[int] = []
    previous_bonds = initial_bonds
    if spec.process_md_steps > 0:
        t_k = spec.process_condition.ALD_process_T_K or spec.process_condition.anneal_T_K or spec.process_condition.preparation_T_K or 473.0
        rng = rng_from_seed(spec.random_seed + 104729)
        t_initial = initialize_thermal_velocities(work, t_k, rng=rng, exact_temperature=True)
        # Match the production UMA/bulk-MD policy: tau=1000 fs by default
        # (gamma=0.001 fs^-1), with COM projection disabled.
        dyn = make_langevin_dynamics(
            work,
            timestep_fs=spec.md_timestep_fs,
            temperature_K=t_k,
            friction_timescale_fs=DEFAULT_LANGEVIN_TAU_FS,
            rng=rng,
            logfile=None,
        )
        for step in range(1, spec.process_md_steps + 1):
            dyn.run(1)
            if step % spec.md_snapshot_interval == 0 or step == spec.process_md_steps:
                snap = work.copy()
                snap.calc = None
                bonds = classify_bonds(snap, previous_bonds=previous_bonds)
                previous_bonds = bonds
                counts = site_class_counts(snap, bonds)
                snapshots.append(snap)
                snapshot_counts.append(counts)
                snapshot_steps.append(int(step))
        messages.append(
            f"sampled {len(snapshots)} NVT snapshots at {t_k:.1f} K "
            f"(dt={spec.md_timestep_fs:g} fs, Langevin tau={DEFAULT_LANGEVIN_TAU_FS:g} fs, "
            f"initial kinetic T={t_initial:.1f} K, final kinetic T={kinetic_temperature_K(work):.1f} K)"
        )

    final_bonds = classify_bonds(work, previous_bonds=previous_bonds)
    final_counts = site_class_counts(work, final_bonds)
    final = work.copy()
    final.calc = None
    return MDSamplingResult(
        final_atoms=final,
        snapshots=snapshots,
        initial_counts=initial_counts,
        final_counts=final_counts,
        snapshot_counts=snapshot_counts,
        snapshot_steps=snapshot_steps,
        termination_survival_fraction=termination_survival_fraction(initial_counts, final_counts),
        messages=messages,
    )
