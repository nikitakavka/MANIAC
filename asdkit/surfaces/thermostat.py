"""Shared velocity initialisation and Langevin thermostat helpers for surface MD.

ASE's Langevin implementation is reliable, but two defaults are easy to misuse in
short, high-temperature surface-builder runs:

- ``thermalize_momenta(exact_temperature=False)`` samples the target
  temperature only in expectation.  For the small slabs/clusters used here, the
  instantaneous kinetic temperature can be far from the requested thermostat
  temperature, so heating phases can start with too small/large a velocity kick.
- ``Langevin(fixcm=True)`` is deprecated in ASE because its center-of-mass
  projection does not strictly sample the correct NVT momentum distribution,
  especially for small systems.

These helpers make those choices explicit and shared across the Kim-native and
Surface Builder v2 MD paths.
"""

from __future__ import annotations

from typing import Any

import numpy as np
from ase import Atoms, units
from ase.md.langevin import Langevin
from ase.md.velocitydistribution import Stationary, ZeroRotation, force_temperature, thermalize_momenta

UINT32_MOD = 2**32

# Production UMA/bulk-MD policy shared with
# docs/md_batch_workflow.md.
# ``tau=1000 fs`` is the corrected default for few-ps melt/quench jobs; use
# 500 fs only as an explicitly stronger-coupled run profile.
DEFAULT_LANGEVIN_TIMESTEP_FS = 1.0
DEFAULT_LANGEVIN_TAU_FS = 1000.0
STRONG_LANGEVIN_TAU_FS = 500.0


def rng_from_seed(seed: int | None) -> np.random.Generator | None:
    """Return a deterministic NumPy generator accepted by ASE, or ``None``.

    ASE accepts RNG objects with a ``standard_normal`` method.  Folding into the
    uint32 range keeps phase-derived seeds portable across NumPy versions.
    """

    if seed is None:
        return None
    return np.random.default_rng(int(seed) % UINT32_MOD)


def langevin_gamma_fs_inv(timescale_fs: float) -> float:
    """Convert a Langevin damping timescale tau in fs to gamma in fs^-1."""

    if timescale_fs <= 0:
        raise ValueError(f"Langevin timescale must be positive, got {timescale_fs!r}")
    return 1.0 / float(timescale_fs)


def langevin_friction_from_timescale_fs(timescale_fs: float) -> float:
    """Convert a Langevin damping timescale tau in fs to ASE friction units."""

    return langevin_gamma_fs_inv(timescale_fs) / units.fs


def kinetic_temperature_K(atoms: Atoms) -> float:
    """Current instantaneous kinetic temperature in K."""

    return float(atoms.get_temperature()) if len(atoms) else 0.0


def initialize_thermal_velocities(
    atoms: Atoms,
    temperature_K: float,
    *,
    rng: Any | None = None,
    exact_temperature: bool = True,
    remove_translation: bool = True,
    remove_rotation: bool = True,
) -> float:
    """Initialise velocities for a finite-T MD phase and return T_kin.

    ``exact_temperature=True`` intentionally rescales the sampled velocities to
    the requested kinetic temperature after removing translation/rotation.  This
    is preferable for the very short high-T smoke/UMA runs in this project: when
    the thermostat is made hotter, the initial kinetic kick is actually hotter
    instead of depending on a small-N Maxwell draw.
    """

    if temperature_K <= 0 or len(atoms) == 0:
        atoms.set_velocities(np.zeros((len(atoms), 3)))
        return 0.0

    thermalize_momenta(atoms, temperature_K=float(temperature_K), exact_temperature=exact_temperature, rng=rng)
    if remove_translation:
        Stationary(atoms, preserve_temperature=True)
    if remove_rotation and len(atoms) > 1:
        ZeroRotation(atoms, preserve_temperature=True)
    if exact_temperature:
        # Stationary/ZeroRotation preserve the incoming temperature, but an
        # explicit final rescale guards future ASE default changes and makes the
        # contract of this helper unambiguous.
        force_temperature(atoms, float(temperature_K), unit="K")
    return kinetic_temperature_K(atoms)


def make_langevin_dynamics(
    atoms: Atoms,
    *,
    timestep_fs: float,
    temperature_K: float,
    friction_timescale_fs: float,
    rng: Any | None = None,
    logfile: str | None = None,
    fixcm: bool = False,
) -> Langevin:
    """Construct an ASE Langevin object with project-consistent units/defaults.

    ``fixcm=False`` avoids ASE's deprecated COM projection, whose random-kick
    correction can bias small-system kinetic temperatures.  Callers that need COM
    removal should do it explicitly during velocity initialisation or via an ASE
    constraint appropriate for their system.
    """

    return Langevin(
        atoms,
        timestep=float(timestep_fs) * units.fs,
        temperature_K=float(temperature_K),
        friction=langevin_friction_from_timescale_fs(float(friction_timescale_fs)),
        logfile=logfile,
        rng=rng,
        fixcm=fixcm,
    )
