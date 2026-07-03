from __future__ import annotations

import numpy as np
from ase import Atoms
from ase.calculators.calculator import Calculator, all_changes

from asdkit.surfaces.thermostat import (
    DEFAULT_LANGEVIN_TAU_FS,
    initialize_thermal_velocities,
    langevin_gamma_fs_inv,
    make_langevin_dynamics,
    rng_from_seed,
)


class ZeroForceCalculator(Calculator):
    implemented_properties = ["energy", "forces"]

    def calculate(self, atoms=None, properties=("energy", "forces"), system_changes=all_changes):
        super().calculate(atoms, properties, system_changes)
        self.results["energy"] = 0.0
        self.results["forces"] = np.zeros((len(atoms), 3))


def _argon_cluster() -> Atoms:
    return Atoms(
        "Ar8",
        positions=[
            (0.0, 0.0, 0.0),
            (3.8, 0.0, 0.0),
            (0.0, 3.8, 0.0),
            (0.0, 0.0, 3.8),
            (3.8, 3.8, 0.0),
            (3.8, 0.0, 3.8),
            (0.0, 3.8, 3.8),
            (3.8, 3.8, 3.8),
        ],
        cell=[16, 16, 16],
        pbc=False,
    )


def test_production_langevin_tau_matches_agentic_batch_policy():
    assert DEFAULT_LANGEVIN_TAU_FS == 1000.0
    assert abs(langevin_gamma_fs_inv(DEFAULT_LANGEVIN_TAU_FS) - 0.001) < 1e-15


def test_exact_thermal_velocity_initialisation_scales_with_target_temperature():
    cold = _argon_cluster()
    hot = _argon_cluster()

    t_cold = initialize_thermal_velocities(cold, 300.0, rng=rng_from_seed(11), exact_temperature=True)
    t_hot = initialize_thermal_velocities(hot, 1200.0, rng=rng_from_seed(11), exact_temperature=True)

    assert abs(t_cold - 300.0) < 1e-9
    assert abs(t_hot - 1200.0) < 1e-9
    assert abs(hot.get_kinetic_energy() / cold.get_kinetic_energy() - 4.0) < 1e-9
    assert np.linalg.norm(cold.get_momenta().sum(axis=0)) < 1e-10
    assert np.linalg.norm(hot.get_momenta().sum(axis=0)) < 1e-10


def test_langevin_random_kick_gets_hotter_with_hotter_thermostat():
    cold = _argon_cluster()
    hot = _argon_cluster()
    for atoms in (cold, hot):
        atoms.calc = ZeroForceCalculator()
        atoms.set_velocities(np.zeros((len(atoms), 3)))

    cold_dyn = make_langevin_dynamics(cold, timestep_fs=1.0, temperature_K=100.0, friction_timescale_fs=100.0, rng=rng_from_seed(23))
    hot_dyn = make_langevin_dynamics(hot, timestep_fs=1.0, temperature_K=10000.0, friction_timescale_fs=100.0, rng=rng_from_seed(23))
    cold_dyn.run(1)
    hot_dyn.run(1)

    assert cold_dyn.fix_com is False
    assert hot_dyn.fix_com is False
    assert hot.get_kinetic_energy() > 50.0 * cold.get_kinetic_energy()
