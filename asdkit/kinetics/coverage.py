from __future__ import annotations

import math

KBT_EV_300K = 8.617333262145e-5 * 300.0


def blocking_probability(energy_eV: float, *, temperature_K: float = 473.0, chemical_potential_eV: float = -0.35) -> float:
    """Map adsorption/blocking free-energy proxy to bounded coverage probability.

    Negative energies indicate favorable blocking. The chemical-potential offset is an
    explicit process prior, not a hidden fitted constant.
    """

    kbt = 8.617333262145e-5 * temperature_K
    x = -(energy_eV - chemical_potential_eV) / max(kbt, 1e-9)
    if x > 60:
        return 1.0
    if x < -60:
        return 0.0
    return 1.0 / (1.0 + math.exp(-x))


def residual_reactive_density(site_densities_nm2: dict[str, float], blocking_probabilities: dict[str, float]) -> float:
    residual = 0.0
    for kind, density in site_densities_nm2.items():
        if kind == "siloxane_bridge":
            continue
        residual += max(0.0, density) * (1.0 - min(1.0, max(0.0, blocking_probabilities.get(kind, 0.0))))
    return residual
