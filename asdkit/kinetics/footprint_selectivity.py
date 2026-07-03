from __future__ import annotations

"""Minimal footprint-aware selectivity model: turn per-site blocking into an
effective NGS blocked fraction, a residual NGS growth, and S at a target GS
thickness.

Chain (deliberately simple, all quantities explicit):

    blocked_sites   = sum_k  density_k * p_block_k                 [sites/nm^2]
    chem_fraction   = blocked_sites / total_ngs_density           [0..1]
    areal_coverage  = min(1, blocked_sites * footprint_nm2)       [0..1]  (steric cap)
    eff_blocked     = min(chem_fraction, areal_coverage)          [0..1]  (tighter limit wins)
    residual_frac   = 1 - eff_blocked
    ngs_growth_frac = baseline_ngs_fraction * residual_frac       (prompt-anchored)
    ngs_thk         = gs_thk * ngs_growth_frac
    S               = (gs_thk - ngs_thk) / (gs_thk + ngs_thk)

`baseline_ngs_fraction` anchors to the prompt's SiN-on-SiN example (S=0.78 at
16 A -> NGS/GS growth fraction). This is a coverage->selectivity *estimate*, not a
kinetic simulation; it is meant for ranking + order-of-magnitude S, and inherits
all the uncertainty of the per-site blocking probabilities feeding it.
"""

from dataclasses import dataclass

PROMPT_BASELINE_NGS_FRACTION = (1.0 - 0.78) / (1.0 + 0.78)  # ~0.1236


@dataclass(frozen=True)
class SelectivityEstimate:
    residual_ngs_density_nm2: float
    eff_blocked_fraction: float
    ngs_residual_growth_nm: float
    s_at_target: float
    footprint_limited: bool


def predict_selectivity(
    ngs_site_densities_nm2: dict[str, float],
    blocking_probabilities: dict[str, float],
    footprint_A2: float,
    *,
    gs_target_nm: float = 10.0,
    baseline_ngs_fraction: float = PROMPT_BASELINE_NGS_FRACTION,
) -> SelectivityEstimate:
    footprint_nm2 = max(footprint_A2, 1.0) / 100.0
    total = sum(max(0.0, d) for d in ngs_site_densities_nm2.values())
    blocked_sites = sum(
        max(0.0, ngs_site_densities_nm2[k]) * min(1.0, max(0.0, blocking_probabilities.get(k, 0.0)))
        for k in ngs_site_densities_nm2
    )
    chem_fraction = blocked_sites / total if total > 0 else 0.0
    areal_coverage = min(1.0, blocked_sites * footprint_nm2)
    eff_blocked = min(chem_fraction, areal_coverage)
    residual_frac = 1.0 - eff_blocked
    residual_density = total * residual_frac
    gs_A = gs_target_nm * 10.0
    ngs_A = gs_A * baseline_ngs_fraction * residual_frac
    s = (gs_A - ngs_A) / (gs_A + ngs_A) if (gs_A + ngs_A) > 0 else 0.0
    return SelectivityEstimate(
        residual_ngs_density_nm2=residual_density,
        eff_blocked_fraction=eff_blocked,
        ngs_residual_growth_nm=ngs_A / 10.0,
        s_at_target=s,
        footprint_limited=areal_coverage < chem_fraction,
    )
