from __future__ import annotations

import numpy as np

from asdkit.core.ledger import sha256_json
from asdkit.core.schemas import AttainabilityContour, CalcRecord, CheckResult, RecordStatus
from asdkit.kinetics.selectivity import forecast_selectivity
from asdkit.validate.checks import finite_check


def attainability_contour(
    *,
    candidate_id: str,
    surface_ensemble_id: str,
    sin_site_density_values: list[float],
    nh2_fraction_values: list[float],
    nh2_blocking: float,
    nh_blocking: float,
    target_selectivity: float = 0.90,
    provenance_hashes: list[str] | None = None,
) -> AttainabilityContour:
    values: list[list[float]] = []
    for density in sin_site_density_values:
        row = []
        for frac in nh2_fraction_values:
            forecast = forecast_selectivity(
                candidate_id=candidate_id,
                gs_surface="ensemble_sio2",
                ngs_surface="ensemble_sinx",
                ngs_site_densities_nm2={"NH2": density * frac, "NH": density * (1.0 - frac)},
                blocking_probabilities={"NH2": nh2_blocking, "NH": nh_blocking},
                gs_final_thickness_A=100.0,
                provenance_hashes=provenance_hashes or [],
            )
            row.append(float(forecast.s_at_10nm - target_selectivity))
        values.append(row)
    return AttainabilityContour(
        candidate_ids=[candidate_id],
        surface_ensemble_id=surface_ensemble_id,
        grid_axes={"sin_site_density_nm2": sin_site_density_values, "sin_nh2_fraction": nh2_fraction_values},
        contour_values=values,
        provenance_hashes=provenance_hashes or [],
    )


def contour_record(**kwargs) -> CalcRecord:
    contour = attainability_contour(**kwargs)
    flat = [v for row in contour.contour_values for v in row]
    checks = [
        CheckResult(name="contour_grid_nonempty", passed=bool(flat), message=f"{len(flat)} grid cells"),
        finite_check("contour_values_finite", flat),
    ]
    return CalcRecord(
        kind="contour",
        tier="kinetic",
        inputs={k: v for k, v in kwargs.items()},
        outputs={"attainability_contour": contour.model_dump(mode="json"), "contour_hash": sha256_json(contour)},
        checks=checks,
        status=RecordStatus.accepted if all(c.passed for c in checks) else RecordStatus.rejected,
    )
