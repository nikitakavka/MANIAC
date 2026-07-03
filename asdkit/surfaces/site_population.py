from __future__ import annotations

import itertools
from typing import Any

import numpy as np

from asdkit.core.ledger import sha256_json
from asdkit.core.schemas import CalcRecord, CheckResult, RecordStatus, SurfaceEnsembleSpec, SurfaceReport
from asdkit.validate.checks import finite_check


def _linspace_range(rng: tuple[float, float, int]) -> list[float]:
    low, high, n = rng
    return [float(x) for x in np.linspace(low, high, int(n))]


def ensemble_from_reports(reports: list[SurfaceReport], *, density_span: float = 0.25, points: int = 5) -> tuple[SurfaceEnsembleSpec, list[dict[str, Any]]]:
    if not reports:
        raise ValueError("at least one SurfaceReport is required")
    anchors = [r.surface_hash for r in reports]
    by_material = {r.material: r for r in reports}
    sweep_ranges: dict[str, tuple[float, float, int]] = {}
    if "a-SiO2" in by_material:
        r = by_material["a-SiO2"]
        d = r.total_site_density_nm2
        span = max(d * density_span, r.density_uncertainty_nm2 or 0.0)
        sweep_ranges["sio2_oh_density_nm2"] = (max(0.1, d - span), d + span, points)
    if "a-SiNx" in by_material:
        r = by_material["a-SiNx"]
        d = r.total_site_density_nm2
        nh2 = r.site_class_counts.get("NH2", 0)
        nh = r.site_class_counts.get("NH", 0)
        frac = nh2 / max(1, nh2 + nh)
        persistence_pad = max(0.0, r.persistence_uncertainty or 0.0)
        density_pad = max(d * density_span, r.density_uncertainty_nm2 or 0.0)
        ratio_pad = min(0.5, 0.25 + persistence_pad)
        sweep_ranges["sin_site_density_nm2"] = (max(0.1, d - density_pad), d + density_pad, points)
        sweep_ranges["sin_nh2_fraction"] = (max(0.0, frac - ratio_pad), min(1.0, frac + ratio_pad), points)
        if r.nearest_neighbor_spacing_stats_A.get("mean") is not None:
            mean_spacing = float(r.nearest_neighbor_spacing_stats_A["mean"])
            spacing_pad = max(mean_spacing * density_span, r.spacing_uncertainty_A or 0.0)
            sweep_ranges["sin_spacing_mean_A"] = (max(0.5, mean_spacing - spacing_pad), mean_spacing + spacing_pad, points)
    spec = SurfaceEnsembleSpec(
        anchor_surface_hashes=anchors,
        sweep_ranges=sweep_ranges,
        grid_definition={
            "anchored_uncertainty": {
                r.surface_hash: {
                    "density_uncertainty_nm2": r.density_uncertainty_nm2,
                    "spacing_uncertainty_A": r.spacing_uncertainty_A,
                    "persistence_uncertainty": r.persistence_uncertainty,
                }
                for r in reports
            }
        },
        provenance_hashes=anchors,
    )
    axes = {k: _linspace_range(v) for k, v in sweep_ranges.items()}
    grid = []
    keys = list(axes)
    for values in itertools.product(*(axes[k] for k in keys)):
        point = dict(zip(keys, values, strict=True))
        point["ensemble_point_id"] = sha256_json({"anchors": anchors, "point": point})[:16]
        grid.append(point)
    return spec, grid


def ensemble_record(reports: list[SurfaceReport], *, density_span: float = 0.25, points: int = 5) -> CalcRecord:
    spec, grid = ensemble_from_reports(reports, density_span=density_span, points=points)
    numeric_values = []
    for point in grid:
        numeric_values.extend(v for k, v in point.items() if isinstance(v, (int, float)))
    checks = [
        CheckResult(name="grid_nonempty", passed=bool(grid), message=f"{len(grid)} ensemble points generated"),
        finite_check("grid_values_finite", numeric_values),
    ]
    return CalcRecord(
        kind="surface_ensemble",
        tier="surface",
        inputs={"reports": [r.model_dump(mode="json") for r in reports], "density_span": density_span, "points": points},
        outputs={"ensemble_spec": spec.model_dump(mode="json"), "grid": grid},
        checks=checks,
        status=RecordStatus.accepted if all(c.passed for c in checks) else RecordStatus.rejected,
    )
