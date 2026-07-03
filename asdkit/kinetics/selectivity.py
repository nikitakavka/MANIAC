from __future__ import annotations

import numpy as np

from asdkit.core.schemas import CalcRecord, CheckResult, RecordStatus, SelectivityForecast
from asdkit.kinetics.coverage import residual_reactive_density
from asdkit.validate.checks import finite_check, prompt_baseline_check

PROMPT_BASELINE_NGS_FRACTION = (1.0 - 0.78) / (1.0 + 0.78)


def selectivity(gs_thickness_A: np.ndarray, ngs_thickness_A: np.ndarray) -> np.ndarray:
    denom = gs_thickness_A + ngs_thickness_A
    return np.divide(gs_thickness_A - ngs_thickness_A, denom, out=np.zeros_like(gs_thickness_A, dtype=float), where=denom != 0)


def forecast_selectivity(
    *,
    candidate_id: str,
    gs_surface: str,
    ngs_surface: str,
    ngs_site_densities_nm2: dict[str, float],
    blocking_probabilities: dict[str, float],
    gs_final_thickness_A: float = 100.0,
    n_points: int = 51,
    reference_unblocked_density_nm2: float = 4.0,
    baseline_ngs_growth_fraction: float = PROMPT_BASELINE_NGS_FRACTION,
    nucleation_order: float = 1.0,
    provenance_hashes: list[str] | None = None,
) -> SelectivityForecast:
    gs = np.linspace(0.1, gs_final_thickness_A, n_points)
    residual = residual_reactive_density(ngs_site_densities_nm2, blocking_probabilities)
    relative = max(0.0, residual / max(reference_unblocked_density_nm2, 1e-12))
    ngs_fraction = baseline_ngs_growth_fraction * relative**nucleation_order
    ngs = gs * ngs_fraction
    s = selectivity(gs, ngs)
    s10 = float(np.interp(100.0, gs, s)) if gs[0] <= 100.0 <= gs[-1] else float(s[-1])
    return SelectivityForecast(
        candidate_id=candidate_id,
        gs_surface=gs_surface,
        ngs_surface=ngs_surface,
        thickness_GS_A=[float(x) for x in gs],
        thickness_NGS_A=[float(x) for x in ngs],
        selectivity=[float(x) for x in s],
        s_at_10nm=s10,
        params_used={
            "ngs_site_densities_nm2": ngs_site_densities_nm2,
            "blocking_probabilities": blocking_probabilities,
            "residual_reactive_density_nm2": residual,
            "reference_unblocked_density_nm2": reference_unblocked_density_nm2,
            "baseline_ngs_growth_fraction": baseline_ngs_growth_fraction,
            "nucleation_order": nucleation_order,
        },
        provenance_hashes=provenance_hashes or [],
    )


def forecast_record(**kwargs) -> CalcRecord:
    forecast = forecast_selectivity(**kwargs)
    checks = [
        finite_check("forecast_values_finite", forecast.thickness_GS_A + forecast.thickness_NGS_A + forecast.selectivity + [forecast.s_at_10nm]),
        CheckResult(name="s_at_10nm_bounded", passed=-1.0 <= forecast.s_at_10nm <= 1.0, value=forecast.s_at_10nm),
    ]
    return CalcRecord(
        kind="forecast",
        tier="kinetic",
        inputs={k: v for k, v in kwargs.items()},
        outputs={"selectivity_forecast": forecast.model_dump(mode="json")},
        checks=checks,
        status=RecordStatus.accepted if all(c.passed for c in checks) else RecordStatus.rejected,
    )


def prompt_baseline_forecast() -> SelectivityForecast:
    return forecast_selectivity(
        candidate_id="prompt_baseline",
        gs_surface="prompt_gs",
        ngs_surface="prompt_ngs",
        ngs_site_densities_nm2={"NH2": 4.0},
        blocking_probabilities={"NH2": 0.0},
        gs_final_thickness_A=16.0,
        reference_unblocked_density_nm2=4.0,
        baseline_ngs_growth_fraction=PROMPT_BASELINE_NGS_FRACTION,
    )


def prompt_baseline_record() -> CalcRecord:
    f = prompt_baseline_forecast()
    s16 = f.selectivity[-1]
    checks = [prompt_baseline_check(s16)]
    return CalcRecord(kind="forecast_baseline", tier="kinetic", inputs={"prompt_example": "78% selectivity at 16 Å"}, outputs={"selectivity_forecast": f.model_dump(mode="json")}, checks=checks, status=RecordStatus.accepted if all(c.passed for c in checks) else RecordStatus.rejected)
