from __future__ import annotations

import math
from typing import Iterable

import numpy as np
from ase import Atoms
from ase.data import atomic_masses

from asdkit.core.schemas import CheckResult, SurfaceReport
from asdkit.surfaces.bonds import classify_bonds, site_class_counts, termination_survival_fraction


def finite_check(name: str, values: Iterable[float]) -> CheckResult:
    vals = list(values)
    ok = all(math.isfinite(v) for v in vals)
    return CheckResult(name=name, passed=ok, message="all values finite" if ok else "NaN/inf found")


def density_window_check(name: str, value: float, low: float, high: float) -> CheckResult:
    ok = math.isfinite(value) and low <= value <= high
    return CheckResult(
        name=name,
        passed=ok,
        value=value,
        message=f"{value:.3g} within [{low:.3g}, {high:.3g}]" if ok else f"{value:.3g} outside [{low:.3g}, {high:.3g}]",
    )


def zhuravlev_sio2_oh_check(density_nm2: float, tolerance_nm2: float = 1.0) -> CheckResult:
    """Known-answer anchor: fully hydroxylated amorphous silica is ~4.6 OH/nm2."""

    target = 4.6
    ok = abs(density_nm2 - target) <= tolerance_nm2
    return CheckResult(
        name="zhuravlev_sio2_oh_density",
        passed=ok,
        value=density_nm2,
        message=f"OH density {density_nm2:.2f} nm^-2 vs 4.6±{tolerance_nm2:.1f} nm^-2 anchor",
    )


def bond_stability_check(initial_counts: dict[str, int], final_counts: dict[str, int], *, min_survival_fraction: float = 0.95) -> CheckResult:
    survival = termination_survival_fraction(initial_counts, final_counts)
    if survival is None:
        return CheckResult(name="bond_stability_oh_nh", passed=True, message="no OH/NH terminations to track")
    ok = survival >= min_survival_fraction
    return CheckResult(
        name="bond_stability_oh_nh",
        passed=ok,
        value=survival,
        message=f"OH/NH survival {survival:.3f}; required >= {min_survival_fraction:.3f}",
    )


def termination_survival_check(survival_fraction: float | None, *, min_survival_fraction: float = 0.95) -> CheckResult:
    if survival_fraction is None:
        return CheckResult(name="termination_survival_fraction", passed=True, message="no finite-temperature trajectory supplied")
    ok = survival_fraction >= min_survival_fraction
    return CheckResult(
        name="termination_survival_fraction",
        passed=ok,
        value=survival_fraction,
        message=f"OH/NH survival fraction {survival_fraction:.3f}; fallback if below {min_survival_fraction:.3f}",
    )


def density_drift_after_anneal_check(drift_nm2: float | None, *, tolerance_nm2: float) -> CheckResult:
    if drift_nm2 is None:
        return CheckResult(name="density_drift_after_anneal", passed=True, message="anneal/recalibration not requested")
    ok = math.isfinite(drift_nm2) and abs(drift_nm2) <= tolerance_nm2
    return CheckResult(
        name="density_drift_after_anneal",
        passed=ok,
        value=drift_nm2,
        message=f"post-anneal density drift {drift_nm2:.3g} nm^-2; tolerance ±{tolerance_nm2:.3g}",
    )


def seed_metrics(atoms: Atoms, *, material: str) -> dict[str, object]:
    symbols = atoms.get_chemical_symbols()
    cell = atoms.cell.array
    area_A2 = float(np.linalg.norm(np.cross(cell[0], cell[1])))
    if area_A2 <= 1e-9 and len(atoms):
        span = np.ptp(atoms.positions[:, :2], axis=0)
        area_A2 = float(max(span[0], 1.0) * max(span[1], 1.0))
    z_span = float(np.ptp(atoms.positions[:, 2])) if len(atoms) else 0.0
    occupied_volume_A3 = max(area_A2 * max(z_span, 1.0), 1e-9)
    mass_g = sum(float(atomic_masses[atom.number]) for atom in atoms) / 6.02214076e23
    density_g_cm3 = mass_g / (occupied_volume_A3 * 1e-24)
    counts = {s: symbols.count(s) for s in sorted(set(symbols))}
    bonds = classify_bonds(atoms)
    coord: dict[str, list[int]] = {"Si": [], "O": [], "N": []}
    for i, sym in enumerate(symbols):
        if sym in coord:
            coord[sym].append(sum(1 for pair in bonds if i in pair))
    distances = [float(atoms.get_distance(i, j, mic=True)) for i in range(len(atoms)) for j in range(i + 1, len(atoms))] if len(atoms) > 1 else []
    near = [d for d in distances if 0.7 <= d <= 3.5]
    rdf_first_peak_A = float(min(near)) if near else None
    rdf_edges = np.linspace(0.0, 8.0, 41)
    rdf_hist, _ = np.histogram([d for d in distances if d <= 8.0], bins=rdf_edges)
    nonzero = rdf_hist[rdf_hist > 0]
    # A crude but explicit crystallinity proxy: sharp sparse shells produce a high
    # variance/mean ratio; amorphous seeds should be validated against real RDFs
    # when literature/Kim structures are available.
    rdf_shell_sharpness = float(np.var(nonzero) / max(np.mean(nonzero), 1e-12)) if len(nonzero) else None
    if material == "a-SiO2":
        stoich_ratio = counts.get("O", 0) / max(1, counts.get("Si", 0))
    else:
        stoich_ratio = counts.get("N", 0) / max(1, counts.get("Si", 0))
    return {
        "area_nm2": area_A2 / 100.0,
        "occupied_z_span_A": z_span,
        "occupied_density_g_cm3": density_g_cm3,
        "element_counts": counts,
        "stoichiometry_ratio": stoich_ratio,
        "coordination_distribution": {k: {str(v): vals.count(v) for v in sorted(set(vals))} for k, vals in coord.items() if vals},
        "rdf_first_peak_A": rdf_first_peak_A,
        "rdf_bin_edges_A": [float(x) for x in rdf_edges.tolist()],
        "rdf_pair_count_histogram": [int(x) for x in rdf_hist.tolist()],
        "rdf_shell_sharpness_proxy": rdf_shell_sharpness,
    }


def seed_quality_checks(atoms: Atoms, *, material: str, min_area_nm2: float = 0.25, min_atoms: int = 4) -> list[CheckResult]:
    symbols = atoms.get_chemical_symbols()
    metrics = seed_metrics(atoms, material=material)
    area_nm2 = float(metrics["area_nm2"])
    density = float(metrics["occupied_density_g_cm3"])
    stoich = float(metrics["stoichiometry_ratio"])
    needed = {"Si", "O"} if material == "a-SiO2" else {"Si", "N"}
    expected_stoich = 2.0 if material == "a-SiO2" else 4.0 / 3.0
    expected_density = 2.2 if material == "a-SiO2" else 3.1
    checks = [
        CheckResult(name="seed_atom_count", passed=len(atoms) >= min_atoms, value=float(len(atoms)), message=f"{len(atoms)} atoms in seed/slab"),
        CheckResult(name="seed_contains_required_elements", passed=needed.issubset(set(symbols)), message=f"required elements {sorted(needed)} present"),
        CheckResult(name="seed_area_plausible", passed=area_nm2 >= min_area_nm2, value=area_nm2, message=f"slab area {area_nm2:.3g} nm^2"),
        CheckResult(name="seed_occupied_density_plausible", passed=0.4 * expected_density <= density <= 1.8 * expected_density, value=density, message=f"occupied density {density:.2f} g/cm^3 vs expected ~{expected_density:.1f}"),
        CheckResult(name="seed_stoichiometry_plausible", passed=abs(stoich - expected_stoich) <= 0.8, value=stoich, message=f"stoichiometry ratio {stoich:.2f} vs expected ~{expected_stoich:.2f}"),
        CheckResult(name="seed_rdf_available", passed=metrics.get("rdf_first_peak_A") is not None, value=metrics.get("rdf_first_peak_A"), message="RDF histogram and first near-neighbor peak estimated"),
        CheckResult(name="seed_rdf_histogram_recorded", passed=bool(metrics.get("rdf_pair_count_histogram")), message="pair-distance RDF histogram recorded for amorphous/crystalline screening"),
    ]
    min_dist = math.inf
    for i in range(len(atoms)):
        for j in range(i + 1, len(atoms)):
            min_dist = min(min_dist, float(atoms.get_distance(i, j, mic=True)))
    checks.append(CheckResult(name="seed_no_bad_overlaps", passed=(not math.isfinite(min_dist)) or min_dist > 0.55, value=None if not math.isfinite(min_dist) else min_dist, message="minimum interatomic distance plausible" if (not math.isfinite(min_dist)) or min_dist > 0.55 else f"minimum distance {min_dist:.2f} Å is suspicious"))
    checks.append(CheckResult(name="seed_coordination_distribution_recorded", passed=bool(metrics.get("coordination_distribution")), message=str(metrics.get("coordination_distribution"))))
    return checks


def spacing_plausibility_check(stats_A: dict[str, float | None], *, min_allowed_A: float = 1.2, max_mean_A: float = 25.0) -> CheckResult:
    min_v = stats_A.get("min")
    mean_v = stats_A.get("mean")
    if min_v is None or mean_v is None:
        return CheckResult(name="spacing_plausibility", passed=True, message="single-site surface; spacing not constrained")
    ok = math.isfinite(float(min_v)) and math.isfinite(float(mean_v)) and float(min_v) >= min_allowed_A and float(mean_v) <= max_mean_A
    return CheckResult(
        name="spacing_plausibility",
        passed=ok,
        value=float(min_v),
        message=f"nearest-site min/mean spacing {float(min_v):.2f}/{float(mean_v):.2f} Å",
    )


def surface_report_checks(report: SurfaceReport) -> list[CheckResult]:
    values = [report.slab_area_nm2, report.total_site_density_nm2]
    values.extend(v for v in report.site_class_densities_nm2.values())
    for v in report.nearest_neighbor_spacing_stats_A.values():
        if v is not None:
            values.append(float(v))
    checks = [finite_check("surface_report_finite", values)]
    checks.append(density_window_check("surface_site_density_plausible", report.total_site_density_nm2, 0.0, 20.0))
    checks.append(spacing_plausibility_check(report.nearest_neighbor_spacing_stats_A, min_allowed_A=1.2))
    if report.material == "a-SiO2":
        oh_density = sum(report.site_class_densities_nm2.get(k, 0.0) for k in ("OH_isolated", "OH_vicinal", "OH_geminal"))
        if oh_density > 0:
            checks.append(zhuravlev_sio2_oh_check(oh_density))
    checks.append(termination_survival_check(report.termination_survival_fraction))
    checks.append(density_drift_after_anneal_check(report.density_drift_after_anneal_nm2, tolerance_nm2=0.75))
    return checks


def classify_structure_checks(atoms: Atoms) -> list[CheckResult]:
    bonds = classify_bonds(atoms)
    counts = site_class_counts(atoms, bonds)
    return [
        CheckResult(name="bond_classifier_nonempty", passed=bool(bonds), value=float(len(bonds)), message=f"{len(bonds)} relevant bonds classified"),
        CheckResult(name="site_classifier_counts", passed=True, value=float(sum(counts.values())), message=f"site counts {counts}"),
    ]


def prompt_baseline_check(selectivity_at_16A: float, tolerance: float = 0.02) -> CheckResult:
    ok = abs(selectivity_at_16A - 0.78) <= tolerance
    return CheckResult(
        name="prompt_baseline_78pct_at_16A",
        passed=ok,
        value=selectivity_at_16A,
        message=f"S(16 Å)={selectivity_at_16A:.3f}; expected 0.78±{tolerance}",
    )
