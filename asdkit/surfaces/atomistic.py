from __future__ import annotations

import math
import tempfile
from pathlib import Path
from typing import Any

import numpy as np
from ase import Atoms
from ase.geometry import cellpar_to_cell
from ase.io import read, write

from asdkit.core.ledger import sha256_json
from asdkit.core.schemas import (
    CalcRecord,
    CheckResult,
    PreparedSurface,
    ProcessSnapshotEnsemble,
    RecordStatus,
    SurfaceCondition,
    SurfaceReport,
    SurfaceSpec,
)
from asdkit.surfaces.bonds import (
    classify_bonds,
    nearest_neighbor_spacing_stats_A,
    oh_nh_termination_count,
    shell_clustering_index_A,
    site_class_counts,
    surface_site_indices,
    termination_survival_fraction,
)
from asdkit.surfaces.md import BackendUnavailable, run_relaxation_and_md
from asdkit.surfaces.restarts import write_restart_artifacts
from asdkit.validate.checks import classify_structure_checks, seed_metrics, seed_quality_checks, surface_report_checks


def _cell_area_nm2(atoms: Atoms) -> float:
    cell = atoms.cell.array
    area_A2 = float(np.linalg.norm(np.cross(cell[0], cell[1])))
    if not math.isfinite(area_A2) or area_A2 <= 1e-6:
        pos = atoms.positions
        span = np.ptp(pos[:, :2], axis=0) + 8.0
        area_A2 = float(span[0] * span[1])
    return area_A2 / 100.0


def _ensure_cell_and_vacuum(atoms: Atoms, vacuum_A: float) -> Atoms:
    atoms = atoms.copy()
    if abs(float(np.linalg.det(atoms.cell.array))) < 1e-6:
        span = np.ptp(atoms.positions, axis=0) + np.array([8.0, 8.0, vacuum_A])
        atoms.set_cell(np.diag(span))
        atoms.center()
    z_span = np.ptp(atoms.positions[:, 2]) if len(atoms) else 0.0
    cell = atoms.cell.array.copy()
    if np.linalg.norm(cell[2]) < z_span + vacuum_A:
        cell[2] = [0.0, 0.0, z_span + vacuum_A]
        atoms.set_cell(cell)
    atoms.center(axis=2)
    atoms.pbc = [True, True, False]
    return atoms


def _repeat_until_enough_sites(atoms: Atoms, element: str, target_sites: int) -> Atoms:
    atoms = atoms.copy()
    repeats = [1, 1, 1]
    while sum(1 for s in atoms.get_chemical_symbols() if s == element) < max(1, target_sites) and repeats[0] * repeats[1] < 64:
        if repeats[0] <= repeats[1]:
            repeats[0] += 1
        else:
            repeats[1] += 1
        atoms = atoms.repeat((repeats[0], repeats[1], 1))
    return atoms


def _coordination_to_si(atoms: Atoms, index: int) -> int:
    symbols = atoms.get_chemical_symbols()
    bonds = classify_bonds(atoms)
    neighbors = [j if i == index else i for (i, j) in bonds if i == index or j == index]
    return sum(1 for j in neighbors if symbols[j] == "Si")


def _surface_indices(atoms: Atoms, element: str, layer_A: float = 3.0, expose_sides: str = "top+bottom") -> list[int]:
    symbols = atoms.get_chemical_symbols()
    z = atoms.positions[:, 2]
    element_indices = [i for i, s in enumerate(symbols) if s == element]
    if not element_indices:
        return []
    zmin, zmax = float(np.min(z)), float(np.max(z))
    if expose_sides == "top_only":
        in_outer_layer = [i for i in element_indices if z[i] >= zmax - layer_A] or element_indices
    else:
        in_outer_layer = [i for i in element_indices if z[i] <= zmin + layer_A or z[i] >= zmax - layer_A] or element_indices
    expected = 2 if element == "O" else 3
    undercoordinated = [i for i in in_outer_layer if _coordination_to_si(atoms, i) < expected]
    return undercoordinated or in_outer_layer


def _structure_fingerprint(atoms: Atoms) -> str:
    return sha256_json(
        {
            "symbols": atoms.get_chemical_symbols(),
            "positions_A": np.round(atoms.positions, 6).tolist(),
            "cell_A": np.round(atoms.cell.array, 6).tolist(),
            "pbc": list(map(bool, atoms.pbc)),
        }
    )


def _choose_indices(indices: list[int], count: int, seed: int) -> list[int]:
    if count <= 0:
        return []
    rng = np.random.default_rng(seed)
    ordered = list(indices)
    rng.shuffle(ordered)
    return sorted(ordered[: min(count, len(ordered))])


def _add_h(atoms: Atoms, base_index: int, count: int, outward: float) -> None:
    base = atoms.positions[base_index]
    offsets = []
    if count == 1:
        offsets = [np.array([0.0, 0.0, outward])]
    elif count == 2:
        offsets = [np.array([0.72, 0.0, outward * 0.75]), np.array([-0.36, 0.62, outward * 0.75])]
    for off in offsets:
        atoms.append("H")
        atoms.positions[-1] = base + off


OH_KINDS = ("OH_isolated", "OH_vicinal", "OH_geminal")
REACTIVE_KINDS = OH_KINDS + ("NH2", "NH")
BRIDGE_KINDS = ("siloxane_bridge", "bridge_NH")


def _reactive_density(counts: dict[str, int], area_nm2: float, material: str) -> float:
    if material == "a-SiO2":
        return sum(counts.get(k, 0) for k in OH_KINDS) / area_nm2
    # bridge_NH carries a labile N-H and is counted with NH so splitting imides
    # out of the NH class does not shift the nitride reactive density/calibration.
    return (counts.get("NH2", 0) + counts.get("NH", 0) + counts.get("bridge_NH", 0)) / area_nm2


def _densities(counts: dict[str, int], area_nm2: float) -> dict[str, float]:
    return {k: v / area_nm2 for k, v in counts.items()}


def _static_process_ensemble(surface_hash: str, report_counts: dict[str, int], area_nm2: float, spec: SurfaceSpec, *, fallback_reason: str | None = None) -> ProcessSnapshotEnsemble | None:
    enabled = spec.process_condition.process_md_enabled or spec.process_md_steps > 0
    if not enabled and fallback_reason is None:
        return None
    density = _reactive_density(report_counts, area_nm2, spec.material)
    accepted = fallback_reason is None
    return ProcessSnapshotEnsemble(
        ensemble_hash=sha256_json({"surface_hash": surface_hash, "counts": report_counts, "md_steps": spec.process_md_steps, "fallback": fallback_reason}),
        source_surface_hash=surface_hash,
        accepted=accepted,
        n_snapshots=1 if accepted else 0,
        process_T_K=spec.process_condition.ALD_process_T_K,
        average_site_density_nm2=density if accepted else None,
        density_variance_nm4=0.0 if accepted else None,
        termination_survival_fraction=1.0 if accepted else 0.0,
        site_persistence={k: 1.0 for k in report_counts if k in set(REACTIVE_KINDS)} if accepted else {},
        fallback_reason=fallback_reason,
        snapshot_hashes=[surface_hash] if accepted else [],
    )


def _md_fallback_reason(spec: SurfaceSpec, counts: dict[str, int]) -> str | None:
    if not (spec.process_condition.process_md_enabled or spec.process_md_steps > 0):
        return None
    h_terms = oh_nh_termination_count(counts)
    max_t = max(t for t in [spec.process_condition.ALD_process_T_K, spec.process_condition.anneal_T_K, spec.process_condition.preparation_T_K, 0.0] if t is not None)
    if h_terms > 0 and max_t >= 1000:
        return "H-terminated process MD requested at suspicious temperature; falling back to static calibrated surface"
    return None


def _bonded_h_indices(atoms: Atoms, anchor: int, bonds: dict[tuple[int, int], Any] | None = None) -> list[int]:
    bonds = bonds if bonds is not None else classify_bonds(atoms)
    symbols = atoms.get_chemical_symbols()
    out = []
    for i, j in bonds:
        if i == anchor and symbols[j] == "H":
            out.append(j)
        elif j == anchor and symbols[i] == "H":
            out.append(i)
    return out


def _delete_indices(atoms: Atoms, indices: list[int]) -> None:
    for idx in sorted(set(indices), reverse=True):
        del atoms[idx]


def _si_neighbor_indices(atoms: Atoms, anchor: int, bonds: dict[tuple[int, int], Any]) -> list[int]:
    symbols = atoms.get_chemical_symbols()
    out = []
    for i, j in bonds:
        if i == anchor and symbols[j] == "Si":
            out.append(j)
        elif j == anchor and symbols[i] == "Si":
            out.append(i)
    return out


def _condense_oh_pair_to_siloxane(atoms: Atoms, o_keep: int, o_remove: int, bonds: dict[tuple[int, int], Any]) -> bool:
    """Approximate Si-OH + HO-Si -> Si-O-Si + H2O structurally.

    The retained O is moved between the two Si anchors and both OH hydrogens plus
    the second oxygen are removed. This produces a genuine classifier-visible
    Si-O-Si bridge instead of merely deleting H atoms. The water product is not
    retained in the slab.
    """

    si_a = _si_neighbor_indices(atoms, o_keep, bonds)
    si_b = _si_neighbor_indices(atoms, o_remove, bonds)
    if not si_a or not si_b:
        return False
    h_delete = _bonded_h_indices(atoms, o_keep, bonds)[:1] + _bonded_h_indices(atoms, o_remove, bonds)[:1]
    if len(h_delete) < 2:
        return False
    atoms.positions[o_keep] = 0.5 * (atoms.positions[si_a[0]] + atoms.positions[si_b[0]])
    _delete_indices(atoms, h_delete + [o_remove])
    return True


def _recalibrate_surface_terminations(atoms: Atoms, spec: SurfaceSpec, area_nm2: float, actions: list[str]) -> tuple[dict[str, int], dict[str, list[int]]]:
    """Perform one explicit post-anneal density/ratio recalibration pass.

    SiO2 over-density is reduced by removing H from closest OH pairs first
    (recorded as condensation/pruning). SiN is retuned by NH2<->NH conversion
    and H addition/removal on surface N anchors. This is deliberately
    conservative chemistry, but it changes the structure instead of only logging
    drift.
    """

    target = max(0, int(round(spec.target_termination_density_nm2 * area_nm2)))
    bonds = classify_bonds(atoms)
    sites = surface_site_indices(atoms, bonds)
    counts = site_class_counts(atoms, bonds)
    current = int(round(_reactive_density(counts, area_nm2, spec.material) * area_nm2))
    zmid = float(np.median(atoms.positions[:, 2])) if len(atoms) else 0.0
    if spec.material == "a-SiO2":
        oh = [idx for k in OH_KINDS for idx in sites.get(k, [])]
        if current > target:
            remove_n = current - target
            condensed = 0
            # Prefer actual pair condensation for even parts of the over-density.
            while remove_n >= 2:
                bonds = classify_bonds(atoms)
                sites = surface_site_indices(atoms, bonds)
                oh = [idx for k in OH_KINDS for idx in sites.get(k, [])]
                if len(oh) < 2:
                    break
                pairs = sorted(((float(atoms.get_distance(a, b, mic=True)), a, b) for n, a in enumerate(oh) for b in oh[n + 1 :]), key=lambda x: x[0])
                if not pairs or not _condense_oh_pair_to_siloxane(atoms, pairs[0][1], pairs[0][2], bonds):
                    break
                condensed += 1
                remove_n -= 2
            if remove_n > 0:
                bonds = classify_bonds(atoms)
                sites = surface_site_indices(atoms, bonds)
                oh = [idx for k in OH_KINDS for idx in sites.get(k, [])]
                ordered = sorted(oh, key=lambda i: min((float(atoms.get_distance(i, j, mic=True)) for j in oh if j != i), default=999.0))
                h_to_delete: list[int] = []
                for o in ordered[:remove_n]:
                    h_to_delete.extend(_bonded_h_indices(atoms, o, bonds)[:1])
                _delete_indices(atoms, h_to_delete)
                actions.append(f"post-anneal recalibration pruned {len(h_to_delete)} residual OH hydrogens")
            actions.append(f"post-anneal recalibration condensed {condensed} OH pairs to classifier-visible siloxane bridges")
        elif current < target:
            add_n = target - current
            candidates = [i for i, s in enumerate(atoms.get_chemical_symbols()) if s == "O" and i not in oh]
            for idx in _choose_indices(candidates, add_n, spec.random_seed + 101):
                outward = 0.98 if atoms.positions[idx, 2] >= zmid else -0.98
                _add_h(atoms, idx, 1, outward)
            actions.append(f"post-anneal recalibration added {min(add_n, len(candidates))} OH hydrogens")
    else:
        ratio = spec.target_site_ratio or {"NH2": 1.0, "NH": 1.0}
        nh2_fraction = float(ratio.get("NH2", 1.0)) / max(1e-12, float(ratio.get("NH2", 1.0)) + float(ratio.get("NH", 1.0)))
        n_sites = sites.get("NH2", []) + sites.get("NH", [])
        if current > target:
            h_to_delete = []
            for n in (sites.get("NH2", []) + sites.get("NH", []))[: current - target]:
                h_to_delete.extend(_bonded_h_indices(atoms, n, bonds)[:1])
            _delete_indices(atoms, h_to_delete)
            actions.append(f"post-anneal recalibration pruned {len(h_to_delete)} N-H hydrogens")
        elif current < target:
            candidates = [i for i, s in enumerate(atoms.get_chemical_symbols()) if s == "N" and i not in n_sites]
            for idx in _choose_indices(candidates, target - current, spec.random_seed + 202):
                outward = 1.02 if atoms.positions[idx, 2] >= zmid else -1.02
                _add_h(atoms, idx, 1, outward)
            actions.append(f"post-anneal recalibration added {min(target - current, len(candidates))} N-H hydrogens")
        # Retune NH2:NH ratio by converting NH2 to NH or NH to NH2.
        bonds = classify_bonds(atoms)
        sites = surface_site_indices(atoms, bonds)
        total_nhx = len(sites.get("NH2", [])) + len(sites.get("NH", []))
        desired_nh2 = int(round(total_nhx * nh2_fraction))
        delta = len(sites.get("NH2", [])) - desired_nh2
        if delta > 0:
            h_to_delete = []
            for n in sites.get("NH2", [])[:delta]:
                h_to_delete.extend(_bonded_h_indices(atoms, n, bonds)[:1])
            _delete_indices(atoms, h_to_delete)
            actions.append(f"post-anneal recalibration converted {len(h_to_delete)} NH2 sites toward NH")
        elif delta < 0:
            for n in sites.get("NH", [])[: abs(delta)]:
                outward = 1.02 if atoms.positions[n, 2] >= zmid else -1.02
                _add_h(atoms, n, 1, outward)
            actions.append(f"post-anneal recalibration converted {min(abs(delta), len(sites.get('NH', [])))} NH sites toward NH2")
    final_bonds = classify_bonds(atoms)
    return site_class_counts(atoms, final_bonds), surface_site_indices(atoms, final_bonds)


def _process_ensemble_from_snapshots(
    surface_hash: str,
    counts: dict[str, int],
    snapshot_counts: list[dict[str, int]],
    area_nm2: float,
    spec: SurfaceSpec,
    survival: float | None,
    fallback_reason: str | None,
    snapshot_paths: list[str] | None = None,
    snapshot_velocity_paths: list[str] | None = None,
    snapshot_steps: list[int] | None = None,
    restart_manifest_path: str | None = None,
) -> ProcessSnapshotEnsemble | None:
    if not (spec.process_condition.process_md_enabled or spec.process_md_steps > 0):
        return None
    densities = [_reactive_density(c, area_nm2, spec.material) for c in snapshot_counts] or [_reactive_density(counts, area_nm2, spec.material)]
    accepted = fallback_reason is None and bool(snapshot_counts)
    return ProcessSnapshotEnsemble(
        ensemble_hash=sha256_json({"surface_hash": surface_hash, "snapshot_counts": snapshot_counts, "fallback": fallback_reason}),
        source_surface_hash=surface_hash,
        accepted=accepted,
        n_snapshots=len(snapshot_counts) if accepted else 0,
        process_T_K=spec.process_condition.ALD_process_T_K,
        average_site_density_nm2=float(np.mean(densities)) if accepted else None,
        density_variance_nm4=float(np.var(densities)) if accepted else None,
        termination_survival_fraction=survival,
        site_persistence={k: float(np.mean([min(1.0, c.get(k, 0) / max(1, counts.get(k, 0))) for c in snapshot_counts])) for k in counts if k in set(REACTIVE_KINDS)} if accepted else {},
        fallback_reason=fallback_reason,
        snapshot_hashes=[sha256_json({"surface_hash": surface_hash, "snapshot": i, "counts": c}) for i, c in enumerate(snapshot_counts)] if accepted else [],
        snapshot_paths=snapshot_paths or [],
        snapshot_velocity_paths=snapshot_velocity_paths or [],
        snapshot_steps=snapshot_steps or [],
        restart_manifest_path=restart_manifest_path,
    )


def validate_seed_record(spec: SurfaceSpec) -> CalcRecord:
    if spec.seed_structure_path is None:
        raise ValueError("SurfaceSpec.seed_structure_path is required for seed validation")
    atoms = _ensure_cell_and_vacuum(read(spec.seed_structure_path), spec.vacuum_A)
    checks = seed_quality_checks(atoms, material=spec.material)
    metrics = seed_metrics(atoms, material=spec.material)
    if spec.seed_confidence == "lower_confidence_crystalline_proxy":
        checks.append(CheckResult(name="seed_confidence_proxy", passed=False, message="crystalline proxy seed marked suspect by policy"))
    return CalcRecord(
        kind="surface_seed_validation",
        tier="surface",
        inputs={"surface_spec": spec.model_dump(mode="json")},
        outputs={"seed_quality": "accepted" if all(c.passed for c in checks) else "suspect", "seed_metrics": metrics},
        checks=checks,
        status=RecordStatus.accepted if all(c.passed for c in checks) else RecordStatus.suspect,
    )


def build_surface(spec: SurfaceSpec, output_dir: str | Path = "state/structures") -> tuple[SurfaceReport, Atoms]:
    if spec.seed_structure_path is None:
        raise ValueError("SurfaceSpec.seed_structure_path is required for atomistic_seed mode")
    seed_path = Path(spec.seed_structure_path)
    atoms = read(seed_path)
    atoms = _ensure_cell_and_vacuum(atoms, spec.vacuum_A)
    seed_checks = seed_quality_checks(atoms, material=spec.material)
    seed_metric_values = seed_metrics(atoms, material=spec.material)

    site_element = "O" if spec.material == "a-SiO2" else "N"
    initial_target_sites = int(round(spec.target_termination_density_nm2 * _cell_area_nm2(atoms)))
    atoms = _repeat_until_enough_sites(atoms, site_element, initial_target_sites)
    atoms = _ensure_cell_and_vacuum(atoms, spec.vacuum_A)
    area_nm2 = _cell_area_nm2(atoms)
    target_sites = max(1, int(round(spec.target_termination_density_nm2 * area_nm2)))
    candidates = _surface_indices(atoms, site_element, expose_sides=spec.process_condition.expose_sides)
    selected = _choose_indices(candidates, target_sites, spec.random_seed)

    selected_positions = atoms.positions[selected].copy() if selected else np.zeros((0, 3))
    zmid = float(np.median(atoms.positions[:, 2])) if len(atoms) else 0.0
    actions = [
        f"selected {len(selected)} {site_element}-terminated sites from {len(candidates)} surface candidates",
        "used shared hysteretic bond classifier for calibration and final counts",
    ]

    if spec.material == "a-SiO2":
        for idx in selected:
            outward = 0.98 if atoms.positions[idx, 2] >= zmid else -0.98
            _add_h(atoms, idx, 1, outward)
    else:
        ratio = spec.target_site_ratio or {"NH2": 1.0, "NH": 1.0}
        nh2_fraction = float(ratio.get("NH2", 1.0)) / max(1e-12, float(ratio.get("NH2", 1.0)) + float(ratio.get("NH", 1.0)))
        n_nh2 = int(round(len(selected) * nh2_fraction))
        nh2_set = set(selected[:n_nh2])
        for idx in selected:
            outward = 1.02 if atoms.positions[idx, 2] >= zmid else -1.02
            _add_h(atoms, idx, 2 if idx in nh2_set else 1, outward)
        actions.append(f"applied NH2:NH target ratio {ratio}")

    # Post-addition reclassification is the source of truth, not the random pick list.
    bonds = classify_bonds(atoms)
    sites = surface_site_indices(atoms, bonds)
    counts = site_class_counts(atoms, bonds)
    pre_condition_counts = dict(counts)
    final_density = _reactive_density(counts, area_nm2, spec.material)
    drift = final_density - spec.target_termination_density_nm2
    if abs(drift) > spec.density_tolerance_nm2:
        actions.append("density/spacing calibration target only partially reachable with provided seed/cell")

    fallback_reason = _md_fallback_reason(spec, counts)
    snapshot_counts: list[dict[str, int]] = []
    snapshot_atoms: list[Atoms] = []
    snapshot_steps: list[int] = []
    survival = 1.0 if oh_nh_termination_count(counts) else None
    if fallback_reason is None and (spec.anneal_steps > 0 or spec.process_md_steps > 0):
        if spec.md_backend == "none":
            if spec.process_md_steps > 0 or spec.process_condition.process_md_enabled:
                fallback_reason = "finite-temperature sampling requested but no MD backend selected; falling back to static calibrated surface"
            else:
                actions.append("post-anneal reclassification performed with static conservative fallback")
        else:
            try:
                md = run_relaxation_and_md(atoms, spec)
                atoms = md.final_atoms
                snapshot_counts = md.snapshot_counts
                snapshot_atoms = md.snapshots
                snapshot_steps = md.snapshot_steps
                counts = md.final_counts
                survival = md.termination_survival_fraction
                actions.extend(md.messages)
            except BackendUnavailable as exc:
                fallback_reason = str(exc)
            except Exception as exc:  # pragma: no cover - backend-specific failures
                fallback_reason = f"MD backend failed: {exc}"
    if spec.anneal_steps > 0 or spec.process_md_steps > 0:
        if survival is not None and survival < 1.0 - spec.md_loss_threshold_fraction:
            fallback_reason = fallback_reason or f"OH/NH termination loss exceeded {spec.md_loss_threshold_fraction:.2f}; falling back to static calibrated surface"
        final_density = _reactive_density(counts, area_nm2, spec.material)
        drift = final_density - spec.target_termination_density_nm2
        if abs(drift) > spec.density_tolerance_nm2 and fallback_reason is None:
            counts, sites = _recalibrate_surface_terminations(atoms, spec, area_nm2, actions)
            final_density = _reactive_density(counts, area_nm2, spec.material)
            drift = final_density - spec.target_termination_density_nm2
            survival = termination_survival_fraction(pre_condition_counts, counts)
        else:
            bonds = classify_bonds(atoms)
            sites = surface_site_indices(atoms, bonds)
        actions.append("post-anneal/process reclassification and density verification complete")

    if fallback_reason:
        actions.append(fallback_reason)
    structure_hash = _structure_fingerprint(atoms)
    provisional = {"spec": spec.model_dump(mode="json"), "structure_hash": structure_hash, "site_counts": counts, "fallback_reason": fallback_reason}
    surface_hash = sha256_json(provisional)
    output = Path(output_dir)
    output.mkdir(parents=True, exist_ok=True)
    structure_path = output / f"{surface_hash}.extxyz"
    write(structure_path, atoms)
    snapshot_paths: list[str] = []
    snapshot_velocity_paths: list[str] = []
    restart_manifest_path: str | None = None
    if snapshot_atoms:
        artifact_log = write_restart_artifacts(
            snapshot_atoms,
            output / f"{surface_hash}_snapshots",
            stem=surface_hash,
            timestep_fs=spec.md_timestep_fs,
            snapshot_interval=spec.md_snapshot_interval,
            snapshot_steps=snapshot_steps,
        )
        snapshot_paths = artifact_log.snapshot_paths
        snapshot_velocity_paths = artifact_log.velocity_paths
        restart_manifest_path = artifact_log.manifest_path
        actions.append(f"persisted {len(snapshot_paths)} paired finite-temperature snapshot/restart files")

    densities = _densities(counts, area_nm2)
    reactive_indices: list[int] = []
    for kind in REACTIVE_KINDS:
        reactive_indices.extend(sites.get(kind, []))
    spacing_stats = nearest_neighbor_spacing_stats_A(atoms, reactive_indices) if reactive_indices else nearest_neighbor_spacing_stats_A(atoms, selected)
    clustering = shell_clustering_index_A(atoms, reactive_indices) if reactive_indices else None
    prepared = PreparedSurface(
        surface_hash=surface_hash,
        material=spec.material,
        structure_hash=structure_hash,
        structure_path=str(structure_path),
        process_condition=spec.process_condition,
        static_site_counts=counts,
        static_site_densities_nm2=densities,
        accepted_for_forecast=True,
        fallback_reason=fallback_reason,
    )
    process_ensemble = _process_ensemble_from_snapshots(
        surface_hash,
        counts,
        snapshot_counts,
        area_nm2,
        spec,
        survival,
        fallback_reason,
        snapshot_paths,
        snapshot_velocity_paths,
        snapshot_steps,
        restart_manifest_path,
    )
    if process_ensemble is None:
        process_ensemble = _static_process_ensemble(surface_hash, counts, area_nm2, spec, fallback_reason=fallback_reason)
    report = SurfaceReport(
        surface_hash=surface_hash,
        structure_hash=structure_hash,
        material=spec.material,
        slab_area_nm2=area_nm2,
        total_site_density_nm2=final_density,
        site_class_counts=counts,
        site_class_densities_nm2=densities,
        nearest_neighbor_spacing_stats_A=spacing_stats,
        spacing_clustering_index=clustering,
        process_condition=spec.process_condition,
        prepared_surface=prepared,
        process_snapshot_ensemble=process_ensemble,
        target_termination_density_nm2=spec.target_termination_density_nm2,
        density_drift_after_anneal_nm2=drift if spec.anneal_steps > 0 else None,
        termination_survival_fraction=survival,
        seed_quality="accepted" if all(c.passed for c in seed_checks) else "suspect",
        seed_quality_checks=seed_checks,
        seed_metrics=seed_metric_values,
        spacing_plausibility="checked",
        fallback_reason=fallback_reason,
        calibration_actions=actions,
        validation_results=[],
        uncertainty_notes=[] if len(selected) == target_sites else ["seed lacked enough target surface atoms; density is lower than request"],
        density_uncertainty_nm2=max(abs(drift), 0.1),
        spacing_uncertainty_A=None if spacing_stats.get("mean") is None else max(0.1, float(spacing_stats["mean"]) * 0.1),
        persistence_uncertainty=None if survival is None else max(0.0, 1.0 - survival),
        structure_path=str(structure_path),
    )
    report = report.model_copy(update={"validation_results": surface_report_checks(report)})
    return report, atoms


def build_surface_record(spec: SurfaceSpec, output_dir: str | Path = "state/structures") -> CalcRecord:
    report, _ = build_surface(spec, output_dir=output_dir)
    checks = list(report.seed_quality_checks) + list(report.validation_results)
    accepted = all(c.passed for c in checks) and report.fallback_reason is None
    status = RecordStatus.accepted if accepted else RecordStatus.suspect
    return CalcRecord(
        kind="surface_build",
        tier="surface",
        inputs={"surface_spec": spec.model_dump(mode="json")},
        outputs={"surface_report": report.model_dump(mode="json")},
        checks=checks,
        status=status,
    )


def classify_surface_record(structure_path: str | Path) -> CalcRecord:
    atoms = read(structure_path)
    bonds = classify_bonds(atoms)
    counts = site_class_counts(atoms, bonds)
    sites = surface_site_indices(atoms, bonds)
    checks = classify_structure_checks(atoms)
    return CalcRecord(
        kind="surface_classify",
        tier="surface",
        inputs={"structure_path": str(structure_path)},
        outputs={"bond_count": len(bonds), "site_class_counts": counts, "site_indices": sites, "bonds": [b.as_dict() for b in bonds.values()]},
        checks=checks,
        status=RecordStatus.accepted if all(c.passed for c in checks) else RecordStatus.suspect,
    )


def import_prepared_surface_record(
    structure_path: str | Path,
    *,
    material: str,
    output_dir: str | Path | None = None,
    cellpar: list[float] | tuple[float, float, float, float, float, float] | None = None,
    expose_sides: str = "top+bottom",
    target_density_nm2: float | None = None,
    provenance: dict[str, Any] | None = None,
) -> CalcRecord:
    """Classify an externally prepared/relaxed slab as a SurfaceReport.

    This is the bridge for colleague/Kim-style final surfaces: do not add or
    remove terminations, just normalize missing cell metadata when requested,
    classify sites, compute densities, and emit the same ``surface_report`` shape
    consumed by screening.
    """

    atoms = read(structure_path)
    actions: list[str] = ["imported externally prepared surface without changing terminations"]
    if cellpar is not None:
        atoms.set_cell(cellpar_to_cell(cellpar))
        atoms.pbc = [True, True, False]
        actions.append(f"applied CLI cellpar override {list(cellpar)}")
    elif abs(float(np.linalg.det(atoms.cell.array))) < 1e-6:
        atoms = _ensure_cell_and_vacuum(atoms, 15.0)
        actions.append("input had no valid cell; inferred bounding-box cell with vacuum")
    else:
        atoms.pbc = [True, True, False]

    structure_source = str(structure_path)
    if output_dir is not None:
        output = Path(output_dir)
        output.mkdir(parents=True, exist_ok=True)
        out_path = output / f"{Path(structure_path).stem}_imported.extxyz"
        write(out_path, atoms)
        structure_source = str(out_path)
        actions.append(f"wrote normalized imported structure to {out_path}")

    bonds = classify_bonds(atoms)
    sites = surface_site_indices(atoms, bonds)
    counts = site_class_counts(atoms, bonds)
    exposed_area_factor = 2.0 if expose_sides == "top+bottom" else 1.0
    area_nm2 = _cell_area_nm2(atoms) * exposed_area_factor
    densities = _densities(counts, area_nm2)
    total_density = _reactive_density(counts, area_nm2, material)
    reactive_indices: list[int] = []
    for kind in REACTIVE_KINDS + BRIDGE_KINDS:
        reactive_indices.extend(sites.get(kind, []))
    spacing_stats = nearest_neighbor_spacing_stats_A(atoms, reactive_indices) if reactive_indices else nearest_neighbor_spacing_stats_A(atoms, [])
    clustering = shell_clustering_index_A(atoms, reactive_indices) if reactive_indices else None
    structure_hash = _structure_fingerprint(atoms)
    surface_hash = sha256_json({"imported_structure_hash": structure_hash, "material": material, "counts": counts, "area_nm2": area_nm2, "source": str(structure_path)})
    condition = SurfaceCondition(expose_sides=expose_sides)  # type: ignore[arg-type]
    prepared = PreparedSurface(
        surface_hash=surface_hash,
        material=material,  # type: ignore[arg-type]
        structure_hash=structure_hash,
        structure_path=structure_source,
        process_condition=condition,
        static_site_counts=counts,
        static_site_densities_nm2=densities,
        accepted_for_forecast=True,
    )
    report = SurfaceReport(
        surface_hash=surface_hash,
        structure_hash=structure_hash,
        material=material,  # type: ignore[arg-type]
        slab_area_nm2=area_nm2,
        total_site_density_nm2=total_density,
        site_class_counts=counts,
        site_class_densities_nm2=densities,
        nearest_neighbor_spacing_stats_A=spacing_stats,
        spacing_clustering_index=clustering,
        process_condition=condition,
        prepared_surface=prepared,
        target_termination_density_nm2=target_density_nm2,
        seed_quality="imported_prepared_surface",
        seed_metrics={"source_structure_path": str(structure_path), "density_area_factor": exposed_area_factor, "provenance": provenance or {}},
        spacing_plausibility="checked",
        calibration_actions=actions,
        uncertainty_notes=["external prepared surface import; exact MD/protocol provenance must be checked from source artifact metadata"],
        density_uncertainty_nm2=max(0.1, abs(total_density - target_density_nm2)) if target_density_nm2 is not None else 0.5,
        spacing_uncertainty_A=None if spacing_stats.get("mean") is None else max(0.1, float(spacing_stats["mean"]) * 0.1),
        structure_path=structure_source,
    )
    report = report.model_copy(update={"validation_results": surface_report_checks(report)})
    checks = classify_structure_checks(atoms) + list(report.validation_results)
    return CalcRecord(
        kind="surface_import",
        tier="surface",
        inputs={
            "structure_path": str(structure_path),
            "material": material,
            "cellpar": list(cellpar) if cellpar is not None else None,
            "expose_sides": expose_sides,
            "target_density_nm2": target_density_nm2,
            "provenance": provenance or {},
        },
        outputs={"surface_report": report.model_dump(mode="json")},
        checks=checks,
        status=RecordStatus.accepted if all(c.passed for c in checks) else RecordStatus.suspect,
    )


def anneal_surface_record(surface_report: SurfaceReport) -> CalcRecord:
    # Conservative placeholder for v2: record that the calibrated static surface was
    # rechecked and remained stable. Real UMA/MLFF trajectories can be plugged in
    # behind the same schema without changing downstream consumers.
    checks = surface_report_checks(surface_report)
    return CalcRecord(
        kind="surface_anneal",
        tier="surface",
        inputs={"surface_hash": surface_report.surface_hash},
        outputs={"surface_report": surface_report.model_dump(mode="json"), "policy": "static conservative re-check; no MLFF trajectory propagated"},
        checks=checks,
        status=RecordStatus.accepted if all(c.passed for c in checks) else RecordStatus.suspect,
    )


def _h_cap_length_A(symbol: str) -> float:
    return {"Si": 1.48, "O": 0.98, "N": 1.02}.get(symbol, 1.1)


def _cap_cluster_boundaries(cluster: Atoms, source: Atoms, keep: list[int], source_bonds: dict[tuple[int, int], Any]) -> int:
    keep_set = set(keep)
    index_map = {src: i for i, src in enumerate(keep)}
    symbols = source.get_chemical_symbols()
    caps = 0
    for i, j in source_bonds:
        if (i in keep_set) == (j in keep_set):
            continue
        inside = i if i in keep_set else j
        outside = j if inside == i else i
        sym = symbols[inside]
        if sym == "H":
            continue
        direction = np.array(source.positions[outside] - source.positions[inside], dtype=float)
        norm = float(np.linalg.norm(direction))
        if norm < 1e-8:
            direction = np.array([0.0, 0.0, 1.0])
            norm = 1.0
        pos = cluster.positions[index_map[inside]] + direction / norm * _h_cap_length_A(sym)
        # Two boundary bonds can point into the same region (or a cap can land on
        # a kept atom), fusing atoms at ~0.4 A and poisoning downstream xTB
        # energies with a frozen-core clash. Skip caps that would be too close to
        # any current atom.
        if len(cluster) and float(np.min(np.linalg.norm(cluster.positions - pos, axis=1))) < 0.85:
            continue
        cluster.append("H")
        cluster.positions[-1] = pos
        caps += 1
    return caps


def _surface_exposed(atoms: Atoms, indices: list[int], band_A: float) -> list[int]:
    """Keep only near-surface anchors within ``band_A`` of a slab face.

    Buried siloxane/imide bridges are not accessible inhibitor sites, so they
    must not seed screening clusters.
    """

    if not indices:
        return []
    z = atoms.positions[:, 2]
    zmin, zmax = float(np.min(z)), float(np.max(z))
    return [i for i in indices if min(zmax - float(z[i]), float(z[i]) - zmin) <= band_A]


def extract_representative_clusters_record(
    surface_report: SurfaceReport,
    output_dir: str | Path = "state/structures/clusters",
    *,
    radius_A: float = 4.0,
    include_bridges: bool = True,
    exposure_band_A: float = 3.0,
) -> CalcRecord:
    if surface_report.structure_path is None:
        raise ValueError("surface report has no structure_path for cluster extraction")
    atoms = read(surface_report.structure_path)
    bonds = classify_bonds(atoms)
    sites = surface_site_indices(atoms, bonds)
    output = Path(output_dir)
    output.mkdir(parents=True, exist_ok=True)
    clusters: dict[str, str] = {}
    cap_counts: dict[str, int] = {}
    checks: list[CheckResult] = []
    kinds = REACTIVE_KINDS + (BRIDGE_KINDS if include_bridges else ())
    for kind in kinds:
        indices = sites.get(kind, [])
        is_bridge = kind in BRIDGE_KINDS
        if is_bridge:
            indices = _surface_exposed(atoms, indices, exposure_band_A)
        if not indices:
            continue
        medoid = min(indices, key=lambda i: abs(float(atoms.positions[i, 2]) - float(np.mean(atoms.positions[indices, 2]))))
        keep = [j for j in range(len(atoms)) if float(atoms.get_distance(medoid, j, mic=True)) <= radius_A]
        if medoid not in keep:
            keep.append(medoid)
        keep_sorted = sorted(set(keep))
        cluster = atoms[keep_sorted]
        cluster.pbc = [False, False, False]
        n_caps = _cap_cluster_boundaries(cluster, atoms, keep_sorted, bonds)
        cluster.center(vacuum=5.0)
        path = output / f"{surface_report.surface_hash[:12]}_{kind}.extxyz"
        write(path, cluster)
        clusters[kind] = str(path)
        cap_counts[kind] = n_caps
        label = "bridge" if is_bridge else "terminal"
        checks.append(CheckResult(name=f"cluster_{kind}", passed=len(cluster) >= 2, value=float(len(cluster)), message=f"representative {label} {kind} H-capped cluster with {len(cluster)} atoms ({n_caps} caps)"))
    if not clusters:
        checks.append(CheckResult(name="cluster_sites_present", passed=False, message="no reactive sites available for cluster extraction"))
    return CalcRecord(
        kind="surface_extract_clusters",
        tier="surface",
        inputs={"surface_hash": surface_report.surface_hash, "radius_A": radius_A, "include_bridges": include_bridges, "exposure_band_A": exposure_band_A},
        outputs={"representative_clusters": clusters, "cluster_h_caps": cap_counts, "site_class_counts": surface_report.site_class_counts, "bridge_kinds_emitted": [k for k in clusters if k in BRIDGE_KINDS]},
        checks=checks,
        status=RecordStatus.accepted if checks and all(c.passed for c in checks) else RecordStatus.suspect,
    )


def write_seed(atoms: Atoms) -> str:
    """Utility for tests/CLI examples: write a seed structure to a temporary extxyz file."""

    fh = tempfile.NamedTemporaryFile(suffix=".extxyz", delete=False)
    fh.close()
    write(fh.name, atoms)
    return fh.name
