import json
from pathlib import Path

import numpy as np
from ase import Atoms

from asdkit.core.schemas import KimSurfaceWorkflowSpec
import asdkit.surfaces.kim_workflow as kim_workflow_module
from asdkit.surfaces.kim_workflow import (
    _density_g_cm3,
    _minimum_pair_distance,
    _row_from_surface,
    broken_bonds_for_cleaved_slab,
    classify_kim_sites,
    cleave_and_passivate_cut_bonds,
    cleave_slab_at_fractional_z,
    generate_equivalent_bulk,
    kim_projected_surface_indices,
    passivate_dangling_bonds,
    passivation_sanity_report,
    run_kim_workflow,
)
from asdkit.surfaces.passivation import detect_dangling_bonds, passivation_plan
from asdkit.surfaces.presets import KIM_SIO2_COD1011172_PRESET, kim_sio2_cod1011172, to_kim_workflow_spec
from asdkit.surfaces.validation import phase_sanity_report
from asdkit.surfaces.workflow import suggest_langevin_friction_timescale_fs


def test_kim_dangling_bond_passivation_rules_toy_sio2():
    # One undercoordinated Si with one pre-existing Si-O bond has three dangling
    # bonds and should receive Si(OH)2H. The terminal O also receives OH.
    atoms = Atoms("SiO", positions=[(0, 0, 0), (1.62, 0, 0)], cell=[8, 8, 8], pbc=[False, False, False])
    passivated, additions = passivate_dangling_bonds(atoms, "SiO2")
    sites = classify_kim_sites(passivated)
    assert additions["SiOH_from_Si"] == 2
    assert additions["SiH_from_Si"] == 1
    assert additions["O_H"] == 1
    assert sites["counts"]["total_OH"] >= 3
    assert sites["counts"]["SiH"] >= 1
    sanity = passivation_sanity_report(passivated)
    assert sanity["passed"]
    assert sanity["min_nonbonded_A"] >= 1.0


def test_generic_dangling_bond_api_exposes_kim_rule_plan():
    atoms = Atoms("SiO", positions=[(0, 0, 0), (1.62, 0, 0)], cell=[8, 8, 8], pbc=[False, False, False])
    sites = detect_dangling_bonds(atoms, "SiO2")
    assert [(site.element, site.dangling_bonds) for site in sites] == [("Si", 3), ("O", 1)]
    plan = passivation_plan(atoms, "SiO2")
    assert plan[0]["rule"]["groups"] == ["OH", "OH", "H"]
    assert plan[1]["rule"]["groups"] == ["H"]


def test_validation_phase_report_reuses_passivation_sanity():
    atoms = Atoms("SiO", positions=[(0, 0, 0), (1.62, 0, 0)], cell=[8, 8, 8], pbc=[False, False, False])
    passivated, _ = passivate_dangling_bonds(atoms, "SiO2")
    report = phase_sanity_report(passivated, phase="post-passivation", min_nonbonded_A=1.0)
    assert report["passed"]
    assert report["checks"]["passivation"]["passed"]
    assert "coordination_histogram" in report["checks"]


def test_kim_sio2_preset_maps_to_legacy_kim_spec():
    spec = kim_sio2_cod1011172(md_backend="none", random_seed=11)
    assert spec.preset == KIM_SIO2_COD1011172_PRESET
    assert spec.seed["cod_id"] == "1011172"
    assert spec.termination is not None
    assert spec.termination.rule_set == "kim"
    phases = {phase.name: phase for phase in spec.dynamics.phases}
    assert phases["melt"].friction_timescale_fs == 1000.0
    assert phases["quench"].friction_timescale_fs == 1500.0
    assert phases["anneal"].friction_timescale_fs == 500.0
    legacy = to_kim_workflow_spec(spec, n_bulks=1, cleavages_per_bulk=1, pre_anneal_relax_steps=0)
    assert isinstance(legacy, KimSurfaceWorkflowSpec)
    assert legacy.material == "SiO2"
    assert legacy.composition == {"Si": 54, "O": 108}
    assert legacy.density_g_cm3 == 2.2
    assert legacy.md_backend == "none"
    assert legacy.md_friction_timescale_fs == 1000.0
    assert legacy.provenance["converted_from_surface_builder_preset"] == KIM_SIO2_COD1011172_PRESET


def test_dynamic_langevin_tau_suggestion_uses_phase_duration():
    assert KimSurfaceWorkflowSpec(material="SiO2").md_friction_timescale_fs == 1000.0
    assert suggest_langevin_friction_timescale_fs(10.0, timestep_fs=0.25) == 1000.0
    assert suggest_langevin_friction_timescale_fs(15.0, timestep_fs=0.25) == 1500.0
    assert suggest_langevin_friction_timescale_fs(5.0, timestep_fs=0.25) == 500.0
    assert suggest_langevin_friction_timescale_fs(None, timestep_fs=0.25) == 1000.0


def test_kim_sion_cut_bond_passivation_only_caps_cleavage_bonds():
    # One Si--N bond crosses the z-periodic boundary and should be capped after
    # cutting at z=0. A second interior undercoordinated Si--N pair is not a
    # cleavage dangling bond and must not be passivated by the cut-bond variant.
    bulk = Atoms(
        "SiNSiN",
        positions=[(2.0, 2.0, 1.00), (2.0, 2.0, 9.26), (7.0, 7.0, 4.00), (7.0, 7.0, 5.74)],
        cell=[10.0, 10.0, 10.0],
        pbc=[True, True, True],
    )
    spec = KimSurfaceWorkflowSpec(material="SiON", vacuum_A=12.0, md_backend="none")
    slab = cleave_slab_at_fractional_z(bulk, spec, 0.0)
    broken = broken_bonds_for_cleaved_slab(bulk, slab, labels={"Si-N"})
    assert len(broken) == 1

    result = cleave_and_passivate_cut_bonds(bulk, spec, 0.0)
    assert result.sanity["passed"]
    assert result.additions["SiNH2_from_Si"] == 1
    assert result.additions["N_H"] == 1
    assert result.passivated.get_chemical_symbols().count("H") == 3
    assert len(result.passivated) == len(bulk) + 4


def test_deferred_snapshot_logging_writes_restart_velocities(tmp_path):
    atoms = Atoms("SiOH", positions=[(0, 0, 0), (0, 0, 1.62), (0, 0, 2.60)], cell=[8, 8, 8], pbc=[False, False, False])
    snapshots = []
    for scale in (1.0, 2.0):
        snap = atoms.copy()
        snap.set_velocities(np.full((len(snap), 3), 0.01 * scale))
        snapshots.append(snap)
    spec = KimSurfaceWorkflowSpec(
        material="SiO2",
        md_backend="none",
        defer_snapshot_analysis=True,
        process_md_snapshot_interval=3,
        md_timestep_fs=0.25,
    )
    row = _row_from_surface(
        atoms,
        spec,
        bulk_index=0,
        cleavage_index=0,
        cut_fractional_z=0.0,
        messages=["unit-test deferred snapshot logging"],
        passivation_counts={"O_H": 1},
        fallback_reason=None,
        output_dir=tmp_path,
        snapshots=snapshots,
    )
    assert row["n_process_snapshots"] == 2
    assert row["snapshot_analysis_deferred"] is True
    snapshot_paths = [Path(p) for p in json.loads(row["snapshot_paths"])]
    velocity_paths = [Path(p) for p in json.loads(row["snapshot_velocity_paths"])]
    assert len(snapshot_paths) == len(velocity_paths) == 2
    assert all(p.exists() for p in snapshot_paths)
    assert all(p.exists() for p in velocity_paths)
    assert json.loads(row["snapshot_steps"]) == [3, 6]
    assert Path(row["snapshot_restart_manifest_path"]).exists()
    assert Path(row["trajectory_path"]).exists()
    velocities_path = Path(row["velocities_path"])
    assert velocities_path.exists()
    saved = np.load(velocities_path)
    assert saved["velocities"].shape == (2, len(atoms), 3)
    assert saved["momenta"].shape == (2, len(atoms), 3)
    assert float(saved["timestep_fs"]) == 0.25
    assert int(saved["snapshot_interval"]) == 3
    assert saved["snapshot_steps"].tolist() == [3, 6]
    paired = np.load(velocity_paths[0])
    assert paired["velocities"].shape == (len(atoms), 3)
    assert int(paired["step"]) == 3


def test_kim_dangling_bond_passivation_rules_toy_sion():
    # Si with two Si-N bonds has two dangling bonds and receives SiNH.
    atoms = Atoms("SiN2", positions=[(0, 0, 0), (1.74, 0, 0), (-1.74, 0, 0)], cell=[8, 8, 8], pbc=[False, False, False])
    passivated, additions = passivate_dangling_bonds(atoms, "SiON")
    sites = classify_kim_sites(passivated)
    assert additions["SiNH_from_Si"] >= 1
    assert sites["counts"]["NH"] >= 1


def test_kim_sio2_default_bulk_is_cod_alpha_quartz_starting_point():
    atoms = generate_equivalent_bulk(KimSurfaceWorkflowSpec(material="SiO2"), bulk_index=0)
    assert atoms.get_chemical_formula() == "O108Si54"
    assert atoms.info["cod_id"] == "1011172"
    assert atoms.info["starting_crystal"] == "alpha-quartz"
    assert abs(_density_g_cm3(atoms) - 2.2) < 1e-6
    assert _minimum_pair_distance(atoms) > 1.5


def test_kim_projected_surface_site_classifier():
    atoms = Atoms(
        "OOSi",
        positions=[(0, 0, 0), (2.0, 0, 0), (0, 0, 1.0)],
        cell=[8, 8, 8],
        pbc=[False, False, False],
    )
    exposed = kim_projected_surface_indices(atoms, candidates=[0, 1], side="top")
    assert 0 not in exposed  # capped in xy by atom above
    assert 1 in exposed

    silanol = Atoms(
        "SiOH",
        positions=[(0, 0, 0), (0, 0, 1.62), (0, 0, 2.60)],
        cell=[8, 8, 8],
        pbc=[False, False, False],
    )
    assert 1 in kim_projected_surface_indices(silanol, candidates=[1], side="top")


def test_kim_vicinal_isolated_geminal_oh_classifier():
    vicinal = Atoms(
        "SiOHSiOH",
        positions=[
            (0, -1.62, 0),
            (0, 0, 0),
            (1.0, 0, 0),
            (2.6, -1.62, 0),
            (2.6, 0, 0),
            (3.6, 0, 0),
        ],
        cell=[10, 10, 10],
        pbc=[False, False, False],
    )
    vcounts = classify_kim_sites(vicinal)["counts"]
    assert vcounts["total_OH"] == 2
    assert vcounts["vicinal_OH"] == 2
    assert vcounts["isolated_OH"] == 0

    geminal = Atoms(
        "SiOHOH",
        positions=[(0, 0, 0), (1.62, 0, 0), (2.6, 0, 0), (0, 1.62, 0), (0, 2.6, 0)],
        cell=[10, 10, 10],
        pbc=[False, False, False],
    )
    gcounts = classify_kim_sites(geminal)["counts"]
    assert gcounts["total_OH"] == 2
    assert gcounts["geminal_OH"] == 2
    assert gcounts["isolated_OH"] == 0


def test_tiny_unconstrained_kim_workflow_integration(tmp_path, monkeypatch):
    repo_cif = Path("data/processed/kim_alpha_quartz_seed/cod_1011172_alpha_quartz.cif").resolve()
    monkeypatch.setattr(kim_workflow_module, "ALPHA_QUARTZ_CIF_CANDIDATES", (repo_cif,))
    monkeypatch.chdir(tmp_path)
    spec = KimSurfaceWorkflowSpec(
        material="SiO2",
        n_bulks=1,
        cleavages_per_bulk=1,
        md_backend="none",
        random_seed=7,
        label="Kim-protocol none smoke/fallback",
    )
    result = run_kim_workflow(spec, output_dir=tmp_path / "kim_native", make_figure=False)
    assert len(result.rows) == 1
    row = result.rows[0]
    assert row["density_total_OH_nm2"] >= 0
    assert row["workflow_label"].startswith("Kim-protocol")
    assert "target" not in result.summary["spec"]
    assert Path(row["structure_path"]).exists()
