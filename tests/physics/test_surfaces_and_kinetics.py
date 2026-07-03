from pathlib import Path

from ase.io import write
from ase.spacegroup import crystal

from ase import Atoms

from asdkit.core.schemas import SurfaceCondition, SurfaceReport, SurfaceSpec
from asdkit.kinetics.selectivity import forecast_selectivity, prompt_baseline_forecast
from asdkit.kinetics.uncertainty import contour_record
from asdkit.surfaces.atomistic import build_surface_record, validate_seed_record
from asdkit.surfaces.bonds import classify_bonds, site_class_counts, termination_survival_fraction
from asdkit.surfaces.site_population import ensemble_record


def quartz_seed(path: Path) -> Path:
    # Alpha-quartz crystallographic seed (real material structure), used here as a deterministic silica proxy.
    atoms = crystal(["Si", "O"], basis=[(0.4697, 0.0, 0.0), (0.4133, 0.2672, 0.1188)], spacegroup=152, cellpar=[4.913, 4.913, 5.405, 90, 90, 120]).repeat((2, 2, 1))
    write(path, atoms)
    return path


def beta_silicon_nitride_seed(path: Path) -> Path:
    # Beta-Si3N4 crystallographic seed (real material structure), used as a deterministic SiN proxy.
    atoms = crystal(["Si", "N", "N"], basis=[(0.173, 0.769, 0.25), (0.33, 0.03, 0.25), (0.227, 0.354, 0.25)], spacegroup=176, cellpar=[7.608, 7.608, 2.911, 90, 90, 120])
    write(path, atoms)
    return path


def test_required_thin_surface_builder_real_sio2_and_sinx(tmp_path):
    sio2 = quartz_seed(tmp_path / "alpha_quartz.extxyz")
    sinx = beta_silicon_nitride_seed(tmp_path / "beta_si3n4.extxyz")

    sio2_record = build_surface_record(SurfaceSpec(material="a-SiO2", seed_structure_path=str(sio2), target_termination_density_nm2=4.6, random_seed=1), output_dir=tmp_path / "structures")
    sinx_record = build_surface_record(SurfaceSpec(material="a-SiNx", seed_structure_path=str(sinx), target_termination_density_nm2=4.0, target_site_ratio={"NH2": 1.0, "NH": 1.0}, random_seed=2), output_dir=tmp_path / "structures")

    assert sio2_record.status in {"accepted", "suspect"}
    assert sinx_record.status in {"accepted", "suspect"}
    sio2_report = SurfaceReport.model_validate(sio2_record.outputs["surface_report"])
    sinx_report = SurfaceReport.model_validate(sinx_record.outputs["surface_report"])
    assert sum(sio2_report.site_class_counts.get(k, 0) for k in ("OH_isolated", "OH_vicinal", "OH_geminal")) > 0
    assert sum(sinx_report.site_class_counts.get(k, 0) for k in ("NH2", "NH", "bridge_NH")) > 0
    assert Path(sio2_report.structure_path).exists()
    assert Path(sinx_report.structure_path).exists()
    assert sio2_report.total_site_density_nm2 > 0
    assert sinx_report.total_site_density_nm2 > 0

    ens = ensemble_record([sio2_report, sinx_report], points=3)
    assert ens.status == "accepted"
    assert len(ens.outputs["grid"]) >= 9


def test_shared_hysteretic_bond_classifier_and_survival():
    atoms = Atoms("SiOH", positions=[(0, 0, 0), (1.62, 0, 0), (1.62, 0, 0.98)], cell=[8, 8, 8], pbc=[True, True, False])
    bonds = classify_bonds(atoms)
    assert any(b.label == "O-H" for b in bonds.values())
    counts = site_class_counts(atoms, bonds)
    assert sum(counts.get(k, 0) for k in ("OH_isolated", "OH_vicinal", "OH_geminal")) == 1

    stretched = atoms.copy()
    stretched.positions[2] = (1.62, 0, 1.24)  # past cutoff_on but within cutoff_off
    assert not any(b.label == "O-H" for b in classify_bonds(stretched).values())
    hysteretic = classify_bonds(stretched, previous_bonds=bonds)
    assert any(b.label == "O-H" and b.hysteretic for b in hysteretic.values())
    assert termination_survival_fraction(counts, site_class_counts(stretched, hysteretic)) == 1.0


def test_surface_builder_v2_seed_recalibration_and_md_fallback(tmp_path):
    sio2 = quartz_seed(tmp_path / "alpha_quartz.extxyz")
    seed_record = validate_seed_record(SurfaceSpec(material="a-SiO2", seed_structure_path=str(sio2), target_termination_density_nm2=4.6))
    assert seed_record.status in {"accepted", "suspect"}
    assert "seed_metrics" in seed_record.outputs
    assert any(c.name == "seed_stoichiometry_plausible" for c in seed_record.checks)

    stable = build_surface_record(
        SurfaceSpec(
            material="a-SiO2",
            seed_structure_path=str(sio2),
            target_termination_density_nm2=4.6,
            anneal_steps=1,
            random_seed=3,
        ),
        output_dir=tmp_path / "stable_structures",
    )
    stable_report = SurfaceReport.model_validate(stable.outputs["surface_report"])
    assert stable_report.termination_survival_fraction == 1.0
    assert stable_report.density_drift_after_anneal_nm2 is not None
    assert any(c.name == "density_drift_after_anneal" for c in stable.checks)

    fallback = build_surface_record(
        SurfaceSpec(
            material="a-SiO2",
            seed_structure_path=str(sio2),
            target_termination_density_nm2=4.6,
            process_condition=SurfaceCondition(ALD_process_T_K=1200, process_md_enabled=True),
            process_md_steps=10,
            random_seed=4,
        ),
        output_dir=tmp_path / "fallback_structures",
    )
    fallback_report = SurfaceReport.model_validate(fallback.outputs["surface_report"])
    assert fallback.status == "suspect"
    assert fallback_report.fallback_reason is not None
    assert fallback_report.process_snapshot_ensemble is not None
    assert not fallback_report.process_snapshot_ensemble.accepted

    tiny_seed = tmp_path / "tiny_sio2.extxyz"
    write(tiny_seed, Atoms("SiO2", positions=[(0, 0, 0), (1.62, 0, 0), (-1.62, 0, 0)], cell=[8, 8, 8], pbc=[True, True, False]))
    md_record = build_surface_record(
        SurfaceSpec(
            material="a-SiO2",
            seed_structure_path=str(tiny_seed),
            target_termination_density_nm2=1.5,
            process_condition=SurfaceCondition(ALD_process_T_K=10, process_md_enabled=True),
            process_md_steps=2,
            md_snapshot_interval=1,
            md_backend="lj_smoke",
            md_loss_threshold_fraction=1.0,
        ),
        output_dir=tmp_path / "md_structures",
    )
    md_report = SurfaceReport.model_validate(md_record.outputs["surface_report"])
    assert md_report.process_snapshot_ensemble is not None
    assert md_report.process_snapshot_ensemble.n_snapshots == 2
    assert len(md_report.process_snapshot_ensemble.snapshot_paths) == 2
    assert len(md_report.process_snapshot_ensemble.snapshot_velocity_paths) == 2
    assert md_report.process_snapshot_ensemble.snapshot_steps == [1, 2]
    assert all(Path(p).exists() for p in md_report.process_snapshot_ensemble.snapshot_paths)
    assert all(Path(p).exists() for p in md_report.process_snapshot_ensemble.snapshot_velocity_paths)
    assert Path(md_report.process_snapshot_ensemble.restart_manifest_path).exists()
    assert any("frozen_bottom_third_atoms=" in action for action in md_report.calibration_actions)
    assert any("sampled 2 NVT snapshots" in action for action in md_report.calibration_actions)

    bad_timestep = build_surface_record(
        SurfaceSpec(
            material="a-SiO2",
            seed_structure_path=str(tiny_seed),
            target_termination_density_nm2=1.5,
            process_condition=SurfaceCondition(ALD_process_T_K=10, process_md_enabled=True),
            process_md_steps=1,
            md_backend="lj_smoke",
            md_timestep_fs=1.0,
        ),
        output_dir=tmp_path / "bad_timestep_structures",
    )
    bad_report = SurfaceReport.model_validate(bad_timestep.outputs["surface_report"])
    assert bad_timestep.status == "suspect"
    assert "requires <=0.5 fs" in bad_report.fallback_reason


def test_kinetic_model_prompt_baseline_and_limits():
    baseline = prompt_baseline_forecast()
    assert abs(baseline.selectivity[-1] - 0.78) < 1e-9

    no_block = forecast_selectivity(candidate_id="real_unblocked_case", gs_surface="SiO2", ngs_surface="SiN", ngs_site_densities_nm2={"NH2": 4.0}, blocking_probabilities={"NH2": 0.0})
    full_block = forecast_selectivity(candidate_id="real_blocked_case", gs_surface="SiO2", ngs_surface="SiN", ngs_site_densities_nm2={"NH2": 4.0}, blocking_probabilities={"NH2": 1.0})
    assert no_block.s_at_10nm < 0.9
    assert full_block.s_at_10nm > 0.99

    contour = contour_record(candidate_id="DMATMS", surface_ensemble_id="real_surface_grid", sin_site_density_values=[2.0, 4.0], nh2_fraction_values=[0.25, 0.75], nh2_blocking=0.9, nh_blocking=0.7)
    assert contour.status == "accepted"
    assert len(contour.outputs["attainability_contour"]["contour_values"]) == 2
