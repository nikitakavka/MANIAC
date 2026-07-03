from asdkit.core.ledger import Ledger, record_hash
from asdkit.core.schemas import CalcRecord, CheckResult, PreparedSurface, ProcessSnapshotEnsemble, RecordStatus, SiteClass, SurfaceCondition, SurfaceReport, SurfaceSpec


def test_ledger_roundtrip_duplicate_and_rejected_hidden(tmp_path):
    ledger = Ledger(tmp_path / "ledger")
    rec = CalcRecord(kind="known_answer", tier="rules", inputs={"real_molecule": "acetylacetone"}, outputs={"ok": True}, checks=[CheckResult(name="finite", passed=True)])
    stored, created = ledger.put(rec)
    assert created
    assert stored.id == record_hash(rec)
    again, created_again = ledger.put(rec)
    assert not created_again
    assert again.id == stored.id

    rejected = CalcRecord(kind="known_bad", tier="rules", inputs={}, outputs={}, status=RecordStatus.rejected)
    rej, _ = ledger.put(rejected)
    assert ledger.get(stored.id).outputs["ok"] is True
    assert rej.id not in [r.id for r in ledger.query()]
    assert rej.id in [r.id for r in ledger.query(include_rejected=True)]


def test_surface_builder_v2_schemas_roundtrip():
    condition = SurfaceCondition(preclean="UV-ozone", hydration="ambient", ALD_process_T_K=473, process_md_enabled=True)
    spec = SurfaceSpec(material="a-SiNx", target_termination_density_nm2=4.0, target_site_ratio={"NH2": 1, "NH": 1}, process_condition=condition)
    assert spec.process_condition.ALD_process_T_K == 473

    prepared = PreparedSurface(surface_hash="s1", material="a-SiNx", structure_hash="st1", process_condition=condition, static_site_counts={"NH2": 2, "NH": 2})
    ensemble = ProcessSnapshotEnsemble(ensemble_hash="e1", source_surface_hash="s1", accepted=True, n_snapshots=2, process_T_K=473, average_site_density_nm2=4.0, density_variance_nm4=0.1, termination_survival_fraction=0.99)
    report = SurfaceReport(
        surface_hash="s1",
        structure_hash="st1",
        material="a-SiNx",
        slab_area_nm2=1.0,
        total_site_density_nm2=4.0,
        site_class_counts={"NH2": 2, "NH": 2},
        site_class_densities_nm2={"NH2": 2.0, "NH": 2.0},
        nearest_neighbor_spacing_stats_A={"min": 3.0, "mean": 4.0, "median": 4.0},
        prepared_surface=prepared,
        process_snapshot_ensemble=ensemble,
        termination_survival_fraction=0.99,
        density_uncertainty_nm2=0.2,
    )
    assert SurfaceReport.model_validate(report.model_dump(mode="json")).process_snapshot_ensemble.accepted

    site = SiteClass(id="s1_NH2", kind="NH2", density_per_nm2=2.0, surface_hash="s1", persistence_probability=0.95, density_uncertainty_nm2=0.2)
    assert site.persistence_probability == 0.95
