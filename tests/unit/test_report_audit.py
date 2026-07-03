import re

from ase.io import write
from ase.spacegroup import crystal

from asdkit.candidates.rules import EXAMPLE_CANDIDATES, candidate_score_record
from asdkit.core.ledger import Ledger
from asdkit.core.schemas import CalcRecord, RecordStatus, SurfaceSpec
from asdkit.kinetics.selectivity import forecast_record
from asdkit.report.audit import audit_report_hashes
from asdkit.report.render import render_markdown_report
from asdkit.surfaces.atomistic import build_surface_record


def test_report_audit_catches_edited_ledger_backed_number(tmp_path):
    ledger = Ledger(tmp_path / "ledger")
    ledger.put(candidate_score_record(EXAMPLE_CANDIDATES))
    ledger.put(
        forecast_record(
            candidate_id="DMATMS",
            gs_surface="real_alpha_quartz_proxy",
            ngs_surface="real_beta_si3n4_proxy",
            ngs_site_densities_nm2={"NH2": 2.0, "NH": 2.0},
            blocking_probabilities={"NH2": 0.9, "NH": 0.75},
        )
    )
    report_path = render_markdown_report(ledger, tmp_path / "report.md")
    checks = audit_report_hashes(report_path, ledger)
    assert all(c.passed for c in checks)

    text = report_path.read_text()
    report_path.write_text(re.sub(r"S@10 nm: `[^`]+`", "S@10 nm: `0.123`", text, count=1))
    edited_checks = audit_report_hashes(report_path, ledger)
    assert not all(c.passed for c in edited_checks)
    assert any(c.name.startswith("forecast_s10_") and not c.passed for c in edited_checks)


def test_report_audit_accepts_inhibitor_screen_records(tmp_path):
    ledger = Ledger(tmp_path / "ledger")
    ledger.put(
        CalcRecord(
            kind="inhibitor_screen",
            tier="kinetic",
            inputs={"candidate_ids": ["ETS"]},
            outputs={
                "selectivity_verdicts": [{"candidate_id": "ETS", "selective": True}],
                "top_candidate": "ETS",
                "anchor_checks": [{"name": "anchor_ETS_SiN_selective", "passed": True}],
                "reaction_path_sites_refined": 0,
            },
            checks=[],
            status=RecordStatus.accepted,
        )
    )
    report_path = render_markdown_report(ledger, tmp_path / "screen_report.md")
    checks = audit_report_hashes(report_path, ledger)
    assert all(c.passed for c in checks)


def test_report_audit_accepts_surface_builder_v2_records(tmp_path):
    ledger = Ledger(tmp_path / "ledger")
    seed = tmp_path / "alpha_quartz.extxyz"
    atoms = crystal(["Si", "O"], basis=[(0.4697, 0.0, 0.0), (0.4133, 0.2672, 0.1188)], spacegroup=152, cellpar=[4.913, 4.913, 5.405, 90, 90, 120]).repeat((2, 2, 1))
    write(seed, atoms)
    ledger.put(build_surface_record(SurfaceSpec(material="a-SiO2", seed_structure_path=str(seed), target_termination_density_nm2=4.6, anneal_steps=1), output_dir=tmp_path / "structures"))
    report_path = render_markdown_report(ledger, tmp_path / "surface_report.md")
    checks = audit_report_hashes(report_path, ledger)
    assert all(c.passed for c in checks)
