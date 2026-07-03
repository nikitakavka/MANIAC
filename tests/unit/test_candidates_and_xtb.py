import json

import pytest
from ase import Atoms
from ase.io import write

from asdkit.candidates.rules import EXAMPLE_CANDIDATES, candidate_score_record, score_candidates, screening_prior_for
from asdkit.core.schemas import CalcRecord, ReactionEnergetics, RecordStatus, SelectivityVerdict, SiteReactivityRecord, SurfaceReactivity
from asdkit.energetics import inhibitor_screen, xtb_finalists
from asdkit.energetics.complex_builder import build_reaction_endpoints, find_bridge_bond, find_terminal_anchor, infer_reaction_template
from asdkit.energetics.inhibitor_screen import ScreenConfig, _reaction_path_refine_energetics, screen_site
from asdkit.energetics.xtb_finalists import interaction_proxy_ev


def test_real_candidate_molecules_score_deterministically():
    scored = score_candidates(EXAMPLE_CANDIDATES)
    ids = [c.id for c in scored]
    assert {"DMATMS", "ETS", "ACAC", "DIPAS"}.issubset(ids)
    for cand in scored:
        assert cand.source_note
        assert cand.footprint_A2 and cand.footprint_A2 > 1.0
        assert cand.rule_score is not None
    record = candidate_score_record(EXAMPLE_CANDIDATES)
    assert record.status == "accepted"
    assert record.outputs["ranked_candidates"][0]["id"] == scored[0].id


@pytest.mark.parametrize("candidate_id,site", [("ACAC", "OH_isolated")])
def test_tblite_xtb_runs_on_real_molecule_and_site_cluster(candidate_id, site):
    cand = next(c for c in EXAMPLE_CANDIDATES if c.id == candidate_id)
    energies = interaction_proxy_ev(cand, site)
    assert abs(energies["candidate_energy_eV"]) > 1.0
    assert abs(energies["site_energy_eV"]) > 1.0
    assert abs(energies["interaction_proxy_eV"]) < 50.0


def test_xtb_uses_surface_derived_cluster_when_supplied(tmp_path, monkeypatch):
    cluster_path = tmp_path / "surface_oh.extxyz"
    write(cluster_path, Atoms("SiOH", positions=[(0, 0, 0), (1.62, 0, 0), (1.62, 0, 0.98)]))
    monkeypatch.setattr(xtb_finalists, "_xtb_energy_ev", lambda numbers, positions_A: -0.1 * len(numbers))
    cand = next(c for c in EXAMPLE_CANDIDATES if c.id == "ACAC")
    energies = interaction_proxy_ev(cand, "surface_custom_OH", site_cluster_path=str(cluster_path))
    assert energies["site_cluster_source"] == "surface_derived"
    assert energies["site_cluster_path"] == str(cluster_path)


@pytest.mark.parametrize(
    "cand_id,site_kind,exp_kind,exp_silane,exp_leaving",
    [
        ("DMATMS", "NH2", "ligand_exchange", True, "amine"),
        ("DMATMS", "bridge_NH", "bridge_swap", True, None),
        ("ETS", "OH_isolated", "ligand_exchange", True, "HCl"),
        ("ETS", "bridge_O", "bridge_cleave", True, None),
        ("ACAC", "OH_isolated", "ligand_exchange", False, None),
    ],
)
def test_reaction_template_inference(cand_id, site_kind, exp_kind, exp_silane, exp_leaving):
    cand = next(c for c in EXAMPLE_CANDIDATES if c.id == cand_id)
    tmpl = infer_reaction_template(cand, site_kind)
    assert tmpl.kind == exp_kind
    assert tmpl.silane is exp_silane
    assert tmpl.leaving_group == exp_leaving


def test_find_bridge_bond_handles_siloxane_and_imide():
    silox = Atoms(["Si", "O", "Si"], positions=[(-1.6, 0, 0), (0, 0, 0.3), (1.6, 0, 0)])
    assert find_bridge_bond(silox, "siloxane_bridge") is not None
    imide = Atoms(["Si", "N", "Si", "H"], positions=[(-1.75, 0, 0), (0, 0, 0.3), (1.75, 0, 0), (0, 0, 1.3)])
    bond = find_bridge_bond(imide, "bridge_NH")
    assert bond is not None and 1 in bond
    assert find_bridge_bond(Atoms(["Si", "O", "H"], positions=[(0, 0, 0), (1.6, 0, 0), (2.2, 0, 0)]), "siloxane_bridge") is None


def test_screening_priors_present():
    assert screening_prior_for("ETS", "NH2") is not None
    assert screening_prior_for("DMATMS", "bridge_O") is not None
    assert screening_prior_for("DMATMS", "siloxane_bridge") is not None
    assert screening_prior_for("ETS", "NH2").mean_eV < 0


def test_relax_cache_memoizes_shared_species(monkeypatch):
    from asdkit.energetics.inhibitor_screen import _RelaxCache

    calls = {"n": 0}

    def fake_relax(numbers, positions_A, **kw):
        calls["n"] += 1
        return positions_A, -1.0 * len(numbers), True

    monkeypatch.setattr(inhibitor_screen, "relax_geometry", fake_relax)
    cache = _RelaxCache()
    cand = next(c for c in EXAMPLE_CANDIDATES if c.id == "DMATMS")
    rk = {"fmax": 0.2, "max_steps": 10}
    cache.free_molecule_energy(cand, rk)
    cache.free_molecule_energy(cand, rk)
    assert calls["n"] == 1


def _oh_cluster():
    return Atoms(["Si", "O", "H", "H", "H", "H"], positions=[(0, 0, 0), (1.65, 0, 0.2), (2.2, 0.3, 0.6), (-0.9, 0.9, 0), (-0.9, -0.9, 0), (0, 0, -1.5)])


def test_reaction_endpoints_are_atom_conserving():
    cl = _oh_cluster()
    dm = next(c for c in EXAMPLE_CANDIDATES if c.id == "DMATMS")
    anchor = find_terminal_anchor(cl, "OH_isolated")
    ep = build_reaction_endpoints(dm, cl, anchor[0], anchor[1], "OH_isolated")
    assert ep is not None
    assert ep.phys_positions.shape == ep.chem_positions.shape == (len(ep.numbers), 3)
    assert ep.byproduct == "C2H7N"
    assert ep.forming_bond[0] == anchor[0] and ep.breaking_bond[0] == ep.forming_bond[1]


def test_reaction_endpoints_none_for_non_silane():
    cl = _oh_cluster()
    acac = next(c for c in EXAMPLE_CANDIDATES if c.id == "ACAC")
    anchor = find_terminal_anchor(cl, "OH_isolated")
    assert build_reaction_endpoints(acac, cl, anchor[0], anchor[1], "OH_isolated") is None


def _ligand_exchange_record(tmp_path):
    cluster_path = tmp_path / "oh.extxyz"
    write(cluster_path, _oh_cluster())
    energetics = ReactionEnergetics(delta_Er_eV=-0.5, Ea_proxy_eV=0.55, barrier_method="bep_endpoint", phys_converged=True, chem_converged=True, reaction_template="ligand_exchange", byproduct="C2H7N")
    return SiteReactivityRecord(candidate_id="DMATMS", surface_role="GS", material="a-SiO2", site_kind="OH_isolated", site_cluster_path=str(cluster_path), energetics=energetics, thermo_gate_pass=True, kinetic_gate_pass=True, blocking_probability=0.9, status=RecordStatus.accepted)


def test_reaction_path_refine_falls_back_when_not_converged(tmp_path, monkeypatch):
    monkeypatch.setattr(inhibitor_screen, "distinguished_coordinate_barrier", lambda *a, **k: {"converged": False, "Ea_eV": None, "dEr_eV": None})
    rec = _ligand_exchange_record(tmp_path)
    dm = next(c for c in EXAMPLE_CANDIDATES if c.id == "DMATMS")
    assert _reaction_path_refine_energetics(dm, rec, ScreenConfig(smoke=True)) is None


def test_reaction_path_refine_rejects_implausible_barrier(tmp_path, monkeypatch):
    monkeypatch.setattr(inhibitor_screen, "distinguished_coordinate_barrier", lambda *a, **k: {"converged": True, "Ea_eV": 7.5, "dEr_eV": -1.0, "e_phys_eV": -100.0, "e_chem_eV": -101.0, "path_energies": [0, 7.5], "n_images": 2})
    rec = _ligand_exchange_record(tmp_path)
    dm = next(c for c in EXAMPLE_CANDIDATES if c.id == "DMATMS")
    assert _reaction_path_refine_energetics(dm, rec, ScreenConfig(smoke=True)) is None


def test_reaction_path_refine_accepts_plausible_barrier(tmp_path, monkeypatch):
    monkeypatch.setattr(inhibitor_screen, "distinguished_coordinate_barrier", lambda *a, **k: {"converged": True, "Ea_eV": 0.46, "dEr_eV": -0.61, "e_phys_eV": -100.0, "e_chem_eV": -100.61, "path_energies": [0.0, 0.46, -0.61], "n_images": 3})
    rec = _ligand_exchange_record(tmp_path)
    dm = next(c for c in EXAMPLE_CANDIDATES if c.id == "DMATMS")
    upd = _reaction_path_refine_energetics(dm, rec, ScreenConfig(smoke=True))
    assert upd is not None and upd.barrier_method == "drc_scan"
    assert upd.Ea_proxy_eV == 0.46 and upd.delta_Er_eV == -0.61 and upd.reaction_path_converged is True


def _surface_with_ea(role, material, ea_by_kind):
    records = []
    for kind, ea in ea_by_kind.items():
        e = ReactionEnergetics(delta_Er_eV=-0.5, Ea_proxy_eV=ea, barrier_method="drc_scan", phys_converged=True, chem_converged=True, reaction_template="ligand_exchange")
        records.append(SiteReactivityRecord(candidate_id="X", surface_role=role, material=material, site_kind=kind, energetics=e, thermo_gate_pass=True, kinetic_gate_pass=ea <= 1.0, blocking_probability=0.5, status=RecordStatus.accepted))
    reacts = any(r.thermo_gate_pass and r.kinetic_gate_pass for r in records)
    return SurfaceReactivity(candidate_id="X", surface_role=role, material=material, site_records=records, reacts=reacts)


def test_screen_inhibitors_filters_precursors_and_forces_kim_anchors(monkeypatch):
    from asdkit.candidates.rules import candidates_from_csv
    from asdkit.energetics.inhibitor_screen import screen_inhibitors_record

    def fake_screen_candidate(cand, gs, ngs, cfg, cache=None):
        if cand.id == "DMATMS":
            gs_ea, ngs_ea = 0.10, 0.85  # SiO2-preferring Kim anchor
        elif cand.id == "ETS":
            gs_ea, ngs_ea = 0.75, 0.20  # SiN-preferring Kim anchor
        else:
            gs_ea, ngs_ea = 0.70, 0.40
        gs_r = _surface_with_ea("GS", "a-SiO2", {"OH_isolated": gs_ea}).model_copy(update={"candidate_id": cand.id})
        ngs_r = _surface_with_ea("NGS", "a-SiNx", {"NH2": ngs_ea}).model_copy(update={"candidate_id": cand.id})
        margin = gs_ea - ngs_ea
        return SelectivityVerdict(
            candidate_id=cand.id,
            gs_material="a-SiO2",
            ngs_material="a-SiNx",
            reacts_on_NGS=ngs_r.reacts,
            inert_on_GS=not gs_r.reacts,
            selective=ngs_r.reacts and margin >= cfg.margin_threshold_eV,
            selectivity_margin_eV=margin,
            ngs=ngs_r,
            gs=gs_r,
        )

    monkeypatch.setattr(inhibitor_screen, "screen_candidate", fake_screen_candidate)
    surface_input = {
        "GS": {"material": "a-SiO2", "surface_hash": "gs", "clusters": {"OH_isolated": "unused"}},
        "NGS": {"material": "a-SiNx", "surface_hash": "ngs", "clusters": {"NH2": "unused"}},
    }
    record = screen_inhibitors_record(candidates_from_csv("data/candidates_library.csv"), surface_input, cfg=ScreenConfig(top_n=3))
    ids = record.inputs["candidate_ids"]
    assert "BDEAS" not in ids and "TDMAS" not in ids and "DIPAS" not in ids
    assert "DMATMS" in ids and "ETS" in ids
    assert set(record.outputs["candidate_selection"]["forced_anchor_candidate_ids"]) == {"DMATMS", "ETS"}
    assert record.status == "accepted"


def test_forecast_from_screen_cli_uses_screen_densities(tmp_path):
    from typer.testing import CliRunner

    from asdkit.cli import app
    from asdkit.core.ledger import Ledger

    e = ReactionEnergetics(delta_Er_eV=-0.5, Ea_proxy_eV=0.2, barrier_method="drc_scan", phys_converged=True, chem_converged=True, reaction_template="ligand_exchange")
    ngs_site = SiteReactivityRecord(candidate_id="ETS", surface_role="NGS", material="a-SiNx", site_kind="NH2", site_density_nm2=4.0, energetics=e, thermo_gate_pass=True, kinetic_gate_pass=True, blocking_probability=0.8, status=RecordStatus.accepted)
    ngs = SurfaceReactivity(candidate_id="ETS", surface_role="NGS", material="a-SiNx", site_records=[ngs_site], reacts=True, site_blocking_probabilities={"NH2": 0.8})
    gs = SurfaceReactivity(candidate_id="ETS", surface_role="GS", material="a-SiO2", site_records=[], reacts=False)
    verdict = SelectivityVerdict(candidate_id="ETS", gs_material="a-SiO2", ngs_material="a-SiNx", reacts_on_NGS=True, inert_on_GS=True, selective=True, selectivity_margin_eV=1.0, ngs=ngs, gs=gs)
    ledger = Ledger(tmp_path / "ledger")
    screen_record, _ = ledger.put(
        CalcRecord(
            kind="inhibitor_screen",
            tier="kinetic",
            inputs={"gs": {"surface_hash": "gs_hash"}, "ngs": {"surface_hash": "ngs_hash"}},
            outputs={"selectivity_verdicts": [verdict.model_dump(mode="json")], "top_candidate": "ETS"},
            checks=[],
            status=RecordStatus.accepted,
        )
    )
    result = CliRunner().invoke(app, ["forecast-from-screen", screen_record.id, "--ledger", str(tmp_path / "ledger")])
    assert result.exit_code == 0, result.output
    payload = json.loads(result.output)
    forecast_record = ledger.get(payload["record_hash"])
    forecast = forecast_record.outputs["selectivity_forecast"]
    assert forecast["provenance_hashes"] == [screen_record.id]
    assert forecast["params_used"]["ngs_site_densities_nm2"] == {"NH2": 4.0}
    assert forecast["params_used"]["blocking_probabilities"] == {"NH2": 0.8}


def test_margin_scoring_reacts_on_both_but_prefers_ngs_is_selective():
    from asdkit.energetics.inhibitor_screen import _verdict_fields

    gs = _surface_with_ea("GS", "a-SiO2", {"OH_vicinal": 0.60})
    ngs = _surface_with_ea("NGS", "a-SiNx", {"NH2": 0.10})
    f = _verdict_fields(gs, ngs, ScreenConfig())
    assert f["reacts_on_NGS"] and not f["inert_on_GS"]
    assert abs(f["selectivity_margin_eV"] - 0.5) < 1e-9
    assert f["selective"] is True


def test_margin_scoring_gs_preferring_is_not_selective():
    from asdkit.energetics.inhibitor_screen import _verdict_fields

    gs = _surface_with_ea("GS", "a-SiO2", {"OH_vicinal": 0.00})
    ngs = _surface_with_ea("NGS", "a-SiNx", {"NH2": 0.95})
    f = _verdict_fields(gs, ngs, ScreenConfig())
    assert f["selectivity_margin_eV"] < 0
    assert f["selective"] is False


def test_kim_anchors_use_kinetic_margin():
    from asdkit.core.schemas import SelectivityVerdict
    from asdkit.energetics.inhibitor_screen import validate_against_kim_anchors

    def verdict(cid, gs_ea, ngs_ea):
        gs = _surface_with_ea("GS", "a-SiO2", {"OH_vicinal": gs_ea})
        ngs = _surface_with_ea("NGS", "a-SiNx", {"NH2": ngs_ea})
        margin = gs_ea - ngs_ea
        return SelectivityVerdict(candidate_id=cid, gs_material="a-SiO2", ngs_material="a-SiNx", reacts_on_NGS=ngs.reacts, inert_on_GS=not gs.reacts, selective=ngs.reacts and margin >= 0.2, selectivity_margin_eV=margin, ngs=ngs, gs=gs)

    checks = validate_against_kim_anchors([verdict("DMATMS", 0.0, 0.95), verdict("ETS", 0.58, 0.0)])
    by_name = {c.name: c.passed for c in checks}
    assert by_name["anchor_DMATMS_SiO2_selective"] is True
    assert by_name["anchor_ETS_SiN_selective"] is True
    checks = validate_against_kim_anchors([verdict("DMATMS", 0.95, 0.0), verdict("ETS", 0.0, 0.58)])
    by_name = {c.name: c.passed for c in checks}
    assert by_name["anchor_DMATMS_SiO2_selective"] is False
    assert by_name["anchor_ETS_SiN_selective"] is False


def test_screen_site_suspect_on_nonconvergence(tmp_path, monkeypatch):
    cluster = tmp_path / "oh.extxyz"
    write(cluster, _oh_cluster())
    monkeypatch.setattr(inhibitor_screen, "relax_geometry", lambda numbers, positions_A, **kw: (positions_A, float("nan"), False))
    cand = next(c for c in EXAMPLE_CANDIDATES if c.id == "DMATMS")
    rec = screen_site(cand, "GS", "a-SiO2", "OH_isolated", str(cluster), None, ScreenConfig(smoke=True))
    assert rec.status == "suspect"
    assert not rec.energetics.phys_converged
