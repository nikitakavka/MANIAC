from __future__ import annotations

import json
from pathlib import Path
from typing import Any, Optional

import typer

from asdkit.candidates.rules import EXAMPLE_CANDIDATES, candidate_score_record, candidates_from_csv, score_candidates
from asdkit.core.ledger import Ledger
from asdkit.core.schemas import CalcRecord, CheckResult, RecordStatus, SelectivityVerdict, SurfaceCondition, SurfaceReport, SurfaceSpec
from asdkit.energetics.xtb_finalists import crosscheck_finalists
from asdkit.kinetics.selectivity import forecast_record, prompt_baseline_record
from asdkit.kinetics.uncertainty import contour_record
from asdkit.report.audit import audit_report_hashes
from asdkit.report.render import render_markdown_report
from asdkit.surfaces.atomistic import anneal_surface_record, build_surface_record, classify_surface_record, extract_representative_clusters_record, import_prepared_surface_record, validate_seed_record
from asdkit.surfaces.crystal_seed import build_density_scaled_supercell, build_supercell_from_cod, search_cod_unit_cells
from asdkit.surfaces.site_population import ensemble_record
from asdkit.surfaces.visualize import render_structure_png

app = typer.Typer(help="Validation-first ASDKit co-scientist CLI")
surface_app = typer.Typer(help="Surface Builder v2 commands")
app.add_typer(surface_app, name="surface")


def _status_value(record: CalcRecord) -> str:
    return str(getattr(record.status, "value", record.status))


def _summary(record: CalcRecord, created: bool) -> str:
    prefix = "created" if created else "cache hit"
    if record.kind == "screen":
        ranked = record.outputs.get("ranked_candidates", [])
        top = ranked[0].get("id") if ranked else "none"
        return f"{prefix}: scored {len(ranked)} candidates; top={top}"
    if record.kind == "surface_build":
        report = record.outputs.get("surface_report", {})
        return f"{prefix}: built {report.get('material')} with {report.get('total_site_density_nm2'):.3g} sites/nm^2"
    if record.kind == "surface_import":
        report = record.outputs.get("surface_report", {})
        return f"{prefix}: imported {report.get('material')} with {report.get('total_site_density_nm2'):.3g} sites/nm^2"
    if record.kind == "surface_ensemble":
        return f"{prefix}: generated {len(record.outputs.get('grid', []))} ensemble points"
    if record.kind == "xtb_crosscheck":
        rows = record.outputs.get("crosschecks", [])
        return f"{prefix}: xTB cross-check rows={len(rows)} status={_status_value(record)}"
    if record.kind == "inhibitor_screen":
        verdicts = record.outputs.get("selectivity_verdicts", [])
        top = record.outputs.get("top_candidate") or "none"
        selective = ",".join(v.get("candidate_id", "?") for v in verdicts if v.get("selective"))
        refined = record.outputs.get("reaction_path_sites_refined", 0)
        return f"{prefix}: screened {len(verdicts)} inhibitors; top={top}; selective={selective or 'none'}; refined_sites={refined}"
    if record.kind == "surface_extract_clusters":
        clusters = record.outputs.get("representative_clusters", {})
        return f"{prefix}: extracted {len(clusters)} representative clusters"
    if record.kind in {"forecast", "forecast_baseline"}:
        f = record.outputs.get("selectivity_forecast", {})
        return f"{prefix}: S@10 nm={f.get('s_at_10nm')}"
    if record.kind == "contour":
        contour = record.outputs.get("attainability_contour", {})
        flat = [v for row in contour.get("contour_values", []) for v in row]
        return f"{prefix}: contour cells={len(flat)} margin_range={[min(flat), max(flat)] if flat else []}"
    return f"{prefix}: {record.kind}"


def _emit(record: CalcRecord, ledger_path: str, *, created: bool | None = None) -> None:
    if created is None:
        stored, created = Ledger(ledger_path).put(record)
    else:
        stored = record
    typer.echo(
        json.dumps(
            {
                "record_hash": stored.id,
                "created": created,
                "kind": stored.kind,
                "tier": str(getattr(stored.tier, "value", stored.tier)),
                "status": _status_value(stored),
                "summary": _summary(stored, bool(created)),
                "checks": [c.model_dump(mode="json") for c in stored.checks],
            },
            indent=2,
        )
    )


def _find_xtb_cache(ledger: Ledger, *, top_n: int, site_kinds: tuple[str, ...], representative_clusters: dict[str, str] | None = None) -> CalcRecord | None:
    finalists = score_candidates(EXAMPLE_CANDIDATES)[:top_n]
    wanted = {
        "candidate_ids": [c.id for c in finalists],
        "top_n": top_n,
        "site_kinds": list(site_kinds),
        "representative_clusters": representative_clusters or {},
        "method": "GFN2-xTB via tblite 0.6.0",
    }
    for rec in ledger.query(kind="xtb_crosscheck", include_rejected=False):
        if rec.inputs == wanted:
            return rec
    return None


def _load_screening_candidates(csv_path: Optional[Path]) -> list:
    if csv_path is not None:
        return candidates_from_csv(csv_path)
    default_library = Path("data/candidates_library.csv")
    if default_library.exists():
        return candidates_from_csv(default_library)
    return EXAMPLE_CANDIDATES


def _parse_cellpar(text: Optional[str]) -> list[float] | None:
    if text is None:
        return None
    parts = [float(x.strip()) for x in text.split(",") if x.strip()]
    if len(parts) != 6:
        raise typer.BadParameter("cellpar must be six comma-separated values: a,b,c,alpha,beta,gamma")
    return parts


def _record_brief(rec: CalcRecord) -> dict[str, Any]:
    return {
        "record_hash": rec.id,
        "kind": rec.kind,
        "tier": str(getattr(rec.tier, "value", rec.tier)),
        "status": _status_value(rec),
        "checks_passed": sum(c.passed for c in rec.checks),
        "checks_total": len(rec.checks),
        "failed_checks": [c.model_dump(mode="json") for c in rec.checks if not c.passed],
        "inputs": rec.inputs,
        "uncertainty": rec.uncertainty,
    }


@app.command("candidates-score")
def candidates_score(csv_path: Optional[Path] = None, ledger: str = "state/ledger") -> None:
    candidates = _load_screening_candidates(csv_path)
    _emit(candidate_score_record(candidates), ledger)


@app.command("surface-build")
def surface_build(
    material: str = typer.Option(..., help="a-SiO2 or a-SiNx"),
    seed: Path = typer.Option(..., help="ASE-readable seed structure path"),
    target_density: float = typer.Option(..., help="Target OH or NHx density in nm^-2"),
    nh2_fraction: float = typer.Option(0.5, help="For a-SiNx, target NH2 fraction among NHx sites"),
    output_dir: str = "state/structures",
    ledger: str = "state/ledger",
) -> None:
    ratio = {"NH2": nh2_fraction, "NH": 1.0 - nh2_fraction} if material == "a-SiNx" else {}
    spec = SurfaceSpec(material=material, seed_structure_path=str(seed), target_termination_density_nm2=target_density, target_site_ratio=ratio, provenance={"cli": "surface-build"})
    _emit(build_surface_record(spec, output_dir=output_dir), ledger)


@surface_app.command("validate-seed")
def surface_validate_seed(
    material: str = typer.Option(..., help="a-SiO2 or a-SiNx"),
    seed: Path = typer.Option(..., help="ASE-readable seed structure path"),
    target_density: float = typer.Option(4.0, help="Target OH or NHx density in nm^-2"),
    seed_confidence: str = typer.Option("validated_proxy"),
    ledger: str = "state/ledger",
) -> None:
    spec = SurfaceSpec(material=material, seed_structure_path=str(seed), seed_confidence=seed_confidence, target_termination_density_nm2=target_density, provenance={"cli": "surface validate-seed"})
    _emit(validate_seed_record(spec), ledger)


@surface_app.command("crystal-search")
def surface_crystal_search(
    text: Optional[str] = typer.Option(None, help="Text query, e.g. quartz"),
    el1: Optional[str] = typer.Option(None, help="Required element 1, e.g. Si"),
    el2: Optional[str] = typer.Option(None, help="Required element 2, e.g. O"),
    el3: Optional[str] = typer.Option(None, help="Required element 3"),
    nel: Optional[int] = typer.Option(None, help="Exact number of elements"),
    formula: Optional[str] = typer.Option(None, help="COD formula query, e.g. Si O2"),
    sg: Optional[str] = typer.Option(None, help="Space-group filter"),
    a_min: Optional[float] = None,
    a_max: Optional[float] = None,
    b_min: Optional[float] = None,
    b_max: Optional[float] = None,
    c_min: Optional[float] = None,
    c_max: Optional[float] = None,
    gamma_min: Optional[float] = None,
    gamma_max: Optional[float] = None,
    max_results: int = typer.Option(25, min=1),
    output: Optional[Path] = typer.Option(None, help="Optional JSON output path"),
) -> None:
    elements = [el for el in (el1, el2, el3) if el]
    results, audit = search_cod_unit_cells(
        text=text,
        elements=elements,
        nel=nel,
        formula=formula,
        sg=sg,
        a_min=a_min,
        a_max=a_max,
        b_min=b_min,
        b_max=b_max,
        c_min=c_min,
        c_max=c_max,
        gamma_min=gamma_min,
        gamma_max=gamma_max,
        max_results=max_results,
    )
    payload = {"audit": audit, "results": [r.as_dict() for r in results]}
    if output:
        output.parent.mkdir(parents=True, exist_ok=True)
        output.write_text(json.dumps(payload, indent=2), encoding="utf-8")
    typer.echo(json.dumps(payload, indent=2))


@surface_app.command("crystal-build")
def surface_crystal_build(
    cod_id: Optional[str] = typer.Option(None, help="COD id to download and build from"),
    cif: Optional[Path] = typer.Option(None, help="Local CIF path instead of COD id"),
    repeat: str = typer.Option("1,1,1", help="Supercell repeat, e.g. 3,3,2"),
    target_density: Optional[float] = typer.Option(None, help="Optional target density in g/cm^3"),
    output_dir: Path = typer.Option(Path("data/processed/crystal_seed")),
    label: Optional[str] = typer.Option(None, help="Output filename stem"),
) -> None:
    if bool(cod_id) == bool(cif):
        raise typer.BadParameter("provide exactly one of --cod-id or --cif")
    if cod_id:
        metadata = build_supercell_from_cod(cod_id, repeat=repeat, target_density_g_cm3=target_density, output_dir=output_dir, label=label)
    else:
        assert cif is not None
        metadata = build_density_scaled_supercell(cif, repeat=repeat, target_density_g_cm3=target_density, output_dir=output_dir, label=label)
    typer.echo(json.dumps(metadata, indent=2))


@surface_app.command("visualize-cell")
def surface_visualize_cell(
    structure: Path = typer.Option(..., help="ASE-readable unit cell or supercell path, e.g. .cif/.extxyz/.xyz"),
    output: Optional[Path] = typer.Option(None, help="PNG output path; defaults to structure path with .png suffix"),
    title: Optional[str] = typer.Option(None, help="Optional plot title"),
    show_bonds: bool = typer.Option(True, help="Draw simple covalent-radius bond proxies"),
    show_cell: bool = typer.Option(False, help="Draw the simulation cell outline"),
    dpi: int = typer.Option(220, help="PNG resolution"),
    max_atoms: int = typer.Option(2000, help="Refuse rendering above this atom count"),
    style: str = typer.Option("ball-and-stick", help="Render style: ball-and-stick or inspection"),
    view: str = typer.Option("oblique", help="View for ball-and-stick: oblique, front, side, or top"),
    atom_scale: float = typer.Option(0.30, help="Ball radius scale for ball-and-stick rendering"),
    bond_width: float = typer.Option(5.0, help="Stick width in points for ball-and-stick rendering"),
) -> None:
    payload = render_structure_png(
        structure,
        output,
        title=title,
        show_bonds=show_bonds,
        show_cell=show_cell,
        dpi=dpi,
        max_atoms=max_atoms,
        style=style,
        view=view,
        atom_scale=atom_scale,
        bond_width=bond_width,
    )
    typer.echo(json.dumps(payload, indent=2))


@surface_app.command("build")
def surface_v2_build(
    material: str = typer.Option(..., help="a-SiO2 or a-SiNx"),
    seed: Path = typer.Option(..., help="ASE-readable seed structure path"),
    target_density: float = typer.Option(..., help="Target OH or NHx density in nm^-2"),
    nh2_fraction: float = typer.Option(0.5, help="For a-SiNx, target NH2 fraction among NHx sites"),
    preclean: Optional[str] = None,
    hydration: str = "unknown",
    anneal_T_K: Optional[float] = None,
    ald_process_T_K: Optional[float] = None,
    expose_sides: str = "top+bottom",
    process_md: bool = False,
    anneal_steps: int = 0,
    process_md_steps: int = 0,
    md_backend: str = "none",
    uma_checkpoint: Optional[Path] = None,
    output_dir: str = "state/structures",
    ledger: str = "state/ledger",
) -> None:
    ratio = {"NH2": nh2_fraction, "NH": 1.0 - nh2_fraction} if material == "a-SiNx" else {}
    condition = SurfaceCondition(preclean=preclean, hydration=hydration, anneal_T_K=anneal_T_K, ALD_process_T_K=ald_process_T_K, expose_sides=expose_sides, process_md_enabled=process_md)
    spec = SurfaceSpec(material=material, seed_structure_path=str(seed), target_termination_density_nm2=target_density, target_site_ratio=ratio, process_condition=condition, anneal_steps=anneal_steps, process_md_steps=process_md_steps, md_backend=md_backend, uma_checkpoint_path=str(uma_checkpoint) if uma_checkpoint else None, provenance={"cli": "surface build"})
    _emit(build_surface_record(spec, output_dir=output_dir), ledger)


@surface_app.command("classify")
def surface_classify(structure: Path = typer.Option(..., help="ASE-readable structure to classify"), ledger: str = "state/ledger") -> None:
    _emit(classify_surface_record(structure), ledger)


@surface_app.command("import-prepared")
def surface_import_prepared(
    material: str = typer.Option(..., help="a-SiO2 or a-SiNx"),
    structure: Path = typer.Option(..., help="ASE-readable already-prepared/relaxed surface structure"),
    output_dir: Optional[Path] = typer.Option(None, help="Optional directory for a normalized imported .extxyz copy"),
    cellpar: Optional[str] = typer.Option(None, help="Optional cell override a,b,c,alpha,beta,gamma; useful when .xyz lost lattice metadata"),
    expose_sides: str = typer.Option("top+bottom", help="top_only or top+bottom; top+bottom densities divide by both exposed faces"),
    target_density: Optional[float] = typer.Option(None, help="Optional target density for uncertainty metadata"),
    source_note: Optional[str] = typer.Option(None, help="Free-text provenance note for imported external surface"),
    ledger: str = "state/ledger",
) -> None:
    if material not in {"a-SiO2", "a-SiNx"}:
        raise typer.BadParameter("--material must be a-SiO2 or a-SiNx")
    if expose_sides not in {"top_only", "top+bottom"}:
        raise typer.BadParameter("--expose-sides must be top_only or top+bottom")
    _emit(
        import_prepared_surface_record(
            structure,
            material=material,
            output_dir=output_dir,
            cellpar=_parse_cellpar(cellpar),
            expose_sides=expose_sides,
            target_density_nm2=target_density,
            provenance={"cli": "surface import-prepared", "source_note": source_note} if source_note else {"cli": "surface import-prepared"},
        ),
        ledger,
    )


@surface_app.command("prepare-from-seed")
def surface_prepare_from_seed(
    material: str = typer.Option(..., help="a-SiO2 or a-SiNx"),
    seed: Path = typer.Option(..., help="Validated supercell/seed path, usually .extxyz from crystal-build"),
    target_density: float = typer.Option(..., help="Target OH or NHx density in nm^-2"),
    nh2_fraction: float = typer.Option(0.5, help="For a-SiNx, target NH2 fraction among NHx sites"),
    output_dir: Path = typer.Option(Path("state/surface_prepare/structures"), help="Directory for prepared surface structures and previews"),
    cluster_dir: Optional[Path] = typer.Option(None, help="Directory for representative clusters; defaults under output-dir"),
    ledger: str = "state/ledger",
    preview: bool = typer.Option(True, help="Render PNG preview of prepared surface"),
    extract_clusters: bool = typer.Option(True, help="Extract representative reactive-site clusters"),
) -> None:
    ratio = {"NH2": nh2_fraction, "NH": 1.0 - nh2_fraction} if material == "a-SiNx" else {}
    spec = SurfaceSpec(material=material, seed_structure_path=str(seed), target_termination_density_nm2=target_density, target_site_ratio=ratio, provenance={"cli": "surface prepare-from-seed"})
    led = Ledger(ledger)
    validation_record, validation_created = led.put(validate_seed_record(spec))
    build_record, build_created = led.put(build_surface_record(spec, output_dir=output_dir))
    report = SurfaceReport.model_validate(build_record.outputs["surface_report"])
    preview_payload = None
    if preview and report.structure_path:
        preview_path = output_dir / f"{report.surface_hash[:12]}_preview.png"
        preview_payload = render_structure_png(report.structure_path, preview_path, title=f"{material} prepared surface {report.surface_hash[:12]}")
    cluster_record = None
    cluster_created = None
    if extract_clusters:
        cluster_output = cluster_dir or (output_dir / "clusters")
        cluster_record, cluster_created = led.put(extract_representative_clusters_record(report, output_dir=cluster_output))
    payload = {
        "summary": "prepared surface from validated seed; inspect statuses before downstream MD/forecasting",
        "seed_validation": {
            "record_hash": validation_record.id,
            "created": validation_created,
            "status": _status_value(validation_record),
            "checks": [c.model_dump(mode="json") for c in validation_record.checks],
        },
        "surface_build": {
            "record_hash": build_record.id,
            "created": build_created,
            "status": _status_value(build_record),
            "surface_hash": report.surface_hash,
            "structure_path": report.structure_path,
            "material": report.material,
            "total_site_density_nm2": report.total_site_density_nm2,
            "site_class_counts": report.site_class_counts,
            "site_class_densities_nm2": report.site_class_densities_nm2,
            "spacing_stats_A": report.nearest_neighbor_spacing_stats_A,
            "fallback_reason": report.fallback_reason,
            "checks": [c.model_dump(mode="json") for c in build_record.checks],
        },
        "preview": preview_payload,
        "clusters": None
        if cluster_record is None
        else {
            "record_hash": cluster_record.id,
            "created": cluster_created,
            "status": _status_value(cluster_record),
            "representative_clusters": cluster_record.outputs.get("representative_clusters", {}),
            "checks": [c.model_dump(mode="json") for c in cluster_record.checks],
        },
        "next_safe_action": "build complementary GS/NGS surface; after both surface records are accepted, run asdkit screen-inhibitors with the two record hashes",
    }
    typer.echo(json.dumps(payload, indent=2))


@surface_app.command("anneal")
def surface_anneal(surface_record_hash: str, ledger: str = "state/ledger") -> None:
    rec = Ledger(ledger).get(surface_record_hash)
    report = SurfaceReport.model_validate(rec.outputs["surface_report"])
    _emit(anneal_surface_record(report), ledger)


@surface_app.command("md-process")
def surface_md_process(surface_record_hash: str, ledger: str = "state/ledger") -> None:
    rec = Ledger(ledger).get(surface_record_hash)
    report = SurfaceReport.model_validate(rec.outputs["surface_report"])
    ensemble = report.process_snapshot_ensemble
    checks = list(report.validation_results)
    if ensemble is None:
        checks.append(CheckResult(name="process_md_requested", passed=False, message="surface was built without process MD enabled"))
    status = RecordStatus.accepted if ensemble is not None and ensemble.accepted and all(c.passed for c in checks) else RecordStatus.suspect
    record = CalcRecord(kind="surface_md_process", tier="surface", inputs={"surface_hash": report.surface_hash}, outputs={"process_snapshot_ensemble": ensemble.model_dump(mode="json") if ensemble else None, "fallback_reason": report.fallback_reason}, checks=checks, status=status)
    _emit(record, ledger)


@surface_app.command("extract-clusters")
def surface_extract_clusters(
    surface_record_hash: str,
    output_dir: Path = typer.Option(Path("state/structures/clusters"), help="Directory for representative cluster files"),
    include_bridges: bool = typer.Option(True, help="Also extract accessible siloxane / imide bridge clusters"),
    exposure_band_A: float = typer.Option(3.0, help="Bridge anchors must lie within this distance of a slab face"),
    ledger: str = "state/ledger",
) -> None:
    rec = Ledger(ledger).get(surface_record_hash)
    report = SurfaceReport.model_validate(rec.outputs["surface_report"])
    _emit(extract_representative_clusters_record(report, output_dir=output_dir, include_bridges=include_bridges, exposure_band_A=exposure_band_A), ledger)


@app.command("ensemble")
def ensemble(surface_record_hashes: list[str] = typer.Argument(...), density_span: float = 0.25, points: int = 5, ledger: str = "state/ledger") -> None:
    led = Ledger(ledger)
    reports = []
    for h in surface_record_hashes:
        rec = led.get(h)
        reports.append(rec.outputs["surface_report"])
    _emit(ensemble_record([SurfaceReport.model_validate(r) for r in reports], density_span=density_span, points=points), ledger)


@app.command("xtb-crosscheck-finalists")
def xtb_crosscheck_finalists(top_n: int = 3, clusters_json: Optional[Path] = None, clusters_record: Optional[str] = None, ledger: str = "state/ledger") -> None:
    led = Ledger(ledger)
    representative_clusters = json.loads(clusters_json.read_text()) if clusters_json else {}
    if clusters_record:
        rec = led.get(clusters_record)
        representative_clusters |= rec.outputs.get("representative_clusters", {})
    led = Ledger(ledger)
    cached = _find_xtb_cache(led, top_n=top_n, site_kinds=("OH_isolated", "NH2", "NH"), representative_clusters=representative_clusters)
    if cached is not None:
        _emit(cached, ledger, created=False)
        return
    _emit(crosscheck_finalists(EXAMPLE_CANDIDATES, top_n=top_n, representative_clusters=representative_clusters), ledger)


@app.command("screen-inhibitors")
def screen_inhibitors(
    clusters_json: Optional[Path] = typer.Option(None, help="Form A: JSON with GS/NGS material+clusters maps"),
    surface_record_gs: Optional[str] = typer.Option(None, help="Form B: ledger hash of the GS (a-SiO2) surface_build record"),
    surface_record_ngs: Optional[str] = typer.Option(None, help="Form B: ledger hash of the NGS (a-SiNx) surface_build record"),
    csv_path: Optional[Path] = typer.Option(None, help="candidate CSV; defaults to data/candidates_library.csv when present"),
    top_n: int = typer.Option(8, min=1, help="Number of rule-ranked inhibitor candidates before mandatory Kim anchors are added"),
    ea_threshold: float = typer.Option(1.0, help="Kinetic gate threshold in eV"),
    margin_threshold: float = typer.Option(0.2, help="NGS-vs-GS kinetic preference required for selective verdict, eV"),
    temperature_K: float = typer.Option(423.15, help="Process temperature used in blocking-probability metadata"),
    n_images: int = typer.Option(8, min=2, help="Tier-1 bridge bond-scan images"),
    fmax: float = typer.Option(0.10, help="GFN2 relaxation force threshold for tier-1 scans"),
    max_steps: int = typer.Option(200, min=1, help="GFN2 optimizer steps for tier-1 relaxations"),
    barrier_mode: str = typer.Option("auto", help="auto=tier-1 only; reaction_path=tier-2 terminal DRC refinement"),
    refine_top_k: int = typer.Option(3, min=0, help="Number of ranked finalists to refine in reaction_path mode"),
    path_images: int = typer.Option(9, min=3, help="Tier-2 distinguished-coordinate path images"),
    path_fmax: float = typer.Option(0.10, help="Tier-2 path relaxation force threshold"),
    path_max_steps: int = typer.Option(120, min=1, help="Tier-2 optimizer steps per path image"),
    max_atoms_per_cluster: int = typer.Option(120, min=2, help="Skip clusters larger than this atom count"),
    include_bridges: bool = typer.Option(True, help="When extracting from surface records, include accessible bridge clusters"),
    smoke: bool = typer.Option(False, help="Use reduced settings for import/smoke checks; still invokes xTB if run"),
    cluster_dir: Optional[Path] = typer.Option(None, help="Directory for extracted clusters; defaults under state/structures/clusters"),
    ledger: str = "state/ledger",
) -> None:
    from asdkit.energetics.inhibitor_screen import ScreenConfig, screen_inhibitors_record, surface_input_from_reports

    if barrier_mode not in {"auto", "reaction_path"}:
        raise typer.BadParameter("--barrier-mode must be 'auto' or 'reaction_path'")

    led = Ledger(ledger)
    if clusters_json is not None:
        surface_input = json.loads(clusters_json.read_text())
    elif surface_record_gs and surface_record_ngs:
        gs_rec = led.get(surface_record_gs)
        ngs_rec = led.get(surface_record_ngs)
        gs_report = SurfaceReport.model_validate(gs_rec.outputs["surface_report"])
        ngs_report = SurfaceReport.model_validate(ngs_rec.outputs["surface_report"])
        root = cluster_dir or Path("state/structures/clusters")
        gs_clusters, _ = led.put(extract_representative_clusters_record(gs_report, output_dir=root / "gs", include_bridges=include_bridges))
        ngs_clusters, _ = led.put(extract_representative_clusters_record(ngs_report, output_dir=root / "ngs", include_bridges=include_bridges))
        surface_input = surface_input_from_reports(
            gs_report.model_dump(mode="json"),
            ngs_report.model_dump(mode="json"),
            gs_clusters.outputs.get("representative_clusters", {}),
            ngs_clusters.outputs.get("representative_clusters", {}),
        )
        surface_input["_surface_record_statuses"] = {"GS": _status_value(gs_rec), "NGS": _status_value(ngs_rec)}
        surface_input["_surface_record_hashes"] = {"GS": surface_record_gs, "NGS": surface_record_ngs}
    else:
        raise typer.BadParameter("provide --clusters-json OR both --surface-record-gs and --surface-record-ngs")

    candidates = _load_screening_candidates(csv_path)
    cfg = ScreenConfig(
        top_n=top_n,
        n_images=n_images,
        fmax=fmax,
        max_steps=max_steps,
        ea_threshold_eV=ea_threshold,
        margin_threshold_eV=margin_threshold,
        T_K=temperature_K,
        max_atoms_per_cluster=max_atoms_per_cluster,
        smoke=smoke,
        barrier_mode=barrier_mode,  # type: ignore[arg-type]
        refine_top_k=refine_top_k,
        path_images=path_images,
        path_fmax=path_fmax,
        path_max_steps=path_max_steps,
    )
    _emit(screen_inhibitors_record(candidates, surface_input, cfg=cfg), ledger)


@app.command("forecast-from-screen")
def forecast_from_screen(
    screen_record_hash: str = typer.Argument(..., help="ledger hash of an inhibitor_screen record"),
    candidate_id: Optional[str] = typer.Option(None, help="candidate verdict to forecast; defaults to screen top_candidate"),
    gs_final_thickness_A: float = typer.Option(100.0, help="Forecast endpoint; 100 A = 10 nm"),
    ledger: str = "state/ledger",
) -> None:
    led = Ledger(ledger)
    screen_rec = led.get(screen_record_hash)
    if screen_rec.kind != "inhibitor_screen":
        raise typer.BadParameter("screen_record_hash must point to an inhibitor_screen record")
    verdicts = [SelectivityVerdict.model_validate(v) for v in screen_rec.outputs.get("selectivity_verdicts", [])]
    wanted = candidate_id or screen_rec.outputs.get("top_candidate")
    verdict = next((v for v in verdicts if v.candidate_id == wanted), None)
    if verdict is None:
        raise typer.BadParameter(f"candidate {wanted!r} not found in inhibitor_screen record")
    reactive_records = [r for r in verdict.ngs.site_records if r.site_kind not in {"siloxane_bridge", "bridge_O"}]
    ngs_densities = {r.site_kind: float(r.site_density_nm2 or 0.0) for r in reactive_records if (r.site_density_nm2 or 0.0) > 0.0}
    if not ngs_densities:
        raise typer.BadParameter("screen record lacks NGS reactive-site densities; run screen-inhibitors from surface records, not density-free clusters_json")
    blocking = {k: float(v) for k, v in verdict.ngs.site_blocking_probabilities.items() if k in ngs_densities}
    gs_ref = screen_rec.inputs.get("gs", {}).get("surface_hash") or verdict.gs_material
    ngs_ref = screen_rec.inputs.get("ngs", {}).get("surface_hash") or verdict.ngs_material
    record = forecast_record(
        candidate_id=verdict.candidate_id,
        gs_surface=gs_ref,
        ngs_surface=ngs_ref,
        ngs_site_densities_nm2=ngs_densities,
        blocking_probabilities=blocking,
        gs_final_thickness_A=gs_final_thickness_A,
        provenance_hashes=[screen_record_hash],
    )
    extra_checks = list(record.checks) + [
        CheckResult(name="screen_record_accepted", passed=screen_rec.status == RecordStatus.accepted, message=f"screen record status={_status_value(screen_rec)}"),
        CheckResult(name="ngs_reactive_densities_present", passed=bool(ngs_densities), message=f"NGS densities used: {ngs_densities}"),
    ]
    status = RecordStatus.rejected if not ngs_densities else (RecordStatus.suspect if any(not c.passed for c in extra_checks) else record.status)
    record = record.model_copy(update={"inputs": record.inputs | {"screen_record_hash": screen_record_hash, "source_verdict_candidate_id": verdict.candidate_id}, "checks": extra_checks, "status": status})
    _emit(record, ledger)


@app.command("forecast")
def forecast(candidate_id: str = "DMATMS", density: float = 4.0, nh2_fraction: float = 0.5, nh2_blocking: float = 0.85, nh_blocking: float = 0.75, ledger: str = "state/ledger") -> None:
    _emit(
        forecast_record(
            candidate_id=candidate_id,
            gs_surface="cli_sio2",
            ngs_surface="cli_sinx",
            ngs_site_densities_nm2={"NH2": density * nh2_fraction, "NH": density * (1 - nh2_fraction)},
            blocking_probabilities={"NH2": nh2_blocking, "NH": nh_blocking},
        ),
        ledger,
    )


@app.command("prompt-baseline")
def prompt_baseline(ledger: str = "state/ledger") -> None:
    _emit(prompt_baseline_record(), ledger)


@app.command("sweep")
def sweep(candidate_id: str = "DMATMS", ledger: str = "state/ledger") -> None:
    _emit(
        contour_record(
            candidate_id=candidate_id,
            surface_ensemble_id="cli_grid",
            sin_site_density_values=[2.0, 3.0, 4.0, 5.0, 6.0],
            nh2_fraction_values=[0.0, 0.25, 0.5, 0.75, 1.0],
            nh2_blocking=0.9,
            nh_blocking=0.75,
        ),
        ledger,
    )


@app.command("check")
def check(record_hash: str, ledger: str = "state/ledger") -> None:
    rec = Ledger(ledger).get(record_hash)
    typer.echo(json.dumps(_record_brief(rec) | {"checks": [c.model_dump(mode="json") for c in rec.checks]}, indent=2))


@app.command("explain")
def explain(record_hash: str, ledger: str = "state/ledger") -> None:
    led = Ledger(ledger)
    rec = led.get(record_hash)
    provenance = []
    for h in rec.outputs.get("selectivity_forecast", {}).get("provenance_hashes", []) + rec.outputs.get("attainability_contour", {}).get("provenance_hashes", []):
        try:
            provenance.append(_record_brief(led.get(h)))
        except FileNotFoundError:
            provenance.append({"record_hash": h, "status": "missing from local ledger"})
    typer.echo(json.dumps(_record_brief(rec) | {"outputs": rec.outputs, "provenance_records": provenance}, indent=2))


@app.command("report")
def report(ledger: str = "state/ledger", output: Path = Path("state/reports/layer1_report.md")) -> None:
    path = render_markdown_report(Ledger(ledger), output)
    typer.echo(str(path))


@app.command("audit")
def audit(report_path: Path, ledger: str = "state/ledger") -> None:
    checks = audit_report_hashes(report_path, Ledger(ledger))
    typer.echo(json.dumps({"checks": [c.model_dump(mode="json") for c in checks], "passed": all(c.passed for c in checks)}, indent=2))


if __name__ == "__main__":
    app()
