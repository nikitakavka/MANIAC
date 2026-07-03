from __future__ import annotations

from datetime import datetime, timezone
from enum import Enum
from typing import Any, Literal

from pydantic import BaseModel, ConfigDict, Field, field_validator


class RecordStatus(str, Enum):
    accepted = "accepted"
    suspect = "suspect"
    rejected = "rejected"


class CalcTier(str, Enum):
    rules = "rules"
    literature = "literature"
    xtb = "xtb"
    kinetic = "kinetic"
    surface = "surface"
    report = "report"


class ReactionState(str, Enum):
    physisorbed = "physisorbed"
    transition = "transition"
    chemisorbed = "chemisorbed"


class CheckResult(BaseModel):
    model_config = ConfigDict(extra="forbid")

    name: str
    passed: bool
    message: str = ""
    value: float | str | None = None


class SurfaceCondition(BaseModel):
    model_config = ConfigDict(extra="forbid")

    preclean: str | None = None
    hydration: Literal["dry", "ambient", "wet", "unknown"] = "unknown"
    ambient_exposure: bool = False
    preparation_T_K: float | None = Field(default=None, gt=0)
    anneal_T_K: float | None = Field(default=None, gt=0)
    ALD_process_T_K: float | None = Field(default=None, gt=0)
    expose_sides: Literal["top_only", "top+bottom"] = "top+bottom"
    confidence_policy: Literal["accepted", "suspect_allowed", "reject_strict"] = "suspect_allowed"
    process_md_enabled: bool = False
    notes: str | None = None


class SurfaceSpec(BaseModel):
    model_config = ConfigDict(extra="forbid")

    material: Literal["a-SiO2", "a-SiNx"]
    mode: Literal["atomistic_seed", "ensemble_from_built_surface"] = "atomistic_seed"
    seed_structure_path: str | None = None
    seed_source_doi: str | None = None
    seed_confidence: Literal["literature_amorphous", "validated_proxy", "lower_confidence_crystalline_proxy", "site_population_floor"] = "validated_proxy"
    target_termination_density_nm2: float = Field(gt=0)
    target_site_ratio: dict[str, float] = Field(default_factory=dict)
    target_min_spacing_A: float | None = Field(default=None, gt=0)
    density_tolerance_nm2: float = Field(default=0.75, ge=0)
    vacuum_A: float = Field(default=15.0, ge=0)
    random_seed: int = 0
    process_condition: SurfaceCondition = Field(default_factory=SurfaceCondition)
    anneal_steps: int = Field(default=0, ge=0)
    process_md_steps: int = Field(default=0, ge=0)
    md_backend: Literal["none", "uma", "lj_smoke"] = "none"
    uma_checkpoint_path: str | None = None
    md_timestep_fs: float = Field(default=0.5, gt=0)
    md_snapshot_interval: int = Field(default=5, ge=1)
    md_loss_threshold_fraction: float = Field(default=0.05, ge=0, le=1)
    provenance: dict[str, Any] = Field(default_factory=dict)


class KimSurfaceWorkflowSpec(BaseModel):
    """Kim-protocol native amorphous surface workflow with no endpoint-density target.

    Site populations are emergent from composition, density, cleavage,
    passivation, anneal/relax, and classification. MD timing fields record Kim's
    protocol in ps/K; practical executions may shorten steps for smoke tests.
    """

    model_config = ConfigDict(extra="forbid")

    material: Literal["SiO2", "SiNx", "SiON"]
    composition: dict[str, int] = Field(default_factory=dict)
    density_g_cm3: float | None = Field(default=None, gt=0)
    n_bulks: int = Field(default=3, ge=1)
    cleavages_per_bulk: int = Field(default=2, ge=1)
    vacuum_A: float = Field(default=15.0, ge=0)
    random_seed: int = 0
    md_backend: Literal["none", "uma", "lj_smoke"] = "uma"
    uma_checkpoint_path: str | None = None
    md_timestep_fs: float = Field(default=0.25, gt=0)
    md_friction_timescale_fs: float = Field(
        default=1000.0,
        gt=0,
        description="Langevin damping timescale tau in fs; gamma=1/tau. Default 1 ps is short enough for few-ps melt/quench phases.",
    )
    pre_melt_T_K: float | None = Field(default=None, gt=0)
    melt_T_K: float | None = Field(default=None, gt=0)
    melt_ps: float | None = Field(default=None, ge=0)
    quench_ps: float | None = Field(default=None, ge=0)
    anneal_T_K: float = Field(default=1000.0, gt=0)
    anneal_ps: float = Field(default=5.0, ge=0)
    final_quench_ps: float = Field(default=5.0, ge=0)
    max_md_steps_per_phase: int = Field(default=0, ge=0)
    final_relax_steps: int = Field(default=0, ge=0)
    pre_anneal_relax_steps: int = Field(default=50, ge=0)
    process_md_steps: int = Field(default=0, ge=0)
    process_md_snapshot_interval: int = Field(default=5, ge=1)
    defer_snapshot_analysis: bool = False
    inhibitor_footprint_radius_A: float = Field(default=3.0, gt=0)
    persistence_threshold: float = Field(default=0.8, ge=0, le=1)
    expose_sides: Literal["top_only", "top+bottom"] = "top+bottom"
    remove_isolated_n2: bool = True
    label: str = "Kim-protocol UMA-native"
    provenance: dict[str, Any] = Field(default_factory=dict)


class PreparedSurface(BaseModel):
    model_config = ConfigDict(extra="forbid")

    surface_hash: str
    material: Literal["a-SiO2", "a-SiNx"]
    structure_hash: str
    structure_path: str | None = None
    process_condition: SurfaceCondition = Field(default_factory=SurfaceCondition)
    static_site_counts: dict[str, int] = Field(default_factory=dict)
    static_site_densities_nm2: dict[str, float] = Field(default_factory=dict)
    accepted_for_forecast: bool = True
    fallback_reason: str | None = None


class ProcessSnapshotEnsemble(BaseModel):
    model_config = ConfigDict(extra="forbid")

    ensemble_hash: str
    source_surface_hash: str
    accepted: bool
    n_snapshots: int = Field(ge=0)
    process_T_K: float | None = Field(default=None, gt=0)
    average_site_density_nm2: float | None = Field(default=None, ge=0)
    density_variance_nm4: float | None = Field(default=None, ge=0)
    termination_survival_fraction: float | None = Field(default=None, ge=0, le=1)
    site_persistence: dict[str, float] = Field(default_factory=dict)
    fallback_reason: str | None = None
    snapshot_hashes: list[str] = Field(default_factory=list)
    snapshot_paths: list[str] = Field(default_factory=list)
    snapshot_velocity_paths: list[str] = Field(default_factory=list)
    snapshot_steps: list[int] = Field(default_factory=list)
    restart_manifest_path: str | None = None


class SurfaceReport(BaseModel):
    model_config = ConfigDict(extra="forbid")

    surface_hash: str
    structure_hash: str
    material: Literal["a-SiO2", "a-SiNx"]
    slab_area_nm2: float = Field(gt=0)
    total_site_density_nm2: float = Field(ge=0)
    site_class_counts: dict[str, int]
    site_class_densities_nm2: dict[str, float]
    nearest_neighbor_spacing_stats_A: dict[str, float | None]
    spacing_clustering_index: float | None = None
    process_condition: SurfaceCondition = Field(default_factory=SurfaceCondition)
    prepared_surface: PreparedSurface | None = None
    process_snapshot_ensemble: ProcessSnapshotEnsemble | None = None
    target_termination_density_nm2: float | None = Field(default=None, ge=0)
    density_drift_after_anneal_nm2: float | None = None
    termination_survival_fraction: float | None = Field(default=None, ge=0, le=1)
    seed_quality: str = "unchecked"
    seed_quality_checks: list[CheckResult] = Field(default_factory=list)
    seed_metrics: dict[str, Any] = Field(default_factory=dict)
    spacing_plausibility: str = "unchecked"
    fallback_reason: str | None = None
    representative_clusters: dict[str, str] = Field(default_factory=dict)
    calibration_actions: list[str] = Field(default_factory=list)
    validation_results: list[CheckResult] = Field(default_factory=list)
    uncertainty_notes: list[str] = Field(default_factory=list)
    density_uncertainty_nm2: float | None = Field(default=None, ge=0)
    spacing_uncertainty_A: float | None = Field(default=None, ge=0)
    persistence_uncertainty: float | None = Field(default=None, ge=0)
    structure_path: str | None = None


class SurfaceEnsembleSpec(BaseModel):
    model_config = ConfigDict(extra="forbid")

    anchor_surface_hashes: list[str]
    sweep_ranges: dict[str, tuple[float, float, int]]
    grid_definition: dict[str, Any] = Field(default_factory=dict)
    provenance_hashes: list[str] = Field(default_factory=list)


class SiteClass(BaseModel):
    model_config = ConfigDict(extra="forbid")

    id: str
    kind: str
    density_per_nm2: float = Field(ge=0)
    count: int | None = Field(default=None, ge=0)
    surface_hash: str | None = None
    ensemble_id: str | None = None
    representative_atom_index: int | None = None
    representative_cluster_path: str | None = None
    spacing_stats_A: dict[str, float | None] = Field(default_factory=dict)
    persistence_probability: float | None = Field(default=None, ge=0, le=1)
    density_uncertainty_nm2: float | None = Field(default=None, ge=0)
    spacing_uncertainty_A: float | None = Field(default=None, ge=0)
    energy_prior_mean_eV: float | None = None
    energy_prior_sigma_eV: float | None = None
    xtb_crosscheck_eV: float | None = None


class Candidate(BaseModel):
    model_config = ConfigDict(extra="forbid")

    id: str
    name: str
    smiles: str
    role: Literal["inhibitor", "precursor", "co_reagent"] = "inhibitor"
    head_groups: list[str] = Field(default_factory=list)
    source_note: str
    source_doi: str | None = None
    volatility_note: str | None = None
    footprint_A2: float | None = Field(default=None, ge=0)
    rule_score: float | None = None
    score_components: dict[str, float] = Field(default_factory=dict)


class EnergyPrior(BaseModel):
    model_config = ConfigDict(extra="forbid")

    candidate_id: str
    site_kind: str
    mean_eV: float
    sigma_eV: float = Field(gt=0)
    source_note: str
    source_doi: str | None = None


class CalcRecord(BaseModel):
    model_config = ConfigDict(extra="forbid")

    id: str = ""
    kind: str
    tier: CalcTier | str
    inputs: dict[str, Any]
    outputs: dict[str, Any]
    uncertainty: dict[str, Any] = Field(default_factory=dict)
    checks: list[CheckResult] = Field(default_factory=list)
    status: RecordStatus = RecordStatus.accepted
    code_version: str = "asdkit-0.1.0"
    created_at: str = Field(default_factory=lambda: datetime.now(timezone.utc).isoformat())


class SelectivityForecast(BaseModel):
    model_config = ConfigDict(extra="forbid")

    candidate_id: str
    gs_surface: str
    ngs_surface: str
    thickness_GS_A: list[float]
    thickness_NGS_A: list[float]
    selectivity: list[float]
    s_at_10nm: float
    ci_low: float | None = None
    ci_high: float | None = None
    params_used: dict[str, Any]
    provenance_hashes: list[str] = Field(default_factory=list)

    @field_validator("selectivity")
    @classmethod
    def selectivity_in_bounds(cls, values: list[float]) -> list[float]:
        if any(v < -1.0 or v > 1.0 for v in values):
            raise ValueError("selectivity values must lie in [-1, 1]")
        return values


class AttainabilityContour(BaseModel):
    model_config = ConfigDict(extra="forbid")

    candidate_ids: list[str]
    surface_ensemble_id: str
    target: str = "S >= 0.90 at Thk_GS = 10 nm"
    grid_axes: dict[str, list[float]]
    contour_values: list[list[float]]
    provenance_hashes: list[str] = Field(default_factory=list)


class ReactionEnergetics(BaseModel):
    """Kim three-state reactivity result for one (candidate, site) pair.

    Energies are GFN2-xTB (tblite), not DFT. delta_Er is a fragment reaction
    energy; Ea_proxy is a cheap surrogate for the Kim CI-NEB barrier (bond_scan
    for bridge cleavage, calibrated BEP for terminal ligand exchange).
    """

    model_config = ConfigDict(extra="forbid")

    e_phys_eV: float | None = None
    e_chem_eV: float | None = None
    e_ts_proxy_eV: float | None = None
    delta_Er_eV: float | None = None
    Ea_proxy_eV: float | None = None
    barrier_method: Literal["bond_scan", "bep_endpoint", "drc_scan", "neb_cineb", "failed"] = "failed"
    phys_converged: bool = False
    chem_converged: bool = False
    byproduct: str | None = None
    reaction_template: Literal["ligand_exchange", "bridge_cleave", "bridge_swap"]
    reaction_path_energies: list[float] | None = None
    reaction_path_n_images: int | None = None
    reaction_path_converged: bool | None = None


class SiteReactivityRecord(BaseModel):
    model_config = ConfigDict(extra="forbid")

    candidate_id: str
    surface_role: Literal["GS", "NGS"]
    material: str
    site_kind: str
    site_cluster_path: str | None = None
    site_density_nm2: float | None = None
    energetics: ReactionEnergetics
    thermo_gate_pass: bool
    kinetic_gate_pass: bool
    blocking_probability: float = Field(ge=0, le=1)
    literature_prior: EnergyPrior | None = None
    prior_sign_agrees: bool | None = None
    status: RecordStatus = RecordStatus.accepted
    notes: list[str] = Field(default_factory=list)


class SurfaceReactivity(BaseModel):
    model_config = ConfigDict(extra="forbid")

    candidate_id: str
    surface_role: Literal["GS", "NGS"]
    material: str
    site_records: list[SiteReactivityRecord] = Field(default_factory=list)
    reacts: bool = False
    unblocked_bridge_kinds: list[str] = Field(default_factory=list)
    site_blocking_probabilities: dict[str, float] = Field(default_factory=dict)


class SelectivityVerdict(BaseModel):
    model_config = ConfigDict(extra="forbid")

    candidate_id: str
    gs_material: str
    ngs_material: str
    reacts_on_NGS: bool
    inert_on_GS: bool
    selective: bool
    selectivity_margin_eV: float
    ngs: SurfaceReactivity
    gs: SurfaceReactivity
    rank: int | None = None
    status: RecordStatus = RecordStatus.accepted
    provenance_hashes: list[str] = Field(default_factory=list)
