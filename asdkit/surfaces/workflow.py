from __future__ import annotations

"""Generic surface-builder orchestration skeleton.

The builder is intentionally callback-driven in this refactor pass: Kim remains a
compatibility wrapper, while new presets can provide the same seed → dynamics →
cleave → terminate → validate → classify stages without putting Kim constants in
core architecture.
"""

from dataclasses import dataclass, field, replace
from pathlib import Path
from typing import Any, Callable, Literal, Protocol

from ase import Atoms

from asdkit.surfaces.restarts import DEFAULT_RESTART_SNAPSHOT_INTERVAL_STEPS
from asdkit.surfaces.validation import phase_sanity_report

DEFAULT_LANGEVIN_TAU_FS = 1000.0
MIN_LANGEVIN_TAU_FS = 500.0
MAX_LANGEVIN_TAU_FS = 5000.0
TARGET_THERMOSTAT_COUPLINGS_PER_PHASE = 10.0
MIN_TIMESTEP_MULTIPLE_FOR_TAU = 20.0


def suggest_langevin_friction_timescale_fs(
    duration_ps: float | None,
    *,
    timestep_fs: float = 0.25,
    default_tau_fs: float = DEFAULT_LANGEVIN_TAU_FS,
    min_tau_fs: float = MIN_LANGEVIN_TAU_FS,
    max_tau_fs: float = MAX_LANGEVIN_TAU_FS,
    target_couplings_per_phase: float = TARGET_THERMOSTAT_COUPLINGS_PER_PHASE,
) -> float:
    """Suggest Langevin damping time from a phase duration.

    The heuristic aims for roughly ten thermostat damping times within a finite
    MD phase, clipped to a conservative 0.5--5 ps window and never below 20 MD
    timesteps.  If no duration is known, use the short-phase-safe 1 ps default
    from the Layer-1 Kim branch.
    """

    if duration_ps is None or duration_ps <= 0 or target_couplings_per_phase <= 0:
        tau = float(default_tau_fs)
    else:
        tau = float(duration_ps) * 1000.0 / float(target_couplings_per_phase)
    tau = max(float(min_tau_fs), min(float(max_tau_fs), tau))
    tau = max(tau, float(timestep_fs) * MIN_TIMESTEP_MULTIPLE_FOR_TAU)
    return float(tau)


@dataclass(frozen=True)
class DynamicsPhase:
    name: str
    temperature_K: float | None = None
    duration_ps: float | None = None
    max_steps: int = 0
    backend: Literal["none", "uma", "lj_smoke"] = "none"
    timestep_fs: float = 0.5
    friction_timescale_fs: float | None = None
    snapshot_interval_steps: int = DEFAULT_RESTART_SNAPSHOT_INTERVAL_STEPS
    restart_logging: bool = True
    notes: str | None = None

    def suggested_friction_timescale_fs(self) -> float:
        return suggest_langevin_friction_timescale_fs(self.duration_ps, timestep_fs=self.timestep_fs)

    def with_suggested_friction(self) -> "DynamicsPhase":
        if self.temperature_K is not None and self.temperature_K <= 0:
            return self
        if self.friction_timescale_fs is not None:
            return self
        return replace(self, friction_timescale_fs=self.suggested_friction_timescale_fs())


@dataclass(frozen=True)
class DynamicsSchedule:
    phases: tuple[DynamicsPhase, ...] = ()

    @classmethod
    def static(cls) -> "DynamicsSchedule":
        return cls(phases=())

    def with_suggested_friction(self) -> "DynamicsSchedule":
        return DynamicsSchedule(phases=tuple(phase.with_suggested_friction() for phase in self.phases))


@dataclass(frozen=True)
class CleavageSpec:
    axis: Literal["x", "y", "z"] = "z"
    vacuum_A: float = 15.0
    cleavages_per_bulk: int = 1
    plane_policy: Literal["random", "oxygen_near", "fixed_fractional"] = "random"
    fixed_fractional: float | None = None


@dataclass(frozen=True)
class TerminationSpec:
    material: str
    rule_set: str = "kim"
    sanity_min_nonbonded_A: float = 1.0
    parameters: dict[str, Any] = field(default_factory=dict)


@dataclass(frozen=True)
class ValidationPolicy:
    min_pair_A: float = 0.55
    passivation_min_nonbonded_A: float | None = 1.0
    max_z_span_A: float | None = None
    max_cell_z_ratio: float | None = None
    coordination_elements: tuple[str, ...] = ("Si", "O", "N", "H")


@dataclass(frozen=True)
class SurfaceBuildSpec:
    preset: str | None
    material: str
    composition: dict[str, int]
    density_g_cm3: float | None
    seed: dict[str, Any]
    dynamics: DynamicsSchedule = field(default_factory=DynamicsSchedule.static)
    cleavage: CleavageSpec = field(default_factory=CleavageSpec)
    termination: TerminationSpec | None = None
    validation: ValidationPolicy = field(default_factory=ValidationPolicy)
    classification: str = "generic"
    n_bulks: int = 1
    random_seed: int = 0
    provenance: dict[str, Any] = field(default_factory=dict)


@dataclass
class SurfaceBuildResult:
    spec: SurfaceBuildSpec
    surfaces: list[Atoms]
    rows: list[dict[str, Any]] = field(default_factory=list)
    validation_reports: list[dict[str, Any]] = field(default_factory=list)
    messages: list[str] = field(default_factory=list)
    output_dir: Path | None = None


class SeedBuilder(Protocol):
    def __call__(self, spec: SurfaceBuildSpec, bulk_index: int) -> Atoms: ...


class DynamicsRunner(Protocol):
    def __call__(self, atoms: Atoms, spec: SurfaceBuildSpec, phase: DynamicsPhase, bulk_index: int) -> Atoms: ...


class Cleaver(Protocol):
    def __call__(self, atoms: Atoms, spec: SurfaceBuildSpec, bulk_index: int, cleavage_index: int) -> tuple[Atoms, dict[str, Any]]: ...


class Terminator(Protocol):
    def __call__(self, atoms: Atoms, spec: SurfaceBuildSpec) -> tuple[Atoms, dict[str, Any]]: ...


class Classifier(Protocol):
    def __call__(self, atoms: Atoms, spec: SurfaceBuildSpec) -> dict[str, Any]: ...


@dataclass
class SurfaceBuilder:
    seed_builder: SeedBuilder
    dynamics_runner: DynamicsRunner | None = None
    cleaver: Cleaver | None = None
    terminator: Terminator | None = None
    classifier: Classifier | None = None

    def _validate(self, atoms: Atoms, spec: SurfaceBuildSpec, phase: str) -> dict[str, Any]:
        policy = spec.validation
        return phase_sanity_report(
            atoms,
            phase=phase,
            min_pair_A=policy.min_pair_A,
            min_nonbonded_A=policy.passivation_min_nonbonded_A,
            max_z_span_A=policy.max_z_span_A,
            max_cell_z_ratio=policy.max_cell_z_ratio,
            coordination_elements=policy.coordination_elements,
        )

    def build(self, spec: SurfaceBuildSpec, *, output_dir: str | Path | None = None) -> SurfaceBuildResult:
        surfaces: list[Atoms] = []
        rows: list[dict[str, Any]] = []
        reports: list[dict[str, Any]] = []
        messages: list[str] = []
        for bulk_index in range(spec.n_bulks):
            atoms = self.seed_builder(spec, bulk_index)
            reports.append(self._validate(atoms, spec, f"bulk_seed[{bulk_index}]"))
            if self.dynamics_runner is not None:
                for phase in spec.dynamics.phases:
                    atoms = self.dynamics_runner(atoms, spec, phase, bulk_index)
                    reports.append(self._validate(atoms, spec, f"dynamics:{phase.name}[{bulk_index}]"))
            n_cleavages = max(1, int(spec.cleavage.cleavages_per_bulk))
            for cleavage_index in range(n_cleavages):
                slab = atoms.copy()
                cleave_meta: dict[str, Any] = {}
                if self.cleaver is not None:
                    slab, cleave_meta = self.cleaver(atoms, spec, bulk_index, cleavage_index)
                reports.append(self._validate(slab, spec, f"cleave[{bulk_index},{cleavage_index}]"))
                term_meta: dict[str, Any] = {}
                if self.terminator is not None:
                    slab, term_meta = self.terminator(slab, spec)
                    reports.append(self._validate(slab, spec, f"termination[{bulk_index},{cleavage_index}]"))
                cls: dict[str, Any] = {}
                if self.classifier is not None:
                    cls = self.classifier(slab, spec)
                surfaces.append(slab)
                rows.append({"bulk_index": bulk_index, "cleavage_index": cleavage_index, "cleavage": cleave_meta, "termination": term_meta, "classification": cls})
        return SurfaceBuildResult(spec=spec, surfaces=surfaces, rows=rows, validation_reports=reports, messages=messages, output_dir=None if output_dir is None else Path(output_dir))
