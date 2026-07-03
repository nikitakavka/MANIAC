from __future__ import annotations

"""Named surface-builder presets.

Presets are the bridge from literature protocols (Kim, future SiN/SiON recipes)
to the generic ``SurfaceBuildSpec``.  Compatibility wrappers may still convert a
preset into their legacy schema while tests and CLIs migrate incrementally.
"""

from typing import Any

from asdkit.core.schemas import KimSurfaceWorkflowSpec
from asdkit.surfaces.workflow import CleavageSpec, DynamicsPhase, DynamicsSchedule, SurfaceBuildSpec, TerminationSpec, ValidationPolicy

KIM_SIO2_COD1011172_PRESET = "kim_sio2_cod1011172"
KIM_SIO2_COMPOSITION = {"Si": 54, "O": 108}
KIM_SION_COMPOSITION = {"Si": 72, "O": 8, "N": 80}


def kim_sio2_cod1011172(*, md_backend: str = "none", max_md_steps_per_phase: int = 0, pre_anneal_relax_steps: int = 50, process_md_steps: int = 0, random_seed: int = 0) -> SurfaceBuildSpec:
    """Kim-style SiO2 benchmark as a generic surface-builder spec.

    The preset intentionally records Kim's published schedule while the default
    execution remains static/no-GPU for tests and short refactor runs.
    """

    dynamics = DynamicsSchedule(
        phases=(
            DynamicsPhase("pre_melt", temperature_K=6000.0, max_steps=max_md_steps_per_phase, backend=md_backend, timestep_fs=0.25, notes="Kim: pre-melt before 3000 K melt"),
            DynamicsPhase("melt", temperature_K=3000.0, duration_ps=10.0, max_steps=max_md_steps_per_phase, backend=md_backend, timestep_fs=0.25),
            DynamicsPhase("quench", temperature_K=1500.0, duration_ps=15.0, max_steps=max_md_steps_per_phase, backend=md_backend, timestep_fs=0.25),
            DynamicsPhase("pre_anneal_relax", temperature_K=0.0, max_steps=pre_anneal_relax_steps, backend=md_backend, timestep_fs=0.25),
            DynamicsPhase("anneal", temperature_K=1000.0, duration_ps=5.0, max_steps=max_md_steps_per_phase, backend=md_backend, timestep_fs=0.25),
            DynamicsPhase("final_quench", temperature_K=0.0, duration_ps=5.0, max_steps=0, backend="none", timestep_fs=0.25),
            DynamicsPhase("process_md", temperature_K=473.0, max_steps=process_md_steps, backend=md_backend, timestep_fs=0.25),
        )
    ).with_suggested_friction()
    return SurfaceBuildSpec(
        preset=KIM_SIO2_COD1011172_PRESET,
        material="SiO2",
        composition=dict(KIM_SIO2_COMPOSITION),
        density_g_cm3=2.2,
        seed={
            "kind": "crystal_supercell",
            "source_database": "Crystallography Open Database",
            "cod_id": "1011172",
            "starting_crystal": "alpha-quartz",
            "repeat": (3, 3, 2),
            "confidence": "Kim-style proxy unless exact Kim amorphous structures are supplied",
        },
        dynamics=dynamics,
        cleavage=CleavageSpec(axis="z", vacuum_A=15.0, cleavages_per_bulk=2, plane_policy="random"),
        termination=TerminationSpec(material="SiO2", rule_set="kim", sanity_min_nonbonded_A=1.0),
        validation=ValidationPolicy(min_pair_A=0.55, passivation_min_nonbonded_A=1.0),
        classification="kim_projected_silanol",
        n_bulks=3,
        random_seed=random_seed,
        provenance={"source": "docs/kim_surface_benchmark_spec.md", "preset": KIM_SIO2_COD1011172_PRESET},
    )


def future_sion_placeholder() -> SurfaceBuildSpec:
    """Placeholder shape for future SiN/SiON presets; not for execution."""

    return SurfaceBuildSpec(
        preset="future_sion_kim_style",
        material="SiON",
        composition=dict(KIM_SION_COMPOSITION),
        density_g_cm3=2.6,
        seed={"kind": "crystal_supercell", "starting_crystal": "beta-Si3N4", "status": "placeholder"},
        cleavage=CleavageSpec(axis="z", vacuum_A=15.0, cleavages_per_bulk=2, plane_policy="oxygen_near"),
        termination=TerminationSpec(material="SiON", rule_set="kim"),
        classification="kim_projected_nh_oh",
        provenance={"status": "placeholder; fill after beta-Si3N4/SiON seed is locked"},
    )


def to_kim_workflow_spec(spec: SurfaceBuildSpec, **overrides: Any) -> KimSurfaceWorkflowSpec:
    """Convert a generic Kim preset into the legacy Kim workflow schema."""

    if spec.preset != KIM_SIO2_COD1011172_PRESET:
        raise ValueError(f"only {KIM_SIO2_COD1011172_PRESET!r} can currently be converted, got {spec.preset!r}")
    phase_by_name = {phase.name: phase for phase in spec.dynamics.phases}
    melt_phase = phase_by_name.get("melt", DynamicsPhase("melt"))
    data: dict[str, Any] = {
        "material": "SiO2",
        "composition": dict(spec.composition),
        "density_g_cm3": spec.density_g_cm3,
        "n_bulks": spec.n_bulks,
        "cleavages_per_bulk": spec.cleavage.cleavages_per_bulk,
        "vacuum_A": spec.cleavage.vacuum_A,
        "random_seed": spec.random_seed,
        "md_backend": melt_phase.backend,
        "md_timestep_fs": melt_phase.timestep_fs,
        "md_friction_timescale_fs": melt_phase.friction_timescale_fs or melt_phase.suggested_friction_timescale_fs(),
        "pre_melt_T_K": phase_by_name.get("pre_melt", DynamicsPhase("pre_melt", temperature_K=6000.0)).temperature_K,
        "melt_T_K": phase_by_name.get("melt", DynamicsPhase("melt", temperature_K=3000.0)).temperature_K,
        "melt_ps": phase_by_name.get("melt", DynamicsPhase("melt", duration_ps=10.0)).duration_ps,
        "quench_ps": phase_by_name.get("quench", DynamicsPhase("quench", duration_ps=15.0)).duration_ps,
        "anneal_T_K": phase_by_name.get("anneal", DynamicsPhase("anneal", temperature_K=1000.0)).temperature_K,
        "anneal_ps": phase_by_name.get("anneal", DynamicsPhase("anneal", duration_ps=5.0)).duration_ps,
        "final_quench_ps": phase_by_name.get("final_quench", DynamicsPhase("final_quench", duration_ps=5.0)).duration_ps,
        "max_md_steps_per_phase": phase_by_name.get("melt", DynamicsPhase("melt")).max_steps,
        "pre_anneal_relax_steps": phase_by_name.get("pre_anneal_relax", DynamicsPhase("pre_anneal_relax")).max_steps,
        "process_md_steps": phase_by_name.get("process_md", DynamicsPhase("process_md")).max_steps,
        "label": "Kim preset: kim_sio2_cod1011172",
        "provenance": {**spec.provenance, "converted_from_surface_builder_preset": spec.preset},
    }
    data.update(overrides)
    return KimSurfaceWorkflowSpec.model_validate(data)


def get_surface_preset(name: str, **kwargs: Any) -> SurfaceBuildSpec:
    if name == KIM_SIO2_COD1011172_PRESET:
        return kim_sio2_cod1011172(**kwargs)
    if name == "future_sion_kim_style":
        return future_sion_placeholder()
    raise ValueError(f"unknown surface preset {name!r}")
