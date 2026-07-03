from __future__ import annotations

"""Isolated-env UMA surface runner.

This module is intentionally separate from the main CLI dependency set. Use it
from an environment that installs fairchem-core==2.21.0 with numpy<2.5, while the
main project env can keep its newer numpy stack.

Example:
    python -m asdkit.surfaces.uma_runner \
      --material a-SiO2 \
      --seed seed.extxyz \
      --target-density 4.6 \
      --uma-checkpoint state/models/uma/uma-s-1p2.pt \
      --process-md-steps 20 \
      --ald-process-T-K 473 \
      --output-dir state/uma_surface_run/structures \
      --record-json state/uma_surface_run/record.json
"""

import argparse
import json
from pathlib import Path

from asdkit.core.schemas import SurfaceCondition, SurfaceSpec
from asdkit.surfaces.atomistic import build_surface_record


def main() -> None:
    parser = argparse.ArgumentParser(description="Run Surface Builder v2 with UMA from an isolated fairchem env")
    parser.add_argument("--material", choices=["a-SiO2", "a-SiNx"], required=True)
    parser.add_argument("--seed", required=True, help="ASE-readable seed/slab structure")
    parser.add_argument("--target-density", type=float, required=True, help="target OH/NHx density, nm^-2")
    parser.add_argument("--nh2-fraction", type=float, default=0.5)
    parser.add_argument("--uma-checkpoint", required=True)
    parser.add_argument("--preclean")
    parser.add_argument("--hydration", default="unknown", choices=["dry", "ambient", "wet", "unknown"])
    parser.add_argument("--anneal-T-K", type=float)
    parser.add_argument("--ald-process-T-K", type=float)
    parser.add_argument("--anneal-steps", type=int, default=0)
    parser.add_argument("--process-md-steps", type=int, default=0)
    parser.add_argument("--md-timestep-fs", type=float, default=0.5)
    parser.add_argument("--md-snapshot-interval", type=int, default=10)
    parser.add_argument("--output-dir", default="state/uma_surface_run/structures")
    parser.add_argument("--record-json", default="state/uma_surface_run/record.json")
    args = parser.parse_args()

    ratio = {"NH2": args.nh2_fraction, "NH": 1.0 - args.nh2_fraction} if args.material == "a-SiNx" else {}
    condition = SurfaceCondition(
        preclean=args.preclean,
        hydration=args.hydration,
        anneal_T_K=args.anneal_T_K,
        ALD_process_T_K=args.ald_process_T_K,
        process_md_enabled=args.process_md_steps > 0,
    )
    spec = SurfaceSpec(
        material=args.material,
        seed_structure_path=args.seed,
        target_termination_density_nm2=args.target_density,
        target_site_ratio=ratio,
        process_condition=condition,
        anneal_steps=args.anneal_steps,
        process_md_steps=args.process_md_steps,
        md_backend="uma",
        uma_checkpoint_path=args.uma_checkpoint,
        md_timestep_fs=args.md_timestep_fs,
        md_snapshot_interval=args.md_snapshot_interval,
        provenance={"runner": "asdkit.surfaces.uma_runner", "isolation_note": "fairchem-core env, not main project env"},
    )
    record = build_surface_record(spec, output_dir=args.output_dir)
    out = Path(args.record_json)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(record.model_dump(mode="json"), indent=2), encoding="utf-8")
    print(json.dumps({"record_hash": record.id, "status": str(record.status), "record_json": str(out)}, indent=2))


if __name__ == "__main__":
    main()
