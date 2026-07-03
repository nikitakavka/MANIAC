from __future__ import annotations

"""Restart artifact logging for finite-temperature surface sampling.

The default policy is intentionally simple and restart-friendly: every persisted
MD snapshot has one coordinate file and one velocity/momenta file with the same
snapshot index and source MD step.  Callers decide when snapshots are taken;
this module makes the on-disk mapping explicit and reusable across Kim and the
generic surface builder.
"""

import json
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Iterable

import numpy as np
from ase import Atoms
from ase.io import write

DEFAULT_RESTART_SNAPSHOT_INTERVAL_STEPS = 5


@dataclass(frozen=True)
class RestartArtifactLog:
    snapshot_paths: list[str] = field(default_factory=list)
    velocity_paths: list[str] = field(default_factory=list)
    snapshot_steps: list[int] = field(default_factory=list)
    manifest_path: str | None = None

    def as_dict(self) -> dict[str, Any]:
        return {
            "snapshot_paths": self.snapshot_paths,
            "velocity_paths": self.velocity_paths,
            "snapshot_steps": self.snapshot_steps,
            "manifest_path": self.manifest_path,
        }


def default_snapshot_steps(n_snapshots: int, snapshot_interval: int = DEFAULT_RESTART_SNAPSHOT_INTERVAL_STEPS) -> list[int]:
    return [int((i + 1) * snapshot_interval) for i in range(n_snapshots)]


def write_restart_artifacts(
    snapshots: Iterable[Atoms],
    output_dir: str | Path,
    *,
    stem: str,
    timestep_fs: float,
    snapshot_interval: int = DEFAULT_RESTART_SNAPSHOT_INTERVAL_STEPS,
    snapshot_steps: Iterable[int] | None = None,
) -> RestartArtifactLog:
    """Write exactly mapped coordinate and velocity files for MD restarts.

    For each snapshot this writes:

    - ``{stem}_step_XXXXXX.extxyz`` with coordinates/cell; and
    - ``{stem}_step_XXXXXX_velocities.npz`` with velocities, momenta, timestep,
      interval, source step, and snapshot index.

    A JSON manifest records the one-to-one mapping.
    """

    snaps = list(snapshots)
    steps = list(snapshot_steps) if snapshot_steps is not None else default_snapshot_steps(len(snaps), snapshot_interval)
    if len(steps) != len(snaps):
        raise ValueError(f"snapshot_steps length {len(steps)} != snapshots length {len(snaps)}")
    out = Path(output_dir)
    out.mkdir(parents=True, exist_ok=True)
    snapshot_paths: list[str] = []
    velocity_paths: list[str] = []
    frames: list[dict[str, Any]] = []
    safe_stem = "".join(ch if ch.isalnum() or ch in "._-" else "_" for ch in stem)
    for index, (snap, step) in enumerate(zip(snaps, steps, strict=True)):
        step_i = int(step)
        coord_path = out / f"{safe_stem}_step_{step_i:06d}.extxyz"
        velocity_path = out / f"{safe_stem}_step_{step_i:06d}_velocities.npz"
        write(coord_path, snap)
        np.savez_compressed(
            velocity_path,
            velocities=np.asarray(snap.get_velocities()),
            momenta=np.asarray(snap.get_momenta()),
            timestep_fs=float(timestep_fs),
            snapshot_interval=int(snapshot_interval),
            step=step_i,
            snapshot_index=int(index),
            symbols=np.asarray(snap.get_chemical_symbols()),
        )
        snapshot_paths.append(str(coord_path))
        velocity_paths.append(str(velocity_path))
        frames.append(
            {
                "snapshot_index": int(index),
                "step": step_i,
                "structure_path": str(coord_path),
                "velocities_path": str(velocity_path),
            }
        )
    manifest_path = out / f"{safe_stem}_restart_manifest.json"
    manifest = {
        "stem": safe_stem,
        "n_snapshots": len(snaps),
        "timestep_fs": float(timestep_fs),
        "snapshot_interval": int(snapshot_interval),
        "frames": frames,
    }
    manifest_path.write_text(json.dumps(manifest, indent=2), encoding="utf-8")
    return RestartArtifactLog(snapshot_paths=snapshot_paths, velocity_paths=velocity_paths, snapshot_steps=[int(s) for s in steps], manifest_path=str(manifest_path))
