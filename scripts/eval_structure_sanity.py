#!/usr/bin/env python3
"""Fast latest-frame sanity check for Kim/UMA bulk trajectories.

Usage:
  uv run --with ase --with numpy python scripts/eval_structure_sanity.py RUN_DIR MATERIAL [PHASE]

MATERIAL: SiO2 or SiON/SiNx. If PHASE is omitted, progress.json decides.
Reads only the last frame of each traj_*.extxyz using tail.
"""

from __future__ import annotations

import json
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np
from ase.io import read


def latest_frame(path: Path):
    natoms = int(path.open().readline().strip())
    txt = subprocess.check_output(["tail", "-n", str(natoms + 2), str(path)], text=True)
    tmp = tempfile.NamedTemporaryFile("w", suffix=".extxyz", delete=False)
    try:
        tmp.write(txt)
        tmp.close()
        return read(tmp.name)
    finally:
        Path(tmp.name).unlink(missing_ok=True)


def main() -> None:
    if len(sys.argv) < 3:
        raise SystemExit("Usage: eval_structure_sanity.py RUN_DIR MATERIAL [PHASE]")

    run = Path(sys.argv[1])
    material = sys.argv[2]
    progress = json.loads((run / "progress.json").read_text()) if (run / "progress.json").exists() else {}
    phase = sys.argv[3] if len(sys.argv) > 3 else progress.get("phase", "melt")

    coord_cut = 2.10 if material == "SiO2" else 2.25
    files = sorted((run / "trajectories" / phase).glob("traj_*.extxyz"))
    if not files:
        raise SystemExit(f"No trajectory files found under {run / 'trajectories' / phase}")

    rows = []
    for f in files:
        atoms = latest_frame(f)
        sy = atoms.get_chemical_symbols()
        min_any, min_sio, min_sin = 999.0, 999.0, 999.0
        lt1 = lt12 = 0
        si_coord, o_coord, n_coord = [], [], []

        for i, s in enumerate(sy):
            if s == "Si":
                neigh = 0
                for j, t in enumerate(sy):
                    if j == i:
                        continue
                    d = float(atoms.get_distance(i, j, mic=True))
                    if material == "SiO2" and t == "O" and d < coord_cut:
                        neigh += 1
                    elif material != "SiO2" and t in {"N", "O"} and d < coord_cut:
                        neigh += 1
                si_coord.append(neigh)
            elif s == "O":
                o_coord.append(
                    sum(
                        1
                        for j, t in enumerate(sy)
                        if j != i and t == "Si" and float(atoms.get_distance(i, j, mic=True)) < coord_cut
                    )
                )
            elif s == "N":
                n_coord.append(
                    sum(
                        1
                        for j, t in enumerate(sy)
                        if j != i and t == "Si" and float(atoms.get_distance(i, j, mic=True)) < coord_cut
                    )
                )

        for i in range(len(atoms) - 1):
            for j in range(i + 1, len(atoms)):
                d = float(atoms.get_distance(i, j, mic=True))
                min_any = min(min_any, d)
                if {sy[i], sy[j]} == {"Si", "O"}:
                    min_sio = min(min_sio, d)
                if {sy[i], sy[j]} == {"Si", "N"}:
                    min_sin = min(min_sin, d)
                lt1 += d < 1.0
                lt12 += d < 1.2

        rows.append(
            {
                "min_any_A": min_any,
                "min_SiO_A": None if min_sio == 999 else min_sio,
                "min_SiN_A": None if min_sin == 999 else min_sin,
                "pairs_lt1_A": lt1,
                "pairs_lt1p2_A": lt12,
                "mean_Si_coord": float(np.mean(si_coord)) if si_coord else None,
                "mean_O_coord": float(np.mean(o_coord)) if o_coord else None,
                "mean_N_coord": float(np.mean(n_coord)) if n_coord else None,
            }
        )

    out = {
        "check": "latest_frame_geometry_sanity",
        "run_dir": str(run),
        "material": material,
        "phase": phase,
        "phase_step": progress.get("phase_step"),
        "n_trajectories_checked": len(rows),
        "passed": max(r["pairs_lt1_A"] for r in rows) == 0 and max(r["pairs_lt1p2_A"] for r in rows) == 0,
        "min_any_A": round(min(r["min_any_A"] for r in rows), 3),
        "min_SiO_A": round(min(r["min_SiO_A"] for r in rows if r["min_SiO_A"] is not None), 3)
        if any(r["min_SiO_A"] for r in rows)
        else None,
        "min_SiN_A": round(min(r["min_SiN_A"] for r in rows if r["min_SiN_A"] is not None), 3)
        if any(r["min_SiN_A"] for r in rows)
        else None,
        "max_pairs_lt1_A": max(r["pairs_lt1_A"] for r in rows),
        "max_pairs_lt1p2_A": max(r["pairs_lt1p2_A"] for r in rows),
        "mean_Si_coord": round(float(np.mean([r["mean_Si_coord"] for r in rows if r["mean_Si_coord"] is not None])), 3),
        "mean_O_coord": round(float(np.mean([r["mean_O_coord"] for r in rows if r["mean_O_coord"] is not None])), 3)
        if any(r["mean_O_coord"] is not None for r in rows)
        else None,
        "mean_N_coord": round(float(np.mean([r["mean_N_coord"] for r in rows if r["mean_N_coord"] is not None])), 3)
        if any(r["mean_N_coord"] is not None for r in rows)
        else None,
    }
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
