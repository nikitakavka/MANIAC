#!/usr/bin/env python3
"""Latest-frame amorphization/topology evaluator for Kim/UMA bulk trajectories.

Usage:
  uv run --with ase --with numpy python scripts/eval_amorphization.py RUN_DIR MATERIAL [PHASE]

MATERIAL: SiO2 or SiON/SiNx.
Requires RUN_DIR/initial_seed_normalized.extxyz.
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


def classify(retention: float, new_frac: float) -> str:
    if retention > 0.95 and new_frac < 0.02:
        return "thermal_distortion_not_topologically_amorphous"
    if retention > 0.80 and new_frac < 0.08:
        return "partial_disorder_some_bond_exchange"
    if retention > 0.60:
        return "substantial_disorder"
    return "strong_topological_amorphization"


def mean_or_none(values: list[float | None], digits: int = 3) -> float | None:
    vals = [v for v in values if v is not None]
    if not vals:
        return None
    return round(float(np.mean(vals)), digits)


def main() -> None:
    if len(sys.argv) < 3:
        raise SystemExit("Usage: eval_amorphization.py RUN_DIR MATERIAL [PHASE]")

    run = Path(sys.argv[1])
    material = sys.argv[2]
    progress = json.loads((run / "progress.json").read_text()) if (run / "progress.json").exists() else {}
    phase = sys.argv[3] if len(sys.argv) > 3 else progress.get("phase", "melt")

    if material == "SiO2":
        cut = 2.10

        def is_network_bond(a: str, b: str) -> bool:
            return {a, b} == {"Si", "O"}

    else:
        cut = 2.25

        def is_network_bond(a: str, b: str) -> bool:
            return (a == "Si" and b in {"N", "O"}) or (b == "Si" and a in {"N", "O"})

    init_path = run / "initial_seed_normalized.extxyz"
    if not init_path.exists():
        raise SystemExit(f"Missing required initial seed: {init_path}")
    init = read(init_path)
    init_scaled = init.get_scaled_positions(wrap=True)
    init_cell = init.cell.array
    init_sy = init.get_chemical_symbols()

    init_bonds = set()
    for i in range(len(init) - 1):
        for j in range(i + 1, len(init)):
            if is_network_bond(init_sy[i], init_sy[j]) and float(init.get_distance(i, j, mic=True)) < cut:
                init_bonds.add((i, j))

    files = sorted((run / "trajectories" / phase).glob("traj_*.extxyz"))
    if not files:
        raise SystemExit(f"No trajectory files found under {run / 'trajectories' / phase}")

    rows = []
    bond_lengths, center_angles, bridge_angles = [], [], []
    min_any = 999.0
    max_lt1 = max_lt12 = 0

    for f in files:
        atoms = latest_frame(f)
        sy = atoms.get_chemical_symbols()

        ds = atoms.get_scaled_positions(wrap=True) - init_scaled
        ds -= np.round(ds)
        disp = ds @ init_cell
        rms = float(np.sqrt(np.mean(np.sum(disp * disp, axis=1))))
        max_disp = float(np.max(np.sqrt(np.sum(disp * disp, axis=1))))

        cur_bonds = set()
        si_coord, o_coord, n_coord = [], [], []
        lt1 = lt12 = 0

        for i, s in enumerate(sy):
            if s == "Si":
                neigh = []
                for j, t in enumerate(sy):
                    if j == i:
                        continue
                    if is_network_bond(s, t):
                        d = float(atoms.get_distance(i, j, mic=True))
                        if d < cut:
                            neigh.append(j)
                            bond_lengths.append(d)
                            cur_bonds.add(tuple(sorted((i, j))))
                si_coord.append(len(neigh))
                for a in range(len(neigh)):
                    for b in range(a + 1, len(neigh)):
                        try:
                            center_angles.append(float(atoms.get_angle(neigh[a], i, neigh[b], mic=True)))
                        except Exception:
                            pass

            elif s in {"O", "N"}:
                neigh = [
                    j
                    for j, t in enumerate(sy)
                    if j != i and t == "Si" and float(atoms.get_distance(i, j, mic=True)) < cut
                ]
                if s == "O":
                    o_coord.append(len(neigh))
                else:
                    n_coord.append(len(neigh))

                if len(neigh) >= 2:
                    for a in range(len(neigh)):
                        for b in range(a + 1, len(neigh)):
                            try:
                                bridge_angles.append(float(atoms.get_angle(neigh[a], i, neigh[b], mic=True)))
                            except Exception:
                                pass

        for i in range(len(atoms) - 1):
            for j in range(i + 1, len(atoms)):
                d = float(atoms.get_distance(i, j, mic=True))
                min_any = min(min_any, d)
                lt1 += d < 1.0
                lt12 += d < 1.2

        max_lt1 = max(max_lt1, lt1)
        max_lt12 = max(max_lt12, lt12)

        retention = len(init_bonds & cur_bonds) / len(init_bonds) if init_bonds else float("nan")
        new_frac = len(cur_bonds - init_bonds) / len(cur_bonds) if cur_bonds else float("nan")

        rows.append(
            {
                "rms_disp_A": rms,
                "max_disp_A": max_disp,
                "initial_bond_retention_frac": retention,
                "new_bond_frac": new_frac,
                "Si_4coord_frac": si_coord.count(4) / len(si_coord) if si_coord else None,
                "O_2coord_frac": o_coord.count(2) / len(o_coord) if o_coord else None,
                "N_3coord_frac": n_coord.count(3) / len(n_coord) if n_coord else None,
                "O_2or3coord_frac": sum(c in (2, 3) for c in o_coord) / len(o_coord) if o_coord else None,
            }
        )

    mean_ret = float(np.mean([r["initial_bond_retention_frac"] for r in rows]))
    mean_new = float(np.mean([r["new_bond_frac"] for r in rows]))

    out = {
        "check": "latest_frame_amorphization_topology",
        "run_dir": str(run),
        "material": material,
        "phase": phase,
        "phase_step": progress.get("phase_step"),
        "n_trajectories_checked": len(rows),
        "min_any_A": round(min_any, 3),
        "max_pairs_lt1_A": max_lt1,
        "max_pairs_lt1p2_A": max_lt12,
        "rms_disp_A_mean": round(float(np.mean([r["rms_disp_A"] for r in rows])), 3),
        "rms_disp_A_minmax": [
            round(float(min(r["rms_disp_A"] for r in rows)), 3),
            round(float(max(r["rms_disp_A"] for r in rows)), 3),
        ],
        "max_disp_A_mean": round(float(np.mean([r["max_disp_A"] for r in rows])), 3),
        "initial_bond_retention_frac_mean": round(mean_ret, 3),
        "new_bond_frac_mean": round(mean_new, 3),
        "network_bond_std_A": round(float(np.std(bond_lengths)), 3) if bond_lengths else None,
        "center_angle_std_deg": round(float(np.std(center_angles)), 2) if center_angles else None,
        "bridge_angle_std_deg": round(float(np.std(bridge_angles)), 2) if bridge_angles else None,
        "interpretation": classify(mean_ret, mean_new),
    }

    if material == "SiO2":
        out.update(
            {
                "Si_4coord_frac_mean": mean_or_none([r["Si_4coord_frac"] for r in rows]),
                "O_2coord_frac_mean": mean_or_none([r["O_2coord_frac"] for r in rows]),
            }
        )
    else:
        out.update(
            {
                "Si_4coord_frac_mean": mean_or_none([r["Si_4coord_frac"] for r in rows]),
                "N_3coord_frac_mean": mean_or_none([r["N_3coord_frac"] for r in rows]),
                "O_2or3coord_frac_mean": mean_or_none([r["O_2or3coord_frac"] for r in rows]),
            }
        )

    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
