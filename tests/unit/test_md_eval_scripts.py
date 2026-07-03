import json
import subprocess
import sys
from pathlib import Path

from ase import Atoms
from ase.io import write


def _make_run(tmp_path: Path) -> Path:
    run = tmp_path / "run"
    traj_dir = run / "trajectories" / "melt"
    traj_dir.mkdir(parents=True)
    atoms0 = Atoms(
        "SiO2",
        positions=[(0, 0, 0), (1.62, 0, 0), (-1.62, 0, 0)],
        cell=[8, 8, 8],
        pbc=[True, True, True],
    )
    atoms1 = atoms0.copy()
    atoms1.positions += [(0.03, 0.00, 0.00), (0.00, 0.02, 0.00), (0.00, 0.00, 0.02)]
    write(run / "initial_seed_normalized.extxyz", atoms0)
    traj = traj_dir / "traj_000.extxyz"
    write(traj, atoms0)
    write(traj, atoms1, append=True)
    (run / "progress.json").write_text(json.dumps({"phase": "melt", "phase_step": 2}))
    return run


def test_eval_structure_sanity_script(tmp_path):
    run = _make_run(tmp_path)
    result = subprocess.run(
        [sys.executable, "scripts/eval_structure_sanity.py", str(run), "SiO2"],
        check=True,
        text=True,
        capture_output=True,
    )
    payload = json.loads(result.stdout)
    assert payload["check"] == "latest_frame_geometry_sanity"
    assert payload["passed"] is True
    assert payload["phase"] == "melt"
    assert payload["phase_step"] == 2
    assert payload["n_trajectories_checked"] == 1
    assert payload["min_SiO_A"] > 1.0


def test_eval_amorphization_script(tmp_path):
    run = _make_run(tmp_path)
    result = subprocess.run(
        [sys.executable, "scripts/eval_amorphization.py", str(run), "SiO2"],
        check=True,
        text=True,
        capture_output=True,
    )
    payload = json.loads(result.stdout)
    assert payload["check"] == "latest_frame_amorphization_topology"
    assert payload["phase"] == "melt"
    assert payload["phase_step"] == 2
    assert payload["n_trajectories_checked"] == 1
    assert payload["interpretation"] == "thermal_distortion_not_topologically_amorphous"
    assert payload["initial_bond_retention_frac_mean"] == 1.0
