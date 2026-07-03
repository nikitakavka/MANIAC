import json
from pathlib import Path

from ase import Atoms
from ase.io import write
from typer.testing import CliRunner

from asdkit.cli import app


def test_surface_prepare_from_seed_cli_runs_block(tmp_path):
    seed = tmp_path / "seed.extxyz"
    atoms = Atoms("SiO2", positions=[(0, 0, 0), (1.62, 0, 0), (-1.62, 0, 0)], cell=[8, 8, 8], pbc=[True, True, True])
    write(seed, atoms)
    out = tmp_path / "structures"
    ledger = tmp_path / "ledger"

    result = CliRunner().invoke(
        app,
        [
            "surface",
            "prepare-from-seed",
            "--material",
            "a-SiO2",
            "--seed",
            str(seed),
            "--target-density",
            "1.5",
            "--output-dir",
            str(out),
            "--ledger",
            str(ledger),
            "--no-extract-clusters",
        ],
    )
    assert result.exit_code == 0, result.output
    payload = json.loads(result.output)
    assert payload["seed_validation"]["record_hash"]
    assert payload["surface_build"]["record_hash"]
    assert Path(payload["surface_build"]["structure_path"]).exists()
    assert Path(payload["preview"]["png_path"]).exists()
    assert payload["clusters"] is None
