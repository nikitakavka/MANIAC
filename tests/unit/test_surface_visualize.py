from pathlib import Path

from ase import Atoms
from ase.io import write

from asdkit.surfaces.visualize import inspect_structure, render_structure_png


def test_render_structure_png_and_inspection(tmp_path):
    path = tmp_path / "sio2_tiny.extxyz"
    atoms = Atoms("SiO2", positions=[(0, 0, 0), (1.62, 0, 0), (-1.62, 0, 0)], cell=[8, 8, 8], pbc=[True, True, True])
    write(path, atoms)

    info = inspect_structure(path)
    assert info["formula"] == "O2Si"
    assert info["natoms"] == 3
    assert info["density_g_cm3"] is not None
    assert not info["close_contact_warning"]

    png = tmp_path / "preview.png"
    payload = render_structure_png(path, png, dpi=80)
    assert Path(payload["png_path"]).exists()
    assert Path(payload["png_path"]).stat().st_size > 1000
    assert payload["formula"] == "O2Si"
    assert payload["render"]["style"] == "ball-and-stick"
    assert payload["render"]["show_cell"] is False
