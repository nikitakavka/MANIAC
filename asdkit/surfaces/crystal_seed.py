from __future__ import annotations

"""Crystal-seed lookup and supercell construction utilities.

These helpers make the surface-builder starting point reproducible.  They use
public COD CIF files as citable unit-cell sources, then build density-scaled
supercells for subsequent melt-quench or slab construction.
"""

import json
import math
import shutil
import urllib.parse
import urllib.request
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Iterable

from ase import Atoms
from ase.data import atomic_masses, atomic_numbers
from ase.io import read, write

COD_BASE = "https://www.crystallography.net/cod"


@dataclass(frozen=True)
class CrystalSearchResult:
    cod_id: str
    formula: str | None
    sg: str | None
    sg_number: str | None
    a: float | None
    b: float | None
    c: float | None
    alpha: float | None
    beta: float | None
    gamma: float | None
    volume: float | None
    title: str | None
    year: str | None
    journal: str | None
    url: str

    def as_dict(self) -> dict[str, Any]:
        return {
            "cod_id": self.cod_id,
            "formula": self.formula,
            "sg": self.sg,
            "sg_number": self.sg_number,
            "a": self.a,
            "b": self.b,
            "c": self.c,
            "alpha": self.alpha,
            "beta": self.beta,
            "gamma": self.gamma,
            "volume": self.volume,
            "title": self.title,
            "year": self.year,
            "journal": self.journal,
            "url": self.url,
        }


def _as_float(value: Any) -> float | None:
    if value in (None, "", "?"):
        return None
    try:
        return float(value)
    except (TypeError, ValueError):
        return None


def density_g_cm3(atoms: Atoms) -> float:
    mass_amu = sum(atomic_masses[atomic_numbers[s]] for s in atoms.get_chemical_symbols())
    return float(mass_amu) * 1.66053906660e-24 / (float(atoms.get_volume()) * 1.0e-24)


def pair_minima_A(atoms: Atoms) -> dict[str, float]:
    syms = atoms.get_chemical_symbols()
    mins: dict[str, float] = {}
    for i in range(len(atoms) - 1):
        js = list(range(i + 1, len(atoms)))
        ds = atoms.get_distances(i, js, mic=any(atoms.pbc))
        for j, d in zip(js, ds):
            key = "-".join(sorted((syms[i], syms[j]))).replace("O-Si", "Si-O").replace("N-Si", "Si-N")
            mins[key] = min(mins.get(key, math.inf), float(d))
    return dict(sorted(mins.items()))


def search_cod_unit_cells(
    *,
    text: str | None = None,
    elements: Iterable[str] = (),
    nel: int | None = None,
    formula: str | None = None,
    sg: str | None = None,
    a_min: float | None = None,
    a_max: float | None = None,
    b_min: float | None = None,
    b_max: float | None = None,
    c_min: float | None = None,
    c_max: float | None = None,
    gamma_min: float | None = None,
    gamma_max: float | None = None,
    max_results: int = 50,
    timeout_s: float = 30.0,
) -> tuple[list[CrystalSearchResult], dict[str, Any]]:
    """Search COD for candidate unit cells and return normalized metadata."""

    params: dict[str, Any] = {"format": "json"}
    if text:
        params["text"] = text
    if formula:
        params["formula"] = formula
    if sg:
        params["sg"] = sg
    if nel is not None:
        params["nel"] = str(nel)
    for i, el in enumerate(elements, start=1):
        params[f"el{i}"] = el
    for key, value in {
        "a_min": a_min,
        "a_max": a_max,
        "b_min": b_min,
        "b_max": b_max,
        "c_min": c_min,
        "c_max": c_max,
        "gamma_min": gamma_min,
        "gamma_max": gamma_max,
    }.items():
        if value is not None:
            params[key] = str(value)

    endpoint = f"{COD_BASE}/result?{urllib.parse.urlencode(params)}"
    with urllib.request.urlopen(endpoint, timeout=timeout_s) as response:  # nosec B310 - public COD URL built from fixed base
        raw = response.read().decode("utf-8")
    payload = json.loads(raw)
    if not isinstance(payload, list):
        raise RuntimeError(f"Unexpected COD response type: {type(payload)!r}")

    results: list[CrystalSearchResult] = []
    for rec in payload[:max_results]:
        cod_id = str(rec.get("file") or "")
        if not cod_id:
            continue
        results.append(
            CrystalSearchResult(
                cod_id=cod_id,
                formula=rec.get("formula"),
                sg=rec.get("sg"),
                sg_number=str(rec.get("sgNumber")) if rec.get("sgNumber") is not None else None,
                a=_as_float(rec.get("a")),
                b=_as_float(rec.get("b")),
                c=_as_float(rec.get("c")),
                alpha=_as_float(rec.get("alpha")),
                beta=_as_float(rec.get("beta")),
                gamma=_as_float(rec.get("gamma")),
                volume=_as_float(rec.get("vol")),
                title=rec.get("title"),
                year=str(rec.get("year")) if rec.get("year") is not None else None,
                journal=rec.get("journal"),
                url=f"{COD_BASE}/{cod_id}.cif",
            )
        )
    audit = {
        "database": "Crystallography Open Database",
        "endpoint": endpoint,
        "server_count_returned": len(payload),
        "returned_count_limited": len(results),
        "max_results": max_results,
        "parameters": params,
    }
    return results, audit


def download_cod_cif(cod_id: str, output_dir: str | Path, *, timeout_s: float = 30.0) -> Path:
    """Download a COD CIF file by ID."""

    output = Path(output_dir)
    output.mkdir(parents=True, exist_ok=True)
    cod_id = str(cod_id).strip()
    if not cod_id.isdigit():
        raise ValueError(f"COD id must be numeric, got {cod_id!r}")
    url = f"{COD_BASE}/{cod_id}.cif"
    path = output / f"cod_{cod_id}.cif"
    with urllib.request.urlopen(url, timeout=timeout_s) as response:  # nosec B310 - public COD URL built from fixed base
        path.write_bytes(response.read())
    return path


def parse_repeat(repeat: str | tuple[int, int, int]) -> tuple[int, int, int]:
    if isinstance(repeat, tuple):
        vals = repeat
    else:
        vals = tuple(int(x) for x in repeat.replace("x", ",").split(","))  # type: ignore[assignment]
    if len(vals) != 3 or any(int(v) < 1 for v in vals):
        raise ValueError(f"repeat must be three positive integers, got {repeat!r}")
    return int(vals[0]), int(vals[1]), int(vals[2])


def _write_plain_xyz(path: Path, atoms: Atoms, *, comment: str) -> None:
    with path.open("w", encoding="utf-8") as handle:
        handle.write(f"{len(atoms)}\n")
        handle.write(comment + "\n")
        for atom in atoms:
            x, y, z = atom.position
            handle.write(f"{atom.symbol} {x:.8f} {y:.8f} {z:.8f}\n")


def build_density_scaled_supercell(
    cif_path: str | Path,
    *,
    repeat: str | tuple[int, int, int] = (1, 1, 1),
    target_density_g_cm3: float | None = None,
    output_dir: str | Path,
    label: str | None = None,
    source_database: str | None = None,
    source_id: str | None = None,
    source_url: str | None = None,
    min_distance_fail_A: float = 1.0,
) -> dict[str, Any]:
    """Build a repeated crystal supercell, optionally scaled to target density."""

    cif = Path(cif_path)
    output = Path(output_dir)
    output.mkdir(parents=True, exist_ok=True)
    rep = parse_repeat(repeat)
    unit = read(cif)
    unit.pbc = [True, True, True]
    supercell = unit.repeat(rep)
    density_before = density_g_cm3(supercell)
    scale_factor = 1.0
    if target_density_g_cm3 is not None:
        scale_factor = (density_before / target_density_g_cm3) ** (1.0 / 3.0)
        supercell.set_cell(supercell.cell * scale_factor, scale_atoms=True)
    supercell.wrap()
    density_after = density_g_cm3(supercell)
    pair_mins = pair_minima_A(supercell)
    min_pair = min(pair_mins.values()) if pair_mins else math.inf
    if min_pair < min_distance_fail_A:
        raise ValueError(f"Built supercell has close contact {min_pair:.3f} A < {min_distance_fail_A:.3f} A")

    safe_label = label or f"{cif.stem}_{rep[0]}x{rep[1]}x{rep[2]}"
    safe_label = "".join(ch if ch.isalnum() or ch in "._-" else "_" for ch in safe_label)
    extxyz_path = output / f"{safe_label}.extxyz"
    xyz_path = output / f"{safe_label}.xyz"
    metadata_path = output / f"{safe_label}.metadata.json"
    cif_copy_path = output / cif.name
    if cif.resolve() != cif_copy_path.resolve():
        shutil.copy2(cif, cif_copy_path)

    supercell.info.update(
        {
            "source_database": source_database or "local_cif",
            "source_id": source_id or cif.stem,
            "source_url": source_url or "",
            "source_cif_path": str(cif_copy_path),
            "repeat": f"{rep[0]}x{rep[1]}x{rep[2]}",
            "target_density_g_cm3": target_density_g_cm3,
            "density_g_cm3": density_after,
            "density_scale_factor": scale_factor,
        }
    )
    write(extxyz_path, supercell)
    _write_plain_xyz(xyz_path, supercell, comment=f"{safe_label} repeat={rep[0]}x{rep[1]}x{rep[2]} density_g_cm3={density_after:.6f}")

    metadata = {
        "source": {
            "database": source_database or "local_cif",
            "id": source_id or cif.stem,
            "url": source_url,
            "input_cif": str(cif),
            "copied_cif": str(cif_copy_path),
        },
        "unit_cell": {
            "formula": unit.get_chemical_formula(),
            "natoms": len(unit),
            "cellpar": [float(x) for x in unit.cell.cellpar()],
            "density_g_cm3": density_g_cm3(unit),
            "pair_min_A": pair_minima_A(unit),
        },
        "supercell": {
            "formula": supercell.get_chemical_formula(),
            "natoms": len(supercell),
            "repeat": list(rep),
            "cellpar": [float(x) for x in supercell.cell.cellpar()],
            "volume_A3": float(supercell.get_volume()),
            "density_before_scaling_g_cm3": density_before,
            "target_density_g_cm3": target_density_g_cm3,
            "density_g_cm3": density_after,
            "density_scale_factor": scale_factor,
            "pair_min_A": pair_mins,
        },
        "files": {
            "extxyz": str(extxyz_path),
            "xyz": str(xyz_path),
            "metadata": str(metadata_path),
        },
    }
    metadata_path.write_text(json.dumps(metadata, indent=2), encoding="utf-8")
    return metadata


def build_supercell_from_cod(
    cod_id: str,
    *,
    repeat: str | tuple[int, int, int],
    target_density_g_cm3: float | None,
    output_dir: str | Path,
    label: str | None = None,
) -> dict[str, Any]:
    output = Path(output_dir)
    cif_path = download_cod_cif(cod_id, output)
    return build_density_scaled_supercell(
        cif_path,
        repeat=repeat,
        target_density_g_cm3=target_density_g_cm3,
        output_dir=output,
        label=label or f"cod_{cod_id}_{parse_repeat(repeat)[0]}x{parse_repeat(repeat)[1]}x{parse_repeat(repeat)[2]}_density{str(target_density_g_cm3).replace('.', 'p') if target_density_g_cm3 else 'native'}",
        source_database="Crystallography Open Database",
        source_id=str(cod_id),
        source_url=f"{COD_BASE}/{cod_id}.cif",
    )
