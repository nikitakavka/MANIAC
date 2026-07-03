from __future__ import annotations

"""Lightweight crystal/supercell inspection and PNG rendering utilities."""

import json
import math
from pathlib import Path
from typing import Any

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib import colors as mcolors
from matplotlib.patches import Circle
from ase import Atoms
from ase.data import covalent_radii
from ase.data.colors import jmol_colors
from ase.io import read

from asdkit.surfaces.crystal_seed import density_g_cm3, pair_minima_A


def _cell_edges(cell: np.ndarray) -> list[tuple[np.ndarray, np.ndarray]]:
    origin = np.zeros(3)
    a, b, c = cell
    corners = [origin, a, b, c, a + b, a + c, b + c, a + b + c]
    edge_indices = [
        (0, 1),
        (0, 2),
        (0, 3),
        (1, 4),
        (1, 5),
        (2, 4),
        (2, 6),
        (3, 5),
        (3, 6),
        (4, 7),
        (5, 7),
        (6, 7),
    ]
    return [(corners[i], corners[j]) for i, j in edge_indices]


def _bond_pairs(atoms: Atoms, *, cutoff_scale: float = 1.2, max_bonds: int = 4000) -> list[tuple[int, int]]:
    positions = np.asarray(atoms.positions, dtype=float)
    numbers = atoms.get_atomic_numbers()
    pairs: list[tuple[int, int]] = []
    n = len(atoms)
    for i in range(n - 1):
        radi = covalent_radii[numbers[i]]
        for j in range(i + 1, n):
            cutoff = cutoff_scale * (radi + covalent_radii[numbers[j]])
            if np.linalg.norm(positions[i] - positions[j]) <= cutoff:
                pairs.append((i, j))
                if len(pairs) >= max_bonds:
                    return pairs
    return pairs


def _bond_segments(atoms: Atoms, *, cutoff_scale: float = 1.2, max_bonds: int = 4000) -> list[tuple[np.ndarray, np.ndarray]]:
    positions = np.asarray(atoms.positions, dtype=float)
    return [(positions[i], positions[j]) for i, j in _bond_pairs(atoms, cutoff_scale=cutoff_scale, max_bonds=max_bonds)]


_CPK_COLORS = {
    1: "#F2F2F2",  # H
    6: "#444444",  # C
    7: "#3050F8",  # N
    8: "#E60000",  # O
    14: "#D9B38C",  # Si, warm tan as in common ball-and-stick renderers
}

_VDW_RADII_A = {
    1: 1.20,
    6: 1.70,
    7: 1.55,
    8: 1.52,
    14: 2.10,
}


def _atom_color(number: int, *, style: str) -> tuple[float, float, float]:
    if style == "ball-and-stick":
        return mcolors.to_rgb(_CPK_COLORS.get(number, mcolors.to_hex(jmol_colors[number])))
    return tuple(float(x) for x in jmol_colors[number][:3])


def _display_radius_A(number: int, *, atom_scale: float) -> float:
    base = _VDW_RADII_A.get(number, float(covalent_radii[number]) * 1.6)
    return float(max(0.08, base * atom_scale))


def _blend_rgb(a: tuple[float, float, float], b: tuple[float, float, float], t: float) -> tuple[float, float, float]:
    aa = np.asarray(a, dtype=float)
    bb = np.asarray(b, dtype=float)
    return tuple(np.clip((1.0 - t) * aa + t * bb, 0.0, 1.0))


def _depth_shaded(color: tuple[float, float, float], depth_norm: float) -> tuple[float, float, float]:
    # Back atoms are gently washed out; front atoms keep saturated CPK color.
    wash = 0.35 * (1.0 - float(depth_norm))
    return _blend_rgb(color, (1.0, 1.0, 1.0), wash)


def _project_points(points: np.ndarray, *, view: str = "front") -> np.ndarray:
    pts = np.asarray(points, dtype=float)
    if view == "top":
        return np.column_stack([pts[:, 0], pts[:, 1], pts[:, 2]])
    if view == "side":
        return np.column_stack([pts[:, 1], pts[:, 2], pts[:, 0]])
    if view == "front":
        return np.column_stack([pts[:, 0], pts[:, 2], pts[:, 1]])
    # Pymol-like oblique slab view: keep z mostly vertical and use rotated xy as
    # depth so the slab remains legible instead of becoming a 3D axes plot.
    az = np.deg2rad(-35.0)
    x_rot = pts[:, 0] * np.cos(az) - pts[:, 1] * np.sin(az)
    depth = pts[:, 0] * np.sin(az) + pts[:, 1] * np.cos(az)
    y_plot = pts[:, 2] + 0.18 * depth
    return np.column_stack([x_rot, y_plot, depth - 0.08 * pts[:, 2]])


def _render_ball_and_stick_png(
    atoms: Atoms,
    output: Path,
    *,
    title: str | None,
    show_bonds: bool,
    show_cell: bool,
    dpi: int,
    view: str,
    atom_scale: float,
    bond_width: float,
) -> None:
    positions = np.asarray(atoms.positions, dtype=float)
    numbers = atoms.get_atomic_numbers()
    cell_points = np.array([p for edge in _cell_edges(np.asarray(atoms.cell.array, dtype=float)) for p in edge]) if atoms.cell.rank == 3 else np.empty((0, 3))
    all_points = np.vstack([positions, cell_points]) if len(cell_points) else positions
    center = 0.5 * (all_points.min(axis=0) + all_points.max(axis=0))
    xyz = positions - center
    cell_xyz = cell_points - center if len(cell_points) else cell_points
    projected = _project_points(xyz, view=view)
    projected_cell = _project_points(cell_xyz, view=view) if len(cell_xyz) else np.empty((0, 3))
    depth = projected[:, 2]
    dmin, dmax = float(np.min(depth)), float(np.max(depth))
    depth_norm = (depth - dmin) / max(dmax - dmin, 1e-9)
    colors = [_atom_color(int(z), style="ball-and-stick") for z in numbers]
    radii = np.array([_display_radius_A(int(z), atom_scale=atom_scale) for z in numbers], dtype=float)

    fig, ax = plt.subplots(figsize=(6.0, 6.0))
    fig.patch.set_facecolor("white")
    ax.set_facecolor("white")
    ax.set_aspect("equal", adjustable="box")
    ax.axis("off")

    if show_cell and len(projected_cell):
        for p0, p1 in _cell_edges(np.asarray(atoms.cell.array, dtype=float)):
            q = _project_points(np.vstack([p0 - center, p1 - center]), view=view)
            ax.plot(q[:, 0], q[:, 1], color="0.20", linewidth=0.9, alpha=0.55, zorder=0)

    draw_items: list[tuple[float, str, Any]] = []
    if show_bonds:
        for i, j in _bond_pairs(atoms, cutoff_scale=1.22):
            draw_items.append(((depth[i] + depth[j]) / 2.0, "bond", (i, j)))
    for i in range(len(atoms)):
        draw_items.append((depth[i], "atom", i))
    draw_items.sort(key=lambda item: item[0])

    for _, kind, payload in draw_items:
        if kind == "bond":
            i, j = payload
            p0 = projected[i, :2]
            p1 = projected[j, :2]
            mid = 0.5 * (p0 + p1)
            dn = float(np.clip(0.5 * (depth_norm[i] + depth_norm[j]), 0.0, 1.0))
            # Subtle underlay gives the 2D line visual weight similar to sticks.
            ax.plot([p0[0], p1[0]], [p0[1], p1[1]], color=(0.55, 0.45, 0.36), linewidth=bond_width + 1.3, alpha=0.35 + 0.25 * dn, solid_capstyle="round", zorder=1 + dn)
            c0 = _depth_shaded(colors[i], dn)
            c1 = _depth_shaded(colors[j], dn)
            ax.plot([p0[0], mid[0]], [p0[1], mid[1]], color=c0, linewidth=bond_width, alpha=0.85, solid_capstyle="round", zorder=2 + dn)
            ax.plot([mid[0], p1[0]], [mid[1], p1[1]], color=c1, linewidth=bond_width, alpha=0.85, solid_capstyle="round", zorder=2 + dn)
        else:
            i = int(payload)
            x, y = projected[i, :2]
            r = float(radii[i])
            dn = float(np.clip(depth_norm[i], 0.0, 1.0))
            face = _depth_shaded(colors[i], dn)
            edge = _blend_rgb(face, (0.0, 0.0, 0.0), 0.35)
            shadow = Circle((x + 0.10 * r, y - 0.10 * r), r, facecolor="black", edgecolor="none", alpha=0.07 + 0.04 * dn, zorder=3 + dn)
            atom = Circle((x, y), r, facecolor=face, edgecolor=edge, linewidth=0.45, alpha=0.92, zorder=4 + dn)
            highlight = Circle((x - 0.28 * r, y + 0.32 * r), 0.32 * r, facecolor="white", edgecolor="none", alpha=0.22, zorder=5 + dn)
            ax.add_patch(shadow)
            ax.add_patch(atom)
            ax.add_patch(highlight)

    draw_points = projected[:, :2]
    if len(projected_cell):
        draw_points = np.vstack([draw_points, projected_cell[:, :2]])
    pad = float(max(np.max(radii) * 2.2, 0.8))
    mins = draw_points.min(axis=0) - pad
    maxs = draw_points.max(axis=0) + pad
    span = max(float(maxs[0] - mins[0]), float(maxs[1] - mins[1]), 1.0)
    ctr = 0.5 * (mins + maxs)
    ax.set_xlim(ctr[0] - span / 2.0, ctr[0] + span / 2.0)
    ax.set_ylim(ctr[1] - span / 2.0, ctr[1] + span / 2.0)
    if title:
        ax.set_title(title, fontsize=13, pad=8)
    fig.savefig(output, dpi=dpi, bbox_inches="tight", pad_inches=0.03)
    plt.close(fig)


def inspect_structure(structure_path: str | Path, *, min_distance_warn_A: float = 1.0) -> dict[str, Any]:
    """Return reproducible structural sanity metadata for a unit cell/supercell."""

    path = Path(structure_path)
    atoms = read(path)
    cellpar = [float(x) for x in atoms.cell.cellpar()]
    volume = float(atoms.get_volume()) if atoms.cell.rank == 3 else 0.0
    pair_mins = pair_minima_A(atoms) if len(atoms) > 1 else {}
    min_pair = min(pair_mins.values()) if pair_mins else math.inf
    density = density_g_cm3(atoms) if volume > 1e-12 else None
    return {
        "structure_path": str(path),
        "formula": atoms.get_chemical_formula(),
        "natoms": len(atoms),
        "pbc": [bool(x) for x in atoms.pbc],
        "cellpar": cellpar,
        "volume_A3": volume,
        "density_g_cm3": density,
        "pair_min_A": pair_mins,
        "minimum_pair_distance_A": None if math.isinf(min_pair) else min_pair,
        "close_contact_warning": bool(min_pair < min_distance_warn_A),
        "min_distance_warn_A": min_distance_warn_A,
    }


def render_structure_png(
    structure_path: str | Path,
    output_path: str | Path | None = None,
    *,
    title: str | None = None,
    show_bonds: bool = True,
    show_cell: bool = False,
    dpi: int = 220,
    max_atoms: int = 2000,
    style: str = "ball-and-stick",
    view: str = "oblique",
    atom_scale: float = 0.30,
    bond_width: float = 5.0,
) -> dict[str, Any]:
    """Render a static PNG preview and return inspection metadata.

    ``style='ball-and-stick'`` is a PyMOL-like, headless renderer intended for
    human inspection: CPK colors, shaded spheres, thick sticks, no 3D chart axes.
    ``style='inspection'`` keeps the older matplotlib 3D axes view for debugging.
    The default path has no PyMOL dependency so it works in local-agent and CI
    environments where PyMOL/OpenGL libraries are unavailable.
    """

    path = Path(structure_path)
    atoms = read(path)
    if len(atoms) > max_atoms:
        raise ValueError(f"refusing to render {len(atoms)} atoms; max_atoms={max_atoms}")
    output = Path(output_path) if output_path is not None else path.with_suffix(".png")
    output.parent.mkdir(parents=True, exist_ok=True)

    if style == "ball-and-stick":
        _render_ball_and_stick_png(
            atoms,
            output,
            title=title,
            show_bonds=show_bonds,
            show_cell=show_cell,
            dpi=dpi,
            view=view,
            atom_scale=atom_scale,
            bond_width=bond_width,
        )
    elif style == "inspection":
        positions = np.asarray(atoms.positions, dtype=float)
        numbers = atoms.get_atomic_numbers()
        colors = [jmol_colors[z] for z in numbers]
        radii = np.array([covalent_radii[z] for z in numbers], dtype=float)
        sizes = np.clip((radii * 42.0) ** 2, 20.0, 360.0)

        fig = plt.figure(figsize=(7.0, 6.2))
        ax = fig.add_subplot(111, projection="3d")
        if show_bonds:
            for p0, p1 in _bond_segments(atoms):
                ax.plot([p0[0], p1[0]], [p0[1], p1[1]], [p0[2], p1[2]], color="0.55", linewidth=0.7, alpha=0.7)
        ax.scatter(positions[:, 0], positions[:, 1], positions[:, 2], s=sizes, c=colors, edgecolors="k", linewidths=0.25, alpha=0.95)

        if show_cell and atoms.cell.rank == 3:
            for p0, p1 in _cell_edges(np.asarray(atoms.cell.array, dtype=float)):
                ax.plot([p0[0], p1[0]], [p0[1], p1[1]], [p0[2], p1[2]], color="black", linewidth=1.0, alpha=0.9)

        mins = positions.min(axis=0)
        maxs = positions.max(axis=0)
        if atoms.cell.rank == 3:
            cell_corners = np.array([p for edge in _cell_edges(np.asarray(atoms.cell.array, dtype=float)) for p in edge])
            mins = np.minimum(mins, cell_corners.min(axis=0))
            maxs = np.maximum(maxs, cell_corners.max(axis=0))
        center = (mins + maxs) / 2.0
        half_span = max(float(np.max(maxs - mins)) / 2.0, 1.0)
        ax.set_xlim(center[0] - half_span, center[0] + half_span)
        ax.set_ylim(center[1] - half_span, center[1] + half_span)
        ax.set_zlim(center[2] - half_span, center[2] + half_span)
        ax.set_xlabel("x / Å")
        ax.set_ylabel("y / Å")
        ax.set_zlabel("z / Å")
        ax.view_init(elev=22, azim=35)
        ax.set_title(title or f"{path.name}: {atoms.get_chemical_formula()} ({len(atoms)} atoms)")
        fig.tight_layout()
        fig.savefig(output, dpi=dpi, bbox_inches="tight")
        plt.close(fig)
    else:
        raise ValueError("style must be 'ball-and-stick' or 'inspection'")

    metadata = inspect_structure(path)
    metadata["png_path"] = str(output)
    metadata["render"] = {
        "style": style,
        "view": view,
        "show_bonds": show_bonds,
        "show_cell": show_cell,
        "dpi": dpi,
        "max_atoms": max_atoms,
        "atom_scale": atom_scale,
        "bond_width": bond_width,
    }
    return metadata


def render_structure_payload(structure_path: str | Path, output_path: str | Path | None = None, **kwargs: Any) -> str:
    return json.dumps(render_structure_png(structure_path, output_path, **kwargs), indent=2)
