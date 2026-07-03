from __future__ import annotations

"""Generic dangling-bond detection and termination-rule API.

This module does not own Kim-specific geometry placement yet; it provides the
surface-builder interface around valence accounting and rule selection.  The
current Kim compatibility layer consumes these helpers and keeps its existing
placement implementation intact while passivation bug fixes continue elsewhere.
"""

from dataclasses import dataclass, field
from typing import Any, Literal

from ase import Atoms

from asdkit.surfaces.bonds import BondRecord, classify_bonds
from asdkit.surfaces.validation import passivation_sanity_report

MaterialKey = Literal["SiO2", "SiNx", "SiON"]

EXPECTED_VALENCE: dict[str, dict[str, int]] = {
    "SiO2": {"Si": 4, "O": 2},
    "SiNx": {"Si": 4, "N": 3, "O": 2},
    "SiON": {"Si": 4, "N": 3, "O": 2},
}
HEAVY_BOND_LABELS = {"Si-O", "Si-N", "Si-Si"}

# Kim lookup table expressed as a reusable rule inventory.  ``groups`` names the
# terminations to place on the anchor for a given dangling-bond count.
KIM_TERMINATION_RULES: dict[tuple[str, str, int], tuple[str, ...]] = {
    ("SiO2", "Si", 3): ("OH", "OH", "H"),
    ("SiO2", "Si", 2): ("OH", "H"),
    ("SiO2", "Si", 1): ("OH",),
    ("SiO2", "O", 1): ("H",),
    ("SiNx", "Si", 3): ("NH", "H"),
    ("SiNx", "Si", 2): ("NH",),
    ("SiNx", "Si", 1): ("NH2",),
    ("SiNx", "N", 2): ("H", "H"),
    ("SiNx", "N", 1): ("H",),
    ("SiNx", "O", 1): ("H",),
    ("SiON", "Si", 3): ("NH", "H"),
    ("SiON", "Si", 2): ("NH",),
    ("SiON", "Si", 1): ("NH2",),
    ("SiON", "N", 2): ("H", "H"),
    ("SiON", "N", 1): ("H",),
    ("SiON", "O", 1): ("H",),
}


@dataclass(frozen=True)
class DanglingBondSite:
    atom_index: int
    element: str
    expected_valence: int
    heavy_neighbor_count: int
    dangling_bonds: int
    heavy_neighbors: tuple[int, ...] = field(default_factory=tuple)

    def as_dict(self) -> dict[str, Any]:
        return {
            "atom_index": self.atom_index,
            "element": self.element,
            "expected_valence": self.expected_valence,
            "heavy_neighbor_count": self.heavy_neighbor_count,
            "dangling_bonds": self.dangling_bonds,
            "heavy_neighbors": list(self.heavy_neighbors),
        }


@dataclass(frozen=True)
class TerminationRule:
    material: str
    element: str
    dangling_bonds: int
    groups: tuple[str, ...]

    def as_dict(self) -> dict[str, Any]:
        return {"material": self.material, "element": self.element, "dangling_bonds": self.dangling_bonds, "groups": list(self.groups)}


def expected_valence(material: str) -> dict[str, int]:
    if material not in EXPECTED_VALENCE:
        raise ValueError(f"unknown material {material!r}; known={sorted(EXPECTED_VALENCE)}")
    return dict(EXPECTED_VALENCE[material])


def heavy_neighbor_indices(index: int, symbols: list[str], bonds: dict[tuple[int, int], BondRecord]) -> tuple[int, ...]:
    neighbors: list[int] = []
    for (i, j), rec in bonds.items():
        if i == index or j == index:
            other = j if i == index else i
            if symbols[other] != "H" and rec.label in HEAVY_BOND_LABELS:
                neighbors.append(other)
    return tuple(sorted(neighbors))


def heavy_neighbor_count(index: int, symbols: list[str], bonds: dict[tuple[int, int], BondRecord]) -> int:
    return len(heavy_neighbor_indices(index, symbols, bonds))


def detect_dangling_bonds(
    atoms: Atoms,
    material: str,
    *,
    bonds: dict[tuple[int, int], BondRecord] | None = None,
    include_saturated: bool = False,
) -> list[DanglingBondSite]:
    """Detect under-coordinated anchors using nominal valence rules."""

    bonds = bonds if bonds is not None else classify_bonds(atoms)
    symbols = atoms.get_chemical_symbols()
    valence = expected_valence(material)
    sites: list[DanglingBondSite] = []
    for i, sym in enumerate(symbols):
        if sym not in valence:
            continue
        heavy_neighbors = heavy_neighbor_indices(i, symbols, bonds)
        missing = max(0, int(valence[sym]) - len(heavy_neighbors))
        if include_saturated or missing > 0:
            sites.append(
                DanglingBondSite(
                    atom_index=i,
                    element=sym,
                    expected_valence=int(valence[sym]),
                    heavy_neighbor_count=len(heavy_neighbors),
                    dangling_bonds=missing,
                    heavy_neighbors=heavy_neighbors,
                )
            )
    return sites


def termination_rule(material: str, element: str, dangling_bonds: int) -> TerminationRule | None:
    groups = KIM_TERMINATION_RULES.get((material, element, int(dangling_bonds)))
    if groups is None:
        return None
    return TerminationRule(material=material, element=element, dangling_bonds=int(dangling_bonds), groups=groups)


def passivation_plan(atoms: Atoms, material: str, *, bonds: dict[tuple[int, int], BondRecord] | None = None) -> list[dict[str, Any]]:
    """Return dangling sites plus selected termination groups without placing atoms."""

    plan: list[dict[str, Any]] = []
    for site in detect_dangling_bonds(atoms, material, bonds=bonds):
        rule = termination_rule(material, site.element, site.dangling_bonds)
        plan.append({"site": site.as_dict(), "rule": None if rule is None else rule.as_dict()})
    return plan


def dangling_bond_report(atoms: Atoms, material: str, *, bonds: dict[tuple[int, int], BondRecord] | None = None) -> dict[str, Any]:
    sites = detect_dangling_bonds(atoms, material, bonds=bonds)
    by_element: dict[str, dict[str, int]] = {}
    for site in sites:
        bucket = by_element.setdefault(site.element, {})
        key = str(site.dangling_bonds)
        bucket[key] = bucket.get(key, 0) + 1
    return {
        "material": material,
        "n_dangling_sites": len(sites),
        "dangling_histogram_by_element": by_element,
        "sites": [site.as_dict() for site in sites],
    }
