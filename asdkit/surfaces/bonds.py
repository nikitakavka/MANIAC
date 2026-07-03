from __future__ import annotations

from dataclasses import dataclass
from typing import Iterable

import numpy as np
from ase import Atoms
from ase.data import atomic_numbers, covalent_radii

# One shared classifier for surface building, calibration, anneal/MD stability,
# site persistence, and cluster labels. Cutoffs follow the v2 plan: bonds turn on
# at 1.20x covalent-radius sum and remain on until 1.35x if previously present.
DEFAULT_CUTOFF_ON_SCALE = 1.20
DEFAULT_CUTOFF_OFF_SCALE = 1.35
RELEVANT_BOND_LABELS = {
    frozenset(("O", "H")): "O-H",
    frozenset(("N", "H")): "N-H",
    frozenset(("Si", "O")): "Si-O",
    frozenset(("Si", "N")): "Si-N",
    frozenset(("Si", "H")): "Si-H",
    frozenset(("Si", "Si")): "Si-Si",
}


@dataclass(frozen=True)
class BondRecord:
    i: int
    j: int
    label: str
    distance_A: float
    cutoff_on_A: float
    cutoff_off_A: float
    hysteretic: bool = False

    @property
    def key(self) -> tuple[int, int]:
        return normalize_bond_key(self.i, self.j)

    def as_dict(self) -> dict[str, float | int | str | bool]:
        return {
            "i": self.i,
            "j": self.j,
            "label": self.label,
            "distance_A": self.distance_A,
            "cutoff_on_A": self.cutoff_on_A,
            "cutoff_off_A": self.cutoff_off_A,
            "hysteretic": self.hysteretic,
        }


def normalize_bond_key(i: int, j: int) -> tuple[int, int]:
    return (i, j) if i < j else (j, i)


def pair_label(symbol_a: str, symbol_b: str) -> str | None:
    return RELEVANT_BOND_LABELS.get(frozenset((symbol_a, symbol_b)))


def covalent_cutoff_A(symbol_a: str, symbol_b: str, scale: float) -> float:
    return float(scale * (covalent_radii[atomic_numbers[symbol_a]] + covalent_radii[atomic_numbers[symbol_b]]))


def classify_bonds(
    atoms: Atoms,
    *,
    previous_bonds: Iterable[tuple[int, int]] | dict[tuple[int, int], BondRecord] | None = None,
    cutoff_on_scale: float = DEFAULT_CUTOFF_ON_SCALE,
    cutoff_off_scale: float = DEFAULT_CUTOFF_OFF_SCALE,
) -> dict[tuple[int, int], BondRecord]:
    """Classify relevant bonds with x/y PBC-aware distances and hysteresis.

    A pair is bonded if d <= cutoff_on. If the same pair was bonded in a prior
    snapshot, it remains bonded until d > cutoff_off. This suppresses thermal
    flicker in O-H/N-H persistence statistics.
    """

    prev = set(previous_bonds.keys() if isinstance(previous_bonds, dict) else (previous_bonds or []))
    prev = {normalize_bond_key(i, j) for i, j in prev}
    symbols = atoms.get_chemical_symbols()
    bonds: dict[tuple[int, int], BondRecord] = {}
    for i in range(len(atoms)):
        for j in range(i + 1, len(atoms)):
            label = pair_label(symbols[i], symbols[j])
            if label is None:
                continue
            on = covalent_cutoff_A(symbols[i], symbols[j], cutoff_on_scale)
            off = covalent_cutoff_A(symbols[i], symbols[j], cutoff_off_scale)
            d = float(atoms.get_distance(i, j, mic=True))
            key = (i, j)
            hysteretic = key in prev and d <= off
            if d <= on or hysteretic:
                bonds[key] = BondRecord(i=i, j=j, label=label, distance_A=d, cutoff_on_A=on, cutoff_off_A=off, hysteretic=hysteretic and d > on)
    return bonds


def connectivity_from_bonds(bonds: dict[tuple[int, int], BondRecord], natoms: int) -> dict[int, set[int]]:
    conn = {i: set() for i in range(natoms)}
    for i, j in bonds:
        conn[i].add(j)
        conn[j].add(i)
    return conn


def surface_site_indices(atoms: Atoms, bonds: dict[tuple[int, int], BondRecord] | None = None) -> dict[str, list[int]]:
    """Return atom-index anchors for surface site classes.

    OH anchors are O atoms; NH/NH2 anchors are N atoms; siloxane anchors are O
    atoms bridging at least two Si atoms. OH classes are exclusive: geminal if
    two OH oxygens share a Si, vicinal if another OH is within 5 Å, isolated
    otherwise. Additional conservative classes catch Si-H, oxidized SiN, and
    undercoordinated/dangling O/N anchors.
    """

    bonds = bonds if bonds is not None else classify_bonds(atoms)
    conn = connectivity_from_bonds(bonds, len(atoms))
    symbols = atoms.get_chemical_symbols()
    sites: dict[str, list[int]] = {
        "OH_isolated": [],
        "OH_vicinal": [],
        "OH_geminal": [],
        "NH2": [],
        "NH": [],
        "bridge_NH": [],
        "siloxane_bridge": [],
        "SiH": [],
        "oxidized_SiN_SiOH": [],
        "dangling_O": [],
        "dangling_N": [],
    }
    oh_candidates: list[int] = []
    oh_si: dict[int, list[int]] = {}
    for i, sym in enumerate(symbols):
        neigh = conn[i]
        h_count = sum(1 for j in neigh if symbols[j] == "H")
        si_neighbors = [j for j in neigh if symbols[j] == "Si"]
        si_count = len(si_neighbors)
        if sym == "O":
            if h_count >= 1 and si_count >= 1:
                oh_candidates.append(i)
                oh_si[i] = si_neighbors
                if any(any(symbols[k] == "N" for k in conn[si]) for si in si_neighbors):
                    sites["oxidized_SiN_SiOH"].append(i)
            elif h_count == 0 and si_count >= 2:
                sites["siloxane_bridge"].append(i)
            elif h_count == 0 and si_count == 1:
                sites["dangling_O"].append(i)
        elif sym == "N" and si_count >= 1:
            if h_count >= 2:
                sites["NH2"].append(i)
            elif h_count == 1:
                # A single-H nitrogen bridging two or more Si is the Kim imide
                # -NH- bridge; bonded to one Si it is a terminal secondary amine.
                sites["bridge_NH" if si_count >= 2 else "NH"].append(i)
            elif h_count == 0 and si_count < 3:
                sites["dangling_N"].append(i)
        elif sym == "Si" and h_count >= 1:
            sites["SiH"].append(i)

    si_to_oh: dict[int, list[int]] = {}
    for o, sis in oh_si.items():
        for si in sis:
            si_to_oh.setdefault(si, []).append(o)
    geminal = {o for group in si_to_oh.values() if len(group) >= 2 for o in group}
    for o in oh_candidates:
        if o in geminal:
            sites["OH_geminal"].append(o)
            continue
        vicinal = any(float(atoms.get_distance(o, other, mic=True)) <= 5.0 for other in oh_candidates if other != o)
        sites["OH_vicinal" if vicinal else "OH_isolated"].append(o)
    return {k: v for k, v in sites.items() if v}


def site_class_counts(atoms: Atoms, bonds: dict[tuple[int, int], BondRecord] | None = None) -> dict[str, int]:
    return {kind: len(indices) for kind, indices in surface_site_indices(atoms, bonds).items()}


def oh_nh_termination_count(counts: dict[str, int]) -> int:
    """Count labile X-H bonds represented by site classes (NH2 contributes two).

    The imide bridge ``bridge_NH`` still carries a labile N-H, so it is bookkept
    alongside terminal ``NH``; only site classification/extraction treats it as a
    distinct bridge kind, leaving survival/density totals stable.
    """

    return int(counts.get("OH_isolated", 0) + counts.get("OH_vicinal", 0) + counts.get("OH_geminal", 0) + 2 * counts.get("NH2", 0) + counts.get("NH", 0) + counts.get("bridge_NH", 0))


def termination_survival_fraction(initial_counts: dict[str, int], final_counts: dict[str, int]) -> float | None:
    initial = oh_nh_termination_count(initial_counts)
    if initial <= 0:
        return None
    surviving = sum(min(int(initial_counts.get(k, 0)), int(final_counts.get(k, 0))) for k in ("OH_isolated", "OH_vicinal", "OH_geminal"))
    surviving += 2 * min(int(initial_counts.get("NH2", 0)), int(final_counts.get("NH2", 0)))
    surviving += min(int(initial_counts.get("NH", 0)), int(final_counts.get("NH", 0)))
    surviving += min(int(initial_counts.get("bridge_NH", 0)), int(final_counts.get("bridge_NH", 0)))
    return float(surviving / initial)


def nearest_neighbor_spacing_stats_A(atoms: Atoms, indices: Iterable[int]) -> dict[str, float | None]:
    idx = list(indices)
    if len(idx) < 2:
        return {"min": None, "mean": None, "median": None}
    dmins: list[float] = []
    for n, i in enumerate(idx):
        ds = []
        for m, j in enumerate(idx):
            if n == m:
                continue
            ds.append(float(atoms.get_distance(i, j, mic=True)))
        dmins.append(min(ds))
    return {"min": float(np.min(dmins)), "mean": float(np.mean(dmins)), "median": float(np.median(dmins))}


def shell_clustering_index_A(atoms: Atoms, indices: Iterable[int], shell_A: float = 4.0) -> float | None:
    idx = list(indices)
    if len(idx) < 2:
        return None
    counts = []
    for i in idx:
        counts.append(sum(1 for j in idx if j != i and float(atoms.get_distance(i, j, mic=True)) <= shell_A))
    return float(np.var(counts) / max(np.mean(counts), 1e-12))
