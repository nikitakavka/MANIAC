from __future__ import annotations

"""Physisorbed/chemisorbed geometry generation for the Kim-style inhibitor screen.

The surface is GIVEN as an H-capped representative site cluster (extxyz). This
module never builds surfaces. For silane inhibitors it constructs the Kim
ligand-exchange product ``Surf-X-SiR3 + H-LG`` by fragment surgery so that a
clean GFN2 reaction energy can be computed; for non-silane heads it falls back to
an associative-adsorption complex. All geometry is deterministic (fixed RDKit
seeds already used elsewhere in the repo: 1729/61453).
"""

from dataclasses import dataclass
from typing import Literal

import numpy as np
from ase import Atoms
from rdkit import Chem
from rdkit.Chem import AllChem

from asdkit.core.schemas import Candidate
from asdkit.surfaces.bonds import classify_bonds, connectivity_from_bonds

TERMINAL_KINDS = {"OH_isolated", "OH_vicinal", "OH_geminal", "NH2", "NH"}
BRIDGE_KINDS = {"bridge_O", "bridge_NH", "siloxane_bridge"}
_SI, _N, _CL, _H = 14, 7, 17, 1


@dataclass(frozen=True)
class ReactionTemplate:
    kind: Literal["ligand_exchange", "bridge_cleave", "bridge_swap"]
    anchor_element: str  # surface site atom the molecule bonds to (O or N)
    leaving_group: str | None  # "HCl" / amine formula / None (associative)
    silane: bool  # True if a clean Si-LG exchange fragment exists


def _anchor_element(site_kind: str) -> str:
    if site_kind in {"OH_isolated", "OH_vicinal", "OH_geminal", "bridge_O", "siloxane_bridge"}:
        return "O"
    return "N"


def infer_reaction_template(candidate: Candidate, site_kind: str) -> ReactionTemplate:
    from asdkit.candidates.rules import detect_head_groups, mol_from_candidate

    groups = detect_head_groups(mol_from_candidate(candidate))
    silane = any(g in groups for g in ("aminosilane", "silazane", "chlorosilane"))
    anchor = _anchor_element(site_kind)
    if site_kind in BRIDGE_KINDS:
        # DMATMS at the -NH- bridge swaps rather than cleaves (Kim 2026 §2.6).
        if site_kind in {"bridge_NH"} and candidate.id == "DMATMS":
            return ReactionTemplate("bridge_swap", anchor, None, silane)
        return ReactionTemplate("bridge_cleave", anchor, None, silane)
    leaving = None
    if "chlorosilane" in groups:
        leaving = "HCl"
    elif "aminosilane" in groups or "silazane" in groups:
        leaving = "amine"
    return ReactionTemplate("ligand_exchange", anchor, leaving, silane)


def _embed(smiles: str, seed: int) -> Chem.Mol:
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError(f"invalid SMILES: {smiles}")
    mol = Chem.AddHs(mol)
    params = AllChem.ETKDGv3()
    params.randomSeed = seed
    if AllChem.EmbedMolecule(mol, params) != 0:
        raise ValueError(f"3D embedding failed: {smiles}")
    AllChem.UFFOptimizeMolecule(mol, maxIters=250)
    return mol


def _mol_arrays(mol: Chem.Mol) -> tuple[np.ndarray, np.ndarray]:
    conf = mol.GetConformer()
    numbers = np.array([a.GetAtomicNum() for a in mol.GetAtoms()], dtype=int)
    pos = np.array([[conf.GetAtomPosition(i).x, conf.GetAtomPosition(i).y, conf.GetAtomPosition(i).z] for i in range(mol.GetNumAtoms())], dtype=float)
    return numbers, pos


@dataclass(frozen=True)
class SilaneSplit:
    silyl_numbers: np.ndarray
    silyl_pos: np.ndarray
    silyl_si_local: int  # index of Si within silyl fragment
    empty_dir: np.ndarray  # unit vector of the removed Si-LG bond (empty valence)
    leaving_numbers: np.ndarray
    leaving_pos: np.ndarray
    byproduct: str


def split_silane(candidate: Candidate, *, seed: int = 61453) -> SilaneSplit | None:
    """Cleave one Si-LG bond (Cl preferred, else amine N). Returns the silyl
    fragment (with the empty-valence direction) and the protonated leaving group,
    or None if the molecule has no such bond."""

    mol = _embed(candidate.smiles, seed)
    numbers, pos = _mol_arrays(mol)
    si_idx = next((i for i, z in enumerate(numbers) if z == _SI), None)
    if si_idx is None:
        return None
    si_atom = mol.GetAtomWithIdx(si_idx)
    lg_idx = None
    for nb in si_atom.GetNeighbors():
        if nb.GetAtomicNum() == _CL:
            lg_idx = nb.GetIdx()
            break
    if lg_idx is None:
        for nb in si_atom.GetNeighbors():
            if nb.GetAtomicNum() == _N:
                lg_idx = nb.GetIdx()
                break
    if lg_idx is None:
        return None

    empty_dir = pos[lg_idx] - pos[si_idx]
    empty_dir = empty_dir / max(float(np.linalg.norm(empty_dir)), 1e-8)

    rw = Chem.RWMol(mol)
    rw.RemoveBond(si_idx, lg_idx)
    frags = Chem.GetMolFrags(rw.GetMol(), sanitizeFrags=False)
    silyl_ids = next(f for f in frags if si_idx in f)
    leaving_ids = next(f for f in frags if lg_idx in f)

    silyl_numbers = numbers[list(silyl_ids)]
    silyl_pos = pos[list(silyl_ids)]
    silyl_si_local = list(silyl_ids).index(si_idx)

    # Protonate the leaving group at the atom that lost the Si bond.
    lg_numbers = list(numbers[list(leaving_ids)])
    lg_pos = list(pos[list(leaving_ids)])
    lg_local = list(leaving_ids).index(lg_idx)
    h_pos = lg_pos[lg_local] + (pos[lg_idx] - pos[si_idx]) / max(float(np.linalg.norm(pos[lg_idx] - pos[si_idx])), 1e-8) * 1.0
    lg_numbers.append(_H)
    lg_pos.append(h_pos)
    leaving_numbers = np.array(lg_numbers, dtype=int)
    leaving_pos = np.array(lg_pos, dtype=float)
    byproduct = Atoms(numbers=leaving_numbers).get_chemical_formula()
    return SilaneSplit(silyl_numbers, silyl_pos, silyl_si_local, empty_dir, leaving_numbers, leaving_pos, byproduct)


def _rotation_aligning(v_from: np.ndarray, v_to: np.ndarray) -> np.ndarray:
    a = v_from / max(float(np.linalg.norm(v_from)), 1e-8)
    b = v_to / max(float(np.linalg.norm(v_to)), 1e-8)
    v = np.cross(a, b)
    c = float(np.dot(a, b))
    if np.linalg.norm(v) < 1e-8:
        return np.eye(3) if c > 0 else -np.eye(3)
    vx = np.array([[0, -v[2], v[1]], [v[2], 0, -v[0]], [-v[1], v[0], 0]], dtype=float)
    return np.eye(3) + vx + vx @ vx * (1.0 / (1.0 + c))


def find_terminal_anchor(cluster: Atoms, site_kind: str) -> tuple[int, int] | None:
    """Return (anchor_index, terminal_H_index) for the reactive terminal site in a
    given cluster: the most surface-exposed O/N carrying an H and a Si neighbor."""

    element = _anchor_element(site_kind)
    bonds = classify_bonds(cluster)
    conn = connectivity_from_bonds(bonds, len(cluster))
    symbols = cluster.get_chemical_symbols()
    best = None
    for i, sym in enumerate(symbols):
        if sym != element:
            continue
        h = [j for j in conn[i] if symbols[j] == "H"]
        si = [j for j in conn[i] if symbols[j] == "Si"]
        # Ligand exchange only needs one transferable H plus a Si backbone. Requiring
        # both NH2 protons is too strict on relaxed geometries where one N-H can sit
        # just past the bond cutoff; prefer the anchor with the most H, then the most
        # surface-exposed.
        if not h or not si:
            continue
        score = (len(h), float(cluster.positions[i, 2]))
        if best is None or score > best[0]:
            best = (score, i, h[0])
    return (best[1], best[2]) if best else None


def build_ligand_exchange_product(cluster: Atoms, anchor: int, term_h: int, split: SilaneSplit) -> tuple[np.ndarray, np.ndarray, list[int]]:
    """Cluster with the terminal H removed and the silyl fragment bonded to the
    anchor. Returns (numbers, positions, frozen_core_indices)."""

    dir_out = cluster.positions[term_h] - cluster.positions[anchor]
    dir_out = dir_out / max(float(np.linalg.norm(dir_out)), 1e-8)

    keep = [i for i in range(len(cluster)) if i != term_h]
    base_numbers = cluster.get_atomic_numbers()[keep]
    base_pos = cluster.positions[keep]
    new_anchor = keep.index(anchor)

    # Rotate silyl so its empty valence points back toward the anchor (-dir_out),
    # then translate the Si to a bond length off the anchor along dir_out.
    rot = _rotation_aligning(split.empty_dir, -dir_out)
    sil_pos = (split.silyl_pos - split.silyl_pos[split.silyl_si_local]) @ rot.T
    si_target = base_pos[new_anchor] + dir_out * 1.68
    sil_pos = sil_pos + si_target

    numbers = np.concatenate([base_numbers, split.silyl_numbers])
    positions = np.vstack([base_pos, sil_pos])
    # Freeze the substrate core (everything except the anchor and the new silyl).
    frozen = [i for i in range(len(base_numbers)) if i != new_anchor]
    return numbers, positions, frozen


def build_associative_complex(cluster: Atoms, anchor: int, candidate: Candidate, *, seed: int = 1729, separation_A: float = 2.4) -> tuple[np.ndarray, np.ndarray, list[int]]:
    """Fallback for non-silane heads: place the intact molecule above the anchor.
    Returns (numbers, positions, frozen_core_indices)."""

    mol = _embed(candidate.smiles, seed)
    m_numbers, m_pos = _mol_arrays(mol)
    m_pos = m_pos - m_pos.mean(axis=0)
    zmid = float(np.median(cluster.positions[:, 2]))
    out = np.array([0.0, 0.0, 1.0 if cluster.positions[anchor, 2] >= zmid else -1.0])
    m_pos = m_pos + cluster.positions[anchor] + out * separation_A
    numbers = np.concatenate([cluster.get_atomic_numbers(), m_numbers])
    positions = np.vstack([cluster.positions, m_pos])
    frozen = list(range(len(cluster)))
    return numbers, positions, frozen


@dataclass(frozen=True)
class ReactionEndpoints:
    numbers: np.ndarray
    phys_positions: np.ndarray  # intact molecule H-bonded to the site
    chem_positions: np.ndarray  # silyl bonded to surface X; H-LG byproduct detached
    frozen_core: list[int]      # substrate atoms pinned in every NEB image
    forming_bond: tuple[int, int]  # surface X -- inhibitor Si
    breaking_bond: tuple[int, int]  # inhibitor Si -- leaving atom
    byproduct: str


def _embed_and_split_raw(candidate: Candidate, seed: int):
    """Embed the inhibitor and identify the Si-LG bond WITHOUT protonating the
    leaving group (the proton is supplied by the surface in the NEB endpoints).
    Returns (numbers, pos, si_idx, lg_idx, silyl_ids, leaving_ids, empty_dir)."""

    mol = _embed(candidate.smiles, seed)
    numbers, pos = _mol_arrays(mol)
    si_idx = next((i for i, z in enumerate(numbers) if z == _SI), None)
    if si_idx is None:
        return None
    si_atom = mol.GetAtomWithIdx(si_idx)
    lg_idx = next((nb.GetIdx() for nb in si_atom.GetNeighbors() if nb.GetAtomicNum() == _CL), None)
    if lg_idx is None:
        lg_idx = next((nb.GetIdx() for nb in si_atom.GetNeighbors() if nb.GetAtomicNum() == _N), None)
    if lg_idx is None:
        return None
    empty_dir = pos[lg_idx] - pos[si_idx]
    empty_dir = empty_dir / max(float(np.linalg.norm(empty_dir)), 1e-8)
    rw = Chem.RWMol(mol)
    rw.RemoveBond(si_idx, lg_idx)
    frags = Chem.GetMolFrags(rw.GetMol(), sanitizeFrags=False)
    silyl_ids = list(next(f for f in frags if si_idx in f))
    leaving_ids = list(next(f for f in frags if lg_idx in f))
    return numbers, pos, si_idx, lg_idx, silyl_ids, leaving_ids, empty_dir


def _rotation_about(axis: np.ndarray, angle_rad: float) -> np.ndarray:
    a = axis / max(float(np.linalg.norm(axis)), 1e-12)
    c, s = float(np.cos(angle_rad)), float(np.sin(angle_rad))
    x, y, z = a
    return np.array([
        [c + x * x * (1 - c), x * y * (1 - c) - z * s, x * z * (1 - c) + y * s],
        [y * x * (1 - c) + z * s, c + y * y * (1 - c), y * z * (1 - c) - x * s],
        [z * x * (1 - c) - y * s, z * y * (1 - c) + x * s, c + z * z * (1 - c)],
    ], dtype=float)


def _min_separation(cluster_pos: np.ndarray, mol_pos: np.ndarray, *, skip_cluster: int | None = None, skip_mol: int | None = None) -> float:
    d_min = np.inf
    for a in range(len(cluster_pos)):
        for b in range(len(mol_pos)):
            if a == skip_cluster and b == skip_mol:
                continue  # the intended H-bond / forming-bond contact
            d = float(np.linalg.norm(cluster_pos[a] - mol_pos[b]))
            d_min = min(d_min, d)
    return d_min


def build_reaction_endpoints(candidate: Candidate, cluster: Atoms, anchor: int, term_h: int, site_kind: str, *, seed: int = 1729) -> ReactionEndpoints | None:
    """Build atom-conserving physisorbed and chemisorbed endpoints (with the
    inhibitor present) for a terminal ligand-exchange reaction, suitable for a
    climbing-image NEB. The proton that transfers is the existing surface terminal
    H, so both endpoints share the same atom set/order (a NEB requirement)."""

    split = _embed_and_split_raw(candidate, seed)
    if split is None:
        return None
    m_numbers, m_pos, si_idx, lg_idx, silyl_ids, leaving_ids, empty_dir = split
    nc = len(cluster)
    dir_out = cluster.positions[term_h] - cluster.positions[anchor]
    dir_out = dir_out / max(float(np.linalg.norm(dir_out)), 1e-8)
    numbers = np.concatenate([cluster.get_atomic_numbers(), m_numbers])

    # Shared orientation: the empty Si valence (Si->leaving-atom direction) points
    # toward the surface (-dir_out), so the leaving atom sits between Si and the
    # surface and Si points outward. This is the ligand-exchange geometry for both
    # endpoints, keeping the phys->chem motion a short translation + proton hop
    # rather than a full Si/leaving-group swing through the cluster.
    rot0 = _rotation_aligning(empty_dir, -dir_out)

    # De-clash search: a single fixed azimuth can fuse the molecule's tail into a
    # protruding part of the amorphous cluster (positive-total-energy geometries
    # the frozen-core relaxation cannot escape). Scan deterministic azimuths about
    # the surface normal (and small standoff bumps as a last resort) and keep the
    # rotation with the largest minimum intermolecular separation. The SAME
    # azimuth is applied to both endpoints so the reaction path stays short.
    best = None  # (separation, rot, extra_standoff)
    for extra in (0.0, 0.3, 0.6):
        for k in range(8):
            rot_az = _rotation_about(dir_out, k * np.pi / 4.0)
            rot_try = rot_az @ rot0
            mol_try = (m_pos - m_pos[lg_idx]) @ rot_try.T + (cluster.positions[term_h] + dir_out * (1.9 + extra))
            sep = _min_separation(cluster.positions, mol_try, skip_cluster=term_h, skip_mol=lg_idx)
            if best is None or sep > best[0]:
                best = (sep, rot_try, extra)
        if best is not None and best[0] >= 1.5:
            break  # this standoff already yields a clash-free azimuth
    if best is None or best[0] < 1.0:
        return None  # no clash-free placement exists for this cluster/molecule
    _, rot, extra = best
    m_by_lg = (m_pos - m_pos[lg_idx]) @ rot.T   # molecule frame anchored on the leaving atom
    m_by_si = (m_pos - m_pos[si_idx]) @ rot.T   # ... and on Si

    # Physisorbed: intact molecule H-bonded through its leaving atom (amine N /
    # halide) to the surface terminal H (O-H...N), Si pointing away from the
    # surface. The tight leaving-atom--H contact is the real H-bond well; the
    # reaction only proceeds along the scan from this contact (a looser standoff
    # relaxes into an orientation where the ligand exchange stalls).
    phys_mol = m_by_lg + (cluster.positions[term_h] + dir_out * (1.9 + extra))
    phys_positions = np.vstack([cluster.positions, phys_mol])

    # Chemisorbed: Si covalently bonded to X (Surf-X-SiR3); the leaving group has
    # taken the proton and floats off as the volatile byproduct.
    chem_mol = m_by_si + (cluster.positions[anchor] + dir_out * 1.68)
    for k in leaving_ids:
        chem_mol[k] += dir_out * 2.4
    cluster_chem = cluster.positions.copy()
    cluster_chem[term_h] = chem_mol[lg_idx] + dir_out * 1.02  # proton transferred O->LG
    chem_positions = np.vstack([cluster_chem, chem_mol])

    frozen_core = [i for i in range(nc) if i not in (anchor, term_h)]
    byproduct = Atoms(numbers=np.append(m_numbers[leaving_ids], _H)).get_chemical_formula()
    return ReactionEndpoints(
        numbers=numbers, phys_positions=phys_positions, chem_positions=chem_positions,
        frozen_core=frozen_core, forming_bond=(anchor, nc + si_idx), breaking_bond=(nc + si_idx, nc + lg_idx),
        byproduct=byproduct,
    )


def find_bridge_bond(cluster: Atoms, site_kind: str) -> tuple[int, int] | None:
    """Return a (bridge_atom, Si) pair whose bond is cleaved in a bridge reaction."""

    element = _anchor_element(site_kind)
    bonds = classify_bonds(cluster)
    conn = connectivity_from_bonds(bonds, len(cluster))
    symbols = cluster.get_chemical_symbols()
    best = None
    for i, sym in enumerate(symbols):
        if sym != element:
            continue
        si = [j for j in conn[i] if symbols[j] == "Si"]
        h = [j for j in conn[i] if symbols[j] == "H"]
        # Siloxane -O- carries no H; the imide -NH- bridge carries exactly one.
        ok = len(si) >= 2 and (not h if element == "O" else len(h) <= 1)
        if ok:
            z = float(cluster.positions[i, 2])
            if best is None or z > best[0]:
                best = (z, i, si[0])
    return (best[1], best[2]) if best else None
