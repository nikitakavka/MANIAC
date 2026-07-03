from __future__ import annotations

import io
import math
from contextlib import redirect_stdout, redirect_stderr
from typing import Iterable

import numpy as np
from ase.io import read
from rdkit import Chem
from rdkit.Chem import AllChem

from asdkit.candidates.rules import literature_priors_for, score_candidates
from asdkit.core.schemas import CalcRecord, Candidate, CheckResult, RecordStatus

HARTREE_TO_EV = 27.211386245988
SITE_CLUSTER_SMILES = {
    "OH_isolated": "O[SiH3]",
    "NH2": "N[SiH3]",
    "NH": "N[SiH2]",
}


def _rdkit_atoms_and_positions(smiles: str, seed: int = 1729) -> tuple[np.ndarray, np.ndarray]:
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError(f"invalid SMILES: {smiles}")
    mol = Chem.AddHs(mol)
    params = AllChem.ETKDGv3()
    params.randomSeed = seed
    if AllChem.EmbedMolecule(mol, params) != 0:
        raise ValueError(f"3D embedding failed: {smiles}")
    AllChem.UFFOptimizeMolecule(mol, maxIters=250)
    conf = mol.GetConformer()
    numbers = np.array([atom.GetAtomicNum() for atom in mol.GetAtoms()], dtype=np.int32)
    positions = np.array([[conf.GetAtomPosition(i).x, conf.GetAtomPosition(i).y, conf.GetAtomPosition(i).z] for i in range(mol.GetNumAtoms())], dtype=float)
    positions -= positions.mean(axis=0)
    return numbers, positions


def _xtb_energy_ev(numbers: np.ndarray, positions_A: np.ndarray) -> float:
    from tblite.interface import Calculator

    buf = io.StringIO()
    with redirect_stdout(buf), redirect_stderr(buf):
        # tblite's low-level interface expects Bohr coordinates.
        calc = Calculator("GFN2-xTB", numbers, positions_A * 1.8897261246257702)
        calc.set("verbosity", 0)
        calc.set("max-iter", 500)
        calc.set("mixer-damping", 0.2)
        calc.set("temperature", 0.003)
        res = calc.singlepoint()
    return float(res.get("energy")) * HARTREE_TO_EV


def _tblite_ase_calc():
    """GFN2-xTB ASE calculator (tblite). Import is local so single-point-only
    callers never require the ASE integration to be importable."""

    from tblite.ase import TBLite

    return TBLite(method="GFN2-xTB", verbosity=0, accuracy=1.0, max_iterations=500)


def relax_geometry(
    numbers: np.ndarray,
    positions_A: np.ndarray,
    *,
    fmax: float = 0.10,
    max_steps: int = 200,
    fixed_indices: Iterable[int] | None = None,
    fixed_bond: tuple[int, int] | None = None,
) -> tuple[np.ndarray, float, bool]:
    """LBFGS relaxation on the GFN2 PES. Returns (positions_A, energy_eV, converged).

    ``fixed_indices`` pins substrate atoms (Kim freezes the surface); ``fixed_bond``
    constrains one bond length, used by the reaction-coordinate scan.
    """

    from ase import Atoms
    from ase.constraints import FixAtoms, FixBondLength
    from ase.optimize import LBFGS

    atoms = Atoms(numbers=np.asarray(numbers, dtype=int), positions=np.asarray(positions_A, dtype=float))
    constraints = []
    if fixed_indices:
        constraints.append(FixAtoms(indices=sorted(set(int(i) for i in fixed_indices))))
    if fixed_bond is not None:
        constraints.append(FixBondLength(int(fixed_bond[0]), int(fixed_bond[1])))
    if constraints:
        atoms.set_constraint(constraints)
    buf = io.StringIO()
    try:
        with redirect_stdout(buf), redirect_stderr(buf):
            atoms.calc = _tblite_ase_calc()
            opt = LBFGS(atoms, logfile=None)
            opt.run(fmax=fmax, steps=max_steps)
            energy = float(atoms.get_potential_energy())
            converged = bool(opt.converged())
        return np.array(atoms.positions, dtype=float), energy, converged
    except Exception:
        return np.asarray(positions_A, dtype=float), float("nan"), False


def relaxed_energy_ev(numbers: np.ndarray, positions_A: np.ndarray, **kw) -> tuple[float, np.ndarray, bool]:
    pos, energy, converged = relax_geometry(numbers, positions_A, **kw)
    return energy, pos, converged


def constrained_bond_scan(
    numbers: np.ndarray,
    positions_A: np.ndarray,
    *,
    bond: tuple[int, int],
    r_start: float,
    r_end: float,
    n_images: int = 8,
    fmax: float = 0.15,
    max_steps: int = 120,
    fixed_indices: Iterable[int] | None = None,
) -> list[tuple[float, float, bool]]:
    """Relaxed 1-D scan of one bond length: a cheap minimum-energy-path proxy for
    the Kim CI-NEB barrier. Returns [(r_A, energy_eV, converged)].

    ``fixed_indices`` pins the substrate core so the surface cannot reconstruct
    while the bond is driven (essential on larger clusters). The relaxed geometry
    is carried to the next image whenever it is finite, so each step is a small
    perturbation of the last — this keeps the SCF converged and avoids mid-path
    clashes that otherwise return non-finite energies.
    """

    i, j = int(bond[0]), int(bond[1])

    def _relax_at(r: float, seed_pos: np.ndarray):
        seed = seed_pos.copy()
        axis = seed[j] - seed[i]
        norm = float(np.linalg.norm(axis))
        axis = axis / norm if norm > 1e-8 else np.array([0.0, 0.0, 1.0])
        seed[j] = seed[i] + axis * float(r)
        return relax_geometry(numbers, seed, fmax=fmax, max_steps=max_steps, fixed_indices=fixed_indices, fixed_bond=(i, j))

    out: list[tuple[float, float, bool]] = []
    pos = np.asarray(positions_A, dtype=float).copy()
    r_prev: float | None = None
    for r in np.linspace(r_start, r_end, max(2, n_images)):
        relaxed, energy, converged = _relax_at(float(r), pos)
        # If the SCF crashes (non-finite), the driven step was too large and the
        # geometry clashed. Bisect toward the last good bond length, advancing the
        # carried geometry through the intermediate points, then retry.
        if not math.isfinite(energy) and r_prev is not None:
            lo = r_prev
            for _ in range(3):
                mid = 0.5 * (lo + float(r))
                rel_m, e_m, conv_m = _relax_at(mid, pos)
                if math.isfinite(e_m):
                    pos = rel_m
                    lo = mid
                else:
                    break
            relaxed, energy, converged = _relax_at(float(r), pos)
        out.append((float(r), energy, converged))
        # Carry the relaxed geometry for continuity, but only trust an unconverged
        # step when a substrate core is frozen; without a frozen core (e.g. the
        # bare-bridge scan) carrying an unconverged image lets the cluster
        # reconstruct downhill and fakes a barrierless reaction.
        if math.isfinite(energy) and (fixed_indices is not None or converged):
            pos = relaxed
            r_prev = float(r)
        elif r_prev is None:
            r_prev = float(r)
    return out


def distinguished_coordinate_barrier(
    numbers: np.ndarray,
    phys_positions: np.ndarray,
    *,
    forming_bond: tuple[int, int],
    frozen_indices: Iterable[int] | None = None,
    r_end: float | None = None,
    n_images: int = 9,
    fmax: float = 0.10,
    max_steps: int = 120,
) -> dict:
    """Inhibitor-present barrier by a relaxed distinguished-coordinate scan.

    Starting from the physisorbed supermolecule, the forming surface-X--Si bond is
    driven from its physisorbed length down to ``r_end`` while every other degree of
    freedom relaxes; the ligand exchange (Si-O forms, Si-LG breaks, proton hops)
    happens spontaneously along the way, so the chemisorbed product is *found*, not
    hand-built. This avoids the fragile atom-mapped NEB endpoints for the Si/leaving
    swap. Ea and dEr are referenced to the physisorbed start.
    """

    frozen = sorted(set(int(i) for i in (frozen_indices or [])))
    from ase import Atoms
    from ase.data import atomic_numbers as _Z, covalent_radii as _rcov

    numbers = np.asarray(numbers, dtype=int)
    i, j = int(forming_bond[0]), int(forming_bond[1])
    # Element-appropriate target bond length: Si-N is longer than Si-O, so a fixed
    # 1.65 A over-compresses Si-N and pushes the product point back up in energy.
    if r_end is None:
        r_end = float(_rcov[numbers[i]] + _rcov[numbers[j]]) - 0.15
    # Relax the physisorbed endpoint (core frozen) so the scan starts from a clean
    # minimum and e_phys is a real reference, not the placed geometry.
    start_pos, _, _ = relax_geometry(numbers, phys_positions, fixed_indices=frozen, fmax=fmax, max_steps=max_steps)
    if not np.all(np.isfinite(start_pos)):
        start_pos = np.asarray(phys_positions, dtype=float)
    atoms = Atoms(numbers=numbers, positions=start_pos)
    r_start = float(atoms.get_distance(i, j))
    if r_start <= r_end:
        r_start = r_end + 1.8
    scan = constrained_bond_scan(numbers, start_pos, bond=(i, j), r_start=r_start, r_end=r_end, n_images=n_images, fmax=fmax, max_steps=max_steps, fixed_indices=frozen)
    energies = [e for _, e, _ in scan if math.isfinite(e)]
    if len(energies) < 3:
        return {"converged": False, "Ea_eV": None, "dEr_eV": None, "path_energies": None, "n_images": len(energies)}
    e0 = energies[0]
    # Read the reaction from the minimum-energy path, not the endpoint: the product
    # is the deepest point (the scan may over-drive the bond past equilibrium into
    # compression, which raises the trailing points), and the barrier is the
    # highest point on the way in to that product.
    imin = min(range(len(energies)), key=lambda k: energies[k])
    e_prod = energies[imin]
    ea = max(energies[: imin + 1]) - e0
    d_er = e_prod - e0
    finite_frac = len(energies) >= max(3, int(0.7 * len(scan)))
    bound_product = e_prod < e0 - 0.05  # reached a real (exothermic) chemisorbed well
    converged = finite_frac and bound_product and imin >= 1
    return {
        "converged": converged,
        "Ea_eV": ea,
        "dEr_eV": d_er,
        "e_phys_eV": e0,
        "e_chem_eV": e_prod,
        "path_energies": energies,
        "n_images": len(energies),
        "product_index": imin,
    }


def neb_barrier(
    numbers: np.ndarray,
    phys_positions: np.ndarray,
    chem_positions: np.ndarray,
    *,
    frozen_indices: Iterable[int] | None = None,
    n_images: int = 7,
    fmax: float = 0.10,
    max_steps: int = 80,
    climb: bool = True,
    endpoint_steps: int = 120,
) -> dict:
    """Climbing-image GFN2 NEB between a physisorbed and chemisorbed endpoint.

    Returns a dict with Ea_eV / dEr_eV referenced to the (relaxed) physisorbed
    state, the path energies, and a converged flag. Any failure returns
    converged=False so the caller can fall back to the cheaper barrier proxy.
    """

    from ase import Atoms
    from ase.constraints import FixAtoms
    from ase.mep import NEB
    from ase.optimize import FIRE

    frozen = sorted(set(int(i) for i in (frozen_indices or [])))
    buf = io.StringIO()
    try:
        with redirect_stdout(buf), redirect_stderr(buf):
            def _endpoint(pos):
                atoms = Atoms(numbers=np.asarray(numbers, dtype=int), positions=np.asarray(pos, dtype=float))
                if frozen:
                    atoms.set_constraint(FixAtoms(indices=frozen))
                atoms.calc = _tblite_ase_calc()
                FIRE(atoms, logfile=None).run(fmax=fmax, steps=endpoint_steps)
                return atoms

            initial = _endpoint(phys_positions)
            final = _endpoint(chem_positions)
            images = [initial] + [initial.copy() for _ in range(n_images)] + [final]
            # improvedtangent gives a more stable band on floppy molecular paths;
            # a softer spring lets images spread around a clash instead of pushing
            # through it.
            neb = NEB(images, climb=climb, method="improvedtangent", k=0.1)
            neb.interpolate(method="idpp")
            for image in images[1:-1]:
                if frozen:
                    image.set_constraint(FixAtoms(indices=frozen))
                image.calc = _tblite_ase_calc()
            opt = FIRE(neb, logfile=None)
            opt.run(fmax=fmax, steps=max_steps)
            energies = [float(im.get_potential_energy()) for im in images]
            converged = bool(opt.converged())
        e_phys, e_chem = energies[0], energies[-1]
        if not all(math.isfinite(e) for e in energies):
            return {"converged": False, "Ea_eV": None, "dEr_eV": None, "path_energies": None, "n_images": len(energies)}
        return {
            "converged": converged,
            "Ea_eV": max(energies) - e_phys,
            "dEr_eV": e_chem - e_phys,
            "e_phys_eV": e_phys,
            "e_chem_eV": e_chem,
            "path_energies": energies,
            "n_images": len(energies),
        }
    except Exception as exc:  # pragma: no cover - NEB/backend dependent
        return {"converged": False, "Ea_eV": None, "dEr_eV": None, "path_energies": None, "n_images": 0, "error": str(exc)}


def _combined(numbers_a: np.ndarray, pos_a: np.ndarray, numbers_b: np.ndarray, pos_b: np.ndarray, separation_A: float = 3.0) -> tuple[np.ndarray, np.ndarray]:
    span_a = float(np.max(pos_a[:, 0]) - np.min(pos_a[:, 0])) if len(pos_a) else 0.0
    shifted_b = pos_b.copy()
    shifted_b[:, 0] += span_a / 2.0 + separation_A
    return np.concatenate([numbers_a, numbers_b]), np.vstack([pos_a, shifted_b])


def _ase_atoms_and_positions(path: str) -> tuple[np.ndarray, np.ndarray]:
    atoms = read(path)
    numbers = np.array(atoms.get_atomic_numbers(), dtype=np.int32)
    positions = np.array(atoms.positions, dtype=float)
    positions -= positions.mean(axis=0)
    return numbers, positions


def interaction_proxy_ev(candidate: Candidate, site_kind: str, site_cluster_path: str | None = None) -> dict[str, float | bool | str]:
    if site_cluster_path is None and site_kind not in SITE_CLUSTER_SMILES:
        raise ValueError(f"unsupported site cluster {site_kind}")
    cn, cp = _rdkit_atoms_and_positions(candidate.smiles)
    cluster_source = "surface_derived" if site_cluster_path is not None else "proxy_smiles"
    if site_cluster_path is not None:
        sn, sp = _ase_atoms_and_positions(site_cluster_path)
    else:
        sn, sp = _rdkit_atoms_and_positions(SITE_CLUSTER_SMILES[site_kind])
    xn, xp = _combined(cn, cp, sn, sp)
    e_c = _xtb_energy_ev(cn, cp)
    e_s = _xtb_energy_ev(sn, sp)
    try:
        e_x = _xtb_energy_ev(xn, xp)
        return {"candidate_energy_eV": e_c, "site_energy_eV": e_s, "complex_energy_eV": e_x, "interaction_proxy_eV": e_x - e_c - e_s, "complex_converged": True, "site_cluster_source": cluster_source, "site_cluster_path": site_cluster_path}
    except Exception as exc:
        # Keep the mandatory xTB cross-check auditable: molecule and real site-cluster
        # single-points succeeded, while the weakly bound separated complex did not.
        return {"candidate_energy_eV": e_c, "site_energy_eV": e_s, "complex_energy_eV": e_c + e_s, "interaction_proxy_eV": 0.0, "complex_converged": False, "complex_error": str(exc), "site_cluster_source": cluster_source, "site_cluster_path": site_cluster_path}


def crosscheck_finalists(candidates: Iterable[Candidate], *, top_n: int = 3, site_kinds: tuple[str, ...] = ("OH_isolated", "NH2", "NH"), representative_clusters: dict[str, str] | None = None) -> CalcRecord:
    # Surface Builder v2 can pass representative cluster files here. The current
    # MVP still uses deterministic proxy clusters when no exported cluster is
    # available, but the record now preserves the surface-cluster provenance.
    finalists = score_candidates(candidates)[:top_n]
    results: list[dict[str, object]] = []
    checks: list[CheckResult] = []
    status = RecordStatus.accepted
    for cand in finalists:
        for site in site_kinds:
            try:
                cluster_path = (representative_clusters or {}).get(site)
                energies = interaction_proxy_ev(cand, site, cluster_path)
                prior = next((p for p in literature_priors_for(cand.id) if p.site_kind == site), None)
                disagreement = False
                prior_missing = prior is None
                if prior is not None:
                    # Cluster interaction proxies are not reaction energies; only flag sign-scale inversions.
                    disagreement = abs(float(energies["interaction_proxy_eV"]) - prior.mean_eV) > max(1.5, 4 * prior.sigma_eV)
                complex_converged = bool(energies.get("complex_converged", False))
                results.append({"candidate_id": cand.id, "site_kind": site, "site_cluster_path": cluster_path, "cluster_source": "surface_derived" if cluster_path else "proxy_smiles", "xtb": energies, "literature_prior": prior.model_dump(mode="json") if prior else None, "prior_missing": prior_missing, "disagreement_flag": disagreement, "complex_converged": complex_converged})
                checks.append(CheckResult(name=f"xtb_{cand.id}_{site}", passed=complex_converged, message="GFN2-xTB molecule/site/complex completed" if complex_converged else "GFN2-xTB molecule and site completed; separated complex did not converge"))
                checks.append(CheckResult(name=f"prior_{cand.id}_{site}", passed=not prior_missing, message="literature prior present" if not prior_missing else "literature prior missing; keep finalist as suspect/tooling-gap"))
                if disagreement or not complex_converged or prior_missing:
                    status = RecordStatus.suspect
            except Exception as exc:  # pragma: no cover - exercised when local xTB backend unavailable
                results.append({"candidate_id": cand.id, "site_kind": site, "error": str(exc)})
                checks.append(CheckResult(name=f"xtb_{cand.id}_{site}", passed=False, message=str(exc)))
                status = RecordStatus.suspect
    return CalcRecord(
        kind="xtb_crosscheck",
        tier="xtb",
        inputs={"candidate_ids": [c.id for c in finalists], "top_n": top_n, "site_kinds": list(site_kinds), "representative_clusters": representative_clusters or {}, "method": "GFN2-xTB via tblite 0.6.0"},
        outputs={"crosschecks": results},
        checks=checks,
        status=status,
    )
