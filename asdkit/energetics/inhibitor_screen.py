from __future__ import annotations

"""Kim-style inhibitor screening on GIVEN site clusters (GFN2/xTB via tblite).

Pipeline: rule pre-filter -> for each (candidate, surface, site) build and relax
physisorbed/chemisorbed states -> reaction energy delta_Er and a barrier proxy
Ea -> thermodynamic + kinetic gates -> per-surface reactivity -> GS-vs-NGS
selectivity verdict, all wrapped in a CalcRecord with provenance and Kim-anchor
validation. Surfaces are inputs; this module never builds them.

Barrier proxy (deviation from the plan's "bond_scan primary", recorded here):
terminal ligand-exchange barriers use a calibrated BEP relation on the GFN2
reaction energy (robust for arbitrary inhibitors), while bridge reactions use the
real relaxed constrained bond-scan primitive. Method is recorded per site. GFN2 is
not DFT; proxies are for signs/orderings, not DFT-equivalent barriers.
"""

import math
from dataclasses import dataclass
from typing import Any, Iterable, Literal

from ase.io import read

from asdkit.candidates.rules import screening_prior_for, score_candidates
from asdkit.core.schemas import (
    CalcRecord,
    CalcTier,
    Candidate,
    CheckResult,
    ReactionEnergetics,
    RecordStatus,
    SelectivityVerdict,
    SiteReactivityRecord,
    SurfaceReactivity,
)
from asdkit.energetics import complex_builder as cb
from asdkit.energetics.xtb_finalists import constrained_bond_scan, distinguished_coordinate_barrier, relax_geometry

BEP_ALPHA = 0.40
BEP_BETA = 0.75
# A terminal ligand-exchange barrier above this is physically implausible and is
# taken as a sign the reaction-path scan did not converge to a real saddle.
REFINE_MAX_PLAUSIBLE_EA_EV = 3.0
_TERMINAL_KINDS = ("OH_isolated", "OH_vicinal", "OH_geminal", "NH2", "NH")


class _RelaxCache:
    """Run-scoped memo for GFN2 relaxations whose energy does not depend on the
    full (candidate, surface, site) triple. The bare-cluster energy depends only
    on (cluster_path, site_kind); the free-molecule and leaving-group energies
    depend only on the candidate. Memoizing collapses O(candidates x sites)
    redundant relaxations to O(unique species). A fresh cache is created per run,
    so nothing leaks across runs or is shared with monkeypatched tests."""

    def __init__(self) -> None:
        self._d: dict[Any, Any] = {}

    def cluster_energy(self, cluster, core: list[int], cluster_path: str, site_kind: str, rk: dict) -> tuple[float, bool]:
        key = ("cluster", cluster_path, site_kind)
        if key not in self._d:
            _, e, conv = relax_geometry(cluster.get_atomic_numbers(), cluster.positions, fixed_indices=core, **rk)
            self._d[key] = (e, conv)
        return self._d[key]

    def free_molecule_energy(self, candidate: Candidate, rk: dict) -> tuple[float, bool]:
        key = ("free_mol", candidate.smiles)
        if key not in self._d:
            _, e, conv = relax_geometry(*_mol(candidate), **rk)
            self._d[key] = (e, conv)
        return self._d[key]

    def silane_split(self, candidate: Candidate, rk: dict):
        key = ("split", candidate.smiles)
        if key not in self._d:
            split = cb.split_silane(candidate)
            if split is None:
                self._d[key] = (None, None, None)
            else:
                _, e, conv = relax_geometry(split.leaving_numbers, split.leaving_pos, **rk)
                self._d[key] = (split, e, conv)
        return self._d[key]


@dataclass(frozen=True)
class ScreenConfig:
    top_n: int = 8
    site_kinds: tuple[str, ...] = _TERMINAL_KINDS
    n_images: int = 8
    fmax: float = 0.10
    max_steps: int = 200
    ea_threshold_eV: float = 1.0
    # Kinetic preference (min GS Ea - min NGS Ea) required to call a candidate
    # NGS-selective; 0.2 eV is a ~2-order-of-magnitude rate preference at 423 K.
    margin_threshold_eV: float = 0.2
    T_K: float = 423.15
    max_atoms_per_cluster: int = 120
    kinetic_width_eV: float = 0.25
    smoke: bool = False
    # Tier-2 reaction path: "auto" = tier-1 only (BEP terminal + bond-scan bridge);
    # "reaction_path" = refine the top-refine_top_k finalists' terminal sites with a
    # relaxed distinguished-coordinate scan of the forming Si-X bond (a real
    # inhibitor-present barrier), accepting the refined Ea only when it converges to
    # a plausible path (otherwise the tier-1 value stands).
    barrier_mode: Literal["auto", "reaction_path"] = "auto"
    refine_top_k: int = 3
    path_images: int = 9
    path_fmax: float = 0.10
    path_max_steps: int = 120
    # ``screen-inhibitors`` must not spend xTB budget on precursor records by
    # default, even when the shared candidate library contains both inhibitors and
    # Si precursors. Kim anchors are kept in the run when present so the screen can
    # still reproduce/check the original DMATMS-vs-ETS qualitative ordering after
    # moving from the four-molecule example set to a larger reusable library.
    candidate_roles: tuple[str, ...] = ("inhibitor",)
    anchor_candidate_ids: tuple[str, ...] = ("DMATMS", "ETS")

    def resolved(self) -> "ScreenConfig":
        if not self.smoke:
            return self
        return ScreenConfig(
            top_n=min(self.top_n, 3),
            site_kinds=self.site_kinds,
            n_images=4,
            fmax=0.25,
            max_steps=60,
            ea_threshold_eV=self.ea_threshold_eV,
            margin_threshold_eV=self.margin_threshold_eV,
            T_K=self.T_K,
            max_atoms_per_cluster=min(self.max_atoms_per_cluster, 60),
            kinetic_width_eV=self.kinetic_width_eV,
            smoke=True,
            barrier_mode=self.barrier_mode,
            refine_top_k=self.refine_top_k,
            path_images=min(self.path_images, 6),
            path_fmax=max(self.path_fmax, 0.2),
            path_max_steps=min(self.path_max_steps, 60),
            candidate_roles=self.candidate_roles,
            anchor_candidate_ids=self.anchor_candidate_ids,
        )


# A relaxed cluster+molecule complex that lands tens of eV from its reactants is a
# nonphysical clash (e.g. an associative placement that overlapped atoms), not a
# real reaction energy. Reject it rather than let it poison a verdict/margin.
SANITY_MAX_ABS_EV = 50.0


def _sane(x: float) -> bool:
    return math.isfinite(x) and abs(x) <= SANITY_MAX_ABS_EV


def _bep_barrier(delta_Er_eV: float) -> float:
    return max(0.05, BEP_ALPHA * delta_Er_eV + BEP_BETA)


def _blocking_probability(thermo_pass: bool, Ea_eV: float | None, cfg: ScreenConfig) -> float:
    if not thermo_pass or Ea_eV is None or not math.isfinite(Ea_eV):
        return 0.0
    # Saturating logistic on the kinetic margin (heuristic blocking probability,
    # not an absolute Arrhenius rate): Ea well below threshold -> ~1, above -> ~0.
    x = (cfg.ea_threshold_eV - Ea_eV) / max(cfg.kinetic_width_eV, 1e-6)
    return float(1.0 / (1.0 + math.exp(-x)))


def three_state_energetics(candidate: Candidate, site_kind: str, cluster_path: str, cfg: ScreenConfig, cache: "_RelaxCache | None" = None) -> tuple[ReactionEnergetics, list[str]]:
    cache = cache if cache is not None else _RelaxCache()
    notes: list[str] = []
    template = cb.infer_reaction_template(candidate, site_kind)
    cluster = read(cluster_path)
    if len(cluster) > cfg.max_atoms_per_cluster:
        notes.append(f"cluster {len(cluster)} atoms > max {cfg.max_atoms_per_cluster}; skipped")
        return ReactionEnergetics(reaction_template=template.kind, barrier_method="failed"), notes

    rk = dict(fmax=cfg.fmax, max_steps=cfg.max_steps)

    if template.kind in {"bridge_cleave", "bridge_swap"}:
        bond = cb.find_bridge_bond(cluster, site_kind)
        if bond is None:
            notes.append(f"no {site_kind} bridge bond found in cluster")
            return ReactionEnergetics(reaction_template=template.kind, barrier_method="failed"), notes
        r0 = float(cluster.get_distance(bond[0], bond[1]))
        scan = constrained_bond_scan(cluster.get_atomic_numbers(), cluster.positions, bond=bond, r_start=r0, r_end=r0 + 1.3, n_images=cfg.n_images)
        energies = [e for _, e, _ in scan if math.isfinite(e)]
        conv = all(c for *_, c in scan) and len(energies) == len(scan)
        if len(energies) < 2:
            notes.append("bridge scan failed to produce a curve")
            return ReactionEnergetics(reaction_template=template.kind, barrier_method="failed", phys_converged=conv), notes
        e0 = energies[0]
        ea = max(energies) - e0
        d_er = energies[-1] - e0  # cost to open the bridge (proxy)
        notes.append("bridge reaction: bond-scan opening-cost proxy (no inhibitor insertion)")
        return ReactionEnergetics(
            e_phys_eV=e0, e_chem_eV=energies[-1], e_ts_proxy_eV=e0 + ea,
            delta_Er_eV=d_er, Ea_proxy_eV=ea, barrier_method="bond_scan",
            phys_converged=conv, chem_converged=conv, byproduct=None, reaction_template=template.kind,
        ), notes

    # Terminal ligand-exchange (silane) or associative-adsorption fallback.
    anchor = cb.find_terminal_anchor(cluster, site_kind)
    if anchor is None:
        notes.append(f"terminal {site_kind} site not present in cluster")
        return ReactionEnergetics(reaction_template=template.kind, barrier_method="failed"), notes
    anchor_i, term_h = anchor
    core = [i for i in range(len(cluster)) if i not in (anchor_i, term_h)]
    e_cluster, cl_conv = cache.cluster_energy(cluster, core, cluster_path, site_kind, rk)
    e_inhib, in_conv = cache.free_molecule_energy(candidate, rk)

    split, e_leave, lv_conv = cache.silane_split(candidate, rk) if template.silane else (None, None, None)
    if split is not None:
        numbers, positions, frozen = cb.build_ligand_exchange_product(cluster, anchor_i, term_h, split)
        _, e_prod, pr_conv = relax_geometry(numbers, positions, fixed_indices=frozen, **rk)
        d_er = (e_prod + e_leave) - (e_cluster + e_inhib)
        ea = _bep_barrier(d_er) if _sane(d_er) else None
        notes.append(f"ligand exchange releasing {split.byproduct}; Ea via calibrated BEP")
        return ReactionEnergetics(
            e_phys_eV=e_cluster + e_inhib, e_chem_eV=e_prod + e_leave, e_ts_proxy_eV=(e_cluster + e_inhib + ea) if ea is not None else None,
            delta_Er_eV=d_er if _sane(d_er) else None, Ea_proxy_eV=ea,
            barrier_method="bep_endpoint" if ea is not None else "failed",
            phys_converged=bool(cl_conv and in_conv), chem_converged=bool(pr_conv and lv_conv),
            byproduct=split.byproduct, reaction_template=template.kind,
        ), notes

    # Associative fallback (non-silane heads, e.g. beta-dicarbonyl).
    numbers, positions, frozen = cb.build_associative_complex(cluster, anchor_i, candidate)
    _, e_complex, cx_conv = relax_geometry(numbers, positions, fixed_indices=frozen, **rk)
    d_er = e_complex - (e_cluster + e_inhib)
    ea = _bep_barrier(d_er) if _sane(d_er) else None
    notes.append("non-silane head: associative-adsorption proxy (no bond exchange)")
    return ReactionEnergetics(
        e_phys_eV=e_cluster + e_inhib, e_chem_eV=e_complex, e_ts_proxy_eV=(e_cluster + e_inhib + ea) if ea is not None else None,
        delta_Er_eV=d_er if _sane(d_er) else None, Ea_proxy_eV=ea,
        barrier_method="bep_endpoint" if ea is not None else "failed",
        phys_converged=bool(cl_conv and in_conv), chem_converged=bool(cx_conv),
        byproduct=None, reaction_template=template.kind,
    ), notes


def _mol(candidate: Candidate):
    from asdkit.energetics.xtb_finalists import _rdkit_atoms_and_positions

    return _rdkit_atoms_and_positions(candidate.smiles)


def screen_site(candidate: Candidate, surface_role: str, material: str, site_kind: str, cluster_path: str, site_density_nm2: float | None, cfg: ScreenConfig, cache: "_RelaxCache | None" = None) -> SiteReactivityRecord:
    energetics, notes = three_state_energetics(candidate, site_kind, cluster_path, cfg, cache)
    d_er = energetics.delta_Er_eV
    ea = energetics.Ea_proxy_eV
    thermo = bool(d_er is not None and d_er < 0.0)
    kinetic = bool(ea is not None and ea <= cfg.ea_threshold_eV)
    prior = screening_prior_for(candidate.id, site_kind)
    prior_sign_agrees = None
    if prior is not None and d_er is not None:
        prior_sign_agrees = (d_er < 0) == (prior.mean_eV < 0)
    status = RecordStatus.accepted
    if energetics.barrier_method == "failed" or not energetics.phys_converged or not energetics.chem_converged or prior_sign_agrees is False:
        status = RecordStatus.suspect
    return SiteReactivityRecord(
        candidate_id=candidate.id, surface_role=surface_role, material=material, site_kind=site_kind,
        site_cluster_path=cluster_path, site_density_nm2=site_density_nm2, energetics=energetics,
        thermo_gate_pass=thermo, kinetic_gate_pass=kinetic,
        blocking_probability=_blocking_probability(thermo, ea, cfg),
        literature_prior=prior, prior_sign_agrees=prior_sign_agrees, status=status, notes=notes,
    )


def screen_surface(candidate: Candidate, surface_role: str, surface: dict[str, Any], cfg: ScreenConfig, cache: "_RelaxCache | None" = None) -> SurfaceReactivity:
    material = surface.get("material", "unknown")
    clusters: dict[str, str] = surface.get("clusters", {})
    densities: dict[str, float] = surface.get("site_densities_nm2", {})
    records: list[SiteReactivityRecord] = []
    for site_kind, path in clusters.items():
        if site_kind not in cfg.site_kinds and site_kind not in cb.BRIDGE_KINDS:
            continue
        records.append(screen_site(candidate, surface_role, material, site_kind, path, densities.get(site_kind), cfg, cache))
    terminal = [r for r in records if r.site_kind in cb.TERMINAL_KINDS]
    reacts = any(r.thermo_gate_pass and r.kinetic_gate_pass for r in terminal)
    unblocked_bridges = [r.site_kind for r in records if r.site_kind in cb.BRIDGE_KINDS and not (r.thermo_gate_pass and r.kinetic_gate_pass)]
    return SurfaceReactivity(
        candidate_id=candidate.id, surface_role=surface_role, material=material, site_records=records,
        reacts=reacts, unblocked_bridge_kinds=unblocked_bridges,
        site_blocking_probabilities={r.site_kind: r.blocking_probability for r in records},
    )


MARGIN_CAP_EV = 5.0


def _reactive_terminal_eas(surf: SurfaceReactivity) -> list[float]:
    return [r.energetics.Ea_proxy_eV for r in surf.site_records if r.site_kind in cb.TERMINAL_KINDS and r.thermo_gate_pass and r.kinetic_gate_pass and r.energetics.Ea_proxy_eV is not None]


def _verdict_fields(gs_r: SurfaceReactivity, ngs_r: SurfaceReactivity, cfg: ScreenConfig) -> dict[str, Any]:
    """Margin-based selectivity (Kim's Filter-4 relative logic).

    Passivation is a kinetic competition between the easiest reactive channel on
    each surface: margin = min Ea(reactive GS terminal) - min Ea(reactive NGS
    terminal). A GS with no reactive channel does not compete (margin capped
    high). A candidate is selective when it reacts on the NGS and prefers it
    kinetically by at least cfg.margin_threshold_eV -- so a molecule that reacts
    on both surfaces but with a decisively lower NGS barrier still selects,
    which a binary reacts/inert verdict cannot express.
    """

    gs_eas = _reactive_terminal_eas(gs_r)
    ngs_eas = _reactive_terminal_eas(ngs_r)
    gs_min = min(gs_eas) if gs_eas else MARGIN_CAP_EV
    ngs_min = min(ngs_eas) if ngs_eas else MARGIN_CAP_EV
    margin = float(max(-MARGIN_CAP_EV, min(MARGIN_CAP_EV, gs_min - ngs_min)))
    reacts_on_ngs = ngs_r.reacts
    return {
        "reacts_on_NGS": reacts_on_ngs,
        "inert_on_GS": not gs_r.reacts,
        "selective": bool(reacts_on_ngs and margin >= cfg.margin_threshold_eV),
        "selectivity_margin_eV": margin,
    }


def screen_candidate(candidate: Candidate, gs: dict[str, Any], ngs: dict[str, Any], cfg: ScreenConfig, cache: "_RelaxCache | None" = None) -> SelectivityVerdict:
    cache = cache if cache is not None else _RelaxCache()
    gs_r = screen_surface(candidate, "GS", gs, cfg, cache)
    ngs_r = screen_surface(candidate, "NGS", ngs, cfg, cache)
    status = RecordStatus.accepted
    if any(r.status == RecordStatus.suspect for r in gs_r.site_records + ngs_r.site_records):
        status = RecordStatus.suspect
    return SelectivityVerdict(
        candidate_id=candidate.id, gs_material=gs_r.material, ngs_material=ngs_r.material,
        ngs=ngs_r, gs=gs_r, status=status, **_verdict_fields(gs_r, ngs_r, cfg),
    )


def _rescore_record(record: SiteReactivityRecord, cfg: ScreenConfig) -> SiteReactivityRecord:
    e = record.energetics
    d_er, ea = e.delta_Er_eV, e.Ea_proxy_eV
    thermo = bool(d_er is not None and d_er < 0.0)
    kinetic = bool(ea is not None and ea <= cfg.ea_threshold_eV)
    prior = record.literature_prior
    psa = None if (prior is None or d_er is None) else ((d_er < 0) == (prior.mean_eV < 0))
    status = RecordStatus.accepted
    if e.barrier_method == "failed" or not e.phys_converged or not e.chem_converged or psa is False:
        status = RecordStatus.suspect
    return record.model_copy(update={
        "thermo_gate_pass": thermo, "kinetic_gate_pass": kinetic,
        "blocking_probability": _blocking_probability(thermo, ea, cfg),
        "prior_sign_agrees": psa, "status": status,
    })


def _reaction_path_refine_energetics(candidate: Candidate, record: SiteReactivityRecord, cfg: ScreenConfig):
    """Try to replace a terminal site's BEP barrier with a converged, plausible
    reaction-path (distinguished-coordinate) barrier. Returns an updated
    ReactionEnergetics, or None to keep the tier-1 value (non-silane, no endpoints,
    or a non-converged/implausible path)."""

    e = record.energetics
    if e.reaction_template != "ligand_exchange" or record.site_kind not in cb.TERMINAL_KINDS or not record.site_cluster_path:
        return None
    cluster = read(record.site_cluster_path)
    anchor = cb.find_terminal_anchor(cluster, record.site_kind)
    if anchor is None:
        return None
    ep = cb.build_reaction_endpoints(candidate, cluster, anchor[0], anchor[1], record.site_kind)
    if ep is None:
        return None
    res = distinguished_coordinate_barrier(ep.numbers, ep.phys_positions, forming_bond=ep.forming_bond, frozen_indices=ep.frozen_core, n_images=cfg.path_images, fmax=cfg.path_fmax, max_steps=cfg.path_max_steps)
    ea, d_er = res.get("Ea_eV"), res.get("dEr_eV")
    # The barrier function already reads Ea/dEr from the minimum-energy path (product
    # = deepest point, barrier = highest point before it) and only reports
    # converged when it reached a bound exothermic product. Here we only enforce a
    # plausible barrier magnitude; otherwise the tier-1 BEP value stands.
    if not res.get("converged") or ea is None or d_er is None or not math.isfinite(ea) or ea < 0.0 or ea > REFINE_MAX_PLAUSIBLE_EA_EV:
        return None
    return e.model_copy(update={
        "delta_Er_eV": d_er, "Ea_proxy_eV": ea, "e_phys_eV": res.get("e_phys_eV"), "e_chem_eV": res.get("e_chem_eV"),
        "e_ts_proxy_eV": (res.get("e_phys_eV") or 0.0) + ea, "barrier_method": "drc_scan", "byproduct": ep.byproduct,
        "reaction_path_energies": res.get("path_energies"), "reaction_path_n_images": res.get("n_images"), "reaction_path_converged": True,
    })


def _refine_surface(candidate: Candidate, surf: SurfaceReactivity, cfg: ScreenConfig) -> SurfaceReactivity:
    new_records: list[SiteReactivityRecord] = []
    for r in surf.site_records:
        upd = _reaction_path_refine_energetics(candidate, r, cfg)
        new_records.append(_rescore_record(r.model_copy(update={"energetics": upd, "notes": r.notes + ["reaction-path-refined"]}), cfg) if upd is not None else r)
    terminal = [r for r in new_records if r.site_kind in cb.TERMINAL_KINDS]
    return surf.model_copy(update={
        "site_records": new_records,
        "reacts": any(r.thermo_gate_pass and r.kinetic_gate_pass for r in terminal),
        "unblocked_bridge_kinds": [r.site_kind for r in new_records if r.site_kind in cb.BRIDGE_KINDS and not (r.thermo_gate_pass and r.kinetic_gate_pass)],
        "site_blocking_probabilities": {r.site_kind: r.blocking_probability for r in new_records},
    })


def _refine_verdict(candidate: Candidate, v: SelectivityVerdict, cfg: ScreenConfig) -> SelectivityVerdict:
    gs = _refine_surface(candidate, v.gs, cfg)
    ngs = _refine_surface(candidate, v.ngs, cfg)
    status = RecordStatus.suspect if any(r.status == RecordStatus.suspect for r in gs.site_records + ngs.site_records) else RecordStatus.accepted
    return v.model_copy(update={"gs": gs, "ngs": ngs, "status": status, **_verdict_fields(gs, ngs, cfg)})


def validate_against_kim_anchors(verdicts: list[SelectivityVerdict], *, margin_threshold_eV: float = 0.2) -> list[CheckResult]:
    """Kim-anchor checks on the *relative* kinetics (margin), matching Kim's own
    relative selectivity logic: a probe may react on both surfaces at the GFN2
    level as long as it kinetically prefers the Kim-assigned one."""

    by_id = {v.candidate_id: v for v in verdicts}
    checks: list[CheckResult] = []
    dm = by_id.get("DMATMS")
    if dm is not None:
        # SiO2-preferring: reacts on the GS and is either NGS-inert or prefers the
        # GS kinetically (margin = minEa(GS) - minEa(NGS) decisively negative).
        ok = dm.gs.reacts and (not dm.ngs.reacts or dm.selectivity_margin_eV <= -margin_threshold_eV)
        checks.append(CheckResult(name="anchor_DMATMS_SiO2_selective", passed=bool(ok), value=dm.selectivity_margin_eV, message="Kim: DMATMS prefers SiO2 -OH (kinetic margin)" if ok else "DMATMS did not reproduce SiO2 preference (GFN2!=DFT)"))
    ets = by_id.get("ETS")
    if ets is not None:
        # SiN-preferring: reacts on the NGS and does not prefer the oxide.
        ok = ets.ngs.reacts and ets.selectivity_margin_eV >= 0.0
        checks.append(CheckResult(name="anchor_ETS_SiN_selective", passed=bool(ok), value=ets.selectivity_margin_eV, message="Kim: ETS reacts on SiN -NH2/-NH and prefers it" if ok else "ETS did not reproduce SiN preference (GFN2!=DFT)"))
    all_records = [r for v in verdicts for r in v.gs.site_records + v.ngs.site_records]
    checked = [r for r in all_records if r.prior_sign_agrees is not None]
    agree = [r for r in checked if r.prior_sign_agrees]
    if checked:
        checks.append(CheckResult(name="delta_Er_sign_vs_priors", passed=len(agree) == len(checked), value=float(len(agree)) / len(checked), message=f"{len(agree)}/{len(checked)} reaction-energy signs match Kim priors"))
    return checks


def select_screening_candidates(candidates: Iterable[Candidate], cfg: ScreenConfig) -> tuple[list[Candidate], dict[str, Any], list[CheckResult]]:
    candidate_list = list(candidates)
    ranked_all = score_candidates(candidate_list)
    allowed_roles = set(cfg.candidate_roles)
    ranked_pool = [c for c in ranked_all if not allowed_roles or c.role in allowed_roles]
    finalists = list(ranked_pool[: cfg.top_n])
    finalist_ids = {c.id for c in finalists}
    by_id = {c.id: c for c in ranked_pool}
    forced_anchors: list[str] = []
    missing_anchors: list[str] = []
    for cid in cfg.anchor_candidate_ids:
        cand = by_id.get(cid)
        if cand is None:
            missing_anchors.append(cid)
        elif cid not in finalist_ids:
            finalists.append(cand)
            finalist_ids.add(cid)
            forced_anchors.append(cid)
    excluded_by_role = [c.id for c in ranked_all if allowed_roles and c.role not in allowed_roles]
    checks = [
        CheckResult(
            name="candidate_role_filter",
            passed=True,
            message=(
                f"screening roles={sorted(allowed_roles) if allowed_roles else 'all'}; "
                f"kept {len(ranked_pool)}/{len(ranked_all)} candidates, excluded_by_role={excluded_by_role}"
            ),
        ),
        CheckResult(name="screening_candidates_present", passed=bool(finalists), value=float(len(finalists)), message=f"selected {len(finalists)} candidates for inhibitor screening"),
    ]
    selection = {
        "input_candidate_ids": [c.id for c in ranked_all],
        "candidate_roles": list(cfg.candidate_roles),
        "ranked_pool_ids": [c.id for c in ranked_pool],
        "top_n": cfg.top_n,
        "anchor_candidate_ids": list(cfg.anchor_candidate_ids),
        "forced_anchor_candidate_ids": forced_anchors,
        "missing_anchor_candidate_ids": missing_anchors,
        "excluded_by_role_candidate_ids": excluded_by_role,
        "selected_candidate_ids": [c.id for c in finalists],
    }
    return finalists, selection, checks


def _surface_input_checks(surface_input: dict[str, Any]) -> list[CheckResult]:
    gs = surface_input.get("GS", {})
    ngs = surface_input.get("NGS", {})
    statuses = surface_input.get("_surface_record_statuses", {})
    checks = [
        CheckResult(
            name="surface_clusters_present",
            passed=bool(gs.get("clusters")) and bool(ngs.get("clusters")),
            message=f"GS clusters={len(gs.get('clusters', {}))}; NGS clusters={len(ngs.get('clusters', {}))}",
        )
    ]
    if statuses:
        ok = all(str(v) == RecordStatus.accepted.value for v in statuses.values())
        checks.append(CheckResult(name="surface_records_accepted", passed=ok, message=f"surface record statuses: {statuses}"))
    return checks


def screen_inhibitors_record(candidates: Iterable[Candidate], surface_input: dict[str, Any], *, cfg: ScreenConfig = ScreenConfig()) -> CalcRecord:
    cfg = cfg.resolved()
    gs = surface_input["GS"]
    ngs = surface_input["NGS"]
    finalists, selection, selection_checks = select_screening_candidates(candidates, cfg)
    surface_checks = _surface_input_checks(surface_input)
    critical_failed = (not finalists) or any(c.name == "surface_clusters_present" and not c.passed for c in surface_checks)

    cache = _RelaxCache()  # shared across candidates so the bare-cluster relaxations run once
    verdicts = [] if critical_failed else [screen_candidate(c, gs, ngs, cfg, cache) for c in finalists]
    verdicts.sort(key=lambda v: (v.selective, v.selectivity_margin_eV), reverse=True)

    sites_refined = 0
    if cfg.barrier_mode == "reaction_path" and not critical_failed:
        cand_by_id = {c.id: c for c in finalists}
        for i, v in enumerate(verdicts[: cfg.refine_top_k]):
            refined = _refine_verdict(cand_by_id[v.candidate_id], v, cfg)
            verdicts[i] = refined
            sites_refined += sum(1 for r in refined.gs.site_records + refined.ngs.site_records if r.energetics.barrier_method == "drc_scan")
        verdicts.sort(key=lambda v: (v.selective, v.selectivity_margin_eV), reverse=True)

    for rank, v in enumerate(verdicts, start=1):
        v.rank = rank
    anchor_checks = validate_against_kim_anchors(verdicts, margin_threshold_eV=cfg.margin_threshold_eV)
    checks: list[CheckResult] = list(selection_checks) + list(surface_checks) + list(anchor_checks)
    for v in verdicts:
        checks.append(CheckResult(name=f"verdict_{v.candidate_id}", passed=v.status == RecordStatus.accepted, message=f"selective={v.selective} margin={v.selectivity_margin_eV:.3f} eV status={v.status.value}"))
    if critical_failed:
        status = RecordStatus.rejected
    elif any(not c.passed for c in checks) or any(v.status == RecordStatus.suspect for v in verdicts):
        status = RecordStatus.suspect
    else:
        status = RecordStatus.accepted
    return CalcRecord(
        kind="inhibitor_screen", tier=CalcTier.kinetic,
        inputs={
            "candidate_ids": [c.id for c in finalists], "top_n": cfg.top_n, "site_kinds": list(cfg.site_kinds),
            "candidate_roles": list(cfg.candidate_roles), "anchor_candidate_ids": list(cfg.anchor_candidate_ids),
            "gs": {"material": gs.get("material"), "surface_hash": gs.get("surface_hash"), "clusters": gs.get("clusters", {})},
            "ngs": {"material": ngs.get("material"), "surface_hash": ngs.get("surface_hash"), "clusters": ngs.get("clusters", {})},
            "surface_record_statuses": surface_input.get("_surface_record_statuses", {}),
            "surface_record_hashes": surface_input.get("_surface_record_hashes", {}),
            "ea_threshold_eV": cfg.ea_threshold_eV, "margin_threshold_eV": cfg.margin_threshold_eV, "T_K": cfg.T_K, "smoke": cfg.smoke,
            "n_images": cfg.n_images, "fmax": cfg.fmax, "max_steps": cfg.max_steps, "max_atoms_per_cluster": cfg.max_atoms_per_cluster,
            "barrier_mode": cfg.barrier_mode, "refine_top_k": cfg.refine_top_k,
            "path_images": cfg.path_images, "path_fmax": cfg.path_fmax, "path_max_steps": cfg.path_max_steps,
            "method": "GFN2-xTB via tblite (ASE-relaxed; BEP terminal + bond-scan bridge proxy; optional tier-2 reaction-path refine)",
        },
        outputs={
            "candidate_selection": selection,
            "selectivity_verdicts": [v.model_dump(mode="json") for v in verdicts],
            "ranked_candidate_ids": [v.candidate_id for v in verdicts],
            "top_candidate": verdicts[0].candidate_id if verdicts else None,
            "anchor_checks": [c.model_dump(mode="json") for c in anchor_checks],
            "reaction_path_sites_refined": sites_refined,
        },
        checks=checks, status=status,
    )


def surface_input_from_reports(gs_report: dict[str, Any], ngs_report: dict[str, Any], gs_clusters: dict[str, str], ngs_clusters: dict[str, str]) -> dict[str, Any]:
    return {
        "GS": {"material": gs_report.get("material"), "surface_hash": gs_report.get("surface_hash"), "clusters": gs_clusters, "site_densities_nm2": gs_report.get("site_class_densities_nm2", {})},
        "NGS": {"material": ngs_report.get("material"), "surface_hash": ngs_report.get("surface_hash"), "clusters": ngs_clusters, "site_densities_nm2": ngs_report.get("site_class_densities_nm2", {})},
    }
