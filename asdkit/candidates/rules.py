from __future__ import annotations

import csv
from pathlib import Path
from typing import Iterable

from rdkit import Chem
from rdkit.Chem import AllChem, Descriptors, rdMolDescriptors

from asdkit.core.schemas import CalcRecord, Candidate, CheckResult, EnergyPrior, RecordStatus

HEAD_GROUP_SMARTS: dict[str, str] = {
    "chlorosilane": "[Si][Cl]",
    "aminosilane": "[Si][N]",
    "silazane": "[Si][N][Si]",
    "carbonyl": "[CX3]=[OX1]",
    "beta_dicarbonyl": "[CX3](=O)[#6][CX3](=O)",
    "alkylsilane": "[Si][#6]",
}


LITERATURE_PRIORS: dict[str, list[EnergyPrior]] = {
    "DMATMS": [
        EnergyPrior(candidate_id="DMATMS", site_kind="OH_isolated", mean_eV=-0.15, sigma_eV=0.20, source_note="Kim et al. Appl. Surf. Sci. 2026 qualitative anchor: weak silica blocking proxy"),
        EnergyPrior(candidate_id="DMATMS", site_kind="NH2", mean_eV=-0.65, sigma_eV=0.25, source_note="Kim et al. Appl. Surf. Sci. 2026 qualitative anchor: amino-silane nitrogen-site reactivity proxy"),
    ],
    "ETS": [
        EnergyPrior(candidate_id="ETS", site_kind="OH_isolated", mean_eV=-0.90, sigma_eV=0.25, source_note="Kim et al. Appl. Surf. Sci. 2026 / chlorosilane high OH reactivity proxy"),
        EnergyPrior(candidate_id="ETS", site_kind="NH2", mean_eV=-0.35, sigma_eV=0.25, source_note="Kim et al. Appl. Surf. Sci. 2026 qualitative anchor: less SiN-selective than amino-silane proxy"),
    ],
    "DIPAS": [
        EnergyPrior(candidate_id="DIPAS", site_kind="OH_isolated", mean_eV=-0.55, sigma_eV=0.30, source_note="Aminosilane oxide precursor prior; quantitative placeholder with explicit uncertainty"),
        EnergyPrior(candidate_id="DIPAS", site_kind="NH2", mean_eV=-0.45, sigma_eV=0.30, source_note="Aminosilane precursor prior; quantitative placeholder with explicit uncertainty"),
    ],
}


# Reaction-energy SIGN anchors (ΔEr) for the Kim-style inhibitor screen, distinct
# from the LITERATURE_PRIORS interaction-proxy means consumed by crosscheck. Values
# encode Kim et al. 2026 qualitative conclusions: DMATMS is SiO2(-OH)-selective;
# ETS is SiN(-NH2 / -NH-)-selective; both are endothermic at the siloxane bridge.
# sigma is wide (GFN2 != DFT); only the sign is treated as authoritative in
# validation.
SCREENING_REACTION_PRIORS: dict[str, list[EnergyPrior]] = {
    "DMATMS": [
        EnergyPrior(candidate_id="DMATMS", site_kind="OH_isolated", mean_eV=-0.50, sigma_eV=0.40, source_note="Kim 2026: DMATMS reacts on SiO2 silanol (exothermic ligand exchange)"),
        EnergyPrior(candidate_id="DMATMS", site_kind="NH2", mean_eV=+0.15, sigma_eV=0.40, source_note="Kim 2026: DMATMS is SiO2-selective; SiN -NH2 not favorable"),
        EnergyPrior(candidate_id="DMATMS", site_kind="bridge_O", mean_eV=+0.60, sigma_eV=0.40, source_note="Kim 2026: siloxane bridge cleavage endothermic"),
        EnergyPrior(candidate_id="DMATMS", site_kind="bridge_NH", mean_eV=-0.20, sigma_eV=0.40, source_note="Kim 2026: -NH- bridge swap exothermic but kinetically blocked"),
    ],
    "ETS": [
        EnergyPrior(candidate_id="ETS", site_kind="NH2", mean_eV=-0.55, sigma_eV=0.40, source_note="Kim 2026: ETS reacts on SiN -NH2 (exothermic)"),
        EnergyPrior(candidate_id="ETS", site_kind="NH", mean_eV=-0.35, sigma_eV=0.40, source_note="Kim 2026: ETS reacts at -NH- bridge on SiN"),
        EnergyPrior(candidate_id="ETS", site_kind="bridge_NH", mean_eV=-0.35, sigma_eV=0.40, source_note="Kim 2026: ETS cleaves -NH- bridge"),
        EnergyPrior(candidate_id="ETS", site_kind="OH_isolated", mean_eV=-0.20, sigma_eV=0.45, source_note="Kim 2026: ETS weakly reactive on SiO2 silanol"),
        EnergyPrior(candidate_id="ETS", site_kind="bridge_O", mean_eV=+0.50, sigma_eV=0.40, source_note="Kim 2026: siloxane bridge cleavage endothermic"),
    ],
}


SCREENING_PRIOR_SITE_ALIASES: dict[str, str] = {
    # Surface Builder emits ``siloxane_bridge``; Kim-style priors call the same
    # motif ``bridge_O``. Keep both vocabularies usable so bridge anchor checks
    # do not silently disappear when layer-1 surface clusters feed layer-2
    # screening.
    "siloxane_bridge": "bridge_O",
}


def screening_prior_for(candidate_id: str, site_kind: str) -> EnergyPrior | None:
    canonical_site = SCREENING_PRIOR_SITE_ALIASES.get(site_kind, site_kind)
    for prior in SCREENING_REACTION_PRIORS.get(candidate_id, []):
        if prior.site_kind == canonical_site:
            return prior
    return None


EXAMPLE_CANDIDATES: list[Candidate] = [
    Candidate(id="DMATMS", name="N,N-dimethyltrimethylsilylamine", smiles="CN(C)[Si](C)(C)C", role="inhibitor", source_note="PubChem CID 74965; Kim et al. Appl. Surf. Sci. 2026 prompt reference"),
    Candidate(id="ETS", name="ethyltrichlorosilane", smiles="CC[Si](Cl)(Cl)Cl", role="inhibitor", source_note="PubChem CID 8260; chlorosilane AS-ALD comparison anchor"),
    Candidate(id="ACAC", name="acetylacetone", smiles="CC(=O)CC(=O)C", role="inhibitor", source_note="PubChem CID 31261; beta-dicarbonyl small-molecule inhibitor class"),
    Candidate(id="DIPAS", name="diisopropylaminosilane", smiles="CC(C)N([SiH3])C(C)C", role="precursor", source_note="PubChem/literature oxide precursor candidate; exact process chemistry must be verified"),
]


def mol_from_candidate(candidate: Candidate) -> Chem.Mol:
    mol = Chem.MolFromSmiles(candidate.smiles)
    if mol is None:
        raise ValueError(f"invalid SMILES for {candidate.id}: {candidate.smiles}")
    return mol


def detect_head_groups(mol: Chem.Mol) -> list[str]:
    groups = []
    for name, smarts in HEAD_GROUP_SMARTS.items():
        patt = Chem.MolFromSmarts(smarts)
        if patt is not None and mol.HasSubstructMatch(patt):
            groups.append(name)
    return groups


def footprint_A2(mol: Chem.Mol) -> float:
    """Deterministic RDKit steric proxy, validated on real candidate molecules in tests."""

    mh = Chem.AddHs(mol)
    params = AllChem.ETKDGv3()
    params.randomSeed = 61453
    if AllChem.EmbedMolecule(mh, params) != 0:
        return float(Descriptors.MolWt(mol) / 10.0)
    AllChem.UFFOptimizeMolecule(mh, maxIters=200)
    vol = float(AllChem.ComputeMolVolume(mh))
    # Convert volume to an approximate projected molecular footprint.
    return max(1.0, vol ** (2.0 / 3.0))


def score_candidate(candidate: Candidate) -> Candidate:
    mol = mol_from_candidate(candidate)
    groups = detect_head_groups(mol)
    footprint = footprint_A2(mol)
    mw = float(Descriptors.MolWt(mol))
    hetero = float(rdMolDescriptors.CalcNumHeteroatoms(mol))

    components: dict[str, float] = {}
    components["valid_real_molecule"] = 1.0
    components["sintermination_affinity"] = 0.0
    if "aminosilane" in groups or "silazane" in groups:
        components["sintermination_affinity"] += 2.5
    if "chlorosilane" in groups:
        components["sintermination_affinity"] += 1.0
    if "beta_dicarbonyl" in groups:
        components["sintermination_affinity"] += 0.6
    components["avoid_sio2_overblocking"] = -1.2 if "chlorosilane" in groups else 0.5
    components["steric_blocking"] = min(2.0, footprint / 35.0)
    components["volatility_proxy"] = 1.0 if mw < 220 else -0.5
    components["process_simplicity"] = 0.5 if hetero <= 4 else 0.0
    total = round(sum(components.values()), 6)
    return candidate.model_copy(update={"head_groups": groups, "footprint_A2": footprint, "rule_score": total, "score_components": components})


def score_candidates(candidates: Iterable[Candidate]) -> list[Candidate]:
    return sorted((score_candidate(c) for c in candidates), key=lambda c: (c.rule_score or 0.0, c.id), reverse=True)


def candidates_from_csv(path: str | Path) -> list[Candidate]:
    with Path(path).open(newline="", encoding="utf-8") as fh:
        return [Candidate.model_validate(row) for row in csv.DictReader(fh)]


def literature_priors_for(candidate_id: str) -> list[EnergyPrior]:
    return list(LITERATURE_PRIORS.get(candidate_id, []))


def candidate_score_record(candidates: Iterable[Candidate]) -> CalcRecord:
    scored = score_candidates(candidates)
    prior_map = {c.id: [p.model_dump(mode="json") for p in literature_priors_for(c.id)] for c in scored}
    checks = [
        CheckResult(name="all_smiles_parse", passed=True, message=f"{len(scored)} RDKit molecules parsed"),
        CheckResult(name="provenance_present", passed=all(bool(c.source_note) for c in scored), message="source_note required for every candidate"),
        CheckResult(
            name="literature_prior_coverage_reported",
            passed=True,
            message=f"{sum(bool(prior_map[c.id]) for c in scored)}/{len(scored)} candidates have explicit priors; gaps remain auditable",
        ),
    ]
    return CalcRecord(
        kind="screen",
        tier="rules",
        inputs={"candidate_ids": [c.id for c in scored], "scoring_rules": HEAD_GROUP_SMARTS},
        outputs={"ranked_candidates": [c.model_dump(mode="json") for c in scored], "literature_priors": prior_map},
        checks=checks,
        status=RecordStatus.accepted if all(c.passed for c in checks) else RecordStatus.rejected,
    )
