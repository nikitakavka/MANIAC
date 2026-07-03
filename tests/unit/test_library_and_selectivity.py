import json
from pathlib import Path

from rdkit import Chem
from typer.testing import CliRunner

from asdkit.candidates.rules import candidates_from_csv, score_candidates
from asdkit.cli import app
from asdkit.core.ledger import Ledger
from asdkit.kinetics.footprint_selectivity import predict_selectivity

CSV = Path("data/candidates_library.csv")


def test_library_csv_parses_scores_and_covers_classes():
    candidates = candidates_from_csv(CSV)
    assert len(candidates) >= 10
    # every SMILES is RDKit-valid
    assert all(Chem.MolFromSmiles(c.smiles) is not None for c in candidates)
    # every candidate scores deterministically
    scored = score_candidates(candidates)
    assert all(c.rule_score is not None and c.footprint_A2 for c in scored)
    # the six requested classes are represented via head groups / role
    heads = {g for c in scored for g in c.head_groups}
    assert {"chlorosilane", "aminosilane", "silazane", "carbonyl", "beta_dicarbonyl", "alkylsilane"}.issubset(heads)


def test_candidates_score_cli_defaults_to_library(tmp_path):
    result = CliRunner().invoke(app, ["candidates-score", "--ledger", str(tmp_path / "ledger")])
    assert result.exit_code == 0, result.output
    payload = json.loads(result.output)
    record = Ledger(tmp_path / "ledger").get(payload["record_hash"])
    assert len(record.outputs["ranked_candidates"]) == len(candidates_from_csv(CSV))
    assert len(record.outputs["ranked_candidates"]) >= 10


def test_predict_selectivity_monotonic_and_bounded():
    dens = {"NH2": 4.0, "NH": 4.0}
    # more blocking -> higher S
    low = predict_selectivity(dens, {"NH2": 0.1, "NH": 0.1}, 40.0)
    high = predict_selectivity(dens, {"NH2": 0.95, "NH": 0.95}, 40.0)
    assert high.s_at_target > low.s_at_target
    assert -1.0 <= low.s_at_target <= 1.0 and -1.0 <= high.s_at_target <= 1.0
    # no blocking -> residual is the full density
    zero = predict_selectivity(dens, {}, 40.0)
    assert abs(zero.residual_ngs_density_nm2 - 8.0) < 1e-9


def test_predict_selectivity_footprint_cap():
    # a tiny footprint cannot sterically cover many sites even at full blocking prob
    dens = {"NH2": 4.0, "NH": 4.0}
    est = predict_selectivity(dens, {"NH2": 1.0, "NH": 1.0}, footprint_A2=1.0)
    assert est.footprint_limited
