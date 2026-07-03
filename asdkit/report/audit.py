from __future__ import annotations

import math
import re
from pathlib import Path

from asdkit.core.ledger import Ledger
from asdkit.core.schemas import CheckResult

_HASH_RE = re.compile(r"\b[a-f0-9]{64}\b")


def _section_for(text: str, record_id: str) -> str:
    marker = f"## `{record_id}`"
    start = text.find(marker)
    if start < 0:
        return ""
    next_start = text.find("\n## `", start + len(marker))
    return text[start:] if next_start < 0 else text[start:next_start]


def _backticked_value(section: str, label: str) -> str | None:
    m = re.search(rf"- {re.escape(label)}: `([^`]+)`", section)
    return m.group(1) if m else None


def _float_equal(a: object, b: object, *, atol: float = 1e-12) -> bool:
    try:
        return math.isclose(float(a), float(b), rel_tol=0.0, abs_tol=atol)
    except Exception:
        return False


def audit_report_hashes(report_path: str | Path, ledger: Ledger) -> list[CheckResult]:
    text = Path(report_path).read_text(encoding="utf-8")
    checks: list[CheckResult] = []
    visible = ledger.query(include_rejected=False)
    visible_ids = {rec.id for rec in visible}

    for rec in visible:
        section = _section_for(text, rec.id)
        checks.append(CheckResult(name=f"report_mentions_{rec.id[:12]}", passed=bool(section), message="record hash present" if section else "record hash missing"))
        if not section:
            continue

        if rec.kind == "screen":
            ranked = rec.outputs.get("ranked_candidates", [])
            if ranked:
                got = _backticked_value(section, "top candidate by rules")
                expected = f"{ranked[0].get('id')} score `{ranked[0].get('rule_score')}"
                # The label line has two backticked spans; check exact substrings to catch edited IDs/scores.
                ok = f"`{ranked[0].get('id')}`" in section and f"score `{ranked[0].get('rule_score')}`" in section
                checks.append(CheckResult(name=f"screen_top_numeric_{rec.id[:12]}", passed=ok, message="top candidate and score match ledger" if ok else f"expected {expected}"))

        if rec.kind == "surface_build":
            report = rec.outputs.get("surface_report", {})
            got = _backticked_value(section, "total site density nm^-2")
            ok = got is not None and _float_equal(got, report.get("total_site_density_nm2"))
            checks.append(CheckResult(name=f"surface_density_{rec.id[:12]}", passed=ok, message="surface density matches ledger" if ok else "surface density missing or edited"))

        if rec.kind in {"forecast", "forecast_baseline"}:
            forecast = rec.outputs.get("selectivity_forecast", {})
            got = _backticked_value(section, "S@10 nm")
            ok = got is not None and _float_equal(got, forecast.get("s_at_10nm"))
            checks.append(CheckResult(name=f"forecast_s10_{rec.id[:12]}", passed=ok, message="S@10 nm matches ledger" if ok else "S@10 nm missing or edited"))

        if rec.kind == "contour":
            contour = rec.outputs.get("attainability_contour", {})
            flat = [v for row in contour.get("contour_values", []) for v in row]
            if flat:
                got_min = _backticked_value(section, "contour min margin vs target")
                got_max = _backticked_value(section, "contour max margin vs target")
                ok = got_min is not None and got_max is not None and _float_equal(got_min, min(flat)) and _float_equal(got_max, max(flat))
                checks.append(CheckResult(name=f"contour_numeric_{rec.id[:12]}", passed=ok, message="contour extrema match ledger" if ok else "contour extrema missing or edited"))

        if rec.kind == "xtb_crosscheck":
            rows = rec.outputs.get("crosschecks", [])
            converged = sum(bool(r.get("complex_converged")) for r in rows)
            missing_priors = sum(bool(r.get("prior_missing")) for r in rows)
            ok = f"`{converged}/{len(rows)}`" in section and f"missing literature priors: `{missing_priors}`" in section
            checks.append(CheckResult(name=f"xtb_counts_{rec.id[:12]}", passed=ok, message="xTB counts match ledger" if ok else "xTB counts missing or edited"))

        if rec.kind == "inhibitor_screen":
            top = rec.outputs.get("top_candidate")
            refined = rec.outputs.get("reaction_path_sites_refined", 0)
            anchor_checks = rec.outputs.get("anchor_checks", [])
            anchor_passed = sum(bool(c.get("passed")) for c in anchor_checks)
            ok = f"top screened candidate: `{top}`" in section and f"Kim anchor checks passed: `{anchor_passed}/{len(anchor_checks)}`" in section and f"reaction-path refined sites: `{refined}`" in section
            checks.append(CheckResult(name=f"inhibitor_screen_summary_{rec.id[:12]}", passed=ok, message="inhibitor-screen summary matches ledger" if ok else "inhibitor-screen summary missing or edited"))

    unknown = sorted(set(_HASH_RE.findall(text)) - visible_ids)
    checks.append(CheckResult(name="no_unknown_hash_anchors", passed=not unknown, message="no orphan hashes" if not unknown else f"unknown hashes: {', '.join(h[:12] for h in unknown)}"))
    return checks
