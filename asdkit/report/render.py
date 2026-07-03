from __future__ import annotations

from pathlib import Path

from asdkit.core.ledger import Ledger


def _status_value(status: object) -> str:
    return str(getattr(status, "value", status))


def render_markdown_report(ledger: Ledger, output_path: str | Path = "state/reports/layer1_report.md") -> Path:
    records = ledger.query(include_rejected=False)
    out = Path(output_path)
    out.parent.mkdir(parents=True, exist_ok=True)
    lines = [
        "# ASDKit Ledger Report",
        "",
        "Only ledger-backed accepted/suspect non-rejected records are summarized. Each section heading is the full content hash used by the audit step.",
        "",
    ]
    for rec in records:
        failed = [c.name for c in rec.checks if not c.passed]
        lines.extend(
            [
                f"## `{rec.id}` — {rec.kind}",
                "",
                f"- tier: `{_status_value(rec.tier)}`",
                f"- status: `{_status_value(rec.status)}`",
                f"- checks: {len(rec.checks) - len(failed)}/{len(rec.checks)} passed" + (f"; failed: {', '.join(failed)}" if failed else ""),
                "",
            ]
        )
        if rec.kind == "screen":
            ranked = rec.outputs.get("ranked_candidates", [])
            if ranked:
                top = ranked[0]
                lines.append(f"- top candidate by rules: `{top.get('id')}` score `{top.get('rule_score')}`")
                prior_map = rec.outputs.get("literature_priors", {})
                covered = sum(bool(v) for v in prior_map.values())
                lines.append(f"- literature prior coverage: `{covered}/{len(prior_map)}` candidates")
                lines.append("")
        if rec.kind == "surface_build":
            r = rec.outputs.get("surface_report", {})
            lines.append(f"- material: `{r.get('material')}`")
            lines.append(f"- total site density nm^-2: `{r.get('total_site_density_nm2')}`")
            lines.append(f"- site counts: `{r.get('site_class_counts')}`")
            lines.append("")
        if rec.kind == "surface_ensemble":
            grid = rec.outputs.get("grid", [])
            lines.append(f"- ensemble grid points: `{len(grid)}`")
            lines.append("")
        if rec.kind in {"forecast", "forecast_baseline"}:
            f = rec.outputs.get("selectivity_forecast", {})
            lines.append(f"- S@10 nm: `{f.get('s_at_10nm')}`")
            if f.get("thickness_GS_A"):
                lines.append(f"- final GS thickness Å: `{f.get('thickness_GS_A')[-1]}`")
                lines.append(f"- final selectivity: `{f.get('selectivity')[-1]}`")
            lines.append("")
        if rec.kind == "contour":
            contour = rec.outputs.get("attainability_contour", {})
            flat = [v for row in contour.get("contour_values", []) for v in row]
            if flat:
                lines.append(f"- contour min margin vs target: `{min(flat)}`")
                lines.append(f"- contour max margin vs target: `{max(flat)}`")
            lines.append("")
        if rec.kind == "xtb_crosscheck":
            rows = rec.outputs.get("crosschecks", [])
            converged = sum(bool(r.get("complex_converged")) for r in rows)
            missing_priors = sum(bool(r.get("prior_missing")) for r in rows)
            lines.append(f"- xTB site checks: `{converged}/{len(rows)}` complex calculations converged")
            lines.append(f"- missing literature priors: `{missing_priors}`")
            lines.append("")
        if rec.kind == "inhibitor_screen":
            verdicts = rec.outputs.get("selectivity_verdicts", [])
            selective = [v.get("candidate_id") for v in verdicts if v.get("selective")]
            anchor_checks = rec.outputs.get("anchor_checks", [])
            anchor_passed = sum(bool(c.get("passed")) for c in anchor_checks)
            lines.append(f"- top screened candidate: `{rec.outputs.get('top_candidate')}`")
            lines.append(f"- selective candidates: `{selective}`")
            lines.append(f"- Kim anchor checks passed: `{anchor_passed}/{len(anchor_checks)}`")
            lines.append(f"- reaction-path refined sites: `{rec.outputs.get('reaction_path_sites_refined', 0)}`")
            lines.append("")
    out.write_text("\n".join(lines), encoding="utf-8")
    return out
