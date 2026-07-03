#!/usr/bin/env python3
"""Create an auditable evidence/source-search campaign report template."""

import argparse
import datetime
import os
import re


def slugify(text):
    slug = re.sub(r"[^a-z0-9]+", "-", text.lower()).strip("-")
    return slug[:60] or "evidence-search"


def common_header(topic, stamp_display, agent, candidate_path, screening_log, artifact_prefix, mode):
    mode_label = "initial evidence build / not saturated" if mode == "rapid" else "deep evidence campaign"
    return f"""# Evidence Search Session — {topic}

Date: {stamp_display}
Agent/model: {agent}
Task: see `docs/mission.md`
Candidate file: `{candidate_path}`
Screening handoff log: `{screening_log}`
Shared artifact prefix: `{artifact_prefix}`
Mode: {mode_label}
Evidence brief: `docs/evidence_brief.md`
Stop reason: in progress

## Phase Boundary

This session is evidence-building only. Do not generate/select hypotheses, run modeling, generate figures/tables, or write report/manuscript text in this phase.
"""


def source_checklist():
    return """## Source Types Used

- [ ] OpenAlex
- [ ] Europe PMC / PubMed coverage
- [ ] Crossref
- [ ] arXiv
- [ ] PubChem
- [ ] ChEMBL
- [ ] FDA/openFDA
- [ ] EMA / ICH / regulator webpage
- [ ] Patent or supplementary-information source
- [ ] Public dataset repository / supplementary data
"""


def shared_sections(candidate_path):
    return f"""
## Query Families

Record exact queries here.

-

## Screening Decisions — Human-Readable Log

Record human-readable decisions for sources that were actually inspected. JSON artifacts are not enough for accepted/promoted sources. In rapid mode, list accepted candidates and promoted sources individually; summarize rejected/parked sources by pattern and count instead of dumping a giant table.

Decision labels: `irrelevant`, `low_priority_background`, `relevant_deeper_later`, `candidate_now`, `promote_now`.

If heuristics were used, state that they were used only for metadata pre-ranking, not final promotion.

| Source/page | URL/ID | Type | Why visited | Decision | Reason | Future use / promote_if |
|---|---|---|---|---|---|---|

## Candidate Sources

Saved in `{candidate_path}`. Search artifacts and screening handoff events should use the shared artifact prefix listed in the header, not local-only `/tmp`, whenever another agent may need to resume.

| Source | Type | What it shows | Relevance | Limitation | Status/path |
|---|---|---|---:|---|---|

## Promoted Literature Notes

-

## Promoted Dataset / Direct-Source Notes

-

## Rejected / Parked Patterns

-

## Evidence Clusters Covered

-

## Contradictions / Negative Evidence Found

-

## Datasets / Assays / Direct Sources Found

-

## Undercovered Evidence Gaps

-

## Evidence-Brief Notes

Summarize what should be copied to `docs/evidence_brief.md`. Do not formulate candidate hypotheses here.

-

## Stop-Reason Evidence

Close with an explicit evidence-phase stop reason.

## Next Evidence Actions

-
"""


def rapid_body(candidate_path):
    return f"""
## Initial Evidence-Build Targets

This report is for building an inspectable evidence base, not for hypothesis selection or saturation claims.

| Metric | Target | Current |
|---|---:|---:|
| Time box | 30–45 min default |  |
| Query families | 6–10 | 0 |
| Source types searched | >= 3 when possible | 0 |
| Metadata/source records screened | 80–150 | 0 |
| Candidate sources | 15–30 | 0 |
| Promoted literature notes | 6–10 max, only central | 0 |
| Promoted dataset/source notes | as useful | 0 |
| Citation rounds | 0–1 optional | 0 |

## Evidence-Build Curve

| Round | Objective | Source types | Screened | Novel | Candidates | Promoted | Notes |
|---:|---|---|---:|---:|---:|---:|---|

{source_checklist()}
{shared_sections(candidate_path)}
"""


def deep_body(candidate_path):
    return f"""
## Required Closure Thresholds

Do not close as saturated unless the closure thresholds and diversification checks are documented. Use `user/time limit reached / not saturated` if stopping early.

| Metric | Required for broad saturation | Current |
|---|---:|---:|
| Candidate sources | >= 30 | 0 |
| Promoted literature/dataset notes | >= 12 | 0 |
| Candidates screened | >= 250 | 0 |
| Query families | >= 10 | 0 |
| Source types searched | >= 4 | 0 |
| Citation rounds | >= 2 | 0 |

## Saturation Curve

| Round | Objective | Source types | Screened | Novel | Candidates | Promoted | Notes |
|---:|---|---|---:|---:|---:|---:|---|
| 0 | Resume sweep of existing `kb/candidates/*.jsonl`, `kb/search_sessions/*.screening.jsonl`, promoted notes, and `.seen/seen.json` before new external search | shared KB |  |  |  |  | required first deep round |

## Resume Sweep Findings

Before new external search, review existing shared memory and summarize:

| Bucket | Count | Action / notes |
|---|---:|---|
| Existing candidate records reviewed |  |  |
| `relevant_deeper_later` records revisited |  |  |
| `returned_unscreened` screening-log records reviewed |  |  |
| Prior decisions respected/skipped |  |  |
| Prior decisions overridden |  |  |
| Records promoted from resume sweep |  |  |
| Records rejected/parked from resume sweep |  |  |
| Remaining gaps requiring new search |  |  |

{source_checklist()}
{shared_sections(candidate_path)}
"""


def init_report(vault, topic, agent, mode):
    sessions = os.path.join(vault, "search_sessions")
    candidates = os.path.join(vault, "candidates")
    os.makedirs(sessions, exist_ok=True)
    os.makedirs(candidates, exist_ok=True)
    stamp = datetime.datetime.now().strftime("%Y%m%d-%H%M")
    stamp_display = datetime.datetime.now().strftime("%Y-%m-%d %H:%M")
    slug = slugify(topic)
    artifact_prefix = os.path.join(sessions, f"{stamp}-{slug}")
    path = f"{artifact_prefix}.md"
    candidate_path = os.path.join(candidates, f"{stamp}-{slug}.jsonl")
    screening_log = f"{artifact_prefix}.screening.jsonl"
    content = common_header(topic, stamp_display, agent, candidate_path, screening_log, artifact_prefix, mode)
    content += rapid_body(candidate_path) if mode == "rapid" else deep_body(candidate_path)
    with open(path, "w", encoding="utf-8") as handle:
        handle.write(content)
    open(candidate_path, "a", encoding="utf-8").close()
    open(screening_log, "a", encoding="utf-8").close()
    print(path)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--init", action="store_true")
    parser.add_argument("--topic", required=True)
    parser.add_argument("--vault", default="kb")
    parser.add_argument("--agent", default=os.environ.get("USER", "unknown"))
    parser.add_argument("--mode", choices=["rapid", "deep"], default="rapid")
    args = parser.parse_args()
    if args.init:
        init_report(args.vault, args.topic, args.agent, args.mode)
    else:
        raise SystemExit("use --init")


if __name__ == "__main__":
    main()
