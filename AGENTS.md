# Agent Instructions

This repository is the deployable ASDKit local-agent workspace: an auditable AI co-scientist toolkit for area-selective atomic layer deposition (AS-ALD).

## Session Start

1. Run `git pull --rebase`.
2. Read `docs/mission.md`.
3. Read `docs/STATUS.md`.
4. Read `.agents/skills/asdkit-co-scientist/SKILL.md` for routing.
5. Run or inspect `uv run asdkit --help` before using CLI commands.
6. Check `git status --short` before broad changes.

## Core Rule

Use the existing ASDKit package, CLI, skills, and ledger before creating new scripts or free-form workflows. Scientific numbers should come from records, fixed fixtures, or documented run cards and must be reported with assumptions and caveats.

## Missing Context Rule

If required context is missing, stop and ask instead of guessing. Examples:

- If the target machine/cluster is unclear, ask which workstation, cluster, or SSH alias to use.
- If the remote checkout is unclear, ask whether to create a clean deployment checkout and where.
- If the UMA/fairchem checkpoint is missing, ask for its path or ask the user to place/symlink it under `state/models/uma/`.
- If queue/nohup policy is unclear, ask whether to use a scheduler or background `nohup`.
- If GPU/CUDA device, run duration, number of trajectories, or launch approval is unclear, ask before running.

Do not infer these from shell history, broad home-directory searches, or unverified remote paths.

## Active Layout

- `asdkit/`: importable Python package and CLI implementation.
- `tests/`: unit, physics, and regression tests.
- `.agents/skills/`: local-agent workflow skills.
- `docs/`: concise current protocols and status.
- `data/candidates_library.csv`: reusable candidate library.
- `data/processed/kim_mace_amorphous/`: small fixed screening benchmark surface fixtures.
- `data/processed/kim_alpha_quartz_seed/`: small SiO2 seed fixture.
- `data/reference/`: fixed reference tables for regression checks.
- `scripts/`: reusable utilities for screening and lightweight structure checks.
- `state/`: gitignored local runtime ledgers, clusters, reports, and running calculations.
- `outputs/`: intentionally empty; use only for explicitly promoted outputs.

## Skill Routing

Use the matching skill. Read its `SKILL.md` before acting.

| User intent | Skill |
|---|---|
| Run or maintain ASDKit workflow; build/classify surfaces; forecast; audit reports; wire local Pi/Claude/Cursor-style agent | `asdkit-co-scientist` |
| Run candidate/inhibitor screening; xTB/tblite checks; tier-1/tier-2 screening; screening-regression benchmark | `asdkit-screening` |
| Build evidence-only literature/source KB; source screening; citation/evidence notes | `lit-research` |
| Deterministic public database/API retrieval with endpoints, filters, counts, and provenance | `database-lookup` |
| Generate, compare, red-team, or plan hypotheses from existing evidence only | `hypothesis-workbench` |
| Make deterministic plots/figures | `paper-figure-style` |
| Create or tighten a reusable project skill | `skill-builder` |

## Operating Modes

Interpret each user request as permission for one mode unless they explicitly approve more.

1. **Infrastructure/workflow:** docs, skills, packaging, CLI contracts, tests, cleanup.
2. **Evidence/search:** literature/database retrieval only; no modeling or candidate invention.
3. **Surface modeling:** seed validation, surface build/classify/cluster, uncertainty reporting.
4. **Candidate screening:** ASDKit rules, xTB/tier-2 screening, and screening records.
5. **Forecast/report:** ensemble, forecast, sweep, report, audit.
6. **Figure/output:** only after explicit request and with reproducible inputs.

## Scientific Guardrails

- Treat generated claims as hypotheses until supported by checks, citations, or in-silico records.
- Do not hallucinate citations, candidates, selectivity values, or experimental validation.
- Surface models are uncertainty objects, not ground truth.
- SiNx NH/NH2 density and spacing uncertainty must be explicit.
- `accepted` records can support downstream reports; `suspect` records require explanation; `rejected` records are excluded unless doing failure analysis.
- GFN2-xTB values are screening-grade: trust signs/orderings/margins more than absolute magnitudes.
- Use `uv run` for Python and CLI execution.

## Data and Cleanup Policy

- Keep runtime outputs in `state/` unless explicitly asked to promote artifacts.
- Keep `outputs/` empty by default; do not commit generated outputs without explicit approval.
- Do not add manuscript source or compiled manuscripts to this repository.
- Preserve small fixtures in `data/`; do not overwrite benchmark fixtures unless explicitly updating the regression contract.
- Do not delete teammate work or running jobs without explicit approval.

## Handoff

Every substantial action should end with:

- what was done;
- commands/checks run;
- artifacts changed;
- record hashes if relevant;
- what was not done;
- next safe action.
