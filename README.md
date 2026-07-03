# ASDKit: Agentic Co-Scientist for AS-ALD

ASDKit is a local, auditable AI co-scientist toolkit for area-selective atomic layer deposition (AS-ALD). It combines local-agent instructions, reusable Python tools, validation-gated surface generation, candidate screening, content-addressed ledgers, and report/audit utilities.

This repository is intentionally agent-focused: it contains the tool, skills, concise protocols, and small fixtures. Generated outputs belong in `state/` during runtime and in `outputs/` only after explicit promotion.

## Quickstart

```bash
git pull --rebase
uv sync
uv run asdkit --help
uv run pytest -q
```

## Recommended agentic interface: Pi

Install Pi and start it from the directory where this repository was pulled or cloned:

```bash
npm install -g --ignore-scripts @earendil-works/pi-coding-agent
cd /path/to/asdkit-agent-repo
pi
```

After Pi opens, run `/login` and select your LLM provider, or configure an API key such as `ANTHROPIC_API_KEY`. Trust the project if prompted. Pi should then auto-discover `AGENTS.md` and `.agents/skills/`.

Project-tested agent models include GPT-5.5 and Claude Opus 4.8. Other strong tool-using coding models may work, but should be validated with the startup checks below.

Suggested first prompt:

```text
Read AGENTS.md, docs/mission.md, docs/STATUS.md, and the ASDKit co-scientist skill. Bootstrap the repo and tell me the next safe action.
```

## Agent skills

Local skills route the co-scientist into bounded workflow modes instead of free-form improvisation.

| Skill | Purpose |
|---|---|
| `asdkit-co-scientist` | Main ASDKit router for startup, surface/modeling tasks, reports, and audits. |
| `asdkit-screening` | Candidate/inhibitor screening on existing surface records or fixed benchmark clusters. |
| `lit-research` | Evidence-only literature/source search and KB notes. |
| `database-lookup` | Deterministic public database/API retrieval with provenance. |
| `hypothesis-workbench` | Evidence-bound hypothesis generation, comparison, and red-teaming. |
| `paper-figure-style` | Deterministic figure generation and styling when explicitly requested. |
| `skill-builder` | Create or refine reusable local skills. |

Detailed rules live in each skill's `SKILL.md`.

## Active documentation

- `docs/pipeline_overview.md` — reusable co-scientist workflow.
- `docs/surface_generation_protocol.md` — generic validation-gated surface protocol.
- `docs/screening_protocol.md` — candidate screening and interpretation rules.
- `docs/md_batch_workflow.md` — workstation/GPU launch and monitoring policy for long UMA/fairchem jobs.
- `docs/cli_quickstart.md` — common CLI commands.

## Common commands

```bash
RUN=state/demo
uv run asdkit candidates-score --ledger $RUN/ledger
uv run asdkit surface crystal-search --text quartz --el1 Si --el2 O --nel 2 --output $RUN/cod_search.json
uv run asdkit surface crystal-build --cod-id 1011172 --repeat 3,3,2 --target-density 2.2 --output-dir $RUN/seed --label sio2_seed
uv run asdkit surface prepare-from-seed --material a-SiO2 --seed $RUN/seed/sio2_seed.extxyz --target-density 4.6 --output-dir $RUN/structures --ledger $RUN/ledger
uv run asdkit screen-inhibitors --surface-record-gs <sio2_hash> --surface-record-ngs <sinx_hash> --ledger $RUN/ledger
uv run asdkit forecast-from-screen <screen_hash> --ledger $RUN/ledger
uv run asdkit report --ledger $RUN/ledger --output $RUN/report.md
uv run asdkit audit $RUN/report.md --ledger $RUN/ledger
```

## Fixed screening benchmark

Small fixed fixtures are included for regression checks:

```text
data/processed/kim_mace_amorphous/sio2_mace_relaxed.extxyz
data/processed/kim_mace_amorphous/sinx_mace_relaxed.extxyz
data/reference/library_tier2_screen.txt
```

Fast fixture contract:

```bash
uv run pytest -q tests/physics/test_screening_regression_benchmark.py -W ignore::DeprecationWarning
```

Full xTB rerun is intentionally opt-in and slow:

```bash
ASDKIT_RUN_SCREENING_XTB=1 uv run pytest -q tests/physics/test_screening_regression_benchmark.py::test_full_legacy_tier2_xtb_reproduces_reference_table -W ignore::DeprecationWarning
```

## UMA/fairchem model setup

Long MD workflows that use UMA require the user to provide a local UMA/fairchem checkpoint. The repository does not include model weights.

Recommended local path:

```bash
state/models/uma/uma-s-1p2.pt
```

This repository includes the empty placeholder directory `state/models/uma/`. Place or symlink your UMA checkpoint there, using the filename `uma-s-1p2.pt` unless your run card specifies a different checkpoint name.

`state/` remains ignored for runtime/model content, so large/licensed model files stay out of git. If the checkpoint lives elsewhere, pass its absolute path in the run card as `model.uma_checkpoint` and have the agent verify `test -f <path>` before launch.

For GPU/workstation runs, create or verify a clean remote checkout on `main`, preferably at `/home/<user>/MANIAC-gpu`, before launching UMA jobs.

## Runtime and outputs policy

- `state/` is gitignored and is the default place for local ledgers, clusters, trajectories, logs, and local model checkpoints.
- `outputs/` is intentionally empty in this repository; promote generated figures/tables/reports only after explicit approval.
- Do not add manuscript source, compiled manuscripts, or model weights to this repository.
