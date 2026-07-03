# Project Status

This repository is a clean ASDKit agent-deployment workspace. It is meant to be operated by a local Pi/Claude/Cursor-style coding agent.

## Current active state

| Area | Status |
|---|---|
| Agent deployment | Active. README, AGENTS.md, and local skills define startup/routing. |
| Surface generation protocol | Active generic protocol in `docs/surface_generation_protocol.md`; long GPU runs must follow `docs/md_batch_workflow.md`. |
| Candidate screening | Active via `asdkit-screening` and `uv run asdkit screen-inhibitors`; fixed regression fixtures included. |
| Demonstration target | SiN/SiON passivation with SiOx growth on SiO2. |
| Outputs | Empty by design. Generated outputs are not committed unless explicitly promoted. |
| Manuscript artifacts | Not part of active context. This repository is for agent/tool deployment. |

## Locked decisions

- Use `uv run` for Python/CLI commands.
- Runtime output goes under gitignored `state/`.
- `outputs/` starts empty and is only for explicitly promoted artifacts.
- Fixed screening regression fixtures live in `data/processed/kim_mace_amorphous/` and `data/reference/`.
- Do not treat fixed benchmark screening results as final selectivity claims for newly generated surfaces.
- Use accepted ledger records for downstream reports; label suspect/rejected records.

## Recommended startup checks

```bash
uv run asdkit --help
uv run pytest -q
```

For screening regression fixture checks:

```bash
uv run pytest -q tests/physics/test_screening_regression_benchmark.py -W ignore::DeprecationWarning
```

The full xTB regression is opt-in and slow:

```bash
ASDKIT_RUN_SCREENING_XTB=1 uv run pytest -q tests/physics/test_screening_regression_benchmark.py::test_full_legacy_tier2_xtb_reproduces_reference_table -W ignore::DeprecationWarning
```
