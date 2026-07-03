---
name: asdkit-co-scientist
description: "Operate ASDKit as a local AS-ALD co-scientist: bootstrap context, use ASDKit tools, build/classify surfaces, route screening, forecasts, reports, audits, and maintain the repository for Pi/Claude/Cursor-style agents."
---

# ASDKit Co-Scientist Workflow

## Purpose

Use this skill as the main router for ASDKit work. The agent should coordinate existing tools, records, and protocols; it should not improvise one-off scientific workflows when a package command or documented protocol exists.

## Startup

1. Run `git pull --rebase` unless local edits would be disturbed.
2. Read:
   - `docs/mission.md`
   - `docs/STATUS.md`
   - `docs/pipeline_overview.md`
   - `docs/cli_quickstart.md`
3. Inspect CLI help:
   ```bash
   uv run asdkit --help
   ```
4. Check worktree state:
   ```bash
   git status --short
   ```

## Routing

- Surface generation or validation → this skill plus `docs/surface_generation_protocol.md`.
- Candidate/inhibitor screening or xTB regression → `asdkit-screening`.
- Literature/source gathering → `lit-research`.
- Deterministic public database lookup → `database-lookup`.
- Hypothesis generation/comparison from existing evidence → `hypothesis-workbench`.
- Figures/plots → `paper-figure-style`.
- Skill authoring/cleanup → `skill-builder`.

## Missing Context Policy

When a workflow cannot proceed safely because context is missing, ask a focused question instead of guessing. In particular, ask the user for:

- which workstation/cluster/SSH alias to use;
- whether to create a clean remote deployment checkout and at what path;
- the UMA/fairchem checkpoint path, or permission to use `state/models/uma/uma-s-1p2.pt` after the user places/symlinks it;
- queue system vs `nohup` launch preference;
- CUDA/GPU device selection;
- run label, trajectory count, MD phase lengths, and explicit launch approval.

Do not infer missing launch details from unverified remote paths, unrelated directories, or stale state. Non-invasive diagnostics are fine; mutation or launch requires approval.

## Surface Workflow

Use existing ASDKit commands before writing scripts.

Typical sequence:

```bash
RUN=state/<run_label>
uv run asdkit surface crystal-search --text quartz --el1 Si --el2 O --nel 2 --output $RUN/cod_search.json
uv run asdkit surface crystal-build --cod-id 1011172 --repeat 3,3,2 --target-density 2.2 --output-dir $RUN/seed --label sio2_seed
uv run asdkit surface prepare-from-seed --material a-SiO2 --seed $RUN/seed/sio2_seed.extxyz --target-density 4.6 --output-dir $RUN/structures --ledger $RUN/ledger
```

For long UMA/fairchem jobs, follow `docs/md_batch_workflow.md` and ask before launching expensive runs.

## Record Discipline

- Keep runtime ledgers, clusters, trajectories, and logs under `state/`.
- Promote to `outputs/` only after explicit approval.
- Report record hashes when using records downstream.
- Use accepted records for forecasts/reports; label suspect records and failed checks.
- Never hide failed passivation, sanity, or convergence checks.

## Scientific Guardrails

- Treat generated claims as hypotheses until supported by evidence or accepted records.
- Surface models are uncertainty objects, not ground truth.
- Keep total density, accessible density, and persistence separate.
- SiNx/SiON NH/NH2 densities and spacing require explicit uncertainty.
- Do not claim final selectivity from a surface checkpoint alone.
- GFN2-xTB screening is triage-grade.

## Handoff Checklist

End substantial work with:

- what was done;
- commands/checks run;
- files changed;
- record hashes if relevant;
- what was not done;
- next safe action.
