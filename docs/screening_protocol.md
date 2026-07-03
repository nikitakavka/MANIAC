# Screening Protocol

Use the screening layer only after surfaces or benchmark clusters are explicit. Candidate screening must not invent surface chemistry.

## Modes

### 1. Rule ranking

Fast candidate triage without xTB:

```bash
uv run asdkit candidates-score --ledger state/<run>/ledger
```

Report role, head group, score components, and missing priors. Do not call this a final prediction.

### 2. Current surface-record screening

Requires accepted or explicitly labelled GS and NGS surface records:

```bash
uv run asdkit screen-inhibitors \
  --surface-record-gs <gs_hash> \
  --surface-record-ngs <ngs_hash> \
  --top-n 8 \
  --ledger state/<run>/ledger
```

Tier-2 reaction paths are slower and should be requested explicitly:

```bash
uv run asdkit screen-inhibitors \
  --surface-record-gs <gs_hash> \
  --surface-record-ngs <ngs_hash> \
  --top-n 8 \
  --barrier-mode reaction_path \
  --refine-top-k 3 \
  --ledger state/<run>/ledger
```

### 3. Fixed regression benchmark

The legacy screening benchmark uses fixed MLIP-relaxed surface fixtures and includes precursor controls. It is a regression check, not a new-surface prediction.

Fast fixture contract:

```bash
uv run pytest -q tests/physics/test_screening_regression_benchmark.py -W ignore::DeprecationWarning
```

Full xTB rerun:

```bash
ASDKIT_RUN_SCREENING_XTB=1 uv run pytest -q tests/physics/test_screening_regression_benchmark.py::test_full_legacy_tier2_xtb_reproduces_reference_table -W ignore::DeprecationWarning
```

## Interpretation rules

- Positive margin means NGS/SiN blocking preference:

```text
Delta_sel = min Ea(GS reactive terminal) - min Ea(NGS reactive terminal)
```

- Negative margin means oxide/GS preference.
- `n.c.` or failed GS path means GS inertness is unproven.
- Capped positive margins are sentinels, not physical 5 eV preferences.
- Precursor controls can be useful in regression tests but must not be recommended as inhibitors.
- GFN2-xTB magnitudes are triage-grade; use signs, orderings, and margins cautiously.
- Inhibitor-independent bridge scans are weaker than inhibitor-present reaction paths.

## Reporting checklist

Every screening handoff should state:

- mode used;
- exact surface/cluster inputs;
- command and run directory;
- ranked candidates and roles;
- GS and NGS terminal barriers where available;
- selectivity margin and caveats;
- failed/non-converged channels;
- whether values are regression, screening, or report-ready records.
