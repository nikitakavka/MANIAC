# ASDKit Agentic Pipeline Overview

ASDKit organizes AS-ALD work as a human-approved co-scientist loop.

```text
task / goal
→ evidence or existing priors
→ surface-generation run card
→ validated surface records
→ representative clusters and site densities
→ candidate screening
→ forecast/report/audit
```

The LLM agent is not an oracle. It is a tool-using coordinator that reads instructions, normalizes run cards, launches approved commands, checks validation gates, records provenance, and asks before crossing expensive or scientific-risk boundaries.

## Workflow gates

1. **Task framing** — clarify growth surface, non-growth surface, target film, constraints, and available compute.
2. **Evidence/search** — use `lit-research` or `database-lookup` only; do not generate model claims during evidence mode.
3. **Surface generation** — create or load seeds, run approved MD/generation cards, cleave/passivate, classify sites, and store records.
4. **Screening** — run candidate ranking and optional xTB/tier-2 reaction paths on explicit surface records or fixed benchmark clusters.
5. **Forecast/report** — use only accepted records unless explicitly doing sensitivity/failure analysis.
6. **Output promotion** — write figures/tables/reports to `outputs/` only after approval.

## Reusable scope

The protocol is not limited to SiO2/SiN. For another AS-ALD material pair, replace:

- seed source and density/composition targets;
- passivation table;
- surface-site definitions;
- validation anchors;
- candidate library and reaction templates;
- forecast assumptions.

The routing, ledgers, sanity checks, and audit policy remain reusable.
