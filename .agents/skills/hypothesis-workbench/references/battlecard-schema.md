# Hypothesis Battlecard Schema

Use this schema in `docs/hypothesis_battlecards.md`. Keep entries concise but evidence-rich.

## Document Header

```md
# Hypothesis Battlecards

Date:
Agent/model:
Task: see `docs/mission.md`
KB state: see `kb/_STATE.md`
Mode: rapid synthesis / deep selection / red-team review
Status: draft / finalists recommended / no strong hypothesis yet
```

## Baseline / Default Hypotheses

These are first-instinct hypotheses used as the novelty baseline.

| ID | Baseline hypothesis | Why obvious/default | Prior-art risk | Feasibility | Status |
|---|---|---|---|---|---|

## Phase Boundary

This document is for hypothesis proposal and evaluation only. Do not record executed analyses, generated figures, or report/manuscript prose here unless the user explicitly requested a later phase.

## Evidence Hook Table

| Hook ID | Type | Source/path | Claim or data | Mechanism/gap/contradiction | Hypothesis relevance |
|---|---|---|---|---|---|

Hook types: `mechanism`, `dataset`, `method`, `contradiction`, `gap`, `prior-art`, `direct-source`.

## Candidate Summary Table

Scores are 1=weak, 5=strong.

| ID | Hypothesis short name | Evidence tier | Novelty | Mechanism | Feasibility | Evidence | Contradiction risk | Figure potential | Paper story | Verdict |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|---|

Evidence tiers:

- `promoted evidence`: grounded in `kb/lit` or `kb/datasets` notes;
- `candidate evidence`: grounded in `kb/candidates` or search-session findings;
- `mixed evidence + model synthesis`: partly grounded but needs targeted checks;
- `speculative / model prior only`: not eligible as finalist.

## Battlecard Template

```md
## H<id> — <short name>

**Hypothesis.** <specific testable claim>

**Evidence tier.** promoted evidence / candidate evidence / mixed evidence + model synthesis / speculative

**Source hooks.**

- Hk1: `<path-or-cite-key>` — <claim/data/gap used>
- Hk2: `<path-or-cite-key>` — <claim/data/gap used>

**Baseline comparison.**

- Similar default hypothesis:
- Why this is not merely the default:
- Would a generic AI team likely propose it? yes/no/unclear, because:

**Closest prior-art risk.**

- Closest known source/claim:
- What remains different:
- Targeted novelty check needed:

**Mechanistic rationale.**

- Causal story:
- Key assumptions:

**Contradictions and failure modes.**

- Contradicting/negative evidence:
- Weakest assumption:
- What would falsify it:

**In-silico execution plan for a later modeling phase.**

- Data/source:
- Tool/model/statistic:
- Steps:
- Endpoint/metric:
- Runtime/complexity estimate:

**Expected result artifact plan.**

- Main figure/table:
- Minimum viable positive result:
- Interpretable negative result:

**Fallback or pivot.**

- If data unavailable:
- If result negative:
- Safer backup hypothesis:

**Paper story.**

- One-sentence narrative:
- Result panels:
- Limitations to disclose:

**Scores.**

| Criterion | Score | Rationale |
|---|---:|---|
| Novelty vs baseline |  |  |
| Mechanistic clarity |  |  |
| In-silico feasibility |  |  |
| Evidence support |  |  |
| Contradiction risk |  |  |
| Figure potential |  |  |
| Paper story |  |  |

**Verdict.** recommend finalist / keep as backup / needs targeted lit-research / needs feasibility test / park-reject

**Next action.** <one concrete next task>
```

## Recommendation Section

```md
## Recommendation

- Current best finalist:
- Backup finalist(s):
- Why this may beat default LLM answers:
- Why this may fail:
- Immediate modeling task:
- Immediate targeted lit-research task:
- Decision needed from humans:
```
