---
name: hypothesis-workbench
description: Generate, red-team, score, discard, and compare evidence-bound scientific hypothesis battlecards from the active task and existing KB. Use for baseline hypothesis generation, thesis/hypothesis proposal, hypothesis iteration, novelty comparison, feasibility planning, and candidate ranking. Do not use for literature mining, data analysis, figures, or report writing.
---

# Hypothesis Workbench

## Contract

This skill proposes and evaluates hypotheses from an existing evidence base. It is a phase-bounded reasoning workflow, not an end-to-end research agent.

Allowed outputs:

- `docs/hypothesis_battlecards.md` — detailed, evidence-bound iterations and battlecards.
- `docs/hypothesis_workbench.md` — concise non-destructive summary, if useful.

Forbidden unless the user explicitly asks for another phase:

- Do not modify `kb/`.
- Do not run literature searches or add sources.
- Do not download/build datasets in `data/`.
- Do not run modeling or analysis.
- Do not create figures/tables in `outputs/`.
- Do not write or edit `paper/`.
- Do not lock a final hypothesis in `docs/STATUS.md` unless the user explicitly says to lock it.

Stop after hypothesis battlecards and wait for human discussion. Completing battlecards is not permission to start modeling, figures, or report writing.

## If the User Requests Multiple Phases

If a user asks for hypothesis generation plus literature mining, modeling, figures, or report writing in one request, perform only the hypothesis phase if the evidence base already exists. If the evidence base is missing or weak, produce baselines and request a `lit-research` evidence pass instead of inventing final candidates.

## Required Inputs

### Baseline pass input

For the baseline/default hypothesis pass, read only:

1. `docs/mission.md`
2. `docs/STATUS.md`
3. `docs/STATUS.md`

Do **not** read the KB before writing baselines. Baselines should represent first-instinct ideas that a generic AI team might produce from the task text alone.

### Evidence-informed pass input

After baselines are written, read:

1. `docs/evidence_brief.md`
2. `kb/_STATE.md`
3. relevant `kb/lit/*.md`
4. relevant `kb/datasets/*.md`
5. relevant `kb/candidates/*.jsonl`
6. relevant `kb/search_sessions/*.md`
7. relevant `kb/search_sessions/*.screening.jsonl`
8. existing `docs/hypothesis_workbench.md` and `docs/hypothesis_battlecards.md`, if present

If `docs/mission.md` is empty, do not generate finalist hypotheses. Prepare only reusable criteria/templates.

If `docs/evidence_brief.md` and `kb/` are empty or weak, produce baselines and request an evidence-building `lit-research` pass instead of inventing final candidates.

## Non-Negotiable Guardrails

- Baseline first, without KB contamination.
- Evidence-bound candidates only: every non-baseline hypothesis must cite source hooks from `docs/evidence_brief.md`, `kb/`, candidates, datasets, or search-session logs.
- Label weak ideas as `speculative / model prior only`; these cannot be recommended as finalists.
- Non-destructive edits only. Never delete prior hypotheses; mark as strengthened, weakened, parked, rejected, or needs-check.
- No final lock. Use `current best candidate` or `recommended finalist candidate`, not `final hypothesis`, unless humans explicitly lock it.
- The final chat handoff must name the current best candidate, explain why it appears best, and invite human discussion.
- No candidate may be recommended unless it has a concrete in-silico **plan**. Planning is allowed; executing it is forbidden in this phase.
- Mandatory red-team critique before ranking.
- Allow `no strong hypothesis yet` as a valid outcome.

## Workflow

### 1. Task Frame

Extract from the task:

- objective;
- constraints;
- required output;
- likely data/tool categories;
- judging axes: novelty, feasibility, result quality, paper story;
- ambiguity or assumptions.

### 2. Baseline Pass — Task Text Only

Write 5-10 baseline/default hypotheses from the active task text alone.

For each baseline include:

- hypothesis;
- why it is obvious/default;
- likely prior-art risk;
- rough feasibility;
- whether it is a control, safe fallback, or likely too generic.

These baselines become the novelty comparison set.

### 3. Evidence Pass — Read the KB

Read the evidence brief and KB. Extract structured hooks:

| Hook type | What to capture |
|---|---|
| Mechanism | causal pathway, chemical/biological/physical rationale |
| Dataset/source | public data, assay, database, supplementary table, regulatory source |
| Method | computable model, descriptor, simulation, docking, statistic, benchmark |
| Contradiction | negative evidence, failed assay, safety issue, conflicting mechanism |
| Gap | plausible combination not directly tested, missing comparison, underexplored condition |
| Prior art | close existing claim that may weaken novelty |

Each hook must cite a path or cite key when possible.

### 4. Candidate Synthesis and Iteration

Generate evidence-bound candidates using this form:

```text
Because [source/mechanism hook] and [gap/contradiction/dataset hook], we propose the candidate hypothesis [specific testable claim], which could be evaluated by [in-silico plan] using [data/source].
```

Then iterate:

1. Compare against baselines and downgrade generic ideas.
2. Compare against prior-art hooks and downgrade likely-published ideas.
3. Use contradiction hooks to weaken or falsify candidates.
4. Use dataset/source hooks to upgrade testable candidates and park untestable ones.
5. Merge duplicate candidates.
6. Keep a visible trail of strengthened/weakened/rejected/parked ideas.

### 5. Dataset/Feasibility Reflection

Read dataset/direct-source notes separately after candidate synthesis. Use `references/experimental_design_patterns.md` to tighten later-test plans, but keep this phase to planning only.

For each candidate ask:

- Is there public data or a computable proxy?
- Can the test be done in 48 hours?
- What exact analysis would be run later?
- What figure/table would likely result?
- What minimum result would support the hypothesis?
- What negative result would kill it?

This is still planning only. Do not run the analysis.

### 6. Battlecards

Create battlecards using `references/battlecard-schema.md`.

Each serious candidate must include:

- hypothesis statement;
- evidence tier;
- source hooks;
- baseline comparison;
- closest prior-art risk;
- mechanistic rationale;
- contradictions/failure modes;
- in-silico execution plan;
- expected result artifact plan;
- fallback/pivot;
- paper-story sketch;
- scores and verdict.

### 7. Red-Team and Score

Use `references/hypothesis_quality_criteria.md` to calibrate scientific quality judgments.

Before ranking, red-team each top candidate:

- Has this or a close variant already been published?
- What evidence would make it false or uninteresting?
- What assumption is weakest?
- What would make the later paper indefensible?
- Can the planned analysis produce a convincing figure in 48h?
- Would another AI team likely submit the same idea?

Score 1-5 for:

| Criterion | Meaning |
|---|---|
| Novelty vs baseline | non-obvious relative to first-instinct ideas and close prior art |
| Mechanistic clarity | plausible causal story |
| In-silico feasibility | executable later in 48 hours with public data/tools |
| Evidence support | grounded in KB hooks rather than model priors |
| Contradiction risk | manageable negative/conflicting evidence |
| Figure potential | can later make a clear paper figure/table |
| Paper story | concise, defensible 5-page narrative |

### 8. Verdicts

Allowed verdicts:

- `recommended finalist candidate` — strong enough for human discussion and targeted checks;
- `keep as backup` — feasible but weaker novelty/story;
- `needs targeted lit-research` — promising but prior-art/contradiction gap unresolved;
- `needs feasibility check` — plausible but data/method uncertain;
- `park/reject` — default, duplicated, unsupported, contradicted, or impractical.

If no candidate passes the gates, write `No strong hypothesis yet` and list exact evidence work needed.

## References

- `references/battlecard-schema.md` — required battlecard schema and output tables.
- `references/hypothesis_quality_criteria.md` — borrowed/adapted scientific quality criteria for testability, falsifiability, parsimony, explanatory power, scope, consistency, and novelty.
- `references/experimental_design_patterns.md` — borrowed/adapted experiment and in-silico design patterns for later feasibility planning.

Project phase gates and `battlecard-schema.md` override any upstream report, appendix, LaTeX, or figure-generation wording in the borrowed references.

## Outputs

Write detailed output to:

- `docs/hypothesis_battlecards.md`

Optionally append concise summaries to:

- `docs/hypothesis_workbench.md`

Do not delete previous content. Add dated sections or clear status updates.

## Final Chat Handoff

End every run with a short chat summary:

```text
Phase completed: Hypothesis battlecard generation / hypothesis discard-and-rank review.
Stopped at gate: candidate hypotheses proposed; no final hypothesis locked.

Summary:
- Baseline/default hypotheses generated: <n>
- Evidence-informed candidate hypotheses: <n>
- Parked/rejected hypotheses: <n>
- Recommended finalist candidates: <n>
- Candidates needing targeted lit-research: <n>
- Candidates needing feasibility check: <n>

Current best candidate, not locked:
- Hx — <short name>
- Why it appears best right now:
- Main evidence:
- Main risk:
- Proposed in-silico test plan:
- What humans should discuss before locking:

Other top candidates:
1. Hy — <short name>
   - Why interesting:
   - Main evidence:
   - Main risk:
   - Proposed in-silico test plan:
2. Hz — ...

Rejected or weakened:
- Hx: <reason>
- Hy: <reason>

Files:
- Full iterations and battlecards: `docs/hypothesis_battlecards.md`
- Concise live workbench, if updated: `docs/hypothesis_workbench.md`

I did not edit the KB, run literature search, run modeling, generate figures/tables, or write report/manuscript text.
I stopped at this phase boundary and need human approval before the next phase.
```
