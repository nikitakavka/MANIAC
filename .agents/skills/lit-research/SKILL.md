---
name: lit-research
description: Build or extend the shared evidence knowledge base from papers, datasets, assays, regulatory sources, chemical databases, prior art, and contradiction checks. Use for literature/source mining, evidence database building, screening, source notes, dataset notes, citations, novelty-source checks, and KB resume sweeps. Do not use for hypothesis generation, modeling, figures, or report writing.
---

# Literature Research / Evidence KB Builder

## Contract

This skill builds a human-readable evidence database. It does **not** choose or formulate the project thesis/hypothesis.

Allowed outputs:

- `kb/search_sessions/<session>.md` — human-readable audit trail.
- `kb/search_sessions/<session>.screening.jsonl` — shared handoff log for returned-unscreened and decision events.
- `kb/search_sessions/<session>.*.raw.json`, `*.novel.json`, `*.decisions.json` — shared search artifacts when handoff matters.
- `kb/candidates/*.jsonl` — useful screened records not necessarily promoted.
- `kb/lit/*.md` — promoted literature/source notes.
- `kb/datasets/*.md` — promoted dataset, assay, database, regulatory, or direct-source notes.
- `kb/references.bib`, `kb/concepts/*.md`, `kb/_STATE.md` — regenerated KB products.
- `docs/evidence_brief.md` — concise human evidence summary.

Forbidden unless the user explicitly asks for that phase:

- Do not create, rank, or select hypotheses.
- Do not update `docs/hypothesis_battlecards.md`.
- Do not lock anything in `docs/STATUS.md`.
- Do not run modeling or build datasets in `data/raw/` or `data/processed/`.
- Do not generate figures/tables in `outputs/`.
- Do not write or edit report/manuscript files.

Stop at the evidence-building phase boundary and wait for human approval. Completing a rapid evidence run is not permission to begin hypothesis generation.

## If the User Requests Multiple Phases

If a user asks for literature search plus hypothesis generation, modeling, figures, or report writing in one request, perform only the evidence KB-building phase. End with the evidence handoff and ask whether humans approve the next phase.

## Collaboration Rule

Only one active `lit-research` agent may modify `kb/` at a time. Other agents may read `kb/`.

## Tool-Use Rule

Treat scripts in `.agents/skills/lit-research/scripts/` as command-line helpers. Do not read script source during normal evidence work. Read or modify script source only if a command fails, the user asks to debug tooling, or you are explicitly improving the skill/tooling.

## Rapid Mode Golden Path

For a rapid evidence build, optimize for coverage, auditability, and useful handoff; do not try to perfectly adjudicate every returned record.

1. Initialize the campaign report.
2. Generate 6-10 query families.
3. Run bibliographic and direct-source searches.
4. Run `frontier.py --classify` to deduplicate and log returned-unscreened records.
5. Use simple heuristics only to rank the review queue.
6. Inspect title/abstract/metadata for records you actually screen.
7. Keep 15-30 useful candidates and promote 6-10 central sources only if they materially improve the KB.
8. Record decisions for inspected records with one-line reasons.
9. List all accepted candidates and promoted notes in Markdown; summarize rejects/parks by pattern and count.
10. Update `docs/evidence_brief.md`, rebuild/validate the KB, then stop.

If uncertain in rapid mode, keep a potentially useful inspected source as `relevant_deeper_later` rather than overthinking it. Leave low-priority uninspected returns as `returned_unscreened` for future campaigns.

## Screening and Automation Policy

Definitions:

- `returned_unscreened`: returned by an API/search and logged for handoff, but not substantively judged.
- `screened`: title/abstract/metadata or source page was inspected enough to assign a label.
- `candidate`: screened and useful enough to keep in `kb/candidates/`.
- `promoted`: inspected enough to write a defensible curated note in `kb/lit/` or `kb/datasets/`.

Automation may pre-rank, cluster, deduplicate, or format records. Automation must not silently make final scientific screening or promotion decisions. Final labels require metadata/source inspection; `promote_now` requires enough inspection to write a curated note.

Do not manufacture confidence. If a decision is based only on title/abstract/metadata, say so in the reason. If a heuristic ranked the queue, note `metadata heuristic pre-ranking used` in the session report.

## Session Start

1. Run `git pull --rebase`.
2. Read `docs/mission.md`, `docs/STATUS.md`, and `docs/STATUS.md`.
3. Read `kb/_STATE.md`.
4. Read existing `kb/lit/`, `kb/datasets/`, `kb/candidates/`, `kb/search_sessions/*.md`, `kb/search_sessions/*.screening.jsonl`, and `kb/.seen/seen.json` relevant to the topic.
5. Treat existing promoted notes, candidates, and seen decisions as already covered. Do not duplicate.
6. Start a search-session report:

   ```bash
   uv run python .agents/skills/lit-research/scripts/campaign.py --init --mode rapid --topic "<topic>" --vault kb
   ```

7. Use the generated report header to set:

   ```bash
   ARTIFACT_PREFIX="kb/search_sessions/<session-stamp-and-slug>"
   SCREENING_LOG="${ARTIFACT_PREFIX}.screening.jsonl"
   CANDIDATE_FILE="kb/candidates/<session-stamp-and-slug>.jsonl"
   ```

## Initial Evidence Build Mode — Default After Task Selection

Use this when the team just selected a task or asks for an initial/rapid scan. It is broader than a tiny 8-minute skim, but it still does not claim saturation.

Default targets:

```text
TIMEBOX=30-45 minutes unless user specifies otherwise
SCREEN_TARGET=80-150 metadata/source records
CANDIDATE_TARGET=15-30 useful candidate sources
PROMOTED_TARGET=6-10 promoted notes/dataset notes, only if central
QUERY_FAMILIES=6-10
SOURCE_TYPES=3+ when possible
CITATION_ROUNDS=0-1 optional
STOP_REASON=initial evidence build complete / user-time limit reached / not saturated
```

Evidence-building loop:

1. Generate query families from task terms, mechanisms, synonyms, assays, datasets, contradictions, and direct-source terms.
2. Search multiple source types: bibliographic APIs plus direct databases/regulatory/source pages where relevant.
3. Deduplicate against existing KB/candidates/seen memory and append returned-unscreened records to the shared screening log.
4. Rank the review queue if useful; use heuristics only for prioritization, not final labels.
5. Screen records for evidence value, not hypothesis selection, by inspecting at least title/abstract/metadata.
6. Record every inspected/screened decision with a reason.
7. Promote only sources that materially improve the evidence database and have been inspected enough for a curated note.
8. Write/update `docs/evidence_brief.md` with a concise source table and coverage/gap summary.
9. Rebuild and validate the KB.
10. Stop. Do not proceed to hypothesis generation.

## Screening Labels

| Label | Meaning | Where to record |
|---|---|---|
| `irrelevant` | Off-topic or unusable. | `--decide` rejected decision and screening table |
| `low_priority_background` | Broad/generic background, not useful now. | rejected or parked decision |
| `relevant_deeper_later` | Potentially useful for later novelty/mechanism/contradiction/method/data checks. | candidate JSONL with `promote_if` |
| `candidate_now` | Useful evidence source for current task understanding. | candidate JSONL and evidence brief if important |
| `promote_now` | Central source/dataset worth a curated KB note. | `kb/lit/` or `kb/datasets/` |

Do not silently discard borderline records that you actually inspected. If possibly useful later, record them as `relevant_deeper_later`. It is acceptable in rapid mode to leave uninspected low-priority returns as `returned_unscreened`; do not create fake reject decisions for records you did not inspect.

## Search Commands

Bibliographic search:

```bash
uv run python .agents/skills/lit-research/scripts/search.py --source all --query "<query>" --vault kb --mailto <email> > "${ARTIFACT_PREFIX}.round1.raw.json"
```

Source-specific examples:

```bash
uv run python .agents/skills/lit-research/scripts/search.py --source openalex --query "<query>" --vault kb --mailto <email> > "${ARTIFACT_PREFIX}.round1.openalex.raw.json"
uv run python .agents/skills/lit-research/scripts/search.py --source europepmc --query "<query>" --vault kb --mailto <email> > "${ARTIFACT_PREFIX}.round1.europepmc.raw.json"
uv run python .agents/skills/lit-research/scripts/search.py --source crossref --query "<query>" --vault kb --mailto <email> > "${ARTIFACT_PREFIX}.round1.crossref.raw.json"
uv run python .agents/skills/lit-research/scripts/search.py --source arxiv --query "<query>" --vault kb --mailto <email> > "${ARTIFACT_PREFIX}.round1.arxiv.raw.json"
```

Seed/citation expansion:

```bash
uv run python .agents/skills/lit-research/scripts/search.py --ids <doi-or-openalex-id> --vault kb --mailto <email> > "${ARTIFACT_PREFIX}.seed.raw.json"
uv run python .agents/skills/lit-research/scripts/search.py --references <OpenAlexID> --vault kb --mailto <email> > "${ARTIFACT_PREFIX}.refs.raw.json"
uv run python .agents/skills/lit-research/scripts/search.py --cites <OpenAlexID> --vault kb --mailto <email> > "${ARTIFACT_PREFIX}.cites.raw.json"
```

Direct-source helpers:

```bash
uv run python .agents/skills/lit-research/scripts/direct_sources.py --source pubchem --query "<compound>" --limit 5 > "${ARTIFACT_PREFIX}.pubchem.json"
uv run python .agents/skills/lit-research/scripts/direct_sources.py --source chembl --kind molecule --query "<compound-or-target>" --limit 5 > "${ARTIFACT_PREFIX}.chembl_molecule.json"
uv run python .agents/skills/lit-research/scripts/direct_sources.py --source chembl --kind assay --query "<assay term>" --limit 5 > "${ARTIFACT_PREFIX}.chembl_assay.json"
uv run python .agents/skills/lit-research/scripts/direct_sources.py --source fda --query "<drug or safety term>" --limit 5 > "${ARTIFACT_PREFIX}.fda.json"
uv run python .agents/skills/lit-research/scripts/direct_sources.py --source ema --query "<drug or guidance term>" > "${ARTIFACT_PREFIX}.ema_pointer.json"
```

## Screening Commands

Deduplicate and log returned-unscreened records:

```bash
uv run python .agents/skills/lit-research/scripts/frontier.py --classify --candidates "${ARTIFACT_PREFIX}.round1.raw.json" --screening-log "$SCREENING_LOG" --vault kb > "${ARTIFACT_PREFIX}.round1.novel.json"
```

After inspecting/screening records, write decisions to shared memory. A decisions file should include only records you actually judged; it does not need to include every returned-unscreened record:

```bash
# create ${ARTIFACT_PREFIX}.round1.decisions.json
uv run python .agents/skills/lit-research/scripts/frontier.py --decide --decisions "${ARTIFACT_PREFIX}.round1.decisions.json" --candidates "${ARTIFACT_PREFIX}.round1.novel.json" --screening-log "$SCREENING_LOG" --vault kb
```

Append useful accepted candidates:

```bash
uv run python .agents/skills/lit-research/scripts/candidates.py --append --records "${ARTIFACT_PREFIX}.round1.novel.json" --decisions "${ARTIFACT_PREFIX}.round1.decisions.json" --session "$CANDIDATE_FILE"
```

## Promotion

Promote a source only if it has been inspected enough to write a defensible curated note and satisfies at least one:

- central mechanism/source for the active task;
- important contradiction, limitation, or negative evidence;
- public dataset, assay, benchmark, supplementary data, or database slice;
- method source needed to justify later modeling;
- close prior art or novelty-risk source;
- likely later citation.

For papers:

```bash
uv run python .agents/skills/lit-research/scripts/fetch.py --record "${ARTIFACT_PREFIX}.record.json" --vault kb --mailto <email> > "${ARTIFACT_PREFIX}.text.json"
# write ${ARTIFACT_PREFIX}.summary.json after reading
uv run python .agents/skills/lit-research/scripts/write_note.py --record "${ARTIFACT_PREFIX}.record.json" --summary "${ARTIFACT_PREFIX}.summary.json" --vault kb
```

For datasets/direct sources:

```bash
uv run python .agents/skills/lit-research/scripts/source_note.py --record "${ARTIFACT_PREFIX}.pubchem.json" --summary "${ARTIFACT_PREFIX}.source_summary.json" --vault kb
```

## Deep Evidence Campaign Mode

Use deep mode only when explicitly requested by humans after an initial evidence build or after hypothesis finalists need targeted novelty/contradiction/data checks. Deep mode is still evidence-building only; it does not choose the hypothesis.

### Required Resume Sweep Before New Search

Before new external search, review existing shared memory:

1. `kb/_STATE.md`
2. `docs/evidence_brief.md`
3. all `kb/candidates/*.jsonl`
4. all `kb/search_sessions/*.screening.jsonl`
5. promoted `kb/lit/*.md` and `kb/datasets/*.md`
6. `kb/.seen/seen.json`

Record resume-sweep counts in the deep session report:

- candidate records reviewed;
- `relevant_deeper_later` records revisited;
- `returned_unscreened` records reviewed;
- prior decisions respected;
- prior decisions overridden, with reason;
- records promoted/rejected/parked;
- gaps requiring new search.

Only after the resume sweep, run new query families.

### Deep Stop Criteria

Do not declare saturation after a few papers. Stop only with one explicit reason:

- `saturated` after broad query/citation/source diversity and low new-yield;
- `hard cap reached`;
- `user/time limit reached / not saturated`;
- `sparse field proven` with documented failed searches.

Default broad deep targets:

```text
MIN_CANDIDATES=30
TARGET_CANDIDATES=40-60
MIN_PROMOTED=12
SCREEN_CAP=800
MIN_QUERY_FAMILIES=10
MIN_SOURCE_TYPES=4
MIN_CITATION_ROUNDS=2
```

Never pad with weak papers to hit numbers.

## Evidence Brief Requirements

Write or update `docs/evidence_brief.md` with:

- session path(s);
- counters: screened, candidates, promoted literature, promoted datasets/direct sources, rejected/parked, source types, query families;
- top source table:

| Source | Type | What it shows | Relevance | Limitation | KB path/status |
|---|---|---|---:|---|---|

- all promoted notes and accepted candidates individually, at least by title/path/status;
- rejected/parked sources summarized by decision pattern and count rather than dumped as a giant table;

- coverage clusters;
- contradictions/negative evidence;
- datasets/assays/direct sources found;
- gaps and suggested next evidence searches.

Do not include candidate hypotheses or final recommendations in the evidence brief. Use neutral language: `this source may support later hypothesis work`, not `we hypothesize`.

## Finalize

At the end of the phase:

```bash
uv run python .agents/skills/lit-research/scripts/rebuild.py --vault kb
uv run python .agents/skills/lit-research/scripts/validate_kb.py --vault kb
git add kb docs/evidence_brief.md
git commit -m "Update evidence knowledge base"
git pull --rebase
git push
```

Commit only if the user/team wants the phase saved now.

## Final Chat Handoff

End every run with a short chat summary:

```text
Phase completed: Evidence mining / initial evidence build / deep evidence campaign.
Stopped at gate: evidence DB complete; no hypothesis generated or selected.

Summary:
- Search sessions: <n>
- Query families: <n>
- Records screened: <n>
- Candidate sources kept: <n>
- Promoted literature notes: <n>
- Promoted dataset/direct-source notes: <n>
- Rejected/parked sources: <n>
- Source types searched: <list>

Main evidence clusters:
1. ...
2. ...
3. ...

Most important sources:
| Source | What it shows | Relevance | Limitation |
|---|---|---:|---|

Main gaps:
- ...

Files:
- Search report(s): `kb/search_sessions/...md`
- Screening log(s): `kb/search_sessions/...screening.jsonl`
- Candidate file(s): `kb/candidates/...jsonl`
- Evidence brief: `docs/evidence_brief.md`
- KB state: `kb/_STATE.md`

I did not select a hypothesis, run modeling, generate figures/tables, or write report/manuscript text.
I stopped at this phase boundary and need human approval before the next phase.
```
