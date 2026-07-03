# Evidence KB Note Schema

This reference describes the evidence-only KB layout used by `lit-research`. Hypothesis generation belongs in `hypothesis-workbench`, not here.

## Vault Layout

```text
kb/
├── lit/<cite_key>.md          # curated promoted paper/source notes
├── datasets/<dataset_key>.md  # curated dataset/assay/database/regulatory/direct-source notes
├── candidates/<session>.jsonl # screened useful records not necessarily promoted
├── concepts/<topic>.md        # generated concept/topic notes from promoted literature tags
├── _STATE.md                  # generated session entry point
├── references.bib             # generated central bibliography for promoted literature sources
├── search_sessions/*.md       # committed search audit reports
├── search_sessions/*.screening.jsonl # returned-unscreened and decision handoff events
├── .seen/seen.json            # accepted/rejected screening decisions
├── .ledger.json               # local generated cache; ignored by git
└── .cache/                    # raw API/PDF cache; ignored by git
```

`lit/` and `datasets/` are curated evidence. `candidates/` preserves useful screened records without polluting curated notes.

## Candidate JSONL Schema

Each line in `kb/candidates/<session>.jsonl` is one screened source that passed the relevance floor but was not necessarily promoted.

```json
{
  "type": "paper",
  "status": "candidate",
  "cite_key": "smith2024example",
  "title": "Example title",
  "doi": "10.0000/example",
  "source": "openalex",
  "relevance": 3,
  "triage_decision": "relevant_deeper_later",
  "reason": "Mechanism source, not central enough to promote yet",
  "possible_use": ["mechanism", "background"],
  "promote_now": false,
  "promote_if": "Promote if this mechanism becomes central in later hypothesis work",
  "deep_followup": "Check full text for assay conditions and limitations"
}
```

Allowed `triage_decision` values:

- `irrelevant`
- `low_priority_background`
- `relevant_deeper_later`
- `candidate_now`
- `promote_now`

Candidate status values:

- `candidate`
- `promoted`
- `rejected`

## Screening Handoff Log

`kb/search_sessions/<session>.screening.jsonl` stores source handoff events that let another agent resume without relying on local files.

Event types:

- `returned_unscreened`: returned by search/deduplication but not yet judged.
- `decision`: screened and accepted/rejected/parked/promoted decision recorded.

Every `decision` should also be summarized in the Markdown session report so humans can inspect it without reading JSONL.

## Literature Note Template

```md
---
cite_key: smith2024example
title: "Example title"
authors: [Smith J., Doe A.]
year: 2024
venue: Example Journal
doi: 10.0000/example
pmid:
pmcid:
arxiv_id:
openalex_id: W123456789
url: https://doi.org/10.0000/example
relevance: 4
status: read
tags: [topic-one, topic-two]
source: openalex
---

# Example title

**BibTeX.** `@smith2024example` — cite from `kb/references.bib`.
**Relevance.** One evidence-focused line tying this source to the active task.
**Topics.** [[topic-one]] · [[topic-two]]

## Problem

## Method / Source Type

## Key Findings

- 

## Limitations / Caveats

## Possible Later Use

Evidence-only note: describe what later hypothesis or method work might use this for without proposing a final hypothesis.

## Cites in Vault

[[othercitekey]]
```

## Dataset / Direct-Source Note Template

Use `kb/datasets/<dataset_key>.md` for public datasets, assays, database slices, supplementary tables, regulatory datasets, or other reusable data sources.

```md
---
type: dataset
dataset_key: chembl_assay_chembl123456
repository: ChEMBL
accession: CHEMBL123456
title: "Example assay or dataset title"
url: https://...
status: candidate
relevance: 4
data_type: bioactivity assay
organism:
conditions: []
related_papers: [smith2024example]
related_hypotheses: []
tags: [dataset, assay]
---

# Dataset title

## What It Contains

## Why It Matters as Evidence

## Samples / Conditions / Records

## Access

## Possible Later Analysis

Planning only; do not run analysis in `lit-research`.

## Limitations

## Decision

Use / backup / reject, with rationale.
```

## Search Session Report Requirements

Every evidence search session report should include:

- mode and phase boundary;
- candidate file;
- screening handoff log;
- shared artifact prefix;
- query families;
- source types searched;
- screened/novel/candidate/promoted counts;
- human-readable screening decisions with reasons for inspected sources;
- all accepted candidates and promoted sources listed individually;
- candidate source table;
- promoted literature/dataset notes;
- rejected/parked patterns summarized by count/reason;
- evidence clusters covered;
- contradictions/negative evidence;
- datasets/assays/direct sources found;
- undercovered gaps;
- stop reason.

## Validation

Run KB validation after rebuild and before committing literature updates:

```bash
uv run python .agents/skills/lit-research/scripts/validate_kb.py --vault kb
```

The validator checks candidate JSONL records, duplicate cite keys, promoted literature notes missing BibTeX entries, and whether `_STATE.md` appears stale relative to KB files. Use `--strict` if warnings should fail the check.

## Promotion Rules

Promote only if a source was inspected enough to write a defensible curated note and materially supports, weakens, contextualizes, or operationalizes evidence for the active task, method choice, dataset choice, contradiction search, novelty check, or later citation.

Heuristics may rank a review queue, but final promotion cannot be heuristic-only. Keep uncertain but potentially useful inspected sources in candidates with `promote_if`.

## Graph Rules

- Use 2-4 tags per promoted literature note.
- Each literature tag maps to `kb/concepts/<tag>.md`.
- Wikilinks use bare cite keys, e.g. `[[smith2024example]]`.
- `## Cites in Vault` links only to notes that already exist.
- `_STATE.md` is the session entry point for future agents.
