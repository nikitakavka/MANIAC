---
name: skill-builder
description: Author a new project skill or tighten an existing one. Use when asked to make/build/write a skill, turn a repeated workflow into a skill, or fix a skill that under-triggered, over-triggered, or produced sloppy output.
---

# Skill Builder

## Contract

A project skill is a directory under `.agents/skills/<name>/` containing `SKILL.md` plus optional `scripts/` and `references/`.

## Build Steps

1. Capture intent from context first. Ask only for missing essentials: capability, trigger context, output shape, deterministic steps, and judgment steps.
2. Draft frontmatter:
   - `name`: lowercase slug.
   - `description`: explicit trigger wording; include the nouns and verbs likely to appear in user requests.
3. Draft the body as imperative instructions. Avoid preamble and vague language.
4. Put deterministic repeated IO in `scripts/`. Put schemas and longer guidance in `references/`.
5. Keep the main `SKILL.md` concise. Link detailed references instead of bloating the skill.
6. Self-test on one representative prompt or command when possible.
7. Tighten until the skill is clear enough to use without extra explanation.

## Tightening Checklist

- Description would trigger on paraphrases, not only exact words.
- Every step is a concrete action.
- Stop conditions and failure modes are explicit.
- Scripts have stable inputs and outputs.
- No placeholder files, fake examples, or unused scaffolding.
- Paths match this repository.

## Output

Write or update files under `.agents/skills/<name>/`. Report the changed tree and the skill description.
