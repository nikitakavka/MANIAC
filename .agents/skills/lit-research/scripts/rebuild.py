#!/usr/bin/env python3
"""Regenerate kb/references.bib, kb/concepts, and kb/_STATE.md from kb/lit notes."""

import argparse
import datetime
import glob
import json
import os
import re
from collections import defaultdict

import bib


def parse_frontmatter(path):
    with open(path, encoding="utf-8") as handle:
        text = handle.read()
    match = re.match(r"^---\n(.*?)\n---", text, re.S)
    if not match:
        return None
    meta = {}
    for line in match.group(1).splitlines():
        if ":" not in line:
            continue
        key, raw = line.split(":", 1)
        key = key.strip()
        raw = raw.strip()
        try:
            meta[key] = json.loads(raw)
        except Exception:
            meta[key] = raw if raw not in ("", "None", "null") else None
    return meta


def reset_generated_dir(path):
    os.makedirs(path, exist_ok=True)
    for item in glob.glob(os.path.join(path, "*.md")) + glob.glob(os.path.join(path, "*.mdx")):
        os.remove(item)


def count_candidate_lines(vault):
    total = 0
    for path in glob.glob(os.path.join(vault, "candidates", "*.jsonl")):
        with open(path, encoding="utf-8") as handle:
            total += sum(1 for line in handle if line.strip())
    return total


def rebuild(vault, ext, owner):
    lit_dir = os.path.join(vault, "lit")
    notes = sorted(glob.glob(os.path.join(lit_dir, f"*.{ext}")))
    dataset_notes = sorted(glob.glob(os.path.join(vault, "datasets", f"*.{ext}")))
    candidate_count = count_candidate_lines(vault)
    metas = {}
    tags = defaultdict(list)

    for note in notes:
        meta = parse_frontmatter(note)
        if not meta or not meta.get("cite_key"):
            continue
        key = meta["cite_key"]
        metas[key] = meta
        for tag in meta.get("tags", []) or []:
            tags[tag].append(key)

    ledger = {}
    for key, meta in metas.items():
        ledger[key] = {
            "authors": meta.get("authors", []),
            "title": meta.get("title"),
            "journal": meta.get("venue"),
            "year": meta.get("year"),
            "doi": meta.get("doi"),
            "url": meta.get("url"),
            "tags": meta.get("tags", []),
        }
    bib.save_ledger(vault, ledger)
    bib.write_bib(vault, ledger)

    concepts_dir = os.path.join(vault, "concepts")
    reset_generated_dir(concepts_dir)
    for tag, keys in tags.items():
        links = "\n".join(f"- [[{key}]]" for key in sorted(keys))
        with open(os.path.join(concepts_dir, f"{tag}.{ext}"), "w", encoding="utf-8") as handle:
            handle.write(f"---\ntitle: {json.dumps(tag)}\ntags: [\"concept\"]\n---\n\n# {tag}\n\n## Papers\n\n{links}\n")

    topic_lines = "\n".join(
        f"- [[{tag}]] — {len(keys)} papers" for tag, keys in sorted(tags.items(), key=lambda item: -len(item[1]))
    ) or "- —"
    stamp = datetime.datetime.now().strftime("%Y-%m-%d %H:%M")
    with open(os.path.join(vault, "_STATE.md"), "w", encoding="utf-8") as handle:
        handle.write(
            "# Knowledge-base State\n\n"
            f"_Last rebuilt: {stamp} by {owner}._\n\n"
            "Read this file first when resuming literature or dataset work. Do not re-fetch existing papers.\n\n"
            f"- Promoted literature notes: **{len(metas)}**\n"
            f"- Promoted dataset notes: **{len(dataset_notes)}**\n"
            f"- Candidate records: **{candidate_count}**\n"
            "- Literature notes: `kb/lit/`\n"
            "- Dataset notes: `kb/datasets/`\n"
            "- Candidate queues: `kb/candidates/`\n"
            "- Central bibliography: `kb/references.bib`\n"
            "- Concept graph: `kb/concepts/`\n\n"
            f"## Topics Covered\n\n{topic_lines}\n\n"
            "## Resume Protocol\n\n"
            "1. Read `docs/mission.md` and `docs/STATUS.md`.\n"
            "2. Read relevant concept notes, literature notes, dataset notes, and candidate queues.\n"
            "3. Search only beyond existing coverage.\n"
            "4. Promote candidates only when they materially contribute to the project.\n"
            "5. Rebuild this state after adding notes.\n"
        )

    moc_path = os.path.join(vault, f"MOC-literature.{ext}")
    with open(moc_path, "w", encoding="utf-8") as handle:
        handle.write(
            "# Literature Map of Content\n\n"
            "```dataview\n"
            "table year, relevance, status, source from \"lit\" sort relevance desc\n"
            "```\n"
        )
    print(f"rebuilt from {len(metas)} literature notes, {len(dataset_notes)} dataset notes, {candidate_count} candidates: references.bib, {len(tags)} concepts, _STATE.md")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--vault", default="kb")
    parser.add_argument("--ext", default="md", choices=["md", "mdx"])
    parser.add_argument("--owner", default=os.environ.get("USER", "unknown"))
    args = parser.parse_args()
    rebuild(args.vault, args.ext, args.owner)


if __name__ == "__main__":
    main()
