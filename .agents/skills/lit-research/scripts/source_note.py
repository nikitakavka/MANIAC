#!/usr/bin/env python3
"""Write a structured dataset/direct-source note under kb/datasets/."""

import argparse
import json
import os
import re


def load_json(path, default):
    if not path:
        return default
    try:
        with open(path, encoding="utf-8") as handle:
            return json.load(handle)
    except Exception:
        return default


def slugify(text):
    slug = re.sub(r"[^a-z0-9]+", "_", (text or "").lower()).strip("_")
    return slug[:90] or "source"


def yaml_value(value):
    return json.dumps(value, ensure_ascii=False)


def first_record(payload):
    if isinstance(payload, list):
        return payload[0] if payload else {}
    if isinstance(payload, dict):
        return payload
    return {}


def render_note(record, summary, key, status, relevance, tags):
    repository = record.get("repository") or record.get("source") or summary.get("repository") or "direct source"
    source_id = record.get("source_id") or record.get("accession") or key
    title = record.get("title") or summary.get("title") or source_id
    url = record.get("url") or summary.get("url") or ""
    data_type = record.get("data_type") or summary.get("data_type") or "direct source"
    related_papers = summary.get("related_papers", [])
    related_hypotheses = summary.get("related_hypotheses", [])
    frontmatter = {
        "type": "dataset",
        "dataset_key": key,
        "repository": repository,
        "accession": source_id,
        "title": title,
        "url": url,
        "status": status,
        "relevance": relevance,
        "data_type": data_type,
        "organism": summary.get("organism"),
        "conditions": summary.get("conditions", []),
        "related_papers": related_papers,
        "related_hypotheses": related_hypotheses,
        "tags": tags,
        "source": record.get("source"),
    }
    fm_lines = ["---"]
    for name, value in frontmatter.items():
        fm_lines.append(f"{name}: {yaml_value(value)}")
    fm_lines.append("---")

    identifiers = record.get("identifiers") or {}
    identifier_lines = "\n".join(f"- **{name}:** {value}" for name, value in identifiers.items() if value not in (None, [], "")) or "- —"

    return f"""{chr(10).join(fm_lines)}

# {title}

## What It Contains

{summary.get('contains') or record.get('summary') or '—'}

## Why It Matters

{summary.get('why_it_matters') or summary.get('relevance_line') or '—'}

## Identifiers / Records

{identifier_lines}

## Access

- URL: {url or '—'}
- Repository/source: {repository}
- Accession/source ID: {source_id}

## Possible Analysis

{summary.get('possible_analysis') or '—'}

## Limitations

{summary.get('limitations') or '—'}

## Decision

{summary.get('decision') or 'candidate / backup / reject — decide after reading and checking fit to the selected hypothesis.'}
"""


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--record", help="JSON record from direct_sources.py or a hand-written source record")
    parser.add_argument("--summary", help="JSON summary with contains/why_it_matters/possible_analysis/limitations/decision/tags")
    parser.add_argument("--vault", default="kb")
    parser.add_argument("--key")
    parser.add_argument("--title")
    parser.add_argument("--url")
    parser.add_argument("--repository")
    parser.add_argument("--source-id")
    parser.add_argument("--data-type", default="direct source")
    parser.add_argument("--status", default="candidate")
    parser.add_argument("--relevance", type=int, default=3)
    parser.add_argument("--tags", nargs="*", default=None)
    args = parser.parse_args()

    record = first_record(load_json(args.record, {}))
    summary = load_json(args.summary, {})
    if args.title:
        record["title"] = args.title
    if args.url:
        record["url"] = args.url
    if args.repository:
        record["repository"] = args.repository
    if args.source_id:
        record["source_id"] = args.source_id
    if args.data_type:
        record.setdefault("data_type", args.data_type)

    key = args.key or slugify(record.get("source_id") or record.get("title") or record.get("url") or "source")
    tags = args.tags if args.tags is not None else summary.get("tags", ["dataset", "direct-source"])
    os.makedirs(os.path.join(args.vault, "datasets"), exist_ok=True)
    path = os.path.join(args.vault, "datasets", f"{key}.md")
    with open(path, "w", encoding="utf-8") as handle:
        handle.write(render_note(record, summary, key, args.status, args.relevance, tags[:4]))
    print(path)


if __name__ == "__main__":
    main()
