#!/usr/bin/env python3
"""Write one literature note and update bibliography/concept links."""

import argparse
import json
import os

import bib


def yaml_value(value):
    return json.dumps(value, ensure_ascii=False)


def existing_keys(vault, ext):
    lit_dir = os.path.join(vault, "lit")
    if not os.path.isdir(lit_dir):
        return set()
    return {name[: -len(ext) - 1] for name in os.listdir(lit_dir) if name.endswith("." + ext)}


def url_for(record):
    if record.get("doi"):
        return f"https://doi.org/{record['doi']}"
    return record.get("oa_pdf_url") or ""


def render_note(record, summary, existing):
    key = record["cite_key"]
    tags = summary.get("tags", [])[:4]
    cites = [c for c in summary.get("cites", []) if c in existing and c != key]
    url = url_for(record)
    frontmatter = {
        "cite_key": key,
        "title": record.get("title", ""),
        "authors": record.get("authors", []),
        "year": record.get("year"),
        "venue": record.get("venue"),
        "doi": record.get("doi"),
        "pmid": record.get("pmid"),
        "pmcid": record.get("pmcid"),
        "arxiv_id": record.get("arxiv_id"),
        "openalex_id": record.get("openalex_id"),
        "url": url,
        "relevance": record.get("relevance"),
        "status": "read",
        "tags": tags,
        "source": record.get("source"),
    }
    fm_lines = ["---"]
    for key_name, value in frontmatter.items():
        fm_lines.append(f"{key_name}: {yaml_value(value)}")
    fm_lines.append("---")
    findings = "\n".join(f"- {item}" for item in summary.get("findings", [])) or "- —"
    topics = " · ".join(f"[[{tag}]]" for tag in tags) or "—"
    cite_links = "\n".join(f"- [[{cite}]]" for cite in cites) or "—"
    return f"""{chr(10).join(fm_lines)}

# {record.get('title', '')}

**BibTeX.** `@{record['cite_key']}` — cite from `kb/references.bib`.
**Relevance.** {summary.get('relevance_line', '—')}
**Topics.** {topics}

## Problem

{summary.get('problem', '—')}

## Method

{summary.get('method', '—')}

## Key Findings

{findings}

## Limitations

{summary.get('limitations', '—')}

## Cites in Vault

{cite_links}
"""


def touch_concepts(vault, cite_key, tags, ext):
    concepts_dir = os.path.join(vault, "concepts")
    os.makedirs(concepts_dir, exist_ok=True)
    for tag in tags:
        path = os.path.join(concepts_dir, f"{tag}.{ext}")
        link = f"- [[{cite_key}]]"
        if not os.path.exists(path):
            with open(path, "w", encoding="utf-8") as handle:
                handle.write(f"---\ntitle: {yaml_value(tag)}\ntags: [\"concept\"]\n---\n\n# {tag}\n\n## Papers\n\n{link}\n")
        else:
            with open(path, encoding="utf-8") as handle:
                body = handle.read()
            if link not in body:
                with open(path, "a", encoding="utf-8") as handle:
                    handle.write(f"{link}\n")


def write_note(args):
    with open(args.record, encoding="utf-8") as handle:
        record = json.load(handle)
    with open(args.summary, encoding="utf-8") as handle:
        summary = json.load(handle)

    os.makedirs(os.path.join(args.vault, "lit"), exist_ok=True)
    existing = existing_keys(args.vault, args.ext)
    path = os.path.join(args.vault, "lit", f"{record['cite_key']}.{args.ext}")
    with open(path, "w", encoding="utf-8") as handle:
        handle.write(render_note(record, summary, existing))

    tags = summary.get("tags", [])[:4]
    touch_concepts(args.vault, record["cite_key"], tags, args.ext)
    meta = dict(record)
    meta["url"] = url_for(record)
    meta["tags"] = tags
    total = bib.upsert(args.vault, record["cite_key"], meta)
    print(f"wrote {path}; references.bib entries: {total}")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--record")
    parser.add_argument("--summary")
    parser.add_argument("--vault", default="kb")
    parser.add_argument("--ext", default="md", choices=["md", "mdx"])
    args = parser.parse_args()
    if not args.record or not args.summary:
        raise SystemExit("need --record and --summary")
    write_note(args)


if __name__ == "__main__":
    main()
