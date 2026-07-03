#!/usr/bin/env python3
"""Generate kb/references.bib from literature note metadata or a local ledger."""

import argparse
import json
import os

LEDGER = ".ledger.json"
BIB = "references.bib"


def bibtex_author(authors):
    values = []
    for author in authors or []:
        parts = str(author).split()
        if len(parts) >= 2:
            values.append(f"{parts[-1]}, {' '.join(parts[:-1])}")
        elif parts:
            values.append(parts[0])
    return " and ".join(values) if values else "Unknown"


def clean(value):
    if value is None:
        return None
    value = str(value).strip()
    return value or None


def entry(key, meta):
    entry_type = "article" if clean(meta.get("journal")) else "misc"
    fields = [f"@{entry_type}{{{key},"]
    fields.append(f"  author = {{{bibtex_author(meta.get('authors', []))}}},")
    if clean(meta.get("title")):
        fields.append(f"  title = {{{{{meta['title']}}}}},")
    mapping = {
        "journal": meta.get("journal"),
        "year": meta.get("year"),
        "doi": meta.get("doi"),
        "url": meta.get("url"),
    }
    for field, value in mapping.items():
        value = clean(value)
        if value:
            fields.append(f"  {field} = {{{value}}},")
    fields.append("}")
    return "\n".join(fields)


def load_ledger(vault):
    path = os.path.join(vault, LEDGER)
    if os.path.exists(path):
        with open(path, encoding="utf-8") as handle:
            return json.load(handle)
    return {}


def save_ledger(vault, ledger):
    os.makedirs(vault, exist_ok=True)
    with open(os.path.join(vault, LEDGER), "w", encoding="utf-8") as handle:
        json.dump(ledger, handle, ensure_ascii=False, indent=2)


def write_bib(vault, ledger):
    body = "\n\n".join(entry(key, ledger[key]) for key in sorted(ledger))
    with open(os.path.join(vault, BIB), "w", encoding="utf-8") as handle:
        handle.write(body + ("\n" if body else ""))


def upsert(vault, key, meta):
    ledger = load_ledger(vault)
    ledger[key] = {
        "authors": meta.get("authors", []),
        "title": meta.get("title"),
        "journal": meta.get("venue") or meta.get("journal"),
        "year": meta.get("year"),
        "doi": meta.get("doi"),
        "url": meta.get("url"),
        "tags": meta.get("tags", []),
    }
    save_ledger(vault, ledger)
    write_bib(vault, ledger)
    return len(ledger)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--vault", default="kb")
    parser.add_argument("--rebuild", action="store_true")
    parser.add_argument("--stats", action="store_true")
    args = parser.parse_args()

    ledger = load_ledger(args.vault)
    if args.rebuild:
        write_bib(args.vault, ledger)
        print(f"references.bib rebuilt: {len(ledger)} entries")
    if args.stats:
        print(f"{len(ledger)} entries in {os.path.join(args.vault, BIB)}")


if __name__ == "__main__":
    main()
