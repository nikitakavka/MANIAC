#!/usr/bin/env python3
"""Validate the literature knowledge base for common consistency problems."""

import argparse
import glob
import json
import os
import re
import sys
from collections import defaultdict

REQUIRED_CANDIDATE_FIELDS = {
    "type",
    "status",
    "cite_key",
    "title",
    "source",
    "relevance",
    "reason",
    "promote_now",
}
TRIAGE_VALUES = {
    "irrelevant",
    "low_priority_background",
    "relevant_deeper_later",
    "candidate_now",
    "promote_now",
    None,
    "",
}
STATUS_VALUES = {"candidate", "promoted", "rejected"}


def add_issue(issues, severity, path, message):
    issues.append({"severity": severity, "path": path, "message": message})


def parse_frontmatter(path):
    try:
        with open(path, encoding="utf-8") as handle:
            text = handle.read()
    except OSError:
        return None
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


def bib_keys(vault):
    path = os.path.join(vault, "references.bib")
    try:
        with open(path, encoding="utf-8") as handle:
            text = handle.read()
    except OSError:
        return set()
    return set(re.findall(r"@\w+\s*\{\s*([^,\s]+)", text))


def candidate_files(vault):
    return sorted(path for path in glob.glob(os.path.join(vault, "candidates", "*.jsonl")) if os.path.isfile(path))


def lit_files(vault):
    return sorted(glob.glob(os.path.join(vault, "lit", "*.md")) + glob.glob(os.path.join(vault, "lit", "*.mdx")))


def dataset_files(vault):
    return sorted(glob.glob(os.path.join(vault, "datasets", "*.md")) + glob.glob(os.path.join(vault, "datasets", "*.mdx")))


def validate_candidates(vault, issues):
    seen = defaultdict(list)
    statuses = defaultdict(list)
    count = 0
    for path in candidate_files(vault):
        with open(path, encoding="utf-8") as handle:
            for line_no, line in enumerate(handle, start=1):
                if not line.strip():
                    continue
                count += 1
                location = f"{path}:{line_no}"
                try:
                    record = json.loads(line)
                except json.JSONDecodeError as exc:
                    add_issue(issues, "error", location, f"invalid JSONL record: {exc}")
                    continue
                missing = sorted(field for field in REQUIRED_CANDIDATE_FIELDS if field not in record)
                if missing:
                    add_issue(issues, "error", location, f"candidate missing required field(s): {', '.join(missing)}")
                key = record.get("cite_key")
                if key:
                    seen[key].append(location)
                    statuses[key].append((location, record.get("status")))
                else:
                    add_issue(issues, "error", location, "candidate missing non-empty cite_key")
                relevance = record.get("relevance")
                if relevance is not None and (not isinstance(relevance, int) or relevance < 1 or relevance > 5):
                    add_issue(issues, "warning", location, "relevance should be an integer from 1 to 5")
                if record.get("status") not in STATUS_VALUES:
                    add_issue(issues, "warning", location, f"unexpected status: {record.get('status')!r}")
                if record.get("triage_decision") not in TRIAGE_VALUES:
                    add_issue(issues, "warning", location, f"unexpected triage_decision: {record.get('triage_decision')!r}")
                if not isinstance(record.get("promote_now"), bool):
                    add_issue(issues, "warning", location, "promote_now should be boolean")
    for key, locations in sorted(seen.items()):
        if len(locations) > 1:
            add_issue(issues, "warning", ", ".join(locations), f"duplicate candidate cite_key: {key}")
    return count, seen, statuses


def validate_lit_and_bib(vault, issues):
    promoted = defaultdict(list)
    notes_without_frontmatter = []
    for path in lit_files(vault):
        meta = parse_frontmatter(path)
        if not meta:
            notes_without_frontmatter.append(path)
            add_issue(issues, "error", path, "promoted literature note missing parseable frontmatter")
            continue
        key = meta.get("cite_key")
        if not key:
            add_issue(issues, "error", path, "promoted literature note missing cite_key")
            continue
        promoted[key].append(path)
    for key, paths in sorted(promoted.items()):
        if len(paths) > 1:
            add_issue(issues, "error", ", ".join(paths), f"duplicate promoted literature cite_key: {key}")

    refs = bib_keys(vault)
    for key, paths in sorted(promoted.items()):
        if key not in refs:
            add_issue(issues, "error", paths[0], f"promoted note cite_key missing from kb/references.bib: {key}")
    return promoted, refs


def validate_state_freshness(vault, issues):
    state = os.path.join(vault, "_STATE.md")
    if not os.path.exists(state):
        add_issue(issues, "error", state, "missing _STATE.md; run rebuild.py")
        return False
    state_mtime = os.path.getmtime(state)
    tracked = lit_files(vault) + dataset_files(vault) + candidate_files(vault) + [os.path.join(vault, "references.bib")]
    newer = [path for path in tracked if os.path.exists(path) and os.path.getmtime(path) > state_mtime + 1]
    if newer:
        add_issue(issues, "warning", state, "_STATE.md appears stale; newer KB files exist: " + ", ".join(newer[:8]) + (" ..." if len(newer) > 8 else ""))
        return False
    return True


def validate(vault):
    issues = []
    candidate_count, candidate_seen, candidate_statuses = validate_candidates(vault, issues)
    promoted, refs = validate_lit_and_bib(vault, issues)
    state_fresh = validate_state_freshness(vault, issues)

    promoted_keys = set(promoted)
    for key, entries in sorted(candidate_statuses.items()):
        if key in promoted_keys:
            not_marked = [location for location, status in entries if status != "promoted"]
            if not_marked:
                add_issue(issues, "warning", ", ".join(not_marked), f"candidate cite_key already has a promoted note: {key}; consider status='promoted'")

    return {
        "vault": vault,
        "summary": {
            "candidate_records": candidate_count,
            "promoted_literature_notes": len(promoted),
            "bib_entries": len(refs),
            "state_fresh": state_fresh,
            "errors": sum(1 for issue in issues if issue["severity"] == "error"),
            "warnings": sum(1 for issue in issues if issue["severity"] == "warning"),
        },
        "issues": issues,
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--vault", default="kb")
    parser.add_argument("--json", action="store_true")
    parser.add_argument("--strict", action="store_true", help="exit non-zero on warnings as well as errors")
    args = parser.parse_args()

    result = validate(args.vault)
    if args.json:
        print(json.dumps(result, ensure_ascii=False, indent=2))
    else:
        summary = result["summary"]
        print(
            "KB validation: "
            f"{summary['errors']} error(s), {summary['warnings']} warning(s); "
            f"{summary['candidate_records']} candidate(s), "
            f"{summary['promoted_literature_notes']} promoted literature note(s), "
            f"{summary['bib_entries']} BibTeX entry/entries."
        )
        for issue in result["issues"]:
            print(f"[{issue['severity']}] {issue['path']}: {issue['message']}")
    errors = result["summary"]["errors"]
    warnings = result["summary"]["warnings"]
    raise SystemExit(1 if errors or (args.strict and warnings) else 0)


if __name__ == "__main__":
    main()
