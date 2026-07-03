#!/usr/bin/env python3
"""Deduplicate candidate literature records against kb/lit, kb/candidates, and kb/.seen/seen.json."""

import argparse
import datetime
import glob
import json
import os
import re

SEEN_PATH = os.path.join(".seen", "seen.json")


def load_json(path, default):
    try:
        with open(path, encoding="utf-8") as handle:
            return json.load(handle)
    except Exception:
        return default


def save_json(path, data):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w", encoding="utf-8") as handle:
        json.dump(data, handle, ensure_ascii=False, indent=2)


def append_jsonl(path, records):
    if not path or not records:
        return 0
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "a", encoding="utf-8") as handle:
        for record in records:
            handle.write(json.dumps(record, ensure_ascii=False) + "\n")
    return len(records)


def now_iso():
    return datetime.datetime.now(datetime.UTC).replace(microsecond=0).isoformat()


def record_list(payload):
    if isinstance(payload, list):
        return payload
    if isinstance(payload, dict):
        return payload.get("novel") or payload.get("records") or []
    return []


def normalize_title(title):
    return re.sub(r"\s+", " ", re.sub(r"[^a-z0-9 ]", " ", (title or "").lower())).strip()


def note_keys(vault):
    keys = set()
    for pattern in ("*.md", "*.mdx"):
        for path in glob.glob(os.path.join(vault, "lit", pattern)):
            keys.add(os.path.splitext(os.path.basename(path))[0])
    return keys


def jsonl_source_keys(paths):
    keys = set()
    for path in paths:
        if not path or not os.path.exists(path):
            continue
        with open(path, encoding="utf-8") as handle:
            for line in handle:
                if not line.strip():
                    continue
                try:
                    item = json.loads(line)
                except Exception:
                    continue
                if item.get("cite_key"):
                    keys.add(item["cite_key"])
                    keys.add("cite_key:" + str(item["cite_key"]).lower())
                keys.update(k for k in item.get("source_keys", []) if k)
                for field in ("doi", "openalex_id", "pmid", "pmcid", "arxiv_id"):
                    if item.get(field):
                        keys.add(f"{field}:" + str(item[field]).lower())
                title = normalize_title(item.get("title"))
                if title:
                    keys.add("title:" + title)
    return keys


def candidate_source_keys(vault):
    return jsonl_source_keys(glob.glob(os.path.join(vault, "candidates", "*.jsonl")))


def screening_log_keys(path):
    return jsonl_source_keys([path])


def load_seen(vault):
    seen = load_json(os.path.join(vault, SEEN_PATH), {})
    for key in note_keys(vault):
        seen.setdefault(key, {"accepted": True})
    return seen


def source_keys(record):
    keys = []
    if record.get("cite_key"):
        keys.append(str(record["cite_key"]))
        keys.append("cite_key:" + str(record["cite_key"]).lower())
    for field in ("doi", "openalex_id", "pmid", "pmcid", "arxiv_id"):
        if record.get(field):
            keys.append(f"{field}:" + str(record[field]).lower())
    title = normalize_title(record.get("title"))
    if title:
        keys.append("title:" + title)
    return keys


def screening_event(record, event, extra=None):
    payload = {
        "event": event,
        "timestamp": now_iso(),
        "cite_key": record.get("cite_key"),
        "title": record.get("title"),
        "authors": record.get("authors", []),
        "year": record.get("year"),
        "venue": record.get("venue"),
        "doi": record.get("doi"),
        "pmid": record.get("pmid"),
        "pmcid": record.get("pmcid"),
        "arxiv_id": record.get("arxiv_id"),
        "openalex_id": record.get("openalex_id"),
        "source": record.get("source"),
        "source_keys": source_keys(record),
    }
    if extra:
        payload.update(extra)
    return payload


def classify(vault, candidates, screening_log=None):
    """Return records not already present in the KB, candidates, seen memory, or current screening log.

    This does not mark records as accepted/rejected. If --screening-log is set,
    novel records are appended as `returned_unscreened` so another agent can
    resume the same search session without relying on local /tmp files.
    """
    seen = load_seen(vault)
    existing_keys = set()
    for meta in seen.values():
        if isinstance(meta, dict):
            existing_keys.update(k for k in meta.get("source_keys", []) if k)
    existing_keys.update(seen.keys())
    existing_keys.update(candidate_source_keys(vault))
    existing_keys.update(screening_log_keys(screening_log))

    novel = []
    already = []
    batch_keys = set()
    for record in candidates:
        keys = source_keys(record)
        cite_key = record.get("cite_key")
        if any(k in existing_keys or k in batch_keys for k in keys):
            already.append(cite_key or record.get("title"))
            continue
        novel.append(record)
        batch_keys.update(keys)

    logged = append_jsonl(screening_log, [screening_event(record, "returned_unscreened") for record in novel])
    total = len(candidates)
    return {
        "novel": novel,
        "already": already,
        "stats": {
            "screened": total,
            "novel": len(novel),
            "already": len(already),
            "novelty_rate": round(len(novel) / total, 3) if total else 0.0,
            "logged_unscreened": logged,
        },
    }


def decide(vault, decisions, records=None, screening_log=None):
    seen = load_seen(vault)
    records_by_key = {record.get("cite_key"): record for record in record_list(records or []) if record.get("cite_key")}
    decision_events = []
    for decision in decisions:
        key = decision["cite_key"]
        record = records_by_key.get(key, {})
        keys = decision.get("source_keys") or source_keys(record) or [key]
        entry = seen.setdefault(key, {})
        entry.update({
            "relevance": decision.get("relevance"),
            "accepted": bool(decision.get("accepted")),
            "triage_decision": decision.get("triage_decision"),
            "doi": record.get("doi") or decision.get("doi") or entry.get("doi"),
            "title": record.get("title") or decision.get("title") or entry.get("title"),
            "source_keys": sorted(set((entry.get("source_keys") or []) + keys)),
        })
        if decision.get("reason"):
            entry["reason"] = decision.get("reason")
        event_record = dict(record)
        event_record.setdefault("cite_key", key)
        decision_events.append(screening_event(event_record, "decision", decision))
    save_json(os.path.join(vault, SEEN_PATH), seen)
    logged = append_jsonl(screening_log, decision_events)
    return {
        "seen": len(seen),
        "accepted_total": sum(1 for value in seen.values() if isinstance(value, dict) and value.get("accepted")),
        "logged_decisions": logged,
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--vault", default="kb")
    parser.add_argument("--classify", action="store_true")
    parser.add_argument("--decide", action="store_true")
    parser.add_argument("--candidates")
    parser.add_argument("--decisions")
    parser.add_argument("--screening-log", help="shared JSONL handoff log under kb/search_sessions/; records returned_unscreened and decision events")
    args = parser.parse_args()

    if args.classify:
        result = classify(args.vault, load_json(args.candidates, []), args.screening_log)
    elif args.decide:
        result = decide(args.vault, load_json(args.decisions, []), load_json(args.candidates, []) if args.candidates else None, args.screening_log)
    else:
        raise SystemExit("use --classify or --decide")
    print(json.dumps(result, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
