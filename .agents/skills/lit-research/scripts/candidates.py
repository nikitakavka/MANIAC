#!/usr/bin/env python3
"""Append accepted candidate sources to a campaign JSONL file.

Inputs:
- --records: either a JSON list of records or frontier.py output containing {"novel": [...]}
- --decisions: JSON list with cite_key, relevance, accepted, reason, possible_use,
  promote/promote_now, promote_if, and type/source_type when available
"""

import argparse
import json
import os


def load_json(path, default):
    try:
        with open(path, encoding="utf-8") as handle:
            return json.load(handle)
    except Exception:
        return default


def record_list(payload):
    if isinstance(payload, list):
        return payload
    if isinstance(payload, dict):
        return payload.get("novel") or payload.get("records") or []
    return []


def source_keys(record):
    keys = []
    if record.get("cite_key"):
        keys.append(str(record["cite_key"]))
        keys.append(f"cite_key:{str(record['cite_key']).lower()}")
    for field in ("doi", "openalex_id", "pmid", "pmcid", "arxiv_id"):
        if record.get(field):
            keys.append(f"{field}:{str(record[field]).lower()}")
    if record.get("title"):
        keys.append("title:" + " ".join(str(record["title"]).lower().split()))
    return keys


def existing_keys(session):
    keys = set()
    if not os.path.exists(session):
        return keys
    with open(session, encoding="utf-8") as handle:
        for line in handle:
            if not line.strip():
                continue
            try:
                item = json.loads(line)
            except Exception:
                continue
            keys.add(item.get("cite_key"))
            keys.update(item.get("source_keys", []))
    return {k for k in keys if k}


def append_candidates(records_path, decisions_path, session):
    records = record_list(load_json(records_path, []))
    decisions = load_json(decisions_path, [])
    by_key = {record.get("cite_key"): record for record in records if record.get("cite_key")}
    os.makedirs(os.path.dirname(session), exist_ok=True)
    seen = existing_keys(session)
    written = 0

    with open(session, "a", encoding="utf-8") as handle:
        for decision in decisions:
            if not decision.get("accepted"):
                continue
            key = decision.get("cite_key")
            record = by_key.get(key)
            if not record:
                continue
            keys = source_keys(record)
            if key in seen or any(k in seen for k in keys):
                continue
            promote_now = bool(decision.get("promote") or decision.get("promote_now"))
            item = {
                "type": decision.get("type") or decision.get("source_type") or "paper",
                "status": "promoted" if promote_now else "candidate",
                "cite_key": key,
                "title": record.get("title"),
                "authors": record.get("authors", []),
                "year": record.get("year"),
                "venue": record.get("venue"),
                "doi": record.get("doi"),
                "pmid": record.get("pmid"),
                "pmcid": record.get("pmcid"),
                "arxiv_id": record.get("arxiv_id"),
                "openalex_id": record.get("openalex_id"),
                "url": f"https://doi.org/{record['doi']}" if record.get("doi") else record.get("oa_pdf_url"),
                "source": record.get("source"),
                "relevance": decision.get("relevance"),
                "triage_decision": decision.get("triage_decision"),
                "reason": decision.get("reason"),
                "possible_use": decision.get("possible_use", []),
                "promote_now": promote_now,
                "promote_if": decision.get("promote_if"),
                "deep_followup": decision.get("deep_followup"),
                "source_keys": keys,
            }
            handle.write(json.dumps(item, ensure_ascii=False) + "\n")
            written += 1
            seen.add(key)
            seen.update(keys)
    print(json.dumps({"written": written, "session": session}, ensure_ascii=False))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--append", action="store_true")
    parser.add_argument("--records")
    parser.add_argument("--decisions")
    parser.add_argument("--session", required=True)
    args = parser.parse_args()
    if not args.append:
        raise SystemExit("use --append")
    if not args.records or not args.decisions:
        raise SystemExit("need --records and --decisions")
    append_candidates(args.records, args.decisions, args.session)


if __name__ == "__main__":
    main()
