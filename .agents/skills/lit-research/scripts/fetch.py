#!/usr/bin/env python3
"""Fetch open-access text for a literature record; fall back to abstract."""

import argparse
import json
import os
import sys
import time
import urllib.request

try:
    from pypdf import PdfReader
except Exception:  # pragma: no cover
    PdfReader = None


def download(url, destination):
    for attempt in range(3):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "merck-lit-research/1.0"})
            with urllib.request.urlopen(req, timeout=60) as response, open(destination, "wb") as handle:
                handle.write(response.read())
            return True
        except Exception as exc:
            if attempt == 2:
                print(f"[skip] download {url} -> {exc}", file=sys.stderr)
                return False
            time.sleep(2 ** attempt)
    return False


def unpaywall_pdf(doi, email):
    if not doi:
        return None
    try:
        url = f"https://api.unpaywall.org/v2/{doi}?email={email}"
        req = urllib.request.Request(url, headers={"User-Agent": "merck-lit-research/1.0"})
        with urllib.request.urlopen(req, timeout=30) as response:
            location = (json.load(response).get("best_oa_location") or {})
            return location.get("url_for_pdf")
    except Exception:
        return None


def extract_pdf(path, max_chars):
    if PdfReader is None:
        return None
    try:
        reader = PdfReader(path)
        text = "\n".join((page.extract_text() or "") for page in reader.pages)
        text = text.strip()
        return text[:max_chars] if text else None
    except Exception as exc:
        print(f"[skip] extract {path} -> {exc}", file=sys.stderr)
        return None


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--record", required=True)
    parser.add_argument("--vault", default="kb")
    parser.add_argument("--mailto", default="research@example.com")
    parser.add_argument("--max-chars", type=int, default=60000)
    args = parser.parse_args()

    with open(args.record, encoding="utf-8") as handle:
        record = json.load(handle)

    url = record.get("oa_pdf_url")
    if not url and record.get("arxiv_id"):
        url = f"https://arxiv.org/pdf/{record['arxiv_id']}.pdf"
    if not url and record.get("doi"):
        url = unpaywall_pdf(record.get("doi"), args.mailto)

    text = None
    if url:
        cache_dir = os.path.join(args.vault, ".cache")
        os.makedirs(cache_dir, exist_ok=True)
        destination = os.path.join(cache_dir, f"{record['cite_key']}.pdf")
        if os.path.exists(destination) or download(url, destination):
            text = extract_pdf(destination, args.max_chars)

    if text:
        source = "oa-pdf"
    else:
        text = record.get("abstract") or ""
        source = "abstract-only"

    print(json.dumps({"cite_key": record.get("cite_key"), "source": source, "text": text}, ensure_ascii=False))


if __name__ == "__main__":
    main()
