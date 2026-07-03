#!/usr/bin/env python3
"""Search bibliographic sources or expand citation frontiers; output normalized records as JSON.

Sources for --query:
  openalex, europepmc, crossref, arxiv, all

Citation expansion (--cites/--references) uses OpenAlex IDs.
"""

import argparse
import html
import json
import re
import sys
import time
import unicodedata
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET

OA = "https://api.openalex.org/works"
EUROPEPMC = "https://www.ebi.ac.uk/europepmc/webservices/rest/search"
CROSSREF = "https://api.crossref.org/works"
ARXIV = "http://export.arxiv.org/api/query"


def ascii_text(value):
    return unicodedata.normalize("NFKD", value or "").encode("ascii", "ignore").decode()


def get_json(url):
    for attempt in range(3):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "merck-lit-research/1.1"})
            with urllib.request.urlopen(req, timeout=45) as response:
                return json.load(response)
        except Exception as exc:
            if attempt == 2:
                print(f"[skip] {url} -> {exc}", file=sys.stderr)
                return None
            time.sleep(2 ** attempt)
    return None


def get_text(url):
    for attempt in range(3):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "merck-lit-research/1.1"})
            with urllib.request.urlopen(req, timeout=45) as response:
                return response.read().decode("utf-8", errors="replace")
        except Exception as exc:
            if attempt == 2:
                print(f"[skip] {url} -> {exc}", file=sys.stderr)
                return None
            time.sleep(2 ** attempt)
    return None


def strip_markup(value):
    value = re.sub(r"<[^>]+>", " ", value or "")
    return re.sub(r"\s+", " ", html.unescape(value)).strip()


def abstract_from_inverted_index(index):
    if not index:
        return ""
    positions = [(pos, token) for token, pos_list in index.items() for pos in pos_list]
    return " ".join(token for _, token in sorted(positions))


def first_year(value):
    if not value:
        return None
    match = re.search(r"(19|20)\d{2}", str(value))
    return int(match.group(0)) if match else None


def surname_from_author(author):
    """Extract a stable surname-ish token from normalized author strings.

    Source formats differ: OpenAlex/Crossref/arXiv usually emit
    "Given Family", while Europe PMC often emits "Family Initials".
    Prefer the family token when initials make the format obvious.
    """
    text = ascii_text(str(author or "")).strip()
    if not text:
        return "anon"
    if "," in text:
        text = text.split(",", 1)[0]
    tokens = re.findall(r"[A-Za-z][A-Za-z'\-]*", text)
    if not tokens:
        return "anon"
    if len(tokens) == 1:
        return tokens[0]

    def is_initial(token):
        return len(re.sub(r"[^A-Za-z]", "", token)) <= 1

    # "J. P. HUGHES" or "J P Hughes" -> Hughes.
    if is_initial(tokens[0]) or all(is_initial(token) for token in tokens[:-1]):
        return tokens[-1]
    # Europe PMC commonly uses "Long W" / "Derakhchan K" -> Long / Derakhchan.
    if is_initial(tokens[-1]):
        return tokens[0]
    # Default API format is usually "Given Family".
    return tokens[-1]


def cite_key(authors, year, title):
    surname = surname_from_author(authors[0] if authors else "anon")
    surname = re.sub(r"[^a-z]", "", ascii_text(surname).lower()) or "anon"
    stop = {"with", "from", "into", "using", "based", "study", "paper", "role", "effect", "analysis"}
    word = "paper"
    for raw in (title or "").split():
        candidate = re.sub(r"[^a-z]", "", ascii_text(raw).lower())
        if len(candidate) > 3 and candidate not in stop:
            word = candidate
            break
    return f"{surname}{year or 'nd'}{word}"


def empty_record(source, depth=0):
    return {
        "openalex_id": None,
        "doi": None,
        "pmid": None,
        "pmcid": None,
        "arxiv_id": None,
        "title": "",
        "authors": [],
        "year": None,
        "venue": None,
        "abstract": "",
        "oa_pdf_url": None,
        "cited_by_count": 0,
        "referenced_works": [],
        "cite_key": None,
        "relevance": None,
        "depth": depth,
        "source": source,
    }


def normalize_openalex(work, depth=0):
    if not work:
        return None
    authors = [a.get("author", {}).get("display_name", "") for a in work.get("authorships", [])]
    authors = [a for a in authors if a]
    year = work.get("publication_year")
    title = work.get("title") or ""
    best = work.get("best_oa_location") or {}
    primary = work.get("primary_location") or {}
    open_access = work.get("open_access") or {}
    oa_pdf = best.get("pdf_url") or primary.get("pdf_url") or open_access.get("oa_url")
    doi = (work.get("doi") or "").replace("https://doi.org/", "") or None
    rec = empty_record("openalex", depth)
    rec.update({
        "openalex_id": (work.get("id") or "").rsplit("/", 1)[-1],
        "doi": doi,
        "title": title,
        "authors": authors,
        "year": year,
        "venue": ((primary.get("source") or {}).get("display_name")),
        "abstract": abstract_from_inverted_index(work.get("abstract_inverted_index")),
        "oa_pdf_url": oa_pdf,
        "cited_by_count": work.get("cited_by_count", 0),
        "referenced_works": [r.rsplit("/", 1)[-1] for r in work.get("referenced_works", [])],
    })
    rec["cite_key"] = cite_key(authors, year, title)
    return rec


def normalize_europepmc(item, depth=0):
    title = strip_markup(item.get("title"))
    authors = [a.strip() for a in (item.get("authorString") or "").split(",") if a.strip()]
    year = first_year(item.get("pubYear") or item.get("firstPublicationDate"))
    rec = empty_record("europepmc", depth)
    rec.update({
        "doi": item.get("doi"),
        "pmid": item.get("pmid"),
        "pmcid": item.get("pmcid"),
        "title": title,
        "authors": authors,
        "year": year,
        "venue": item.get("journalTitle"),
        "abstract": strip_markup(item.get("abstractText")),
        "cited_by_count": int(item.get("citedByCount") or 0),
    })
    if rec["pmcid"]:
        rec["oa_pdf_url"] = f"https://www.ncbi.nlm.nih.gov/pmc/articles/{rec['pmcid']}/pdf/"
    rec["cite_key"] = cite_key(authors, year, title)
    return rec


def normalize_crossref(item, depth=0):
    title = strip_markup((item.get("title") or [""])[0])
    authors = []
    for author in item.get("author", []) or []:
        parts = [author.get("given"), author.get("family")]
        authors.append(" ".join(p for p in parts if p))
    year = None
    for date_field in ("published-print", "published-online", "published", "created"):
        parts = ((item.get(date_field) or {}).get("date-parts") or [])
        if parts and parts[0]:
            year = parts[0][0]
            break
    rec = empty_record("crossref", depth)
    rec.update({
        "doi": item.get("DOI"),
        "title": title,
        "authors": authors,
        "year": year,
        "venue": (item.get("container-title") or [None])[0],
        "abstract": strip_markup(item.get("abstract")),
        "oa_pdf_url": item.get("URL"),
        "cited_by_count": item.get("is-referenced-by-count", 0),
    })
    rec["cite_key"] = cite_key(authors, year, title)
    return rec


def normalize_arxiv(entry, depth=0):
    ns = {"atom": "http://www.w3.org/2005/Atom", "arxiv": "http://arxiv.org/schemas/atom"}
    title = strip_markup(entry.findtext("atom:title", default="", namespaces=ns))
    summary = strip_markup(entry.findtext("atom:summary", default="", namespaces=ns))
    authors = [a.findtext("atom:name", default="", namespaces=ns) for a in entry.findall("atom:author", ns)]
    published = entry.findtext("atom:published", default="", namespaces=ns)
    year = first_year(published)
    entry_id = entry.findtext("atom:id", default="", namespaces=ns)
    arxiv_id = entry_id.rstrip("/").rsplit("/", 1)[-1]
    doi = entry.findtext("arxiv:doi", default=None, namespaces=ns)
    pdf_url = None
    for link in entry.findall("atom:link", ns):
        if link.attrib.get("title") == "pdf" or link.attrib.get("type") == "application/pdf":
            pdf_url = link.attrib.get("href")
            break
    rec = empty_record("arxiv", depth)
    rec.update({
        "doi": doi,
        "arxiv_id": arxiv_id,
        "title": title,
        "authors": [a for a in authors if a],
        "year": year,
        "venue": "arXiv",
        "abstract": summary,
        "oa_pdf_url": pdf_url or (f"https://arxiv.org/pdf/{arxiv_id}.pdf" if arxiv_id else None),
    })
    rec["cite_key"] = cite_key(rec["authors"], year, title)
    return rec


def normalize_id(identifier):
    identifier = identifier.strip()
    if identifier.startswith("https://openalex.org/"):
        return identifier.rsplit("/", 1)[-1]
    if identifier.lower().startswith("doi:"):
        return identifier
    if identifier.lower().startswith("arxiv:"):
        return "doi:10.48550/arXiv." + identifier.split(":", 1)[1]
    if identifier.startswith("W"):
        return identifier
    if "/" in identifier:
        return "doi:" + identifier.replace("https://doi.org/", "")
    return identifier


def openalex_by_id(identifier, mailto, depth=0):
    ident = normalize_id(identifier)
    url = f"{OA}/{urllib.parse.quote(ident, safe=':/')}?mailto={urllib.parse.quote(mailto)}"
    return normalize_openalex(get_json(url), depth=depth)


def search_openalex(query, per_page, mailto):
    params = urllib.parse.urlencode({"search": query, "per_page": per_page, "mailto": mailto})
    data = get_json(f"{OA}?{params}") or {}
    return [rec for rec in (normalize_openalex(w) for w in data.get("results", [])) if rec]


def search_europepmc(query, per_page):
    params = urllib.parse.urlencode({"query": query, "format": "json", "pageSize": per_page, "resultType": "core"})
    data = get_json(f"{EUROPEPMC}?{params}") or {}
    return [rec for rec in (normalize_europepmc(item) for item in (data.get("resultList") or {}).get("result", [])) if rec]


def search_crossref(query, per_page, mailto):
    params = urllib.parse.urlencode({"query.bibliographic": query, "rows": per_page, "mailto": mailto})
    data = get_json(f"{CROSSREF}?{params}") or {}
    return [rec for rec in (normalize_crossref(item) for item in (data.get("message") or {}).get("items", [])) if rec]


def search_arxiv(query, per_page):
    params = urllib.parse.urlencode({"search_query": f"all:{query}", "start": 0, "max_results": per_page})
    text = get_text(f"{ARXIV}?{params}")
    if not text:
        return []
    root = ET.fromstring(text)
    ns = {"atom": "http://www.w3.org/2005/Atom"}
    return [normalize_arxiv(entry) for entry in root.findall("atom:entry", ns)]


def citing_works(openalex_id, per_page, mailto, depth):
    work_id = normalize_id(openalex_id)
    params = urllib.parse.urlencode({"filter": f"cites:{work_id}", "per_page": per_page, "mailto": mailto})
    data = get_json(f"{OA}?{params}") or {}
    return [rec for rec in (normalize_openalex(w, depth=depth) for w in data.get("results", [])) if rec]


def referenced_works(openalex_id, per_page, mailto, depth):
    seed = openalex_by_id(openalex_id, mailto, depth=depth)
    refs = (seed or {}).get("referenced_works", [])[:per_page]
    return [rec for rec in (openalex_by_id(ref, mailto, depth=depth) for ref in refs) if rec]


def search_by_source(source, query, per_page, mailto):
    if source == "openalex":
        return search_openalex(query, per_page, mailto)
    if source == "europepmc":
        return search_europepmc(query, per_page)
    if source == "crossref":
        return search_crossref(query, per_page, mailto)
    if source == "arxiv":
        return search_arxiv(query, per_page)
    if source == "all":
        records = []
        for each in ("openalex", "europepmc", "crossref", "arxiv"):
            records.extend(search_by_source(each, query, per_page, mailto))
        return records
    raise ValueError(f"unknown source: {source}")


def dedupe(records):
    seen = set()
    unique = []
    for rec in records:
        keys = [rec.get("doi"), rec.get("openalex_id"), rec.get("pmid"), rec.get("pmcid"), rec.get("arxiv_id")]
        title_key = re.sub(r"\s+", " ", re.sub(r"[^a-z0-9 ]", " ", (rec.get("title") or "").lower())).strip()
        keys.append("title:" + title_key if title_key else None)
        key = next((k.lower() for k in keys if k), None)
        if key and key not in seen:
            unique.append(rec)
            seen.add(key)
    return unique


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--source", choices=["openalex", "europepmc", "crossref", "arxiv", "all"], default="openalex")
    parser.add_argument("--query")
    parser.add_argument("--ids", nargs="*")
    parser.add_argument("--cites", nargs="*")
    parser.add_argument("--references", nargs="*")
    parser.add_argument("--per-page", type=int, default=25)
    parser.add_argument("--mailto", default="research@example.com")
    parser.add_argument("--vault", default="kb")
    parser.add_argument("--depth", type=int, default=1)
    args = parser.parse_args()

    records = []
    if args.query:
        records.extend(search_by_source(args.source, args.query, args.per_page, args.mailto))
    for ident in args.ids or []:
        rec = openalex_by_id(ident, args.mailto, depth=0)
        if rec:
            records.append(rec)
    for ident in args.cites or []:
        records.extend(citing_works(ident, args.per_page, args.mailto, args.depth))
    for ident in args.references or []:
        records.extend(referenced_works(ident, args.per_page, args.mailto, args.depth))

    json.dump(dedupe(records), sys.stdout, ensure_ascii=False, indent=2)


if __name__ == "__main__":
    main()
