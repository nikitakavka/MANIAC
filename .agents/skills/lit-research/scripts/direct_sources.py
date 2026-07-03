#!/usr/bin/env python3
"""Query lightweight direct pharma/chemistry sources and emit normalized JSON records.

Supported sources are intentionally small and stable enough for rapid triage:
- pubchem: compound name/CID properties from PubChem PUG REST;
- chembl: molecule, target, or assay search from the ChEMBL API;
- fda: openFDA drug-label records;
- ema: a structured EMA search-page record for manual inspection.
"""

import argparse
import json
import re
import sys
import time
import urllib.parse
import urllib.request

PUBCHEM = "https://pubchem.ncbi.nlm.nih.gov/rest/pug"
CHEMBL = "https://www.ebi.ac.uk/chembl/api/data"
OPENFDA_LABEL = "https://api.fda.gov/drug/label.json"
EMA_SEARCH = "https://www.ema.europa.eu/en/search/search"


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
            time.sleep(2**attempt)
    return None


def slugify(text):
    slug = re.sub(r"[^a-z0-9]+", "_", (text or "").lower()).strip("_")
    return slug[:80] or "source"


def first_text(value):
    if isinstance(value, list):
        return value[0] if value else None
    return value


def pubchem_records(query, limit):
    url = f"{PUBCHEM}/compound/name/{urllib.parse.quote(query, safe='')}/cids/JSON"
    data = get_json(url) or {}
    cids = (data.get("IdentifierList") or {}).get("CID", [])[:limit]
    if not cids:
        return []
    props = "IUPACName,MolecularFormula,MolecularWeight,CanonicalSMILES,IsomericSMILES,InChIKey"
    prop_url = f"{PUBCHEM}/compound/cid/{','.join(map(str, cids))}/property/{props}/JSON"
    prop_data = get_json(prop_url) or {}
    records = []
    for item in (prop_data.get("PropertyTable") or {}).get("Properties", []):
        cid = item.get("CID")
        title = item.get("IUPACName") or f"PubChem compound CID {cid}"
        records.append({
            "type": "direct_source",
            "source": "pubchem",
            "repository": "PubChem Compound",
            "source_id": f"CID:{cid}",
            "title": title,
            "url": f"https://pubchem.ncbi.nlm.nih.gov/compound/{cid}",
            "data_type": "compound record / computed and curated chemical identifiers",
            "query": query,
            "summary": f"PubChem compound record for CID {cid}; formula {item.get('MolecularFormula')}, molecular weight {item.get('MolecularWeight')}.",
            "identifiers": {
                "cid": cid,
                "inchikey": item.get("InChIKey"),
                "canonical_smiles": item.get("CanonicalSMILES"),
                "isomeric_smiles": item.get("IsomericSMILES"),
            },
            "raw": item,
        })
    return records


def chembl_records(query, kind, limit):
    if kind == "molecule":
        url = f"{CHEMBL}/molecule/search.json?{urllib.parse.urlencode({'q': query, 'limit': limit})}"
        data = get_json(url) or {}
        items = data.get("molecules", [])[:limit]
        return [{
            "type": "direct_source",
            "source": "chembl",
            "repository": "ChEMBL Molecule",
            "source_id": item.get("molecule_chembl_id"),
            "title": item.get("pref_name") or item.get("molecule_chembl_id"),
            "url": f"https://www.ebi.ac.uk/chembl/compound_report_card/{item.get('molecule_chembl_id')}/",
            "data_type": "bioactive molecule record",
            "query": query,
            "summary": f"ChEMBL molecule record for {item.get('pref_name') or item.get('molecule_chembl_id')}.",
            "identifiers": {
                "chembl_id": item.get("molecule_chembl_id"),
                "max_phase": item.get("max_phase"),
                "molecule_type": item.get("molecule_type"),
            },
            "raw": item,
        } for item in items]

    if kind == "target":
        url = f"{CHEMBL}/target/search.json?{urllib.parse.urlencode({'q': query, 'limit': limit})}"
        data = get_json(url) or {}
        items = data.get("targets", [])[:limit]
        return [{
            "type": "direct_source",
            "source": "chembl",
            "repository": "ChEMBL Target",
            "source_id": item.get("target_chembl_id"),
            "title": item.get("pref_name") or item.get("target_chembl_id"),
            "url": f"https://www.ebi.ac.uk/chembl/target_report_card/{item.get('target_chembl_id')}/",
            "data_type": "drug target record",
            "query": query,
            "summary": f"ChEMBL target record for {item.get('pref_name') or item.get('target_chembl_id')}.",
            "identifiers": {
                "chembl_id": item.get("target_chembl_id"),
                "organism": item.get("organism"),
                "target_type": item.get("target_type"),
            },
            "raw": item,
        } for item in items]

    # Assay endpoint does not have the same search route; use description icontains.
    url = f"{CHEMBL}/assay.json?{urllib.parse.urlencode({'description__icontains': query, 'limit': limit})}"
    data = get_json(url) or {}
    items = data.get("assays", [])[:limit]
    return [{
        "type": "direct_source",
        "source": "chembl",
        "repository": "ChEMBL Assay",
        "source_id": item.get("assay_chembl_id"),
        "title": item.get("description") or item.get("assay_chembl_id"),
        "url": f"https://www.ebi.ac.uk/chembl/assay_report_card/{item.get('assay_chembl_id')}/",
        "data_type": "bioactivity assay metadata",
        "query": query,
        "summary": f"ChEMBL assay record {item.get('assay_chembl_id')} for {item.get('assay_type') or 'unspecified'} assay type.",
        "identifiers": {
            "chembl_id": item.get("assay_chembl_id"),
            "assay_type": item.get("assay_type"),
            "organism": item.get("assay_organism"),
            "target_chembl_id": item.get("target_chembl_id"),
        },
        "raw": item,
    } for item in items]


def fda_records(query, limit):
    params = urllib.parse.urlencode({"search": query, "limit": limit})
    data = get_json(f"{OPENFDA_LABEL}?{params}") or {}
    records = []
    for item in data.get("results", [])[:limit]:
        openfda = item.get("openfda") or {}
        set_id = item.get("set_id") or item.get("id")
        title = first_text(openfda.get("brand_name")) or first_text(openfda.get("generic_name")) or f"openFDA label {set_id}"
        records.append({
            "type": "direct_source",
            "source": "openfda",
            "repository": "openFDA Drug Label",
            "source_id": set_id,
            "title": title,
            "url": f"https://api.fda.gov/drug/label.json?search=set_id:{set_id}" if set_id else OPENFDA_LABEL,
            "data_type": "FDA structured product label",
            "query": query,
            "summary": "openFDA drug-label record; inspect warnings, indications, contraindications, pharmacology, and adverse reactions as relevant.",
            "identifiers": {
                "set_id": set_id,
                "brand_name": openfda.get("brand_name"),
                "generic_name": openfda.get("generic_name"),
                "manufacturer_name": openfda.get("manufacturer_name"),
            },
            "raw": item,
        })
    return records


def ema_records(query, limit):
    del limit
    params = urllib.parse.urlencode({"search_api_fulltext": query})
    url = f"{EMA_SEARCH}?{params}"
    return [{
        "type": "direct_source",
        "source": "ema",
        "repository": "European Medicines Agency website",
        "source_id": f"ema_search:{slugify(query)}",
        "title": f"EMA search results for {query}",
        "url": url,
        "data_type": "regulatory source search page",
        "query": query,
        "summary": "Structured pointer for manual EMA inspection; promote only specific assessment reports, EPARs, or guidance pages after reading them.",
        "identifiers": {},
        "raw": {},
    }]


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--source", choices=["pubchem", "chembl", "fda", "ema"], required=True)
    parser.add_argument("--query", required=True)
    parser.add_argument("--kind", choices=["molecule", "target", "assay"], default="molecule", help="ChEMBL search kind")
    parser.add_argument("--limit", type=int, default=5)
    args = parser.parse_args()

    if args.source == "pubchem":
        records = pubchem_records(args.query, args.limit)
    elif args.source == "chembl":
        records = chembl_records(args.query, args.kind, args.limit)
    elif args.source == "fda":
        records = fda_records(args.query, args.limit)
    else:
        records = ema_records(args.query, args.limit)
    json.dump(records, sys.stdout, ensure_ascii=False, indent=2)


if __name__ == "__main__":
    main()
