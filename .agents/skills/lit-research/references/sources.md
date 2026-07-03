# Sources and Record Schema

## Record Schema

Scripts exchange JSON records with this shape:

```json
{
  "openalex_id": "W2741809807",
  "doi": "10.1021/example",
  "pmid": "12345678",
  "pmcid": "PMC1234567",
  "arxiv_id": "2305.01234",
  "title": "...",
  "authors": ["Smith J.", "Doe A."],
  "year": 2024,
  "venue": "Journal Name",
  "abstract": "...",
  "oa_pdf_url": "https://...",
  "cited_by_count": 12,
  "referenced_works": ["W...", "W..."],
  "cite_key": "smith2024example",
  "relevance": 4,
  "depth": 0,
  "source": "openalex | europepmc | crossref | arxiv | regulatory | database"
}
```

`cite_key` is first-author surname + year + first significant title word. It is the note filename and BibTeX key.

## Source Strategy

Deep chemistry/pharma research should not rely on a single index. Use multiple source types:

1. bibliographic indexes for papers and citation expansion;
2. biomedical indexes for PubMed/PMC coverage;
3. DOI metadata indexes for long-tail chemistry papers;
4. preprint indexes where relevant;
5. chemistry databases and regulatory sites for non-paper evidence.

## OpenAlex

Primary metadata and citation-graph source.

- Search: `GET https://api.openalex.org/works?search=<q>&per_page=25&mailto=<email>`
- DOI lookup: `/works/doi:<doi>`
- OpenAlex lookup: `/works/<W...>`
- Forward citations: `/works?filter=cites:<W...>`
- Backward citations: `referenced_works` from a work record
- Abstracts are reconstructed from `abstract_inverted_index`
- OA links come from `best_oa_location`, `primary_location`, or `open_access`

Always pass a real `mailto` when possible.

## Europe PMC / PubMed Coverage

Use Europe PMC for biomedical and PubMed/PMC-indexed literature.

- Search: `https://www.ebi.ac.uk/europepmc/webservices/rest/search?query=<q>&format=json&pageSize=25&resultType=core`
- Useful fields: PMID, PMCID, DOI, title, authorString, journalTitle, pubYear, abstractText
- Often better than generic indexes for biomedical safety, pharmacology, toxicology, and mechanistic papers.

## Crossref

Use Crossref for DOI metadata and long-tail journal coverage.

- Search: `https://api.crossref.org/works?query.bibliographic=<q>&rows=25&mailto=<email>`
- Useful for chemistry journals and DOI discovery.
- Crossref abstracts are inconsistent; often use metadata only.

## arXiv

Use for computational chemistry, materials, AI/ML, physics, and preprint-heavy topics.

- Search: `http://export.arxiv.org/api/query?search_query=all:<q>&max_results=25`
- PDF: `https://arxiv.org/pdf/<arxiv_id>.pdf`

## Unpaywall

Use as DOI/OA fallback when OpenAlex has insufficient links.

- `https://api.unpaywall.org/v2/<doi>?email=<email>`

## Chemistry, Pharma, and Regulatory Sources

For chemistry, pharma, materials, or regulatory topics, bibliographic APIs are not enough. Search relevant public sources directly when needed:

- PubChem and PubChem BioAssay;
- ChEMBL;
- FDA guidance, safety communications, review documents;
- EMA assessment reports and guidance;
- ICH guidelines;
- PDB / UniProt;
- patents and supplementary information when they contain concrete chemical examples.

Do not scrape blocked services. Store only checked, relevant information in the KB.

Lightweight helper commands:

```bash
uv run python .agents/skills/lit-research/scripts/direct_sources.py --source pubchem --query "aspirin" --limit 5 > /tmp/pubchem.json
uv run python .agents/skills/lit-research/scripts/direct_sources.py --source chembl --kind molecule --query "aspirin" --limit 5 > /tmp/chembl.json
uv run python .agents/skills/lit-research/scripts/direct_sources.py --source chembl --kind assay --query "HSP90" --limit 5 > /tmp/chembl_assays.json
uv run python .agents/skills/lit-research/scripts/direct_sources.py --source fda --query "boxed_warning:cardiotoxicity" --limit 5 > /tmp/fda.json
uv run python .agents/skills/lit-research/scripts/direct_sources.py --source ema --query "assessment report cardiotoxicity" > /tmp/ema_pointer.json
```

These helpers output direct-source JSON records, not final evidence. Inspect the underlying source, then promote useful records with `source_note.py`:

```bash
uv run python .agents/skills/lit-research/scripts/source_note.py --record /tmp/pubchem.json --summary /tmp/source_summary.json --vault kb
```

For EMA/ICH/guidance/patent pages, a hand-written source JSON plus `source_note.py` is acceptable when the source URL and decision are also recorded in the search-session report.

## Search Session Reports

`frontier.py --classify` is read-only with respect to accepted/rejected decisions: it deduplicates against promoted notes, candidates, recorded decisions, and the current screening log, but it does not mark search results as accepted or rejected. When called with `--screening-log kb/search_sessions/<session>.screening.jsonl`, it appends `returned_unscreened` events so another agent can resume without relying on local `/tmp` files. Only `frontier.py --decide` persists accepted/rejected screening decisions in `kb/.seen/seen.json`; with the same `--screening-log`, it also appends `decision` events.

Every campaign writes a report under `kb/search_sessions/`. The report is the audit trail proving depth:

- query families;
- source types;
- candidates screened;
- novel candidates;
- accepted sources;
- rejected/duplicate counts;
- citation rounds;
- saturation curve;
- gaps and stop reason.
