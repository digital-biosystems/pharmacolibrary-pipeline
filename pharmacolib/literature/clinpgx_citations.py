#!/usr/bin/env python3
"""
literature/clinpgx_citations.py — add ClinPGx/PharmGKB guideline-cited primary papers to a
drug's pubmed_results.yaml as a `clinpgx_citations` query, so they are downloaded and fed to
the extractors (chiefly scholarpgx) alongside the PubMed query hits.

ClinPGx guideline annotations (knowledgebase/inputs/clinpgx/guidelineAnnotations/*.json) each list the
primary papers behind a drug×gene recommendation, with a PubMed cross-reference (PMID) + DOI +
title/authors/journal/year/abstract. These are curated, guideline-backed PGx evidence papers
and are mostly DISJOINT from the PubMed queries (e.g. allopurinol: 6 cited, 0 already fetched).
This module maps each guideline to its related drug(s) and emits pubmed-shaped article records
so the existing `literature.download` chain fetches full text with no extra API cost.

Usage:
  python -m pharmacolib.literature.clinpgx_citations tolvaptan
  from pharmacolib.literature.clinpgx_citations import inject_clinpgx_citations
  inject_clinpgx_citations("allopurinol")
"""

from __future__ import annotations

import argparse
import glob
import json
import re
import sys
import unicodedata
from datetime import datetime, timezone
from pathlib import Path

import yaml

from pharmacolib import paths
from pharmacolib.pk.agent import slugify

GUIDELINE_DIR = paths.RAW_INPUTS / "clinpgx" / "guidelineAnnotations"
QUERY_TYPE = "clinpgx_citations"


def _norm(s) -> str:
    s = unicodedata.normalize("NFKC", str(s or "")).lower()
    return re.sub(r"\s+", " ", s).strip()


def _ids(lit: dict) -> tuple[str, str]:
    """(pmid, doi) from a ClinPGx literature/citation object."""
    pmid = doi = ""
    for cr in (lit.get("crossReferences") or []):
        res, rid = cr.get("resource"), cr.get("resourceId")
        if res == "PubMed" and rid:
            pmid = str(rid).strip()
        elif res == "DOI" and rid:
            doi = str(rid).strip()
    if not pmid:
        m = re.search(r"/pubmed/(\d+)", str(lit.get("_sameAs") or ""))
        if m:
            pmid = m.group(1)
    return pmid, doi


def _merge_lit(a: dict, b: dict) -> dict:
    """Merge two ClinPGx records for the same paper — keep *a*, fill any empty field from *b*
    (so a rich `citations` entry upgrades a bare `literature` one)."""
    out = dict(a)
    for k, v in b.items():
        if not out.get(k) and v:
            out[k] = v
    return out


def _citation_to_article(lit: dict) -> dict | None:
    """Convert a (merged) ClinPGx literature/citation object into a pubmed-shaped article
    record (authors as a '; '-joined string, all fields strings — matching fetch_pubmed).
    Returns None when neither a PMID nor a DOI can be recovered."""
    pmid, doi = _ids(lit)
    if not pmid and not doi:
        return None
    authors = lit.get("authors") or []
    authors_str = "; ".join(a for a in authors if a) if isinstance(authors, list) else str(authors)
    year = str(lit.get("year") or "").strip()
    if not year:
        m = re.match(r"(\d{4})", str(lit.get("pubDate") or ""))
        year = m.group(1) if m else ""
    # download derives the paper stem ('{FirstAuthor}_{year}') from authors — when ClinPGx
    # gives no authors (bare guideline.literature entry), fall back to a PMID token so distinct
    # cited papers get distinct, traceable stems instead of colliding on 'unknown_0000'.
    if not authors_str:
        authors_str = f"PMID{pmid}" if pmid else (f"DOI{re.sub(r'[^0-9]', '', doi)[:8]}")
    return {
        "pmid": pmid, "doi": doi,
        "title": str(lit.get("title") or "").strip(),
        "authors": authors_str,
        "journal": str(lit.get("journal") or "").strip(),
        "year": year,
        "volume": str(lit.get("volume") or "").strip(),
        "issue": "",
        "pages": str(lit.get("page") or "").strip(),
        "url": str(lit.get("_sameAs") or (f"https://doi.org/{doi}" if doi else "")).strip(),
        "pubmed_url": (f"https://www.ncbi.nlm.nih.gov/pubmed/{pmid}" if pmid else ""),
        "abstract": str(lit.get("summary") or "").strip(),
    }


def _drug_name_set(drug_dir: Path, drug: str) -> set[str]:
    """Normalised names for matching a guideline's relatedChemicals: generic name + synonyms
    + brands from manifest.yaml, plus the CLI-provided drug string and slug."""
    names = {_norm(drug), _norm(slugify(drug).replace("_", " "))}
    mp = drug_dir / "manifest.yaml"
    if mp.is_file():
        try:
            m = yaml.safe_load(mp.read_text(encoding="utf-8")) or {}
        except yaml.YAMLError:
            m = {}
        names.add(_norm(m.get("generic_name")))
        for key in ("synonyms", "brands"):
            for v in (m.get(key) or []):
                names.add(_norm(v))
    return {n for n in names if n}


def collect_clinpgx_citations(drug: str, drug_dir: Path) -> list[dict]:
    """Every ClinPGx guideline-cited paper for *drug*, deduped by PMID (then DOI). Reads the
    raw guidelineAnnotations JSON (the built sources/clinpgx_guidelines.yaml keeps only a
    subset), matching by the guideline's relatedChemicals against the drug's name set."""
    names = _drug_name_set(drug_dir, drug)
    merged: dict[str, dict] = {}                    # key (pmid or doi) → merged raw record
    for fp in sorted(glob.glob(str(GUIDELINE_DIR / "*.json"))):
        try:
            d = json.load(open(fp, encoding="utf-8"))
        except (json.JSONDecodeError, OSError):
            continue
        g = d.get("guideline") or {}
        chem = {_norm(c.get("name")) for c in (g.get("relatedChemicals") or [])}
        if not (names & chem):
            continue
        # citations first (they carry authors/journal/abstract) then literature, merging by id
        for lit in (d.get("citations") or []) + (g.get("literature") or []):
            pmid, doi = _ids(lit)
            key = pmid or (doi.lower() if doi else None)
            if not key:
                continue
            merged[key] = _merge_lit(merged[key], lit) if key in merged else lit
    articles = [a for a in (_citation_to_article(v) for v in merged.values()) if a]
    return articles


def inject_clinpgx_citations(drug: str) -> int:
    """Append/refresh the `clinpgx_citations` query in the drug's pubmed_results.yaml with the
    guideline-cited papers. Idempotent (replaces any prior clinpgx_citations entry). Returns
    the number of cited papers recorded. download() then fetches their full text."""
    drug_dir = paths.find_drug_dir(slugify(drug))
    pdir = drug_dir / "papers"
    articles = collect_clinpgx_citations(drug, drug_dir)
    pdir.mkdir(parents=True, exist_ok=True)
    rp = pdir / "pubmed_results.yaml"
    record: dict = {}
    if rp.is_file():
        try:
            record = yaml.safe_load(rp.read_text(encoding="utf-8")) or {}
        except yaml.YAMLError:
            record = {}
    queries = [q for q in (record.get("queries") or []) if q.get("type") != QUERY_TYPE]
    if articles:
        queries.append({
            "type": QUERY_TYPE,
            "query": "ClinPGx/PharmGKB guideline-cited primary literature (relatedChemicals match)",
            "total_in_pubmed": len(articles),
            "returned": len(articles),
            "articles": articles,
        })
    record["queries"] = queries
    record["clinpgx_cited_at"] = datetime.now(timezone.utc).isoformat()
    rp.write_text(yaml.safe_dump(record, allow_unicode=True, sort_keys=False,
                                 default_flow_style=False), encoding="utf-8")
    print(f"[clinpgx_citations] {drug}: {len(articles)} guideline-cited paper(s) added to "
          f"pubmed_results.yaml (type={QUERY_TYPE})")
    return len(articles)


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("drug", help="drug generic name (resolved to knowledgebase/drugs/drug_<slug>)")
    args = ap.parse_args()
    n = inject_clinpgx_citations(args.drug)
    if not n:
        print("No ClinPGx guideline citations found for this drug.")
        sys.exit(1)


if __name__ == "__main__":
    main()
