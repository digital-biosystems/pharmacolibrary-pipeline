#!/usr/bin/env python3
"""
literature/import_manual.py — Import manually-downloaded full-text PDFs into the KB.

For each PDF in a source directory this parses the PDF text, extracts its DOI (and
PMID when present), works out which drug the paper belongs to, moves the PDF into that
drug's papers/ directory, and writes/updates the matching *_metadata.yaml.

How a PDF is routed to a drug:

  0. Identifier recovery — the DOI/PMID is parsed from the PDF text. When neither is
     present, the paper's TITLE (GROBID header, else first text line) is searched in
     PubMed; a close title match (fuzzy ratio ≥ 0.85) supplies the DOI/PMID and the
     PubMed record (title/authors/year/abstract) used below.

  1. DOI match — the DOI is looked up across every drug's papers/pubmed_results.yaml
     (and existing *_metadata.yaml).  A hit gives both the drug AND the full article
     record.  A DOI may match several drugs (a paper listed under each); the PDF is
     imported into every matching drug.

  2. Drug-name fallback — when the DOI is in no pubmed_results.yaml, the PDF text (plus
     any PubMed title/abstract from step 0) is
     scanned for each drug's generic_name / synonyms.  The best-scoring drug (>= --min-name-hits
     whole-word mentions, unambiguous winner) is chosen, and the paper is recorded there
     under a new "type: manual" query block in that drug's pubmed_results.yaml.  For these
     not-in-pubmed papers the bibliographic metadata (author, year, title, journal,
     abstract) is resolved from the DOI via Crossref, falling back to a GROBID header
     parse of the PDF (--grobid-url / --no-grobid) so the file lands as {Author}_{Year}.

The imported metadata always carries:
    pdf_source: manual
    downloaded_at: <the PDF file's modification time>   (no pdf_url)

Manual (not-in-pubmed) papers additionally get an entry appended to the drug's
pubmed_results.yaml under a `- type: manual` query, with downloaded_at = the file mtime.

Usage:
  python -m pharmacolib.literature.import_manual --dir ./manual_pdfs
  python -m pharmacolib.literature.import_manual --dir ./manual_pdfs --dry-run
  python -m pharmacolib.literature.import_manual --dir ./manual_pdfs --copy
  python -m pharmacolib.literature.import_manual --pdf paper.pdf --drug tolvaptan   # one PDF, given drug
  python -m pharmacolib.literature.import_manual --link 10.1002/cpt.123 --drug tolvaptan
  python -m pharmacolib.literature.import_manual --text-file t.txt --text-kind abstract --drug tolvaptan
"""
from __future__ import annotations

import argparse
import difflib
import re
import shutil
from datetime import datetime, timezone
from pathlib import Path

import requests
import yaml

from pharmacolib import paths, tls
from pharmacolib.literature.download import (
    _stem, _assign_slot, _find_existing_article,
)
from pharmacolib.extract.pdf import GROBID_DEFAULT_URL, grobid_available
from pharmacolib.literature.import_pdfs import _grobid_header


CROSSREF_URL = "https://api.crossref.org/works/{doi}"
_CROSSREF_MAILTO = "pk-knowledge@users.noreply.github.com"

# ── DOI / PMID parsing ────────────────────────────────────────────────────────
# DOI syntax: 10.<registrant>/<suffix>.  Suffix runs until whitespace; trailing
# sentence punctuation is stripped afterwards.
_DOI_RE  = re.compile(r'10\.\d{4,9}/[^\s"\'<>]+', re.IGNORECASE)
_PMID_RE = re.compile(r'PMID:?\s*(\d{4,9})', re.IGNORECASE)


def normalize_doi(doi: str) -> str:
    doi = (doi or "").strip().lower()
    doi = re.sub(r'^(https?://(dx\.)?doi\.org/|doi:\s*)', '', doi)
    return doi.rstrip('.,;)]}>\'"')


def extract_text(pdf_path: Path, max_pages: int = 4) -> str:
    """Return text from the first *max_pages* + last page (DOIs live on page 1 or
    in the reference footer).  Tries PyMuPDF, then pdfplumber; '' if neither works."""
    try:
        import fitz  # PyMuPDF
        with fitz.open(pdf_path) as doc:
            idxs = list(range(min(max_pages, doc.page_count)))
            if doc.page_count - 1 not in idxs:
                idxs.append(doc.page_count - 1)
            return "\n".join(doc[i].get_text() for i in idxs)
    except Exception:
        pass
    try:
        import pdfplumber
        with pdfplumber.open(pdf_path) as pdf:
            pages = pdf.pages[:max_pages]
            if pdf.pages and pdf.pages[-1] not in pages:
                pages = list(pages) + [pdf.pages[-1]]
            return "\n".join((p.extract_text() or "") for p in pages)
    except Exception:
        return ""


def find_doi(text: str) -> str:
    m = _DOI_RE.search(text or "")
    return normalize_doi(m.group(0)) if m else ""


def find_pmid(text: str) -> str:
    m = _PMID_RE.search(text or "")
    return m.group(1) if m else ""


# ── DOI → bibliographic metadata (Crossref, then GROBID) ──────────────────────

def _strip_jats(abstract: str) -> str:
    """Crossref abstracts are JATS XML; drop the tags, keep the text."""
    txt = re.sub(r"<[^>]+>", " ", abstract or "")
    return re.sub(r"\s+", " ", txt).strip()


def _crossref_authors(authors: list) -> str:
    """Crossref author list -> 'Family IN; Family2 IN2; ...' (PubMed style)."""
    out = []
    for a in authors or []:
        family = (a.get("family") or "").strip()
        given  = (a.get("given") or "").strip()
        initials = "".join(w[0] for w in re.split(r"[\s.-]+", given) if w)
        if family:
            out.append(f"{family} {initials}".strip())
        elif a.get("name"):
            out.append(a["name"].strip())
    return "; ".join(out)


def fetch_crossref(doi: str, timeout: int = 15) -> dict | None:
    """Bibliographic metadata for *doi* from Crossref. Returns an article dict
    (title/authors/year/journal/volume/issue/pages/abstract/doi) or None on failure."""
    if not doi:
        return None
    try:
        resp = requests.get(
            CROSSREF_URL.format(doi=doi),
            params={"mailto": _CROSSREF_MAILTO},
            headers={"User-Agent": f"pharmacolib (mailto:{_CROSSREF_MAILTO})"},
            timeout=timeout, verify=tls.verify(),
        )
        if not resp.ok:
            return None
        msg = resp.json().get("message") or {}
    except Exception:
        return None

    def _first(key):
        v = msg.get(key)
        return (v[0] if isinstance(v, list) and v else v) or ""

    year = ""
    for k in ("published-print", "published-online", "issued", "created"):
        parts = (msg.get(k) or {}).get("date-parts") or []
        if parts and parts[0] and parts[0][0]:
            year = str(parts[0][0])
            break

    art = {
        "title":    str(_first("title")).strip(),
        "authors":  _crossref_authors(msg.get("author")),
        "year":     year,
        "journal":  str(_first("container-title")).strip(),
        "volume":   str(msg.get("volume") or "").strip(),
        "issue":    str(msg.get("issue") or "").strip(),
        "pages":    str(msg.get("page") or "").strip(),
        "abstract": _strip_jats(msg.get("abstract", "")),
        "doi":      normalize_doi(msg.get("DOI", doi)),
    }
    return art if (art["title"] or art["authors"]) else None


def enrich_metadata(doi: str, pdf_path: Path, *, grobid_url: str,
                    use_grobid: bool) -> dict:
    """Resolve bibliographic metadata for a not-in-pubmed paper:
      1. Crossref by DOI (online).
      2. GROBID header parse of the PDF, when Crossref yields nothing.
    Returns an article dict (possibly with empty fields)."""
    art = fetch_crossref(doi) if doi else None
    if art and art.get("authors") and art.get("year"):
        return art

    if use_grobid:
        g = _grobid_header(pdf_path, grobid_url)   # {title,authors,year,doi,abstract}
        if g and (g.get("authors") or g.get("title")):
            merged = dict(art or {})
            for k, v in g.items():
                if v and not merged.get(k):
                    merged[k] = v
            merged["doi"] = normalize_doi(merged.get("doi") or doi)
            return merged
    return art or {}


# ── Indexes over the knowledge base ───────────────────────────────────────────

# Prefer libyaml's C loader — parsing ~13k result files with the pure-Python
# loader is minutes slower.
_LOADER = getattr(yaml, "CSafeLoader", yaml.SafeLoader)


def _read_yaml(path: Path) -> dict:
    try:
        with open(path, "rb") as f:
            return yaml.load(f, Loader=_LOADER) or {}
    except Exception:
        return {}


def build_doi_index() -> dict[str, list[tuple[Path, dict]]]:
    """Map normalized DOI -> list of (drug_dir, article dict) across all drugs,
    from each drug's papers/pubmed_results.yaml (the authoritative match source)."""
    index: dict[str, list[tuple[Path, dict]]] = {}
    for drug_dir in paths.iter_drug_dirs():
        res = _read_yaml(drug_dir / "papers" / "pubmed_results.yaml")
        for query in res.get("queries", []) or []:
            for art in query.get("articles", []) or []:
                doi = normalize_doi(art.get("doi", ""))
                if doi:
                    index.setdefault(doi, []).append((drug_dir, art))
    return index


def build_name_index() -> list[tuple[Path, re.Pattern]]:
    """For each drug, a compiled whole-word regex over generic_name + synonyms."""
    out: list[tuple[Path, re.Pattern]] = []
    for drug_dir in paths.iter_drug_dirs():
        man = _read_yaml(drug_dir / "manifest.yaml")
        names = {man.get("generic_name", "")}
        names.update(man.get("synonyms", []) or [])
        names = {n.strip() for n in names if n and len(n.strip()) >= 4}
        if not names:
            continue
        alt = "|".join(sorted((re.escape(n) for n in names), key=len, reverse=True))
        out.append((drug_dir, re.compile(rf'\b(?:{alt})\b', re.IGNORECASE)))
    return out


def match_drug_by_name(text: str, name_index, min_hits: int
                       ) -> tuple[Path | None, list[tuple[Path, int]]]:
    """Return (best_drug_dir_or_None, ranked_hits). Best wins only when its score
    is >= min_hits and strictly greater than the runner-up (no ambiguity)."""
    scored = []
    for drug_dir, pat in name_index:
        n = len(pat.findall(text))
        if n:
            scored.append((drug_dir, n))
    scored.sort(key=lambda t: t[1], reverse=True)
    if not scored or scored[0][1] < min_hits:
        return None, scored
    if len(scored) > 1 and scored[1][1] == scored[0][1]:
        return None, scored           # tie → ambiguous, refuse to guess
    return scored[0][0], scored


# ── Metadata + pubmed_results writing ─────────────────────────────────────────

def _iso_mtime(pdf_path: Path) -> str:
    return datetime.fromtimestamp(
        pdf_path.stat().st_mtime, tz=timezone.utc).isoformat()


def _build_journal(article: dict) -> str:
    journal = (article.get("journal") or "").strip()
    vol   = (article.get("volume") or "").strip()
    issue = (article.get("issue") or "").strip()
    pages = (article.get("pages") or "").strip()
    if vol:   journal += f" {vol}"
    if issue: journal += f"({issue})"
    if pages: journal += f":{pages}"
    return journal


def write_manual_metadata(meta_path: Path, article: dict, downloaded_at: str) -> None:
    """Write a *_metadata.yaml with pdf_source=manual and downloaded_at=file mtime.
    Overwrites any existing record for this slot (e.g. an old metadata-only stub)."""
    pmid = str(article.get("pmid", "")).strip()
    record = {
        "title":      (article.get("title") or "").strip(),
        "authors":    (article.get("authors") or "").strip(),
        "journal":    _build_journal(article),
        "year":       str(article.get("year") or "").strip(),
        "doi":        normalize_doi(article.get("doi", "")),
        "pmid":       pmid,
        "pubmed_url": f"https://pubmed.ncbi.nlm.nih.gov/{pmid}" if pmid else "",
        "abstract":   (article.get("abstract") or "").strip(),
        "pdf_source": "manual",
        "downloaded_at": downloaded_at,
        "bibliography_source": article.get("bibliography_source", ""),
    }
    record = {k: v for k, v in record.items() if v != ""}
    with open(meta_path, "w", encoding="utf-8") as f:
        yaml.dump(record, f, allow_unicode=True, sort_keys=False,
                  default_flow_style=False)


def add_manual_query_entry(drug_dir: Path, article: dict, downloaded_at: str,
                           dry_run: bool) -> None:
    """Append *article* to the drug's pubmed_results.yaml under a `- type: manual`
    query block (creating the block on first use). Idempotent per DOI/PMID."""
    res_path = drug_dir / "papers" / "pubmed_results.yaml"
    res = _read_yaml(res_path)
    res.setdefault("queries", [])
    manual_q = next((q for q in res["queries"] if q.get("type") == "manual"), None)
    if manual_q is None:
        manual_q = {"type": "manual", "articles": []}
        res["queries"].append(manual_q)
    manual_q.setdefault("articles", [])

    doi  = normalize_doi(article.get("doi", ""))
    pmid = str(article.get("pmid", "")).strip()
    for a in manual_q["articles"]:
        if (doi and normalize_doi(a.get("doi", "")) == doi) or \
           (pmid and str(a.get("pmid", "")).strip() == pmid):
            a["downloaded_at"] = downloaded_at   # refresh timestamp, no dup
            break
    else:
        entry = {k: v for k, v in {
            "pmid":     pmid,
            "title":    (article.get("title") or "").strip(),
            "authors":  (article.get("authors") or "").strip(),
            "journal":  (article.get("journal") or "").strip(),
            "year":     str(article.get("year") or "").strip(),
            "volume":   str(article.get("volume") or "").strip(),
            "issue":    str(article.get("issue") or "").strip(),
            "pages":    str(article.get("pages") or "").strip(),
            "doi":      doi,
            "url":      f"https://pubmed.ncbi.nlm.nih.gov/{pmid}" if pmid else "",
            "abstract": (article.get("abstract") or "").strip(),
            "downloaded_at": downloaded_at,
        }.items() if v}
        manual_q["articles"].append(entry)

    if not dry_run:
        with open(res_path, "w", encoding="utf-8") as f:
            yaml.dump(res, f, allow_unicode=True, sort_keys=False,
                      default_flow_style=False)


# ── Per-PDF import ────────────────────────────────────────────────────────────

def _pdf_stem(article: dict, doi: str, pmid: str) -> str:
    authors = (article.get("authors") or "").strip()
    year    = str(article.get("year") or "").strip()
    if authors and year:
        return _stem(authors, year)
    if doi:
        return re.sub(r"[^\w-]", "_", doi.split("/")[-1]) or "manual"
    if pmid:
        return f"pmid_{pmid}"
    return "manual"


def place_pdf(src_pdf: Path, drug_dir: Path, article: dict, downloaded_at: str,
              move: bool, dry_run: bool) -> Path:
    """Copy/move the PDF into drug_dir/papers, write metadata. Returns dest pdf path."""
    pdir = drug_dir / "papers"
    doi  = normalize_doi(article.get("doi", ""))
    pmid = str(article.get("pmid", "")).strip()

    existing = _find_existing_article(pdir, pmid, doi)
    if existing:
        meta_path, _ = existing
        stem = meta_path.stem[:-len("_metadata")]
        pdf_path = pdir / f"{stem}.pdf"
    else:
        stem = _pdf_stem(article, doi, pmid)
        pdf_path, meta_path = _assign_slot(pdir, stem, pmid, doi) if not dry_run \
            else (pdir / f"{stem}.pdf", pdir / f"{stem}_metadata.yaml")

    if not dry_run:
        pdir.mkdir(parents=True, exist_ok=True)
        # copy first (leave source intact until the whole placement succeeds)
        shutil.copy2(src_pdf, pdf_path)
        write_manual_metadata(meta_path, article, downloaded_at)
    return pdf_path


def import_pdf(src_pdf: Path, doi_index, get_name_index, *, move: bool,
               min_hits: int, dry_run: bool,
               grobid_url: str = GROBID_DEFAULT_URL, use_grobid: bool = False,
               ncbi_key: str | None = None) -> dict:
    """Import one PDF. Returns a result dict for reporting.
    *get_name_index* is a zero-arg callable that lazily builds the drug-name index
    (only needed for PDFs whose DOI is not in any pubmed_results.yaml)."""
    downloaded_at = _iso_mtime(src_pdf)
    text = extract_text(src_pdf)
    doi  = find_doi(text)
    pmid = find_pmid(text)

    # No identifier in the PDF text → look the paper up in PubMed by its title, and use
    # the hit's DOI/PMID (and its title/abstract, which help the drug-name fallback).
    pm_article = None
    if not doi and not pmid:
        title = _extract_title(src_pdf, text, grobid_url, use_grobid)
        pm_article = pubmed_by_title(title, ncbi_key=ncbi_key)
        if pm_article:
            doi = normalize_doi(pm_article.get("doi", ""))
            pmid = str(pm_article.get("pmid", "")).strip()
        if not doi and not pmid:
            return {"pdf": src_pdf.name, "status": "no_doi",
                    "detail": f"no DOI/PMID in text; no PubMed title match "
                              f"({title[:60]!r})" if title else "no DOI/PMID and no title"}

    matches = doi_index.get(doi, []) if doi else []
    # de-dup by drug dir (a drug can list a DOI in both pubmed_results and metadata)
    seen: dict[Path, dict] = {}
    for d, art in matches:
        seen.setdefault(d, art)

    if seen:
        dests = []
        for drug_dir, art in seen.items():
            art = dict(art)
            art.setdefault("doi", doi)
            if pmid:
                art.setdefault("pmid", pmid)
            dp = place_pdf(src_pdf, drug_dir, art, downloaded_at, move, dry_run)
            dests.append(f"{drug_dir.name}/papers/{dp.name}")
        if move and not dry_run:
            src_pdf.unlink()
        return {"pdf": src_pdf.name, "status": "matched", "doi": doi,
                "drugs": [d.name for d in seen], "dests": dests}

    # DOI not in any pubmed_results → drug-name fallback + manual category. When a PubMed
    # title match was found, its title+abstract are appended to the scan text so the
    # drug-name detection has the richer PubMed text to work from.
    scan_text = text
    if pm_article:
        scan_text = f"{text}\n{pm_article.get('title','')}\n{pm_article.get('abstract','')}"
    drug_dir, ranked = match_drug_by_name(scan_text, get_name_index(), min_hits)
    if drug_dir is None:
        top = ", ".join(f"{d.name[5:]}={n}" for d, n in ranked[:3]) or "none"
        return {"pdf": src_pdf.name, "status": "unresolved", "doi": doi,
                "detail": f"DOI not in any pubmed_results; name hits: {top}"}

    # Prefer the PubMed article record (title/authors/year/journal/abstract); else enrich
    # bibliographic metadata (Crossref, then GROBID). Filed as {FirstAuthor}_{Year}.
    article = dict(pm_article) if pm_article else enrich_metadata(
        doi, src_pdf, grobid_url=grobid_url, use_grobid=use_grobid)
    article.setdefault("doi", doi)
    if pmid:
        article.setdefault("pmid", pmid)
    if not article.get("title"):
        article["title"] = _guess_title(text)
    add_manual_query_entry(drug_dir, article, downloaded_at, dry_run)
    dp = place_pdf(src_pdf, drug_dir, article, downloaded_at, move, dry_run)
    if move and not dry_run:
        src_pdf.unlink()
    return {"pdf": src_pdf.name, "status": "manual", "doi": doi,
            "drugs": [drug_dir.name], "dests": [f"{drug_dir.name}/papers/{dp.name}"]}


def _guess_title(text: str) -> str:
    """Best-effort title: first substantial line of the PDF text."""
    for line in (text or "").splitlines():
        s = line.strip()
        if len(s) >= 20 and not s.lower().startswith(("doi", "http", "www")):
            return s[:300]
    return ""


def _extract_title(src_pdf: Path, text: str, grobid_url: str, use_grobid: bool) -> str:
    """Best title for a PubMed lookup: GROBID header title (clean) if available, else the
    first substantial line of the PDF text."""
    if use_grobid:
        g = _grobid_header(src_pdf, grobid_url) or {}
        if g.get("title") and len(g["title"].strip()) >= 15:
            return g["title"].strip()
    return _guess_title(text)


def _title_key(s: str) -> str:
    return re.sub(r"\s+", " ", re.sub(r"[^a-z0-9 ]", " ", (s or "").lower())).strip()


def _title_sim(a: str, b: str) -> float:
    """Title similarity robust to length differences (the extracted PDF title is often a
    truncated version of the fuller PubMed title). Substring → 1.0; else word-overlap
    relative to the shorter title, floored by the sequence ratio."""
    ka, kb = _title_key(a), _title_key(b)
    if not ka or not kb:
        return 0.0
    if ka in kb or kb in ka:
        return 1.0
    wa, wb = set(ka.split()), set(kb.split())
    overlap = len(wa & wb) / max(1, min(len(wa), len(wb)))
    return max(overlap, difflib.SequenceMatcher(None, ka, kb).ratio())


def pubmed_by_title(title: str, *, ncbi_key: str | None = None,
                    min_ratio: float = 0.85) -> dict | None:
    """Search PubMed for *title* and return the best-matching article (with pmid/doi/
    authors/year/abstract) — used to identify a manually-downloaded PDF that carries no
    DOI/PMID in its text. Confirmed only when the returned title closely matches
    (_title_sim ≥ *min_ratio*) so a loose query never mislabels the paper."""
    title = (title or "").strip()
    if len(title.split()) < 4:
        return None
    from pharmacolib.literature import fetch_pubmed
    fetch_pubmed.configure_ncbi(ncbi_key)
    for query in (f'"{title}"[Title]', title):     # exact-title first, then a broad search
        try:
            articles, _ = fetch_pubmed.query_pubmed(query, max_results=5)
        except Exception:
            continue
        best, best_r = None, 0.0
        for a in articles:
            r = _title_sim(title, a.get("title", ""))
            if r > best_r:
                best, best_r = a, r
        if best is not None and best_r >= min_ratio:
            return best
    return None


# ── Driver ────────────────────────────────────────────────────────────────────

def run(directory: str, *, move: bool = True, min_hits: int = 2,
        dry_run: bool = False, grobid_url: str = GROBID_DEFAULT_URL,
        use_grobid: bool = True, ncbi_key: str | None = None) -> dict:
    src_dir = Path(directory).expanduser()
    if not src_dir.is_dir():
        raise SystemExit(f"not a directory: {src_dir}")

    pdfs = sorted(p for p in src_dir.rglob("*.pdf") if p.is_file())
    print(f"{'DRY-RUN ' if dry_run else ''}Importing {len(pdfs)} PDF(s) from {src_dir}\n")

    # GROBID is only a fallback for not-in-pubmed papers when Crossref comes up short.
    grobid_ok = bool(use_grobid) and grobid_available(grobid_url)
    if use_grobid and not grobid_ok:
        print(f"  (GROBID not reachable at {grobid_url}; Crossref-only for manual PDFs)\n")

    print("Building DOI index from pubmed_results.yaml ...", flush=True)
    doi_index = build_doi_index()
    print(f"  {len(doi_index)} DOIs indexed\n", flush=True)

    # Drug-name index is expensive (reads every manifest); build it once, on demand.
    _name_index: list = []

    def get_name_index():
        if not _name_index:
            print("  (building drug-name index for unmatched PDF...)", flush=True)
            _name_index.extend(build_name_index())
        return _name_index

    counts: dict[str, int] = {}
    for pdf in pdfs:
        try:
            r = import_pdf(pdf, doi_index, get_name_index,
                           move=move, min_hits=min_hits, dry_run=dry_run,
                           grobid_url=grobid_url, use_grobid=grobid_ok, ncbi_key=ncbi_key)
        except Exception as exc:
            r = {"pdf": pdf.name, "status": "error", "detail": str(exc)}
        counts[r["status"]] = counts.get(r["status"], 0) + 1
        if r["status"] in ("matched", "manual"):
            tag = "manual→" if r["status"] == "manual" else ""
            print(f"  [{r['status']:9}] {r['pdf']:<45} {tag}{', '.join(r['dests'])}")
        else:
            print(f"  [{r['status']:9}] {r['pdf']:<45} {r.get('detail','')}")

    print("\nSummary: " + ", ".join(f"{k}={v}" for k, v in sorted(counts.items())))
    return counts


# ── Record name for a paper with no DOI/PMID (posters, conference abstracts) ────────────

_RECORD_NAME = re.compile(r"[A-Za-z][A-Za-z0-9_-]{1,59}")


def record_name(value: str) -> str:
    """A user-given record name ('Smith_2024', 'Smith'), cleaned to a safe paper stem, or ''."""
    value = re.sub(r"[^A-Za-z0-9_-]+", "_", (value or "").strip()).strip("_-")[:60]
    return value if _RECORD_NAME.fullmatch(value) else ""


_AUTHOR_YEAR_PROMPT = """From the start of a scientific paper, poster or conference abstract below,
give the FIRST author's surname and the publication (or meeting) year.
Answer with JSON only: {"surname": "...", "year": "YYYY"}. Use "" for a value the text does not state;
never guess a year that is not printed.

TEXT:
"""


def llm_author_year(text: str, *, backend: str | None, model: str | None = None,
                    ollama_url: str | None = None) -> tuple[str, str]:
    """(surname, year) of the first author, read by one short LLM call from the first 4,000
    characters; ('', '') when no backend is given, the call fails or the answer is not
    plausible (surname of letters, year 1900-2100 printed in the text)."""
    if not backend or not (text or "").strip():
        return "", ""
    import json
    import os
    try:
        from pharmacolib.pk.agent import DEFAULT_MODELS, make_backend
        llm = make_backend(backend, model or DEFAULT_MODELS.get(backend),
                           ollama_url or os.environ.get("OLLAMA_HOST", ""))
        answer = llm.complete("You extract bibliographic facts. Answer with JSON only.",
                              _AUTHOR_YEAR_PROMPT + text[:4000])
        m = re.search(r"\{.*\}", answer or "", re.S)
        data = json.loads(m.group(0)) if m else {}
    except Exception as exc:
        print(f"[import_manual] author/year recognition failed ({type(exc).__name__})")
        return "", ""
    surname = str(data.get("surname") or "").strip()
    year = str(data.get("year") or "").strip()
    if not re.fullmatch(r"[^\W\d_][\w'\- ]{0,40}", surname):
        surname = ""
    if not (re.fullmatch(r"(19|20|21)\d\d", year) and year in text[:8000]):
        year = ""
    return surname, year


# ── One PDF into a GIVEN drug (dashboard upload, orchestrate.sh --import-pdf) ───────────

def _drug_article(drug_dir: Path, doi: str, pmid: str) -> dict | None:
    """The drug's own pubmed_results.yaml record for this DOI/PMID, if it lists the paper."""
    res = _read_yaml(drug_dir / "papers" / "pubmed_results.yaml")
    for query in res.get("queries", []) or []:
        for art in query.get("articles", []) or []:
            if (doi and normalize_doi(art.get("doi", "")) == doi) or \
               (pmid and str(art.get("pmid", "")).strip() == pmid):
                return dict(art)
    return None


def _known_paper_in_text(drug_dir: Path, text: str) -> tuple[str, str] | None:
    """(doi, pmid) of the drug's own paper whose TITLE heads the PDF.

    The drug is given, so its listed papers are the candidates: a journal-page PDF that prints
    no DOI and whose first line is a running header (no PubMed title match) may still print its
    title on the first page. The whole title (6+ words) must appear as one phrase in the first
    2,500 characters — not anywhere in the text, where a review cites other papers' titles and
    a reference list prints them in full."""
    head = f" {_title_key(text[:2500])} "
    best = None
    for meta in sorted((drug_dir / "papers").glob("*_metadata.yaml")):
        m = _read_yaml(meta)
        title = _title_key(str(m.get("title") or ""))
        if len(title.split()) < 6 or not (m.get("doi") or m.get("pmid")):
            continue
        if f" {title} " in head and (best is None or len(title) > best[0]):
            best = (len(title), normalize_doi(m.get("doi") or ""), str(m.get("pmid") or "").strip())
    return (best[1], best[2]) if best else None


def _pubmed_by_pmid(pmid: str, ncbi_key: str | None = None) -> dict | None:
    from pharmacolib.literature import fetch_pubmed
    fetch_pubmed.configure_ncbi(ncbi_key)
    try:
        hits = fetch_pubmed.efetch([pmid])
    except Exception:
        return None
    return hits[0] if hits else None


def _upload_stem(name: str) -> str:
    stem = re.sub(r"[^A-Za-z0-9_-]+", "_", Path(name).stem).strip("_")[:60]
    return stem or "manual"


def _unidentified_stem(text: str, record: str, llm: dict | None) -> tuple[str, dict]:
    """Stem for a paper with no DOI/PMID: the user's record name, else {Surname}_{Year} read
    by the LLM (stamped bibliography_source: llm), else ''. Returns (stem, metadata to add)."""
    name = record_name(record)
    if name:
        return name, {}
    surname, year = llm_author_year(text, **(llm or {"backend": None}))
    if surname:
        stem = _stem(surname, year) if year else record_name(surname)
        print(f"[import_manual] no DOI/PMID; LLM read first author {surname!r}, "
              f"year {year or '?'} -> {stem}")
        return stem, {"authors": surname, **({"year": year} if year else {}),
                      "bibliography_source": "llm"}
    return "", {}


def import_into_drug(src_pdf: Path, drug_dir: Path, *, grobid_url: str = GROBID_DEFAULT_URL,
                     use_grobid: bool = True, ncbi_key: str | None = None,
                     upload_name: str | None = None, identifier: str = "",
                     record: str = "", llm: dict | None = None) -> dict:
    """Import one PDF into the drug the caller names — no routing by DOI or drug name.

    The paper is identified by *identifier* (a DOI or PMID the uploader gave), else as in
    import_pdf (DOI/PMID in the text, else a PubMed title match), else by a title of the
    drug's own papers printed in the text; it is filed in drug_dir/papers:
      * a paper the drug already has a record for keeps its stem and metadata; the PDF is put
        in (replacing an older copy), `pdf_source: manual` and `downloaded_at` are set and the
        failed-download marks are cleared;
      * a new paper gets a {FirstAuthor}_{Year} slot, a manual metadata record (PubMed record,
        else Crossref, else the GROBID header) and, when the drug's PubMed lists do not
        already hold it, an entry in the `type: manual` query block.
    The source file is copied, never moved. Returns {stem, status, doi, pmid, pdf}; status is
    'existing' or 'new'."""
    src_pdf = Path(src_pdf)
    pdir = drug_dir / "papers"
    pdir.mkdir(parents=True, exist_ok=True)
    downloaded_at = _iso_mtime(src_pdf)
    text = extract_text(src_pdf)
    identifier = (identifier or "").strip()
    if re.fullmatch(r"\d{4,9}", identifier):
        doi, pmid = "", identifier
    elif identifier:
        doi, pmid = normalize_doi(identifier), ""
    else:
        doi, pmid = find_doi(text), find_pmid(text)
    pm_article = None
    if pmid and not doi and not _find_existing_article(pdir, pmid, ""):
        pm_article = _pubmed_by_pmid(pmid, ncbi_key)
        if pm_article:
            doi = normalize_doi(pm_article.get("doi", ""))
    if not doi and not pmid:
        known = _known_paper_in_text(drug_dir, text)
        if known:
            doi, pmid = known
    if not doi and not pmid:
        pm_article = pubmed_by_title(_extract_title(src_pdf, text, grobid_url, use_grobid),
                                     ncbi_key=ncbi_key)
        if pm_article:
            doi = normalize_doi(pm_article.get("doi", ""))
            pmid = str(pm_article.get("pmid", "")).strip()

    existing = _find_existing_article(pdir, pmid, doi)
    if existing:
        meta_path, _ = existing
        stem = meta_path.stem[:-len("_metadata")]
        pdf_path = pdir / f"{stem}.pdf"
        shutil.copyfile(src_pdf, pdf_path)
        meta = _read_yaml(meta_path)
        for key in ("failed_sources", "failed_checked_at", "skipped_by_triage", "pdf_url"):
            meta.pop(key, None)
        meta.update(pdf_source="manual", downloaded_at=downloaded_at)
        with open(meta_path, "w", encoding="utf-8") as f:
            yaml.dump(meta, f, allow_unicode=True, sort_keys=False, default_flow_style=False)
        return {"stem": stem, "status": "existing", "doi": doi, "pmid": pmid,
                "pdf": str(pdf_path)}

    listed = _drug_article(drug_dir, doi, pmid)
    article = listed or (dict(pm_article) if pm_article else enrich_metadata(
        doi, src_pdf, grobid_url=grobid_url, use_grobid=use_grobid))
    if doi:
        article.setdefault("doi", doi)
    if pmid:
        article.setdefault("pmid", pmid)
    if not article.get("title"):
        article["title"] = _guess_title(text)
    stem = _pdf_stem(article, normalize_doi(article.get("doi", "")),
                     str(article.get("pmid", "")).strip())
    if stem == "manual":
        stem, guessed = _unidentified_stem(text, record, llm)
        if guessed:
            article.update(guessed)
        if not stem:
            stem = _upload_stem(upload_name or src_pdf.name)
    pdf_path, meta_path = _assign_slot(pdir, stem, str(article.get("pmid", "")).strip(),
                                       normalize_doi(article.get("doi", "")))
    if not listed:
        add_manual_query_entry(drug_dir, article, downloaded_at, dry_run=False)
    shutil.copyfile(src_pdf, pdf_path)
    write_manual_metadata(meta_path, article, downloaded_at)
    return {"stem": pdf_path.stem, "status": "new", "doi": doi, "pmid": pmid,
            "pdf": str(pdf_path)}


# ── A link or pasted text into a GIVEN drug (dashboard paper scan) ──────────────────────

_PUBMED_URL_RE = re.compile(r"pubmed\.ncbi\.nlm\.nih\.gov/(\d{4,9})", re.IGNORECASE)
_META_DOI_RE = re.compile(r'<meta[^>]+name=["\'](?:citation_doi|dc\.identifier|prism\.doi)["\'][^>]+'
                          r'content=["\'](?:doi:)?(10\.[^"\']+)["\']', re.IGNORECASE)
_META_PDF_RE = re.compile(r'<meta[^>]+name=["\']citation_pdf_url["\'][^>]+content=["\']([^"\']+)["\']',
                          re.IGNORECASE)


def parse_identifier(value: str) -> tuple[str, str]:
    """(doi, pmid) named by *value*: a bare PMID, a PubMed URL, a DOI or a doi.org URL."""
    value = (value or "").strip()
    if re.fullmatch(r"\d{4,9}", value):
        return "", value
    m = _PUBMED_URL_RE.search(value)
    if m:
        return "", m.group(1)
    m = _DOI_RE.search(value)
    if m:
        return normalize_doi(m.group(0).rstrip(".,;)")), ""
    return "", ""


def _pubmed_by_doi(doi: str, ncbi_key: str | None = None) -> dict | None:
    from pharmacolib.literature import fetch_pubmed
    fetch_pubmed.configure_ncbi(ncbi_key)
    try:
        ids, _ = fetch_pubmed.esearch(f"{doi}[doi]", 2)
        hits = fetch_pubmed.efetch(ids[:1]) if len(ids) == 1 else []
    except Exception:
        return None
    return hits[0] if hits else None


def resolve_article(drug_dir: Path, doi: str, pmid: str, *, ncbi_key: str | None = None) -> dict:
    """The bibliographic record for a DOI/PMID: the drug's own listing, else PubMed, else
    Crossref. Always carries the identifiers it was asked for."""
    art = _drug_article(drug_dir, doi, pmid)
    if not art and pmid:
        art = _pubmed_by_pmid(pmid, ncbi_key)
    if not art and doi:
        art = _pubmed_by_doi(doi, ncbi_key) or fetch_crossref(doi)
    art = dict(art or {})
    if doi:
        art.setdefault("doi", doi)
    if pmid:
        art.setdefault("pmid", pmid)
    return art


def _register(drug_dir: Path, article: dict, downloaded_at: str) -> None:
    """List *article* in the drug's PubMed results (`type: manual`) unless already listed."""
    if not _drug_article(drug_dir, normalize_doi(article.get("doi", "")),
                         str(article.get("pmid", "")).strip()):
        add_manual_query_entry(drug_dir, article, downloaded_at, dry_run=False)


def import_link(link: str, drug_dir: Path, *, grobid_url: str = GROBID_DEFAULT_URL,
                use_grobid: bool = True, ncbi_key: str | None = None,
                identifier: str = "") -> dict:
    """Import the paper a link names into the given drug.

    *link* is a DOI, PMID, doi.org / PubMed URL, a direct PDF URL or an article landing page.
      * A URL that serves a PDF (directly, or a landing page's citation_pdf_url) is imported as
        an uploaded PDF (import_into_drug), identified by *identifier* or the DOI the page or URL
        names.
      * Otherwise the DOI/PMID is resolved (the drug's own listing, PubMed, Crossref), listed in
        the drug's PubMed results, and the normal downloader tries every open source for the
        full text (literature.download.process_article). Without a PDF the paper keeps its
        abstract as a metadata record: the scholar reads it as abstract-only.
    Returns {stem, status, doi, pmid, pdf, has_full_text}."""
    from pharmacolib.literature import download as dl
    link = (link or "").strip()
    doi, pmid = parse_identifier(identifier) if identifier else ("", "")
    if not (doi or pmid):
        doi, pmid = parse_identifier(link)
    if link.lower().startswith(("http://", "https://")) and not _PUBMED_URL_RE.search(link) \
            and "doi.org/" not in link.lower():
        pdf = dl._pdf_from_url(link)
        if pdf is None:
            resp = dl._get(link)
            html = resp.text if resp is not None and resp.ok else ""
            m = _META_DOI_RE.search(html)
            if m and not (doi or pmid):
                doi = normalize_doi(m.group(1))
            m = _META_PDF_RE.search(html)
            if m:
                from urllib.parse import urljoin
                pdf = dl._pdf_from_url(urljoin(link, m.group(1)))
        if pdf is not None:
            import tempfile
            with tempfile.TemporaryDirectory() as tmp:
                name = re.sub(r"[^A-Za-z0-9._-]+", "_", link.rstrip("/").rsplit("/", 1)[-1]) or "link"
                src = Path(tmp) / (name if name.lower().endswith(".pdf") else f"{name}.pdf")
                src.write_bytes(pdf)
                r = import_into_drug(src, drug_dir, grobid_url=grobid_url, use_grobid=use_grobid,
                                     ncbi_key=ncbi_key, upload_name=src.name,
                                     identifier=pmid or doi)
            return {**r, "has_full_text": True}
    if not (doi or pmid):
        raise ValueError(f"no DOI or PMID found in {link!r}, and it serves no PDF")
    article = resolve_article(drug_dir, doi, pmid, ncbi_key=ncbi_key)
    downloaded_at = datetime.now(timezone.utc).isoformat()
    _register(drug_dir, article, downloaded_at)
    pdir = drug_dir / "papers"
    pdir.mkdir(parents=True, exist_ok=True)
    outcome = dl.process_article(article, pdir, force=True)
    found = _find_existing_article(pdir, str(article.get("pmid", "")).strip(),
                                   normalize_doi(article.get("doi", "")))
    if not found:
        raise ValueError(f"{doi or pmid}: no full text and no abstract could be retrieved "
                         f"(download outcome {outcome})")
    meta_path, pdf_path = found
    stem = meta_path.stem[:-len("_metadata")]
    return {"stem": stem, "status": outcome, "doi": normalize_doi(article.get("doi", "")),
            "pmid": str(article.get("pmid", "")).strip(), "pdf": str(pdf_path or ""),
            "has_full_text": pdf_path is not None}


def import_text(text_file: Path, drug_dir: Path, *, kind: str = "fulltext",
                identifier: str = "", name: str = "", ncbi_key: str | None = None,
                record: str = "", llm: dict | None = None) -> dict:
    """Import pasted paper text into the given drug.

    *kind* 'abstract': the text becomes the paper's metadata abstract, so the scholar reads it
    as abstract-only (records stamped provenance.source: abstract-only). 'fulltext': it is
    written to papers/{stem}_abstract.txt, which the pipeline reads as the paper's plain text
    (no tables or figures). A DOI/PMID in *identifier* (or the text) names the paper and keeps
    its stem; otherwise the stem is *name* or 'pasted_<UTC time>'."""
    if kind not in {"abstract", "fulltext"}:
        raise ValueError("kind must be 'abstract' or 'fulltext'")
    text = Path(text_file).read_text(encoding="utf-8", errors="replace").strip()
    if len(text) < 200:
        raise ValueError("the pasted text is shorter than 200 characters")
    pdir = drug_dir / "papers"
    pdir.mkdir(parents=True, exist_ok=True)
    doi, pmid = parse_identifier(identifier) if identifier else (find_doi(text[:3000]), find_pmid(text[:3000]))
    now_iso = datetime.now(timezone.utc).isoformat()
    existing = _find_existing_article(pdir, pmid, doi) if (doi or pmid) else None
    if existing:
        meta_path, pdf_path = existing
        stem = meta_path.stem[:-len("_metadata")]
        meta = _read_yaml(meta_path)
        status = "existing"
    else:
        article = resolve_article(drug_dir, doi, pmid, ncbi_key=ncbi_key) if (doi or pmid) else {}
        if not article.get("title"):
            article["title"] = _guess_title(text)
        stem = _pdf_stem(article, normalize_doi(article.get("doi", "")),
                         str(article.get("pmid", "")).strip())
        if stem == "manual":
            stem, guessed = _unidentified_stem(text, record, llm)
            if guessed:
                article.update(guessed)
            if not stem:
                stem = _upload_stem(name) if name else "pasted_" + now_iso[:16].replace(
                    "-", "").replace(":", "").replace("T", "_")
        pdf_path, meta_path = _assign_slot(pdir, stem, str(article.get("pmid", "")).strip(),
                                           normalize_doi(article.get("doi", "")))
        stem = meta_path.stem[:-len("_metadata")]
        if doi or pmid:
            _register(drug_dir, article, now_iso)
        write_manual_metadata(meta_path, article, now_iso)
        meta = _read_yaml(meta_path)
        pdf_path = None
        status = "new"
    meta["pdf_source"] = meta.get("pdf_source") if pdf_path else "pasted"
    meta["pasted_at"] = now_iso
    if kind == "abstract":
        meta["abstract"] = text
    else:
        (pdir / f"{stem}_abstract.txt").write_text(text + "\n", encoding="utf-8")
    with open(meta_path, "w", encoding="utf-8") as f:
        yaml.dump(meta, f, allow_unicode=True, sort_keys=False, default_flow_style=False)
    return {"stem": stem, "status": status, "doi": doi, "pmid": pmid,
            "pdf": str(pdf_path or ""), "has_full_text": kind == "fulltext" or bool(pdf_path)}


def main() -> None:
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--dir", help="Directory of manually-downloaded PDFs")
    ap.add_argument("--pdf", help="ONE PDF to import into the drug given by --drug (no routing); "
                                  "the last output line is STEM=<stem>")
    ap.add_argument("--drug", help="With --pdf: the drug the paper belongs to")
    ap.add_argument("--link", help="With --drug: a DOI, PMID, PubMed/doi.org URL, PDF URL or "
                                   "article page; the full text is downloaded where an open "
                                   "source has it, else the abstract is kept")
    ap.add_argument("--text-file", help="With --drug: a file of pasted paper text")
    ap.add_argument("--text-kind", choices=("abstract", "fulltext"), default="fulltext",
                    help="With --text-file: what the pasted text is (default fulltext)")
    ap.add_argument("--id", default="", help="With --pdf: the paper's DOI or PMID, when the PDF "
                                             "text does not print it")
    ap.add_argument("--record-name", default="", help="With --pdf/--text-file: the paper's record "
                    "name (stem, e.g. Smith_2024) when it has no DOI/PMID")
    ap.add_argument("--backend", default="", help="LLM backend that reads first author and year "
                    "of a paper with no DOI/PMID (einfracz, ollama …); none = no LLM")
    ap.add_argument("--model", default="", help="With --backend: the model")
    ap.add_argument("--ollama-url", default="", help="With --backend ollama: the host")
    ap.add_argument("--name", default="", help="With --pdf: original file name; the stem when "
                                               "the paper cannot be identified")
    ap.add_argument("--copy", action="store_true",
                    help="Copy PDFs into the KB instead of moving (source kept)")
    ap.add_argument("--min-name-hits", type=int, default=2,
                    help="Min whole-word drug-name mentions to route a non-pubmed PDF (default 2)")
    ap.add_argument("--grobid-url", default=GROBID_DEFAULT_URL,
                    help=f"GROBID base URL (default: {GROBID_DEFAULT_URL})")
    ap.add_argument("--no-grobid", action="store_true",
                    help="Skip the GROBID fallback; use Crossref only for manual PDFs")
    ap.add_argument("--ncbi-key", default=None,
                    help="NCBI eUtils API key (raises the PubMed rate limit for the "
                         "title-based lookup of PDFs without a DOI/PMID)")
    ap.add_argument("--dry-run", action="store_true",
                    help="Report what would happen; write nothing")
    args = ap.parse_args()
    llm = {"backend": args.backend or None, "model": args.model or None,
           "ollama_url": args.ollama_url or None}
    if args.link or args.text_file:
        drug_dir = paths.find_drug_dir(args.drug) if args.drug else None
        if not drug_dir or not drug_dir.is_dir():
            ap.error("--link/--text-file need --drug naming an existing drug")
        try:
            if args.link:
                r = import_link(args.link, drug_dir, grobid_url=args.grobid_url,
                                use_grobid=not args.no_grobid, ncbi_key=args.ncbi_key,
                                identifier=args.id)
            else:
                r = import_text(Path(args.text_file), drug_dir, kind=args.text_kind,
                                identifier=args.id, name=args.name, ncbi_key=args.ncbi_key,
                                record=args.record_name, llm=llm)
        except ValueError as exc:
            print(f"[import_manual] {drug_dir.name}: {exc}")
            raise SystemExit(1)
        print(f"[import_manual] {drug_dir.name}: {r['status']} paper {r['stem']} "
              f"(doi={r['doi'] or '-'} pmid={r['pmid'] or '-'}; "
              f"{'full text' if r['has_full_text'] else 'abstract only'})")
        print(f"STEM={r['stem']}")
        return
    if args.pdf:
        if not args.drug:
            ap.error("--pdf needs --drug")
        drug_dir = paths.find_drug_dir(args.drug)
        if not drug_dir or not drug_dir.is_dir():
            ap.error(f"no drug directory for {args.drug!r}")
        src = Path(args.pdf)
        if not src.is_file() or src.read_bytes()[:5] != b"%PDF-":
            ap.error(f"{args.pdf} is not a PDF file")
        r = import_into_drug(src, drug_dir, grobid_url=args.grobid_url,
                             use_grobid=not args.no_grobid, ncbi_key=args.ncbi_key,
                             upload_name=args.name or None, identifier=args.id,
                             record=args.record_name, llm=llm)
        if not (r["doi"] or r["pmid"]):
            print(f"[import_manual] WARNING: no DOI/PMID found — filed as {r['stem']} without "
                  "bibliographic metadata; pass --id DOI|PMID to identify it")
        print(f"[import_manual] {drug_dir.name}: {r['status']} paper {r['stem']} "
              f"(doi={r['doi'] or '-'} pmid={r['pmid'] or '-'}) -> {r['pdf']}")
        print(f"STEM={r['stem']}")
        return
    if not args.dir:
        ap.error("--dir or --pdf is required")
    run(args.dir, move=not args.copy, min_hits=args.min_name_hits, dry_run=args.dry_run,
        grobid_url=args.grobid_url, use_grobid=not args.no_grobid, ncbi_key=args.ncbi_key)


if __name__ == "__main__":
    main()
