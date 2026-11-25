#!/usr/bin/env python3
"""
import_pdfs.py — Reconcile loose PDFs in a drug's papers/ directory with
pubmed_results.yaml.

For each drug's papers/ directory this script:

  1. Reads papers/pubmed_results.yaml (treated as empty if missing) and builds the
     set of article "stems" ({first_author}_{year}) already represented there.
  2. Scans the directory for PDFs that are NOT yet linked in the YAML — i.e. PDFs
     dropped in manually that have no matching article and no _metadata.yaml sidecar.
  3. For every such orphan *main* PDF it:
       a. reads the PDF — preferably via GROBID (processHeaderDocument), falling back
          to pdfplumber — to recover title, authors, year and DOI;
       b. renames it to {first_author}_{year}.pdf (a numeric _N suffix avoids
          collisions, mirroring download.py's slot logic). A file that already follows
          the {Author}_{year}[_N] convention is kept as-is (not renamed);
       c. renames any associated supplementary PDFs to
          {first_author}_{year}_supplementary_{number}.pdf (already-conventional
          supplementary names are kept);
       d. appends an article record (type "imported_pdf") to pubmed_results.yaml and
          writes the usual {stem}_metadata.yaml sidecar.

Supplementary PDFs are recognised by filename keywords (supplement, suppl, si,
appendix, supporting, additional, mmc, …) and associated with the main orphan PDF
whose original filename they share as a prefix; when only one main orphan exists in
the directory, unmatched supplementary files are attached to it.

Usage:
  python -m pharmacolib.literature.import_pdfs [--source all|pgx|atc|combinations|toxins]
                                                        [--drug NAME] [--toxin NAME] [--limit N]
                                                        [--grobid-url URL]
                                                        [--no-grobid] [--dry-run]
"""

import argparse
import re
from datetime import datetime, timezone
from pathlib import Path
from xml.etree import ElementTree as ET

import requests
import yaml


from pharmacolib import paths
from pharmacolib.extract.pdf import (
    GROBID_DEFAULT_URL,
    grobid_available,
    pdfplumber_text,
)
from pharmacolib.literature.download import (
    _assign_slot,
    _stem,
    _write_metadata,
)

_TEI_NS = {"tei": "http://www.tei-c.org/ns/1.0"}

# Filename markers that identify a supplementary / supporting-information PDF.
# Strong markers may appear anywhere in the stem; weak markers (bare "si" / "sN")
# only count at the very end of the stem, so ScienceDirect prefixes like
# "1-s2.0-..." on a main article are not mistaken for supplementary files.
_SUPP_STRONG_RE = re.compile(
    r"(supp?l?(?:ement(?:ary|al)?)?|supporting|additional[\s_-]*file|appendix|annex|"
    r"mmc\d*)",
    re.IGNORECASE,
)
_SUPP_WEAK_RE = re.compile(r"[\s_-](si|s\d+)$", re.IGNORECASE)

# A PDF that already follows the target convention {Author}_{YYYY}[_N].pdf
# (e.g. Dede_2017.pdf, Dede_2017_2.pdf) — such files are kept, not renamed.
_CONV_MAIN_RE = re.compile(r"^[A-Za-z][\w-]*_(?:19|20)\d{2}(?:_\d+)?$")


# ── GROBID / pdfplumber header extraction ─────────────────────────────────────

def _grobid_header(pdf_path: Path, grobid_url: str) -> dict | None:
    """Call GROBID processHeaderDocument and parse TEI into a metadata dict.

    Returns None on any failure (caller falls back to pdfplumber).
    """
    try:
        with open(pdf_path, "rb") as f:
            resp = requests.post(
                f"{grobid_url}/api/processHeaderDocument",
                files={"input": (pdf_path.name, f, "application/pdf")},
                data={"consolidateHeader": "0"},
                timeout=120,
            )
        resp.raise_for_status()
        root = ET.fromstring(resp.text)
    except Exception as e:
        print(f"      grobid header failed for {pdf_path.name} ({e})")
        return None

    analytic = root.find(".//tei:sourceDesc//tei:analytic", _TEI_NS)
    scope = analytic if analytic is not None else root

    title_el = scope.find(".//tei:title", _TEI_NS)
    title = "".join(title_el.itertext()).strip() if title_el is not None else ""

    authors = []
    for pers in scope.findall(".//tei:author//tei:persName", _TEI_NS):
        surname = pers.findtext("tei:surname", default="", namespaces=_TEI_NS).strip()
        initials = "".join(
            (fn.text or "")[:1]
            for fn in pers.findall("tei:forename", _TEI_NS)
            if (fn.text or "").strip()
        )
        if surname:
            authors.append(f"{surname} {initials}".strip())

    year = ""
    for date in root.findall(".//tei:date", _TEI_NS):
        raw = (date.get("when") or date.text or "")
        m = re.search(r"(19|20)\d{2}", raw)
        if m:
            year = m.group(0)
            break

    doi = ""
    for idno in root.findall(".//tei:idno", _TEI_NS):
        if (idno.get("type") or "").lower() == "doi" and (idno.text or "").strip():
            doi = idno.text.strip()
            break

    abstract_el = root.find(".//tei:profileDesc/tei:abstract", _TEI_NS)
    abstract = " ".join(
        "".join(p.itertext()).strip()
        for p in (abstract_el.iter() if abstract_el is not None else [])
        if p.tag.endswith("}p")
    ).strip()

    return {
        "title": title,
        "authors": "; ".join(authors),
        "year": year,
        "doi": doi,
        "abstract": abstract,
        "extraction_source": "grobid",
    }


def _pdfplumber_header(pdf_path: Path) -> dict:
    """Best-effort metadata from raw PDF text when GROBID is unavailable."""
    text = pdfplumber_text(pdf_path) or ""
    head = text[:3000]
    lines = [ln.strip() for ln in head.splitlines() if ln.strip()]
    title = next((ln for ln in lines if len(ln) > 20), "")
    m = re.search(r"(19|20)\d{2}", head)
    year = m.group(0) if m else ""
    m = re.search(r"10\.\d{4,9}/[^\s\"'<>]+", head)
    doi = m.group(0).rstrip(".") if m else ""
    return {
        "title": title,
        "authors": "",
        "year": year,
        "doi": doi,
        "abstract": "",
        "extraction_source": "pdfplumber",
    }


def extract_header(pdf_path: Path, grobid_url: str, use_grobid: bool) -> dict:
    """Recover bibliographic metadata for one PDF (GROBID preferred).

    GROBID frequently leaves the publication date (and sometimes the DOI) empty in
    the header TEI; those gaps are backfilled from the raw PDF text.
    """
    if use_grobid:
        meta = _grobid_header(pdf_path, grobid_url)
        if meta and (meta["authors"] or meta["title"]):
            if not meta.get("year") or not meta.get("doi"):
                fb = _pdfplumber_header(pdf_path)
                meta["year"] = meta.get("year") or fb["year"]
                meta["doi"] = meta.get("doi") or fb["doi"]
            return meta
    return _pdfplumber_header(pdf_path)


# ── pubmed_results.yaml helpers ───────────────────────────────────────────────

def _load_results(papers_dir: Path) -> dict:
    f = papers_dir / "pubmed_results.yaml"
    if f.exists():
        try:
            return yaml.safe_load(f.read_text(encoding="utf-8")) or {}
        except Exception as e:
            print(f"  WARN: could not parse {f.name} ({e}); treating as empty")
    return {}


def _known_stems(results: dict) -> set[str]:
    """All {first_author}_{year} stems already represented in pubmed_results.yaml."""
    stems: set[str] = set()
    for q in results.get("queries", []) or []:
        for art in q.get("articles", []) or []:
            stems.add(_stem(art.get("authors", ""), art.get("year", "")))
            pf = art.get("pdf_file")
            if pf:
                stems.add(Path(pf).stem)
    return stems


def _linked_pdf_names(results: dict) -> set[str]:
    """Every PDF filename already linked (main + supplementary) in pubmed_results.yaml."""
    names: set[str] = set()
    for q in results.get("queries", []) or []:
        for art in q.get("articles", []) or []:
            if art.get("pdf_file"):
                names.add(art["pdf_file"])
            for s in art.get("supplementary_files", []) or []:
                names.add(s)
    return names


def _drug_name(drug_dir: Path, results: dict) -> str:
    if results.get("drug"):
        return results["drug"]
    mf = drug_dir / "manifest.yaml"
    if mf.exists():
        try:
            m = yaml.safe_load(mf.read_text(encoding="utf-8")) or {}
            if m.get("generic_name") or m.get("common_name"):
                return m.get("generic_name") or m.get("common_name")
        except Exception:
            pass
    return drug_dir.name.removeprefix("drug_").removeprefix("toxin_").replace("_", " ")


def _append_article(results: dict, article: dict, drug_name: str) -> dict:
    """Append an article to the 'imported_pdf' query group (created if absent)."""
    results.setdefault("drug", drug_name)
    queries = results.setdefault("queries", [])
    group = next((q for q in queries if q.get("type") == "imported_pdf"), None)
    if group is None:
        group = {"type": "imported_pdf",
                 "query": "local PDF import (no PubMed query)",
                 "articles": []}
        queries.append(group)
    group.setdefault("articles", []).append(article)
    group["returned"] = len(group["articles"])
    return results


def _write_results(papers_dir: Path, results: dict) -> None:
    results["reconciled_at"] = datetime.now(timezone.utc).isoformat()
    with open(papers_dir / "pubmed_results.yaml", "w", encoding="utf-8") as f:
        yaml.dump(results, f, allow_unicode=True, sort_keys=False,
                  default_flow_style=False)


# ── PDF classification ────────────────────────────────────────────────────────

def _is_supplementary(name: str) -> bool:
    stem = Path(name).stem
    return bool(_SUPP_STRONG_RE.search(stem) or _SUPP_WEAK_RE.search(stem))


def _orphan_pdfs(papers_dir: Path, known: set[str], linked_names: set[str]) -> list[Path]:
    """PDFs not yet linked: not already recorded as a main/supplementary file in
    pubmed_results.yaml and without a metadata sidecar.

    Files already named with our '_supplementary_N' convention are still considered
    orphans here (so a pre-named supplementary gets grouped with its main and linked);
    idempotency is provided by the *linked_names* check above, which excludes anything
    already recorded in an article's pdf_file / supplementary_files.
    """
    out = []
    for pdf in sorted(papers_dir.glob("*.pdf")):
        stem = pdf.stem
        if pdf.name in linked_names:
            continue
        if stem in known:
            continue
        if (papers_dir / f"{stem}_metadata.yaml").exists():
            continue
        out.append(pdf)
    return out


def _common_prefix_len(a: str, b: str) -> int:
    n = 0
    for ca, cb in zip(a.lower(), b.lower()):
        if ca != cb:
            break
        n += 1
    return n


def _group_orphans(orphans: list[Path]) -> list[tuple[Path, list[Path]]]:
    """Split orphan PDFs into (main, [supplementary...]) groups.

    A supplementary file is attached to the main PDF with which it shares the longest
    filename prefix (publisher exports typically share a common stem, e.g.
    '1-s2.0-...-main' / '1-s2.0-...-mmc1'); if exactly one main exists, all loose
    supplementary files attach to it.
    """
    mains = [p for p in orphans if not _is_supplementary(p.name)]
    supps = [p for p in orphans if _is_supplementary(p.name)]

    groups: list[tuple[Path, list[Path]]] = [(m, []) for m in mains]
    leftover: list[Path] = []
    for s in supps:
        best, best_len = None, 0
        for m, bucket in groups:
            pl = _common_prefix_len(m.stem, s.stem)
            if pl > best_len:
                best, best_len = bucket, pl
        if best is not None and (best_len >= 6 or len(groups) == 1):
            best.append(s)
        else:
            leftover.append(s)

    if leftover and len(groups) == 1:
        groups[0][1].extend(leftover)
    elif leftover:
        # No unambiguous main → expose each leftover as its own main group.
        for s in leftover:
            groups.append((s, []))
    return groups


# ── Per-drug processing ───────────────────────────────────────────────────────

def reconcile_drug(drug_dir: Path, grobid_url: str, use_grobid: bool,
                   dry_run: bool) -> int:
    papers_dir = drug_dir / "papers"
    if not papers_dir.is_dir():
        return 0

    results = _load_results(papers_dir)
    known = _known_stems(results)
    orphans = _orphan_pdfs(papers_dir, known, _linked_pdf_names(results))
    if not orphans:
        return 0

    drug_name = _drug_name(drug_dir, results)
    groups = _group_orphans(orphans)
    print(f"[{drug_dir.name}] {len(orphans)} orphan PDF(s) → {len(groups)} group(s)")

    imported = 0
    for main_pdf, supp_pdfs in groups:
        meta = extract_header(main_pdf, grobid_url, use_grobid)
        stem = _stem(meta.get("authors", ""), meta.get("year", ""))
        pmid = ""
        doi = (meta.get("doi") or "").strip()

        if dry_run:
            keep = bool(_CONV_MAIN_RE.match(main_pdf.stem))
            target = main_pdf.name if keep else f"{stem}.pdf"
            verb = "would keep" if keep else "would rename"
            supp_note = f" (+{len(supp_pdfs)} supp)" if supp_pdfs else ""
            print(f"    {verb} {main_pdf.name} → {target}{supp_note} "
                  f"[{meta['extraction_source']}]")
            imported += 1
            continue

        # Keep the file's name if it already follows the {Author}_{year}[_N] convention;
        # otherwise assign a free slot and rename it.
        if _CONV_MAIN_RE.match(main_pdf.stem):
            pdf_path = main_pdf
            final_stem = main_pdf.stem
            meta_path = papers_dir / f"{final_stem}_metadata.yaml"
        else:
            pdf_path, meta_path = _assign_slot(papers_dir, stem, pmid, doi)
            main_pdf.rename(pdf_path)
            final_stem = pdf_path.stem

        # Supplementary files: keep those already named {final_stem}_supplementary_N;
        # rename the rest into the next free supplementary index.
        conv_supp_re = re.compile(rf"^{re.escape(final_stem)}_supplementary_(\d+)$")
        used = {int(m.group(1)) for sp in supp_pdfs
                if (m := conv_supp_re.match(sp.stem))}
        supp_names = []
        next_idx = 1
        for sp in sorted(supp_pdfs):
            if conv_supp_re.match(sp.stem):
                supp_names.append(sp.name)
                continue
            while next_idx in used:
                next_idx += 1
            used.add(next_idx)
            target = papers_dir / f"{final_stem}_supplementary_{next_idx}.pdf"
            sp.rename(target)
            supp_names.append(target.name)

        article = {
            "pmid": pmid,
            "title": meta.get("title", ""),
            "authors": meta.get("authors", ""),
            "journal": "",
            "year": str(meta.get("year") or ""),
            "doi": doi,
            "url": f"https://doi.org/{doi}" if doi else "",
            "abstract": meta.get("abstract", ""),
            "pdf_file": pdf_path.name,
            "pdf_source": "local_pdf",
            "extraction_source": meta.get("extraction_source", ""),
        }
        if supp_names:
            article["supplementary_files"] = supp_names
        article = {k: v for k, v in article.items() if v not in ("", [], None)}

        _append_article(results, article, drug_name)
        _write_metadata(meta_path, {**article, "pmid": pmid}, "local_pdf", "", force=False)
        supp_note = f" (+{len(supp_names)} supp)" if supp_names else ""
        print(f"    imported {pdf_path.name}{supp_note} [{meta['extraction_source']}]")
        imported += 1

    if not dry_run and imported:
        _write_results(papers_dir, results)
    return imported


def main() -> None:
    ap = argparse.ArgumentParser(description="Link loose PDFs into pubmed_results.yaml.")
    ap.add_argument("--source", default="all",
                    choices=["all", "dbs", "dph", "ddd", "dse", "pgx", "atc", "combinations", "toxins"],
                    help="Drug/toxin set to scan (default: all).")
    ap.add_argument("--drug", help="Process only drug_{NAME}.")
    ap.add_argument("--toxin", help="Process only toxin_{NAME}.")
    ap.add_argument("--limit", type=int, help="Stop after N drugs with orphans.")
    ap.add_argument("--grobid-url", default=GROBID_DEFAULT_URL,
                    help=f"GROBID base URL (default: {GROBID_DEFAULT_URL}).")
    ap.add_argument("--no-grobid", action="store_true",
                    help="Skip GROBID; use pdfplumber only.")
    ap.add_argument("--dry-run", action="store_true",
                    help="Preview without renaming files or editing YAML.")
    args = ap.parse_args()

    use_grobid = not args.no_grobid and grobid_available(args.grobid_url)
    if not args.no_grobid and not use_grobid:
        print(f"WARN: GROBID not reachable at {args.grobid_url}; using pdfplumber fallback.")

    drug_dirs = paths.resolve_source_dirs(args.source, args.drug, args.toxin)
    total = drugs_with = 0
    for d in drug_dirs:
        n = reconcile_drug(d, args.grobid_url, use_grobid, args.dry_run)
        if n:
            drugs_with += 1
            total += n
            if args.limit and drugs_with >= args.limit:
                break

    verb = "would import" if args.dry_run else "imported"
    print(f"\nDone — {verb} {total} PDF group(s) across {drugs_with} drug(s).")


if __name__ == "__main__":
    main()
