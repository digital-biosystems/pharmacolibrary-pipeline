#!/usr/bin/env python3
"""
PDF extraction script using:
  1. GROBID (local service) — full-text extraction saved as {paper}_extracted.txt
  2. pdfimages (poppler-utils) — figure extraction saved as {paper}_figure_{N}.png

Usage:
  # Process all papers for a drug (reads from papers/, writes to extracted/)
  python extract_pdf.py --drug tolvaptan [--grobid-url http://localhost:8070]

  # Process a single PDF to an explicit output directory
  python extract_pdf.py --pdf path/to/paper.pdf --out-dir path/to/out/

Image extraction note:
  This script uses `pdfimages` from poppler-utils (apt install poppler-utils).
  Alternative free/open-source options:
    - PyMuPDF (fitz):  pip install pymupdf  — high-quality, pure Python, honours page layout
    - pdf2image:       pip install pdf2image — renders full pages as images (not individual figures)
    - pdfimages:       CLI tool from poppler-utils — extracts embedded raster images directly
  `pdfimages` is chosen here because it extracts the actual embedded images (figures, charts)
  rather than rendering full pages, which matches the goal of isolating figures.
"""

import argparse
import json
import os
import time
import subprocess
import sys
import glob
from datetime import datetime, timezone
from pathlib import Path


def _ts() -> str:
    """Local timestamp prefix for log lines, e.g. '[2026-07-02 09:15:04]'."""
    return datetime.now().strftime("[%Y-%m-%d %H:%M:%S]")

import requests
from pharmacolib.llm_defaults import deployment_setting


GROBID_DEFAULT_URL = deployment_setting("GROBID_URL", "grobid_url", "http://localhost:8070")
# Header consolidation makes GROBID call CrossRef over HTTPS, which fails behind a
# TLS-intercepting proxy (PKIX "unable to find valid certification path").  We only
# need the full text + tables, not bibliographic consolidation, so it is OFF by default.
# Re-enable with GROBID_CONSOLIDATE=1 (requires the proxy CA trusted by the GROBID JVM;
# see scripts/run_grobid.sh GROBID_CA_CERT).
GROBID_CONSOLIDATE = os.environ.get("GROBID_CONSOLIDATE", "0")
from pharmacolib import issues, paths
KB_ROOT = str(paths.DRUGS_ATC)


class GrobidBadInputError(Exception):
    """GROBID could not parse the PDF itself (permanent) — e.g. a 500 with
    '[BAD_INPUT_DATA] PDF to XML conversion failed'. Distinct from transient server
    errors so the caller can cache it and skip GROBID for this file on later runs."""


def grobid_extract(pdf_path: str, grobid_url: str) -> str:
    """Call GROBID processFulltextDocument endpoint and return TEI XML text.

    Raises GrobidBadInputError when GROBID reports the PDF is unparsable (permanent);
    other HTTP errors propagate as requests.HTTPError (transient — worth retrying)."""
    endpoint = f"{grobid_url}/api/processFulltextDocument"
    with open(pdf_path, "rb") as f:
        resp = requests.post(
            endpoint,
            files={"input": (os.path.basename(pdf_path), f, "application/pdf")},
            data={"consolidateHeader": GROBID_CONSOLIDATE, "consolidateCitations": "0"},
            timeout=120,
        )
    if not resp.ok:
        body = (resp.text or "")[:300]
        low = body.lower()
        if "bad_input_data" in low or "conversion failed" in low or "[no_blocks]" in low:
            raise GrobidBadInputError(f"{resp.status_code}: {body.strip()}")
    resp.raise_for_status()
    return resp.text


_TEI_NS = {"tei": "http://www.tei-c.org/ns/1.0"}
# Block elements whose flattened text becomes one line of output.
_TEI_TEXT_TAGS = ("p", "note", "formula", "quote", "list")


def tei_to_plaintext(tei_xml: str) -> str:
    """Convert GROBID TEI XML to readable plain text.

    Improvements over naive tag-stripping:
      * the abstract (which lives in teiHeader, not in <body>) is included, prefixed
        with an "Abstract" line;
      * each body section is rendered as its heading on its own line (e.g.
        "Introduction") followed by the section's text on the next lines;
      * sections are separated by a blank line.

    Falls back to crude tag stripping if the XML cannot be parsed.
    """
    try:
        from xml.etree import ElementTree as ET
        root = ET.fromstring(tei_xml)
        blocks: list[str] = []

        # 1. Abstract — lives in teiHeader/profileDesc/abstract, not in <body>.
        abstract = (root.find(".//tei:profileDesc/tei:abstract", _TEI_NS)
                    or root.find(".//tei:abstract", _TEI_NS))
        if abstract is not None:
            atext = _render_div(abstract).strip()
            if atext:
                blocks.append("Abstract\n" + atext)

        # 2. Body — one block per section (head line + section text).
        body = root.find(".//tei:body", _TEI_NS)
        if body is not None:
            bt = _render_container(body).strip()
            if bt:
                blocks.append(bt)

        # 3. Back matter (acknowledgements, annexes, references).
        back = root.find(".//tei:back", _TEI_NS)
        if back is not None:
            bt = _render_container(back).strip()
            if bt:
                blocks.append(bt)

        # 4. Figure & table captions — GROBID keeps these (head + figDesc/note) but the
        #    body prose omits them; they often carry PK detail (e.g. covariate equations,
        #    model descriptions) that is otherwise lost. The structured table grids
        #    themselves are handled separately by tei_tables_to_markdown / pdfplumber.
        caps = _render_figure_captions(root).strip()
        if caps:
            blocks.append(caps)

        text = "\n\n".join(b for b in blocks if b.strip())
        if text.strip():
            return text
    except Exception:
        pass
    import re
    return re.sub(r"<[^>]+>", " ", tei_xml)


def _local(tag: str) -> str:
    """Strip the XML namespace from a tag, e.g. '{...}head' -> 'head'."""
    return tag.split("}")[-1]


def _render_div(div) -> str:
    """Render one TEI <div>/<abstract>: heading line (if any), then its text.

    The <head> (section title, e.g. "Introduction") is emitted on its own line and
    the paragraph text follows on the next lines. Nested <div> subsections recurse and
    are separated by a blank line.
    """
    lines: list[str] = []
    head_el = div.find("tei:head", _TEI_NS)
    if head_el is not None:
        h = _iter_text(head_el).strip()
        if h:
            lines.append(h)
    for child in div:
        tag = _local(child.tag)
        if tag == "head":
            continue
        if tag == "div":
            sub = _render_div(child).strip()
            if sub:
                if lines:
                    lines.append("")          # blank line before a subsection
                lines.append(sub)
        elif tag in _TEI_TEXT_TAGS:
            t = _iter_text(child).strip()
            if t:
                lines.append(t)
        # figures/tables are skipped here (handled by structured table extraction)
    return "\n".join(lines)


def _render_figure_captions(root) -> str:
    """Render figure & table captions (head + figDesc + note) under a 'Figures and Tables'
    heading.

    TEI keeps these even when it fails to recover a table grid, and they frequently carry
    PK detail the body prose omits (model descriptions, covariate equations, footnotes).
    The full table grids are rendered separately (tei_tables_to_markdown / pdfplumber), so
    only the captions are emitted here to avoid duplication.
    """
    items: list[str] = []
    for fig in root.findall(".//tei:figure", _TEI_NS):
        is_table = fig.get("type") == "table"
        head_el = fig.find("tei:head", _TEI_NS)
        label = (_iter_text(head_el).strip() if head_el is not None else "") \
            or ("Table" if is_table else "Figure")
        parts: list[str] = []
        for sub in ("figDesc", "note"):
            el = fig.find(f"tei:{sub}", _TEI_NS)
            if el is not None:
                t = _iter_text(el).strip()
                if t and t != label:
                    parts.append(t)
        if parts:
            items.append(label + "\n" + "\n".join(parts))
    if not items:
        return ""
    return "Figures and Tables\n" + "\n\n".join(items)


def _render_container(container) -> str:
    """Render a <body>/<back>: a sequence of sections (<div>) and loose paragraphs."""
    blocks: list[str] = []
    for child in container:
        tag = _local(child.tag)
        if tag == "div":
            d = _render_div(child).strip()
            if d:
                blocks.append(d)
        elif tag in _TEI_TEXT_TAGS:
            t = _iter_text(child).strip()
            if t:
                blocks.append(t)
        # figures/tables at container level are skipped
    return "\n\n".join(blocks)


def _iter_text(element) -> str:
    """Flatten an element to a single whitespace-joined string (within a paragraph)."""
    parts = []
    if element.text:
        parts.append(element.text.strip())
    for child in element:
        parts.append(_iter_text(child))
        if child.tail:
            parts.append(child.tail.strip())
    return " ".join(p for p in parts if p)


# ── Public PDF-reading utilities (shared with pk/ modules) ────────────────────

def grobid_available(url: str = GROBID_DEFAULT_URL, timeout: float = 3.0) -> bool:
    """Return True if a GROBID service is reachable at url."""
    try:
        r = requests.get(f"{url}/api/isalive", timeout=timeout)
        return r.status_code == 200 and "true" in r.text.lower()
    except Exception:
        return False


# GROBID runs as a Docker container that a reboot or an OOM takes down, and it takes ~30 s to
# answer after a restart. Falling straight to pdfplumber loses the tables (215 "No data tables
# found in TEI" in one week's dg-* logs, 45 of them right after "not reachable"). So a miss
# is retried for a short while first — long enough to ride out a restart, short enough that
# a genuinely absent GROBID costs a paper a minute, not the run. PK_GROBID_WAIT_SECONDS=0
# restores the old immediate fallback.
_GROBID_WAIT = int(os.environ.get("PK_GROBID_WAIT_SECONDS", "90") or 0)


def grobid_wait(url: str = GROBID_DEFAULT_URL, wait: int | None = None) -> bool:
    """grobid_available(), polled every 10 s for up to *wait* seconds."""
    wait = _GROBID_WAIT if wait is None else wait
    if grobid_available(url):
        return True
    waited = 0
    while waited < wait:
        print(f"{_ts()} [grobid] not answering at {url} — retrying in 10s "
              f"({waited}/{wait}s waited)", flush=True)
        time.sleep(10)
        waited += 10
        if grobid_available(url):
            print(f"{_ts()} [grobid] back after {waited}s", flush=True)
            return True
    return False


# Page cap for the pdfplumber path.  pdfplumber holds every page's layout objects in
# memory, so a book-length PDF (conference abstract supplements run to ~1000 pages) can
# reach tens of GB and get the whole run OOM-killed.  This path is a FALLBACK — it runs
# exactly when GROBID already refused the file, which is also when the pathological input
# is most likely — so it must never be the thing that takes the process down.  No PK paper
# is 100 pages; anything longer is a proceedings volume, not an extractable source.
MAX_PDF_PAGES = int(os.environ.get("PK_MAX_PDF_PAGES", "100") or 100)


def pdf_page_count(path) -> int:
    """Page count of a PDF, or -1 when it cannot be determined cheaply."""
    try:
        import fitz  # pymupdf: reads the page tree without rendering
        with fitz.open(str(path)) as doc:
            return doc.page_count
    except Exception:
        return -1


def _too_many_pages(path, what: str) -> bool:
    n = pdf_page_count(path)
    if 0 < MAX_PDF_PAGES < n:
        print(f"[pdf] {Path(path).name}: {n} pages exceeds PK_MAX_PDF_PAGES="
              f"{MAX_PDF_PAGES} — skipping {what} (proceedings volume, not a paper)")
        return True
    return False


def pdfplumber_text(path) -> str:
    """Extract plain text from a PDF using pdfplumber (pymupdf fallback)."""
    if _too_many_pages(path, "text extraction"):
        return ""
    try:
        import pdfplumber
        with pdfplumber.open(str(path)) as pdf:
            return "\n".join(p.extract_text() or "" for p in pdf.pages)
    except Exception:
        try:
            import fitz  # pymupdf
            doc = fitz.open(str(path))
            return "\n".join(page.get_text() for page in doc)
        except Exception as e:
            return f"[could not extract PDF text: {e}]"


def grobid_text(path, url: str = GROBID_DEFAULT_URL) -> str:
    """Extract full text from a PDF via GROBID (raises on failure, no fallback)."""
    return tei_to_plaintext(grobid_extract(str(path), url))


def read_pdf_text(path, backend: str = "pdfplumber",
                  grobid_url: str = GROBID_DEFAULT_URL) -> str:
    """Extract text from a PDF using the chosen backend ('grobid' or 'pdfplumber').

    When backend='grobid', falls back to pdfplumber on empty or error.
    """
    if backend == "grobid":
        try:
            text = grobid_text(path, grobid_url)
            if text.strip():
                return text
            print(f"[pdf] grobid returned empty text for {Path(path).name}; falling back to pdfplumber")
        except Exception as e:
            print(f"[pdf] grobid failed for {Path(path).name} ({e}); falling back to pdfplumber")
    return pdfplumber_text(path)


# ── Structured extraction: tables + numeric parameter lines ───────────────────
#
# GROBID gives clean prose but frequently flattens parameter tables into scrambled
# back-matter text (e.g. the Van Wart 2013 popPK table), so the fitted values like
# "V/F 111" never reach a reader as an associated key/value.  pdfplumber preserves
# those rows in page text (often as "V/F(l) 111 6.80").  We surface both: structured
# TEI tables (well-parsed) AND raw pdfplumber parameter rows (for the flattened ones).

import re as _re

# PK-parameter tokens whose lines carry numeric values that GROBID tends to drop.
_PARAM_TOKENS = _re.compile(
    r"(CL\s*/?\s*F|CLd|\bQ\b|V\s*/?\s*F|Vc|Vp|\bVd\b|\bVz\b|\bVss\b|"
    r"clearance|volume of distribution|central volume|absorption rate|"
    r"\bka\b|\bk a\b|bioavailab|half[- ]life|t1/2|tlag|lag[- ]time|AUC|Cmax|Tmax)",
    _re.IGNORECASE,
)


def pdfplumber_pages(path) -> list[dict]:
    """Return [{page, text, tables(list[str])}] per page via pdfplumber (best-effort)."""
    pages: list[dict] = []
    if _too_many_pages(path, "page extraction"):
        return pages
    try:
        import pdfplumber
        with pdfplumber.open(str(path)) as pdf:
            for i, page in enumerate(pdf.pages):
                text = (page.extract_text() or "").strip()
                tables = []
                for tbl in page.extract_tables() or []:
                    rows = ["  |  ".join(str(c or "").replace("\n", " ").strip() for c in row)
                            for row in tbl]
                    tables.append("\n".join(rows))
                pages.append({"page": i + 1, "text": text, "tables": tables})
    except Exception as e:
        print(f"[pdf] pdfplumber page extraction failed for {Path(path).name}: {e}")
    return pages


def param_lines_from_pages(pages: list[dict], max_lines: int = 80) -> list[str]:
    """Pull lines that look like PK-parameter table rows from page text.

    These are the mangled rows (e.g. 'V/F(l) 111 6.80') that carry the fitted values
    GROBID's TEI extraction discards.
    """
    out: list[str] = []
    seen: set[str] = set()
    for pg in pages or []:
        for raw in (pg.get("text") or "").splitlines():
            line = raw.strip()
            if len(line) < 3 or line in seen:
                continue
            if _PARAM_TOKENS.search(line) and _re.search(r"\d", line):
                out.append(line)
                seen.add(line)
                if len(out) >= max_lines:
                    return out
    return out


# Cache of PDFs GROBID has declared unparsable, so we skip the (slow, always-failing)
# GROBID round-trip on later runs and go straight to pdfplumber. Keyed by filename +
# size, so a re-downloaded/replaced PDF (different size) is retried.
_GROBID_BAD_CACHE = "_grobid_bad.json"


def _bad_cache_path(out_dir: str) -> str:
    return os.path.join(out_dir, _GROBID_BAD_CACHE)


def _load_bad_cache(out_dir: str) -> dict:
    p = _bad_cache_path(out_dir)
    if os.path.isfile(p):
        try:
            return json.loads(Path(p).read_text(encoding="utf-8")) or {}
        except (json.JSONDecodeError, OSError):
            return {}
    return {}


def _is_known_bad(out_dir: str, fname: str, size: int) -> bool:
    e = _load_bad_cache(out_dir).get(fname)
    return bool(e) and e.get("size") == size


def _mark_bad(out_dir: str, fname: str, size: int, error: str) -> None:
    cache = _load_bad_cache(out_dir)
    cache[fname] = {"size": size, "error": error[:300],
                    "at": datetime.now(timezone.utc).isoformat()}
    try:
        Path(_bad_cache_path(out_dir)).write_text(
            json.dumps(cache, ensure_ascii=False, indent=2), encoding="utf-8")
    except OSError:
        pass


def _tei_is_grobid(tei_path: str) -> bool:
    """True when the on-disk TEI was produced by GROBID (its header carries a GROBID
    <application>) rather than the JATS→TEI converter."""
    try:
        with open(tei_path, "r", encoding="utf-8", errors="ignore") as f:
            head = f.read(4000)               # the <application>GROBID marker sits in the header
    except OSError:
        return False
    return "grobid" in head.lower()


def _jats_upgrade_if_grobid(paper_name: str, out_dir: str, tei_path: str, out_path: str) -> bool:
    """Upgrade a cached GROBID extraction to the authoritative OA JATS full text, ONCE.

    Fires only when the cached TEI is GROBID-derived and JATS hasn't been tried for this stem
    (a `{tei}.jats_tried` marker guards against a repeat live fetch on every later run). On a
    successful fetch, overwrites {stem}_extracted.tei.xml + {stem}_extracted.txt with the JATS
    version (cleaner tables) and drops the marker. Returns True when an upgrade was written.
    Disabled by PK_DISABLE_JATS (then it is a no-op — no marker, so it can run later if enabled)."""
    if os.environ.get("PK_DISABLE_JATS", "").strip().lower() in {"1", "true", "yes", "on"}:
        return False
    if not (os.path.isfile(tei_path) and _tei_is_grobid(tei_path)):
        return False                          # already JATS, or no TEI to compare — leave it
    marker = tei_path + ".jats_tried"
    if os.path.exists(marker):
        return False                          # already attempted once
    try:
        from pharmacolib.extract.jats import jats_tei_for_stem, tei_plaintext
        jats_tei = jats_tei_for_stem(paper_name, out_dir)
    except Exception as e:
        print(f"{_ts()} [jats] {paper_name}: upgrade skipped ({type(e).__name__}: {e})",
              file=sys.stderr)
        jats_tei = ""
    # Mark it tried either way — a paper with no OA XML must not be re-fetched every run.
    try:
        Path(marker).write_text("", encoding="utf-8")
    except OSError:
        pass
    if not jats_tei:
        return False
    jtext = tei_plaintext(jats_tei)
    if not jtext.strip():
        return False
    with open(tei_path, "w", encoding="utf-8") as f:
        f.write(jats_tei)
    with open(out_path, "w", encoding="utf-8") as f:
        f.write(jtext)
    print(f"{_ts()} [jats] {paper_name}: upgraded cached GROBID → OA JATS TEI → {tei_path}")
    return True


def extract_text(pdf_path: str, grobid_url: str, out_dir: str, overwrite: bool = True) -> str:
    """Extract full text and write to out_dir/{paper}_extracted.txt.

    Prefers GROBID (also saving the TEI XML); if GROBID is unreachable, returns empty
    text, or has previously declared this PDF unparsable (cached in _grobid_bad.json),
    falls back to pdfplumber so a text file is always produced. Unless *overwrite*, a
    non-empty cached {paper}_extracted.txt is reused (no GROBID/pdfplumber round-trip).
    """
    paper_name = os.path.splitext(os.path.basename(pdf_path))[0]
    tei_path = os.path.join(out_dir, f"{paper_name}_extracted.tei.xml")
    out_path = os.path.join(out_dir, f"{paper_name}_extracted.txt")

    # Reuse cached full text unless a re-extract is requested.
    if not overwrite and os.path.isfile(out_path) and os.path.getsize(out_path) > 0:
        # One-time JATS upgrade: the cached text exists, but if it was produced by GROBID (not
        # the authoritative OA XML) we try the JATS fast-path ONCE and replace it — clean JATS
        # tables beat GROBID's flattened ones. Without this, JATS never fires on a re-run: the
        # reuse short-circuit above precedes the first-extraction JATS block below, so every
        # already-GROBID-extracted paper stays GROBID forever (only --force-extract-pdf re-ran
        # it). A `.jats_tried` marker prevents a repeat live fetch on later runs.
        _jats_upgrade_if_grobid(paper_name, out_dir, tei_path, out_path)
        return out_path

    fname = os.path.basename(pdf_path)

    # Guard: only PDFs go to GROBID. A non-PDF (e.g. a *_abstract.txt) is already text —
    # copy it through, never send it to the PDF parser (avoids the BAD_INPUT_DATA errors).
    if os.path.splitext(pdf_path)[1].lower() != ".pdf":
        try:
            text = Path(pdf_path).read_text(encoding="utf-8", errors="replace")
        except OSError:
            text = ""
        with open(out_path, "w", encoding="utf-8") as f:
            f.write(text)
        return out_path

    # Priority path: for an Open-Access paper, use the publisher's JATS/NLM XML (authoritative
    # structured full text) instead of GROBID-on-PDF. Converted to the same TEI shape and
    # written to tei_path; GROBID is skipped when this succeeds. Disable with PK_DISABLE_JATS=1.
    try:
        from pharmacolib.extract.jats import jats_tei_for_stem, tei_plaintext
        jats_tei = jats_tei_for_stem(paper_name, out_dir)
    except Exception as e:
        jats_tei = ""
        print(f"{_ts()} [jats] {fname}: skipped ({type(e).__name__}: {e})", file=sys.stderr)
    if jats_tei:
        jtext = tei_plaintext(jats_tei)
        if jtext.strip():
            with open(tei_path, "w", encoding="utf-8") as f:
                f.write(jats_tei)
            with open(out_path, "w", encoding="utf-8") as f:
                f.write(jtext)
            print(f"{_ts()} [jats] {fname}: OA JATS→TEI used (GROBID skipped) → {tei_path}")
            return out_path

    try:
        size = os.path.getsize(pdf_path)
    except OSError:
        size = -1

    plaintext = ""
    if _is_known_bad(out_dir, fname, size):
        print(f"{_ts()} [grobid] {fname}: skipped (known unparsable PDF from a prior "
              f"run); using pdfplumber")
    elif grobid_wait(grobid_url):
        try:
            print(f"{_ts()} [grobid] {fname}: sending to {grobid_url} ...")
            tei_xml = grobid_extract(pdf_path, grobid_url)
            with open(tei_path, "w", encoding="utf-8") as f:
                f.write(tei_xml)
            print(f"{_ts()} [grobid] {fname}: TEI XML saved → {tei_path}")
            plaintext = tei_to_plaintext(tei_xml)
        except GrobidBadInputError as e:
            _mark_bad(out_dir, fname, size, str(e))
            print(f"{_ts()} [grobid] {fname}: unparsable PDF ({e}); cached to skip GROBID "
                  f"next time — falling back to pdfplumber", file=sys.stderr)
        except Exception as e:
            print(f"{_ts()} [grobid] {fname}: failed ({e}); falling back to pdfplumber",
                  file=sys.stderr)
    else:
        print(f"{_ts()} [grobid] {fname}: not reachable at {grobid_url}; "
              f"falling back to pdfplumber")
        issues.note("grobid_fallback")

    if not plaintext.strip():
        plaintext = pdfplumber_text(pdf_path)

    with open(out_path, "w", encoding="utf-8") as f:
        f.write(plaintext)
    print(f"[pdf] Plain text saved → {out_path}")
    return out_path


MIN_FIGURE_DIM = 64  # px; a real data figure is ≥ this in BOTH dimensions. Anything thinner in
                     # either dimension is a rule/sliver/glyph/icon (e.g. 8×40 spacer tiles),
                     # not a chart — dropping them avoids wasted vision calls AND the vision
                     # model hallucinating "is_chart" on an 8-px sliver.


def _pdf_page_count(pdf_path: str) -> int:
    out = subprocess.run(["pdfinfo", pdf_path], capture_output=True, text=True)
    for line in out.stdout.splitlines():
        if line.startswith("Pages:"):
            return int(line.split(":", 1)[1].strip())
    return 0


def extract_images(pdf_path: str, out_dir: str, min_dim: int = MIN_FIGURE_DIM,
                   clean: bool = True, overwrite: bool = True) -> list[str]:
    """
    Extract embedded images from PDF using pdfimages (poppler-utils).

    Saves files as out_dir/{paper}_figure_{N}.png.

    Some PDFs (e.g. matplotlib-rendered heatmaps) embed one real figure as a stack
    of dozens of raster layers (colour-index masks + an RGB composite, all sharing
    the same pixel dimensions) plus thousands of degenerate tile/pattern fragments
    a few pixels wide used for shading fills — naive pdfimages output can inflate
    the figure count from ~20 real figures into several thousand "images". Fix:
    extract page-by-page so degenerate fragments and layer stacks can be attributed
    to their page; drop anything smaller than min_dim px in either dimension (a
    chart is substantial in both — thin slivers are rules/glyphs/icons); and
    within a page, collapse images sharing identical (width, height) — almost
    always layers of one logical figure — down to the largest (most complete) one.

    clean=True (default) removes this paper's existing {paper}_figure_*.png before
    extracting — otherwise a run that finds fewer figures than a previous run would
    leave stale high-index files behind (e.g. old figure_17..20 surviving alongside
    a fresh figure_1..16), and downstream steps glob {stem}_figure_*.png blindly.

    Requires: apt install poppler-utils
    """
    paper_name = os.path.splitext(os.path.basename(pdf_path))[0]

    # Reuse: pdfimages is deterministic, so unless overwrite is requested keep the
    # figures from a previous run (the downstream chart digitisation is keyed by figure
    # name and already skips if its _chart_data.json exists). Skips the re-extract AND
    # the clean below.
    existing = sorted(glob.glob(os.path.join(out_dir, f"{paper_name}_figure_*.png")))
    if existing and not overwrite:
        print(f"[pdfimages] reusing {len(existing)} cached figure(s) for {paper_name} "
              f"(use --force/overwrite to re-extract)")
        return existing

    if clean:
        # Remove the previous run's figures AND their chart-digitisation artifacts. Figure
        # indices restart at 1 every run, so a leftover figure_46_chart_data.json from an old
        # 104-figure run would otherwise dangle (its .png is gone) and be mistaken for a
        # cached chart of the new 5-figure set. Clear both so the chart step re-digitises the
        # new figures cleanly.
        stale = (glob.glob(os.path.join(out_dir, f"{paper_name}_figure_*.png"))
                 + glob.glob(os.path.join(out_dir, f"{paper_name}_figure_*_chart_data.json"))
                 + glob.glob(os.path.join(out_dir, f"{paper_name}_figure_*_chart_data.png")))
        for s in stale:
            os.remove(s)
        if stale:
            print(f"[pdfimages] removed {len(stale)} figure/chart artifact(s) from a previous run")

    num_pages = _pdf_page_count(pdf_path)
    if not num_pages:
        print(f"[pdfimages] ERROR: could not read page count for {pdf_path}", file=sys.stderr)
        return []

    from PIL import Image

    skipped = 0
    figures: list[str] = []  # final, already page-ordered
    for page in range(1, num_pages + 1):
        page_prefix = os.path.join(out_dir, f".{paper_name}_p{page}")
        result = subprocess.run(
            ["pdfimages", "-png", "-f", str(page), "-l", str(page), pdf_path, page_prefix],
            capture_output=True, text=True,
        )
        raw_files = sorted(glob.glob(f"{page_prefix}-*.png"))
        if result.returncode != 0 and not raw_files:
            continue

        by_dims: dict[tuple[int, int], str] = {}
        for raw in raw_files:
            try:
                with Image.open(raw) as im:
                    w, h = im.size
            except Exception:
                os.remove(raw)
                skipped += 1
                continue
            # Drop if too small in EITHER dimension — a chart needs both dimensions
            # substantial; a thin sliver (8×40 spacer, rule, glyph) is never a figure.
            if w < min_dim or h < min_dim:
                os.remove(raw)
                skipped += 1
                continue
            key = (w, h)
            prev = by_dims.get(key)
            if prev is None or os.path.getsize(raw) > os.path.getsize(prev):
                if prev is not None:
                    os.remove(prev)
                    skipped += 1
                by_dims[key] = raw
            else:
                os.remove(raw)
                skipped += 1

        figures.extend(by_dims[k] for k in by_dims)

    # Global content dedup ACROSS pages: PDFs commonly re-embed the SAME raster (a diagnostic
    # panel, colour bar, journal mark) on every page — e.g. Schmulenson_2022 had 293 images
    # that were only 34 unique (each embedded ~12×). The per-page pass above can't see these.
    # Byte-identical md5 → exact duplicate (never merges different images); keep first (page
    # order), drop the rest.
    import hashlib
    seen: dict[str, str] = {}
    deduped: list[str] = []
    for raw in figures:
        try:
            h = hashlib.md5(Path(raw).read_bytes()).hexdigest()
        except OSError:
            continue
        if h in seen:
            os.remove(raw)
            skipped += 1
            continue
        seen[h] = raw
        deduped.append(raw)
    figures = deduped

    if skipped:
        print(f"[pdfimages] discarded {skipped} tile/pattern fragment(s) and duplicate "
              f"layer(s) (< {min_dim}px in either dimension, same-size stack on a page, or "
              f"byte-identical re-embed across pages)")

    # rename to out_dir/{paper}_figure_{N}.png (1-based, page order)
    renamed = []
    for i, raw in enumerate(figures, start=1):
        dest = os.path.join(out_dir, f"{paper_name}_figure_{i}.png")
        os.rename(raw, dest)
        renamed.append(dest)
        print(f"[pdfimages] Figure saved → {dest}")

    if not renamed:
        print(f"[pdfimages] No embedded images found in {pdf_path}.")
    return renamed


def process_pdf(pdf_path: str, out_dir: str, grobid_url: str,
                text_only: bool, images_only: bool, clean: bool = True,
                overwrite: bool = True) -> None:
    os.makedirs(out_dir, exist_ok=True)
    if not images_only:
        try:
            extract_text(pdf_path, grobid_url, out_dir, overwrite=overwrite)
        except Exception as e:
            print(f"{_ts()} [grobid] {os.path.basename(pdf_path)}: FAILED: {e}",
                  file=sys.stderr)
    if not text_only:
        extract_images(pdf_path, out_dir, clean=clean, overwrite=overwrite)


def main():
    parser = argparse.ArgumentParser(
        description="Extract text and figures from PDF papers in the knowledgebase."
    )
    src = parser.add_mutually_exclusive_group(required=True)
    src.add_argument(
        "--drug",
        metavar="DRUG_NAME",
        help=(
            "Drug name; processes all PDFs in "
            "knowledgebase/drugs/drug_{DRUG_NAME}/papers/ "
            "and writes output to knowledgebase/drugs/drug_{DRUG_NAME}/extracted/"
        ),
    )
    src.add_argument(
        "--pdf",
        metavar="PDF_PATH",
        help="Path to a single PDF file (requires --out-dir).",
    )
    parser.add_argument(
        "--out-dir",
        metavar="DIR",
        help="Output directory for --pdf mode (ignored when --drug is used).",
    )
    parser.add_argument(
        "--grobid-url",
        default=GROBID_DEFAULT_URL,
        help=f"Base URL of the GROBID service (default: {GROBID_DEFAULT_URL})",
    )
    parser.add_argument("--text-only", action="store_true", help="Skip image extraction")
    parser.add_argument("--images-only", action="store_true", help="Skip GROBID text extraction")
    parser.add_argument(
        "--no-clean", action="store_true",
        help="Keep stale {paper}_figure_*.png files from a previous run "
             "(default: remove them before extracting).",
    )
    args = parser.parse_args()

    if args.drug:
        from pharmacolib import paths as kb_paths
        drug_dir = str(kb_paths.find_drug_dir(args.drug))   # spans drugs/ + drugs_non_atc/
        papers_dir = os.path.join(drug_dir, "papers")
        out_dir = os.path.join(drug_dir, "extracted")

        if not os.path.isdir(papers_dir):
            sys.exit(f"ERROR: Papers directory not found: {papers_dir}")

        pdfs = sorted(glob.glob(os.path.join(papers_dir, "*.pdf")))
        if not pdfs:
            sys.exit(f"ERROR: No PDF files found in {papers_dir}")

        print(f"Found {len(pdfs)} PDF(s) in {papers_dir}")
        print(f"Output directory: {out_dir}\n")

        errors = []
        for pdf_path in pdfs:
            print(f"--- {os.path.basename(pdf_path)} ---")
            try:
                process_pdf(pdf_path, out_dir, args.grobid_url, args.text_only, args.images_only,
                           clean=not args.no_clean)
            except Exception as e:
                print(f"ERROR processing {pdf_path}: {e}", file=sys.stderr)
                errors.append(pdf_path)
            print()

        print(f"Done. {len(pdfs) - len(errors)}/{len(pdfs)} PDF(s) processed successfully.")
        if errors:
            print("Failed:", *errors, sep="\n  ")

    else:  # --pdf mode
        if not os.path.isfile(args.pdf):
            sys.exit(f"ERROR: File not found: {args.pdf}")
        if not args.out_dir:
            sys.exit("ERROR: --out-dir is required when using --pdf")
        process_pdf(args.pdf, args.out_dir, args.grobid_url, args.text_only, args.images_only,
                   clean=not args.no_clean)


if __name__ == "__main__":
    main()
