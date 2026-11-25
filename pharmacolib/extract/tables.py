#!/usr/bin/env python3
"""
PDF table extraction script — finds tables in PDF papers and saves each one as
{paper}_table_{N}.json (structured data) and {paper}_table_{N}.md (Markdown).

Two extraction methods (--method):
  vision  — render each PDF page as an image and send to a vision LLM (default)
  tei     — parse the GROBID TEI XML already in extracted/ (fast, no API needed,
             but quality varies; many PK tables need the vision fallback)

Supported vision backends (--backend):
  claude  — Anthropic Claude API  (requires ANTHROPIC_API_KEY)
  openai  — OpenAI API            (requires OPENAI_API_KEY)
  ollama  — local Ollama server   (requires llama3.2-vision or similar)

Page rendering uses pdftoppm (poppler-utils); install with:
  apt install poppler-utils

Usage:
  # All papers for a drug, vision method
  python extract_table_data.py --drug tolvaptan --backend claude

  # Single PDF
  python extract_table_data.py --pdf path/to/paper.pdf --backend openai

  # GROBID TEI only (no API calls, uses already-extracted XML)
  python extract_table_data.py --drug tolvaptan --method tei

  # Custom Ollama host/model
  python extract_table_data.py --drug tolvaptan --backend ollama \\
      --ollama-url http://example.invalid \\
      --ollama-model llama3.2-vision:11b

Output JSON schema (one file per table):
  {
    "source_pdf": "Beaudoin_2019.pdf",
    "paper": "Beaudoin_2019",
    "table_index": 1,         // 1-based, unique within the paper
    "page": 5,                // 1-based page number (vision method only)
    "title": "Table 1. Pharmacokinetic parameters...",
    "footnotes": "Values are mean ± SD. * p<0.05",
    "headers": ["Parameter", "WT", "PCK"],
    "rows": [
      ["CLup (mL/min)", "12.3 ± 2.1", "11.8 ± 1.9"]
    ],
    "markdown": "| Parameter | WT | PCK |\\n|---|---|---|\\n..."
  }
"""

from pharmacolib.llm_defaults import deployment_setting, ollama_host

import argparse
import base64
import glob
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
import requests

from pharmacolib.pk.agent import ollama_auth_headers as _ollama_auth_headers
from pharmacolib.pk.agent import _insecure_ssl, _think_off
from xml.etree import ElementTree as ET


# ---------------------------------------------------------------------------
# Constants
# ---------------------------------------------------------------------------

ANTHROPIC_API_URL = "https://api.anthropic.com/v1/messages"
ANTHROPIC_MODEL   = "claude-opus-4-8"

OPENAI_API_URL = "https://api.openai.com/v1/chat/completions"
OPENAI_MODEL   = "gpt-4o"

OLLAMA_DEFAULT_URL   = ollama_host()
# Table extraction renders PDF pages to images, so the Ollama model must be vision-capable.
# qwen3.6:27b is vision-capable and gives the best table/chart extraction results here.
OLLAMA_DEFAULT_MODEL = "qwen3.6:27b-q8_0"

from pharmacolib import paths
KB_ROOT = str(paths.DRUGS_ATC)

PAGE_DPI = 150  # resolution for rendered pages; 150 is sufficient for table text


def _ssl_verify() -> bool:
    """TLS verify flag for external API calls. Set PK_AGENT_INSECURE_SSL=1 to disable
    verification behind a TLS-intercepting (MITM) proxy whose CA is not in the bundle —
    same switch pk.agent honors. Returns True (verify) unless the env var is set."""
    insecure = os.environ.get("PK_AGENT_INSECURE_SSL", "").strip().lower() in (
        "1", "true", "yes", "on")
    if insecure:
        try:
            import urllib3
            urllib3.disable_warnings(urllib3.exceptions.InsecureRequestWarning)
        except Exception:
            pass
    return not insecure

TABLE_PROMPT = """You are a scientific table extractor. Look at this page from a research paper.

Does this page contain one or more data tables with rows and columns of values?
Exclude: equations displayed in tabular form, reference lists, and tables of contents.
Include: pharmacokinetic parameter tables, clinical data tables, summary statistics, dose-response tables.

If NO tables are present, respond with exactly:
{ "tables": [] }

If tables ARE present, extract each one and respond ONLY with a valid JSON object — no markdown, no explanation, just JSON:

{
  "tables": [
    {
      "title": "<table caption or label, e.g. 'Table 1. PK parameters', or null if absent>",
      "footnotes": "<any footnote text below the table, or null>",
      "headers": ["<col1 header>", "<col2 header>", "..."],
      "rows": [
        ["<row1 col1>", "<row1 col2>", "..."],
        ["<row2 col1>", "<row2 col2>", "..."]
      ]
    }
  ]
}

Rules:
- Reproduce cell content exactly as printed, including ±, <, >, units, superscripts written as plain text.
- If a header spans multiple columns, repeat it for each column it covers.
- If a cell spans multiple rows, repeat its value in each row.
- Empty cells → empty string "".
- Extract ALL tables visible on the page.
"""

TEI_NS = {"tei": "http://www.tei-c.org/ns/1.0"}


# ---------------------------------------------------------------------------
# Page rendering
# ---------------------------------------------------------------------------

def render_pdf_pages(pdf_path: str, dpi: int = PAGE_DPI) -> list[tuple[int, str]]:
    """
    Render each page of pdf_path to a PNG using pdftoppm.
    Returns list of (page_number_1based, png_path) in a temp dir.
    Caller must clean up the temp dir.
    """
    tmp = tempfile.mkdtemp(prefix="extract_tables_")
    prefix = os.path.join(tmp, "page")
    result = subprocess.run(
        ["pdftoppm", "-png", "-r", str(dpi), pdf_path, prefix],
        capture_output=True, text=True,
    )
    if result.returncode != 0:
        shutil.rmtree(tmp, ignore_errors=True)
        raise RuntimeError(f"pdftoppm failed: {result.stderr.strip()}")

    pages = []
    for png in sorted(glob.glob(f"{prefix}-*.png")):
        # pdftoppm names files prefix-001.png, prefix-002.png, …
        m = re.search(r"-(\d+)\.png$", png)
        page_num = int(m.group(1)) if m else len(pages) + 1
        pages.append((page_num, png))
    return pages, tmp


# ---------------------------------------------------------------------------
# Image helpers
# ---------------------------------------------------------------------------

def image_to_base64(path: str) -> tuple[str, str]:
    ext = os.path.splitext(path)[1].lower()
    media_type = {".png": "image/png", ".jpg": "image/jpeg",
                  ".jpeg": "image/jpeg"}.get(ext, "image/png")
    with open(path, "rb") as f:
        return base64.standard_b64encode(f.read()).decode(), media_type


# ---------------------------------------------------------------------------
# Vision backends
# ---------------------------------------------------------------------------

def _record_vision_tokens(model: str, prompt: int | None, completion: int | None) -> None:
    """Fold a vision call's token spend into pk.agent's accountant under stage='vision'.

    These vision extractors POST to the provider directly (bypassing pk.agent's backends), so
    without this their tokens go uncounted — significant for the OpenAI/Claude paths, where a
    detail:high page image is ~1-2k+ input tokens per page."""
    try:
        from pharmacolib.pk.agent import record_tokens, token_context
        with token_context(stage="vision"):
            record_tokens(model, prompt, completion)
    except Exception:
        pass


def call_claude(image_path: str, model: str | None = None) -> str:
    api_key = deployment_setting("ANTHROPIC_API_KEY", "anthropic_api_key")
    if not api_key:
        raise RuntimeError("ANTHROPIC_API_KEY environment variable is not set")
    mdl = _api_model(model, ANTHROPIC_MODEL)
    b64, media_type = image_to_base64(image_path)
    payload = {
        "model": mdl,
        # max_completion_tokens: the gpt-5/6 reasoning models reject max_tokens, and their
        # reasoning counts against the budget, so it is larger than the answer needs.
        "max_completion_tokens": 16384,
        **({"reasoning_effort": os.environ["OPENAI_REASONING_EFFORT"].strip()}
           if (os.environ.get("OPENAI_REASONING_EFFORT") or "").strip()
           and not mdl.startswith(("gpt-4", "gpt-3")) else {}),
        "messages": [{
            "role": "user",
            "content": [
                {"type": "image", "source": {"type": "base64",
                                              "media_type": media_type, "data": b64}},
                {"type": "text", "text": TABLE_PROMPT},
            ],
        }],
    }
    resp = requests.post(
        ANTHROPIC_API_URL,
        headers={"x-api-key": api_key, "anthropic-version": "2023-06-01",
                 "content-type": "application/json"},
        json=payload, timeout=120, verify=_ssl_verify(),
    )
    if not resp.ok:
        raise RuntimeError(f"Claude API {resp.status_code}: {resp.text[:300]}")
    j = resp.json()
    u = j.get("usage") or {}
    _record_vision_tokens(mdl, u.get("input_tokens"), u.get("output_tokens"))
    return j["content"][0]["text"]


def call_openai(image_path: str, model: str | None = None, provider: str = "openai") -> str:
    """One table image through an OpenAI-compatible chat API: api.openai.com, or another
    provider of pk.agent.OPENAI_COMPATIBLE (einfracz) at its own URL with its own key."""
    from pharmacolib.pk.agent import openai_extra_body, openai_provider
    base_url, api_key = openai_provider(provider)
    if provider == "openai":
        mdl = _api_model(model, OPENAI_MODEL)
    elif model:
        mdl = model                       # the provider's own ids ('qwen3.8-27b'), passed as given
    else:
        raise RuntimeError(f"no vision model for {provider}: pass --vision-model")
    b64, media_type = image_to_base64(image_path)
    payload = {
        "model": mdl,
        # max_completion_tokens: the gpt-5/6 reasoning models reject max_tokens, and their
        # reasoning counts against the budget, so it is larger than the answer needs.
        "max_completion_tokens": 16384,
        **({"reasoning_effort": os.environ["OPENAI_REASONING_EFFORT"].strip()}
           if provider == "openai" and (os.environ.get("OPENAI_REASONING_EFFORT") or "").strip()
           and not mdl.startswith(("gpt-4", "gpt-3")) else {}),
        **(openai_extra_body(provider, mdl) or {}),
        "messages": [{
            "role": "user",
            "content": [
                {"type": "text", "text": TABLE_PROMPT},
                {"type": "image_url",
                 "image_url": {"url": f"data:{media_type};base64,{b64}", "detail": "high"}},
            ],
        }],
    }
    def _post():
        r = requests.post(
            (base_url.rstrip("/") + "/chat/completions") if base_url else OPENAI_API_URL,
            headers={"Authorization": f"Bearer {api_key}", "Content-Type": "application/json"},
            json=payload, timeout=120, verify=_ssl_verify(),
        )
        if r.status_code == 429:              # wait it out (pk.agent._rate_limit_retry)
            e = RuntimeError(f"{provider} API 429: {r.text[:200]}")
            e.status_code = 429
            raise e
        return r
    from pharmacolib.pk.agent import _connection_retry, _rate_limit_retry
    # a lost network is waited out, as for the text calls (pk.agent._connection_retry)
    label = f"{provider}/{mdl} vision"
    resp = _connection_retry(lambda: _rate_limit_retry(_post, label), label,
                             base_url or "https://api.openai.com/v1")
    if not resp.ok:
        raise RuntimeError(f"{provider} API {resp.status_code}: {resp.text[:300]}")
    j = resp.json()
    u = j.get("usage") or {}
    _record_vision_tokens(mdl, u.get("prompt_tokens"), u.get("completion_tokens"))
    return j["choices"][0]["message"]["content"]


def call_ollama(image_path: str, url: str, model: str) -> str:
    b64, _ = image_to_base64(image_path)
    payload = {
        "model": model,
        "prompt": TABLE_PROMPT,
        "images": [b64],
        "stream": False,
        # Thinking models (e.g. qwen3.6) otherwise spend the num_predict budget on a long
        # <thinking> pass and return an EMPTY `response`. Disable thinking so the whole
        # budget produces the JSON answer; keep headroom in num_predict for big tables.
        "think": _think_off(model),
        "options": {"num_predict": 8192},
    }
    resp = requests.post(
        f"{url.rstrip('/')}/api/generate", headers=_ollama_auth_headers(url),
        json=payload, timeout=300, verify=not _insecure_ssl(),
    )
    if not resp.ok:
        raise RuntimeError(f"Ollama {resp.status_code}: {resp.text[:300]}")
    data = resp.json()
    # Log the vision call's token spend (the /api/generate response reports it) — this path
    # bypasses pk.agent's backends, so it would otherwise go uncounted.
    _record_vision_tokens(model, data.get("prompt_eval_count"), data.get("eval_count"))
    return data["response"]


def _api_model(model: str | None, default: str) -> str:
    """Model for a cloud vision call: the caller's *model* unless empty or an Ollama-style tag
    (contains ':'), else *default*. Lets --vision-model reach OpenAI/Claude without leaking an
    ollama default into a cloud API."""
    return model if (model and ":" not in model) else default


def query_vision(image_path: str, backend: str, ollama_url: str, ollama_model: str) -> str:
    # *ollama_model* is the configured --vision-model; for cloud backends it is the model name
    # (guarded by _api_model in call_openai/call_claude), for ollama it is the tag.
    if backend == "claude":
        return call_claude(image_path, ollama_model)
    if backend == "openai":
        return call_openai(image_path, ollama_model)
    if backend == "einfracz":
        return call_openai(image_path, ollama_model, provider="einfracz")
    if backend == "ollama":
        return call_ollama(image_path, ollama_url, ollama_model)
    raise ValueError(f"Unknown backend: {backend}")


# ---------------------------------------------------------------------------
# JSON / Markdown helpers
# ---------------------------------------------------------------------------

def parse_json_from_response(text: str) -> dict:
    text = text.strip()
    fenced = re.search(r"```(?:json)?\s*(\{.*?\})\s*```", text, re.DOTALL)
    if fenced:
        text = fenced.group(1)
    brace = re.search(r"\{.*\}", text, re.DOTALL)
    if brace:
        text = brace.group(0)
    return json.loads(text)


def table_to_markdown(headers: list[str], rows: list[list[str]]) -> str:
    def _escape(s: str) -> str:
        return str(s).replace("|", "\\|")

    col_count = max(len(headers), max((len(r) for r in rows), default=0))
    headers = list(headers) + [""] * (col_count - len(headers))

    lines = ["| " + " | ".join(_escape(h) for h in headers) + " |",
             "| " + " | ".join("---" for _ in headers) + " |"]
    for row in rows:
        row = list(row) + [""] * (col_count - len(row))
        lines.append("| " + " | ".join(_escape(c) for c in row) + " |")
    return "\n".join(lines)


# ---------------------------------------------------------------------------
# Method: vision (render pages → LLM)
# ---------------------------------------------------------------------------

def _vision_page_tables(png_path: str, backend: str, ollama_url: str, ollama_model: str,
                        retries: int):
    """Return (tables, raw) for one rendered page. A VALID JSON reply (even with an empty
    tables[]) is accepted immediately — that page genuinely has no table. An EMPTY or
    UNPARSEABLE reply is a transient model failure (thinking-budget/truncation) and is
    retried up to *retries* times before giving up. Returns (None, last_raw) on exhaustion
    so a page's table is not silently lost to a one-off bad response."""
    last_raw = ""
    for attempt in range(retries + 1):
        raw = query_vision(png_path, backend, ollama_url, ollama_model)
        last_raw = raw
        if not (raw or "").strip():
            if attempt < retries:
                print("empty→retry", end=" ", flush=True)
            continue
        try:
            data = parse_json_from_response(raw)
            return (data.get("tables", []) or []), raw
        except json.JSONDecodeError:
            if attempt < retries:
                print("parse-fail→retry", end=" ", flush=True)
            continue
    return None, last_raw


def extract_tables_vision(
    pdf_path: str,
    out_dir: str,
    backend: str,
    ollama_url: str,
    ollama_model: str,
    overwrite: bool,
    retries: int = 2,
) -> int:
    paper = os.path.splitext(os.path.basename(pdf_path))[0]
    print(f"[vision/{backend}] Rendering pages of {os.path.basename(pdf_path)} ...")

    pages, tmp = render_pdf_pages(pdf_path)
    table_counter = 0
    try:
        for page_num, png_path in pages:
            print(f"  Page {page_num}/{len(pages)} ...", end=" ", flush=True)

            tables, raw = _vision_page_tables(png_path, backend, ollama_url, ollama_model, retries)
            if tables is None:
                print(f"FAILED after {retries + 1} attempt(s) (empty/unparseable)")
                raw_path = os.path.join(out_dir, f"{paper}_page_{page_num}.raw.txt")
                with open(raw_path, "w") as f:
                    f.write(raw)
                print(f"    Raw response → {raw_path}")
                continue

            if not tables:
                print("no tables")
                continue

            print(f"{len(tables)} table(s)")
            for t in tables:
                table_counter += 1
                _save_table(t, paper, pdf_path, table_counter, page_num, out_dir, overwrite)
    finally:
        shutil.rmtree(tmp, ignore_errors=True)

    return table_counter


# ---------------------------------------------------------------------------
# Method: tei (parse GROBID TEI XML)
# ---------------------------------------------------------------------------

def tei_tables_to_markdown(tei_xml: str) -> list[dict]:
    """Parse all <figure type="table"> from a TEI string into markdown.

    Returns a list of {"title", "footnotes", "markdown"} dicts.  Importable by
    other modules (e.g. extract.pdf) so structured tables can be surfaced without
    writing files.  Best-effort: returns [] on parse error.
    """
    try:
        root = ET.fromstring(tei_xml)
    except ET.ParseError:
        return []
    out: list[dict] = []
    figures = root.findall(".//{http://www.tei-c.org/ns/1.0}figure[@type='table']")
    for fig in figures:
        t = _parse_tei_table(fig)
        if not t:
            continue
        md = table_to_markdown(t.get("headers", []), t.get("rows", []))
        out.append({"title": t.get("title"), "footnotes": t.get("footnotes"), "markdown": md})
    return out


def _tei_cell_text(cell_el) -> str:
    return "".join(cell_el.itertext()).strip()


def _parse_tei_table(fig_el) -> dict | None:
    """Extract a dict {title, footnotes, headers, rows} from a TEI <figure type="table"> element."""
    head_el = fig_el.find("tei:head", TEI_NS)
    title = head_el.text.strip() if head_el is not None and head_el.text else None

    desc_el = fig_el.find("tei:figDesc", TEI_NS)
    footnotes = "".join(desc_el.itertext()).strip() if desc_el is not None else None

    note_el = fig_el.find("tei:note", TEI_NS)
    if note_el is not None:
        note_text = "".join(note_el.itertext()).strip()
        footnotes = (footnotes + "\n" + note_text).strip() if footnotes else note_text

    table_el = fig_el.find("tei:table", TEI_NS)
    if table_el is None:
        return None

    all_rows = table_el.findall("tei:row", TEI_NS)
    if not all_rows:
        return None

    # Heuristic: first row is header if it contains <cell role="head"> or is the only bold-like row
    rows_data = []
    header_row = []
    first = True
    for row_el in all_rows:
        cells = row_el.findall("tei:cell", TEI_NS)
        cell_texts = [_tei_cell_text(c) for c in cells]
        if first:
            # Check if any cell has role="head"
            roles = [c.get("role", "") for c in cells]
            if any(r == "head" for r in roles) or all(r == "head" for r in roles):
                header_row = cell_texts
            else:
                header_row = cell_texts  # treat first row as header anyway
            first = False
        else:
            rows_data.append(cell_texts)

    # Skip tables that are clearly not data tables (e.g. publisher boilerplate ≤ 1 column)
    max_cols = max((len(r) for r in [header_row] + rows_data), default=0)
    if max_cols < 2:
        return None
    total_cells = sum(len(r) for r in rows_data)
    if total_cells == 0:
        return None

    return {"title": title, "footnotes": footnotes or None,
            "headers": header_row, "rows": rows_data}


def extract_tables_tei(pdf_path: str, extracted_dir: str, out_dir: str,
                       overwrite: bool) -> int:
    paper = os.path.splitext(os.path.basename(pdf_path))[0]
    tei_path = os.path.join(extracted_dir, f"{paper}_extracted.tei.xml")

    if not os.path.isfile(tei_path):
        print(f"[tei] No TEI XML found: {tei_path} — skipping (run extract_pdf.py first)")
        return 0

    print(f"[tei] Parsing {os.path.basename(tei_path)} ...")
    try:
        tree = ET.parse(tei_path)
        root = tree.getroot()
    except ET.ParseError as e:
        print(f"[tei] XML parse error: {e}", file=sys.stderr)
        return 0

    figures = root.findall(".//{http://www.tei-c.org/ns/1.0}figure[@type='table']")
    table_counter = 0
    for fig in figures:
        t = _parse_tei_table(fig)
        if t is None:
            continue
        table_counter += 1
        _save_table(t, paper, pdf_path, table_counter, None, out_dir, overwrite)

    if table_counter == 0:
        print(f"[tei] No data tables found in TEI (GROBID may not have captured them).")
    return table_counter


# ---------------------------------------------------------------------------
# Common save logic
# ---------------------------------------------------------------------------

def _save_table(
    t: dict,
    paper: str,
    pdf_path: str,
    table_index: int,
    page: int | None,
    out_dir: str,
    overwrite: bool,
) -> None:
    stem = f"{paper}_table_{table_index}"
    json_path = os.path.join(out_dir, f"{stem}.json")
    md_path   = os.path.join(out_dir, f"{stem}.md")

    if not overwrite and os.path.exists(json_path):
        print(f"    [skip] {json_path} exists (--overwrite to redo)")
        return

    headers  = t.get("headers", [])
    rows     = t.get("rows", [])
    markdown = table_to_markdown(headers, rows)

    record = {
        "source_pdf":   os.path.basename(pdf_path),
        "paper":        paper,
        "table_index":  table_index,
        "title":        t.get("title"),
        "footnotes":    t.get("footnotes"),
        "headers":      headers,
        "rows":         rows,
        "markdown":     markdown,
    }
    if page is not None:
        record["page"] = page

    os.makedirs(out_dir, exist_ok=True)
    with open(json_path, "w", encoding="utf-8") as f:
        json.dump(record, f, indent=2, ensure_ascii=False)

    title_line = f"## {t['title']}\n\n" if t.get("title") else ""
    footnote_line = f"\n\n_{t['footnotes']}_" if t.get("footnotes") else ""
    with open(md_path, "w", encoding="utf-8") as f:
        f.write(f"{title_line}{markdown}{footnote_line}\n")

    n_rows = len(rows)
    n_cols = len(headers)
    loc = f"p.{page} " if page else ""
    print(f"    Table {table_index} {loc}({n_cols} cols × {n_rows} rows) → {json_path}")


# ---------------------------------------------------------------------------
# Per-PDF dispatcher
# ---------------------------------------------------------------------------

_NUMBERED = r"_table_(\d+)\.(?:json|md)$"


def _numbered_tables(paper: str, out_dir: str) -> list[tuple[int, str]]:
    """(N, path) of this paper's {paper}_table_{N}.{json,md}. The page-anchored vision re-reads
    {paper}_table_p{page}_{n} and SUPPLEMENT tables {paper}_table_S{n} are not numbered tables:
    this dispatcher never produces them, cannot regenerate them, and never removes them
    (Carlsson_2018's S2/S3 hold semaglutide's base and full popPK models)."""
    out = []
    for f in (glob.glob(os.path.join(out_dir, f"{glob.escape(paper)}_table_*.json"))
              + glob.glob(os.path.join(out_dir, f"{glob.escape(paper)}_table_*.md"))):
        m = re.fullmatch(re.escape(paper) + _NUMBERED, os.path.basename(f))
        if m:
            out.append((int(m[1]), f))
    return out


def _clean_stale_tables(paper: str, out_dir: str, keep_upto: int) -> None:
    """Remove this paper's numbered tables above *keep_upto*, the ones this run just wrote.

    table_counter restarts at 1 every run; if a prior run produced more tables than this one,
    the extra high-index files are stale leftovers that would silently get fed to downstream
    extraction (e.g. extract_full.py globs {stem}_table_*.json and trusts everything it
    finds). Called AFTER the extraction, and only when it wrote at least one table: cleaning
    first lost every table of a paper whose new pass read none (GROBID has no grid for an
    image table) — Brown_1998's ten tables from a whole-paper vision scan were deleted by the
    next TEI pass, and transcribe, trusting the scan's marker, read prose instead."""
    stale = [f for n, f in _numbered_tables(paper, out_dir) if n > keep_upto]
    for s in stale:
        os.remove(s)
    if stale:
        print(f"    [clean] removed {len(stale)} table file(s) from a previous run")


def _vision_scan_tables(paper: str, out_dir: str) -> int:
    """Tables a whole-paper vision scan (scholarv2 transcribe) wrote for *paper* and that are
    still there: the scan ran because the TEI had no usable grid, so its tables stand in for
    the TEI pass's."""
    mark = os.path.join(out_dir, f"{paper}_vision_scan.json")
    try:
        with open(mark, encoding="utf-8") as fh:
            n = int(json.load(fh).get("tables") or 0)
    except (OSError, ValueError, AttributeError):
        return 0
    present = {i for i, f in _numbered_tables(paper, out_dir) if f.endswith(".json")}
    return n if n and all(i in present for i in range(1, n + 1)) else 0


def process_pdf(
    pdf_path: str,
    extracted_dir: str,
    out_dir: str,
    method: str,
    backend: str,
    ollama_url: str,
    ollama_model: str,
    overwrite: bool,
    clean: bool = True,
    retries: int = 2,
) -> int:
    os.makedirs(out_dir, exist_ok=True)
    paper = os.path.splitext(os.path.basename(pdf_path))[0]
    if method == "tei" and not overwrite:
        scanned = _vision_scan_tables(paper, out_dir)
        if scanned:
            print(f"    [keep] {paper}: {scanned} table(s) from a whole-paper vision scan "
                  f"({paper}_vision_scan.json); TEI pass skipped (--overwrite to redo)")
            return scanned
    # a cleaning pass rewrites its tables (the old clean-first emptied the directory, so
    # nothing was ever skipped as existing)
    write = overwrite or clean
    if method == "tei":
        n = extract_tables_tei(pdf_path, extracted_dir, out_dir, write)
    else:
        n = extract_tables_vision(pdf_path, out_dir, backend, ollama_url, ollama_model,
                                  write, retries=retries)
    if clean and n:
        _clean_stale_tables(paper, out_dir, keep_upto=n)
    elif clean:
        kept = sum(1 for _, f in _numbered_tables(paper, out_dir) if f.endswith(".json"))
        if kept:
            print(f"    [keep] {paper}: this pass read no table; {kept} earlier table(s) kept")
    return n


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------

def main():
    parser = argparse.ArgumentParser(
        description="Extract tabular data from PDF papers.",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=__doc__,
    )
    src = parser.add_mutually_exclusive_group(required=True)
    src.add_argument(
        "--drug", metavar="DRUG_NAME",
        help="Process all PDFs in knowledgebase/drugs/drug_DRUG/papers/ and write to extracted/",
    )
    src.add_argument(
        "--pdf", metavar="PATH",
        help="Process a single PDF file.",
    )
    parser.add_argument(
        "--out-dir", metavar="DIR",
        help="Output directory (default: drug extracted/ dir, or same dir as PDF).",
    )
    parser.add_argument(
        "--method", default="vision", choices=["vision", "tei"],
        help="Extraction method: vision (LLM on rendered pages) or tei (GROBID XML). Default: vision.",
    )
    parser.add_argument(
        "--backend", default=os.environ.get("CHART_BACKEND", "claude"),
        choices=["claude", "openai", "einfracz", "ollama"],
        help="Vision LLM backend (default: claude or CHART_BACKEND env var). Ignored for --method tei.",
    )
    parser.add_argument(
        "--ollama-url", default=OLLAMA_DEFAULT_URL,
        help=f"Ollama base URL (default: {OLLAMA_DEFAULT_URL}).",
    )
    parser.add_argument(
        "--ollama-model", default=OLLAMA_DEFAULT_MODEL,
        help=f"Ollama vision model (default: {OLLAMA_DEFAULT_MODEL}).",
    )
    parser.add_argument(
        "--overwrite", action="store_true",
        help="Re-process tables that already have output files.",
    )
    parser.add_argument(
        "--no-clean", action="store_true",
        help="Keep stale {paper}_table_*.{json,md} files from a previous run "
             "(default: remove them before extracting).",
    )
    parser.add_argument(
        "--retries", type=int, default=2,
        help="Vision method: retry a page whose reply is empty/unparseable, up to N times "
             "before giving up (default 2). A valid 'no tables' reply is never retried.",
    )
    args = parser.parse_args()

    if args.drug:
        from pharmacolib import paths as kb_paths
        drug_dir     = str(kb_paths.find_drug_dir(args.drug))   # spans drugs/ + drugs_non_atc/
        papers_dir   = os.path.join(drug_dir, "papers")
        extracted_dir = os.path.join(drug_dir, "extracted")
        out_dir      = args.out_dir or extracted_dir

        if not os.path.isdir(papers_dir):
            sys.exit(f"ERROR: Papers directory not found: {papers_dir}")
        pdfs = sorted(glob.glob(os.path.join(papers_dir, "*.pdf")))
        if not pdfs:
            sys.exit(f"ERROR: No PDF files in {papers_dir}")
        print(f"Found {len(pdfs)} PDF(s) in {papers_dir}")
        print(f"Method: {args.method}  |  Output: {out_dir}\n")
    else:
        if not os.path.isfile(args.pdf):
            sys.exit(f"ERROR: File not found: {args.pdf}")
        pdfs = [args.pdf]
        extracted_dir = os.path.dirname(os.path.abspath(args.pdf))
        out_dir = args.out_dir or extracted_dir
        print(f"Method: {args.method}  |  Output: {out_dir}\n")

    total_tables, failed = 0, []
    for pdf_path in pdfs:
        print(f"--- {os.path.basename(pdf_path)} ---")
        try:
            n = process_pdf(
                pdf_path, extracted_dir, out_dir,
                args.method, args.backend, args.ollama_url, args.ollama_model,
                args.overwrite, clean=not args.no_clean, retries=args.retries,
            )
            total_tables += n
            print(f"  → {n} table(s) extracted\n")
        except Exception as e:
            print(f"  ERROR: {e}\n", file=sys.stderr)
            failed.append(pdf_path)

    print(f"Done. {total_tables} table(s) extracted from "
          f"{len(pdfs) - len(failed)}/{len(pdfs)} PDF(s).")
    if failed:
        print("Failed:", *[os.path.basename(f) for f in failed], sep="\n  ")


if __name__ == "__main__":
    main()
