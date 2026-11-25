#!/usr/bin/env python3
"""
pk/extract_full.py — End-to-end population-PK extraction for one drug.

For the specified drug this orchestrates the whole pipeline, reusing the existing
extraction code in ``pharmacolib.extract`` and the deterministic text→record
parser in ``pharmacolib.pk.refine``:

  1. EVIDENCE  For every PDF paper of the drug, assemble the evidence the LLM
     will read.  Cached artifacts are reused when present, otherwise they are
     produced on the fly:
       - text    : extracted/{stem}_extracted.txt  →  GROBID  →  pdfplumber
       - tables  : {stem}_table_*.json (vision/TEI)  →  pdfplumber tables in
                   {stem}_content.yaml  →  extracted fresh
       - figures : {stem}_chart_data.json  →  (optional) figures + vision LLM

  2. EXTRACT   The text + tables + figure descriptions are sent to the LLM, which
     returns the parameters for each population in a LINE-BASED text format.  That
     text is converted to structured records *deterministically* (no LLM) by
     pharmacolib.pk.refine.parse_text_records — number of compartments,
     compartmental disposition (CL, Vd, Q, peripheral Vd) and per-route absorption.

  3. JUDGE     The same LLM scores each extracted record against the paper
     evidence (LLM-as-judge): groundedness, completeness, plausibility, an overall
     score and an accept/revise verdict with a short comment.  The judge output is
     also line-based and parsed deterministically.

Output files (in the drug's pk/ directory unless --out-dir is given) — tagged with the
model so different models do NOT overwrite each other (for later benchmarking):
  {author}_{year}_pk__{backend}_{model}.yaml — PK records for that source paper/abstract
                                               (one file per source per model)
  _pk_report__{backend}_{model}.yaml         — per-paper evidence inventory + judge rationale

Usage:
  python -m pharmacolib.pk.extract_full tolvaptan
  python -m pharmacolib.pk.extract_full tolvaptan --backend ollama \
      --ollama-url http://example.invalid --model gpt-oss:120b
  python -m pharmacolib.pk.extract_full warfarin --backend anthropic \
      --vision-backend ollama --vision-model qwen3-vl:32b
"""

from __future__ import annotations

from pharmacolib.llm_defaults import local_ollama_host, ollama_host

from pharmacolib.llm_defaults import DEFAULT_BACKEND
import argparse
import glob
import json
import os
import shutil
import sys
from dataclasses import dataclass, field
from pathlib import Path

import yaml

from pharmacolib.pk.agent import (
    Backend, DEFAULT_MODELS, GROBID_DEFAULT_URL, make_backend, papers_dir, resolve_vision,
)
from pharmacolib.pk.refine import (
    _parse_block, _fmt3g, completeness_score, extract_records_from_text,
    group_papers, PaperSource,
)
from pharmacolib.extract.pdf import (
    extract_images, extract_text, grobid_available, read_pdf_text,
    pdfplumber_pages, param_lines_from_pages,
)

MAX_EVIDENCE_CHARS = 120000
# When structured parameter lines/tables are available, keep the prose window small
# so the fitted numeric values dominate the model's attention (prevents lazy estimation).
PROSE_BUDGET_WITH_PARAMS = 12000
# Cap on supplementary-material prose folded into the evidence (kept even when strong
# params exist, since the SI often IS where the popPK model/estimates are described).
_SI_TEXT_BUDGET = 12000
_SCREEN_OCR_MAX_PAGES = max(1, int(os.environ.get("PK_SCREEN_OCR_MAX_PAGES", "30") or 30))
_SCREEN_OCR_MIN_NATIVE_CHARS = max(
    0, int(os.environ.get("PK_SCREEN_OCR_MIN_NATIVE_CHARS", "100") or 100))
_SCREEN_OCR_DPI = max(100, int(os.environ.get("PK_SCREEN_OCR_DPI", "200") or 200))
_SCREEN_OCR_LANGUAGE = os.environ.get("PK_SCREEN_OCR_LANGUAGE", "eng") or "eng"


# ── Evidence assembly ───────────────────────────────────────────────────────────

@dataclass
class PaperEvidence:
    stem: str
    text: str = ""
    tables_md: list[str] = field(default_factory=list)
    param_lines: list[str] = field(default_factory=list)   # numeric PK-parameter rows
    charts: list[dict] = field(default_factory=list)
    supplement_text: str = ""                              # SI prose ({stem}_supplement.txt)
    sources: dict = field(default_factory=dict)   # provenance: which step produced what


def _search_dirs(drug_dir: Path) -> list[Path]:
    """Directories that may hold cached extraction artifacts."""
    return [d for d in (drug_dir / "papers", drug_dir / "extracted") if d.is_dir()]


def _find_cached(drug_dir: Path, pattern: str) -> list[Path]:
    out: list[Path] = []
    for d in _search_dirs(drug_dir):
        out.extend(sorted(d.glob(pattern)))
    return out


def ocr_sparse_pdf_pages(drug_dir: Path, stem: str, pdf_path: Path) -> tuple[str, str]:
    """OCR sparse-text PDF pages on demand for the screen; cache recovered page text.

    This is called only after the normal screen evidence is too thin. It uses PyMuPDF's
    Tesseract bridge when the system `tesseract` executable is installed; otherwise it is a
    no-op. `PK_SCREEN_OCR=0` disables it, and page cap/language/DPI are configurable through
    PK_SCREEN_OCR_MAX_PAGES, PK_SCREEN_OCR_LANGUAGE and PK_SCREEN_OCR_DPI.
    """
    pdf_path = Path(pdf_path)
    if pdf_path.suffix.lower() != ".pdf" or not pdf_path.is_file():
        return "", "not a local PDF"
    cache = Path(drug_dir) / "extracted" / f"{stem}_screen_ocr.txt"
    if cache.is_file():
        text = cache.read_text(encoding="utf-8", errors="replace").strip()
        if text:
            return text, f"cached {cache.name}"
    if os.environ.get("PK_SCREEN_OCR", "1").strip().lower() in {"0", "false", "no", "off"}:
        return "", "disabled"
    if shutil.which("tesseract") is None:
        return "", "tesseract unavailable"

    try:
        import fitz
        recovered = []
        with fitz.open(pdf_path) as doc:
            attempted = 0
            for page_no, page in enumerate(doc, start=1):
                native = (page.get_text("text") or "").strip()
                if len(native) >= _SCREEN_OCR_MIN_NATIVE_CHARS:
                    continue
                if attempted >= _SCREEN_OCR_MAX_PAGES:
                    break
                attempted += 1
                text_page = page.get_textpage_ocr(language=_SCREEN_OCR_LANGUAGE,
                                                  dpi=_SCREEN_OCR_DPI, full=True)
                text = (page.get_text("text", textpage=text_page) or "").strip()
                if text:
                    recovered.append(f"=== OCR page {page_no} ===\n{text}")
        text = "\n\n".join(recovered).strip()
        if not text:
            return "", "OCR found no text"
        cache.parent.mkdir(parents=True, exist_ok=True)
        cache.write_text(text, encoding="utf-8")
        return text, f"Tesseract OCR ({len(recovered)} sparse page(s))"
    except Exception as exc:
        return "", f"OCR unavailable ({type(exc).__name__}: {exc})"


def _content_pages(drug_dir: Path, stem: str) -> list[dict] | None:
    """Return cached pdfplumber content pages [{page, text, tables}] if present.

    Handles both the bare-list form and the {"pages": [...]} form.
    """
    for d in _search_dirs(drug_dir):
        p = d / f"{stem}_content.yaml"
        if p.is_file():
            try:
                data = yaml.safe_load(p.read_text(encoding="utf-8"))
            except yaml.YAMLError:
                continue
            if isinstance(data, dict) and isinstance(data.get("pages"), list):
                return data["pages"]
            if isinstance(data, list):
                return data
    return None


def _with_screen_ocr(drug_dir: Path, stem: str, text: str, provenance: str
                     ) -> tuple[str, str]:
    """Append selective screen OCR cache to native text so extraction reuses the recovery."""
    cache = Path(drug_dir) / "extracted" / f"{stem}_screen_ocr.txt"
    if not cache.is_file():
        return text, provenance
    try:
        ocr = cache.read_text(encoding="utf-8", errors="replace").strip()
    except OSError:
        return text, provenance
    if not ocr or ocr in (text or ""):
        return text, provenance
    joined = "\n\n=== OCR RECOVERED PAGES ===\n".join(
        part for part in ((text or "").strip(), ocr) if part)
    return joined, f"{provenance} + selective screen OCR"


def gather_text(drug_dir: Path, stem: str, pdf_path: Path,
                pdf_backend: str, grobid_url: str) -> tuple[str, str]:
    """Return (text, provenance). Reuse cached GROBID/pdfplumber text when present."""
    # 0. abstract-only source (*_abstract.txt): it IS already text — read it directly.
    # Never hand a .txt to GROBID/pdfplumber (that produced the "[BAD_INPUT_DATA] PDF to
    # XML conversion failed" errors on abstract files).
    if Path(pdf_path).suffix.lower() != ".pdf":
        try:
            txt = Path(pdf_path).read_text(encoding="utf-8", errors="replace").strip()
        except OSError:
            txt = ""
        return txt, f"abstract {Path(pdf_path).name}" if txt else "no abstract text"

    # 1. cached GROBID plain text
    for d in _search_dirs(drug_dir):
        p = d / f"{stem}_extracted.txt"
        if p.is_file():
            txt = p.read_text(encoding="utf-8", errors="replace").strip()
            if txt:
                return _with_screen_ocr(drug_dir, stem, txt, f"cached {p.name}")

    # 2. cached pdfplumber content pages
    pages = _content_pages(drug_dir, stem)
    if pages:
        txt = "\n\n".join(
            f"=== Page {pg.get('page')} ===\n{pg.get('text', '')}" for pg in pages
        ).strip()
        if txt:
            return _with_screen_ocr(drug_dir, stem, txt, f"cached {stem}_content.yaml")

    # 3. extract fresh — GROBID (writes extracted/ cache) with pdfplumber fallback
    if pdf_backend == "grobid" and grobid_available(grobid_url):
        try:
            extracted_dir = drug_dir / "extracted"
            extracted_dir.mkdir(parents=True, exist_ok=True)
            out_path = extract_text(str(pdf_path), grobid_url, str(extracted_dir))
            txt = Path(out_path).read_text(encoding="utf-8", errors="replace").strip()
            if txt:
                return _with_screen_ocr(drug_dir, stem, txt, "GROBID (fresh)")
        except Exception as e:
            print(f"    [text] GROBID failed for {stem} ({e}); using pdfplumber")

    txt = read_pdf_text(pdf_path, "pdfplumber", grobid_url).strip()
    return _with_screen_ocr(drug_dir, stem, txt, "pdfplumber (fresh)")


def gather_tables(drug_dir: Path, stem: str) -> tuple[list[str], str]:
    """Return (table_markdowns, provenance). Reuse cached table JSON / content tables."""
    # 1. dedicated table JSON files (vision or TEI method)
    table_jsons = _find_cached(drug_dir, f"{stem}_table_*.json")
    mds: list[str] = []
    for tj in table_jsons:
        try:
            rec = json.loads(tj.read_text(encoding="utf-8"))
        except (json.JSONDecodeError, OSError):
            continue
        title = rec.get("title") or f"Table {rec.get('table_index', '?')}"
        md = rec.get("markdown") or ""
        if md:
            mds.append(f"{title}\n{md}")
    if mds:
        return mds, f"{len(mds)} cached table JSON file(s)"

    # 2. pdfplumber tables embedded in content pages
    pages = _content_pages(drug_dir, stem)
    if pages:
        for pg in pages:
            for t in pg.get("tables") or []:
                mds.append(f"[Table, page {pg.get('page')}]\n{t}")
        if mds:
            return mds, f"{len(mds)} table(s) from {stem}_content.yaml"

    return [], "no tables found"


def gather_charts(drug_dir: Path, stem: str, pdf_path: Path,
                  vision_backend: str | None, vision_model: str,
                  vision_url: str) -> tuple[list[dict], str]:
    """Return (chart_dicts, provenance). Reuse cached chart_data; only digitise figures NOT
    yet attempted.

    Each figure's vision result is cached as {figure}_chart_data.json — positive (is_chart:
    true) AND negative (is_chart: false) alike. A negative is a real, reusable result: the
    figure was inspected and is not a chart. So once a figure has a chart_data.json it is
    never re-analysed here; only figures with no json get sent to the vision model. This
    stops the whole figure set being re-scanned every run on papers that yield 0 charts."""
    extracted_dir = drug_dir / "extracted"

    def _load_positive() -> list[dict]:
        out: list[dict] = []
        for cj in _find_cached(drug_dir, f"{stem}_figure_*_chart_data.json"):
            try:
                rec = json.loads(cj.read_text(encoding="utf-8"))
            except (json.JSONDecodeError, OSError):
                continue
            if rec.get("is_chart"):
                out.append(rec)
        return out

    def _attempted(fig: Path) -> bool:
        return (extracted_dir / f"{fig.stem}_chart_data.json").is_file()

    figures = _find_cached(drug_dir, f"{stem}_figure_*.png")
    # Every figure already inspected → return cached positives; never re-scan (even the
    # all-negative case, which previously fell through and re-analysed the whole set).
    if figures and all(_attempted(f) for f in figures):
        pos = _load_positive()
        return pos, f"{len(pos)} chart(s) from cache ({len(figures)} figure(s) already inspected)"

    # Need a vision backend to inspect the not-yet-attempted figures.
    if not vision_backend:
        pos = _load_positive()
        return pos, (f"{len(pos)} cached chart(s); "
                     f"{'some figures un-inspected — ' if figures else ''}skipped (no --vision-backend)")

    from pharmacolib.extract.charts import process_image

    extracted_dir.mkdir(parents=True, exist_ok=True)
    if not figures:
        try:
            extract_images(str(pdf_path), str(extracted_dir))
            figures = sorted(extracted_dir.glob(f"{stem}_figure_*.png"))
        except Exception as e:
            return _load_positive(), f"figure extraction failed ({e})"

    charts: list[dict] = []
    n_new = 0
    for fig in figures:
        if _attempted(fig):                 # already inspected in a previous run — reuse
            try:
                rec = json.loads((extracted_dir / f"{fig.stem}_chart_data.json")
                                 .read_text(encoding="utf-8"))
                if rec.get("is_chart"):
                    charts.append(rec)
            except (json.JSONDecodeError, OSError):
                pass
            continue
        try:
            rec = process_image(str(fig), str(extracted_dir), vision_backend,
                                vision_url, vision_model, overwrite=False)
            n_new += 1
            if rec and rec.get("is_chart"):
                charts.append(rec)
        except Exception as e:
            print(f"    [charts] {fig.name} failed: {e}")

    return charts, f"{len(charts)} chart(s) ({n_new} newly digitised, {vision_backend})"


def _chart_summary(chart: dict) -> str:
    """Compact textual summary of a digitised chart for the LLM prompt."""
    parts = [f"Chart: {chart.get('chart_type', '?')}"]
    if chart.get("title"):
        parts.append(f"title={chart['title']}")
    xa, ya = chart.get("x_axis") or {}, chart.get("y_axis") or {}
    if xa:
        parts.append(f"x={xa.get('title')} ({xa.get('unit')})")
    if ya:
        parts.append(f"y={ya.get('title')} ({ya.get('unit')})")
    lines = ["  ".join(p for p in parts if p)]
    for s in chart.get("series") or []:
        pts = s.get("points") or []
        lines.append(f"  series '{s.get('name', '?')}': {len(pts)} points")
    return "\n".join(lines)


def gather_param_lines(drug_dir: Path, stem: str, pdf_path: Path) -> tuple[list[str], str]:
    """Return (param_lines, provenance). Surface numeric PK-parameter rows that GROBID drops.

    Uses cached pdfplumber content if present, otherwise extracts it fresh.  Delegates
    to the canonical extractor in pharmacolib.extract.pdf.
    """
    pages = _content_pages(drug_dir, stem)
    prov = "cached content.yaml"
    if pages is None:
        # Param lines are an ENHANCEMENT — they surface numeric rows GROBID drops. A paper
        # whose PDF is missing or unreadable still has its cached text, tables and abstract,
        # so failing here would throw away a usable paper (and, before the caller was
        # hardened, the entire drug) for a bonus.
        try:
            pages = pdfplumber_pages(pdf_path)
            prov = "pdfplumber (fresh)"
        except Exception as e:
            return [], f"no param lines ({type(e).__name__}: {e})"
    lines = param_lines_from_pages(pages)
    return lines, f"{len(lines)} param line(s) from {prov}"


def build_evidence(
    drug_dir: Path, paper: PaperSource, *,
    pdf_backend: str, grobid_url: str,
    vision_backend: str | None, vision_model: str, vision_url: str,
) -> PaperEvidence:
    """Assemble text + tables + param lines + chart descriptions for one paper."""
    ev = PaperEvidence(stem=paper.stem)

    if not paper.is_pdf:
        ev.text = paper.path.read_text(encoding="utf-8", errors="replace").strip()
        ev.sources["text"] = "abstract .txt"
        return ev

    ev.text, ev.sources["text"] = gather_text(
        drug_dir, paper.stem, paper.path, pdf_backend, grobid_url)
    ev.tables_md, ev.sources["tables"] = gather_tables(drug_dir, paper.stem)
    ev.param_lines, ev.sources["params"] = gather_param_lines(
        drug_dir, paper.stem, paper.path)
    ev.charts, ev.sources["charts"] = gather_charts(
        drug_dir, paper.stem, paper.path, vision_backend, vision_model, vision_url)
    # supplementary-material prose ({stem}_supplement.txt from extract.supplement)
    for d in _search_dirs(drug_dir):
        sp = d / f"{paper.stem}_supplement.txt"
        if sp.is_file():
            ev.supplement_text = sp.read_text(encoding="utf-8", errors="replace").strip()
            if ev.supplement_text:
                ev.sources["supplement"] = f"cached {sp.name}"
            break
    return ev


def evidence_to_prompt(ev: PaperEvidence) -> str:
    """Flatten a PaperEvidence into one prompt string.

    High-value compact blocks (numeric parameter lines, tables, chart summaries)
    come FIRST so they dominate the model's attention and survive truncation; the
    prose text follows and is capped so it cannot drown out the parameter lines.
    """
    blocks: list[str] = []
    if ev.param_lines:
        blocks.append("=== KEY NUMERIC PARAMETER LINES (from table text; may be mangled) ===\n"
                      + "\n".join(ev.param_lines))
    if ev.tables_md:
        blocks.append("=== TABLES ===\n" + "\n\n".join(ev.tables_md))
    if ev.charts:
        blocks.append("=== FIGURES / CHARTS ===\n"
                      + "\n\n".join(_chart_summary(c) for c in ev.charts))
    # Supplementary-material prose often carries the popPK model description / parameter
    # values that aren't in the main text. Capped so it can't drown the structured blocks.
    if ev.supplement_text:
        si = ev.supplement_text[:_SI_TEXT_BUDGET]
        if len(ev.supplement_text) > _SI_TEXT_BUDGET:
            si += "\n[...supplementary text truncated...]"
        blocks.append("=== SUPPLEMENTARY MATERIAL (text) ===\n" + si)

    head = "\n\n".join(blocks)
    # The fitted numeric values live in the parameter lines / tables.  A large prose
    # dump measurably dilutes the model's attention and triggers lazy estimation
    # (observed: CL/F=16, V/F=111 read correctly from compact evidence, but replaced
    # with guesses once 40 KB of prose was added).  So when we have strong structured
    # parameter lines, drop the prose entirely; otherwise include a capped prose window.
    strong_params = len(ev.param_lines) >= 5
    if not strong_params and ev.text:
        text_budget = max(min(PROSE_BUDGET_WITH_PARAMS if ev.tables_md
                              else MAX_EVIDENCE_CHARS - len(head) - 200,
                              MAX_EVIDENCE_CHARS - len(head) - 200), 4000)
        prose = ev.text[:text_budget]
        if len(ev.text) > text_budget:
            prose += "\n[...prose truncated...]"
        blocks.append("=== FULL TEXT (context only; prefer the parameter lines above) ===\n" + prose)

    full = "\n\n".join(b for b in blocks if b)
    if len(full) > MAX_EVIDENCE_CHARS:
        full = full[:MAX_EVIDENCE_CHARS] + f"\n\n[...truncated at {MAX_EVIDENCE_CHARS} chars...]"
    return full


# ── LLM-as-judge ────────────────────────────────────────────────────────────────

_JUDGE_SYSTEM = """\
You are a meticulous pharmacokinetics reviewer.  Another system extracted ONE
population-PK parameter set from a paper.  Compare it to the paper evidence and
rate it honestly.  Do not invent agreement that the evidence does not support.

Score on three axes (integer 0-10):
  groundedness  — are the numeric values actually supported by the paper evidence?
                  (values the paper does not contain must lower this score)
  completeness  — are the key parameters present (n compartments, CL, Vd, absorption)?
  plausibility  — are the values physiologically reasonable for this drug/population?

Then give:
  overall  — a single 0-10 number (your weighted judgement)
  verdict  — one word: accept | revise | reject
  comment  — one short sentence justifying the score

Output EXACTLY these seven lines and NOTHING else — no JSON, no markdown, no extra text:
groundedness: <0-10>
completeness: <0-10>
plausibility: <0-10>
overall: <0-10>
verdict: <accept|revise|reject>
comment: <one sentence>
"""

_JUDGE_EVIDENCE_CHARS = 24000


def _record_for_judge(rec: dict) -> str:
    """Compact single-record rendering for the judge prompt."""
    lines = [
        f"population: {rec.get('pk_description')}",
        f"number_of_compartments: {rec.get('number_of_compartments')}",
        f"clearance: {rec.get('clearance')} {rec.get('clearance_unit')}",
        f"volume_of_distribution: {rec.get('volume_of_distribution')} {rec.get('volume_of_distribution_unit')}",
        f"peripheral_vd: {rec.get('peripheral_vd')}",
        f"central_peripheral_clearance: {rec.get('central_peripheral_clearance')}",
        f"source: {rec.get('source')}",
        f"notes: {rec.get('notes')}",
    ]
    for r in rec.get("routes") or []:
        lines.append(f"route {r.get('administering_route')}: "
                     f"F={r.get('bioavailability')} ka={r.get('ka')} "
                     f"Tlag={r.get('Tlag')} dose={r.get('dose')} {r.get('dose_unit')}")
    return "\n".join(lines)


def _judge_one(backend: Backend, drug: str, source_label: str,
               evidence: str, rec: dict) -> dict | None:
    """Score a single record. Returns a score dict, or None if unparseable."""
    rendered = _record_for_judge(rec)
    user = (
        f'Drug: "{drug}"\nSource: {source_label}\n\n'
        f"=== PAPER EVIDENCE ===\n{evidence}\n=== END ===\n\n"
        f"=== EXTRACTED RECORD TO SCORE ===\n{rendered}\n=== END ===\n\n"
        f"Score this record. Output the seven lines only."
    )
    resp = backend.complete(_JUDGE_SYSTEM, user)
    score = _parse_judge_block(resp)
    if score:
        return score
    # one reformat retry
    user2 = (
        f"Your previous reply was not in the required format:\n\n{resp[:1500]}\n\n"
        f"Reply with EXACTLY these lines and nothing else:\n"
        f"groundedness: <0-10>\ncompleteness: <0-10>\nplausibility: <0-10>\n"
        f"overall: <0-10>\nverdict: <accept|revise|reject>\ncomment: <one sentence>"
    )
    resp2 = backend.complete(_JUDGE_SYSTEM, user2)
    return _parse_judge_block(resp2)


def judge_records(backend: Backend, drug: str, source_label: str,
                  evidence_text: str, records: list[dict]) -> list[dict]:
    """LLM-as-judge: score each record against the evidence (one call per record)."""
    if not records:
        return []
    evidence = evidence_text
    if len(evidence) > _JUDGE_EVIDENCE_CHARS:
        evidence = evidence[:_JUDGE_EVIDENCE_CHARS] + "\n[...truncated...]"
    return [_judge_one(backend, drug, source_label, evidence, rec) for rec in records]


def _parse_judge_block(text: str) -> dict | None:
    """Deterministically parse one judge block into a score dict, or None."""
    f = _parse_block(text.strip())
    if not f or not any(k in f for k in ("overall", "groundedness", "verdict")):
        return None
    return {
        "groundedness": f.get("groundedness"),
        "completeness": f.get("completeness"),
        "plausibility": f.get("plausibility"),
        "overall":      f.get("overall"),
        "verdict":      f.get("verdict"),
        "comment":      f.get("comment") or "",
    }


# ── Orchestration ───────────────────────────────────────────────────────────────

def extract_drug_full(
    backend: Backend,
    drug: str,
    pdir: Path,
    model_id: str, *,
    pdf_backend: str = "grobid",
    grobid_url: str = GROBID_DEFAULT_URL,
    vision_backend: str | None = None,
    vision_model: str = "qwen3-vl:32b",
    vision_url: str | None = None,     # None → caller resolves (follows *ollama_url*)
    judge: bool = True,
    max_papers: int | None = None,
    out_dir: Path | None = None,
    tag: str | None = None,
    force: bool = False,
    only_stems: set[str] | None = None,
) -> tuple[list[dict], list[dict]]:
    """Run the full evidence → extract → judge pipeline for one drug.

    If out_dir/tag are given and a {stem}_pk__{tag}.yaml output already exists for a
    paper, that paper is skipped (no evidence build, no LLM calls) unless force=True.
    *only_stems*, when given, restricts processing to those paper stems (used by the
    popPK-relevance pre-screen to skip irrelevant papers).

    Returns (records, report) where report has one entry per processed paper.
    """
    drug_dir = pdir.parent
    papers = group_papers(pdir)
    if only_stems is not None:
        papers = [p for p in papers if p.stem in only_stems]
    if max_papers:
        papers = papers[:max_papers]
    if not papers:
        print("[extract_full] no readable papers found in", pdir)
        return [], []

    print(f"[extract_full] {len(papers)} paper(s) for {drug}")

    all_records: list[dict] = []
    report: list[dict] = []

    for idx, paper in enumerate(papers, 1):
        print(f"\n[paper {idx}/{len(papers)}] {paper.stem}  "
              f"({'PDF' if paper.is_pdf else 'abstract'}, {paper.size_kb} KB)", flush=True)

        if out_dir and tag and not force:
            existing = out_dir / f"{paper.stem}_pk__{tag}.yaml"
            if existing.is_file():
                print(f"  skip — {existing.name} already exists (use --force to re-run)")
                continue

        ev = build_evidence(
            drug_dir, paper,
            pdf_backend=pdf_backend, grobid_url=grobid_url,
            vision_backend=vision_backend, vision_model=vision_model, vision_url=vision_url,
        )
        print(f"  evidence: text={ev.sources.get('text')}  "
              f"tables={ev.sources.get('tables')}  params={ev.sources.get('params')}  "
              f"charts={ev.sources.get('charts')}")

        evidence_text = evidence_to_prompt(ev)
        records = extract_records_from_text(
            backend, drug, paper.stem, evidence_text, model_id,
            evidence_kind="full-text PDF + tables + figures" if paper.is_pdf else "abstract",
        )

        paper_report = {
            "paper": paper.stem,
            "evidence_sources": ev.sources,
            "n_tables": len(ev.tables_md),
            "n_param_lines": len(ev.param_lines),
            "n_charts": len(ev.charts),
            "n_records": len(records),
        }

        if not records:
            print("  no population-PK records extracted")
            report.append(paper_report)
            continue

        # completeness (deterministic) + LLM-as-judge scores
        judge_scores = judge_records(backend, drug, paper.stem, evidence_text, records) if judge else []
        for j, rec in enumerate(records):
            rec["_source_paper"] = paper.stem
            score, gaps = completeness_score(rec)
            rec["_completeness"] = round(score, 3)
            rec["_gaps"] = gaps
            rec["_judge"] = judge_scores[j] if j < len(judge_scores) else None

        all_records.extend(records)

        for rec in records:
            jd = rec.get("_judge") or {}
            print(f"  · {(rec.get('pk_description') or '?')[:46]:<46} "
                  f"CL={rec.get('clearance')} Vd={rec.get('volume_of_distribution')}  "
                  f"compl={rec['_completeness']:.0%}  "
                  f"judge={jd.get('overall', '—')}/10 {jd.get('verdict', '')}")
        paper_report["judge"] = [
            {"population": r.get("pk_description"), **(r.get("_judge") or {})}
            for r in records
        ]
        report.append(paper_report)

    print(f"\n[extract_full] collected {len(all_records)} record(s) from {len(papers)} paper(s)")
    return all_records, report


# ── Programmatic entry point ────────────────────────────────────────────────────

def _model_tag(backend: str, model_id: str) -> str:
    """Filesystem-safe '{backend}_{model}' tag, e.g. 'local_qwen3_6_35b'."""
    import re
    return re.sub(r"[^a-z0-9]+", "_", f"{backend}_{model_id}".lower()).strip("_")


def extract_full(
    drug: str,
    backend: str = DEFAULT_BACKEND,
    model: str | None = None,
    ollama_url: str = ollama_host(),
    pdf_backend: str = "auto",
    grobid_url: str = GROBID_DEFAULT_URL,
    vision_backend: str | None = None,
    vision_model: str | None = None,   # None → resolve_vision(): follows *model*
    vision_url: str | None = None,     # None → resolve_vision(): follows *ollama_url*
    judge: bool = True,
    max_papers: int | None = None,
    out_dir: str | None = None,
    print_only: bool = False,
    force: bool = False,
    only_stems: set[str] | None = None,
    temperature: float = 0.0,
    seed: int = 1,
) -> tuple[list[dict], list[dict]]:
    """Run the full evidence → extract → judge pipeline for one drug.

    Callable from a notebook / script — e.g. ``extract_full("tolvaptan", backend="ollama")``
    — or via the command line (``main()`` forwards parsed args here).  Each keyword maps
    to the matching CLI flag (``--no-judge`` is ``judge=False``).

    Args:
        drug:           generic name (resolved under knowledgebase/drugs/).
        backend:        LLM backend for extraction/judge: 'ollama' | 'openai' | 'anthropic'.
        model:          model id (defaults per backend via DEFAULT_MODELS).
        ollama_url:     Ollama host for the text backend.
        pdf_backend:    'auto' | 'grobid' | 'pdfplumber' (auto uses GROBID when reachable).
        grobid_url:     GROBID service URL.
        vision_backend: enable figure/chart digitisation with 'ollama'|'claude'|'openai'
                        (None = reuse cached chart_data only).
        vision_model:   vision model id when vision_backend is set.
        vision_url:     Ollama host for the vision backend.
        judge:          run the LLM-as-judge scoring step.
        max_papers:     cap the number of papers processed.
        out_dir:        directory for the per-source output files (default: the drug's
                        pk/ dir, a sibling of papers/).
        print_only:     print results without writing output files.
        force:          re-run and overwrite a paper's pk.yaml even if one already
                        exists for this drug/paper/model (default: skip it).

    Returns:
        (records, report).  Writes one model-tagged YAML file per source paper/abstract to
        pk/{author}_{year}_pk__{backend}_{model}.yaml plus pk/_pk_report__{backend}_{model}.yaml.
    """
    model_id = model or DEFAULT_MODELS[backend]
    # Vision follows the run's model/host unless overridden. Resolved here rather than in each
    # CLI because pk.agent, pk.extract_full and pk.extract_full_set all funnel through this
    # function — one choke point keeps them from drifting apart. vision_backend keeps its own
    # semantics (None is meaningful downstream: it turns figure digitisation off).
    _, vision_model, vision_url = resolve_vision(
        backend=backend, model=model_id, ollama_url=ollama_url,
        vision_backend=vision_backend or DEFAULT_BACKEND,
        vision_model=vision_model, vision_url=vision_url)
    pdir = papers_dir(drug)   # raises FileNotFoundError if the drug has no papers/ dir

    # Vision path (charts/tables) does not go through make_backend; map "local" to the
    # ollama vision backend on the host loopback URL.
    if vision_backend == "local":
        vision_backend, vision_url = "ollama", local_ollama_host()

    if pdf_backend == "auto":
        pdf_backend = "grobid" if grobid_available(grobid_url) else "pdfplumber"
    elif pdf_backend == "grobid" and not grobid_available(grobid_url):
        print(f"[extract_full] GROBID not reachable at {grobid_url}; using pdfplumber")
        pdf_backend = "pdfplumber"

    print(f"# pk.extract_full: drug={drug}  backend={backend}  model={model_id}  "
          f"pdf={pdf_backend}  vision={vision_backend or 'off'}\n# papers: {pdir}")

    backend_obj = make_backend(backend, model_id, ollama_url,
                               temperature=temperature, seed=seed)

    out = Path(out_dir) if out_dir else (pdir.parent / "pk")
    tag = _model_tag(backend, model_id)

    records, report = extract_drug_full(
        backend_obj, drug, pdir, model_id,
        pdf_backend=pdf_backend, grobid_url=grobid_url,
        vision_backend=vision_backend, vision_model=vision_model,
        vision_url=vision_url, judge=judge, max_papers=max_papers,
        out_dir=out, tag=tag, force=force, only_stems=only_stems,
    )

    if not records:
        print("\n[extract_full] No population-PK records extracted.")
        return records, report

    # Stamp every record with the model tag that produced it — carried through even in
    # print_only mode, so callers (e.g. pk.agent's consensus reconciliation) can identify
    # provenance without parsing filenames.
    for r in records:
        r["_model"] = tag

    # Summary table
    print(f"\n{'Paper':<26} {'Population':<34} {'CL':>7} {'Vd':>7}   {'Completeness':>6} {'Judge':>6}")
    print("-" * 90)
    for r in records:
        jd = r.get("_judge") or {}
        paper = (r.get("_source_paper") or "?")[:24]
        pop = (r.get("pk_description") or "?")[:32]
        cl = _fmt3g(r.get("clearance"))
        vd = _fmt3g(r.get("volume_of_distribution"))
        cpl = f"{r.get('_completeness', 0):.0%}"
        jv = f"{jd.get('overall', '—')}"
        print(f"{paper:<26} {pop:<34} {cl:>7} {vd:>7} {cpl:>6} {jv:>6}")

    if not print_only:
        # One YAML file per source paper/abstract, tagged with the model so a later run
        # with a DIFFERENT model produces a NEW file instead of overwriting (benchmarking):
        #   pk/{author}_{year}_pk__{backend}_{model}.yaml
        # A re-run with the SAME model overwrites its own file (idempotent); skipped papers
        # (existing file, no --force) are absent from `records` so they're not rewritten here.
        out.mkdir(parents=True, exist_ok=True)

        from collections import defaultdict
        by_paper: dict[str, list[dict]] = defaultdict(list)
        for r in records:
            by_paper[r.get("_source_paper") or "unknown"].append(r)

        for stem, recs in sorted(by_paper.items()):
            path = out / f"{stem}_pk__{tag}.yaml"
            path.write_text(
                yaml.safe_dump(recs, sort_keys=False, allow_unicode=True), encoding="utf-8")
            print(f"\nwrote {path}  ({len(recs)} record(s))")

        rep_path = out / f"_pk_report__{tag}.yaml"
        rep_path.write_text(
            yaml.safe_dump(report, sort_keys=False, allow_unicode=True), encoding="utf-8")
        print(f"wrote {rep_path}   (per-paper evidence + judge rationale)")

    return records, report


# ── Command-line wrapper ────────────────────────────────────────────────────────

def main() -> None:
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    ap.add_argument("drug", help="drug generic name (resolved under knowledgebase/drugs/)")
    ap.add_argument("--backend", choices=["ollama", "local", "openai", "einfracz", "anthropic", "claudecli"], default=DEFAULT_BACKEND)
    ap.add_argument("--model", help="model id (defaults per backend)")
    ap.add_argument("--ollama-url",
                    default=ollama_host())
    ap.add_argument("--pdf-backend", choices=["auto", "grobid", "pdfplumber"], default="auto")
    ap.add_argument("--grobid-url", default=GROBID_DEFAULT_URL)
    ap.add_argument("--vision-backend", choices=["ollama", "local", "claude", "openai", "einfracz"], default=None,
                    help="enable figure/chart digitisation with this vision backend")
    ap.add_argument("--vision-model", default=None,
                    help="vision model (default: --model)")
    ap.add_argument("--vision-url", default=None,
                    help="vision host (default: --ollama-url)")
    ap.add_argument("--no-judge", action="store_true", help="skip the LLM-as-judge scoring step")
    ap.add_argument("--max-papers", type=int, default=None)
    ap.add_argument("--out-dir", help="output directory (default: the drug's pk/ dir)")
    ap.add_argument("--print-only", action="store_true")
    ap.add_argument("--force", action="store_true",
                    help="re-run and overwrite a paper's pk.yaml even if one already exists "
                         "for this drug/paper/model (default: skip it)")
    args = ap.parse_args()

    try:
        records, _ = extract_full(
            drug=args.drug,
            backend=args.backend,
            model=args.model,
            ollama_url=args.ollama_url,
            pdf_backend=args.pdf_backend,
            grobid_url=args.grobid_url,
            vision_backend=args.vision_backend,
            vision_model=args.vision_model,
            vision_url=args.vision_url,
            judge=not args.no_judge,
            max_papers=args.max_papers,
            out_dir=args.out_dir,
            print_only=args.print_only,
            force=args.force,
        )
    except FileNotFoundError as e:
        ap.error(str(e))

    if not records:
        sys.exit(1)


if __name__ == "__main__":
    main()
