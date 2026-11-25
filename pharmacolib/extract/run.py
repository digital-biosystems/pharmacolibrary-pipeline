#!/usr/bin/env python3
"""
extract/run.py — batch document extraction for a set of drugs.

Extracts, drug by drug, the artifacts the downstream PK steps consume:
  - full text   (GROBID → pdfplumber)         → extracted/{stem}_extracted.txt (+ .tei.xml)
  - figures     (pdfimages)                   → extracted/{stem}_figure_{N}.png
  - tables      (GROBID TEI or vision LLM)    → extracted/{stem}_table_{N}.json (+ .md)
  - charts      (vision LLM)                  → extracted/{stem}_figure_{N}_chart_data.json

It mirrors fetch_pubmed() / download(): one call processes a whole source set, so the
notebook stays a single line and all directory traversal lives here.  Reuses the
per-PDF / per-image functions in pharmacolib.extract.{pdf,tables,charts}.

Usage (CLI):
  python -m pharmacolib.extract.run --source dbs
  python -m pharmacolib.extract.run --source pgx --table-method vision
  python -m pharmacolib.extract.run --drug tolvaptan --no-charts

Usage (Python / notebook):
  from pharmacolib.extract.run import extract_documents
  extract_documents(source="dbs")
"""

from __future__ import annotations

from pharmacolib.llm_defaults import local_ollama_host, ollama_host

from pharmacolib.llm_defaults import DEFAULT_BACKEND
import argparse
import time
from pathlib import Path

from pharmacolib import paths
from pharmacolib.extract import pdf as pdf_mod
from pharmacolib.extract import tables as tables_mod
from pharmacolib.extract import charts as charts_mod

GROBID_DEFAULT_URL   = pdf_mod.GROBID_DEFAULT_URL
OLLAMA_DEFAULT_URL   = ollama_host()
OLLAMA_DEFAULT_MODEL = "qwen3.6:27b-q8_0"   # vision-capable; used for tables (vision) and charts


def extract_drug(
    drug_dir: Path, *,
    grobid_url: str,
    do_text: bool, do_figures: bool, do_tables: bool, do_charts: bool,
    table_method: str, vision_backend: str, ollama_url: str, ollama_model: str,
    overwrite: bool,
    only_stems: set[str] | None = None,
) -> dict:
    """Extract text/figures/tables/charts for every PDF of one drug.

    *only_stems*, when given, limits extraction to those PDF stems (the popPK-relevance
    pre-screen passes the relevant subset so irrelevant papers skip the expensive
    figure/table/chart digitisation)."""
    papers    = drug_dir / "papers"
    extracted = drug_dir / "extracted"
    stats = {"pdfs": 0, "tables": 0, "charts": 0}

    pdfs = sorted(papers.glob("*.pdf")) if papers.is_dir() else []
    if only_stems is not None:
        pdfs = [p for p in pdfs if p.stem in only_stems]
    if not pdfs:
        return stats
    extracted.mkdir(parents=True, exist_ok=True)

    for pdf_path in pdfs:
        stats["pdfs"] += 1
        if do_text or do_figures:
            pdf_mod.process_pdf(str(pdf_path), str(extracted), grobid_url,
                                text_only=not do_figures, images_only=not do_text,
                                overwrite=overwrite)
        if do_tables:
            stats["tables"] += tables_mod.process_pdf(
                str(pdf_path), str(extracted), str(extracted),
                table_method, vision_backend, ollama_url, ollama_model, overwrite)

    if do_charts:
        for png in sorted(extracted.glob("*_figure_*.png")):
            if png.name.endswith("_chart_data.png"):
                continue
            # figures are named {stem}_figure_{N}.png — only digitise those belonging to
            # the whitelisted papers (the chart step globs the shared extracted/ dir,
            # which also holds figures from other/previously-processed papers).
            if only_stems is not None and png.name.rsplit("_figure_", 1)[0] not in only_stems:
                continue
            # Per-figure isolation: a vision-model failure on ONE figure (e.g. an empty
            # response after over-thinking) must not abort the whole drug's chart pass.
            try:
                rec = charts_mod.process_image(str(png), str(extracted), vision_backend,
                                               ollama_url, ollama_model, overwrite)
            except Exception as exc:
                print(f"  [WARN] chart digitisation failed for {png.name} ({exc}); skipping",
                      flush=True)
                continue
            if rec and rec.get("is_chart"):
                stats["charts"] += 1
    return stats


def extract_documents(
    source: str = "dbs",
    drug: str | None = None,
    limit: int = 0,
    force: bool = False,
    grobid_url: str = GROBID_DEFAULT_URL,
    text: bool = True,
    figures: bool = True,
    tables: bool = True,
    charts: bool = True,
    table_method: str = "tei",
    vision_backend: str = DEFAULT_BACKEND,
    # None (not the constant) so a caller that forgot to thread its own model is VISIBLE: the
    # body falls back to OLLAMA_DEFAULT_MODEL and says so. Silently substituting the module
    # default is how a run launched with --model X ended up digitising figures with
    # qwen3.6:27b-q8_0 and reporting two models in its token summary.
    ollama_url: str | None = None,
    ollama_model: str | None = None,
    only_stems: set[str] | None = None,
) -> dict:
    """Extract full text, figures, tables and charts for a set of drugs, drug by drug.

    Callable from a notebook / script — e.g. ``extract_documents(source="dbs")`` — or via
    the command line (``main()`` forwards parsed args here).

    Args:
        source:        'all' | 'dbs' | 'pgx' | 'atc' | 'combinations' (ignored if *drug* set).
        drug:          process only drug_{drug}.
        limit:         stop after N drugs processed (0 = all).
        force:         re-extract artifacts that already exist (overwrite).
        grobid_url:    GROBID service URL (text + TEI tables; falls back to pdfplumber).
        text/figures/tables/charts: toggle each extraction step.
        table_method:  'tei' (fast, GROBID TEI) or 'vision' (render pages → vision LLM).
        vision_backend: vision backend for tables(vision)/charts: 'ollama'|'claude'|'openai'.
        ollama_url / ollama_model: vision model host + name (qwen3.6:27b is vision-capable).

    Returns:
        {"drugs","pdfs","tables","charts","errors"}.
    """
    # Fall back to the module defaults, but SAY SO — an unthreaded model means the figures are
    # digitised by a different model than the rest of the run, which invalidates any benchmark.
    if ollama_model is None:
        ollama_model = OLLAMA_DEFAULT_MODEL
        print(f"[extract] no vision model passed — falling back to {OLLAMA_DEFAULT_MODEL!r}; "
              f"pass ollama_model= to keep one model across the run")
    if ollama_url is None:
        ollama_url = OLLAMA_DEFAULT_URL

    # "local" = ollama vision backend on the host loopback URL.
    if vision_backend == "local":
        vision_backend, ollama_url = "ollama", local_ollama_host()

    dirs = paths.resolve_source_dirs(source, drug)
    dirs = [d for d in dirs if (d / "papers").is_dir() and any((d / "papers").glob("*.pdf"))]
    print(f"Source: {source}  ({len(dirs)} drug(s) with PDFs)\n")

    totals = {"drugs": 0, "pdfs": 0, "tables": 0, "charts": 0, "errors": 0}
    t0 = time.monotonic()

    for drug_dir in dirs:
        if limit and totals["drugs"] >= limit:
            print(f"\nlimit {limit} reached, stopping.")
            break
        name = paths.entity_name(drug_dir)
        try:
            s = extract_drug(
                drug_dir, grobid_url=grobid_url,
                do_text=text, do_figures=figures, do_tables=tables, do_charts=charts,
                table_method=table_method, vision_backend=vision_backend,
                ollama_url=ollama_url, ollama_model=ollama_model, overwrite=force,
                only_stems=only_stems)
        except Exception as exc:
            print(f"  [ERROR] {name}: {exc}", flush=True)
            totals["errors"] += 1
            continue
        # Supplementary-material tables → extracted/{stem}_table_S*.json (same evidence
        # the PK extractor reads). Best-effort; never fails the drug.
        if tables:
            try:
                from pharmacolib.extract.supplement import extract_supplement_tables
                ss = extract_supplement_tables(drug_dir, overwrite=force, only_stems=only_stems)
                s["tables"] += ss["tables"]
            except Exception as exc:
                print(f"  [WARN] {name}: supplement extraction failed: {exc}", flush=True)
        totals["drugs"] += 1
        for k in ("pdfs", "tables", "charts"):
            totals[k] += s[k]
        elapsed = time.monotonic() - t0
        print(f"  [{totals['drugs']:4d}] {name:<40s}  "
              f"pdfs={s['pdfs']}  tables={s['tables']}  charts={s['charts']}  "
              f"{elapsed/60:.1f}m", flush=True)

    elapsed = time.monotonic() - t0
    print(f"\nFinished in {elapsed/3600:.2f}h — "
          f"drugs={totals['drugs']}  pdfs={totals['pdfs']}  tables={totals['tables']}  "
          f"charts={totals['charts']}  errors={totals['errors']}")
    return totals


# ── Command-line wrapper ────────────────────────────────────────────────────────

def main() -> None:
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    ap.add_argument("--source", choices=["all", "dbs", "dph", "ddd", "dse", "pgx", "atc", "combinations"],
                    default="dbs", help="Which drug set to process (default: dbs)")
    ap.add_argument("--drug", metavar="NAME", help="Process only drug_{NAME}")
    ap.add_argument("--limit", type=int, default=0, metavar="N",
                    help="Stop after N drugs processed (0 = all)")
    ap.add_argument("--force", action="store_true", help="Re-extract existing artifacts")
    ap.add_argument("--grobid-url", default=GROBID_DEFAULT_URL)
    ap.add_argument("--no-text",    action="store_true", help="Skip full-text extraction")
    ap.add_argument("--no-figures", action="store_true", help="Skip figure extraction")
    ap.add_argument("--no-tables",  action="store_true", help="Skip table extraction")
    ap.add_argument("--no-charts",  action="store_true", help="Skip chart digitization")
    ap.add_argument("--table-method", choices=["tei", "vision"], default="tei",
                    help="Table extraction method (default: tei)")
    ap.add_argument("--vision-backend", choices=["ollama", "local", "claude", "openai", "einfracz"], default=DEFAULT_BACKEND)
    ap.add_argument("--ollama-url", default=OLLAMA_DEFAULT_URL)
    ap.add_argument("--ollama-model", default=OLLAMA_DEFAULT_MODEL,
                    help=f"Vision model for tables(vision)/charts (default: {OLLAMA_DEFAULT_MODEL})")
    args = ap.parse_args()

    extract_documents(
        source=args.source,
        drug=args.drug,
        limit=args.limit,
        force=args.force,
        grobid_url=args.grobid_url,
        text=not args.no_text,
        figures=not args.no_figures,
        tables=not args.no_tables,
        charts=not args.no_charts,
        table_method=args.table_method,
        vision_backend=args.vision_backend,
        ollama_url=args.ollama_url,
        ollama_model=args.ollama_model,
    )


if __name__ == "__main__":
    main()
