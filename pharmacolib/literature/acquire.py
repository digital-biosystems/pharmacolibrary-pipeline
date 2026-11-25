#!/usr/bin/env python3
"""
literature/acquire.py — SEARCH + DOWNLOAD only (no screen / extract / PK steps).

Convenience wrapper that runs just the first two stages of the pipeline for a drug set:

  1. PubMed search  (fetch_pubmed)  — writes papers/pubmed_results.yaml.
     SKIPPED per drug when that file already exists ("if not yet run"), unless --force.
  2. Full-text download (download)  — Semantic Scholar → Unpaywall → Europe PMC →
     OpenAlex → fallback → metadata-only, into papers/{stem}.pdf. Existing PDFs are kept;
     papers a prior relevance screen scored irrelevant are skipped (see --include-irrelevant).

None of the scholar_agent steps (relevance screen, figure/table/chart extraction, PK
parameter extraction, judging) run — this is purely "search the literature and fetch the
papers", e.g. to pre-populate PDFs on a host that has fallback-resolver access before
extraction is done elsewhere.

Usage:
  python -m pharmacolib.literature.acquire --source dbs
  python -m pharmacolib.literature.acquire --drug remdesivir
  python -m pharmacolib.literature.acquire --source dbs --force \
      --ncbi-key $NCBI_KEY --s2-key $S2_KEY

Python:
  from pharmacolib.literature.acquire import acquire
  acquire(source="dbs")
"""

from __future__ import annotations

import argparse

from pharmacolib.literature.fetch_pubmed import DEFAULT_MAX_RESULTS, fetch_pubmed
from pharmacolib.literature.download import (
    download, RELEVANCE_THRESHOLD_DEFAULT)


def acquire(
    source: str = "dbs",
    drug: str | None = None,
    *,
    limit: int = 0,
    force: bool = False,
    max_results: int = DEFAULT_MAX_RESULTS,
    ncbi_key: str | None = None,
    s2_key: str | None = None,
    start_from: str | None = None,
    supplement: bool = True,
    prune: bool = False,
    dry_run: bool = False,
    include_irrelevant: bool = False,
    relevance_threshold: int = RELEVANCE_THRESHOLD_DEFAULT,
) -> dict:
    """Run PubMed search (skip-if-done) then full-text download for *source*/*drug* — and
    nothing else. Returns {"search": {...}, "download": {...}}."""
    print("=== 1/2  PubMed search  (per-drug skip if pubmed_results.yaml exists"
          + (", overwriting with --force" if force else "") + ") ===", flush=True)
    search = fetch_pubmed(source=source, drug=drug, limit=limit, force=force,
                          max_results=max_results, ncbi_key=ncbi_key, start_from=start_from)
    print(f"search: {search}\n", flush=True)

    print("=== 2/2  Full-text download  (Semantic Scholar → Unpaywall → Europe PMC → "
          "OpenAlex → fallback) ===", flush=True)
    dl = download(source=source, drug=drug, limit=limit, force=force, s2_key=s2_key,
                  start_from=start_from, prune=prune, dry_run=dry_run, supplement=supplement,
                  respect_relevance=not include_irrelevant,
                  relevance_threshold=relevance_threshold)
    print(f"download: {dl}", flush=True)
    return {"search": search, "download": dl}


def main() -> None:
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--source", choices=["all", "dbs", "dph", "ddd", "dse", "pgx", "atc", "combinations"],
                    default="dbs", help="Drug set (default: dbs); ignored when --drug given")
    ap.add_argument("--drug", metavar="NAME", help="Process only drug_{NAME}")
    ap.add_argument("--limit", type=int, default=0, metavar="N",
                    help="Stop after N drugs (0 = all)")
    ap.add_argument("--force", action="store_true",
                    help="Re-run the search even if pubmed_results.yaml exists, and "
                         "re-download existing PDFs")
    ap.add_argument("--max-results", type=int, default=DEFAULT_MAX_RESULTS,
                    help=f"Articles fetched per PubMed query (default {DEFAULT_MAX_RESULTS})")
    ap.add_argument("--ncbi-key", help="NCBI eUtils API key (raises the PubMed rate limit)")
    ap.add_argument("--s2-key", help="Semantic Scholar API key (raises the rate limit)")
    ap.add_argument("--start-from", metavar="NAME",
                    help="Resume: skip drug dirs sorting before drug_{NAME}")
    ap.add_argument("--no-supplement", action="store_true",
                    help="Do not download supplementary material")
    ap.add_argument("--prune", action="store_true",
                    help="Delete downloaded papers not present in pubmed_results.yaml")
    ap.add_argument("--dry-run", action="store_true",
                    help="With --prune: preview deletions without removing")
    ap.add_argument("--include-irrelevant", action="store_true",
                    help="Do NOT skip papers a prior relevance screen scored irrelevant")
    ap.add_argument("--relevance-threshold", type=int, default=RELEVANCE_THRESHOLD_DEFAULT,
                    help=f"Score below which a screened paper is skipped "
                         f"(default {RELEVANCE_THRESHOLD_DEFAULT})")
    args = ap.parse_args()

    acquire(source=args.source, drug=args.drug, limit=args.limit, force=args.force,
            max_results=args.max_results, ncbi_key=args.ncbi_key, s2_key=args.s2_key,
            start_from=args.start_from, supplement=not args.no_supplement,
            prune=args.prune, dry_run=args.dry_run,
            include_irrelevant=args.include_irrelevant,
            relevance_threshold=args.relevance_threshold)


if __name__ == "__main__":
    main()
