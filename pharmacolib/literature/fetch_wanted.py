#!/usr/bin/env python3
"""
literature/fetch_wanted.py — fetch the papers queued in a drug's papers/_wanted_pdfs.yaml
via the FALLBACK_DOWNLOAD_URL resolver.

_wanted_pdfs.yaml lists papers judged likely to contain extractable PK/PD/PGx data whose
full text was NOT downloaded automatically (paywalled / no Open-Access / resolver blocked).
This script retries each of them through the last-resort resolver at FALLBACK_DOWNLOAD_URL/{doi}
(the same one download.try_fallback uses — it accepts a direct PDF or an HTML landing page with
the PDF embedded), saving any hit to papers/{stem}.pdf so a re-run of scholar_agent extracts
from the full text. Papers whose PDF already exists are skipped.

FALLBACK_DOWNLOAD_URL must be set (legal only where you are entitled to the content):
  export FALLBACK_DOWNLOAD_URL=https://your-resolver.example
  python -m pharmacolib.literature.fetch_wanted tolvaptan [--domain pgx] [--limit N] [--force]
"""

from __future__ import annotations

import argparse
import os
import sys
import time
from pathlib import Path

import yaml

from pharmacolib import paths
from pharmacolib.pk.agent import slugify


def fetch_wanted(drug: str, *, domain: str | None = None, limit: int = 0,
                 force: bool = False) -> dict:
    """Try FALLBACK_DOWNLOAD_URL for every paper in the drug's _wanted_pdfs.yaml (optionally
    filtered to *domain* ∈ {poppk,pd,pgx}). Returns a stats dict."""
    # Imported here so the module reads the download-source environment set by the caller.
    from pharmacolib.literature import download as _dl

    # The queue used to be tried against FALLBACK_DOWNLOAD_URL alone, and returned immediately
    # when that was unset — so with no resolver configured the queue was written by the screen
    # and never read by anything. But these entries carry a PMID, a DOI and a title, which is
    # exactly what the ordinary OA chain needs, and the papers are the ones the screen judged
    # MOST likely to hold parameters (arsenic queued Liao 2008, the PBPK source Dede cites).
    # Go through process_article so the full ordered source list applies — Europe PMC,
    # Semantic Scholar, Unpaywall, OpenAlex, publisher-direct, and the resolver last if it is
    # configured — along with the oversize guards and the failed-source memory.

    drug_dir = paths.find_drug_dir(slugify(drug))
    pdir = drug_dir / "papers"
    wf = pdir / "_wanted_pdfs.yaml"
    if not wf.is_file():
        print(f"[fetch_wanted] {drug}: no _wanted_pdfs.yaml — nothing queued.")
        return {"queued": 0, "fetched": 0, "skipped": 0, "failed": 0}
    try:
        data = yaml.safe_load(wf.read_text(encoding="utf-8")) or {}
    except yaml.YAMLError:
        data = {}
    papers = data.get("papers") or []
    if domain:
        papers = [p for p in papers if p.get("domain") == domain]

    print(f"[fetch_wanted] {drug}: {len(papers)} queued paper(s)"
          f"{f' (domain={domain})' if domain else ''}, sources=OA chain")

    # The ordinary download pass ran minutes ago in the same iteration with the same sources,
    # so re-trying a paper whose every recordable source is already in failed_sources only
    # repeats that pass: yesterday's dg logs show 1119 queued / 1119 failed / 0 fetched. A
    # paper is re-tried here only when a recordable source is still untried, or when its last
    # attempt (the metadata file's mtime — _write_metadata refreshes it on every retry) is
    # older than PK_WANTED_RETRY_HOURS, which is when a transient miss or a newly enabled
    # opt-in source (publisher-direct, CORE, the resolver) is worth another look.
    retry_after = float(os.environ.get("PK_WANTED_RETRY_HOURS", "24") or 24) * 3600
    recordable = {"europepmc", "semantic_scholar", "unpaywall", "openalex"}
    if getattr(_dl, "_CORE_KEY", ""):
        recordable.add("core")

    stats = {"queued": len(papers), "fetched": 0, "skipped": 0, "no_doi": 0, "failed": 0,
             "exhausted": 0}
    for i, p in enumerate(papers, 1):
        if limit and stats["fetched"] >= limit:
            break
        stem = p.get("stem") or ""
        doi = (p.get("doi") or "").strip()
        pdf_path = pdir / f"{stem}.pdf"
        tag = f"[{p.get('domain', '?')}] {stem}"
        if pdf_path.is_file() and not force:
            print(f"  [{i}/{len(papers)}] {tag}: PDF already present — skip")
            stats["skipped"] += 1
            continue
        meta_path = pdir / f"{stem}_metadata.yaml"
        if meta_path.is_file() and not force:
            try:
                failed = set((yaml.safe_load(meta_path.read_text(encoding="utf-8")) or {}
                              ).get("failed_sources") or [])
                fresh = (time.time() - meta_path.stat().st_mtime) < retry_after
            except (OSError, yaml.YAMLError):
                failed, fresh = set(), False
            if fresh and not (recordable - failed):
                stats["exhausted"] += 1
                continue
        if not doi and not str(p.get("pmid") or "").strip():
            print(f"  [{i}/{len(papers)}] {tag}: no DOI or PMID — nothing to resolve")
            stats["no_doi"] += 1
            continue
        article = {k: p.get(k) for k in ("pmid", "doi", "title", "authors", "year", "journal",
                                         "abstract") if p.get(k)}
        try:
            outcome = _dl.process_article(article, pdir, force=bool(force))
        except Exception as e:
            print(f"  [{i}/{len(papers)}] {tag}: error ({type(e).__name__}: {e})")
            stats["failed"] += 1
            continue
        if str(outcome).startswith("pdf_"):
            print(f"  [{i}/{len(papers)}] {tag}: FETCHED via {str(outcome)[4:]}")
            stats["fetched"] += 1
        else:
            print(f"  [{i}/{len(papers)}] {tag}: {outcome} (doi={doi or '-'})")
            stats["failed"] += 1

    print(f"[fetch_wanted] {drug}: fetched={stats['fetched']} skipped={stats['skipped']} "
          f"no_doi={stats['no_doi']} failed={stats['failed']} "
          f"exhausted={stats['exhausted']} (all OA sources failed <"
          f"{retry_after / 3600:g}h ago, not re-tried) / queued={stats['queued']}")
    if stats["fetched"]:
        print(f"[fetch_wanted] {drug}: re-run scholar_agent (e.g. --no-pk to redo PD/PGx) to "
              f"extract from the {stats['fetched']} newly-fetched paper(s).")
    # Drop every entry that now has a PDF on disk — includes papers this run just fetched,
    # plus any that arrived by some other route (a separate download() run, a manual drop-in)
    # since the queue was last touched. Without this, _wanted_pdfs.yaml keeps recommending a
    # manual institutional-access fetch for a paper already sitting in papers/.
    from pharmacolib.pk.scholar_agent import prune_wanted_pdfs
    prune_wanted_pdfs(drug)
    return stats


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("drug", help="drug generic name (resolved to knowledgebase/drugs/drug_<slug>)")
    ap.add_argument("--domain", choices=["poppk", "pd", "pgx"],
                    help="only fetch queued papers of this domain")
    ap.add_argument("--limit", type=int, default=0, help="stop after N successful fetches")
    ap.add_argument("--force", action="store_true", help="re-download even if a PDF exists")
    args = ap.parse_args()
    stats = fetch_wanted(args.drug, domain=args.domain, limit=args.limit, force=args.force)
    sys.exit(0 if stats.get("fetched") or not stats.get("error") else 1)


if __name__ == "__main__":
    main()
