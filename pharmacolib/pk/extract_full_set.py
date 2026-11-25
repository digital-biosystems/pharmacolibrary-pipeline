#!/usr/bin/env python3
"""
pk/extract_full_set.py — run extract_full for every drug in a source set.

Equivalent to calling, for each drug in the set:
    python -m pharmacolib.pk.extract_full {drug} --vision-backend ollama
i.e. it extracts population-PK parameters (evidence → extract → LLM-as-judge) and writes
one file per source paper to each drug's pk/{author}_{year}_pk.yaml.

The drug set is resolved by pharmacolib.paths.resolve_source_dirs, so 'dbs'
tracks the configured drugs-of-interest list (paths.DRUGS_OF_INTEREST).

Usage (CLI):
  python -m pharmacolib.pk.extract_full_set --source dbs
  python -m pharmacolib.pk.extract_full_set --source pgx --model gpt-oss:120b
  python -m pharmacolib.pk.extract_full_set --source atc --no-judge --limit 50

Usage (Python / notebook):
  from pharmacolib.pk.extract_full_set import extract_full_set
  extract_full_set(source="dbs")                       # vision_backend defaults to "ollama"
  extract_full_set(source="pgx", model="gpt-oss:120b")
"""

from __future__ import annotations

from pharmacolib.llm_defaults import ollama_host

from pharmacolib.llm_defaults import DEFAULT_BACKEND
import argparse
import os
import time

from pharmacolib import paths
from pharmacolib.pk.agent import GROBID_DEFAULT_URL
from pharmacolib.pk.extract_full import extract_full


def extract_full_set(
    source: str = "dbs",
    limit: int = 0,
    vision_backend: str | None = DEFAULT_BACKEND,
    **extract_full_kwargs,
) -> dict:
    """Run extract_full() for every drug in *source* ('dbs'|'pgx'|'atc'|'all').

    *vision_backend* defaults to "ollama" (figures/charts digitised by the vision model);
    all other keyword arguments are forwarded to extract_full() unchanged (backend, model,
    ollama_url, pdf_backend, grobid_url, vision_model, vision_url, judge, max_papers, ...).

    Returns {"total","with_records","no_records","errors"}.
    """
    dirs = paths.resolve_source_dirs(source)
    names = [paths.entity_name(d) for d in dirs]
    total = len(names)

    print(f"Source: {source}  ({total} drug(s))  vision-backend={vision_backend or 'off'}")
    if total == 0:
        print(f"No drugs found for source '{source}'.")
        return {"total": 0, "with_records": 0, "no_records": 0, "errors": 0}

    stats = {"total": total, "with_records": 0, "no_records": 0, "errors": 0}
    t0 = time.monotonic()

    for i, name in enumerate(names, 1):
        if limit and (stats["with_records"] + stats["no_records"]) >= limit:
            print(f"\nlimit {limit} reached, stopping.")
            break
        print(f"\n=== [{i}/{total}] extract_full {name} ===", flush=True)
        try:
            records, _ = extract_full(name, vision_backend=vision_backend,
                                      **extract_full_kwargs)
            if records:
                stats["with_records"] += 1
            else:
                stats["no_records"] += 1
        except FileNotFoundError as exc:
            print(f"  [skip] {name}: {exc}", flush=True)
            stats["errors"] += 1
        except Exception as exc:
            print(f"  [ERROR] {name}: {exc}", flush=True)
            stats["errors"] += 1

    elapsed = time.monotonic() - t0
    print(f"\nFinished in {elapsed/3600:.2f}h — "
          f"with_records={stats['with_records']}  no_records={stats['no_records']}  "
          f"errors={stats['errors']}  total={total}")
    return stats


# ── Command-line wrapper ────────────────────────────────────────────────────────

def main() -> None:
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    ap.add_argument("--source", choices=["all", "dbs", "dph", "ddd", "dse", "pgx", "atc", "combinations"],
                    default="dbs", help="Which drug set to process (default: dbs)")
    ap.add_argument("--limit", type=int, default=0, metavar="N",
                    help="Stop after N drugs processed (0 = all)")
    # Forwarded to extract_full():
    ap.add_argument("--backend", choices=["ollama", "local", "openai", "einfracz", "anthropic", "claudecli"], default=DEFAULT_BACKEND)
    ap.add_argument("--model", help="model id (defaults per backend)")
    ap.add_argument("--ollama-url",
                    default=ollama_host())
    ap.add_argument("--pdf-backend", choices=["auto", "grobid", "pdfplumber"], default="auto")
    ap.add_argument("--grobid-url", default=GROBID_DEFAULT_URL)
    ap.add_argument("--vision-backend", choices=["ollama", "local", "claude", "openai", "einfracz"], default=DEFAULT_BACKEND,
                    help="figure/chart digitisation backend (default: ollama)")
    ap.add_argument("--vision-model", default=None,
                    help="vision model (default: --model)")
    ap.add_argument("--vision-url", default=None,
                    help="vision host (default: --ollama-url)")
    ap.add_argument("--no-judge", action="store_true", help="skip the LLM-as-judge scoring step")
    ap.add_argument("--max-papers", type=int, default=None)
    args = ap.parse_args()

    extract_full_set(
        source=args.source,
        limit=args.limit,
        vision_backend=args.vision_backend,
        backend=args.backend,
        model=args.model,
        ollama_url=args.ollama_url,
        pdf_backend=args.pdf_backend,
        grobid_url=args.grobid_url,
        vision_model=args.vision_model,
        vision_url=args.vision_url,
        judge=not args.no_judge,
        max_papers=args.max_papers,
    )


if __name__ == "__main__":
    main()
