#!/usr/bin/env python3
"""
export/model_cards.py — the reusable drug-model-card renderer.

Thin package-level surface over the deterministic docsify renderer in the repo-root docs.py:
reads a drug's KB artifacts (scholar _interpretv2/_validatev2, engineer .mo/.deviation/sim,
reviewer _reviewv2) and writes a docsify-servable markdown card tree under docs/drugs/. The
card renders whatever exists — scholar-only output is a valid stub (engineer/reviewer sections
show as pending), and a later engineer/reviewer pass just re-renders with more filled in. So
the orchestrator can call build_card(drug) after EACH agent to get the stub → fill progression,
and docs.py's build_all() renders every drug in the KB that has a usable model — both go through
the exact same per-drug renderer, so their output is byte-identical.

  from pharmacolib.export.model_cards import build_card, build_all
  build_card("allopurinol")                 # one drug (idempotent; writes only on change)
  build_all(source="dbs")                   # every dbs drug with an extracted model

CLI:
  python -m pharmacolib.export.model_cards --drug allopurinol
  python -m pharmacolib.export.model_cards --source dbs
  python -m pharmacolib.export.model_cards --all
"""
from __future__ import annotations

import argparse
import importlib.util
from pathlib import Path

from pharmacolib import paths

# Load the repo-root docs.py by path (it is not part of the package tree). Loading by explicit
# path avoids depending on the repo root being on sys.path.
_docs_path = paths.REPO_ROOT / "docs.py"
_spec = importlib.util.spec_from_file_location("pharmacolib_docs_renderer", _docs_path)
_docs = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(_docs)                                   # type: ignore[union-attr]

_DEFAULT_DOCS = paths.docs_dir()
_DEFAULT_KB = paths.KB


def build_card(drug: str, *, docs_dir: Path | None = None, kb_dir: Path | None = None,
               force: bool = False) -> dict:
    """Render (or refresh) one drug's model card. Idempotent — writes only changed files."""
    return _docs.build_docs(drug, docs_dir=Path(docs_dir or _DEFAULT_DOCS),
                            kb_dir=Path(kb_dir or _DEFAULT_KB), force=force)


def build_all(*, source: str | None = None, drugs: list[str] | None = None,
              docs_dir: Path | None = None, kb_dir: Path | None = None,
              force: bool = False, clean: bool = False) -> dict:
    """Render cards for every KB drug (or a *source* set / explicit *drugs*) with a usable model."""
    return _docs.build_all(source=source, drugs=drugs,
                           docs_dir=Path(docs_dir or _DEFAULT_DOCS),
                           kb_dir=Path(kb_dir or _DEFAULT_KB), force=force, clean=clean)


def build_card_safe(drug: str, **kw) -> dict | None:
    """build_card that never raises — for a pipeline/orchestrator render step that must not
    abort the run if card rendering hits a bad artifact. Returns None on failure."""
    try:
        return build_card(drug, **kw)
    except Exception as e:                                       # noqa: BLE001
        print(f"[model_cards] render skipped for {drug!r} ({type(e).__name__}: {e})", flush=True)
        return None


def main() -> None:
    ap = argparse.ArgumentParser(description="Render drug-model cards (docsify markdown) from the KB.")
    ap.add_argument("--drug", help="render just this drug")
    ap.add_argument("--source", help="render a drug set (all|dbs|dph|pgx|pgx_only|atc|combinations)")
    ap.add_argument("--all", action="store_true", help="render every drug with an extracted model")
    ap.add_argument("--docs-dir", type=Path, default=None)
    ap.add_argument("--kb-dir", type=Path, default=None)
    ap.add_argument("--force", action="store_true")
    ap.add_argument("--clean", action="store_true",
                    help="remove generated drug cards and reset generated navigation/index")
    args = ap.parse_args()
    if args.drug:
        r = build_card(args.drug, docs_dir=args.docs_dir, kb_dir=args.kb_dir, force=args.force)
        print(f"[model_cards] {args.drug}: {len(r['written'])} file(s) written, "
              f"{len(r['skipped'])} unchanged")
    elif args.all or args.source:
        build_all(source=(args.source or None), docs_dir=args.docs_dir,
                  kb_dir=args.kb_dir, force=args.force, clean=args.clean)
    else:
        ap.error("give --drug, --source, or --all")


if __name__ == "__main__":
    main()
