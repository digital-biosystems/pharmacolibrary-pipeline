#!/usr/bin/env python3
"""
pk/orchestrate.py — the pipeline conductor: run scholar → engineer → reviewer for each drug
in a source set, and RENDER a docsify model card after each stage.

Per drug the sequence is:
    scholar_agent_extract(drug)   → render   (stub: scholar output, engineer/reviewer pending)
    engineer_agent_create(drug)   → render   (+ built model / simulation)
    reviewer_agent_review(drug)   → render   (+ review status / scores)

Render is a first-class stage (export.model_cards.build_card, idempotent — writes only changed
files), so the card fills in as each agent finishes; a later re-run that extracts a NEW model
re-renders it automatically in the same pass. Every stage is guarded: a failed or unavailable
stage (e.g. no OpenModelica for the engineer) never aborts the drug — the card just renders
with whatever exists. One process ⇒ one log, one token/time tally, one resume point.

The Neo4j graph (export.graph_sync) is written by the engineer; the reviewer never writes it,
so the conductor syncs once more after the reviewer to bring its verdicts in. --no-graph skips
both.

Usage:
  python -m pharmacolib.pk.orchestrate --source dbs [--refresh-papers] [--cached-only]
  python -m pharmacolib.pk.orchestrate --drug allopurinol --no-engineer
  python -m pharmacolib.pk.orchestrate --source dph --start-from metformin
"""
from __future__ import annotations

from pharmacolib.llm_defaults import ollama_host

from pharmacolib.llm_defaults import DEFAULT_BACKEND
import argparse
import os
import time
from datetime import datetime

from pharmacolib import paths
from pharmacolib.pk.agent import GROBID_DEFAULT_URL


def _ts() -> str:
    return datetime.now().strftime("[%Y-%m-%d %H:%M:%S]")


def _render(drug: str) -> None:
    """Render/refresh the drug's model card — never aborts the run."""
    from pharmacolib.export import model_cards
    r = model_cards.build_card_safe(drug)
    if r is not None:
        n = len(r.get("written", []))
        print(f"{_ts()} [orchestrate] {drug}: card {'updated ('+str(n)+' file(s))' if n else 'unchanged'}",
              flush=True)


def orchestrate_drug(drug: str, *, backend: str = DEFAULT_BACKEND, model: str | None = None,
                     ollama_url: str = ollama_host(),
                     grobid_url: str = GROBID_DEFAULT_URL,
                     do_scholar: bool = True, do_engineer: bool = True,
                     do_reviewer: bool = True, do_render: bool = True,
                     do_graph: bool = True,
                     refresh_papers: bool = False, cached_only: bool = False,
                     force: bool = False, tolerance: float = 0.25) -> dict:
    """Run the scholar→engineer→reviewer→render sequence for one drug. Each stage guarded."""
    outcome = {"scholar": None, "engineer": None, "reviewer": None, "errors": []}

    def _stage(name: str, fn):
        try:
            return fn()
        except Exception as e:                                   # noqa: BLE001
            outcome["errors"].append(f"{name}: {type(e).__name__}: {e}")
            print(f"{_ts()} [orchestrate] {drug}: {name} FAILED ({type(e).__name__}: {e}) "
                  f"— continuing", flush=True)
            return None

    if do_scholar:
        print(f"{_ts()} [orchestrate] {drug}: scholar ...", flush=True)
        from pharmacolib.pk.scholar_agent import scholar_agent_extract
        outcome["scholar"] = _stage("scholar", lambda: scholar_agent_extract(
            drug, backend=backend, model=model, ollama_url=ollama_url, grobid_url=grobid_url,
            do_refresh=refresh_papers, cached_only=cached_only, force=force))
        if do_render:
            _render(drug)                                        # stub

    if do_engineer:
        print(f"{_ts()} [orchestrate] {drug}: engineer ...", flush=True)
        from pharmacolib.pk.engineer_agent import engineer_agent_create
        outcome["engineer"] = _stage("engineer", lambda: engineer_agent_create(
            drug, force=force, graph=do_graph))       # deterministic — no backend/model (O4)
        if do_render:
            _render(drug)                                        # + engineer

    if do_reviewer:
        print(f"{_ts()} [orchestrate] {drug}: reviewer ...", flush=True)
        from pharmacolib.pk.reviewer_agent import reviewer_agent_review
        outcome["reviewer"] = _stage("reviewer", lambda: reviewer_agent_review(
            drug, backend=backend, model=model, ollama_url=ollama_url,
            tolerance=tolerance, force=force))
        if do_render:
            _render(drug)                                        # + reviewer
        if do_graph:
            from pharmacolib.export.graph_sync import sync_drug_safe
            sync_drug_safe(drug)                                 # + review verdicts

    # Render-only invocation (all agents skipped) still produces/refreshes the card.
    if do_render and not (do_scholar or do_engineer or do_reviewer):
        _render(drug)

    return outcome


def orchestrate(*, source: str = "dbs", drug: str | None = None,
                start_from: str | None = None, start_index: int = 0, limit: int = 0,
                **drug_kwargs) -> dict:
    """Run the conductor over a drug set (or a single --drug)."""
    if drug:
        dirs = [paths.find_drug_dir(drug)]
    else:
        dirs = paths.resolve_source_dirs(source=source)
        if start_from:
            target = f"drug_{start_from}"
            dirs = [d for d in dirs if d.name >= target]
        if start_index > 1:
            dirs = dirs[start_index - 1:]
    if limit:
        dirs = dirs[:limit]

    print(f"{_ts()} Orchestrating {len(dirs)} drug(s)  "
          f"(scholar={drug_kwargs.get('do_scholar', True)} "
          f"engineer={drug_kwargs.get('do_engineer', True)} "
          f"reviewer={drug_kwargs.get('do_reviewer', True)} "
          f"render={drug_kwargs.get('do_render', True)})", flush=True)

    t0 = time.monotonic()
    stats = {"drugs": 0, "errors": 0}
    for i, d in enumerate(dirs, 1):
        name = d.name[len("drug_"):]
        print(f"\n{_ts()} === [{i}/{len(dirs)}] {name} ===", flush=True)
        res = orchestrate_drug(name, **drug_kwargs)
        stats["drugs"] += 1
        stats["errors"] += len(res["errors"])

    elapsed = time.monotonic() - t0
    print(f"\n{_ts()} Orchestration finished in {elapsed/3600:.2f}h — "
          f"{stats['drugs']} drug(s), {stats['errors']} stage error(s)")
    # Whole-run LLM token spend (reuses the agent token accountant).
    try:
        from pharmacolib.pk import agent as _agent
        tu = _agent.token_usage_all()
        if tu["total"]["calls"]:
            t = tu["total"]
            print(f"{_ts()} TOKENS TOTAL: in={t['in']} out={t['out']} "
                  f"total={t['in'] + t['out']} calls={t['calls']}")
    except Exception:
        pass
    return stats


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--source", default="dbs",
                    choices=["all", "dbs", "dph", "ddd", "dse", "pgx", "pgx_only", "atc", "combinations"])
    ap.add_argument("--drug", help="orchestrate just this drug (overrides --source)")
    ap.add_argument("--start-from", metavar="NAME")
    ap.add_argument("--start-index", type=int, default=0)
    ap.add_argument("--limit", type=int, default=0)
    ap.add_argument("--backend", default=DEFAULT_BACKEND)
    ap.add_argument("--model", default=None)
    ap.add_argument("--ollama-url",
                    default=ollama_host())
    ap.add_argument("--refresh-papers", action="store_true")
    ap.add_argument("--cached-only", action="store_true")
    ap.add_argument("--force", action="store_true")
    ap.add_argument("--tolerance", type=float, default=0.25)
    ap.add_argument("--no-scholar", action="store_true")
    ap.add_argument("--no-engineer", action="store_true")
    ap.add_argument("--no-reviewer", action="store_true")
    ap.add_argument("--no-render", action="store_true")
    ap.add_argument("--no-graph", action="store_true",
                    help="do not sync the Neo4j graph after the engineer and the reviewer")
    args = ap.parse_args()

    orchestrate(
        source=args.source, drug=args.drug, start_from=args.start_from,
        start_index=args.start_index, limit=args.limit,
        backend=args.backend, model=args.model, ollama_url=args.ollama_url,
        do_scholar=not args.no_scholar, do_engineer=not args.no_engineer,
        do_reviewer=not args.no_reviewer, do_render=not args.no_render,
        do_graph=not args.no_graph,
        refresh_papers=args.refresh_papers, cached_only=args.cached_only,
        force=args.force, tolerance=args.tolerance)


if __name__ == "__main__":
    main()
