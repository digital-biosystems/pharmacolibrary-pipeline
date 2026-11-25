#!/usr/bin/env python3
"""
pk/reviewer_agent_set.py — run reviewer_agent over a whole set, the way
scholar_agent_set and engineer_agent_set do for their agents.

The reviewer was single-drug only, so it had been run on 5 of 115 reviewable records (4%)
— a demo set, not a corpus judgment. Nothing downstream can lean on a verdict that exists
for one drug in twenty, and the planned reviewer policy feedback needs
per-record outcomes across many drugs before its reward signal means anything.

Gating, in the order it gets cheaper to check:
  * _interpretv2.yaml must exist and be non-empty — the same has_pk_records() gate the
    engineer uses, which skips ~23k directories that have never been through the pipeline
    without opening a single artifact.
  * reviewer_agent_review() itself skips a record that already carries a review unless
    --force, so a re-run costs only the drugs that gained records since the last pass.

Per-drug failures are isolated: one drug that raises must not end a sweep of hundreds. The
reviewer already isolates per-RECORD failures internally (writing a needs_review verdict
with the error in blocking_reasons), so this only has to catch what escapes that.

The reviewer never writes the Neo4j graph; after a drug gains reviews this runner asks
export.graph_sync to bring them in (a no-op unless a graph is configured; --no-graph skips).

  python -m pharmacolib.pk.reviewer_agent_set --source ddd
  python -m pharmacolib.pk.reviewer_agent_set --source dg-A06A-1 --backend none
  python -m pharmacolib.pk.reviewer_agent_set --drug tolvaptan --force
"""
from __future__ import annotations

from pharmacolib.llm_defaults import ollama_host

from pharmacolib.llm_defaults import DEFAULT_BACKEND
import argparse
import collections
import os
import time

from pharmacolib import paths
from pharmacolib.pk import stage_stamps
from pharmacolib.pk.engineer_agent_set import has_pk_records
from pharmacolib.pk.reviewer_agent import reviewer_agent_review


def reviewer_agent_set(
    source: str = "ddd",
    limit: int = 0,
    only_with_records: bool = True,
    drug: str | None = None,
    toxin: str | None = None,
    graph: bool = True,
    skip_done_since=None,
    **reviewer_kwargs,
) -> dict:
    """Review every entity in *source*. Returns counts plus the verdict roll-up.

    reviewer_kwargs go to reviewer_agent_review() unchanged (backend, model, ollama_url,
    tolerance, force). *skip_done_since*: skip a drug the reviewer finished at or after this
    datetime (pk.stage_stamps); a drug finished without an error is stamped either way.
    """
    if isinstance(skip_done_since, str):
        skip_done_since = stage_stamps.parse_when(skip_done_since)
    dirs = paths.resolve_source_dirs(source, drug=drug, toxin=toxin)
    resolved = len(dirs)
    if only_with_records:
        dirs = [d for d in dirs if has_pk_records(d)]
    names = [paths.entity_name(d) for d in dirs]
    total = len(names)
    no_records = resolved - total

    print(f"Source: {source}  ({total} of {resolved} with popPK records"
          + (f", {no_records} skipped)" if no_records else ")"), flush=True)
    stats = {"total": total, "with_reviews": 0, "no_records": no_records,
             "nothing_to_review": 0, "errors": 0, "records": 0,
             "status": collections.Counter()}
    if total == 0:
        print(f"Nothing to review for source '{source}'.")
        return stats

    t0 = time.monotonic()
    for i, name in enumerate(names, 1):
        if limit and stats["with_reviews"] >= limit:
            print(f"\nlimit {limit} reached, stopping.")
            break
        if stage_stamps.done_since(name, "reviewer", skip_done_since):
            print(f"\n=== [{i}/{total}] reviewer_agent {name} — finished "
                  f"{stage_stamps.finished_at(name, 'reviewer').isoformat(timespec='minutes')}, "
                  f"after {skip_done_since.isoformat(timespec='minutes')}; skipped ===", flush=True)
            stats["skipped_done"] = stats.get("skipped_done", 0) + 1
            continue
        print(f"\n=== [{i}/{total}] reviewer_agent {name} ===", flush=True)
        try:
            reviewed = reviewer_agent_review(name, **reviewer_kwargs)
        except Exception as exc:
            print(f"  [ERROR] {name}: {type(exc).__name__}: {exc}", flush=True)
            stats["errors"] += 1
            continue
        stage_stamps.mark(name, "reviewer", model=reviewer_kwargs.get("model"))
        if not reviewed:
            # Every record already reviewed, or none had an interpret record the reviewer
            # gates on. Not an error, and not a review either.
            stats["nothing_to_review"] += 1
            continue
        stats["with_reviews"] += 1
        stats["records"] += len(reviewed)
        for r in reviewed.values():
            stats["status"][r["review"]["final_status"]] += 1
        if graph:
            from pharmacolib.export.graph_sync import sync_drug_safe
            sync_drug_safe(name)

    elapsed = time.monotonic() - t0
    verdicts = "  ".join(f"{k}={v}" for k, v in sorted(stats["status"].items())) or "none"
    print(f"\nFinished in {elapsed/3600:.2f}h — "
          f"drugs_reviewed={stats['with_reviews']}  records={stats['records']}  "
          f"nothing_to_review={stats['nothing_to_review']}  errors={stats['errors']}  "
          f"total={total}"
          + (f"  (skipped {no_records} without popPK records)" if no_records else ""))
    print(f"Verdicts: {verdicts}")
    return stats


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--source", default="ddd", metavar="SET",
                    help="which set to review (default: ddd): all, dbs, dph, ddd, dse, dn1, ttd, tn1, "
                         "pgx, atc, combinations, toxins, or a 'dg-*' / 'tg-*' run group")
    ap.add_argument("--drug", help="a single drug (overrides --source)")
    ap.add_argument("--toxin", help="a single toxin (overrides --source)")
    ap.add_argument("--all-drugs", action="store_true",
                    help="do not skip directories without popPK interpret records")
    ap.add_argument("--limit", type=int, default=0, metavar="N",
                    help="stop after N drugs that produced reviews")
    ap.add_argument("--backend", choices=["ollama", "openai", "einfracz", "anthropic", "claude", "none"],
                    default=DEFAULT_BACKEND,
                    help="LLM backend for T6 adjudication + narrative; 'none' runs the "
                         "deterministic checks only, which is the whole gate — the LLM is "
                         "advisory and can never set a pass/fail status")
    ap.add_argument("--model", help="model id (backend default if omitted)")
    ap.add_argument("--ollama-url",
                    default=ollama_host())
    ap.add_argument("--tolerance", type=float, default=0.25,
                    help="|ratio-1| equivalence band (0.25 -> 0.80-1.25; default 0.25)")
    ap.add_argument("--force", action="store_true",
                    help="re-review records that already carry a review")
    ap.add_argument("--improvements", action="store_true",
                    help="end a --source run with the run's findings: "
                         "data/runs/findings/<source>.md and a draft entry in "
                         "the improvements notes file (added, or replaced for the same run)")
    ap.add_argument("--findings-log", default=None,
                    help="the run log the findings count from (default: scholar-<source>.log)")
    ap.add_argument("--skip-done-since", metavar="DATETIME",
                    help="skip a drug whose reviewer stage finished at or after DATETIME (ISO; local "
                         "time without a zone). Env PK_SKIP_DONE_SINCE (pk.stage_stamps).")
    ap.add_argument("--no-graph", action="store_true",
                    help="do not sync reviewed drugs into the Neo4j graph (export.graph_sync)")
    from pharmacolib.pk.reviewer_agent import _text_args, _text_kwargs
    _text_args(ap)
    args = ap.parse_args()

    reviewer_agent_set(
        source=args.source,
        limit=args.limit,
        only_with_records=not args.all_drugs,
        drug=args.drug,
        toxin=args.toxin,
        graph=not args.no_graph,
        backend=None if args.backend == "none" else args.backend,
        model=args.model,
        ollama_url=args.ollama_url,
        tolerance=args.tolerance,
        force=args.force,
        skip_done_since=stage_stamps.since_from(args.skip_done_since),
        **_text_kwargs(args),
    )
    # --improvements: the reviewer is the last stage of a group, so it can close the run with
    # the findings entry the group scripts used to append themselves — the counts, the
    # blocking reasons it has just written, and an LLM draft of findings + improvements. Only
    # for a set (not --drug/--toxin); never fatal — the reviews are on disk.
    if args.improvements:
        if args.drug or args.toxin:
            print("[reviewer_agent_set] --improvements needs --source <group>; skipped")
        else:
            _findings(args)


def _findings(args) -> None:
    import os
    from pathlib import Path
    from pharmacolib.pk import run_findings
    from pharmacolib.pk.agent import DEFAULT_MODELS, make_backend
    if args.text_backend and args.text_backend != "none":
        # the model that wrote the verdict notes, on the host the group holds
        backend = args.text_backend
        model = args.text_model or (DEFAULT_MODELS.get(backend) if backend != "ollama"
                                    else "qwen3.8:27b-mtp-q8_0")
        url = args.text_url or args.ollama_url
    else:
        # the default backend (e-INFRA); with PK_BACKEND=ollama, as the group scripts did for
        # a run on an external host: the default local host
        backend = DEFAULT_BACKEND
        model = DEFAULT_MODELS.get(backend) if backend != "ollama" else "qwen3.8:27b-mtp-q8_0"
        url = ollama_host()
    print(f"\n[reviewer_agent_set] findings for {args.source} (draft by {model})", flush=True)
    try:
        run_findings.report(args.source, append=True,
                            log=Path(args.findings_log) if args.findings_log else None,
                            make_backend_fn=lambda: make_backend(backend, model, url))
    except Exception as exc:
        print(f"[reviewer_agent_set] WARNING: findings failed for {args.source} "
              f"({type(exc).__name__}: {exc}) — run `python -m "
              f"pharmacolib.pk.run_findings {args.source} --append` by hand", flush=True)


if __name__ == "__main__":
    main()
