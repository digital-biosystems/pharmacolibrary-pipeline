#!/usr/bin/env python3
"""
pk/scholar_agent_set.py — run the scholar agent for every drug in a source set.

Equivalent to calling, for each drug in the set:
    python -m pharmacolib.pk.scholar_agent {drug} --vision-backend ollama
i.e. it walks the WHOLE per-drug pipeline (sources → papers → extracted → PK params,
with the LLM-fallback PubMed requery + repeat-until loop) via
pharmacolib.pk.scholar_agent.scholar_agent_extract.

The drug set is resolved by pharmacolib.paths.resolve_source_dirs, so 'dbs'
tracks the configured drugs-of-interest list (paths.DRUGS_OF_INTEREST).

Usage (CLI):
  python -m pharmacolib.pk.scholar_agent_set --source dbs
  python -m pharmacolib.pk.scholar_agent_set --source pgx --backend ollama --model gpt-oss:120b
  python -m pharmacolib.pk.scholar_agent_set --source atc --vision-backend ollama --limit 50

Usage (Python / notebook):
  from pharmacolib.pk.scholar_agent_set import scholar_agent_set
  scholar_agent_set(source="dbs")
  scholar_agent_set(source="pgx", model="gpt-oss:120b")
"""

from __future__ import annotations

from pharmacolib.llm_defaults import ollama_host

from pharmacolib.llm_defaults import DEFAULT_BACKEND
from pharmacolib.literature.fetch_pubmed import DEFAULT_MAX_RESULTS
import argparse
import os
import signal
import sys
import time
from datetime import datetime

import json
from pathlib import Path

from pharmacolib import paths
from pharmacolib.pk import agent as _agent
from pharmacolib.pk.agent import GROBID_DEFAULT_URL
from pharmacolib.pk import run_state
from pharmacolib.pk import stage_stamps
from pharmacolib.pk.scholar_agent import (
    scholar_agent_extract, refresh_papers, scholar_benchmark, bench_tag,
    pipeline_status_counts, _one_row, prune_wanted_pdfs, preload_stage_modules)


def _ts() -> str:
    """Local timestamp prefix for log lines, e.g. '[2026-07-01 13:26:07]'."""
    return datetime.now().strftime("[%Y-%m-%d %H:%M:%S]")


def scholar_agent_set(
    source: str = "dbs",
    limit: int = 0,
    vision_backend: str | None = DEFAULT_BACKEND,
    refresh_papers_only: bool = False,
    skip_combinations: bool = True,
    prune_wanted_only: bool = False,
    benchmark: bool = False,
    out_root: str = str(paths.benchmark_root()),
    repeats: int = 1,
    all_papers: bool = False,
    ncbi_key: str | None = None,
    s2_key: str | None = None,
    dry_run: bool = False,
    start_from: str | None = None,
    start_index: int = 0,
    scholar_version: str = "v2",
    skip_done_since=None,
    **scholar_kwargs,
) -> dict:
    """Run scholar_agent_extract() for every drug in *source* ('dbs'|'pgx'|'atc'|'all').

    *vision_backend* defaults to "ollama"; all other keyword arguments are forwarded to
    scholar_agent_extract() unchanged (backend, model, ollama_url, max_iterations,
    max_results, rounds, min_gain, pdf_backend, grobid_url, vision_model, vision_url,
    judge, max_papers, ...).

    *refresh_papers_only*: instead of the full pipeline, run only step 2 per drug —
    refresh_papers() (force-refetch PubMed, download newly-listed PDFs, prune ones not
    in pubmed_results.yaml). Only max_results / ncbi_key / s2_key / dry_run apply;
    other scholar_kwargs are ignored.

    *prune_wanted_only*: don't run any fetch/extraction at all — just sync each drug's
    _wanted_pdfs.yaml against what's actually on disk (drop entries whose PDF has since
    appeared via fetch_wanted.py, a separate download() run, or a manual drop-in) and move
    on. Cheap, no network calls; useful as a one-off sweep to clean up queues left stale by
    runs before prune_wanted_pdfs() was wired into scholar_agent_extract() itself.

    *skip_done_since*: a datetime (or ISO string); a drug whose scholar stage last finished at
    or after it (pk.stage_stamps) is skipped. A finished drug is stamped either way.

    Returns {"total","with_params","no_params","errors"}.
    """
    if isinstance(skip_done_since, str):
        skip_done_since = stage_stamps.parse_when(skip_done_since)
    stamping = not (benchmark or refresh_papers_only or prune_wanted_only or dry_run)
    if scholar_version not in ("v2", "v3"):
        raise ValueError("scholar_version must be v2 or v3")
    scholar_kwargs["scholar_version"] = scholar_version
    dirs = paths.resolve_source_dirs(source)
    names = [paths.entity_name(d) for d in dirs]   # drug_ is 5 chars, toxin_ is 6
    total = len(names)

    # Resume support: --start-from NAME skips drugs sorting before NAME; --start-index N
    # resumes at the Nth entry (1-based, as shown in the [i/total] log). start_from wins.
    resume_at = 0
    if start_from:
        if start_from in names:
            resume_at = names.index(start_from)
        else:                                  # not found → first name >= start_from
            resume_at = next((k for k, n in enumerate(names) if n >= start_from), total)
    elif start_index > 1:
        resume_at = start_index - 1

    mode = ("benchmark" if benchmark else
            "refresh-papers" if refresh_papers_only else "full pipeline")
    tag = bench_tag(scholar_kwargs.get("backend", DEFAULT_BACKEND), scholar_kwargs.get("model"),
                    scholar_version)
    print(f"Source: {source}  ({total} drug(s))  mode={mode}  "
          f"vision-backend={vision_backend or 'off'}"
          + (f"  tag={tag}  out={out_root}/{tag}" if benchmark else "")
          + (f"  resuming at [{resume_at+1}/{total}] {names[resume_at]}"
             if resume_at and resume_at < total else ""))
    if total == 0:
        print(f"No drugs found for source '{source}'.")
        return {"total": 0, "with_params": 0, "no_params": 0, "errors": 0}

    stats = {"total": total, "with_params": 0, "no_params": 0, "errors": 0}
    totals = {"popPK": {"extracted": 0, "rejected": 0, "other": 0},
              "PD": {"extracted": 0, "rejected": 0, "other": 0},
              "PGx": {"extracted": 0, "rejected": 0, "other": 0}}
    # Durable run record. The log is gitignored, so it cannot tell a fresh checkout (or the
    # docs build on another machine) that this label was ever run — the record can. Opened
    # here as 'running' and closed at the end; a killed run leaves it 'running', which
    # run_state resolves to 'interrupted' by checking the pid.
    run_started = False
    if not (benchmark or refresh_papers_only or dry_run):
        try:
            run_state.start_record(source, drugs=total,
                                   model=scholar_kwargs.get("model"),
                                   host=scholar_kwargs.get("ollama_url"))
            run_started = True
        except OSError as e:
            print(f"{_ts()} [warn] could not open run record for {source}: {e}")
    t0 = time.monotonic()
    # G22 — a SIGTERM/SIGINT (kill -TERM -<pgid>, Ctrl-C on a followed run, systemd stop) used
    # to leave the record 'running'; run_state inferred 'interrupted' from the dead pid, but a
    # reader of the record file alone (the queue's post-pass, a fresh checkout) saw a live run.
    # Close it here with the drug the run was on, then exit with the conventional 128+signal
    # code so the caller (run-group.sh) sees the kill it sent. SIGKILL (OOM) cannot be caught —
    # run-group.sh closes the record from the exit code in that case.
    current: dict = {"drug": None}
    if run_started:
        def _on_signal(signum, _frame):
            name = signal.Signals(signum).name
            try:
                run_state.interrupt_record(
                    source, reason=name, drug=current["drug"],
                    processed=stats["with_params"] + stats["no_params"],
                    elapsed_h=(time.monotonic() - t0) / 3600)
            except OSError:
                pass
            print(f"\n{_ts()} {name} — run record for {source} closed as interrupted "
                  f"(on {current['drug']})", flush=True)
            sys.exit(128 + signum)
        for _sig in (signal.SIGTERM, signal.SIGINT):
            try:
                signal.signal(_sig, _on_signal)
            except (ValueError, OSError):      # not the main thread / unsupported platform
                pass
    max_results = scholar_kwargs.get("max_results", DEFAULT_MAX_RESULTS)
    bench_runs: list[dict] = []

    def _accumulate(name: str) -> None:
        """Fold one drug's popPK/PD/PGx extracted/rejected/other tallies into the run totals."""
        try:
            if scholar_version == "v3":
                from pharmacolib.pk._scholarv3.store import status_counts
                per_drug = status_counts(paths.find_drug_dir(name) / "papers")
            else:
                per_drug = pipeline_status_counts(name)
        except Exception:
            return
        for domain, c in per_drug.items():
            for k in ("extracted", "rejected", "other"):
                totals[domain][k] += c[k]

    # One trace per RUN, named by the set it was started for — the same label the run record
    # and the findings bundle use, so the three describe one thing (pk.trace).
    from pharmacolib.pk import trace as _trace
    _trace.configure(source if not benchmark else None)

    for i, name in enumerate(names, 1):
        current["drug"] = name
        _trace.drug(name)
        if i <= resume_at:
            continue
        if limit and (stats["with_params"] + stats["no_params"]) >= limit:
            print(f"\nlimit {limit} reached, stopping.")
            break
        if stamping and stage_stamps.done_since(name, "scholar", skip_done_since):
            print(f"{_ts()} === [{i}/{total}] {name} — scholar finished "
                  f"{stage_stamps.finished_at(name, 'scholar').isoformat(timespec='minutes')}, "
                  f"after {skip_done_since.isoformat(timespec='minutes')}; skipped", flush=True)
            stats["skipped_done"] = stats.get("skipped_done", 0) + 1
            continue
        # A COMBINATION product has no popPK literature of its own: nobody models a fixed-dose
        # combination as a unit, the papers are per component. Measured on dg-N02A-1, its eight
        # combination entries burned 1.89 h and 695k tokens for ZERO records, while the seven
        # single drugs produced twelve in 1.04 h. Skipped by default; --with-combinations runs
        # them anyway.
        if skip_combinations and scholar_version != "v3":
            try:
                from pharmacolib.views.combinations import combination_status
                # find_drug_dir_fuzzy, not slugify(): slugify is not imported in this module,
                # and the bare `except Exception` below turned that NameError into "no drug is
                # ever a combination" — the routing silently never fired for a whole run.
                _dir = paths.find_drug_dir_fuzzy(name) or paths.find_drug_dir(name)
                cs = combination_status(_dir)
            except (OSError, ValueError) as e:
                print(f"{_ts()}   [warn] {name}: combination check failed "
                      f"({type(e).__name__}: {e}) — treating as a single drug", flush=True)
                cs = {"is_combination": False}
            if cs.get("is_combination"):
                # Not "nothing to do": the product has no popPK model of its own, but its
                # papers can carry an INTERACTION — one component's exposure measured with the
                # other. That path stops at transcribe (no model to build), so it costs a
                # fraction of the full pipeline. --with-combinations runs the full one instead.
                print(f"{_ts()} === [{i}/{total}] {name} — combination product "
                      f"({cs['resolution']}: {', '.join(cs['components'][:4]) or 'no components'})"
                      f"; reading for interactions only", flush=True)
                stats["skipped_combinations"] = stats.get("skipped_combinations", 0) + 1
                try:
                    from pharmacolib.pk.interactions import run_combination
                    res = run_combination(
                        name, backend=scholar_kwargs.get("backend", DEFAULT_BACKEND),
                        model=scholar_kwargs.get("model"),
                        ollama_url=scholar_kwargs.get("ollama_url"),
                        grobid_url=scholar_kwargs.get("grobid_url"),
                        force=scholar_kwargs.get("force", False))
                    stats["interactions"] = stats.get("interactions", 0) + len(res["effects"])
                    if stamping:
                        stage_stamps.mark(name, "scholar", model=scholar_kwargs.get("model"))
                except Exception as e:
                    print(f"{_ts()}   [warn] {name}: interaction pass failed "
                          f"({type(e).__name__}: {e})", flush=True)
                continue
        label = ("benchmark" if benchmark else "prune_wanted" if prune_wanted_only
                 else "refresh_papers" if refresh_papers_only else "scholar_agent")
        print(f"\n{_ts()} === [{i}/{total}] {label} {name} ===", flush=True)
        try:
            if prune_wanted_only:
                prune_wanted_pdfs(name)
                stats["with_params"] += 1
                continue
            if benchmark:
                _vbackend = vision_backend or DEFAULT_BACKEND
                _backend = scholar_kwargs.get("backend", DEFAULT_BACKEND)
                _ourl = scholar_kwargs.get("ollama_url",
                    ollama_host())
                # Same inheritance as the CLI (see main()): vision follows the run's model/host
                # so a benchmark never mixes two models. A caller passing them explicitly wins.
                _, _vmodel, _vurl = _agent.resolve_vision(
                    backend=_backend, model=scholar_kwargs.get("model"), ollama_url=_ourl,
                    vision_backend=_vbackend,
                    vision_model=scholar_kwargs.get("vision_model"),
                    vision_url=scholar_kwargs.get("vision_url"))
                summ = scholar_benchmark(
                    name, out_root=out_root, vision_backend=_vbackend,
                    backend=_backend,
                    model=scholar_kwargs.get("model"),
                    ollama_url=_ourl,
                    grobid_url=scholar_kwargs.get("grobid_url", GROBID_DEFAULT_URL),
                    vision_model=_vmodel,
                    vision_url=_vurl,
                    rounds=scholar_kwargs.get("rounds") or 1, repeats=repeats,
                    truth_only=not all_papers,
                    min_gain=scholar_kwargs.get("min_gain", 0.5),
                    judge=scholar_kwargs.get("judge", True),
                    max_papers=scholar_kwargs.get("max_papers"),
                    screen_threshold=scholar_kwargs.get("screen_threshold", 5),
                    max_results=max_results,
                    # Without these two the benchmark branch silently DROPPED --no-pd/--no-pgx:
                    # it cherry-picks kwargs by name, so the flags parsed, printed no warning,
                    # and PD/PGx ran anyway.
                    pd=scholar_kwargs.get("pd", True),
                    pgx=scholar_kwargs.get("pgx", True),
                    pk=scholar_kwargs.get("pk", True),
                    vision=scholar_kwargs.get("vision"),
                    scholar_version=scholar_version,
                    v3_max_calls=scholar_kwargs.get("v3_max_calls", 4),
                    v3_max_chars=scholar_kwargs.get("v3_max_chars", 90000))
                bench_runs.append(summ)
                if summ.get("error"):
                    stats["errors"] += 1
                stats["with_params"] += 1 if summ.get("records") else 0
                stats["no_params"] += 0 if summ.get("records") else 1
                continue
            if refresh_papers_only:
                refresh_papers(name, ncbi_key=ncbi_key, s2_key=s2_key,
                               max_results=max_results, dry_run=dry_run,
                               redownload=scholar_kwargs.get("redownload", False),
                               cached_only=scholar_kwargs.get("cached_only", False))
                stats["with_params"] += 1
                continue
            decisions = scholar_agent_extract(name, vision_backend=vision_backend,
                                              **scholar_kwargs)
            if decisions:
                stats["with_params"] += 1
            else:
                stats["no_params"] += 1
            print(f"{_ts()}   done {name}", flush=True)
            if stamping:
                stage_stamps.mark(name, "scholar", model=scholar_kwargs.get("model"))
            _accumulate(name)
        except FileNotFoundError as exc:
            print(f"{_ts()}   [skip] {name}: {exc}", flush=True)
            stats["errors"] += 1
        except Exception as exc:
            print(f"{_ts()}   [ERROR] {name}: {exc}", flush=True)
            stats["errors"] += 1
            _accumulate(name)   # best-effort: count whatever validate output made it to disk
                                # before the drug errored out (e.g. real popPK data, PD/PGx crash)

    if benchmark and bench_runs:
        summ_path = Path(out_root) / tag / "summary.json"
        # MERGE with whatever the tag already holds, rather than overwrite. The kb/ overlay is
        # per-drug and so accumulates naturally, and eval_benchmark scores whatever is in it —
        # but summary.json used to be rewritten from this run's drugs alone, so benchmarking
        # one drug silently discarded every other drug's timings and counts for that tag. A
        # drug benchmarked again replaces its own entry; the others are carried forward.
        prev: list = []
        if summ_path.is_file():
            try:
                prev = (json.loads(summ_path.read_text(encoding="utf-8")) or {}).get("per_drug") or []
            except (OSError, ValueError):
                prev = []
        fresh = {r.get("drug") for r in bench_runs}
        merged = [r for r in prev if r.get("drug") not in fresh] + bench_runs
        merged.sort(key=lambda r: str(r.get("drug") or ""))

        agg: dict = {}
        for r in merged:
            for k, v in (r.get("timings_s") or {}).items():
                agg[k] = round(agg.get(k, 0.0) + v, 2)
        out = {
            "tag": tag, "source": source, "drugs": len(merged),
            "total_records": sum(r.get("records", 0) for r in merged),
            "timings_total_s": agg,
            "per_drug": merged,
            "generated_at": _ts(),
        }
        summ_path.parent.mkdir(parents=True, exist_ok=True)
        summ_path.write_text(json.dumps(out, indent=2), encoding="utf-8")
        print(f"\n{_ts()} [benchmark] {tag}: {len(bench_runs)} drug(s) this run, "
              f"{len(merged)} in the tag, "
              f"{out['total_records']} record(s) | aggregate "
              + "  ".join(f"{k}={v:.1f}s" for k, v in agg.items())
              + f"  → {summ_path}", flush=True)

    elapsed = time.monotonic() - t0
    if run_started:
        try:
            tu_all = _agent.token_usage_all()
            run_state.finish_record(
                source, processed=stats["with_params"] + stats["no_params"],
                totals=totals, tokens=tu_all.get("total"), elapsed_h=elapsed / 3600)
        except (OSError, KeyError) as e:
            print(f"{_ts()} [warn] could not close run record for {source}: {e}")
    if stats.get("skipped_combinations"):
        print(f"{_ts()} {stats['skipped_combinations']} combination product(s) read for "
              f"interactions only → {stats.get('interactions', 0)} effect(s) "
              f"(--with-combinations for the full pipeline)")
    print(f"\n{_ts()} Finished in {elapsed/3600:.2f}h — "
          f"with_params={stats['with_params']}  no_params={stats['no_params']}  "
          f"errors={stats['errors']}  total={total}")
    if not (benchmark or refresh_papers_only):
        print(f"{_ts()} TOTALS ({stats['with_params'] + stats['no_params']} drug(s) processed): "
              f"{_one_row(totals)}")
        # Whole-run LLM token spend (this process), rolled up by stage and model.
        tu = _agent.token_usage_all()
        if tu["total"]["calls"]:
            t = tu["total"]
            by_stage = "  ".join(f"{s}: {v['in']}/{v['out']}"
                                 for s, v in sorted(tu["by_stage"].items()))
            by_model = "  ".join(f"{m}: {v['in']}/{v['out']}"
                                 for m, v in sorted(tu["by_model"].items()))
            print(f"{_ts()} TOKENS TOTAL: in={t['in']} out={t['out']} "
                  f"total={t['in'] + t['out']} calls={t['calls']}")
            print(f"{_ts()} TOKENS by stage: {by_stage}")
            print(f"{_ts()} TOKENS by model: {by_model}")
        # What went sideways, counted: the things one otherwise finds only by grepping.
        from pharmacolib import issues
        print(f"{_ts()} ISSUES: {issues.summary()}")
    return stats


# ── Command-line wrapper ────────────────────────────────────────────────────────

def main() -> None:
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    # No argparse `choices`: a 'dg-*' ATC run group is a valid source too and the set of labels
    # lives in data/inputs/drug_groups.yaml, not in this file. paths.resolve_source_dirs()
    # validates and names the alternatives when it does not recognise the value.
    ap.add_argument("--with-combinations", action="store_true",
                    help="also run combination products (default: skip them — a fixed-dose "
                         "combination has no popPK literature of its own; see the note in "
                         "scholar_agent_set)")
    ap.add_argument("--source", default="dbs",
                    metavar="SET",
                    help="Which drug set to process (default: dbs): all, dbs, dph, ddd, dse, dn1, tn1, "
                         "pgx, pgx_only, atc, combinations, or a 'dg-*' ATC group such as "
                         "dg-C09A (see `python -m pharmacolib.drug_groups --list`). "
                         "'pgx_only' = 'pgx' minus the 'dbs' drugs, for a combined dbs+pgx "
                         "run where each drug should only be processed once.")
    ap.add_argument("--limit", type=int, default=0, metavar="N",
                    help="Stop after N drugs processed (0 = all)")
    ap.add_argument("--start-from", metavar="NAME",
                    help="Resume: skip drugs sorting before drug NAME (e.g. after an "
                         "interruption, pass the drug it stopped on)")
    ap.add_argument("--start-index", type=int, default=0, metavar="N",
                    help="Resume at the Nth drug (1-based, as shown in [i/total] logs)")
    ap.add_argument("--refresh-papers", action="store_true",
                    help="per drug, REFRESH THEN EXTRACT: re-send all three PubMed queries "
                         "(population_pk, pkpd_modeling, pharmacogenomics) and download, then "
                         "run the full PK/PD/PGx pipeline on the fresh papers. Combine with "
                         "--redownload to force-retry every PDF.")
    ap.add_argument("--redownload", action="store_true",
                    help="with --refresh-papers / --refresh-only: force re-download of every "
                         "PK/PD/PGx PDF (retries all sources, ignores the failed-source memory).")
    ap.add_argument("--cached-only", action="store_true",
                    help="with --refresh-papers / --refresh-only: refresh the PubMed listing "
                         "but skip EVERY already-logged article (PDF or metadata-only) with no "
                         "network calls — only genuinely new articles get a download attempt. "
                         "Opposite of --redownload; cached full text/figures are always reused "
                         "regardless of this flag. Ignored if --redownload is also given.")
    ap.add_argument("--refresh-only", action="store_true",
                    help="per drug, run ONLY step 2 (re-fetch PubMed, download newly-listed "
                         "PDFs, prune ones not in pubmed_results.yaml) and SKIP extraction.")
    ap.add_argument("--prune-wanted-only", action="store_true",
                    help="per drug, ONLY sync _wanted_pdfs.yaml against what's on disk (drop "
                         "entries whose PDF has since appeared by any route) and move on — no "
                         "fetch, no extraction, no network calls. One-off cleanup sweep.")
    ap.add_argument("--dry-run", action="store_true",
                    help="with --refresh-only: preview prune without deleting")
    ap.add_argument("--ncbi-key", help="NCBI eUtils API key (raises PubMed rate limit)")
    ap.add_argument("--s2-key", help="Semantic Scholar API key (raises download rate limit)")
    # Forwarded to scholar_agent_extract():
    ap.add_argument("--backend", choices=["ollama", "local", "openai", "einfracz", "anthropic", "claudecli"], default=DEFAULT_BACKEND)
    ap.add_argument("--scholar-version", "--scholar", choices=["v2", "v3"], default="v2",
                    help="scholar implementation (default: v2); v3 has independent PK/PD/PGx work state")
    ap.add_argument("--v3-max-calls", type=int, default=4)
    ap.add_argument("--v3-max-chars", type=int, default=90000)
    ap.add_argument("--model", help="model id (defaults per backend)")
    ap.add_argument("--ollama-url",
                    default=ollama_host())
    ap.add_argument("--max-iterations", type=int, default=3,
                    help="max repeat-until iterations per drug (default 3)")
    ap.add_argument("--max-results", type=int, default=DEFAULT_MAX_RESULTS,
                    help="base PubMed max_results per query, widened on requery (default 5)")
    ap.add_argument("--rounds", type=int, default=None,
                    help="max PK-extraction rounds per drug (default 1 — a 2nd round only "
                         "helps if the per-round LLM call is varied)")
    ap.add_argument("--min-gain", type=float, default=0.5,
                    help="min quality gain to overwrite an existing pk file (default 0.5)")
    ap.add_argument("--pdf-backend", choices=["auto", "grobid", "pdfplumber"], default="auto")
    ap.add_argument("--grobid-url", default=GROBID_DEFAULT_URL)
    ap.add_argument("--vision-backend", choices=["ollama", "local", "claude", "openai", "einfracz"], default=None,
                    help="figure/table vision backend (default: ollama; with --benchmark the "
                         "backend under test, so its page images are read by the same model)")
    ap.add_argument("--vision-model", default=None,
                    help="figure/chart model (default: --model, since most models are "
                         "multimodal; only when --vision-backend differs from --backend does it "
                         "fall back to that backend's default)")
    ap.add_argument("--vision-url", default=None,
                    help="vision host (default: --ollama-url, for the ollama/local backends)")
    ap.add_argument("--vision", choices=["off", "tables", "charts", "all"], default=None,
                    help="what the vision model is used for (default 'tables': re-read a located "
                         "parameter table the TEI has no grid for; 'charts' digitises every "
                         "figure — costly and unread downstream; 'all'; 'off'). Env: "
                         "PK_SCHOLAR_VISION.")
    ap.add_argument("--no-judge", action="store_true", help="skip the LLM-as-judge scoring step")
    ap.add_argument("--max-papers", type=int, default=None)
    ap.add_argument("--no-screen", action="store_true",
                    help="skip the popPK-relevance pre-screen (extract every paper)")
    ap.add_argument("--screen-threshold", type=int, default=5)
    ap.add_argument("--skip-done-since", metavar="DATETIME",
                    help="skip a drug whose scholar stage finished at or after DATETIME (ISO; "
                         "local time without a zone), e.g. the commit time of the fix a "
                         "--force pass is meant to apply. Env PK_SKIP_DONE_SINCE. Each finished "
                         "drug is stamped in its _stage_stamps.yaml (pk.stage_stamps).")
    ap.add_argument("--force", action="store_true",
                    help="re-run the modelling yaml stages (locate→transcribe→interpret→"
                         "validate) even when accepted PK records already exist. Does NOT "
                         "re-screen nor re-extract PDF evidence — use --force-extract-pdf / "
                         "--force-screen for those.")
    ap.add_argument("--force-extract-pdf", action="store_true",
                    help="re-extract PDF evidence (fulltext, figures, tables, charts) for "
                         "every drug — overwrites cached extracted artifacts and re-digitises "
                         "figures with the vision model. Expensive; off by default.")
    ap.add_argument("--force-screen", action="store_true",
                    help="re-run the scholarv2 compound/popPK screen (rewrites _screenv2.yaml) "
                         "instead of reusing the cached classification.")
    ap.add_argument("--only-rejected", action="store_true",
                    help="per drug, re-run the whole scholarv2 pipeline (acquire→screen→locate→"
                         "transcribe→interpret→validate) for ONLY the papers a previous "
                         "validate() marked 'rejected'. Reuses PDF evidence unless "
                         "--force-extract-pdf.")
    ap.add_argument("--no-pd", action="store_true",
                    help="skip the population-PD extraction (scholarpd) that otherwise runs "
                         "after a successful PK pipeline per drug (also disabled via "
                         "PK_SCHOLAR_PD=0).")
    ap.add_argument("--no-pgx", action="store_true",
                    help="skip the pharmacogenomic-effect extraction (scholarpgx) that "
                         "otherwise runs after PK/PD per drug (also disabled via "
                         "PK_SCHOLAR_PGX=0).")
    ap.add_argument("--no-pk", action="store_true",
                    help="PD/PGx-ONLY per drug: skip the PK pipeline and run PD+PGx against "
                         "each drug's already-extracted PK models (_interpretv2.yaml). Use to "
                         "add PD/PGx to a set whose PK a previous --source run already did.")
    ap.add_argument("--no-reviews", action="store_true",
                    help="skip the secondary review-paper extraction (review_params) per drug "
                         "(also disabled via PK_SCHOLAR_REVIEW=0).")
    ap.add_argument("--benchmark", action="store_true",
                    help="BENCHMARK mode: per drug, re-run only the non-vision LLM steps "
                         "(relevance screen + PK extraction + judge) FORCED-fresh with "
                         "--backend/--model, reusing cached papers/GROBID text/vision data. "
                         "Isolated output + per-task/total timings under --out/{tag}/.")
    ap.add_argument("--out", default=str(paths.benchmark_root()),
                    help="benchmark output root (default: benchmark/)")
    ap.add_argument("--repeats", type=int, default=1,
                    help="--benchmark: run each drug N times, report mean/min/max per task "
                         "(default 1)")
    ap.add_argument("--all-papers", action="store_true",
                    help="--benchmark: read EVERY paper of the drug, not only the papers its curated truth "
                         "names (the default: nothing else is scored). Drugs without truth always "
                         "read every paper.")
    ap.add_argument("--effort", choices=["minimal", "low", "medium", "high"],
                    default=(os.environ.get("OPENAI_REASONING_EFFORT") or "").strip() or None,
                    help="OpenAI reasoning effort for gpt-5/o-series models (default: env "
                         "OPENAI_REASONING_EFFORT, else the API's per-model default). Ignored "
                         "by non-reasoning models. Also folded into the benchmark output tag.")
    ap.add_argument("--pd-version", choices=["v2", "v3"],
                    default=(os.environ.get("PK_PD_VERSION") or "v3").strip().lower(),
                    help="PD extraction (default v3 since 2026-10-01): v3 = scholarpd_v3, one "
                         "reading call per paper with deterministic checks after it; v2 = the "
                         "staged scholarpd (screen→locate→transcribe→interpret→validate). Env "
                         "PK_PD_VERSION. A v2 benchmark tag gets '__pdv2', so the versions stay apart.")
    ap.add_argument("--no-xcheck", action="store_true",
                    help="skip the two-model cross-check (sets PK_SCHOLAR_XCHECK=0). The check "
                         "re-runs the LLM stages with a second model to mark each extraction "
                         "'confirmed'/'unconfirmed'; it roughly doubles cost and the FIRST "
                         "extraction stays authoritative either way, so skipping loses only the "
                         "agreement signal. Applies to PK, PD and PGx. --benchmark forces it "
                         "off (a benchmark measures one model).")
    ap.add_argument("--xcheck-model", default=None,
                    help="model for the cross-check's second reading (env "
                         "PK_SCHOLAR_XCHECK_MODEL). Default: the other family — a qwen (or "
                         "any non-gpt-oss) primary is checked by gpt-oss:120b, a gpt-oss "
                         "primary by qwen3.8:27b-mtp-q8_0.")
    ap.add_argument("--no-fallback", action="store_true",
                    help="never reroute an unreachable Ollama host to the local fallback "
                         "(which would silently swap the MODEL). Instead log loudly and poll "
                         "the host every --wait-seconds until it answers, then retry the same "
                         "call — so a dropped connection can be fixed by hand mid-run.")
    ap.add_argument("--wait-seconds", type=float, default=20,
                    help="--no-fallback poll interval in seconds (default 20)")
    ap.add_argument("--wait-max-seconds", type=float, default=0,
                    help="--no-fallback: give up after this many seconds (default 0 = wait "
                         "indefinitely)")
    args = ap.parse_args()
    preload_stage_modules()          # one code version for the whole run (see scholar_agent)

    if args.no_xcheck:
        # Read at call time by scholarv2/scholarpd/scholarpgx, so setting it here is in time.
        os.environ["PK_SCHOLAR_XCHECK"] = "0"
    if getattr(args, "benchmark", False):
        # A benchmark measures ONE model. scholarv2 already skipped the check when writing to
        # an overlay (out_dir), but scholarpd/scholarpgx did not, so a benchmark run was
        # spending half its calls on a second model and stamping the overlay with its verdicts.
        os.environ["PK_SCHOLAR_XCHECK"] = "0"
    if getattr(args, "xcheck_model", None):
        os.environ["PK_SCHOLAR_XCHECK_MODEL"] = args.xcheck_model
    if args.no_fallback:
        os.environ[_agent.NO_FALLBACK_ENV] = "1"
        os.environ[_agent.WAIT_SECONDS_ENV] = str(args.wait_seconds)
        if args.wait_max_seconds:
            os.environ[_agent.WAIT_MAX_ENV] = str(args.wait_max_seconds)

    # Consumed by OpenAIBackend via the env var ⇒ picked up by every backend the pipeline
    # builds per drug (primary, secondary cross-check, judge, PD/PGx).
    if args.effort:
        os.environ["OPENAI_REASONING_EFFORT"] = args.effort
    os.environ["PK_PD_VERSION"] = args.pd_version

    # Vision follows the main model/host unless asked otherwise. The old fixed defaults meant a
    # run launched with --model X still digitised figures with qwen3.6:27b-q8_0 on private-worker —
    # the run's own token summary then reported TWO models, and a benchmark silently mixed them.
    # Inheriting --model is only valid while the vision backend IS the main backend (an OpenAI
    # model id would be meaningless to an Ollama vision host), so a differing vision backend
    # keeps that backend's own default. Explicit --vision-model/--vision-url always win.
    if args.vision_backend is None:
        # A benchmark measures ONE model: its table re-reads go to that model too (an OpenAI
        # run used to fall back to gpt-4o, an Ollama one to the local qwen's cached reads).
        args.vision_backend = (_agent.vision_backend_for(args.backend) if args.benchmark
                               else "ollama")
    _, vision_model, vision_url = _agent.resolve_vision(
        backend=args.backend, model=args.model, ollama_url=args.ollama_url,
        vision_backend=args.vision_backend,
        vision_model=args.vision_model, vision_url=args.vision_url)

    rounds = args.rounds if args.rounds is not None else 1
    result = scholar_agent_set(
        skip_combinations=not args.with_combinations,
        source=args.source,
        limit=args.limit,
        refresh_papers_only=args.refresh_only,
        prune_wanted_only=args.prune_wanted_only,
        do_refresh=args.refresh_papers,          # refresh THEN extract (forwarded per drug)
        redownload=args.redownload,
        cached_only=args.cached_only,
        benchmark=args.benchmark,
        out_root=args.out,
        repeats=args.repeats,
        all_papers=args.all_papers,
        ncbi_key=args.ncbi_key,
        s2_key=args.s2_key,
        dry_run=args.dry_run,
        start_from=args.start_from,
        start_index=args.start_index,
        vision_backend=args.vision_backend,
        backend=args.backend,
        model=args.model,
        ollama_url=args.ollama_url,
        max_iterations=args.max_iterations,
        max_results=args.max_results,
        rounds=rounds,
        min_gain=args.min_gain,
        pdf_backend=args.pdf_backend,
        grobid_url=args.grobid_url,
        vision_model=vision_model,
        vision_url=vision_url,
        judge=not args.no_judge,
        max_papers=args.max_papers,
        screen=not args.no_screen,
        screen_threshold=args.screen_threshold,
        force=args.force,
        force_extract_pdf=args.force_extract_pdf,
        force_screen=args.force_screen,
        vision=args.vision,
        only_rejected=args.only_rejected,
        pd=not args.no_pd,
        pgx=not args.no_pgx,
        pk=not args.no_pk,
        reviews=not args.no_reviews,
        scholar_version=args.scholar_version,
        v3_max_calls=args.v3_max_calls, v3_max_chars=args.v3_max_chars,
        skip_done_since=stage_stamps.since_from(args.skip_done_since),
    )
    if args.scholar_version == "v3" and result.get("errors"):
        raise SystemExit(1)


if __name__ == "__main__":
    main()
