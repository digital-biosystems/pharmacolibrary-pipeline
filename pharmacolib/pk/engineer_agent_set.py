#!/usr/bin/env python3
"""
pk/engineer_agent_set.py — run the engineer agent for every drug in a source set.

Equivalent to calling, for each drug in the set:
    python -m pharmacolib.pk.engineer_agent {drug}
i.e. for each drug it reads the reconciled population-PK records from
drug_{name}/pk/ and builds + simulates a Modelica model per (paper, population) via
pharmacolib.pk.engineer_agent.engineer_agent_create.

The drug set is resolved by pharmacolib.paths.resolve_source_dirs, so 'dbs'
tracks the configured drugs-of-interest list (paths.DRUGS_OF_INTEREST).

Usage (CLI):
  python -m pharmacolib.pk.engineer_agent_set --source dbs
  python -m pharmacolib.pk.engineer_agent_set --source atc --no-simulate --limit 50

Usage (Python / notebook):
  from pharmacolib.pk.engineer_agent_set import engineer_agent_set
  engineer_agent_set(source="dbs")

The engineer is deterministic: it consumes already-extracted PK records (value_si) and
renders templates, so unlike the other *_set runners it takes no --backend/--model and no
--vision-* flags (O4 — they were accepted and ignored, which read as an LLM pass that does
not exist).
"""

from __future__ import annotations

import argparse
import os
import time

from pathlib import Path

from pharmacolib import paths
from pharmacolib.pk import stage_stamps
from pharmacolib.pk.engineer_agent import engineer_agent_create

# The engineer's input is the scholar's popPK interpret records. `--source all` resolves to
# every directory in the KB (23k+), and all but a couple of hundred have never been through
# the pipeline: without this gate each one still resolved its paths, opened its artifacts and
# printed a header, to conclude there was nothing to model. The docs builder gates the same
# way (docs.build.drug_has_results) and renders 369 of 23688.
#
# Existence is the cheap half of the test; check_pk_params() still decides whether the records
# are actually model-able, so a drug with an empty or unusable file counts as no_params exactly
# as before, not as skipped.
INTERPRET_FILE = "_interpretv2.yaml"


def has_pk_records(d: Path) -> bool:
    """True when this drug/toxin directory holds popPK interpret records to model — or PD
    records (PD4a: the engineer also emits exposure-response sweeps, which need no popPK)."""
    for name in (INTERPRET_FILE, "_interpretpd.yaml"):
        f = Path(d) / "papers" / name
        try:
            if f.is_file() and f.stat().st_size > 2:      # '{}' is an empty mapping
                return True
        except OSError:
            pass
    return False


def engineer_agent_set(
    source: str = "dbs",
    limit: int = 0,
    only_with_records: bool = True,
    drug: str | None = None,
    toxin: str | None = None,
    skip_done_since=None,
    **engineer_kwargs,
) -> dict:
    """Run engineer_agent_create() for every drug in *source* ('dbs'|'pgx'|'atc'|'all').

    Keyword arguments are forwarded to engineer_agent_create() unchanged (libraries,
    stop_time, result_var, simulate, force, out_dir).

    only_with_records: process only directories that hold popPK interpret records (default).
    Pass False to walk the whole resolved set, as this runner used to.
    drug / toxin: run a single entity, overriding *source*.
    skip_done_since: skip a drug the engineer finished at or after this datetime
    (pk.stage_stamps); a drug finished without an error is stamped either way.

    Returns {"total","with_models","no_params","errors","no_records"}.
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

    print(f"Source: {source}  ({total} of {resolved} with popPK or PD records"
          + (f", {no_records} skipped)" if no_records else ")"))
    if total == 0:
        print(f"Nothing to model for source '{source}'.")
        return {"total": 0, "with_models": 0, "no_params": 0, "errors": 0,
                "no_records": no_records}

    stats = {"total": total, "with_models": 0, "no_params": 0, "errors": 0,
             "no_records": no_records}
    t0 = time.monotonic()

    for i, name in enumerate(names, 1):
        if limit and (stats["with_models"] + stats["no_params"]) >= limit:
            print(f"\nlimit {limit} reached, stopping.")
            break
        if stage_stamps.done_since(name, "engineer", skip_done_since):
            print(f"\n=== [{i}/{total}] engineer_agent {name} — finished "
                  f"{stage_stamps.finished_at(name, 'engineer').isoformat(timespec='minutes')}, "
                  f"after {skip_done_since.isoformat(timespec='minutes')}; skipped ===", flush=True)
            stats["skipped_done"] = stats.get("skipped_done", 0) + 1
            continue
        print(f"\n=== [{i}/{total}] engineer_agent {name} ===", flush=True)
        try:
            result = engineer_agent_create(name, **engineer_kwargs)
            stage_stamps.mark(name, "engineer")
            if result:
                stats["with_models"] += 1
            else:
                # None == no PK params in the drug's pk/ dir (nothing to model)
                stats["no_params"] += 1
        except Exception as exc:
            print(f"  [ERROR] {name}: {exc}", flush=True)
            stats["errors"] += 1

    elapsed = time.monotonic() - t0
    print(f"\nFinished in {elapsed/3600:.2f}h — "
          f"with_models={stats['with_models']}  no_params={stats['no_params']}  "
          f"errors={stats['errors']}  total={total}"
          + (f"  (skipped {no_records} without popPK or PD records)" if no_records else ""))
    return stats


# ── Command-line wrapper ────────────────────────────────────────────────────────

def main() -> None:
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    ap.add_argument("--source", default="dbs", metavar="SET",
                    help="Which set to process (default: dbs): all, dbs, dph, ddd, dse, dn1, ttd, tn1, "
                         "pgx, atc, combinations, toxins, or a 'dg-*' / 'tg-*' run group. "
                         "Was a fixed choices= list, which rejected every toxin source outright.")
    ap.add_argument("--drug", help="a single drug (overrides --source)")
    ap.add_argument("--toxin", help="a single toxin (overrides --source)")
    ap.add_argument("--all-drugs", action="store_true",
                    help="do not skip directories without popPK interpret records "
                         "(the old behaviour: walk everything the source resolves to)")
    ap.add_argument("--limit", type=int, default=0, metavar="N",
                    help="Stop after N drugs processed (0 = all)")
    # Simulation passthrough:
    ap.add_argument("--library", action="append", dest="libraries", metavar="PACKAGE_MO",
                    help="path to a Modelica library package.mo needed to resolve the model's "
                         "base class (repeatable; default: env PHARMACOLIBRARY_MO)")
    ap.add_argument("--stop-time", type=float, default=86400.0,
                    help="simulation stop time in seconds (default 86400 = 1 day)")
    ap.add_argument("--result-var", default="central.C",
                    help="solution variable to plot/export (default central.C)")
    ap.add_argument("--no-simulate", action="store_true",
                    help="generate the .mo files only; skip OpenModelica simulation")
    ap.add_argument("--omc-docker", metavar="IMAGE",
                    help="simulate with omc in this OpenModelica Docker image instead of "
                         "OMPython (e.g. openmodelica/openmodelica:v1.26.3-gui; env PK_OMC_DOCKER)")
    ap.add_argument("--force", action="store_true",
                    help="re-model records whose Modelica output already exists")
    ap.add_argument("--skip-done-since", metavar="DATETIME",
                    help="skip a drug whose engineer stage finished at or after DATETIME (ISO; local "
                         "time without a zone). Env PK_SKIP_DONE_SINCE (pk.stage_stamps).")
    args = ap.parse_args()
    if args.omc_docker:
        os.environ["PK_OMC_DOCKER"] = args.omc_docker

    engineer_agent_set(
        source=args.source,
        drug=args.drug,
        toxin=args.toxin,
        limit=args.limit,
        only_with_records=not args.all_drugs,
        libraries=args.libraries,
        stop_time=args.stop_time,
        result_var=args.result_var,
        simulate=not args.no_simulate,
        force=args.force,
        skip_done_since=stage_stamps.since_from(args.skip_done_since),
    )


if __name__ == "__main__":
    main()
