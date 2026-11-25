#!/usr/bin/env bash
#
# scripts/agents/orchestrate-set.sh — run orchestrate.sh over a drug set, then refresh the
# set-level docs (ledger, ATC class pages, panel README) ONCE at the end.
#
#   scripts/agents/orchestrate-set.sh --source ddd
#   scripts/agents/orchestrate-set.sh --source update            # every drug already processed
#   scripts/agents/orchestrate-set.sh --source dg-C09A --force
#   scripts/agents/orchestrate-set.sh --drug clopidogrel --drug metformin
#   scripts/agents/orchestrate-set.sh --source update --start-from metformin --limit 20
#   scripts/agents/orchestrate-set.sh --source dg-C05B --prefetch-downloads
#   scripts/agents/orchestrate-set.sh --source dg-C05B --prefetch-downloads --prefetch-force
#   scripts/agents/orchestrate-set.sh --source ddd -- --max-results 20     # scholar-only flags
#
# SOURCES: anything paths.resolve_source_dirs accepts — all, dbs, dph, ddd, dse, pgx,
# pgx_only, atc, combinations, toxins, a dg-* ATC group — plus one VIRTUAL set:
#
#   update    every drug that ALREADY has pipeline results (the same predicate build_set uses
#             to decide a drug gets a page: at least one modelled record in popPK, PD or PGx,
#             or a manual-fetch queue). This is "push the current code through everything we
#             have extracted so far" — after a pipeline fix, run it without --force and the
#             cheap deterministic stages (validate, engineer skip/prune, reviewer none, docs)
#             re-derive against the cached extractions; nothing is re-queried, and the LLM is
#             called only where a record newly becomes buildable. That is exactly how the
#             KB-wide stale verdicts (257) and orphans (141) self-correct.
#
# Every option other than --source/--drug/--start-from/--limit/--no-set-docs and the prefetch
# switches is passed straight to orchestrate.sh (--force, --refresh-papers, --skip, --backend,
# --model, ...).
# `--prefetch-downloads` runs the downloader once for a source/group before the per-drug chain,
# so its cached PMIDs/DOIs use the S2 batch endpoint. It does not force already-exhausted sources;
# `--prefetch-force` explicitly retries them. For `update` or repeated `--drug`, the downloader
# runs once per selected drug because those sets have no downloader group identifier.
#
# Per-drug failures do not stop the set (orchestrate.sh's exit code is its failed-stage count;
# it is tallied and reported). The set-level docs run even if some drugs failed, so the index
# reflects whatever did succeed. Long runs: this script goes through run_logged.sh — detached
# with setsid, log tail-ed in the foreground, Ctrl-C detaches instead of killing. Re-attach
# with scripts/lib/run_logged.sh --attach orchestrate-<source>.log.
set -uo pipefail

SCRIPT="$(readlink -f -- "${BASH_SOURCE[0]}")"
REPO_ROOT="$(git -C "$(dirname -- "$SCRIPT")" rev-parse --show-toplevel)"
source "$HOME/venv/bin/activate"
cd "$REPO_ROOT"

usage() { sed -n '3,34p' "$SCRIPT" | sed 's/^# \{0,1\}//'; exit "${1:-0}"; }

# detach_self re-executes THIS script with the arguments it is given, so it must see the
# original command line — the parse loop below consumes "$@". Capture first.
ORIG_ARGS=("$@")

# ── arguments ────────────────────────────────────────────────────────────────────────────
SOURCE=""; DRUGS=(); START_FROM=""; LIMIT=0; PASS=(); NO_SETDOCS=0
PREFETCH_DOWNLOADS=0; PREFETCH_FORCE=0
while [ $# -gt 0 ]; do
  case "$1" in
    -h|--help)      usage 0 ;;
    --source)       SOURCE="$2"; shift 2 ;;
    --drug)         DRUGS+=("$2"); shift 2 ;;
    --start-from)   START_FROM="$2"; shift 2 ;;
    --limit)        LIMIT="$2"; shift 2 ;;
    --no-set-docs)  NO_SETDOCS=1; shift ;;
    --prefetch-downloads) PREFETCH_DOWNLOADS=1; shift ;;
    --prefetch-force) PREFETCH_DOWNLOADS=1; PREFETCH_FORCE=1; shift ;;
    --)             PASS+=("$@"); break ;;          # everything after -- also reaches scholar
    *)              PASS+=("$1"); shift ;;          # orchestrate.sh options (--force, --skip …)
  esac
done
if [ -z "$SOURCE" ] && [ ${#DRUGS[@]} -eq 0 ]; then
  echo "orchestrate-set: --source SET or at least one --drug NAME is required" >&2; usage 2
fi
if [ -n "$SOURCE" ] && [ ${#DRUGS[@]} -gt 0 ]; then
  echo "orchestrate-set: give --source OR --drug, not both" >&2; exit 2
fi

# ── detach + log (repo convention for anything that runs longer than a shell timeout) ─────
LABEL="${SOURCE:-drugs}"
source "$REPO_ROOT/scripts/lib/run_logged.sh"
detach_self "orchestrate-${LABEL}.log" "${ORIG_ARGS[@]}"

say() { echo "[orchestrate-set:$LABEL] $(date '+%F %T')  $*"; }

# ── resolve the drug list ─────────────────────────────────────────────────────────────────
if [ ${#DRUGS[@]} -gt 0 ]; then
  NAMES=("${DRUGS[@]}")
else
  # Python owns the set semantics (resolve_source_dirs + the drug_has_results predicate for
  # `update`); bash only iterates. Names are sorted so --start-from / --limit are stable.
  mapfile -t NAMES < <(SOURCE="$SOURCE" python - <<'PY'
import os, sys
from pharmacolib import paths
src = os.environ["SOURCE"]
if src == "update":
    from pharmacolib.docs.build import drug_has_results
    names = [paths.entity_name(d) for d in paths.iter_drug_dirs()]
    names = [n for n in sorted(set(names)) if drug_has_results(n)]
else:
    names = sorted({paths.entity_name(d) for d in paths.resolve_source_dirs(src)})
print("\n".join(names))
PY
  )
fi
TOTAL=${#NAMES[@]}
[ "$TOTAL" -gt 0 ] || { say "no drugs resolved for '$LABEL'"; exit 0; }

# --start-from NAME (or the first name >= NAME, alphabetical), then --limit N.
if [ -n "$START_FROM" ]; then
  KEEP=(); on=0
  for n in "${NAMES[@]}"; do
    if [ "$on" = 0 ] && [[ "$n" > "$START_FROM" || "$n" == "$START_FROM" ]]; then on=1; fi
    [ "$on" = 1 ] && KEEP+=("$n")
  done
  NAMES=("${KEEP[@]}")
fi
if [ "$LIMIT" -gt 0 ] && [ ${#NAMES[@]} -gt "$LIMIT" ]; then NAMES=("${NAMES[@]:0:$LIMIT}"); fi

say "source=$LABEL  drugs=${#NAMES[@]}/$TOTAL  orchestrate args: ${PASS[*]:-(none)}"

# One S2 batch lookup before the per-drug extraction loop. This is deliberately explicit: a
# plain --force is the scholar's modelling cache flag, not permission to retry every failed OA
# source. The group downloader honors its own failed-source memory unless prefetch-force was set.
PREFETCH_FAILED=0
if [ "$PREFETCH_DOWNLOADS" = 1 ]; then
  DL_ARGS=()
  [ "$PREFETCH_FORCE" = 1 ] && DL_ARGS+=(--force)
  if [ -n "$SOURCE" ] && [ "$SOURCE" != "update" ]; then
    [ -n "$START_FROM" ] && DL_ARGS+=(--start-from "$START_FROM")
    [ "$LIMIT" -gt 0 ] && DL_ARGS+=(--limit "$LIMIT")
    say "download prefetch: cached search results for $LABEL"
    if ! python -m pharmacolib.literature.download --source "$SOURCE" "${DL_ARGS[@]}"; then
      PREFETCH_FAILED=1
      say "WARNING: batch download prefetch failed; continuing with per-drug extraction"
    fi
  else
    for name in "${NAMES[@]}"; do
      say "download prefetch: $name"
      if ! python -m pharmacolib.literature.download --drug "$name" "${DL_ARGS[@]}"; then
        PREFETCH_FAILED=1
        say "WARNING: download prefetch failed for $name; continuing"
      fi
    done
  fi
fi

# ── per drug ──────────────────────────────────────────────────────────────────────────────
OK=0; PARTIAL=0; FAILED_DRUGS=()
i=0
for name in "${NAMES[@]}"; do
  i=$((i + 1))
  say "[$i/${#NAMES[@]}] $name"
  # RUN_LOGGED_CHILD is unset so orchestrate.sh's own output lands in THIS log, not a second
  # detach; --quiet drops its per-stage banner (ours names the drug already).
  if env -u RUN_LOGGED_CHILD scripts/agents/orchestrate.sh "$name" --quiet "${PASS[@]}" </dev/null; then
    OK=$((OK + 1))
  else
    rc=$?; PARTIAL=$((PARTIAL + 1)); FAILED_DRUGS+=("$name($rc)")
    say "[$i/${#NAMES[@]}] $name: $rc stage(s) failed — continuing"
  fi
done

# ── set-level docs: ledger + ATC class pages, once ───────────────────────────────────────
# docs.build (per drug) already merged each drug's row into the index store, _sidebar.md and
# README.md. What it cannot do per drug is the LEDGER (one table over every drug) and the ATC
# CLASS pages (a class lists all its members). --aggregates-only refreshes exactly those from
# the index store without reading or writing a single drug page — the alternative, a full
# build_set over 'all', re-walked every rendered drug just to skip it (14 min after a
# one-drug run). The ledger's row cache is keyed by KB mtime, so this is seconds.
if [ "$NO_SETDOCS" = 0 ]; then
  say "set docs: ledger + ATC class pages (aggregates only)"
  python -m pharmacolib.docs.build_set --aggregates-only \
    || say "WARNING: set-level docs failed — per-drug pages are already written"
fi

say "DONE  ok=$OK  partial=$PARTIAL  prefetch_failed=$PREFETCH_FAILED  of ${#NAMES[@]}"
if [ ${#FAILED_DRUGS[@]} -gt 0 ]; then
  say "drugs with a failed stage: ${FAILED_DRUGS[*]}"
fi
exit "$PARTIAL"
