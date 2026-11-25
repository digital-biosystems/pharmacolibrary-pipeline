#!/usr/bin/env bash
#
# scripts/runs/dg/post-group.sh — the post-pass of a re-run group: engineer → fmu payloads →
# reviewer (--force, deterministic) → docs → compare-group.py against a BEFORE snapshot.
#
#   scripts/runs/dg/post-group.sh dg-N03A-1 knowledgebase/_snapshots/dg-N03A-1-20260921-0818
#
# rerun-all-compare.sh calls this for every group it reaps. It is a script of its own so the
# same pass can be run by hand: a group whose scholar was cut off (reboot, OOM, killed for a
# host) is resumed with `dg-<label>.sh --force --start-from <drug>`, and its BEFORE snapshot
# is the one the queue took at its FIRST launch — re-queueing it would snapshot the partial
# state as BEFORE and the compare would read as "nothing changed". Every step's output goes
# to <snapshot>/post-*.log; the closing line is
#   GROUP DONE <label> → <snapshot>/COMPARE.md
# so a watcher on the calling log sees it either way.
set -uo pipefail
LABEL="${1:?usage: post-group.sh <label> <snapshot-dir>}"
SNAP="${2:?usage: post-group.sh <label> <snapshot-dir>}"

SCRIPT="$(readlink -f -- "${BASH_SOURCE[0]}")"
REPO_ROOT="$(git -C "$(dirname -- "$SCRIPT")" rev-parse --show-toplevel)"
source "$HOME/venv/bin/activate"
cd "$REPO_ROOT"
export REQUESTS_CA_BUNDLE="${REQUESTS_CA_BUNDLE:-/etc/ssl/certs/ca-certificates.crt}"

case "$SNAP" in /*) ;; *) SNAP="$REPO_ROOT/$SNAP" ;; esac
[ -d "$SNAP" ] || { echo "post-group: snapshot dir not found: $SNAP" >&2; exit 2; }
say() { echo "[dg-rerun-all] $(date '+%F %T')  $*"; }

say "post $LABEL: engineer"
python -m pharmacolib.pk.engineer_agent_set --source "$LABEL" </dev/null \
  > "$SNAP/post-engineer.log" 2>&1 || say "post $LABEL: engineer exited non-zero (see $SNAP/post-engineer.log)"
say "post $LABEL: fmu payloads"
python -m pharmacolib.export.fmu --payloads --source "$LABEL" </dev/null \
  > "$SNAP/post-fmu.log" 2>&1 || say "post $LABEL: fmu exited non-zero"
say "post $LABEL: reviewer"
python -m pharmacolib.pk.reviewer_agent_set --source "$LABEL" --backend none --force </dev/null \
  > "$SNAP/post-reviewer.log" 2>&1 || say "post $LABEL: reviewer exited non-zero"
say "post $LABEL: docs (group pages only — site-wide pages and databases: one build after the queue)"
python -m pharmacolib.docs.build_set --source "$LABEL" --pages-only </dev/null \
  > "$SNAP/post-docs.log" 2>&1 || say "post $LABEL: docs exited non-zero"
git -C "$REPO_ROOT" rev-parse --short HEAD > "$SNAP/CODE_COMMIT_AFTER"
python scripts/runs/dg/compare-group.py "$LABEL" "$SNAP" > /dev/null 2> "$SNAP/compare.err" \
  || say "post $LABEL: compare-group failed (see $SNAP/compare.err)"
say "GROUP DONE $LABEL → ${SNAP#$REPO_ROOT/}/COMPARE.md"
