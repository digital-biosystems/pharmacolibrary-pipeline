#!/usr/bin/env bash
#
# scripts/runs/dg/resume-group.sh — finish a re-run group whose scholar was cut off, then
# run its post-pass against the BEFORE snapshot the queue took when it first launched.
#
#   scripts/runs/dg/resume-group.sh dg-N03A-1 knowledgebase/_snapshots/dg-N03A-1-20260921-0818 cannabidiol
#
# The scholar is `dg-<label>.sh --force --start-from <drug>`: --force because the group is a
# forced re-run (the drugs before <drug> were already re-done), --start-from so those are not
# re-done a second time. The host comes from run-group.sh's pool + lock as usual. Log:
# scholar-<label>.log (the group's own), this wrapper's lines go to resume-<label>.log.
set -uo pipefail
LABEL="${1:?usage: resume-group.sh <label> <snapshot-dir> <start-from-drug> [extra args]}"
SNAP="${2:?usage: resume-group.sh <label> <snapshot-dir> <start-from-drug> [extra args]}"
START="${3:?usage: resume-group.sh <label> <snapshot-dir> <start-from-drug> [extra args]}"
shift 3

SCRIPT="$(readlink -f -- "${BASH_SOURCE[0]}")"
REPO_ROOT="$(git -C "$(dirname -- "$SCRIPT")" rev-parse --show-toplevel)"
source "$HOME/venv/bin/activate"
cd "$REPO_ROOT"
source "$REPO_ROOT/scripts/lib/run_logged.sh"
detach_self "resume-$LABEL.log" "$LABEL" "$SNAP" "$START" "$@"

export REQUESTS_CA_BUNDLE=/etc/ssl/certs/ca-certificates.crt
export PK_OLLAMA_NO_FALLBACK=1
say() { echo "[dg-rerun-all] $(date '+%F %T')  $*"; }

[ -d "$SNAP" ] || { say "ERROR: snapshot dir not found: $SNAP"; exit 2; }
t0=$(date +%s)
say "resume $LABEL (scholar --force --start-from $START)"
# A group that refuses to start (no free host, low memory) exits within seconds; wait and
# try again rather than running the post-pass on nothing.
while :; do
  env -u RUN_LOGGED_CHILD RUN_LOGGED_FOLLOW=0 "$REPO_ROOT/scripts/runs/dg/run-group.sh" "$LABEL" \
    --force --start-from "$START" "$@" </dev/null >/dev/null 2>&1
  rc=$?
  if [ "$rc" -ne 0 ] && [ $(( $(date +%s) - t0 )) -lt 120 ]; then
    say "$LABEL refused to start (exit $rc) — retrying in 300s"
    sleep 300; t0=$(date +%s); continue
  fi
  break
done
say "$LABEL scholar finished (exit $rc, $(( ($(date +%s) - t0) / 60 )) min)"
"$REPO_ROOT/scripts/runs/dg/post-group.sh" "$LABEL" "$SNAP"
