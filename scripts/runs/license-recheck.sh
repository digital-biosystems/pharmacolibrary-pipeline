#!/usr/bin/env bash
# Recheck the licence of every paper of every drug and toxin (literature.license): Unpaywall, then
# Europe PMC. Papers with extracted text go first, because their licence decides what the public
# exports ship. A last pass retries papers whose request failed. About 30 hours at one request a
# second. Resumes: a copy checked on or after SINCE is not asked again, and each paper is asked once.
#
#   scripts/runs/license-recheck.sh                 # SINCE is today
#   SINCE=2026-11-07 scripts/runs/license-recheck.sh     # continue a recheck started that day
#   SINCE=2026-11-07 ONLY_LICENSE=unknown,none scripts/runs/license-recheck.sh   # only those stored licences
#
# Log: logs/license-recheck.log; `grep license-change` lists every licence that changed, old value
# included, and `grep license-failed` every failed lookup with its reason. Answers:
# logs/license-lookups.jsonl. Ctrl-C detaches, the job keeps running.
# Afterwards resync the graph (scripts/runs/graph-sync-all.sh) before building an export.
set -uo pipefail
SCRIPT="$(readlink -f -- "${BASH_SOURCE[0]}")"   # absolute: detach_self re-execs this file
REPO_ROOT="$(git -C "$(dirname -- "$SCRIPT")" rev-parse --show-toplevel)"
source "$HOME/venv/bin/activate"
cd "$REPO_ROOT"
source "$REPO_ROOT/scripts/lib/run_logged.sh"
export SINCE="${SINCE:-$(date +%F)}"
export ONLY_LICENSE="${ONLY_LICENSE:-}"
detach_self "license-recheck.log" "$@"
export REQUESTS_CA_BUNDLE=/etc/ssl/certs/ca-certificates.crt

recheck() {
  python -m pharmacolib.literature.license --since "$SINCE" \
    --memo logs/license-lookups.jsonl ${ONLY_LICENSE:+--only-license "$ONLY_LICENSE"} "$@" \
    | grep --line-buffered -E '^\[license-(change|failed)\]|\[circuit\]|^\[license\] total|looked_up=[1-9]|failed=[1-9]|unreadable'
}
echo "[license-recheck] since $SINCE, stored licence ${ONLY_LICENSE:-any}: papers with text"
recheck --source all --with-text
recheck --source toxins --with-text
echo "[license-recheck] every paper"
recheck --source all
recheck --source toxins
echo "[license-recheck] retry of failed requests"
recheck --source all
recheck --source toxins
echo "[license-recheck] done"
