#!/usr/bin/env bash
set -euo pipefail

SCRIPT="$(readlink -f -- "${BASH_SOURCE[0]}")"   # absolute: detach_self re-execs this file
REPO_ROOT="$(git -C "$(dirname -- "$SCRIPT")" rev-parse --show-toplevel)"
source "$HOME/venv/bin/activate"
cd "$REPO_ROOT"

source "$REPO_ROOT/scripts/lib/run_logged.sh"
detach_self dbs-refresh-dbs-and-pgx.log "$@"   # live output here, Ctrl-C detaches (job keeps running)

export PUBLISHER_DIRECT=1
python -m pharmacolib.pk.scholar_agent_set --source dbs --refresh-papers --cached-only --force
python -m pharmacolib.pk.scholar_agent_set --source dph --refresh-papers --cached-only --force

# The pgx pass also keeps its own scholarpgx.log;
# tee rather than redirect so it stays visible in the followed run log too.
python -m pharmacolib.pk.scholar_agent_set --source pgx_only --refresh-papers --cached-only --force 2>&1 \
  | tee -a logs/scholarpgx.log
