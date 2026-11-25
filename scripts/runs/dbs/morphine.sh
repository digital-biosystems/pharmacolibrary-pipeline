#!/usr/bin/env bash
#
# scripts/runs/dbs/morphine.sh — the dbs scholar workflow for morphine alone, on ONE e-INFRA
# slot, beside a dbs panel run that may already hold scholar-dbs.log.
#
# Same steps and arguments as `scripts/runs/run-panel.sh dbs --refresh-papers --force`
# (PubMed refresh, download, extraction, two-model cross-check, stage stamp), restricted to
# morphine through PHARMACOLIB_DRUGS_OF_INTEREST. It claims one slot of the e-INFRA resource
# under the same lock names run-panel.sh and the dg groups count, so the total stays within
# PANEL_SLOTS (default 3).
#
#   scripts/runs/dbs/morphine.sh                 # detached + followed; Ctrl-C detaches
#   scripts/runs/dbs/morphine.sh --no-pgx        # extra args go to scholar_agent_set
#
# Log: logs/scholar-dbs-morphine.log.
set -euo pipefail

SCRIPT="$(readlink -f -- "${BASH_SOURCE[0]}")"   # absolute: detach_self re-execs this file
REPO_ROOT="$(git -C "$(dirname -- "$SCRIPT")" rev-parse --show-toplevel)"
source "$HOME/venv/bin/activate"
cd "$REPO_ROOT"

source "$REPO_ROOT/scripts/lib/run_logged.sh"
detach_self scholar-dbs-morphine.log "$@"        # live output here, Ctrl-C detaches
JOB_LOCK_ROOT="$REPO_ROOT/data/runs/.hosts"      # where run-panel.sh keeps its slot locks
source "$REPO_ROOT/scripts/lib/job_lock.sh"
trap release_job_lock EXIT
trap 'release_job_lock; exit 143' INT TERM

RESOURCE_LOCK_KEY="${EINFRACZ_BASE_URL:-https://llm.ai.e-infra.cz/v1/}"
RESOURCE_LOCK_KEY="${RESOURCE_LOCK_KEY%/}"
claim_job_slots "$RESOURCE_LOCK_KEY" "dbs morphine / resource einfracz" "${PANEL_SLOTS:-3}" || {
  echo "[morphine] ERROR: no free e-INFRA slot (PANEL_SLOTS=${PANEL_SLOTS:-3})." >&2
  echo "     Wait for a run to finish, set DG_WAIT_FOR_RESOURCE=1 to queue, or raise PANEL_SLOTS." >&2
  exit 1; }

MODEL="${DG_MODEL:-${EINFRACZ_MODEL:-qwen3.8-27b}}"
export PUBLISHER_DIRECT=1
export PHARMACOLIB_DRUGS_OF_INTEREST=morphine
echo "[morphine] backend einfracz, model $MODEL — slot claimed"

python -m pharmacolib.pk.scholar_agent_set \
  --source dbs \
  --no-fallback \
  --backend einfracz --vision-backend einfracz \
  --model "$MODEL" --vision-model "${DG_VISION_MODEL:-$MODEL}" \
  --ollama-url einfracz \
  --refresh-papers --force \
  "$@"
