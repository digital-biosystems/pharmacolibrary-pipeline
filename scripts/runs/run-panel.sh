#!/usr/bin/env bash
#
# scripts/runs/run-panel.sh — run ONE CURATED PANEL (ddd/dbs/dph/dse) end to end.
#
# Same host pool, locking and logging as scripts/runs/dg/run-group.sh; the only difference
# is that a panel is not in the dg-* registry, so the `drug_groups --show` line is dropped
# (it raises for a panel label, which would abort the script under `set -euo pipefail`).
#
# The groups come from data/inputs/drug_groups.yaml (built by
# `python -m pharmacolib.drug_groups --build`): ~13 drugs each, about six hours,
# independent of every other group. That is the point — a failure costs one group, not a
# multi-week corpus run, and several groups can run at once on different Ollama hosts.
#
#   scripts/runs/dg/run-group.sh dg-C09A                 # one group, detached + followed
#   scripts/runs/dg/run-group.sh dg-C09A --force         # extra args go to scholar_agent_set
#   DG_OLLAMA_URL=http://host:56456 scripts/runs/dg/run-group.sh dg-J01C-2
#
# The per-group wrappers next to this file (dg-C09A.sh …) are one line each and exist so a
# group can be started, found in `ps`, and re-attached by name. Regenerate them with
# `python -m pharmacolib.drug_groups --emit-scripts`.
#
# Backend: e-INFRA CZ (einfracz) with qwen3.8-27b by default, one panel at a time on it
# (PANEL_SLOTS, default 1: a second panel run while one holds the slot is refused, or waits
# with DG_WAIT_FOR_RESOURCE=1). PANEL_BACKEND=ollama (or DG_BACKEND / PK_BACKEND) uses the
# Ollama host pool below instead. Key: EINFRACZ_API_KEY or ~/.config/pharmacolibrary/einfracz_api_key.
#
#   scripts/runs/run-panel.sh dbs                       # e-INFRA, qwen3.8-27b
#   PANEL_BACKEND=ollama scripts/runs/run-panel.sh dbs  # an Ollama host from the pool
#
# Environment: DG_MODEL, DG_VISION_MODEL, DG_OLLAMA_URL override the defaults below.
# Log: logs/scholar-<label>.log; Ctrl-C detaches, the job keeps running.
set -euo pipefail

LABEL="${1:?usage: run-panel.sh <ddd|dbs|dph|dse> [extra scholar_agent_set args]}"
shift

SCRIPT="$(readlink -f -- "${BASH_SOURCE[0]}")"
REPO_ROOT="$(git -C "$(dirname -- "$SCRIPT")" rev-parse --show-toplevel)"
source "$HOME/venv/bin/activate"
cd "$REPO_ROOT"

source "$REPO_ROOT/scripts/lib/run_logged.sh"
detach_self "scholar-${LABEL}.log" "$LABEL" "$@"    # live output here, Ctrl-C detaches
source "$REPO_ROOT/scripts/lib/job_lock.sh"

BACKEND="${PANEL_BACKEND:-${DG_BACKEND:-${PK_BACKEND:-einfracz}}}"

# ── Ollama host pool ──────────────────────────────────────────────────────────
#
# Groups are independent, so several can run at once — but only ONE per Ollama host: two
# runs sharing a host serialise inside Ollama and each looks mysteriously slow. The pool is
# "url|model"; an empty model means DEFAULT_MODEL. The third host carries only the q4_K_M
# quant, so it names its own model — running the q8 tag there would 404 mid-run.
#
# A host is taken only when it is BOTH reachable AND unclaimed. Claiming is a mkdir lock
# under data/runs/.hosts/ (mkdir is atomic, so two simultaneous launches cannot both win),
# holding the pid; a lock whose pid is dead is stale and gets reclaimed. The lock is taken
# in the DETACHED child and released on exit, so it lives exactly as long as the run.
DEFAULT_MODEL="qwen3.8:27b-mtp-q8_0"
# node07 died on 2026-09-19 and the local host carries only the q4 quant (and no gpt-oss for
# the cross-check), so the pool is 03 + 02 — the same two run-group.sh uses.
DG_HOSTS="${DG_HOSTS:-${OLLAMA_HOST:-http://127.0.0.1:11434}|}"

LOCK_ROOT="$REPO_ROOT/data/runs/.hosts"
CLAIMED=""
release_host() { [ -n "$CLAIMED" ] && rm -rf "$CLAIMED" 2>/dev/null || true; }
release_all_locks() { release_host; release_job_lock; }
trap release_all_locks EXIT
trap 'release_all_locks; exit 143' INT TERM

_host_slug() { printf '%s' "$1" | tr -c 'a-zA-Z0-9' '_'; }

# claim_host <url> — 0 if this run now owns the host, 1 if someone else does.
claim_host() {
  local lock; lock="$LOCK_ROOT/$(_host_slug "$1").lock"
  mkdir -p "$LOCK_ROOT"
  if mkdir "$lock" 2>/dev/null; then
    printf '%s\n%s\n' "$$" "$LABEL" >"$lock/owner"; CLAIMED="$lock"; return 0
  fi
  local owner; owner="$(head -1 "$lock/owner" 2>/dev/null || true)"
  if [ -n "$owner" ] && kill -0 "$owner" 2>/dev/null; then
    return 1                                   # a live run holds it
  fi
  rm -rf "$lock"                               # stale: owner died without releasing
  if mkdir "$lock" 2>/dev/null; then
    printf '%s\n%s\n' "$$" "$LABEL" >"$lock/owner"; CLAIMED="$lock"; return 0
  fi
  return 1
}

# host_has_model <url> <model> — reachable AND serving that exact tag. Checking the tag
# matters: the q4-only host answers /api/tags perfectly while lacking the default model.
host_has_model() {
  local tags; tags="$(curl -s -m 8 "$1/api/tags" 2>/dev/null)" || return 1
  [ -n "$tags" ] || return 1
  printf '%s' "$tags" | grep -Fq "\"$2\"" || printf '%s' "$tags" | grep -Fq "$2"
}

pick_host() {
  local entry url model busy
  # Second source of "busy", beside the lock: a run started before locks existed (or by hand,
  # without this wrapper) holds no lock but its run record still names the host.
  busy="$(python -m pharmacolib.pk.run_state --busy-hosts 2>/dev/null || true)"
  while IFS= read -r entry; do
    [ -n "$entry" ] || continue
    url="${entry%%|*}"; model="${entry#*|}"
    [ "$model" = "$url" ] && model=""
    model="${DG_MODEL:-${model:-$DEFAULT_MODEL}}"
    if printf '%s\n' "$busy" | grep -Fqx "${url%/}"; then
      echo "[dg]   skip $url — a live run record already claims it" >&2; continue
    fi
    if ! host_has_model "$url" "$model"; then
      echo "[dg]   skip $url — unreachable or missing model $model" >&2; continue
    fi
    if ! claim_host "$url"; then
      echo "[dg]   skip $url — busy (another group is running against it)" >&2; continue
    fi
    printf '%s %s\n' "$url" "$model"; return 0
  done <<<"$DG_HOSTS"
  return 1
}

BACKEND_ARGS=()
if [ "$BACKEND" != "ollama" ]; then
  # An OpenAI-compatible API, as in run-group.sh: no host pool. The provider is one resource
  # with PANEL_SLOTS slots (default 1), claimed under the same lock names the dg groups and
  # the dashboard count, so a panel and a dg group never overrun it together.
  if [ "$BACKEND" = einfracz ]; then DG_MODEL="${DG_MODEL:-${EINFRACZ_MODEL:-qwen3.8-27b}}"; fi
  : "${DG_MODEL:?PANEL_BACKEND=$BACKEND needs DG_MODEL}"
  MODEL="$DG_MODEL"
  OLLAMA_URL="$BACKEND"                        # the run record's 'host'; no Ollama is used
  VBACKEND="$BACKEND"; if [ "$BACKEND" = "anthropic" ]; then VBACKEND=claude; fi
  BACKEND_ARGS=(--backend "$BACKEND" --vision-backend "$VBACKEND")
  case "$BACKEND" in
    openai)    RESOURCE_LOCK_KEY="${OPENAI_BASE_URL:-https://api.openai.com/v1}" ;;
    einfracz)  RESOURCE_LOCK_KEY="${EINFRACZ_BASE_URL:-https://llm.ai.e-infra.cz/v1/}" ;;
    anthropic) RESOURCE_LOCK_KEY="${ANTHROPIC_BASE_URL:-https://api.anthropic.com}" ;;
    *)         RESOURCE_LOCK_KEY="$BACKEND" ;;
  esac
  RESOURCE_LOCK_KEY="${RESOURCE_LOCK_KEY%/}"
  JOB_LOCK_ROOT="$LOCK_ROOT"
  claim_job_slots "$RESOURCE_LOCK_KEY" "panel $LABEL / resource $BACKEND" \
    "${PANEL_SLOTS:-${DG_RESOURCE_SLOTS:-1}}" || {
    echo "[dg] ERROR: no free slot on $BACKEND (PANEL_SLOTS=${PANEL_SLOTS:-1}); another run holds it." >&2
    echo "     Wait for it, set DG_WAIT_FOR_RESOURCE=1 to queue, or raise PANEL_SLOTS." >&2
    exit 1; }
  echo "[dg] backend $BACKEND, model $MODEL — slot claimed (${PANEL_SLOTS:-1} slot(s))"
elif [ -n "${DG_OLLAMA_URL:-}" ]; then
  OLLAMA_URL="$DG_OLLAMA_URL"                  # explicit override: no pool, no claim
  MODEL="${DG_MODEL:-$DEFAULT_MODEL}"
  echo "[dg] host pinned by DG_OLLAMA_URL=$OLLAMA_URL"
else
  echo "[dg] selecting an Ollama host for $LABEL ..."
  # pick_host runs in a command substitution, i.e. a SUBSHELL: the CLAIMED it sets there is
  # lost on return, and the trap would leak the lock directory it created. The lock itself is
  # real (mkdir happened on disk, and $$ inside a subshell is still this script's pid), so the
  # parent adopts it by path once the choice is known.
  if ! read -r OLLAMA_URL MODEL <<<"$(pick_host)"; then
    echo "[dg] ERROR: no Ollama host is free — every host is unreachable, lacks the model," >&2
    echo "     or already has a group running against it. Check with:" >&2
    echo "       ls $LOCK_ROOT" >&2
    exit 1
  fi
  [ -n "${OLLAMA_URL:-}" ] || { echo "[dg] ERROR: no Ollama host available." >&2; exit 1; }
  CLAIMED="$LOCK_ROOT/$(_host_slug "$OLLAMA_URL").lock"
fi
VISION_MODEL="${DG_VISION_MODEL:-$MODEL}"

export PUBLISHER_DIRECT=1

echo "[dg] group=$LABEL backend=$BACKEND model=$MODEL host=$OLLAMA_URL"

# --no-fallback: never silently reroute to another host/model — that would invalidate the
# run's provenance. The host is polled until it answers instead.
# The two-model cross-check is ON for a panel (PANEL_XCHECK=0 turns it off): the second
# reader is picked from the other family — qwen3.8 primary × gpt-oss:120b, on e-INFRA
# qwen3.8-27b × gpt-oss-120b — by scholarv2.secondary_for, so a panel record carries a 'confirmed'/'unconfirmed' verdict.
# It roughly doubles the LLM cost; the dg-* groups still pass --no-xcheck themselves.
XCHECK_ARGS=()
# `[ ... ] && x=y` as a statement returns 1 when the test fails, which under `set -e` would
# end the script before the run ever starts — hence if/fi.
if [ "${PANEL_XCHECK:-1}" = "0" ]; then XCHECK_ARGS=(--no-xcheck); fi

python -m pharmacolib.pk.scholar_agent_set \
  --source "$LABEL" \
  --no-fallback \
  "${XCHECK_ARGS[@]+"${XCHECK_ARGS[@]}"}" \
  "${BACKEND_ARGS[@]+"${BACKEND_ARGS[@]}"}" \
  --model "$MODEL" \
  --vision-model "$VISION_MODEL" \
  --ollama-url "$OLLAMA_URL" \
  "$@"

# ── findings: what this run leaves for the curator ───────────────────────────────────────
# Counting a finished run by hand (verdict mix, recurring log complaints, record outcomes) is
# mechanical and was the part skipped whenever several groups landed at once. run_findings
# does the counting and appends a FACTUAL draft to the improvements notes file; the judgement stays
# with whoever curates it. Never fatal: a group's extraction is on disk by this point.
# The run's own stage trace → data/runs/traces/<label>.html (pk.trace records it as the run
# goes, so a killed run still has one). Never fatal.
# the species each record's paper was measured in (pk.species) — see run-group.sh
python -m pharmacolib.pk.species --backfill --source "$LABEL" --backend "$BACKEND" \
  --model "$MODEL" --ollama-url "$OLLAMA_URL" \
  || echo "[dg] WARNING: species pass failed for $LABEL — extraction is unaffected"
python -m pharmacolib.pk.trace "$LABEL" >/dev/null 2>&1 || true

# The entry's findings + improvements are drafted by the run's own local model; a run on an
# external host (ollama.com, an API) leaves it to the default local host.
FINDINGS_LLM=()
case "${OLLAMA_URL:-}" in http://*) FINDINGS_LLM=(--llm-url "$OLLAMA_URL" --llm-model "$MODEL") ;; esac
python -m pharmacolib.pk.run_findings "$LABEL" --append "${FINDINGS_LLM[@]+"${FINDINGS_LLM[@]}"}" \
  || echo "[dg] WARNING: findings report failed for $LABEL — run it by hand"
