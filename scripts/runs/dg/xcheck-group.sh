#!/usr/bin/env bash
#
# scripts/runs/dg/xcheck-group.sh — add the two-model CROSS-CHECK to a group that already ran.
#
# Every dg-* group so far ran with --no-xcheck: the records exist, the agreement verdict does
# not. This re-reads only what is already extracted (the papers named by _interpretv2 /
# _interpretpd / _interpretpgx) with a second model of the other family — a qwen run is
# checked by gpt-oss:120b, a gpt-oss run by qwen3.8:27b-mtp-q8_0 (scholarv2.secondary_for) —
# and writes _xcheckv2.yaml / _crosscheckpd.yaml / _crosscheckpgx.yaml plus the reliability
# block inside each primary record. screen/locate/transcribe/interpret/validate are NOT re-run,
# so this costs roughly the LLM half of one pass over the group's accepted papers.
#
#   scripts/runs/dg/xcheck-group.sh dg-A07E                    # pk+pd+pgx, host from the pool
#   scripts/runs/dg/xcheck-group.sh dg-A07E --domains pk       # popPK only (the cheapest)
#   DG_OLLAMA_URL=http://example.invalid scripts/runs/dg/xcheck-group.sh dg-A07E
#   scripts/runs/dg/xcheck-group.sh dg-A07E --start-from mesalazine --force
#
# Host handling is run-group.sh's: the same mkdir lock under data/runs/.hosts/, so a
# cross-check and a group run never exceed capacity. Only the secondary reader is called;
# the primary model is attribution for the existing records, not a host requirement.
# Log: xcheck-<label>.log.
set -euo pipefail

LABEL="${1:?usage: xcheck-group.sh dg-<ATC> [extra pk.crosscheck args]}"
shift

SCRIPT="$(readlink -f -- "${BASH_SOURCE[0]}")"
REPO_ROOT="$(git -C "$(dirname -- "$SCRIPT")" rev-parse --show-toplevel)"
source "$HOME/venv/bin/activate"
cd "$REPO_ROOT"

source "$REPO_ROOT/scripts/lib/run_logged.sh"
detach_self "xcheck-${LABEL}.log" "$LABEL" "$@"
source "$REPO_ROOT/scripts/lib/job_lock.sh"
mapfile -t GROUP_DRUGS < <(python -m pharmacolib.drug_groups --show "$LABEL" \
  | sed -n 's/^  //p')
[ "${#GROUP_DRUGS[@]}" -gt 0 ] || { echo "[xcheck] no drugs resolved for $LABEL" >&2; exit 2; }
for drug in "${GROUP_DRUGS[@]}"; do
  claim_job_lock "drug:$drug" "cross-check $LABEL / $drug" || exit 3
done
trap release_job_lock EXIT

DG_HOSTS="${DG_HOSTS:-${OLLAMA_HOST:-http://127.0.0.1:11434}|}"
DEFAULT_MODEL="${DG_MODEL:-qwen3.8:27b-mtp-q8_0}"
XCHECK_MODEL="${DG_XCHECK_MODEL:-gpt-oss:120b}"
LOCK_ROOT="$REPO_ROOT/data/runs/.hosts"
CLAIMED=""
release_host() { [ -n "$CLAIMED" ] && rm -rf "$CLAIMED" 2>/dev/null || true; }
release_all_locks() { release_host; release_job_lock; }
trap release_all_locks EXIT
trap 'release_all_locks; exit 143' INT TERM
_host_slug() { printf '%s' "$1" | tr -c 'a-zA-Z0-9' '_'; }

claim_host() {
  local lock; lock="$LOCK_ROOT/$(_host_slug "$1").lock"
  mkdir -p "$LOCK_ROOT"
  if mkdir "$lock" 2>/dev/null; then
    printf '%s\n%s\n' "$$" "xcheck:$LABEL" >"$lock/owner"; CLAIMED="$lock"; return 0
  fi
  local owner; owner="$(head -1 "$lock/owner" 2>/dev/null || true)"
  if [ -n "$owner" ] && kill -0 "$owner" 2>/dev/null; then return 1; fi
  rm -rf "$lock"
  if mkdir "$lock" 2>/dev/null; then
    printf '%s\n%s\n' "$$" "xcheck:$LABEL" >"$lock/owner"; CLAIMED="$lock"; return 0
  fi
  return 1
}
host_has_model() {
  local tags; tags="$(curl -s -m 8 "$1/api/tags" 2>/dev/null)" || return 1
  [ -n "$tags" ] || return 1
  printf '%s' "$tags" | grep -Fq "$2"
}

BACKEND="${DG_BACKEND:-${PK_BACKEND:-einfracz}}"   # default e-INFRA since 2026-11-02; DG_BACKEND=ollama for the host pool
BACKEND_ARGS=()
if [ "$BACKEND" != "ollama" ]; then
  # An OpenAI-compatible API (DG_BACKEND=einfracz …): no host pool, no lock. Only the SECOND
  # reader is called — the primary model is the label of the records (pk.crosscheck reads it
  # from the group's run record here), so a group extracted by a model this API does not serve
  # (glm-5.3-flash, gpt-6-luna, an Ollama tag) is still checked. The second reader is the other
  # family on the same API: a GPT-family primary (gpt-oss, gpt-6-luna …) is read by
  # DG_XCHECK_QWEN (default qwen3.8-27b), anything else by DG_XCHECK_GPT (default gpt-oss-120b).
  # DG_XCHECK_MODEL pins one model for every group.
  OLLAMA_URL="$BACKEND"
  BACKEND_ARGS=(--backend "$BACKEND")
  DEFAULT_MODEL="${DG_MODEL:-$(python3 -c "import json,sys; print(json.load(open('data/runs/$LABEL.json')).get('model') or '')" 2>/dev/null)}"
  if [ -z "${DG_XCHECK_MODEL:-}" ]; then
    case "${DEFAULT_MODEL,,}" in
      *gpt*) XCHECK_MODEL="${DG_XCHECK_QWEN:-qwen3.8-27b}" ;;
      *)     XCHECK_MODEL="${DG_XCHECK_GPT:-gpt-oss-120b}" ;;
    esac
  fi
  case "$BACKEND" in
    openai)    RESOURCE_LOCK_KEY="${OPENAI_BASE_URL:-https://api.openai.com/v1}" ;;
    einfracz)  RESOURCE_LOCK_KEY="${EINFRACZ_BASE_URL:-https://llm.ai.e-infra.cz/v1/}" ;;
    anthropic) RESOURCE_LOCK_KEY="${ANTHROPIC_BASE_URL:-https://api.anthropic.com}" ;;
    *)         RESOURCE_LOCK_KEY="$BACKEND" ;;
  esac
  RESOURCE_LOCK_KEY="${RESOURCE_LOCK_KEY%/}"
  busy="$(python -m pharmacolib.pk.run_state --busy-hosts 2>/dev/null || true)"
  if [ "${DG_ALLOW_RESOURCE_OVERLAP:-0}" != 1 ] && [ "${DG_WAIT_FOR_RESOURCE:-0}" != 1 ] \
      && { printf '%s\n' "$busy" | grep -Fqx "$RESOURCE_LOCK_KEY" \
        || printf '%s\n' "$busy" | grep -Fqx "$BACKEND"; }; then
    echo "[xcheck] provider $BACKEND is already in use by a live run record" >&2; exit 1
  fi
  JOB_LOCK_ROOT="$LOCK_ROOT"
  claim_job_slots "$RESOURCE_LOCK_KEY" "cross-check $LABEL / resource $BACKEND" \
    "${DG_RESOURCE_SLOTS:-1}" || exit 1
  echo "[xcheck] backend $BACKEND resource claimed — primary (label) ${DEFAULT_MODEL:-?}, second reader $XCHECK_MODEL"
elif [ -n "${DG_OLLAMA_URL:-}" ]; then
  OLLAMA_URL="${DG_OLLAMA_URL%/}"
  busy="$(python -m pharmacolib.pk.run_state --busy-hosts 2>/dev/null || true)"
  if [ "${DG_ALLOW_RESOURCE_OVERLAP:-0}" != 1 ] && [ "${DG_WAIT_FOR_RESOURCE:-0}" != 1 ] \
      && printf '%s\n' "$busy" | grep -Fqx "${OLLAMA_URL%/}"; then
    echo "[xcheck] resource is already present in a live run record ($OLLAMA_URL)" >&2; exit 1
  fi
  JOB_LOCK_ROOT="$LOCK_ROOT"
  claim_job_slots "$OLLAMA_URL" "cross-check $LABEL / resource $OLLAMA_URL" \
    "${DG_RESOURCE_SLOTS:-1}" || exit 1
  if [[ "$OLLAMA_URL" != https://ollama.com* ]] \
       && ! host_has_model "$OLLAMA_URL" "$XCHECK_MODEL"; then
    echo "[xcheck] ERROR: resource does not serve $XCHECK_MODEL" >&2
    exit 1
  fi
  echo "[xcheck] host pinned and claimed: $OLLAMA_URL"
else
  OLLAMA_URL=""
  while IFS= read -r entry; do
    [ -n "$entry" ] || continue
    url="${entry%%|*}"
    # The primary was already read; only the secondary must be served here.
    host_has_model "$url" "$XCHECK_MODEL"  || { echo "[xcheck]   skip $url — no $XCHECK_MODEL" >&2; continue; }
    slot_count="$(resource_slot_count "$LOCK_ROOT" "$url")"
    if [ "$slot_count" -gt 0 ]; then
      echo "[xcheck]   skip $url — $slot_count resource slot(s) already claimed" >&2; continue
    fi
    claim_host "$url" || { echo "[xcheck]   skip $url — busy" >&2; continue; }
    OLLAMA_URL="$url"; break
  done <<<"$DG_HOSTS"
  [ -n "$OLLAMA_URL" ] || { echo "[xcheck] no free host serving $XCHECK_MODEL"; exit 1; }
  echo "[xcheck] host claimed: $OLLAMA_URL"
fi

GROBID_URL="${GROBID_URL:-http://localhost:8070}"
if ! curl -s -m 3 "$GROBID_URL/api/isalive" 2>/dev/null | grep -q true; then
  echo "[xcheck] GROBID not answering at $GROBID_URL — starting it"
  "$REPO_ROOT/scripts/run_grobid.sh" >/dev/null 2>&1 &
  for _ in $(seq 1 60); do
    curl -s -m 3 "$GROBID_URL/api/isalive" 2>/dev/null | grep -q true && break
    sleep 5
  done
fi

export PK_SCHOLAR_XCHECK=1
echo "[xcheck] $LABEL: $DEFAULT_MODEL × $XCHECK_MODEL on $OLLAMA_URL"
MODEL_ARGS=()
[ -n "$DEFAULT_MODEL" ] && MODEL_ARGS=(--model "$DEFAULT_MODEL")
python -m pharmacolib.pk.crosscheck --source "$LABEL" \
  "${MODEL_ARGS[@]+"${MODEL_ARGS[@]}"}" --xcheck-model "$XCHECK_MODEL" \
  "${BACKEND_ARGS[@]+"${BACKEND_ARGS[@]}"}" \
  --ollama-url "$OLLAMA_URL" --grobid-url "$GROBID_URL" "$@"
echo "[xcheck] GROUP XCHECKED $LABEL"
