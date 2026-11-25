#!/usr/bin/env bash
# Shared per-target lock for the full scholar→engineer→reviewer workflows.
# Source this file, call claim_job_lock <key> <description>, and release in EXIT/SIGTERM traps.

JOB_LOCK_ROOT="${JOB_LOCK_ROOT:-${REPO_ROOT:-$(git rev-parse --show-toplevel)}/data/runs/.job-locks}"
JOB_LOCK_PATHS=()

_job_lock_slug() { printf '%s' "$1" | tr -c 'a-zA-Z0-9' '_'; }

resource_slot_count() {
  local root="$1" key="$2" slug lock owner count=0
  slug="$(_job_lock_slug "$key")"
  for lock in "$root/$slug.lock" "$root/${slug}_"*.lock; do
    [ -d "$lock" ] || continue
    owner="$(head -1 "$lock/owner" 2>/dev/null || true)"
    if [ -n "$owner" ] && kill -0 "$owner" 2>/dev/null; then
      count=$((count + 1))
    fi
  done
  echo "$count"
}

_claim_job_lock_once() {
  local key="$1" description="${2:-$1}" lock owner
  lock="$JOB_LOCK_ROOT/$(_job_lock_slug "$key").lock"
  mkdir -p "$JOB_LOCK_ROOT"
  if ! mkdir "$lock" 2>/dev/null; then
    owner="$(head -1 "$lock/owner" 2>/dev/null || true)"
    if [ -n "$owner" ] && kill -0 "$owner" 2>/dev/null; then
      echo "[job-lock] $key is already being processed ($description; pid $owner)" >&2
      return 1
    fi
    if [ -z "$owner" ]; then
      local changed age
      changed="$(stat -c %Y "$lock" 2>/dev/null || echo 0)"
      age=$(( $(date +%s) - changed ))
      if [ "$changed" -gt 0 ] && [ "$age" -lt 5 ]; then
        echo "[job-lock] $key is being claimed by another launcher" >&2
        return 1
      fi
    fi
    rm -rf -- "$lock"
    mkdir "$lock" 2>/dev/null || {
      echo "[job-lock] could not acquire $key" >&2
      return 1
    }
  fi
  printf '%s\n%s\n' "$$" "$description" >"$lock/owner"
  JOB_LOCK_PATHS+=("$lock")
}

claim_job_lock() {
  local key="$1"
  while ! _claim_job_lock_once "$@"; do
    # Only drug/toxin claims wait here; slot selection must try every slot without blocking
    # on the first one. The slot helper below handles waiting after exhausting them all.
    [[ "$key" == drug:* || "$key" == toxin:* ]] && [ "${DG_WAIT_FOR_RESOURCE:-0}" = 1 ] || return 1
    echo "[job-lock] waiting for $key"
    sleep "${DG_RESOURCE_POLL_SECONDS:-60}"
  done
}

# claim_job_slots <resource-key> <description> [capacity]
# Claims one slot under the same lock names used by the Ollama wrappers. Capacity is a soft
# limit: DG_ALLOW_RESOURCE_OVERLAP=1 lets an operator claim an overflow slot after the dashboard
# has warned them about existing concurrent work.
_claim_job_slots_once() {
  local key="$1" description="$2" capacity="${3:-${DG_RESOURCE_SLOTS:-1}}"
  local slot slot_key
  case "$capacity" in ''|*[!0-9]*) capacity=1 ;; esac
  [ "$capacity" -ge 1 ] || capacity=1
  [ "$capacity" -le 64 ] || capacity=64
  local count
  count="$(resource_slot_count "$JOB_LOCK_ROOT" "$key")"
  if [ "$count" -lt "$capacity" ]; then
    for ((slot = 1; slot <= capacity; slot++)); do
      slot_key="$key"
      [ "$slot" -eq 1 ] || slot_key="$key#$slot"
      if _claim_job_lock_once "$slot_key" "$description (slot $slot/$capacity)"; then
        return 0
      fi
    done
  fi
  if [ "${DG_ALLOW_RESOURCE_OVERLAP:-0}" = 1 ]; then
    for ((slot = capacity + 1; slot <= capacity + 64; slot++)); do
      slot_key="$key#$slot"
      if _claim_job_lock_once "$slot_key" "$description (parallel overflow slot $slot)"; then
        echo "[job-lock] WARNING: $description is using overflow resource slot $slot (capacity $capacity)" >&2
        return 0
      fi
    done
  fi
  echo "[job-lock] all $capacity slot(s) for $key are already claimed" >&2
  return 1
}

claim_job_slots() {
  while ! _claim_job_slots_once "$@"; do
    [ "${DG_WAIT_FOR_RESOURCE:-0}" = 1 ] || return 1
    echo "[job-lock] waiting for a resource slot on $1"
    sleep "${DG_RESOURCE_POLL_SECONDS:-60}"
  done
}

release_job_lock() {
  local lock
  for lock in "${JOB_LOCK_PATHS[@]}"; do
    [ -z "$lock" ] || rm -rf -- "$lock" 2>/dev/null || true
  done
  JOB_LOCK_PATHS=()
}
