#!/usr/bin/env bash
#
# scripts/runs/dg/rerun-all-compare.sh — re-run every ATC group that ran before, --force,
# two at a time, keeping a BEFORE snapshot per group and writing a comparison report when
# each group finishes.
#
#   scripts/runs/dg/rerun-all-compare.sh                      # all groups with a past record
#   scripts/runs/dg/rerun-all-compare.sh --groups dg-A11C,dg-C09A
#   scripts/runs/dg/rerun-all-compare.sh --max 1 --start-at dg-B01A-1
#   touch data/runs/.runtime/dg-rerun-stop                    # finish running groups, start none
#   kill -TERM -$(cat dg-rerun-all.log.pid)                   # stop the queue (groups run on)
#
# SEVERAL LANES over one list (e.g. an API lane and an Ollama host): start one instance per
# lane with its own DG_RERUN_LOG and the lane's DG_* settings, all given the same --groups
# and --claim-dir. Each instance claims a group (mkdir, atomic) before starting it, so the
# lanes share the work and a faster lane simply takes more groups:
#   DG_RERUN_LOG=dg-rerun-api.log DG_BACKEND=einfracz DG_MODEL=qwen3.8-27b \
#     DG_RESOURCE_SLOTS=4 DG_WAIT_FOR_RESOURCE=1 \
#     scripts/runs/dg/rerun-all-compare.sh --groups "$LIST" --max 4 --claim-dir data/runs/.runtime/claims
#   DG_RERUN_LOG=dg-rerun-node03.log DG_OLLAMA_URL=http://example.invalid \
#     scripts/runs/dg/rerun-all-compare.sh --groups "$LIST" --max 1 --claim-dir data/runs/.runtime/claims
#
# PER GROUP
#   pre    knowledgebase/_snapshots/<label>-<stamp>/ — every drug's papers/_*.yaml, models/,
#          sim/, websim/, the group's run record (data/runs/<label>.json) and its previous
#          scholar log; then CODE_COMMIT_BEFORE.
#   run    scripts/runs/dg/run-group.sh <label> --force  (run-group.sh: picks + locks a free q8 host,
#          GROBID/memory pre-flight, scholar_agent_set --force). A group that refuses to
#          start (no free host, low memory) is retried after a wait — the queue never drops it.
#   post   post-group.sh: engineer_agent_set (content-aware skip), fmu payloads, reviewer_agent_set --force
#          (deterministic), docs.build_set for the group; then compare-group.py writes
#          <snapshot>/COMPARE.md. The line "GROUP DONE <label> → <snapshot>/COMPARE.md" in
#          dg-rerun-all.log marks it.
#
# HOSTS. run-group.sh claims hosts with a lock, but a panel run started by
# orchestrate-set.sh (ddd/dph rerun-compare) holds none, so this script first waits for any
# *-rerun-compare.log.pid still alive — starting a group beside a panel would serialise both
# on one GPU.
set -uo pipefail
SCRIPT="$(readlink -f -- "${BASH_SOURCE[0]}")"
REPO_ROOT="$(git -C "$(dirname -- "$SCRIPT")" rev-parse --show-toplevel)"
source "$HOME/venv/bin/activate"
cd "$REPO_ROOT"
source "$REPO_ROOT/scripts/lib/run_logged.sh"
detach_self "${DG_RERUN_LOG:-dg-rerun-all.log}" "$@"

export REQUESTS_CA_BUNDLE=/etc/ssl/certs/ca-certificates.crt
export PK_OLLAMA_NO_FALLBACK=1

MAX=2; GROUP_LIST=""; START_AT=""; POLL=60; RETRY_WAIT=300; CLAIM_DIR=""
while [ $# -gt 0 ]; do
  case "$1" in
    --max)      MAX="$2"; shift 2 ;;
    --groups)   GROUP_LIST="$2"; shift 2 ;;
    --start-at) START_AT="$2"; shift 2 ;;
    --poll)     POLL="$2"; shift 2 ;;
    --claim-dir) CLAIM_DIR="$2"; shift 2 ;;
    *) echo "unknown argument: $1" >&2; exit 2 ;;
  esac
done
mkdir -p "$REPO_ROOT/data/runs/.runtime"
STOP_FILE="$REPO_ROOT/data/runs/.runtime/dg-rerun-stop"
rm -f "$STOP_FILE"
say() { echo "[dg-rerun-all] $(date '+%F %T')  $*"; }

# ── the queue: registry order, restricted to groups that have run before ─────────────────
if [ -n "$GROUP_LIST" ]; then
  QUEUE=(${GROUP_LIST//,/ })
else
  mapfile -t QUEUE < <(python - "$START_AT" <<'PY'
import json, sys
from pathlib import Path
repo = Path.cwd()
start = sys.argv[1]
order = [ln.split()[0] for ln in __import__("subprocess").run(
    [sys.executable, "-m", "pharmacolib.drug_groups", "--list"],
    capture_output=True, text=True).stdout.splitlines() if ln.strip().startswith("dg-")]
seen = set()
out = []
for lab in order:
    rec = repo / "data" / "runs" / f"{lab}.json"
    if not rec.is_file():
        continue
    st = (json.loads(rec.read_text()) or {}).get("status")
    if st not in ("finished", "interrupted"):
        continue
    out.append(lab)
if start and start in out:
    out = out[out.index(start):]
print("\n".join(out))
PY
)
fi
say "queue: ${#QUEUE[@]} group(s), max $MAX at a time: ${QUEUE[*]}"

# ── wait for panel runs that hold no host lock ───────────────────────────────────────────
panels_alive() {
  local f pid
  for f in "$REPO_ROOT"/logs/*-rerun-compare.log.pid; do
    [ -f "$f" ] || continue
    pid="$(cat "$f" 2>/dev/null || true)"
    [ -n "$pid" ] && kill -0 -- "-$pid" 2>/dev/null && return 0
    [ -n "$pid" ] && kill -0 "$pid" 2>/dev/null && return 0
  done
  return 1
}
while panels_alive; do
  say "waiting: a panel rerun (ddd/dph) is still using a host — polling every 5 min"
  sleep 300
done

# ── per-group pre / post ──────────────────────────────────────────────────────────────────
snapshot_group() {   # label -> prints snapshot dir
  local label="$1" stamp snap
  stamp="$(date '+%Y%m%d-%H%M')"
  snap="$REPO_ROOT/knowledgebase/_snapshots/$label-$stamp"
  python - "$snap" "$label" <<'PY'
import shutil, sys
from pathlib import Path
from pharmacolib import paths
snap, label = Path(sys.argv[1]), sys.argv[2]
n = 0
for d in paths.resolve_source_dirs(label):
    if d is None:
        continue
    dst = snap / d.parent.name / d.name
    dst.mkdir(parents=True, exist_ok=True)
    if (d / "manifest.yaml").is_file():
        shutil.copy2(d / "manifest.yaml", dst / "manifest.yaml")
    (dst / "papers").mkdir(exist_ok=True)
    for f in sorted((d / "papers").glob("_*.yaml")):
        shutil.copy2(f, dst / "papers" / f.name)
    for sub in ("models", "sim", "websim"):
        if (d / sub).is_dir():
            shutil.copytree(d / sub, dst / sub, dirs_exist_ok=True)
    n += 1
print(f"  {label}: {n} drug dir(s) snapshotted")
PY
  [ -f "$REPO_ROOT/data/runs/$label.json" ] && cp "$REPO_ROOT/data/runs/$label.json" "$snap/record_before.json"
  [ -f "$REPO_ROOT/logs/scholar-$label.log" ] && cp "$REPO_ROOT/logs/scholar-$label.log" "$snap/scholar-$label.prev.log"
  git -C "$REPO_ROOT" rev-parse --short HEAD > "$snap/CODE_COMMIT_BEFORE"
  printf '%s\n' "$snap"
}

post_group() {       # label snapshot — the pass itself lives in post-group.sh so a group
                     # resumed by hand after a crash gets the same one against its ORIGINAL
                     # BEFORE snapshot (see that file's header).
  "$REPO_ROOT/scripts/runs/dg/post-group.sh" "$1" "$2"
}

# ── the loop ──────────────────────────────────────────────────────────────────────────────
# slot state: label, launcher pid, snapshot dir, start epoch
declare -a S_LABEL=() S_PID=() S_SNAP=() S_START=()
i=0
launch() {           # label -> fills a slot
  local label="$1" snap
  say "pre $label: snapshot"
  snap="$(snapshot_group "$label" | tail -1)"
  say "start $label (scholar --force)"
  ( env -u RUN_LOGGED_CHILD RUN_LOGGED_FOLLOW=0 "$REPO_ROOT/scripts/runs/dg/run-group.sh" "$label" --force \
      </dev/null >/dev/null 2>&1 ) &
  S_LABEL+=("$label"); S_PID+=("$!"); S_SNAP+=("$snap"); S_START+=("$(date +%s)")
}
RETRY=()
while :; do
  # reap finished slots
  for k in "${!S_PID[@]}"; do
    if ! kill -0 "${S_PID[$k]}" 2>/dev/null; then
      wait "${S_PID[$k]}"; rc=$?
      label="${S_LABEL[$k]}"; snap="${S_SNAP[$k]}"; t0="${S_START[$k]}"
      unset 'S_LABEL[k]' 'S_PID[k]' 'S_SNAP[k]' 'S_START[k]'
      S_LABEL=("${S_LABEL[@]}"); S_PID=("${S_PID[@]}"); S_SNAP=("${S_SNAP[@]}"); S_START=("${S_START[@]}")
      if [ "$rc" -ne 0 ] && [ $(( $(date +%s) - t0 )) -lt 120 ]; then
        say "$label refused to start (exit $rc, <2 min) — re-queued after ${RETRY_WAIT}s"
        rm -rf "$snap"; RETRY+=("$label"); sleep "$RETRY_WAIT"
      else
        say "$label scholar finished (exit $rc, $(( ($(date +%s) - t0) / 60 )) min)"
        # G22 — a killed/OOM'd scholar now closes its record as 'interrupted' (run-group.sh
        # trap + scholar_agent_set's signal handler). Do not run the post-pass and print
        # GROUP DONE over a half-done group: leave the snapshot as its BEFORE and say so, so
        # `resume-group.sh <label> <snapshot> <drug>` can finish it against the same BEFORE.
        st="$(python -m pharmacolib.pk.run_state "$label" 2>/dev/null | awk '{print $2}')"
        if [ "$st" = interrupted ] || [ "$st" = failing ]; then
          say "GROUP INTERRUPTED $label (record: $st) — post-pass skipped; BEFORE snapshot kept at ${snap#$REPO_ROOT/}"
        else
          post_group "$label" "$snap"
        fi
      fi
      # The arrays were re-packed: the indices this loop enumerated are stale, and under
      # set -u the next "${S_PID[$k]}" is unbound (which is how the first run of this
      # script died after its first GROUP DONE). Re-enumerate from the top.
      break
    fi
  done
  # fill slots
  while [ "${#S_PID[@]}" -lt "$MAX" ] && [ ! -f "$STOP_FILE" ]; do
    if [ "$i" -lt "${#QUEUE[@]}" ]; then
      if [ -n "$CLAIM_DIR" ]; then
        mkdir -p "$CLAIM_DIR"
        if ! mkdir "$CLAIM_DIR/${QUEUE[$i]}" 2>/dev/null; then
          i=$((i + 1)); continue          # another lane took it
        fi
        echo "$$ $(date -Is)" > "$CLAIM_DIR/${QUEUE[$i]}/by"
      fi
      launch "${QUEUE[$i]}"; i=$((i + 1))
    elif [ "${#RETRY[@]}" -gt 0 ]; then
      launch "${RETRY[0]}"; RETRY=("${RETRY[@]:1}")
    else
      break
    fi
    sleep 20      # let run-group take its host lock before the next launch reads the pool
  done
  if [ "${#S_PID[@]}" -eq 0 ]; then
    if [ -f "$STOP_FILE" ]; then say "stop file present — queue stopped at $i/${#QUEUE[@]}"; break; fi
    if [ "$i" -ge "${#QUEUE[@]}" ] && [ "${#RETRY[@]}" -eq 0 ]; then say "ALL DONE — ${#QUEUE[@]} group(s)"; break; fi
  fi
  sleep "$POLL"
done
