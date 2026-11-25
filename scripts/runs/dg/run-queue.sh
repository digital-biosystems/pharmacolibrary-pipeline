#!/usr/bin/env bash
#
# scripts/runs/dg/run-queue.sh — keep N ATC run groups going, in registry order, until told to stop.
#
#   scripts/runs/dg/run-queue.sh --start-at dg-B01A-4          # 2 at a time, the default
#   scripts/runs/dg/run-queue.sh --start-at dg-B02A --max 3
#   scripts/runs/dg/run-queue.sh --start-at dg-B01A-4 --dry-run
#
# Groups are independent and each takes hours, so the corpus is worked through a few at a
# time. Doing that by hand means watching for a finish and launching the next, which is how
# a host sits idle overnight. This waits instead.
#
# It does NOT decide which host a group runs on: run-group.sh already picks a reachable,
# unclaimed host from its pool and takes a mkdir lock. The queue only holds the number of
# concurrent groups, so the two mechanisms cannot disagree about what is free.
#
# TO STOP IT
#   touch data/runs/.runtime/dg-queue-stop     finishes the groups now running, starts nothing new
#   kill -TERM -$(cat logs/dg-queue.log.pid)   stops the queue at once; running groups continue
#
# A SECOND QUEUE (another lane: a cloud model, an API) runs beside the first with its own log,
# its own stop file and its own slots:
#   DG_QUEUE_LOG=dg-queue-cloud.log DG_QUEUE_OWN=1 DG_OLLAMA_URL=https://ollama.com \
#     DG_MODEL=glm-5.3-flash scripts/runs/dg/run-queue.sh --groups <its groups> --max 1
#   DG_QUEUE_LOG   log (default logs/dg-queue.log); stop file data/runs/.runtime/<log name>-stop
#   DG_QUEUE_OWN=1 count only this queue's own groups as running — without it every live
#                  group, whichever lane started it, takes one of this queue's slots
# The lanes must get DISJOINT group lists: with --include-finished a queue re-runs a group
# the other lane has just finished.
#
#   DG_QUEUE_AFTER="dg-X,dg-Y"  re-run these groups on THIS queue once they are not running
#                  anywhere: queued whatever their state, deferred to the back while another
#                  lane still runs them, and not counted in this queue's slots until this
#                  queue starts them (moving a group that a lane ran on broken code).
#
# Either way the groups themselves are untouched — they are separate detached jobs, and a
# group already running always runs to completion.
set -euo pipefail

SCRIPT="$(readlink -f -- "${BASH_SOURCE[0]}")"
REPO_ROOT="$(git -C "$(dirname -- "$SCRIPT")" rev-parse --show-toplevel)"
source "$HOME/venv/bin/activate"
cd "$REPO_ROOT"

# GROUP_LIST, not GROUPS: bash reserves GROUPS for the caller's group IDs, silently drops a
# string assigned to it, and expands $GROUPS to the primary GID — so --groups quietly queued a
# group called "1000".
START_AT=""; MAX=2; DRY=0; POLL=60; GROUP_LIST=""; RESUME=1; INCLUDE_FAILING=0; INCLUDE_FINISHED=0
while [ $# -gt 0 ]; do
  case "$1" in
    --start-at) START_AT="$2"; shift 2 ;;
    --groups)   GROUP_LIST="$2";   shift 2 ;;
    --max)      MAX="$2";      shift 2 ;;
    --poll)     POLL="$2";     shift 2 ;;
    --dry-run)  DRY=1;         shift ;;
    --no-resume) RESUME=0;     shift ;;   # do not prepend interrupted groups from elsewhere in the registry
    --include-failing) INCLUDE_FAILING=1; shift ;;
    --include-finished) INCLUDE_FINISHED=1; shift ;;   # re-run finished groups too (a --force pass)
    *) echo "unknown argument: $1" >&2; exit 2 ;;
  esac
done
[ -n "$START_AT" ] || [ -n "$GROUP_LIST" ] || {
  echo "one of --start-at <group> or --groups <a,b,c> is required" >&2; exit 2; }
[ -z "$START_AT" ] || [ -z "$GROUP_LIST" ] || {
  echo "--start-at and --groups are mutually exclusive" >&2; exit 2; }

LOGDIR="${RUN_LOGGED_DIR:-logs}"
QUEUE_LOG="${DG_QUEUE_LOG:-dg-queue.log}"
case "$QUEUE_LOG" in */*) ;; *) QUEUE_LOG="$LOGDIR/$QUEUE_LOG" ;; esac   # bare name -> logs/
# DG_QUEUE_RUNNER: the per-group script this queue starts (default run-group.sh). With
# xcheck-group.sh the queue runs cross-checks instead of extractions; a runner's log and pid
# file are <prefix>-<label>.log[.pid], the prefix being xcheck for xcheck-group.sh, else scholar.
RUNNER="${DG_QUEUE_RUNNER:-run-group.sh}"
case "$RUNNER" in xcheck-group.sh) LOGPFX=xcheck ;; *) LOGPFX=scholar ;; esac
_qname="$(basename -- "$QUEUE_LOG")"
mkdir -p data/runs/.runtime
if [ "$_qname" = dg-queue.log ]; then STOP_FILE=data/runs/.runtime/dg-queue-stop
else STOP_FILE="data/runs/.runtime/${_qname%.log}-stop"; fi
rm -f "$STOP_FILE"

if [ "$DRY" -eq 0 ]; then
  source "$REPO_ROOT/scripts/lib/run_logged.sh"
  _flags=(--max "$MAX" --poll "$POLL")
  [ "$RESUME" -eq 1 ] || _flags+=(--no-resume)
  [ "$INCLUDE_FAILING" -eq 0 ] || _flags+=(--include-failing)
  [ "$INCLUDE_FINISHED" -eq 0 ] || _flags+=(--include-finished)
  if [ -n "$GROUP_LIST" ]; then
    detach_self "$QUEUE_LOG" --groups "$GROUP_LIST" "${_flags[@]}"
  else
    detach_self "$QUEUE_LOG" --start-at "$START_AT" "${_flags[@]}"
  fi
fi

# --groups runs exactly the groups named, in the order given. Registry order is the wrong
# order when the point is to finish what was interrupted: the interrupted groups are scattered
# through the registry (dg-B03A-2 … dg-N03A-2), so --start-at would run every never-run group
# that happens to sit between them first.
if [ -n "$GROUP_LIST" ]; then
  mapfile -t ALL < <(printf '%s\n' "$GROUP_LIST" | tr ',' '\n' | sed '/^[[:space:]]*$/d')
  START_AT="${ALL[0]}"
else
  mapfile -t ALL < <(python -m pharmacolib.drug_groups --list \
                     | awk '{print $1}' | grep '^dg-')
fi
# One run_state call for every label, not one per label: 397 subprocesses took minutes.
declare -A STATE
while read -r lb st _; do [ -n "$lb" ] && STATE["$lb"]="$st"; done \
  < <(python -m pharmacolib.pk.run_state 2>/dev/null)

QUEUE=()
declare -A QUEUED
declare -A INLIST                  # this queue's own groups (DG_QUEUE_OWN=1 counts only these)
for g in "${ALL[@]}"; do INLIST["$(echo "$g" | tr -d '[:space:]')"]=1; done
declare -A AFTER STARTED           # DG_QUEUE_AFTER groups; groups this queue has started
while read -r g; do [ -n "$g" ] && AFTER["$g"]=1; done \
  < <(printf '%s\n' "${DG_QUEUE_AFTER:-}" | tr ',' '\n' | tr -d ' \t')
group_live() {   # <label> — 0 if a run of this group is alive (whichever lane started it)
  local p; p=$(cat "$LOGDIR/$LOGPFX-$1.log.pid" 2>/dev/null) || return 1
  [ -n "$p" ] && kill -0 "-$p" 2>/dev/null
}
# DG_QUEUE_OWN=1 counts a run as one of this queue's slots only by its PID: the run of a
# listed group that was alive when this queue started (a restart keeps counting what it
# inherited), or one this queue launched. Matching by label alone made a lane count a group
# that ANOTHER lane had since started again (a re-run moved to it) as its own.
declare -A OWNPID
for lab in "${!INLIST[@]}"; do
  [ -z "${AFTER[$lab]:-}" ] || continue
  p=$(cat "$LOGDIR/$LOGPFX-$lab.log.pid" 2>/dev/null || true)
  if [ -n "$p" ] && kill -0 "-$p" 2>/dev/null; then OWNPID["$lab"]="$p"; fi
done
enqueue() {
  local g="$1" st="${STATE[$1]:-never_run}"
  [ -z "${QUEUED[$g]:-}" ] || return 0
  if [ -n "${AFTER[$g]:-}" ]; then QUEUE+=("$g"); QUEUED["$g"]=1; return 0; fi
  # A live run is running whatever its record says: during the download prefetch a re-started
  # group's record still reads 'interrupted' (the scholar registers only after it), so a queue
  # restarted then would launch it a second time once a slot freed.
  if group_live "$g"; then echo "[queue] skip $g — running now (live process)"; return 0; fi
  case "$st" in
    finished) if [ "$INCLUDE_FINISHED" -eq 0 ]; then
                echo "[queue] skip $g — already finished"; return 0
              fi ;;
    running)  echo "[queue] skip $g — running now"; return 0 ;;
    failing)  if [ "$INCLUDE_FAILING" -eq 0 ]; then
                echo "[queue] skip $g — FAILING (interrupted ≥3 times, never completed a drug); --include-failing to retry"
                return 0
              fi ;;
  esac
  QUEUE+=("$g"); QUEUED["$g"]=1
}

# Interrupted groups first, wherever they sit in the registry: the point of a restart is to
# finish what was cut off, and --start-at would otherwise reach a group interrupted yesterday
# only after every never-run group before it (dg-A03A-3 sat interrupted for four days that way).
if [ "$RESUME" -eq 1 ] && [ -z "$GROUP_LIST" ]; then
  for g in "${ALL[@]}"; do
    [ "${STATE[$g]:-}" = interrupted ] && enqueue "$g"
  done
fi
seen=0
for g in "${ALL[@]}"; do
  g="$(echo "$g" | tr -d '[:space:]')"
  [ -n "$g" ] || continue
  [ "$g" = "$START_AT" ] && seen=1
  [ "$seen" -eq 1 ] || continue
  enqueue "$g"
done

echo "[queue] $(date '+%F %T')  ${#QUEUE[@]} group(s) queued from $START_AT, max $MAX at a time"
printf '[queue]   %s\n' "${QUEUE[@]:0:8}"
[ "${#QUEUE[@]}" -gt 8 ] && echo "[queue]   … and $(( ${#QUEUE[@]} - 8 )) more"

running_groups() {
  # A .pid file outlives its job, so liveness is the process group, not the file.
  # DG_QUEUE_IGNORE="dg-X,dg-Y": groups running on someone else's hosts (a cloud model, an
  # API) that must not take one of THIS queue's slots.
  local n=0 f pid lab
  # dg-* ATC groups and tg-* toxin groups alike (both run through run-group.sh)
  for f in "$LOGDIR/$LOGPFX"-dg-*.log.pid "$LOGDIR/$LOGPFX"-tg-*.log.pid; do
    [ -f "$f" ] || continue
    lab="${f#"$LOGDIR/$LOGPFX"-}"; lab="${lab%.log.pid}"
    case ",${DG_QUEUE_IGNORE:-}," in *",$lab,"*) continue ;; esac
    if [ "${DG_QUEUE_OWN:-0}" = 1 ] && [ -z "${INLIST[$lab]:-}" ]; then continue; fi
    # a DG_QUEUE_AFTER group still running on another lane is not one of this queue's slots
    if [ -n "${AFTER[$lab]:-}" ] && [ -z "${STARTED[$lab]:-}" ]; then continue; fi
    pid=$(cat "$f" 2>/dev/null) || continue
    if [ "${DG_QUEUE_OWN:-0}" = 1 ] && [ "$pid" != "${OWNPID[$lab]:-}" ]; then continue; fi
    [ -n "$pid" ] && kill -0 "-$pid" 2>/dev/null && n=$((n + 1))
  done
  echo "$n"
}

if [ "$DRY" -eq 1 ]; then
  echo "[queue] dry run — $(running_groups) group(s) running now; nothing started"
  exit 0
fi

started=0
declare -A RETRIED
# Indexed loop, not for-in: the body may append to QUEUE (a re-queued group) and a for-in
# iterates over the expansion taken at loop start.
i=0
while [ "$i" -lt "${#QUEUE[@]}" ]; do
  g="${QUEUE[$i]}"; i=$((i + 1))
  if [ -n "${AFTER[$g]:-}" ] && [ -z "${STARTED[$g]:-}" ] && group_live "$g"; then
    # still running on another lane: back of the queue; sleep only when nothing behind it
    # is startable, so a deferred group never holds up the runnable ones
    QUEUE+=("$g")
    ready=0
    for ((j = i; j < ${#QUEUE[@]} - 1; j++)); do
      h="${QUEUE[$j]}"
      if [ -z "${AFTER[$h]:-}" ] || ! group_live "$h"; then ready=1; break; fi
    done
    [ "$ready" -eq 1 ] || sleep "$POLL"
    continue
  fi
  while :; do
    if [ -f "$STOP_FILE" ]; then
      echo "[queue] $(date '+%F %T')  stop file present — starting nothing further"
      echo "[queue] started $started group(s) this session; those still running continue"
      exit 0
    fi
    n=$(running_groups)
    [ "$n" -lt "$MAX" ] && break
    sleep "$POLL"
  done

  echo "[queue] $(date '+%F %T')  starting $g ($(running_groups) running, max $MAX)"
  STARTED["$g"]=1
  # `env -u RUN_LOGGED_CHILD` is what makes the group a job of its own. This queue is itself
  # running under detach_self, which exports RUN_LOGGED_CHILD=1 to mark "already detached";
  # run-group.sh inherits it, so ITS detach_self returns as a no-op. The group then runs as a
  # plain child of the queue: no scholar-<label>.log, no pid file for running_groups() to
  # count, output buried in dg-queue.log, and the queue blocked on it until it finishes — one
  # group at a time whatever --max says. Clearing the flag lets the group adopt its own log.
  # DG_GROUP_ARGS: extra arguments for every group's scholar_agent_set (e.g. "--force
  # --max-iterations 1" for a re-extraction pass over cached papers).
  # shellcheck disable=SC2086
  _lines0=0; [ -f "$LOGDIR/$LOGPFX-$g.log" ] && _lines0=$(wc -l < "$LOGDIR/$LOGPFX-$g.log")
  _qlines0=$(wc -l < "$QUEUE_LOG" 2>/dev/null || echo 0)
  ( env -u RUN_LOGGED_CHILD RUN_LOGGED_FOLLOW=0 \
      "$REPO_ROOT/scripts/runs/dg/$RUNNER" "$g" ${DG_GROUP_ARGS:-} </dev/null >>"$QUEUE_LOG" 2>&1 & )
  # Wait for the pid file to name a LIVE process group, not merely to exist. A pid file
  # OUTLIVES its job, so a previous run's file is still on disk when the next queue starts:
  # testing -f alone matched that stale file instantly, the queue never waited for the new
  # group to register, running_groups() counted only live pgids (none yet), and three groups
  # launched in the same second under --max 2.
  for _ in $(seq 60); do
    if [ -f "$LOGDIR/$LOGPFX-$g.log.pid" ]; then
      _p=$(cat "$LOGDIR/$LOGPFX-$g.log.pid" 2>/dev/null || true)
      [ -n "$_p" ] && kill -0 "-$_p" 2>/dev/null && break
    fi
    # already over (a cross-check with nothing to check): stop waiting for a pid that is gone
    tail -n +"$((_qlines0 + 1))" "$QUEUE_LOG" 2>/dev/null | grep -q "^=== .* exit=[0-9]* .*$LOGPFX-$g\.log)" && break
    sleep 2
  done
  _p=$(cat "$LOGDIR/$LOGPFX-$g.log.pid" 2>/dev/null || true)
  if [ -n "$_p" ] && kill -0 "-$_p" 2>/dev/null; then
    started=$((started + 1)); OWNPID["$g"]="$_p"
  elif tail -n +"$((_lines0 + 1))" "$LOGDIR/$LOGPFX-$g.log" 2>/dev/null | grep -q '^=== .* exit=0 ' \
       || tail -n +"$((_qlines0 + 1))" "$QUEUE_LOG" 2>/dev/null | grep -q "^=== .* exit=0 .*$LOGPFX-$g\.log)"; then
    # run_logged writes the exit line into the log of whoever started the run — with the
    # queue as the starter that is the QUEUE log, not the group's own
    # it ran and finished before the pid check could see it (a cross-check of a group with
    # nothing to check takes under a second) — done, not a failed start
    started=$((started + 1))
    echo "[queue] $g finished at once (exit 0)"
  else
    # run-group.sh refuses to start when memory is short or no host is free (exit 3 / 1).
    # Give it one more go at the end of the queue instead of dropping it silently.
    if [ -z "${RETRIED[$g]:-}" ]; then
      RETRIED["$g"]=1; QUEUE+=("$g")
      echo "[queue] $g did not start (no live pid after 120s) — re-queued once at the end"
    else
      echo "[queue] $g FAILED to start twice — skipped; see $LOGPFX-$g.log / $QUEUE_LOG"
    fi
    sleep "$POLL"
  fi
done

echo "[queue] $(date '+%F %T')  queue exhausted — $started group(s) started"
