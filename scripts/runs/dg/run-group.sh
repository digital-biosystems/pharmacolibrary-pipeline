#!/usr/bin/env bash
#
# scripts/runs/dg/run-group.sh — run ONE ATC drug group end to end.
#
# The groups come from data/inputs/drug_groups.yaml (built by
# `python -m pharmacolib.drug_groups --build`): ~13 drugs each, about six hours,
# independent of every other group. That is the point — a failure costs one group, not a
# multi-week corpus run, and several groups can run at once on different Ollama hosts.
#
#   scripts/runs/dg/run-group.sh dg-C09A                 # one group, detached + followed
#   scripts/runs/dg/run-group.sh dg-C09A --force         # extra args go to scholar_agent_set
#   DG_STAGES=scholar scripts/runs/dg/run-group.sh dg-C09A   # extraction only, no model/review
#
# A group runs three stages: scholar (extract) -> engineer (build models) -> reviewer (judge
# them against the papers' reported values). DG_STAGES=scholar stops after the first.
#   DG_OLLAMA_URL=http://host:56456 scripts/runs/dg/run-group.sh dg-J01C-2
#
# The per-group wrappers next to this file (dg-C09A.sh …) are one line each and exist so a
# group can be started, found in `ps`, and re-attached by name. Regenerate them with
# `python -m pharmacolib.drug_groups --emit-scripts`.
#
# Environment: DG_MODEL, DG_VISION_MODEL, DG_OLLAMA_URL override the defaults below;
# DG_BACKEND=openai DG_MODEL=gpt-6-luna [DG_EFFORT=high] runs the group on the OpenAI API.
# Cached paper download prefetch is run once per group before an Ollama host is claimed;
# DG_PREFETCH_DOWNLOADS=0 disables it, DG_PREFETCH_FORCE=1 retries exhausted metadata records.
# Log: scholar-<label>.log in the repo root; Ctrl-C detaches, the job keeps running.
set -euo pipefail

LABEL="${1:?usage: run-group.sh dg-<ATC>|tg-<CATEGORY>-<n> [extra scholar_agent_set args]}"
shift

SCRIPT="$(readlink -f -- "${BASH_SOURCE[0]}")"
REPO_ROOT="$(git -C "$(dirname -- "$SCRIPT")" rev-parse --show-toplevel)"
source "$HOME/venv/bin/activate"
cd "$REPO_ROOT"

source "$REPO_ROOT/scripts/lib/run_logged.sh"
detach_self "scholar-${LABEL}.log" "$LABEL" "$@"    # live output here, Ctrl-C detaches
source "$REPO_ROOT/scripts/lib/job_lock.sh"
# A tg-* label is a T3DB toxin group (data/inputs/toxin_groups.yaml): the same three stages,
# but PHARMACOLIB_TOXIN_MODE=1 makes every find_drug_dir() resolve into knowledgebase/toxins/
# — 781 toxins also exist as drug_* directories, and without it those members would be read
# from and written to the drug copy while the rest of the group went to the toxin store.
# Exported here, before the prefetch, so every stage of the run sees it.
if [[ "$LABEL" == tg-* ]]; then
  export PHARMACOLIB_TOXIN_MODE=1
  GROUPS_MOD=pharmacolib.toxin_groups
  mapfile -t GROUP_DRUGS < <(python -m "$GROUPS_MOD" --show "$LABEL" | sed '/^[[:space:]]*$/d')
else
  GROUPS_MOD=pharmacolib.drug_groups
  mapfile -t GROUP_DRUGS < <(python -m "$GROUPS_MOD" --show "$LABEL" | sed -n 's/^  //p')
fi
[ "${#GROUP_DRUGS[@]}" -gt 0 ] || { echo "[dg] no drugs resolved for $LABEL" >&2; exit 2; }
LOCK_KIND=drug
if [[ "$LABEL" == tg-* ]]; then LOCK_KIND=toxin; fi   # toxin_x is a different folder from drug_x
for drug in "${GROUP_DRUGS[@]}"; do
  claim_job_lock "$LOCK_KIND:$drug" "group $LABEL / $drug" || exit 3
done
trap release_job_lock EXIT
trap 'release_job_lock; exit 143' INT TERM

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
# The local Ollama (192.0.2.1) is OUT of the default pool. It carries only the q4_K_M quant,
# so a group landing there ran a different model from its siblings — which invalidates any
# comparison between groups — and it is far slower: dg-B02B-3 managed 6 drugs in 6h48 there
# while private-worker did 13 in 3h32 on q8_0, about 4x slower per drug, for zero extractions.
# Since the pool is tried in order, the local host also silently absorbed a third of the
# corpus whenever it happened to be the free one. Put it back by setting DG_HOSTS explicitly.
#
# 07 -> 02 -> 07 again, and the reason matters more than the current value: what made 07 fail
# was not the host but what was resident on it. A benchmark request came back "model requires
# 97.6 GiB but only 22.8 GiB are available" while mistral-medium held 67.6 GB of VRAM it could
# not use, and the pipeline booked the resulting non-answers as papers judged irrelevant — a
# scored run with no extraction in it. The same squatting later appeared on 02 (gemma4 holding
# 66 GB after its lane was killed), so before trusting either host, check /api/ps and evict a
# model nothing is using: curl $HOST/api/generate -d '{"model":"X","keep_alive":0,"prompt":""}'.
# 02 is unreachable as of 2026-09-12; 07 is back and idle. 2026-09-20: 07 went down for good
# on the 19th (port 56456 dead 24 h, ping fine) and 02 is back — the pool is 03 + 02 again.
DG_HOSTS="${DG_HOSTS:-${OLLAMA_HOST:-http://127.0.0.1:11434}}"

LOCK_ROOT="$REPO_ROOT/data/runs/.hosts"
CLAIMED=""

# ── pre-flight: GROBID and memory ────────────────────────────────────────────────────────
# GROBID is a Docker container; a reboot or an OOM takes it down and nothing brought it back
# (45 "not reachable … falling back to pdfplumber" in one week, each costing that paper its
# tables). Start it here if it is down, and wait for it to answer. DG_GROBID_URL overrides,
# DG_SKIP_GROBID=1 skips the check (a run that imports no PDFs).
GROBID_URL="${DG_GROBID_URL:-${GROBID_URL:-http://localhost:8070}}"
grobid_alive() { curl -s -m 3 "$GROBID_URL/api/isalive" 2>/dev/null | grep -q true; }
if [ "${DG_SKIP_GROBID:-0}" != 1 ] && ! grobid_alive; then
  echo "[dg] GROBID not answering at $GROBID_URL — starting it (scripts/run_grobid.sh)"
  ( env -u RUN_LOGGED_CHILD RUN_LOGGED_FOLLOW=0 \
      "$REPO_ROOT/scripts/lib/run_logged.sh" grobid.log "$REPO_ROOT/scripts/run_grobid.sh" \
      </dev/null >/dev/null 2>&1 & )
  for _ in $(seq 60); do grobid_alive && break; sleep 5; done
  if grobid_alive; then
    echo "[dg] GROBID is up"
  else
    echo "[dg] WARNING: GROBID still down after 300s — PDFs will fall back to pdfplumber (no tables)"
  fi
fi

# Two scholar processes (~1.2 GB each), Neo4j (~1 GB) and whatever else is resident have
# OOM-killed a group mid-drug (dg-A03A-3, Sep 11). Refuse to start below a floor rather than
# die six hours in; the queue retries later. DG_MIN_AVAIL_MB overrides (0 disables).
MIN_AVAIL_MB="${DG_MIN_AVAIL_MB:-4096}"
avail_mb=$(awk '/MemAvailable/{print int($2/1024)}' /proc/meminfo)
if [ "$MIN_AVAIL_MB" -gt 0 ] && [ "${avail_mb:-0}" -lt "$MIN_AVAIL_MB" ]; then
  echo "[dg] ERROR: only ${avail_mb} MB available (< DG_MIN_AVAIL_MB=$MIN_AVAIL_MB) — not starting $LABEL" >&2
  exit 3
fi

# Batch Semantic Scholar lookups/downloads across the group's cached PubMed results before
# claiming an LLM host. The downloader skips existing PDFs and honors failed-source memory;
# retries of exhausted metadata-only papers require the separate DG_PREFETCH_FORCE=1 opt-in.
export PUBLISHER_DIRECT=1
if [ "${DG_PREFETCH_DOWNLOADS:-1}" != 0 ]; then
  PREFETCH_ARGS=()
  [ "${DG_PREFETCH_FORCE:-0}" = 1 ] && PREFETCH_ARGS+=(--force)
  echo "[dg] batch-prefetching cached paper downloads for $LABEL (force=${DG_PREFETCH_FORCE:-0})"
  if ! python -m pharmacolib.literature.download --source "$LABEL" "${PREFETCH_ARGS[@]+${PREFETCH_ARGS[@]}}"; then
    echo "[dg] WARNING: batch download prefetch failed for $LABEL — continuing with scholar"
  fi
fi

release_host() { [ -n "$CLAIMED" ] && rm -rf "$CLAIMED" 2>/dev/null || true; }
release_all_locks() { release_host; release_job_lock; }
# G22 — a killed group must close its run record. scholar_agent_set catches SIGTERM/SIGINT
# itself (it knows the drug it was on); this is the fallback for what Python cannot catch —
# SIGKILL from the OOM killer (exit 137), a crash — and for the window before the set has
# installed its handler. interrupt_record is a no-op on a record that is not 'running', so
# the two never fight. Without this the queue ran its post-pass on a half-done group and
# printed GROUP DONE (dg-C01B-1, dg-N02B-3).
close_record() {   # <reason>
  python -m pharmacolib.pk.run_state "$LABEL" --interrupt "$1" 2>/dev/null || true
}
on_signal() { close_record "SIGTERM (run-group trap)"; release_all_locks; exit 143; }
trap release_all_locks EXIT
trap on_signal INT TERM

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
    slot_count="$(resource_slot_count "$LOCK_ROOT" "$url")"
    if [ "$slot_count" -gt 0 ]; then
      echo "[dg]   skip $url — $slot_count resource slot(s) already claimed" >&2; continue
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

# DG_BACKEND=openai|einfracz|anthropic runs the whole group on a hosted API instead of an Ollama
# host (einfracz = e-INFRA CZ, OpenAI-compatible; key EINFRACZ_API_KEY or
# ~/.config/pharmacolibrary/einfracz_api_key; DG_MODEL e.g. qwen3.8-27b, which also reads images):
# no pool, no claim; scholar, table vision, reviewer notes and PD summaries all use DG_MODEL
# (DG_EFFORT sets the OpenAI reasoning effort). The in-run cross-check is switched off — its
# second reader is an Ollama model (gpt-oss:120b), which the API backend cannot serve; add it
# afterwards with xcheck-group.sh.
# Default since 2026-11-02: e-INFRA CZ with qwen3.8-27b (pharmacolib/llm_defaults.py);
# DG_BACKEND=ollama restores the Ollama host pool below.
BACKEND="${DG_BACKEND:-${PK_BACKEND:-einfracz}}"
BACKEND_ARGS=()
# The Ollama lane passes no --backend, so every python stage falls back to llm_defaults, whose
# default is einfracz: without this a DG_OLLAMA_URL group sent its Ollama model name to e-INFRA.
if [ "$BACKEND" = "ollama" ]; then
  export PK_BACKEND=ollama
  BACKEND_ARGS=(--backend ollama --vision-backend ollama)
fi
if [ "$BACKEND" != "ollama" ]; then
  [ "$BACKEND" = einfracz ] && DG_MODEL="${DG_MODEL:-${EINFRACZ_MODEL:-qwen3.8-27b}}"
  : "${DG_MODEL:?DG_BACKEND=$BACKEND needs DG_MODEL (e.g. gpt-6-luna)}"
  OLLAMA_URL="${DG_OLLAMA_URL:-$BACKEND}"      # the run record's 'host'; no Ollama is used
  MODEL="$DG_MODEL"
  VBACKEND="$BACKEND"; [ "$BACKEND" = "anthropic" ] && VBACKEND=claude
  BACKEND_ARGS=(--backend "$BACKEND" --vision-backend "$VBACKEND")
  if [ -n "${DG_EFFORT:-}" ]; then BACKEND_ARGS+=(--effort "$DG_EFFORT"); export OPENAI_REASONING_EFFORT="$DG_EFFORT"; fi
  # Off by default: the second reader is named by an Ollama tag (gpt-oss:120b). A provider
  # that serves the other family itself keeps it with DG_NO_XCHECK=0 and
  # PK_SCHOLAR_XCHECK_MODEL=<its id> (einfracz: gpt-oss-120b) — the check then runs on the
  # same backend as the extraction.
  DG_NO_XCHECK="${DG_NO_XCHECK:-1}"
  case "$BACKEND" in
    openai)    RESOURCE_LOCK_KEY="${OPENAI_BASE_URL:-https://api.openai.com/v1}" ;;
    einfracz)  RESOURCE_LOCK_KEY="${EINFRACZ_BASE_URL:-https://llm.ai.e-infra.cz/v1/}" ;;
    anthropic) RESOURCE_LOCK_KEY="${ANTHROPIC_BASE_URL:-https://api.anthropic.com}" ;;
    *)         RESOURCE_LOCK_KEY="$BACKEND" ;;
  esac
  RESOURCE_LOCK_KEY="${RESOURCE_LOCK_KEY%/}"
  busy="$(python -m pharmacolib.pk.run_state --busy-hosts 2>/dev/null || true)"
  # With DG_RESOURCE_SLOTS > 1 (e-INFRA CZ takes 4 parallel runs) a live record naming the
  # provider is expected — the slot locks below are what bound the concurrency.
  if [ "${DG_ALLOW_RESOURCE_OVERLAP:-0}" != 1 ] && [ "${DG_WAIT_FOR_RESOURCE:-0}" != 1 ] \
      && [ "${DG_RESOURCE_SLOTS:-1}" -le 1 ] \
      && { printf '%s\n' "$busy" | grep -Fqx "$RESOURCE_LOCK_KEY" \
        || printf '%s\n' "$busy" | grep -Fqx "$BACKEND"; }; then
    echo "[dg] ERROR: provider $BACKEND is already in use by a live run record" >&2; exit 1
  fi
  JOB_LOCK_ROOT="$LOCK_ROOT"
  claim_job_slots "$RESOURCE_LOCK_KEY" "group $LABEL / resource $BACKEND" \
    "${DG_RESOURCE_SLOTS:-1}" || exit 1
  if [ "$DG_NO_XCHECK" = 1 ]; then
    echo "[dg] backend $BACKEND, model $MODEL — resource claimed; in-run cross-check off"
  else
    echo "[dg] backend $BACKEND, model $MODEL — resource claimed; cross-check by ${PK_SCHOLAR_XCHECK_MODEL:-the default second reader} on $BACKEND"
  fi
elif [ -n "${DG_OLLAMA_URL:-}" ]; then
  OLLAMA_URL="${DG_OLLAMA_URL%/}"
  MODEL="${DG_MODEL:-$DEFAULT_MODEL}"
  busy="$(python -m pharmacolib.pk.run_state --busy-hosts 2>/dev/null || true)"
  if [ "${DG_ALLOW_RESOURCE_OVERLAP:-0}" != 1 ] && [ "${DG_WAIT_FOR_RESOURCE:-0}" != 1 ] \
      && printf '%s\n' "$busy" | grep -Fqx "${OLLAMA_URL%/}"; then
    echo "[dg] ERROR: resource is already present in a live run record ($OLLAMA_URL)" >&2; exit 1
  fi
  JOB_LOCK_ROOT="$LOCK_ROOT"
  claim_job_slots "$OLLAMA_URL" "group $LABEL / resource $OLLAMA_URL" \
    "${DG_RESOURCE_SLOTS:-1}" || exit 1
  if [[ "$OLLAMA_URL" != https://ollama.com* ]] && ! host_has_model "$OLLAMA_URL" "$MODEL"; then
    echo "[dg] ERROR: $OLLAMA_URL is unreachable or does not serve model $MODEL" >&2; exit 1
  fi
  echo "[dg] host pinned and claimed: $OLLAMA_URL"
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

echo "[dg] group=$LABEL model=$MODEL host=$OLLAMA_URL"
python -m "$GROUPS_MOD" --show "$LABEL"

# --no-fallback: never silently reroute to another host/model — that would invalidate the
# run's provenance. The host is polled until it answers instead.
scholar_rc=0
# DG_SCHOLAR_ARGS: extra scholar_agent_set arguments for every group of a queue (the queue
# passes only --force), e.g. "--max-iterations 1" for a rerun that must not repeat the
# PubMed requery rounds a first run already did.
read -r -a SCHOLAR_EXTRA <<< "${DG_SCHOLAR_ARGS:-}"
# The two-model cross-check runs WITH the extraction (the reader that found a value and the
# reader that checks it see the same evidence packet). It used to be forced off here and run
# afterwards as a separate pk.crosscheck pass over the whole group, which costs a second
# GROBID/screen walk; DG_NO_XCHECK=1 restores that split for a group that will be checked
# later or by another model.
# if/fi, not `[ … ] && VAR=(…)`: under `set -e` a false test makes that line the last
# command's non-zero status and kills the script before the run starts.
XCHECK_ARGS=()
if [ "${DG_NO_XCHECK:-0}" = 1 ]; then
  XCHECK_ARGS=(--no-xcheck)
fi
# Several stages (paging, triage, screens) take no --ollama-url and default to $OLLAMA_HOST,
# else a fixed pool host — a group pinned to one Ollama URL (ollama.com) waited hours on an
# unresolvable private-worker. Point them, and the table vision, at the group's own host.
if [ "$BACKEND" = "ollama" ]; then
  export OLLAMA_HOST="$OLLAMA_URL"
  BACKEND_ARGS+=(--vision-url "$OLLAMA_URL")
fi
python -m pharmacolib.pk.scholar_agent_set \
  --source "$LABEL" \
  --no-fallback \
  "${XCHECK_ARGS[@]+"${XCHECK_ARGS[@]}"}" \
  --model "$MODEL" \
  --vision-model "$VISION_MODEL" \
  --ollama-url "$OLLAMA_URL" \
  "${BACKEND_ARGS[@]+"${BACKEND_ARGS[@]}"}" \
  "${SCHOLAR_EXTRA[@]+"${SCHOLAR_EXTRA[@]}"}" \
  "$@" || scholar_rc=$?
if [ "$scholar_rc" -ne 0 ]; then
  # 137 = SIGKILL (the OOM killer), 143 = SIGTERM the set already recorded, anything else a
  # crash. The record must not say 'running' after this line whichever it was.
  close_record "scholar exit $scholar_rc"
  echo "[dg] scholar for $LABEL exited $scholar_rc — run record closed as interrupted; not running engineer/reviewer" >&2
  exit "$scholar_rc"
fi

# ── engineer, then reviewer ──────────────────────────────────────────────────────────────
# The group used to stop at the scholar, which left every downstream stage to be run by hand
# and usually forgotten: 59 records validated overnight with no model built, and the reviewer
# had judged 5 of 115 reviewable records because it had no batch runner. The ORDER matters —
# the reviewer replicates the engineer's simulation against the paper's reported values, so
# running it first produces 'model_not_built' verdicts that say nothing about extraction
# quality (95 of them in the first corpus-wide pass).
#
# Both stages are scoped to THIS group and both skip work that already exists, so a resumed
# or repeated group costs only what it added. Neither is allowed to fail the run: the group's
# extraction is the expensive part and is already on disk by this point, so a modelling or
# review problem is reported and the group still counts as finished.
#
# DG_STAGES=scholar   runs the scholar only (the old behaviour)
# DG_STAGES=all       the default: scholar, engineer, reviewer
STAGES="${DG_STAGES:-all}"

if [ "$STAGES" = "all" ]; then
  echo
  echo "[dg] === engineer: building models for $LABEL ==="
  # OLLAMA_HOST, not --ollama-url: engineer_agent_set has no host flag, it reads the env.
  OLLAMA_HOST="$OLLAMA_URL" python -m pharmacolib.pk.engineer_agent_set \
    --source "$LABEL" \
    || echo "[dg] WARNING: engineer stage failed for $LABEL — extraction is unaffected"

  echo
  echo "[dg] === reviewer: judging $LABEL ==="
  # --backend none: the LLM is advisory in the reviewer (T6 adjudication and the narrative)
  # and can never set a pass/fail — every gate is arithmetic. Skipping it keeps the stage to
  # seconds per drug and keeps the host free for the next group's scholar, which is the part
  # that actually needs it. Re-run with a backend later for the advisory text.
  # --text-backend: the verdict NOTE of a record whose cause has no template is written by
  # the group's own model on the host this group holds (~4 s a record, cached by its facts).
  python -m pharmacolib.pk.reviewer_agent_set \
    --source "$LABEL" \
    --backend none \
    --text-backend "$BACKEND" --text-model "$MODEL" --text-url "$OLLAMA_URL" \
    --improvements \
    || echo "[dg] WARNING: reviewer stage failed for $LABEL — extraction is unaffected"
  # one sentence per PD record on what drives what, in the paper's terms (pk.pd_summary;
  # cached by content + model, so a re-run asks only for new or changed records)
  python -m pharmacolib.pk.pd_summary --source "$LABEL" --backend "$BACKEND" \
    --model "$MODEL" --ollama-url "$OLLAMA_URL" \
    || echo "[dg] WARNING: PD summaries failed for $LABEL — extraction is unaffected"
  # the species each record's paper was measured in (pk.species): one small LLM call on the
  # title + abstract for a paper no screen has already answered — the docs badge animal and
  # in-vitro records with it
  python -m pharmacolib.pk.species --backfill --source "$LABEL" --backend "$BACKEND" \
    --model "$MODEL" --ollama-url "$OLLAMA_URL" \
    || echo "[dg] WARNING: species pass failed for $LABEL — extraction is unaffected"
fi

# ── findings: what this run leaves for the curator ───────────────────────────────────────
# Counting a finished run by hand (verdict mix, recurring log complaints, record outcomes) is
# mechanical and was the part skipped whenever several groups landed at once. The reviewer
# stage above ENDS with it: reviewer_agent_set --source $LABEL --improvements writes the findings bundle and
# appends a draft entry (counts + the LLM's findings/improvements, by the group's own model)
# to the improvements notes file. Only a scholar-only run (DG_STAGES=scholar) calls run_findings
# itself. Never fatal: a group's extraction is on disk by this point.
# The run's own stage trace → data/runs/traces/<label>.html (pk.trace records it as the run
# goes, so a killed run still has one). Never fatal.
python -m pharmacolib.pk.trace "$LABEL" >/dev/null 2>&1 || true

if [ "$STAGES" != "all" ]; then
  FINDINGS_LLM=()
  case "${OLLAMA_URL:-}" in http://*) FINDINGS_LLM=(--llm-url "$OLLAMA_URL" --llm-model "$MODEL") ;; esac
  python -m pharmacolib.pk.run_findings "$LABEL" --append "${FINDINGS_LLM[@]+"${FINDINGS_LLM[@]}"}" \
    || echo "[dg] WARNING: findings report failed for $LABEL — run it by hand"
fi
