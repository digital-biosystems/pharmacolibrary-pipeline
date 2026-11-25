#!/usr/bin/env bash
#
# scripts/runs/release/rerun-dirty.sh — re-run pipeline stages for a list of drugs from the
# current (clean, pushed) commit, so that their _stage_stamps.yaml name a commit that exists
# instead of `<sha>+dirty` (release item 1).
#
#   scripts/runs/release/rerun-dirty.sh <label> <stages> <drugs-file>
#
#   label       names the log (logs/release-rerun-<label>.log)
#   stages      comma list of scholar,engineer,reviewer, run in that order
#   drugs-file  one line of comma-separated drug slugs (without the `drug_` prefix)
#
# scholar    --force, cached papers only (PK_CACHED_PAPERS_ONLY=1: the paper set stays the one
#            the first run used), cross-check on, e-INFRA CZ qwen3.8-27b + gpt-oss-120b. Claims
#            one of the 4 e-INFRA slots (RELEASE_SLOTS, default 4).
# engineer   --force, OpenModelica in Docker; deterministic, no LLM, no slot. The docs
#            directory is a scratch tree (the site repository is not touched).
# reviewer   --force, --backend none (the verdicts are arithmetic); the verdict notes come
#            from the e-INFRA model (--text-backend), as in scripts/runs/dg/run-group.sh, so the
#            stage claims an e-INFRA slot unless RELEASE_REVIEWER_TEXT=none.
#
# A drug in the file is addressed through the `do1` panel selector (PHARMACOLIB_DRUGS_DO1); the
# script stops when a name does not resolve to a drug folder.
set -euo pipefail

LABEL="${1:?usage: rerun-dirty.sh <label> <stages> <drugs-file>}"
STAGES="${2:?stages: scholar,engineer,reviewer}"
LIST="${3:?drugs file}"

SCRIPT="$(readlink -f -- "${BASH_SOURCE[0]}")"
REPO_ROOT="$(git -C "$(dirname -- "$SCRIPT")" rev-parse --show-toplevel)"
source "$HOME/venv/bin/activate"
cd "$REPO_ROOT"

source "$REPO_ROOT/scripts/lib/run_logged.sh"
detach_self "release-rerun-${LABEL}.log" "$LABEL" "$STAGES" "$LIST"
source "$REPO_ROOT/scripts/lib/job_lock.sh"

export PHARMACOLIB_DRUGS_DO1
PHARMACOLIB_DRUGS_DO1="$(tr -d '\n' <"$LIST")"
export REQUESTS_CA_BUNDLE=/etc/ssl/certs/ca-certificates.crt
export PK_OMC_DOCKER="${PK_OMC_DOCKER:-openmodelica/openmodelica:v1.26.3-gui}"
export PHARMACOLIB_DOCS_DIR="${PHARMACOLIB_DOCS_DIR:-${RELEASE_DOCS_SCRATCH:-/tmp/release-rerun-docs}/$LABEL}"
mkdir -p "$PHARMACOLIB_DOCS_DIR"

# the clean-commit rule: refuse to start when the code differs from HEAD, or HEAD is not on origin
if [ -n "$(git status --porcelain -uno -- pharmacolib)" ]; then
  echo "[release-rerun] ERROR: pharmacolib differs from HEAD — the stamps would say +dirty" >&2; exit 1
fi
if [ -z "$(git branch -r --contains HEAD)" ]; then
  echo "[release-rerun] ERROR: HEAD $(git rev-parse --short HEAD) is not pushed" >&2; exit 1
fi

# every name must resolve, and none may be held by another run
python - <<'PY'
import os, sys
from pharmacolib import paths
names = [n for n in os.environ["PHARMACOLIB_DRUGS_DO1"].split(",") if n]
got = {p.name[5:] for p in paths.resolve_source_dirs("do1")}
miss = [n for n in names if n not in got]
print(f"[release-rerun] {len(names)} drug(s), {len(got)} resolved")
if miss:
    print("[release-rerun] ERROR: not resolved:", miss[:10], file=sys.stderr); sys.exit(1)
PY

LOCK_ROOT="$REPO_ROOT/data/runs/.hosts"
JOB_LOCK_ROOT="$LOCK_ROOT"
trap 'release_job_lock; exit 143' INT TERM
trap 'release_job_lock' EXIT
IFS=, read -ra DRUGS <<<"$PHARMACOLIB_DRUGS_DO1"
for d in "${DRUGS[@]}"; do
  claim_job_lock "drug:drug_$d" "release re-run $LABEL / $d" || { echo "[release-rerun] $d is locked" >&2; exit 3; }
done

SLOT_HELD=0
einfra_slot() {                      # one slot per process, kept until it exits
  [ "$SLOT_HELD" = 0 ] || return 0
  SLOT_HELD=1
  JOB_LOCK_ROOT="$LOCK_ROOT"
  claim_job_slots "${EINFRACZ_BASE_URL:-https://llm.ai.e-infra.cz/v1}" "release re-run $LABEL / $1" \
    "${RELEASE_SLOTS:-4}" || { echo "[release-rerun] no e-INFRA slot free" >&2; exit 1; }
}

MODEL="${EINFRACZ_MODEL:-qwen3.8-27b}"
echo "[release-rerun] $LABEL: stages=$STAGES commit=$(git rev-parse --short HEAD) model=$MODEL"
IFS=, read -ra ST <<<"$STAGES"
for stage in "${ST[@]}"; do
  echo; echo "[release-rerun] === $stage ($(date '+%F %T')) ==="
  case "$stage" in
    scholar)
      einfra_slot scholar
      PK_CACHED_PAPERS_ONLY=1 python -m pharmacolib.pk.scholar_agent_set \
        --source do1 --with-combinations --force --no-fallback \
        --backend einfracz --model "$MODEL" --vision-backend einfracz --vision-model "$MODEL" \
        --ollama-url einfracz ;;
    engineer)
      python -m pharmacolib.pk.engineer_agent_set --source do1 --all-drugs --force \
        --omc-docker "$PK_OMC_DOCKER" ;;
    reviewer)
      TEXT=(--text-backend einfracz --text-model "$MODEL")
      if [ "${RELEASE_REVIEWER_TEXT:-einfracz}" = none ]; then TEXT=(--text-backend none)
      else einfra_slot reviewer; fi
      python -m pharmacolib.pk.reviewer_agent_set --source do1 --all-drugs --force --backend none \
        "${TEXT[@]}" ;;
    *) echo "[release-rerun] unknown stage $stage" >&2; exit 2 ;;
  esac
done
echo "[release-rerun] $LABEL done ($(date '+%F %T'))"
