#!/usr/bin/env bash
#
# scripts/agents/orchestrate.sh — run the whole agent chain for ONE drug and refresh its docs.
#
#   scripts/agents/orchestrate.sh clopidogrel                  # cached papers, minimal LLM
#   scripts/agents/orchestrate.sh clopidogrel --force          # re-run the modelling stages
#   scripts/agents/orchestrate.sh clopidogrel --refresh-papers # also re-query PubMed + download
#   scripts/agents/orchestrate.sh clopidogrel --backend openai --model gpt-4.1
#   scripts/agents/orchestrate.sh clopidogrel --skip scholar,reviewer   # only engineer + docs
#   scripts/agents/orchestrate.sh tolvaptan --import-pdf ~/paper.pdf     # add ONE paper, run it alone
#   scripts/agents/orchestrate.sh tolvaptan --import-pdf p.pdf --import-id 32343088   # its DOI/PMID
#   scripts/agents/orchestrate.sh tolvaptan --import-link https://doi.org/10.1002/cpt.123
#   scripts/agents/orchestrate.sh tolvaptan --import-text pasted.txt --import-text-kind abstract
#
# --import-pdf FILE copies the PDF into the drug's papers/ (literature.import_manual --pdf:
# identified by DOI/PMID or PubMed title, filed as {Author}_{Year}, metadata pdf_source:
# manual) under the drug lock, then runs the scholar on that paper only (--paper STEM: PK, PD
# and PGx, no PubMed query, no download). Engineer, reviewer and docs run for the drug as usual.
# --import-id DOI|PMID identifies a PDF whose text prints neither; --import-name NAME is the
# stem for a paper that stays unidentified (default: the file name).
# --import-link LINK (DOI, PMID, PubMed/doi.org URL, PDF URL or article page) downloads the full
# text where an open source has it, else keeps the abstract; --import-text FILE files pasted
# text (--import-text-kind fulltext|abstract). Each then runs the same single-paper chain.
#
# STAGES, in order — each reads the previous one's artifacts:
#
#   1. scholar   screen → locate → transcribe → interpret → validate (papers/_*v2.yaml)
#   2. engineer  .mo + deviation report + simulation, MATLAB/SBML/CellML exports, bundles
#   3. fmu       models/fmu_params/*_params.json — the web simulator's input. NOT part of the
#                engineer; forgetting it leaves every Simulation tab empty.
#   4. reviewer  _reviewv2.yaml — judges scholar vs engineer vs the paper's reported values
#   5. docs      the drug's pages, AND its row in the shared index store, _sidebar.md and
#                README.md (docs.build merges one entry per drug — the set-level ledger and
#                ATC class pages are refreshed by orchestrate-set.sh, not here)
#
# LLM COST. The chain is designed to be cheap on a re-run. Without --force the scholar's four
# LLM stages hit their yaml caches and call no model; only validate re-derives (closed-form,
# versioned — see scholarv2.VALIDATE_RULES_VERSION). The engineer skips models that already
# exist and calls the LLM only for a record newly promoted to extracted. The reviewer runs
# --backend none (deterministic) unless you pass a backend. fmu and docs never call an LLM.
# --force re-runs the scholar's modelling stages against the CACHED papers (no network) and
# rebuilds every model — hours per drug on a 27B model; use it only for a fix upstream of
# validate (transcribe/interpret). --refresh-papers additionally re-queries PubMed and
# downloads new PDFs.
#
# FAILURE POLICY. A stage failure is logged and the chain CONTINUES: a broken engineer must
# not stop the docs from rendering what the scholar extracted (the page then honestly shows
# "not generated yet"). The exit code is the number of failed stages, so a caller can tell.
set -uo pipefail

SCRIPT="$(readlink -f -- "${BASH_SOURCE[0]}")"
REPO_ROOT="$(git -C "$(dirname -- "$SCRIPT")" rev-parse --show-toplevel)"
source "$HOME/venv/bin/activate"
cd "$REPO_ROOT"

usage() { sed -n '3,40p' "$SCRIPT" | sed 's/^# \{0,1\}//'; exit "${1:-0}"; }

# ── arguments ────────────────────────────────────────────────────────────────────────────
DRUG=""; FORCE=0; REFRESH=0; SKIP=""; BACKEND="ollama"; MODEL=""; OLLAMA_URL=""; IMPORT_PDF=""; IMPORT_ID=""; IMPORT_NAME=""; IMPORT_RECORD=""; IMPORT_LINK=""; IMPORT_TEXT=""; IMPORT_TEXT_KIND="fulltext"
REVIEW_BACKEND="none"; XCHECK=0; QUIET=0
EXTRA_SCHOLAR=()
while [ $# -gt 0 ]; do
  case "$1" in
    -h|--help)         usage 0 ;;
    --force)           FORCE=1; shift ;;
    --refresh-papers)  REFRESH=1; shift ;;
    --skip)            SKIP="$2"; shift 2 ;;
    --import-pdf)      IMPORT_PDF="$2"; shift 2 ;;
    --import-id)       IMPORT_ID="$2"; shift 2 ;;
    --import-name)     IMPORT_NAME="$2"; shift 2 ;;
    --import-link)     IMPORT_LINK="$2"; shift 2 ;;
    --import-text)     IMPORT_TEXT="$2"; shift 2 ;;
    --import-text-kind) IMPORT_TEXT_KIND="$2"; shift 2 ;;
    --backend)         BACKEND="$2"; shift 2 ;;
    --model)           MODEL="$2"; shift 2 ;;
    --ollama-url)      OLLAMA_URL="$2"; shift 2 ;;
    --import-record)   IMPORT_RECORD="$2"; shift 2 ;;
    --review-backend)  REVIEW_BACKEND="$2"; shift 2 ;;
    --xcheck)          XCHECK=1; shift ;;
    --quiet)           QUIET=1; shift ;;
    --)                shift; EXTRA_SCHOLAR+=("$@"); break ;;
    -*)                echo "orchestrate: unknown option $1 (scholar-only flags go after --)" >&2; usage 2 ;;
    *)                 if [ -z "$DRUG" ]; then DRUG="$1"; else echo "orchestrate: one drug at a time (got '$DRUG' and '$1'); use orchestrate-set.sh for several" >&2; exit 2; fi; shift ;;
  esac
done
[ -n "$DRUG" ] || { echo "orchestrate: a drug name is required" >&2; usage 2; }
n_sources=0
for v in "$IMPORT_PDF" "$IMPORT_LINK" "$IMPORT_TEXT"; do [ -n "$v" ] && n_sources=$((n_sources + 1)); done
[ "$n_sources" -le 1 ] || { echo "orchestrate: give one of --import-pdf, --import-link, --import-text" >&2; exit 2; }
if [ "$n_sources" = 1 ]; then
  [ -z "$IMPORT_PDF" ] || [ -f "$IMPORT_PDF" ] || { echo "orchestrate: --import-pdf: no file $IMPORT_PDF" >&2; exit 2; }
  [ -z "$IMPORT_TEXT" ] || [ -f "$IMPORT_TEXT" ] || { echo "orchestrate: --import-text: no file $IMPORT_TEXT" >&2; exit 2; }
  case "$IMPORT_TEXT_KIND" in fulltext|abstract) ;; *) echo "orchestrate: --import-text-kind fulltext|abstract" >&2; exit 2 ;; esac
  case " ${EXTRA_SCHOLAR[*]:-} " in *" --paper "*)
    echo "orchestrate: --import-pdf already scopes the scholar to the imported paper; drop --paper" >&2; exit 2 ;;
  esac
fi

# Share per-drug and per-resource leases with the dg group wrappers. This keeps a manual
# orchestrate.sh run and a dashboard-launched job from writing the same KB/entity or using
# the same constrained Ollama/API resource at the same time.
source "$REPO_ROOT/scripts/lib/job_lock.sh"
DRUG_KEY="$(python - "$DRUG" <<'PY'
import re
import sys
from pharmacolib import paths

name = sys.argv[1]
if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9 ._+()-]{0,99}", name):
    raise SystemExit(2)
directory = paths.find_drug_dir(name)
if directory and directory.is_dir() and directory.name.startswith("drug_"):
    print(paths.entity_name(directory))
PY
)" || { echo "orchestrate: invalid drug name" >&2; exit 2; }
[ -n "$DRUG_KEY" ] || { echo "orchestrate: no existing drug directory for '$DRUG'" >&2; exit 2; }
claim_job_lock "drug:$DRUG_KEY" "single-drug workflow $DRUG" || exit 3
case "$BACKEND" in
  ollama|local)
    RESOURCE_KEY="${OLLAMA_URL:-${OLLAMA_HOST:-http://127.0.0.1:11434}}" ;;
  openai)    RESOURCE_KEY="${OPENAI_BASE_URL:-https://api.openai.com/v1}" ;;
  einfracz)  RESOURCE_KEY="${EINFRACZ_BASE_URL:-https://llm.ai.e-infra.cz/v1/}" ;;
  anthropic) RESOURCE_KEY="${ANTHROPIC_BASE_URL:-https://api.anthropic.com}" ;;
  claudecli) RESOURCE_KEY="claudecli" ;;
  *) echo "orchestrate: unsupported backend '$BACKEND'" >&2; release_job_lock; exit 2 ;;
esac
RESOURCE_KEY="${RESOURCE_KEY%/}"
# Resource leases share the .hosts namespace with run-group.sh and xcheck-group.sh. The drug
# lease above remains in the per-drug lock root.
JOB_LOCK_ROOT="$REPO_ROOT/data/runs/.hosts"
claim_job_slots "$RESOURCE_KEY" "single-drug workflow $DRUG on $BACKEND" \
  "${DG_RESOURCE_SLOTS:-1}" || {
  release_job_lock
  exit 3
}
trap release_job_lock EXIT
trap 'release_job_lock; exit 143' INT TERM

skipping() { case ",$SKIP," in *",$1,"*) return 0 ;; esac; return 1; }
say()      { [ "$QUIET" = 1 ] || echo "[orchestrate:$DRUG] $(date '+%F %T')  $*"; }
FAILED=0
stage() {   # stage NAME cmd...
  local name="$1"; shift
  if skipping "$name"; then say "$name: skipped (--skip)"; return 0; fi
  say "$name: start"
  if "$@"; then say "$name: ok"; else
    local rc=$?; FAILED=$((FAILED + 1)); say "$name: FAILED (exit $rc) — continuing"; fi
}

# ── 0. import the paper (under the drug lock) ───────────────────────────────────────────
if [ "$n_sources" = 1 ]; then
  if [ -n "$IMPORT_PDF" ]; then SRC_ARGS=(--pdf "$IMPORT_PDF"); SRC="$IMPORT_PDF"
  elif [ -n "$IMPORT_LINK" ]; then SRC_ARGS=(--link "$IMPORT_LINK"); SRC="$IMPORT_LINK"
  else SRC_ARGS=(--text-file "$IMPORT_TEXT" --text-kind "$IMPORT_TEXT_KIND"); SRC="pasted $IMPORT_TEXT_KIND"
  fi
  say "import: $SRC"
  IMPORT_OUT="$(python -m pharmacolib.literature.import_manual "${SRC_ARGS[@]}" \
                --drug "$DRUG_KEY" --id "$IMPORT_ID" --name "$IMPORT_NAME" \
                --record-name "$IMPORT_RECORD" --backend "$BACKEND" --model "$MODEL" \
                --ollama-url "${OLLAMA_URL:-${OLLAMA_HOST:-}}" 2>&1)"; rc=$?
  printf '%s\n' "$IMPORT_OUT"
  STEM="$(printf '%s\n' "$IMPORT_OUT" | sed -n 's/^STEM=//p' | tail -1)"
  if [ "$rc" -ne 0 ] || [ -z "$STEM" ]; then
    say "import: FAILED (exit $rc) — nothing run"; exit 1
  fi
  say "import: ok — paper $STEM; the scholar runs on it alone"
  EXTRA_SCHOLAR+=(--paper "$STEM")
fi

MODEL_ARGS=(); [ -n "$MODEL" ] && MODEL_ARGS=(--model "$MODEL")
URL_ARGS=();   [ -n "$OLLAMA_URL" ] && URL_ARGS=(--ollama-url "$OLLAMA_URL")

# ── 1. scholar ───────────────────────────────────────────────────────────────────────────
# --no-fallback: a dropped Ollama host waits and retries rather than silently swapping the
# model for a local one (which would invalidate the extraction). --no-xcheck unless asked:
# the two-model cross-check is a second full LLM pass. --cached-only pairs with
# --refresh-papers so a refresh re-lists PubMed but does not re-chase every PDF.
SCHOLAR_ARGS=(--backend "$BACKEND" "${MODEL_ARGS[@]}" "${URL_ARGS[@]}" --no-fallback)
[ "$XCHECK" = 1 ]  || SCHOLAR_ARGS+=(--no-xcheck)
[ "$FORCE" = 1 ]   && SCHOLAR_ARGS+=(--force)
[ "$REFRESH" = 1 ] && SCHOLAR_ARGS+=(--refresh-papers --cached-only)
stage scholar python -m pharmacolib.pk.scholar_agent "$DRUG" "${SCHOLAR_ARGS[@]}" "${EXTRA_SCHOLAR[@]}"

# ── 2. engineer ──────────────────────────────────────────────────────────────────────────
# NOT the engineer.sh wrapper: that one hardcodes --force, which rebuilds every model.
# No --ollama-url: the engineer has no such flag (its rendering is deterministic; it never
# calls a model), and passing it made the stage fail on argparse for every drug of a run
# started with --ollama-url — the panels were then re-judged on models nobody rebuilt.
ENG_ARGS=()                      # the engineer is deterministic: no --backend/--model (O4)
[ "$FORCE" = 1 ] && ENG_ARGS+=(--force)
stage engineer python -m pharmacolib.pk.engineer_agent "$DRUG" "${ENG_ARGS[@]}"

# ── 3. fmu payloads ──────────────────────────────────────────────────────────────────────
stage fmu python -m pharmacolib.export.fmu --payloads --drug "$DRUG"

# ── 4. reviewer ──────────────────────────────────────────────────────────────────────────
REV_ARGS=(--backend "$REVIEW_BACKEND")
if [ "$REVIEW_BACKEND" != "none" ]; then REV_ARGS+=("${MODEL_ARGS[@]}" "${URL_ARGS[@]}"); fi
[ "$FORCE" = 1 ] && REV_ARGS+=(--force)
stage reviewer python -m pharmacolib.pk.reviewer_agent "$DRUG" "${REV_ARGS[@]}"

# ── 5. docs ──────────────────────────────────────────────────────────────────────────────
stage docs python -m pharmacolib.docs.build "$DRUG"

say "done — $FAILED stage(s) failed"
exit "$FAILED"
