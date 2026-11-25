#!/usr/bin/env bash
# Re-extract the ddd panel into the CANONICAL KB on e-INFRA CZ (--backend einfracz), so stored
# records are read with the current table reader (table_semantics PARSER_VERSION 2): scholar
# (locate → transcribe → interpret → validate; screens stay cached) → engineer → reviewer. The
# engineer and the reviewer sync each drug into the evidence graph when one is configured.
#
#   scripts/runs/ddd/reextract-einfracz.sh                       # qwen3.8-27b
#   EINFRACZ_REEXTRACT_MODEL=glm-5.3 scripts/runs/ddd/reextract-einfracz.sh
#
# Key: EINFRACZ_API_KEY or ~/.config/pharmacolibrary/einfracz_api_key (never in this file or a
# log). NOTE: this sends the ddd papers' text and table images to llm.ai.e-infra.cz. Score the
# result with evaluation.score_pk{,_pd,_pgx} --source ddd --no-test-kb.
set -euo pipefail
SCRIPT="$(readlink -f -- "${BASH_SOURCE[0]}")"   # absolute: detach_self re-execs this file
REPO_ROOT="$(git -C "$(dirname -- "$SCRIPT")" rev-parse --show-toplevel)"
source "$HOME/venv/bin/activate"
cd "$REPO_ROOT"
MODEL="${EINFRACZ_REEXTRACT_MODEL:-qwen3.8-27b}"
source "$REPO_ROOT/scripts/lib/run_logged.sh"
detach_self "ddd-reextract-einfracz-${MODEL//[:\/]/_}.log" "$@"
export SSL_CERT_FILE=/etc/ssl/certs/ca-certificates.crt REQUESTS_CA_BUNDLE=/etc/ssl/certs/ca-certificates.crt
python -m pharmacolib.pk.scholar_agent_set --source ddd --backend einfracz \
  --model "$MODEL" --vision-backend einfracz --vision-model "$MODEL" --force --no-xcheck \
  --no-fallback "$@"
python -m pharmacolib.pk.engineer_agent_set --source ddd --force
python -m pharmacolib.pk.reviewer_agent_set --source ddd --force --backend einfracz \
  --model "$MODEL" --text-backend einfracz --text-model "$MODEL"
