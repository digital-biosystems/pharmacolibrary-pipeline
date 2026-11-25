#!/usr/bin/env bash
# ddd benchmark on the e-INFRA CZ OpenAI-compatible API (--backend einfracz) — one model for
# text and table images.
#
#   scripts/eval/benchmark-einfracz.sh                          # qwen3.8-flash-next
#   EINFRACZ_BENCH_MODEL=qwen3.8-27b scripts/eval/benchmark-einfracz.sh
#   EINFRACZ_BENCH_MODEL=glm-5.3-flash EINFRACZ_BENCH_VISION_MODEL=qwen3.8-27b scripts/eval/benchmark-einfracz.sh
#
# A text-only model (glm-5.3, glm-5.3-flash, deepseek, gpt-oss, mistral) cannot read the table
# images, so EINFRACZ_BENCH_VISION_MODEL names the model that does; it defaults to the
# benchmarked model itself.
#
# Key: EINFRACZ_API_KEY or ~/.config/pharmacolibrary/einfracz_api_key (never in this file or a
# log). NOTE: this sends the ddd papers' text and table images to llm.ai.e-infra.cz.
# Overlay benchmark/einfracz__<model>/kb/, scored against data/truth like the others.
# At the end the scores go to the benchmark history (the dashboard's Benchmarks page) and the docs
# ledger's benchmark pages are rewritten: scripts/eval/benchmark-record.sh (BENCH_RECORD=0 skips it).
set -euo pipefail
SCRIPT="$(readlink -f -- "${BASH_SOURCE[0]}")"   # absolute: detach_self re-execs this file
REPO_ROOT="$(git -C "$(dirname -- "$SCRIPT")" rev-parse --show-toplevel)"
source "$HOME/venv/bin/activate"
cd "$REPO_ROOT"
MODEL="${EINFRACZ_BENCH_MODEL:-qwen3.8-flash-next}"
VISION_MODEL="${EINFRACZ_BENCH_VISION_MODEL:-$MODEL}"
source "$REPO_ROOT/scripts/lib/run_logged.sh"
detach_self "ddd-benchmark-einfracz-${MODEL//[:\/]/_}.log" "$@"
export PUBLISHER_DIRECT=1
export SSL_CERT_FILE=/etc/ssl/certs/ca-certificates.crt REQUESTS_CA_BUNDLE=/etc/ssl/certs/ca-certificates.crt
export PK_SCHOLAR_XCHECK=0
python -m pharmacolib.pk.scholar_agent_set --source ddd --benchmark --backend einfracz \
  --model "$MODEL" --vision-backend einfracz --vision-model "$VISION_MODEL" --force --no-fallback "$@"
rc=0
"$REPO_ROOT/scripts/eval/benchmark-regtest.sh" --backend einfracz --model "$MODEL" || rc=$?
# record the scores (popPK, PD, PGx) in data/benchmarks/history.jsonl and rewrite the docs'
# benchmark pages; BENCH_DOCS=0 leaves the docs alone (benchmark-einfracz-all.sh does it once).
# Not committed. Skip the whole step with BENCH_RECORD=0.
if [ "${BENCH_RECORD:-1}" != "0" ]; then
  "$REPO_ROOT/scripts/eval/benchmark-record.sh" --model "$MODEL" || true
fi
exit "$rc"
