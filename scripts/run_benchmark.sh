#!/usr/bin/env bash
#
# scripts/run_benchmark.sh — benchmark the scholar_agent non-vision LLM steps across
# several backend/model combos, on ONE representative drug, with DEFAULT rounds.
#
# Drug: paracetamol — a representative dbs drug (9 downloaded PDFs, 10 population_pk
# papers, ~18 extractable PK records, relevance screen already cached): substantial popPK
# literature that exercises the screen + extraction meaningfully, without the long runtime
# of the heaviest drugs (simvastatin/ibuprofen ~25 PDFs). Override with DRUG=<name>.
#
# For each combo it runs:
#   python -m pharmacolib.pk.scholar_agent <DRUG> --benchmark \
#       --backend <B> --model <M> --out <OUT>
# which reuses all cached inputs (papers, GROBID text, vision charts) and re-runs only the
# relevance screen + PK extraction + judge, writing isolated per-model output + timings to
# <OUT>/{backend}__{model}/drug_<DRUG>/benchmark.json.
#
# Usage:
#   scripts/run_benchmark.sh                          # drug=paracetamol, out=benchmark/
#   DRUG=tolvaptan OUT=bench2 scripts/run_benchmark.sh
#   OPENAI_API_KEY=sk-... scripts/run_benchmark.sh    # needed for the openai combos
#
# The sweep runs detached (own session) with its combined log followed in the foreground,
# so Ctrl-C detaches instead of killing it; re-attach with
#   scripts/lib/run_logged.sh --attach benchmark/run_benchmark.log
#
# Env overrides: DRUG (single drug), OUT (output root), OLLAMA_HOST (ollama URL).

set -uo pipefail
SCRIPT="$(readlink -f -- "${BASH_SOURCE[0]}")"            # absolute: survives the cd below
cd "$(dirname -- "$SCRIPT")/.."                           # repo root

# shellcheck disable=SC1090
source ~/venv/bin/activate 2>/dev/null || true
export REQUESTS_CA_BUNDLE="${REQUESTS_CA_BUNDLE:-/etc/ssl/certs/ca-certificates.crt}"
# The OpenAI/Anthropic SDKs use httpx, which ignores REQUESTS_CA_BUNDLE — behind a
# corporate MITM proxy their TLS handshake fails ("self-signed certificate in chain").
# PK_AGENT_INSECURE_SSL makes those backends build an httpx client with verify=False.
export PK_AGENT_INSECURE_SSL="${PK_AGENT_INSECURE_SSL:-1}"

DRUG="${DRUG:-paracetamol}"
OUT="${OUT:-benchmark}"
mkdir -p "$OUT"

# Run the whole sweep detached from this terminal and follow its log here: the session
# sees live output, while Ctrl-C stops only the `tail` and leaves the (multi-hour) sweep
# running. Re-attach with: scripts/lib/run_logged.sh --attach <OUT>/run_benchmark.log
# shellcheck disable=SC1091
source "$(dirname -- "$SCRIPT")/lib/run_logged.sh"
detach_self "$OUT/run_benchmark.log" "$@"

# backend / model combos to compare (default rounds — nothing passed to --rounds)
RUNS=(
  "ollama qwen3.6:27b-q8_0"
  "ollama gpt-oss:120b"
  "openai gpt-5.4-mini"
  "openai gpt-5.4"
)

echo "Benchmark: drug=$DRUG  out=$OUT/  (default rounds)"
echo

failed=()
for pair in "${RUNS[@]}"; do
  read -r backend model <<< "$pair"
  tag="${backend}__$(printf '%s' "$model" | tr -c 'A-Za-z0-9' '_')"
  log="$OUT/${tag}.log"

  if [ "$backend" = "openai" ] && [ -z "${OPENAI_API_KEY:-}" ]; then
    echo "=== SKIP $backend / $model — OPENAI_API_KEY not set ==="
    echo
    continue
  fi

  echo "=== [$(date '+%F %T')] benchmark  $backend / $model  on  $DRUG  ->  $log ==="
  # APPEND to the per-model log (one log per backend/model, accumulating across drugs and
  # reruns) with a header so each run is distinguishable — earlier `tee` overwrote it, so a
  # second drug clobbered the first drug's log.
  printf '\n===== %s  drug=%s  backend=%s  model=%s  rounds=default =====\n' \
    "$(date '+%F %T')" "$DRUG" "$backend" "$model" >> "$log"
  # Per-model isolation: a backend that errors (API down, TLS, model missing) must not
  # abort the whole sweep — record it and move on to the next combo.
  if python -m pharmacolib.pk.scholar_agent \
        "$DRUG" --benchmark --backend "$backend" --model "$model" \
        --out "$OUT" 2>&1 | tee -a "$log"; then
    echo "=== done $backend / $model  ->  $OUT/$tag/drug_$DRUG/benchmark.json ==="
  else
    echo "=== FAILED $backend / $model (rc=${PIPESTATUS[0]}) — see $log; continuing ==="
    failed+=("$backend/$model")
  fi
  echo
done

echo "All runs complete. Per-combo results for $DRUG:"
ls -1 "$OUT"/*/drug_"$DRUG"/benchmark.json 2>/dev/null || echo "  (no benchmark.json written)"
if [ "${#failed[@]}" -gt 0 ]; then
  echo "Failed combo(s): ${failed[*]}"
fi
