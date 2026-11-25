#!/usr/bin/env bash
cd "$(dirname "$0")/.."
set -euo pipefail

# Base URL of your Ollama instance, e.g. http://localhost:11434
OLLAMA_URL="${OLLAMA_URL:-${OLLAMA_HOST:-http://127.0.0.1:11434}}"

JSON_FILE="${1:-models.json}"

jq -r '.models[].model' "$JSON_FILE" | while IFS= read -r model; do
  echo "Pulling model: $model"
  curl "$OLLAMA_URL/api/pull" \
    -H 'Content-Type: application/json' \
    -d "{\"model\":\"$model\"}"
  echo    # newline after each request
done