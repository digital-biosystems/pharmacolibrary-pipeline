#!/usr/bin/env bash
# Run check-wasm-fmu.mjs over every template payload in the KB (or those given) and summarise.
#
#   scripts/docs/check-wasm-all.sh                       # every models/fmu_params/*_params.json
#   scripts/docs/check-wasm-all.sh --template PK_3M_3C   # only one template's records
#   scripts/docs/check-wasm-all.sh path/to/a_params.json …
#
# Each observable's browser (WebAssembly) peak is compared with the reference the engineer's
# Modelica run recorded; a parent–metabolite record checks parent AND metabolites. Exit 1 when
# any observable FAILs. Output: one line per observable, then OK/FAIL totals.
set -uo pipefail
REPO_ROOT="$(git -C "$(dirname -- "$(readlink -f -- "${BASH_SOURCE[0]}")")" rev-parse --show-toplevel)"
cd "$REPO_ROOT"
TEMPLATE=""
files=()
while [ $# -gt 0 ]; do
  case "$1" in
    --template) TEMPLATE="$2"; shift 2 ;;
    *) files+=("$1"); shift ;;
  esac
done
[ ${#files[@]} -gt 0 ] || mapfile -t files < <(ls knowledgebase/drugs*/drug_*/models/fmu_params/*_params.json 2>/dev/null)
ok=0; fail=0
for f in "${files[@]}"; do
  if [ -n "$TEMPLATE" ] && ! grep -q "\"template\": \"$TEMPLATE\"" "$f"; then continue; fi
  while IFS= read -r line; do
    echo "$(basename "$f" _params.json)  $line"
    case "$line" in *FAIL*) fail=$((fail+1)) ;; *OK*) ok=$((ok+1)) ;; esac
  done < <(timeout 300 node scripts/docs/check-wasm-fmu.mjs "$f" 2>&1 | grep -E '^\s+\S+: peak')
done
echo "check-wasm-all: $ok OK, $fail FAIL"
[ "$fail" -eq 0 ]
