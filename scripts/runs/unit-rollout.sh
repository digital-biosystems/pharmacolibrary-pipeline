#!/usr/bin/env bash
#
# scripts/runs/unit-rollout.sh — roll the 2026-11-03 unit rules out to cached records, no
# scholar LLM calls: backup → unit census → renormalize_units (cache repair) → revalidate_cache
# (validate rules v8) → engineer (content-aware) → FMU payloads → reviewer → unit census.
#
#   SOURCE=ddd scripts/runs/unit-rollout.sh          # one panel (default ddd)
#   SOURCE=all scripts/runs/unit-rollout.sh          # every drug
#   TOXINS=1 SOURCE=toxins scripts/runs/unit-rollout.sh
#
# The backup holds each drug's papers/_interpretv2.yaml, _validatev2.yaml and _reviewv2.yaml
# under knowledgebase/_backups/unit-rollout-<source>-<stamp>/ (restore by copying back).
# The reviewer runs deterministically (--backend none); only verdict notes whose facts changed
# are rewritten, by TEXT_BACKEND (default einfracz; TEXT_BACKEND=none keeps the checker's words).
# Detached + followed via run_logged.sh — Ctrl-C detaches, kill -TERM -$(cat <log>.pid) stops.
set -uo pipefail
REPO_ROOT="$(git -C "$(dirname -- "${BASH_SOURCE[0]}")" rev-parse --show-toplevel)"
cd "$REPO_ROOT"
SOURCE="${SOURCE:-ddd}"
source "$REPO_ROOT/scripts/lib/run_logged.sh"
detach_self "unit-rollout-${SOURCE}.log" "$@"

source "$HOME/venv/bin/activate"
export REQUESTS_CA_BUNDLE=/etc/ssl/certs/ca-certificates.crt
export PK_OMC_DOCKER="${PK_OMC_DOCKER:-openmodelica/openmodelica:v1.26.3-gui}"
[ "${TOXINS:-0}" = "1" ] && export PHARMACOLIB_TOXIN_MODE=1
TEXT_BACKEND="${TEXT_BACKEND:-einfracz}"
STAMP="$(date +%Y%m%d-%H%M)"
BACKUP="knowledgebase/_backups/unit-rollout-${SOURCE}-${STAMP}"
CENSUS="data/runs/unit_census"

stage() { echo; echo "=== [$(date '+%F %T')] $1 ==="; shift; "$@" || echo "!!! stage failed (exit $?) — continuing"; }

backup() {
  python - "$SOURCE" "$BACKUP" <<'EOF'
import shutil, sys
from pathlib import Path
from pharmacolib import paths
src, dst = sys.argv[1], Path(sys.argv[2])
n = 0
for d in paths.resolve_source_dirs(src):
    for name in ("_interpretv2.yaml", "_validatev2.yaml", "_reviewv2.yaml"):
        f = d / "papers" / name
        if f.is_file():
            out = dst / d.parent.name / d.name / "papers"
            out.mkdir(parents=True, exist_ok=True)
            shutil.copy2(f, out / name)
            n += 1
print(f"[backup] {n} file(s) → {dst}")
EOF
}

mkdir -p "$CENSUS"
stage backup   backup
stage census   python -m pharmacolib.pk.unit_census --source "$SOURCE" --top 5 \
                 --json "$CENSUS/${SOURCE}-${STAMP}-before.json"
stage repair   python -m pharmacolib.pk.renormalize_units --source "$SOURCE"
stage validate python -m pharmacolib.pk.revalidate_cache --source "$SOURCE"
stage engineer python -m pharmacolib.pk.engineer_agent_set --source "$SOURCE" </dev/null
stage fmu      python -m pharmacolib.export.fmu --payloads --source "$SOURCE" </dev/null
stage reviewer python -m pharmacolib.pk.reviewer_agent_set --source "$SOURCE" \
                 --backend none --force --text-backend "$TEXT_BACKEND" </dev/null
stage census   python -m pharmacolib.pk.unit_census --source "$SOURCE" --top 5 \
                 --json "$CENSUS/${SOURCE}-${STAMP}-after.json"
echo "[unit-rollout] done — backup in $BACKUP"
