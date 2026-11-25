#!/usr/bin/env bash
#
# scripts/runs/review-refresh.sh — bring popPK reviews up to date with the scholar's current
# records, with no scholar LLM calls: engineer (content-aware) → FMU payloads → reviewer, in up
# to 4 parallel slots on e-INFRA CZ, then the docs pages of the refreshed drugs and the
# site-wide pages once.
#
#   scripts/runs/review-refresh.sh                     # ddd + dph + dse (default)
#   PANELS="dbs dn1" scripts/runs/review-refresh.sh
#   SLOTS=2 DOCS=0 scripts/runs/review-refresh.sh      # fewer slots, no docs build
#   PANELS=corpus FORCE=1 ENGINEER=0 SLOTS=3 DOCS=full scripts/runs/review-refresh.sh
#                                    # every drug with popPK records, and the toxins, re-reviewed
#                                    # under the current reviewer; then the full docs build
#   SKIP_DONE_SINCE="2026-11-07T15:10" …   # resume: skip drugs the reviewer stamped since then
#
# PANELS=corpus is every drug folder with an _interpretv2.yaml (drugs/ and drugs_non_atc/),
# plus the toxins, reviewed one by one after the slots in toxin mode. FORCE=1 re-reviews
# records whose inputs did not change (a reviewer change, not a scholar change). ENGINEER=0
# skips the engineer and FMU payload stages. DOCS=full runs scripts/docs/generate-docs.sh,
# which also publishes the query and ADME databases.
#
# Why: a scholar run that re-screens a paper AFTER the reviewer leaves the review stale (on
# 2026-11-03 the ddd reviewer ran while the ddd scholar was still working on the same drugs).
# The reviewer re-reviews, without --force, exactly the records whose interpret record or
# validate verdict changed (input_hash, pk.review_freshness). A review from before the hash is
# redone when the paper was re-screened after it.
#
# The panels overlap (clopidogrel, metformin, semaglutide …), so their union is split into
# SLOTS disjoint drug lists balanced by record count. A slot runs its list as a temporary ddd
# override (PHARMACOLIB_DRUGS_DDD), so no drug is ever in two slots at once. Docs: --pages-only
# per panel (a panel-only build without it would publish SQLite exports of that panel alone),
# then one --aggregates-only (ledger, curator queue, ATC pages).
# Backup: each drug's _reviewv2.yaml under knowledgebase/_backups/review-refresh-<stamp>/.
# Detached + followed via run_logged.sh — Ctrl-C detaches, kill -TERM -$(cat <log>.pid) stops.
set -uo pipefail
REPO_ROOT="$(git -C "$(dirname -- "${BASH_SOURCE[0]}")" rev-parse --show-toplevel)"
cd "$REPO_ROOT"
PANELS="${PANELS:-ddd dph dse}"
SLOTS="${SLOTS:-4}"                      # e-INFRA allows 4 parallel runs
DOCS="${DOCS:-1}"
FORCE="${FORCE:-0}"
ENGINEER="${ENGINEER:-1}"
SKIP_DONE_SINCE="${SKIP_DONE_SINCE:-}"
REVIEW_FLAGS=()
[ "$FORCE" = "1" ] && REVIEW_FLAGS+=(--force)
[ -n "$SKIP_DONE_SINCE" ] && REVIEW_FLAGS+=(--skip-done-since "$SKIP_DONE_SINCE")
source "$REPO_ROOT/scripts/lib/run_logged.sh"
detach_self "review-refresh.log" "$@"

source "$HOME/venv/bin/activate"
export REQUESTS_CA_BUNDLE=/etc/ssl/certs/ca-certificates.crt
export PK_OMC_DOCKER="${PK_OMC_DOCKER:-openmodelica/openmodelica:v1.26.3-gui}"
BACKEND="${BACKEND:-einfracz}"
STAMP="$(date +%Y%m%d-%H%M)"
BACKUP="knowledgebase/_backups/review-refresh-${STAMP}"
SLOTDIR="logs/review-refresh-${STAMP}"
mkdir -p "$SLOTDIR"

stage() { echo; echo "=== [$(date '+%F %T')] $1 ==="; shift; "$@" || echo "!!! stage failed (exit $?) — continuing"; }

# the union of the panels → SLOTS disjoint comma lists (one per line), heaviest drug first
mapfile -t LISTS < <(python - "$SLOTS" "$BACKUP" $PANELS <<'EOF'
import shutil, sys
from pathlib import Path
import yaml
from pharmacolib import paths
slots, backup, panels = int(sys.argv[1]), Path(sys.argv[2]), sys.argv[3:]
dirs = {}
for p in panels:
    if p == "corpus":     # every drug with popPK records (toxins: after the slots)
        src = [d for d in paths.iter_drug_dirs() if (d / "papers" / "_interpretv2.yaml").is_file()]
    else:
        src = paths.resolve_source_dirs(p)
    for d in src:
        dirs.setdefault(d.name.split("_", 1)[1], d)
def weight(d):                       # popPK records the drug carries
    try:
        return len(yaml.safe_load((d / "papers" / "_interpretv2.yaml").read_text()) or {})
    except Exception:
        return 0
w = {s: weight(d) for s, d in dirs.items()}
lists, load = [[] for _ in range(slots)], [0] * slots
for s in sorted(dirs, key=lambda s: -w[s]):
    i = load.index(min(load))
    lists[i].append(s)
    load[i] += w[s]
n = 0
for d in dirs.values():
    f = d / "papers" / "_reviewv2.yaml"
    if f.is_file():
        out = backup / d.parent.name / d.name / "papers"
        out.mkdir(parents=True, exist_ok=True)
        shutil.copy2(f, out / f.name)
        n += 1
print(f"[backup] {n} review file(s) → {backup}", file=sys.stderr)
for l in lists:
    if l:
        print(",".join(l))
EOF
)
echo "panels: $PANELS → ${#LISTS[@]} slot(s); slot logs in $SLOTDIR"

run_slot() {   # $1 = slot number, $2 = comma list of drugs
  export PHARMACOLIB_DRUGS_DDD="$2"
  echo "=== slot $1: $2"
  if [ "$ENGINEER" = "1" ]; then
    stage engineer python -m pharmacolib.pk.engineer_agent_set --source ddd </dev/null
    stage fmu      python -m pharmacolib.export.fmu --payloads --source ddd </dev/null
  fi
  stage reviewer python -m pharmacolib.pk.reviewer_agent_set --source ddd \
                   --backend "$BACKEND" --text-backend "$BACKEND" "${REVIEW_FLAGS[@]}" </dev/null
  echo "=== [$(date '+%F %T')] slot $1 done"
}

i=0
for list in "${LISTS[@]}"; do
  i=$((i + 1))
  echo "[$(date '+%F %T')] slot $i: $list"
  run_slot "$i" "$list" > "$SLOTDIR/slot-$i.log" 2>&1 &
  sleep 5
done
wait
echo "[$(date '+%F %T')] all slots finished"

# the toxins of the corpus, one at a time in toxin mode (their store is not in iter_drug_dirs)
if [[ " $PANELS " == *" corpus "* ]]; then
  mapfile -t TOXINS < <(python - <<'EOF'
from pharmacolib import paths
d = paths.kb_root() / "toxins"
for t in sorted(d.iterdir()) if d.is_dir() else []:
    if (t / "papers" / "_interpretv2.yaml").is_file():
        print(t.name.split("_", 1)[1])
EOF
)
  for t in "${TOXINS[@]}"; do
    stage "reviewer toxin $t" env PHARMACOLIB_TOXIN_MODE=1 python -m \
      pharmacolib.pk.reviewer_agent_set --toxin "$t" \
      --backend "$BACKEND" --text-backend "$BACKEND" "${REVIEW_FLAGS[@]}" </dev/null
  done
fi
grep -h "re-review\|FAILED\|stage failed" "$SLOTDIR"/slot-*.log | sed 's/^/  /' | tail -40

if [ "$DOCS" = "full" ]; then
  stage "docs full build" scripts/docs/generate-docs.sh
elif [ "$DOCS" = "1" ]; then
  for p in $PANELS; do
    stage "docs $p" python -m pharmacolib.docs.build_set --source "$p" --pages-only
  done
  stage "docs site-wide" python -m pharmacolib.docs.build_set --aggregates-only
fi
echo "[$(date '+%F %T')] review-refresh DONE"
