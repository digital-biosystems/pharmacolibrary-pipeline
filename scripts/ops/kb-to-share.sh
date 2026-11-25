#!/usr/bin/env bash
# scripts/ops/kb-to-share.sh — move the knowledgebase's data onto a shared folder; the local
# copy stays behind as a frozen backup (no syncing afterwards).
#
#   scripts/ops/kb-to-share.sh            # dry run: what rsync would change
#   scripts/ops/kb-to-share.sh --apply    # pause jobs, mirror, swap, resume
#
# The share (vboxsf) is case-INSENSITIVE and cannot follow a symlink stored on it, so:
#   - knowledgebase/ stays a real local directory; only drugs/, drugs_non_atc/ and toxins/
#     become LOCAL symlinks to the share (a symlink on ext4 pointing at the share resolves);
#   - the drugs_view_* views stay local: their relative links (../drugs/drug_x) now resolve
#     through knowledgebase/drugs -> share;
#   - stems equal but for case must be gone first (python -m pharmacolib.literature.case_clash).
# Running jobs are paused (SIGSTOP) during the mirror and swap and resumed (SIGCONT) after; they
# open files by path, so after the swap their reads and writes go to the share. A file open at
# the moment of the pause finishes into the backup — a handful of YAMLs.
set -euo pipefail
REPO="$(git -C "$(dirname -- "$(readlink -f -- "${BASH_SOURCE[0]}")")" rev-parse --show-toplevel)"
cd "$REPO"
SHARE="${KB_SHARE:?set KB_SHARE to the shared folder that will hold the knowledgebase}"
BACKUP="${KB_BACKUP:-$REPO/knowledgebase.local-backup-$(date +%Y%m%d)}"
PARTS=(drugs drugs_non_atc toxins)
APPLY=0; [ "${1:-}" = --apply ] && APPLY=1

for p in "${PARTS[@]}"; do
  [ -L "knowledgebase/$p" ] && { echo "knowledgebase/$p is already a symlink — nothing to do" >&2; exit 1; }
done
source "$HOME/venv/bin/activate"
n=$(python -m pharmacolib.literature.case_clash | tail -1 | awk '{print $1}')
[ "$n" = 0 ] || { echo "$n case clash(es) left — run case_clash --apply first" >&2; exit 1; }

if [ "$APPLY" -eq 0 ]; then
  for p in "${PARTS[@]}"; do
    echo "== $p"; rsync -rt --modify-window=2 --no-links --delete --dry-run --stats "knowledgebase/$p/" "$SHARE/$p/" \
      | grep -E "Number of (regular files transferred|deleted files)"
  done
  exit 0
fi

PG=data/runs/.kb-swap-pgids.txt; : > "$PG"
for f in logs/dg-queue*.log.pid logs/scholar-*.log.pid logs/ddd-bench*.log.pid logs/pd-*.log.pid; do
  [ -f "$f" ] || continue; p=$(cat "$f"); [ -n "$p" ] && kill -0 "-$p" 2>/dev/null && echo "$p ${f%.pid}" >> "$PG"
done
grep "dg-queue" "$PG" | while read -r p _; do kill -STOP "-$p"; done || true
grep -v "dg-queue" "$PG" | while read -r p _; do kill -STOP "-$p"; done || true
echo "paused $(wc -l < "$PG") job group(s)"
resume() {
  grep -v "dg-queue" "$PG" | while read -r p _; do kill -CONT "-$p" 2>/dev/null || true; done
  grep "dg-queue" "$PG" | while read -r p _; do kill -CONT "-$p" 2>/dev/null || true; done
  echo "resumed"
}
trap resume EXIT

for p in "${PARTS[@]}"; do
  echo "== mirror $p $(date +%T)"
  rsync -rt --modify-window=2 --no-links --delete --stats "knowledgebase/$p/" "$SHARE/$p/" \
    | grep -E "Number of (regular files transferred|deleted files)"
done
mkdir -p "$BACKUP"
for p in "${PARTS[@]}"; do
  mv "knowledgebase/$p" "$BACKUP/$p"
  ln -s "$SHARE/$p" "knowledgebase/$p"
done
ls -ld knowledgebase/drugs knowledgebase/drugs_non_atc knowledgebase/toxins
echo "backup: $BACKUP"
