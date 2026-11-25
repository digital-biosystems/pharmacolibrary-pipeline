#!/usr/bin/env bash
# scripts/ops/local-dirs.sh — create the per-machine data directories the pipeline writes to.
#
#   scripts/ops/local-dirs.sh              # a real directory for each missing path
#   scripts/ops/local-dirs.sh /data/pl     # a symlink to /data/pl/<path> for each missing path
#
# These paths are gitignored, not committed: an absolute symlink is valid on one machine only
# (a checkout on WSL or another host found the first machine's home directory and "mkdir logs" failed with
# "File exists"). An existing directory or working symlink is left alone; a broken symlink is
# reported and left alone too — remove it, then run again.
set -euo pipefail
REPO="$(git -C "$(dirname -- "$(readlink -f -- "${BASH_SOURCE[0]}")")" rev-parse --show-toplevel)"
cd "$REPO"
TARGET="${1:-}"
PATHS=(build logs data/derived data/inputs/clinpgx)

for p in "${PATHS[@]}"; do
  if [ -L "$p" ] && [ ! -e "$p" ]; then
    echo "broken symlink: $p -> $(readlink "$p") (remove it and run again)" >&2
    continue
  fi
  [ -e "$p" ] && { echo "exists: $p"; continue; }
  mkdir -p "$(dirname -- "$p")"
  if [ -n "$TARGET" ]; then
    mkdir -p "$TARGET/$p"
    ln -s "$TARGET/$p" "$p"
    echo "linked: $p -> $TARGET/$p"
  else
    mkdir "$p"
    echo "created: $p"
  fi
done
