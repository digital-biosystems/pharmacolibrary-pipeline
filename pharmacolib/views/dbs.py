#!/usr/bin/env python3
"""
views/dbs.py — Build a "drugs of interest" view of the drug KB.

Creates a flat directory of relative symlinks pointing at the real drug_* directories
for the curated drugs-of-interest list (paths.DRUGS_OF_INTEREST, overridable with
PHARMACOLIB_DRUGS_OF_INTEREST).  Latin INN forms (e.g. doxazosinum) are resolved to the
English slug.

  knowledgebase/drugs_view_dbs/
    drug_{slug}    →  (relative symlink → ../drugs/drug_{slug}  or  ../drugs_non_atc/...)
    _summary.yaml  — configured names, resolved slugs, any not found

The view is regenerated idempotently: links no longer in the configured set are pruned,
so editing DRUGS_OF_INTEREST and re-running keeps the directory in sync.

Usage:
  python -m pharmacolib.views.dbs [--clean] [--dry-run]
"""

import argparse
import os
import shutil
from pathlib import Path

import yaml

from pharmacolib import paths

REPO_ROOT    = paths.REPO_ROOT
KB           = paths.KB
KB_DBS_VIEW  = paths.DRUGS_VIEW_DBS


# ── View builder ──────────────────────────────────────────────────────────────

def build_views(dry_run: bool = False) -> None:
    """Build knowledgebase/drugs_view_dbs/ from the configured drugs-of-interest list."""
    names = paths.drugs_of_interest()

    resolved: list[tuple[str, Path]] = []   # (configured_name, drug_dir)
    missing:  list[str] = []
    seen: set[Path] = set()
    for name in names:
        d = paths.find_drug_dir_fuzzy(name)
        if d is None:
            missing.append(name)
        elif d not in seen:
            seen.add(d)
            resolved.append((name, d))

    print(f"Drugs of interest: {len(names)} configured, "
          f"{len(resolved)} resolved, {len(missing)} not found")
    if missing:
        print(f"  not found in KB: {', '.join(missing)}")

    if not dry_run:
        KB_DBS_VIEW.mkdir(parents=True, exist_ok=True)

    created = updated = skipped = pruned = 0
    keep = {d.name for _, d in resolved}

    # Prune symlinks for drugs no longer in the configured set.
    if not dry_run and KB_DBS_VIEW.exists():
        for entry in KB_DBS_VIEW.iterdir():
            if entry.is_symlink() and entry.name not in keep:
                entry.unlink()
                pruned += 1

    for name, drug_dir in resolved:
        link_path  = KB_DBS_VIEW / drug_dir.name
        rel_target = Path(os.path.relpath(drug_dir, KB_DBS_VIEW))

        if dry_run:
            print(f"  {drug_dir.name}  →  {rel_target}")
            created += 1
            continue

        if link_path.is_symlink():
            if os.readlink(link_path) == str(rel_target):
                skipped += 1
                continue
            link_path.unlink()
            link_path.symlink_to(rel_target)
            updated += 1
            continue

        if link_path.exists():
            print(f"  [WARN] Real path exists (not a symlink), skipping: {link_path}")
            skipped += 1
            continue

        link_path.symlink_to(rel_target)
        created += 1

    if not dry_run:
        summary = {
            "configured_names": names,
            "resolved":         {n: d.name for n, d in resolved},
            "not_found":        missing,
            "count":            len(resolved),
        }
        with open(KB_DBS_VIEW / "_summary.yaml", "w", encoding="utf-8") as f:
            yaml.dump(summary, f, allow_unicode=True, sort_keys=False,
                      default_flow_style=False)

    tag = " (dry-run)" if dry_run else ""
    print(f"\nSymlinks{tag}: created={created}  updated={updated}  "
          f"skipped={skipped}  pruned={pruned}")
    print(f"DBS view: {KB_DBS_VIEW}")


# Alias mirroring the notebook naming (build_atc_view / build_pgx_view / build_dbs_view).
build_dbs_view = build_views


# ── Main ──────────────────────────────────────────────────────────────────────

def main() -> None:
    parser = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument("--clean",   action="store_true",
                        help="Remove drugs_view_dbs/ before rebuilding")
    parser.add_argument("--dry-run", action="store_true",
                        help="Print what would be created without touching the disk")
    args = parser.parse_args()

    if args.clean and not args.dry_run:
        if KB_DBS_VIEW.exists():
            print(f"Removing {KB_DBS_VIEW} ...")
            shutil.rmtree(KB_DBS_VIEW)

    build_views(dry_run=args.dry_run)


if __name__ == "__main__":
    main()
