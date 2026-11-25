#!/usr/bin/env python3
"""
create_atc_views.py — Build an ATC-hierarchy symlink tree over the drug KB.

Creates:
  knowledgebase/drugs_view_atc/
    {L1}_{L1Name}/
      {L2}_{L2Name}/
        {L3}_{L3Name}/
          {L4}_{L4Name}/
            {L5}_{L5Name}  →  (relative symlink → ../../../../drugs/drug_{name})

The leaf entry at level 5 is a relative symlink to the matching
knowledgebase/drugs/drug_{generic_name}/ directory.

Drugs with multiple ATC codes appear as symlinks in multiple branches.
Drugs without any 7-character ATC code are listed in a report at the end.

A YAML mismatch report is written to:
  knowledgebase/drugs_view_atc/_name_mismatches.yaml

Usage:
  python create_atc_views.py [--clean] [--dry-run]
"""

import argparse
import csv
import os
import re
import shutil
from pathlib import Path

import yaml

from pharmacolib import paths
from pharmacolib.build_kb import _atc_name_matches
REPO_ROOT    = paths.REPO_ROOT
KB           = paths.KB
KB_DRUGS     = KB / "drugs"
KB_ATC_VIEW  = KB / "drugs_view_atc"
ATC_CSV_DIR  = paths.INPUTS / "atc_codes" / "output"


# ── Name helpers ──────────────────────────────────────────────────────────────

def to_camel(name: str) -> str:
    """'STOMATOLOGICAL PREPARATIONS' → 'StomatologicalPreparations'"""
    words = re.sub(r"[^\w\s]", " ", name).split()
    return "".join(w.capitalize() for w in words)


def dir_name(code: str, name: str) -> str:
    return f"{code}_{to_camel(name)}"


# ── ATC data loader ───────────────────────────────────────────────────────────

def load_atc_names(csv_dir: Path) -> dict[str, str]:
    """
    Return {atc_code: atc_name} for every level (1–5) in the most recent CSV.
    Level-5 codes are 7 chars; levels 1–4 are 1/3/4/5 chars respectively.
    """
    files = sorted(csv_dir.glob("*.csv"))
    if not files:
        raise FileNotFoundError(f"No ATC CSV files found in {csv_dir}")
    path = files[-1]
    print(f"ATC source: {path.name}")

    names: dict[str, str] = {}
    with open(path, encoding="utf-8") as f:
        for row in csv.DictReader(f):
            code = row.get("atc_code", "").strip()
            name = row.get("atc_name", "").strip()
            if code and name:
                names[code] = name
    return names


def atc_hierarchy(code7: str, names: dict[str, str]) -> list[tuple[str, str]]:
    """
    Return five (code, name) pairs for levels 1–5 of a 7-char ATC code.
    Falls back to the code string itself when a name is not in the CSV.
    """
    prefixes = (code7[0], code7[:3], code7[:4], code7[:5], code7)
    return [(p, names.get(p, p)) for p in prefixes]


# ── View builder ──────────────────────────────────────────────────────────────

def build_views(dry_run: bool) -> None:
    if not KB_DRUGS.exists():
        raise SystemExit(f"Drug directory not found: {KB_DRUGS}")

    atc_names = load_atc_names(ATC_CSV_DIR)
    print(f"Loaded {len(atc_names)} ATC names.\n")

    if not dry_run:
        KB_ATC_VIEW.mkdir(parents=True, exist_ok=True)

    mismatches: list[dict]  = []  # ATC name ≠ generic_name
    # drugs with no valid L5 ATC code, split by reason:
    no_atc_combo:      list[str] = []  # multi-component with no dedicated L5 ATC code
    no_atc_mismatch:   list[dict] = []  # name differs from all ATC names for its codes
    no_atc_invalid:    list[dict] = []  # non-7-char codes (veterinary, placeholder, etc.)
    no_atc_nosource:   list[str] = []  # no ATC codes in any field
    created = updated = skipped = 0

    drug_dirs = sorted(
        d for d in KB_DRUGS.iterdir()
        if d.is_dir() and d.name.startswith("drug_")
    )
    total = len(drug_dirs)

    for i, drug_dir in enumerate(drug_dirs, 1):
        manifest_path = drug_dir / "manifest.yaml"
        if not manifest_path.exists():
            continue

        with open(manifest_path, encoding="utf-8") as f:
            manifest = yaml.safe_load(f) or {}

        generic_name  = manifest.get("generic_name", "")
        is_combination = ";" in generic_name or " / " in generic_name
        single_l5     = [c for c in (manifest.get("atc_codes") or []) if len(c) == 7]
        combo_l5      = [c for c in (manifest.get("atc_combination_codes") or []) if len(c) == 7]
        all_l5_codes  = single_l5 + combo_l5   # use both for symlinks
        all_raw_codes = (manifest.get("atc_codes") or []) + (manifest.get("atc_combination_codes") or [])
        combo_codes   = manifest.get("atc_combination_codes") or []

        if not all_l5_codes:
            label = generic_name or drug_dir.name
            if is_combination:
                # Combination drug with no valid L5 code at all.
                no_atc_combo.append(label)
            elif all_raw_codes:
                # Has codes but none are 7 chars (veterinary Q-codes, placeholders, etc.)
                no_atc_invalid.append({
                    "generic_name": label,
                    "drug_dir":     drug_dir.name,
                    "atc_codes":    all_raw_codes,
                })
            elif combo_codes:
                # All codes were classified as combination — name doesn't match any ATC name
                no_atc_mismatch.append({
                    "generic_name":          label,
                    "drug_dir":              drug_dir.name,
                    "atc_combination_codes": combo_codes[:5],
                })
            else:
                no_atc_nosource.append(label)
            continue

        for atc_code in all_l5_codes:
            hierarchy = atc_hierarchy(atc_code, atc_names)
            # hierarchy[4] is (L5_code, L5_name)
            l5_code, l5_name = hierarchy[4]

            # Report mismatches only for single-compound codes.  Combination codes
            # (combo_l5) by definition don't match the drug's generic_name — they
            # were classified as combination precisely because of that mismatch.
            # A catch-all row ("various"/"combinations") is DELIBERATELY named for its
            # level-4 parent plus its code, so it never matches the L5 name — reporting all
            # 46 of them as drift would bury the real mismatches.
            if (atc_code in single_l5
                    and generic_name
                    and l5_name != l5_code
                    and not manifest.get("atc_placeholder")
                    and not _atc_name_matches(l5_name, generic_name)):
                mismatches.append({
                    "atc_code":     l5_code,
                    "atc_name":     l5_name,
                    "generic_name": generic_name,
                    "drug_dir":     drug_dir.name,
                })

            # Build the path of the leaf symlink
            parts       = [dir_name(code, name) for code, name in hierarchy]
            leaf_parent = KB_ATC_VIEW.joinpath(*parts[:4])  # L1/L2/L3/L4
            leaf_path   = leaf_parent / parts[4]            # L1/L2/L3/L4/L5

            # Relative path from leaf_parent → drug_dir
            rel_target = Path(os.path.relpath(drug_dir, leaf_parent))

            if dry_run:
                print(f"  {leaf_path.relative_to(KB_ATC_VIEW)}  →  {rel_target}")
                created += 1
                continue

            leaf_parent.mkdir(parents=True, exist_ok=True)

            if leaf_path.is_symlink():
                current = os.readlink(leaf_path)
                if current == str(rel_target):
                    skipped += 1
                    continue
                # Stale symlink — update it
                leaf_path.unlink()
                leaf_path.symlink_to(rel_target)
                updated += 1
                continue

            if leaf_path.exists():
                print(f"  [WARN] Real path exists (not a symlink), skipping: {leaf_path}")
                skipped += 1
                continue

            leaf_path.symlink_to(rel_target)
            created += 1

        if i % 2000 == 0:
            print(f"  {i}/{total} drug dirs processed...", flush=True)

    # ── Summary ───────────────────────────────────────────────────────────────
    total_no_atc = (len(no_atc_combo) + len(no_atc_mismatch)
                    + len(no_atc_invalid) + len(no_atc_nosource))
    tag = " (dry-run)" if dry_run else ""
    print(f"\nSymlinks{tag}: created={created}  updated={updated}  skipped={skipped}")
    print(f"Name mismatches (ATC vs manifest): {len(mismatches)}")
    print(f"Drugs without L5 ATC code: {total_no_atc}  "
          f"(combination={len(no_atc_combo)}, "
          f"name_mismatch={len(no_atc_mismatch)}, "
          f"invalid_code={len(no_atc_invalid)}, "
          f"no_source={len(no_atc_nosource)})")

    if no_atc_combo:
        print(f"\n  combination ({len(no_atc_combo)}): multi-component drugs with no dedicated L5 ATC code.")
        print("    These lack any valid ATC assignment and should remain in drugs_non_atc/.")
        for name in no_atc_combo[:5]:
            print(f"    {name}")
        if len(no_atc_combo) > 5:
            print(f"    ... and {len(no_atc_combo) - 5} more")

    if no_atc_mismatch:
        print(f"\n  name_mismatch ({len(no_atc_mismatch)}): single-compound drugs whose name doesn't match any ATC L5 name.")
        print("    All their codes landed in atc_combination_codes. Check for")
        print("    stale duplicate entries or non-INN names in the source databases.")
        for entry in no_atc_mismatch[:5]:
            codes_str = ", ".join(
                f"{c}={atc_names.get(c, '?')}" for c in entry["atc_combination_codes"]
            )
            print(f"    {entry['generic_name']!r}  [{codes_str}]")
        if len(no_atc_mismatch) > 5:
            print(f"    ... and {len(no_atc_mismatch) - 5} more")

    if no_atc_invalid:
        print(f"\n  invalid_code ({len(no_atc_invalid)}): non-7-character ATC codes "
              "(veterinary Q-codes, placeholders).")
        for entry in no_atc_invalid:
            print(f"    {entry['generic_name']!r}  {entry['atc_codes']}")

    if no_atc_nosource:
        print(f"\n  no_source ({len(no_atc_nosource)}): no ATC codes found in any source.")
        for name in no_atc_nosource[:10]:
            print(f"    {name}")
        if len(no_atc_nosource) > 10:
            print(f"    ... and {len(no_atc_nosource) - 10} more")

    if mismatches:
        print("\nSample mismatches (first 30):")
        for m in mismatches[:30]:
            print(f"  {m['atc_code']}  ATC='{m['atc_name']}'  "
                  f"drug='{m['generic_name']}'  ({m['drug_dir']})")
        if len(mismatches) > 30:
            print(f"  ... and {len(mismatches) - 30} more")

    if not dry_run:
        report_path = KB_ATC_VIEW / "_name_mismatches.yaml"
        with open(report_path, "w", encoding="utf-8") as f:
            yaml.dump(
                {
                    "total_mismatches":  len(mismatches),
                    "total_no_atc":      total_no_atc,
                    "mismatches":        mismatches,
                    "no_atc_combination": no_atc_combo,
                    "no_atc_name_mismatch": no_atc_mismatch,
                    "no_atc_invalid_code":  no_atc_invalid,
                    "no_atc_no_source":     no_atc_nosource,
                },
                f,
                allow_unicode=True,
                sort_keys=False,
                default_flow_style=False,
            )
        print(f"\nFull report: {report_path}")
        print(f"ATC view:    {KB_ATC_VIEW}")


# ── Main ──────────────────────────────────────────────────────────────────────

def main() -> None:
    parser = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument("--clean",   action="store_true",
                        help="Remove drugs_view_atc/ before rebuilding")
    parser.add_argument("--dry-run", action="store_true",
                        help="Print what would be created without touching the disk")
    args = parser.parse_args()

    if args.clean and not args.dry_run:
        if KB_ATC_VIEW.exists():
            print(f"Removing {KB_ATC_VIEW} ...")
            shutil.rmtree(KB_ATC_VIEW)

    build_views(dry_run=args.dry_run)


if __name__ == "__main__":
    main()
