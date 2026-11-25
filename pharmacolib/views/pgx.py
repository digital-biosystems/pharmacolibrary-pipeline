#!/usr/bin/env python3
"""
create_pgx_views.py — Build a pharmacogenomics-source view of the drug KB.

Reads every knowledgebase/drugs/drug_*/sources/clinpgx_guidelines.json
and creates:

  knowledgebase/drugs_view_pgx/
    {source}/                      e.g. CPIC/, DPWG/, RNPGx/, ...
      {drug_slug}  →  (relative symlink → ../../drugs/drug_{drug_slug})

One symlink is created per (source, drug) pair — drugs that appear in
multiple guidelines of the same source are represented only once.

Also written per source directory:
  {source}/_guidelines.yaml   — list of all guideline names / genes / drugs
                                  in that source

And at the top level:
  drugs_view_pgx/_summary.yaml  — drug counts per source, sources per drug

Usage:
  python create_pgx_views.py [--clean] [--dry-run]
"""

import argparse
import json
import os
import re
import shutil
from collections import defaultdict
from pathlib import Path

import yaml

from pharmacolib import paths
REPO_ROOT   = paths.REPO_ROOT
KB          = paths.KB
KB_DRUGS    = KB / "drugs"
KB_PGX_VIEW = KB / "drugs_view_pgx"


# ── Helpers ───────────────────────────────────────────────────────────────────

def to_slug(name: str) -> str:
    s = re.sub(r"[^\w\s-]", "", name.lower().strip())
    return re.sub(r"[\s-]+", "_", s).strip("_")[:100]


def safe_source_name(src: str) -> str:
    """Turn a source string into a safe directory name, preserving slashes as dashes."""
    return re.sub(r"[^\w._-]", "_", src).strip("_") or "UNKNOWN"


# ── Data collection ───────────────────────────────────────────────────────────

def collect(kb_drugs: Path) -> tuple[
    dict[str, dict[str, Path]],   # source → {drug_slug → drug_dir}
    dict[str, list[dict]],         # source → [guideline records]
    dict[str, set[str]],           # drug_slug → {sources}
]:
    """
    Walk every clinpgx_guidelines.json and build lookup structures.
    The drug identity is always the drug_* directory that owns the file
    (not the chemical name inside the JSON, which can differ).
    """
    source_drugs:     dict[str, dict[str, Path]] = defaultdict(dict)
    source_guidelines: dict[str, list[dict]]     = defaultdict(list)
    drug_sources:     dict[str, set[str]]        = defaultdict(set)

    json_files = sorted(jf for root in paths.drug_roots()
                        for jf in root.rglob("clinpgx_guidelines.json"))
    print(f"Found {len(json_files)} clinpgx_guidelines.json files.", flush=True)

    for jf in json_files:
        drug_dir  = jf.parent.parent          # drug_*/sources/ → drug_*/
        drug_slug = drug_dir.name[5:]         # strip "drug_"

        # Read manifest for canonical generic name (for display in index)
        manifest_path = drug_dir / "manifest.yaml"
        generic_name  = drug_slug             # fallback
        if manifest_path.exists():
            m = yaml.safe_load(manifest_path.read_text(encoding="utf-8")) or {}
            generic_name = m.get("generic_name", drug_slug)

        try:
            docs = json.loads(jf.read_text(encoding="utf-8"))
        except Exception as exc:
            print(f"  [WARN] Could not parse {jf}: {exc}")
            continue

        # docs is a list of full guideline JSON objects
        seen_guideline_ids: set[str] = set()
        for doc in docs:
            guideline = doc.get("guideline", {})
            src_raw   = guideline.get("source") or "UNKNOWN"
            src       = safe_source_name(src_raw)
            g_id      = guideline.get("id", "")

            # Register drug → source mapping (one symlink per source/drug pair)
            source_drugs[src][drug_slug] = drug_dir
            drug_sources[drug_slug].add(src)

            # Collect guideline metadata for the index (deduplicate by guideline id)
            if g_id not in seen_guideline_ids:
                seen_guideline_ids.add(g_id)
                genes = [g.get("symbol", "") for g in guideline.get("relatedGenes", [])]
                chems = [c.get("name", "") for c in guideline.get("relatedChemicals", [])]
                source_guidelines[src].append({
                    "id":               g_id,
                    "name":             guideline.get("name", ""),
                    "recommendation":   guideline.get("recommendation", False),
                    "dosingInformation": guideline.get("dosingInformation", False),
                    "relatedGenes":     genes,
                    "relatedChemicals": chems,
                    "drug":             generic_name,
                    "drug_slug":        drug_slug,
                })

    return source_drugs, source_guidelines, drug_sources


# ── View builder ──────────────────────────────────────────────────────────────

def build_views(dry_run: bool) -> None:
    if not KB_DRUGS.exists():
        raise SystemExit(f"Drug directory not found: {KB_DRUGS}")

    source_drugs, source_guidelines, drug_sources = collect(KB_DRUGS)

    sources_sorted = sorted(source_drugs)
    print(f"\nSources found: {', '.join(sources_sorted)}\n")

    if not dry_run:
        KB_PGX_VIEW.mkdir(parents=True, exist_ok=True)

    created = updated = skipped = 0

    for src in sources_sorted:
        drugs_map = source_drugs[src]          # drug_slug → drug_dir
        src_dir   = KB_PGX_VIEW / src

        print(f"  {src}: {len(drugs_map)} drugs", flush=True)

        if not dry_run:
            src_dir.mkdir(parents=True, exist_ok=True)

        for drug_slug, drug_dir in sorted(drugs_map.items()):
            link_path  = src_dir / drug_slug
            rel_target = Path(os.path.relpath(drug_dir, src_dir))

            if dry_run:
                print(f"    {src}/{drug_slug}  →  {rel_target}")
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
                print(f"    [WARN] Real path exists (not symlink): {link_path}")
                skipped += 1
                continue

            link_path.symlink_to(rel_target)
            created += 1

        # Write per-source guideline index
        if not dry_run and src in source_guidelines:
            index = sorted(source_guidelines[src], key=lambda g: g["drug"])
            with open(src_dir / "_guidelines.yaml", "w", encoding="utf-8") as f:
                yaml.dump(index, f, allow_unicode=True, sort_keys=False,
                          default_flow_style=False)

    # Write top-level summary
    if not dry_run:
        summary = {
            "sources": {
                src: {
                    "drug_count":      len(source_drugs[src]),
                    "guideline_count": len(source_guidelines.get(src, [])),
                    "drugs":           sorted(source_drugs[src]),
                }
                for src in sources_sorted
            },
            "drugs_in_multiple_sources": {
                slug: sorted(srcs)
                for slug, srcs in sorted(drug_sources.items())
                if len(srcs) > 1
            },
        }
        with open(KB_PGX_VIEW / "_summary.yaml", "w", encoding="utf-8") as f:
            yaml.dump(summary, f, allow_unicode=True, sort_keys=False,
                      default_flow_style=False)
        print(f"\nSummary: {KB_PGX_VIEW / '_summary.yaml'}")

    tag = " (dry-run)" if dry_run else ""
    print(f"\nSymlinks{tag}: created={created}  updated={updated}  skipped={skipped}")
    print(f"PGx view: {KB_PGX_VIEW}")


# ── Main ──────────────────────────────────────────────────────────────────────

def main() -> None:
    parser = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument("--clean",   action="store_true",
                        help="Remove drugs_view_pgx/ before rebuilding")
    parser.add_argument("--dry-run", action="store_true",
                        help="Print what would be created without touching the disk")
    args = parser.parse_args()

    if args.clean and not args.dry_run:
        if KB_PGX_VIEW.exists():
            print(f"Removing {KB_PGX_VIEW} ...")
            shutil.rmtree(KB_PGX_VIEW)

    build_views(dry_run=args.dry_run)


if __name__ == "__main__":
    main()
