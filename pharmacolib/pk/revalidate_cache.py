"""Revalidate cached popPK verdicts after deterministic validation-rule changes.

No LLM or network calls are made. A normal scholar fast-path also revalidates a single drug;
this set-level command is the explicit cache-only rollout/audit path.

    python -m pharmacolib.pk.revalidate_cache --source all --dry-run
    python -m pharmacolib.pk.revalidate_cache --source dg-C05B
    python -m pharmacolib.pk.revalidate_cache --drug allopurinol
"""
from __future__ import annotations

import argparse
from pathlib import Path

import yaml

from pharmacolib import paths
from pharmacolib.pk import scholarv2


def _load(path: Path) -> dict:
    try:
        value = yaml.safe_load(path.read_text(encoding="utf-8")) or {}
    except (OSError, yaml.YAMLError):
        return {}
    return value if isinstance(value, dict) else {}


def cache_state(drug_dir: Path) -> dict:
    """Count stale rule stamps and screened-paper orphan verdicts without writing."""
    pdir = drug_dir / "papers"
    interpreted = _load(pdir / scholarv2.INTERPRET_FILE)
    validation = _load(pdir / scholarv2.VALIDATE_FILE)
    screened = set(_load(pdir / scholarv2.SCREEN_FILE))
    stale = [key for key, model in interpreted.items()
             if (validation.get(key) or {}).get(scholarv2._RULES_KEY)
             != scholarv2.VALIDATE_RULES_VERSION
             or (validation.get(key) or {}).get(scholarv2._INPUT_KEY)
             != scholarv2._interpret_hash(model)]
    orphans = [key for key in validation
               if key.split("::", 1)[0] in screened and key not in interpreted]
    return {"interpreted": len(interpreted), "stale": len(stale), "orphans": len(orphans),
            "current_version": scholarv2.VALIDATE_RULES_VERSION}


def revalidate(source: str = "all", *, drug: str | None = None,
               dry_run: bool = False) -> list[dict]:
    """Revalidate one drug or set; papers without an interpret cache are skipped."""
    rows = []
    for drug_dir in paths.resolve_source_dirs(source, drug=drug):
        name = paths.entity_name(drug_dir)
        state = cache_state(drug_dir)
        if not state["interpreted"]:
            continue
        if not dry_run:
            scholarv2.revalidate_cached(name)
        rows.append({"drug": name, **state,
                     "action": "would_revalidate" if dry_run else "revalidated"})
    return rows


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--source", default="all", help="drug set or ATC group (default: all)")
    ap.add_argument("--drug", help="one drug; overrides --source")
    ap.add_argument("--dry-run", action="store_true", help="report stale stamps/orphans only")
    args = ap.parse_args()
    rows = revalidate(args.source, drug=args.drug, dry_run=args.dry_run)
    for row in rows:
        print(f"{row['drug']}: {row['action']} {row['interpreted']} record(s); "
              f"{row['stale']} stale stamp(s), {row['orphans']} orphan(s), "
              f"rules v{row['current_version']}")
    print(f"{len(rows)} drug(s) with cached interpretations" +
          (" — dry run" if args.dry_run else ""))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
