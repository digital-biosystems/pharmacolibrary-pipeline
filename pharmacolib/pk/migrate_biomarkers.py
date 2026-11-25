#!/usr/bin/env python3
"""
pk/migrate_biomarkers.py — remap response.biomarker_id in PD caches to the v2 domain-decade
endpoint vocabulary (data/inputs/pk_ontology/pd_endpoints.csv), using data/inputs/pk_ontology/
biomarker_id_map.yaml.

Only OLD ids B10–B18 move (to disjoint targets B50/B60/B70-72/B80/B90/B120/B140). B1–B9 and B0
are unchanged. Because the source set {B10..B18} and target set are disjoint, the migration is
IDEMPOTENT by content: a file that still contains any of B10–B18 is unmigrated; one that doesn't
is left alone. Safe to run repeatedly and alongside a running pipeline (re-run catches stragglers
a still-running scholarpd writes with the old ids).

Touches _interpretpd.yaml and _interpretpd__xpd.yaml under every drug root; add --benchmarks to
also migrate the benchmark overlays (benchmark/*/kb/drugs/*).

Usage:
  python -m pharmacolib.pk.migrate_biomarkers --dry-run
  python -m pharmacolib.pk.migrate_biomarkers
  python -m pharmacolib.pk.migrate_biomarkers --benchmarks
"""
from __future__ import annotations

import argparse
from pathlib import Path

import yaml

from pharmacolib import paths

MAP_FILE = paths.INPUTS / "pk_ontology" / "biomarker_id_map.yaml"
PD_FILES = ("_interpretpd.yaml", "_interpretpd__xpd.yaml")


def _load_map() -> dict:
    return yaml.safe_load(MAP_FILE.read_text(encoding="utf-8")) or {}


def _remap_file(path: Path, mapping: dict, dry_run: bool) -> int:
    """Remap response.biomarker_id in one PD cache. Returns #records changed."""
    try:
        data = yaml.safe_load(path.read_text(encoding="utf-8")) or {}
    except Exception:
        return 0
    if not isinstance(data, dict):
        return 0
    changed = 0
    for rec in data.values():
        resp = (rec or {}).get("response") if isinstance(rec, dict) else None
        if not isinstance(resp, dict):
            continue
        bid = resp.get("biomarker_id")
        new = mapping.get(bid)
        if new and new != bid:
            resp["biomarker_id"] = new
            changed += 1
    if changed and not dry_run:
        path.write_text(yaml.safe_dump(data, sort_keys=False, allow_unicode=True,
                                       default_flow_style=False), encoding="utf-8")
    return changed


def _drug_dirs(benchmarks: bool) -> list[Path]:
    dirs = list(paths.iter_drug_dirs())
    if benchmarks:
        bench = paths.benchmark_root()
        if bench.is_dir():
            dirs += sorted(bench.glob("*/kb/drugs/drug_*"))
    return dirs


def migrate(dry_run: bool = False, benchmarks: bool = False) -> dict:
    mapping = _load_map()
    if not mapping:
        print(f"[migrate] empty/missing map at {MAP_FILE}"); return {}
    total = 0
    per_drug: dict[str, int] = {}
    for dd in _drug_dirs(benchmarks):
        n = 0
        for fn in PD_FILES:
            p = dd / "papers" / fn
            if p.is_file():
                n += _remap_file(p, mapping, dry_run)
        if n:
            per_drug[dd.name[len("drug_"):]] = n
            total += n
    tag = " (dry-run)" if dry_run else ""
    print(f"[migrate] biomarker_id v1→v2{tag}: {total} record(s) remapped across "
          f"{len(per_drug)} drug(s)")
    for d, n in sorted(per_drug.items()):
        print(f"    {d:22} {n}")
    return {"total": total, "per_drug": per_drug}


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--dry-run", action="store_true")
    ap.add_argument("--benchmarks", action="store_true",
                    help="also migrate benchmark overlays (benchmark/*/kb/drugs/*)")
    args = ap.parse_args()
    migrate(dry_run=args.dry_run, benchmarks=args.benchmarks)


if __name__ == "__main__":
    main()
