#!/usr/bin/env python3
"""
pk/make_ground_truth.py — scaffold a GROUND-TRUTH template that mirrors the benchmark
per-drug/per-model output structure, so benchmark runs can be scored against a curated
reference.

A benchmark run writes:
    benchmark/{backend}__{model}/drug_{drug}/pk/{stem}_pk.yaml   (extracted PK records)
This tool builds the SAME structure under a ground-truth tag:
    benchmark/ground_truth/drug_{drug}/pk/{stem}_pk.yaml         (hand-curated truth)
one file per population_pk paper of each drug, which you fill with the CORRECT PK
parameters. A later comparison (e.g. pk.compare / a notebook) diffs each model's
{stem}_pk.yaml against the ground-truth {stem}_pk.yaml with the same path.

By default each file is a BLANK template (schema keys, null values). --seed-from {tag}
pre-fills from an existing benchmark run (e.g. ollama__qwen3_6_27b_q8_0) so you correct a
real extraction instead of typing from scratch. Existing ground-truth files are NEVER
overwritten (your curation is preserved) unless --force.

Usage:
  python -m pharmacolib.evaluation.make_ground_truth --source dbs
  python -m pharmacolib.evaluation.make_ground_truth --drug paracetamol \
      --seed-from ollama__qwen3_6_27b_q8_0
  python -m pharmacolib.evaluation.make_ground_truth --source dbs --out benchmark --tag ground_truth
"""

from __future__ import annotations

import argparse
from datetime import datetime, timezone
from pathlib import Path

import yaml

from pharmacolib import paths
from pharmacolib.pk.agent import slugify
from pharmacolib.pk.scholar_agent import _population_pk_stems

# Clean PK-record fields kept in a ground-truth file (run-specific metadata such as
# _judge / _completeness / llm_id / _consensus is dropped — truth has no model score).
_ROUTE_KEYS = ["administering_route", "bioavailability", "ka", "ka_unit", "Tlag",
               "Tlag_unit", "dose", "dose_unit", "dose_duration", "notes"]
_RECORD_KEYS = ["drug", "pk_description", "number_of_compartments",
                "volume_of_distribution", "volume_of_distribution_unit",
                "clearance", "clearance_unit",
                "peripheral_vd", "peripheral_vd_unit",
                "central_peripheral_clearance", "central_peripheral_clearance_unit",
                "routes", "notes", "_source_paper"]


def _blank_template(drug: str, stem: str) -> list[dict]:
    """One blank record with the full schema (null values) for manual entry."""
    return [{
        "drug": drug,
        "pk_description": "",            # population, e.g. "healthy adults"
        "number_of_compartments": None,
        "volume_of_distribution": None, "volume_of_distribution_unit": "L",
        "clearance": None, "clearance_unit": "L/h",
        "peripheral_vd": [], "peripheral_vd_unit": [],
        "central_peripheral_clearance": [], "central_peripheral_clearance_unit": [],
        # administering_route left null too: a fully-blank template must specify NOTHING so
        # the comparison skips it until a human fills real values (unit strings are hints).
        "routes": [{
            "administering_route": None, "bioavailability": None,
            "ka": None, "ka_unit": "1/h", "Tlag": None, "Tlag_unit": "min",
            "dose": None, "dose_unit": "mg", "dose_duration": None, "notes": "",
        }],
        "notes": "",
        "_source_paper": stem,
        "_ground_truth": True,
    }]


def _strip_to_truth(rec: dict, drug: str, stem: str) -> dict:
    """Reduce a run's extracted record to a clean, editable ground-truth record: keep the
    PK schema fields, drop model/judge metadata, mark _ground_truth."""
    out = {k: rec.get(k) for k in _RECORD_KEYS if k in rec}
    out.setdefault("drug", drug)
    out["_source_paper"] = stem
    routes = out.get("routes") or []
    out["routes"] = [{k: r.get(k) for k in _ROUTE_KEYS if k in r}
                     for r in routes if isinstance(r, dict)] or _blank_template(drug, stem)[0]["routes"]
    out["_ground_truth"] = True
    return out


def _seed_records(seed_dir: Path, stem: str, drug: str) -> list[dict] | None:
    """Stripped records from a seed benchmark run's {stem}_pk.yaml, or None."""
    f = seed_dir / f"{stem}_pk.yaml"
    if not f.is_file():
        return None
    try:
        recs = yaml.safe_load(f.read_text(encoding="utf-8")) or []
    except yaml.YAMLError:
        return None
    if not isinstance(recs, list):
        return None
    return [_strip_to_truth(r, drug, stem) for r in recs if isinstance(r, dict)]


def make_ground_truth(source: str = "dbs", drug: str | None = None, *,
                      out_root: str = str(paths.benchmark_root()), tag: str = "ground_truth",
                      seed_from: str | None = None, force: bool = False) -> dict:
    """Scaffold ground-truth templates mirroring the benchmark layout. Returns a summary."""
    if drug:
        dirs = [paths.find_drug_dir(slugify(drug))]
    else:
        dirs = paths.resolve_source_dirs(source)

    gt_root = Path(out_root) / tag
    stats = {"drugs": 0, "files_created": 0, "files_kept": 0, "seeded": 0, "blank": 0}
    seed_root = Path(out_root) / seed_from if seed_from else None

    for dd in dirs:
        name = dd.name[5:]                       # strip 'drug_'
        stems = sorted(_population_pk_stems(name))
        if not stems:
            continue
        stats["drugs"] += 1
        pk_dir = gt_root / dd.name / "pk"
        pk_dir.mkdir(parents=True, exist_ok=True)
        seed_dir = (seed_root / dd.name / "pk") if seed_root else None

        for stem in stems:
            dst = pk_dir / f"{stem}_pk.yaml"
            if dst.exists() and not force:       # never clobber curated truth
                stats["files_kept"] += 1
                continue
            recs = _seed_records(seed_dir, stem, name) if seed_dir else None
            if recs:
                stats["seeded"] += 1
            else:
                recs = _blank_template(name, stem)
                stats["blank"] += 1
            dst.write_text(yaml.safe_dump(recs, sort_keys=False, allow_unicode=True),
                           encoding="utf-8")
            stats["files_created"] += 1

    # top-level README so the directory documents itself
    gt_root.mkdir(parents=True, exist_ok=True)
    (gt_root / "README.md").write_text(
        "# Ground truth\n\n"
        "Hand-curated reference PK records mirroring the benchmark layout "
        "(`{tag}/drug_{{drug}}/pk/{{stem}}_pk.yaml`). Fill each file with the CORRECT "
        "parameters for that paper; benchmark runs are scored by diffing their "
        "`{{stem}}_pk.yaml` against the same-named file here.\n\n"
        f"Generated {datetime.now(timezone.utc).isoformat()} "
        f"(source={'drug:'+drug if drug else source}"
        f"{', seeded from '+seed_from if seed_from else ', blank templates'}). "
        "Re-running this scaffold never overwrites existing files (use --force to reset).\n"
        .replace("{tag}", tag), encoding="utf-8")

    print(f"[ground_truth] {stats['drugs']} drug(s): {stats['files_created']} file(s) "
          f"created ({stats['seeded']} seeded, {stats['blank']} blank), "
          f"{stats['files_kept']} kept → {gt_root}")
    return stats


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    g = ap.add_mutually_exclusive_group()
    g.add_argument("--source", choices=["all", "dbs", "dph", "ddd", "dse", "pgx", "atc", "combinations"],
                   default="dbs", help="Drug set to scaffold (default: dbs)")
    g.add_argument("--drug", metavar="NAME", help="Scaffold only this drug")
    ap.add_argument("--out", default=str(paths.benchmark_root()), help="Output root (default: the benchmark root)")
    ap.add_argument("--tag", default="ground_truth",
                    help="Ground-truth tag dir under --out (default: ground_truth)")
    ap.add_argument("--seed-from", metavar="TAG",
                    help="Pre-fill from an existing benchmark tag's records "
                         "(e.g. ollama__qwen3_6_27b_q8_0) instead of blank templates")
    ap.add_argument("--force", action="store_true",
                    help="Overwrite existing ground-truth files (default: keep them)")
    args = ap.parse_args()
    make_ground_truth(source=args.source, drug=args.drug, out_root=args.out, tag=args.tag,
                      seed_from=args.seed_from, force=args.force)


if __name__ == "__main__":
    main()
