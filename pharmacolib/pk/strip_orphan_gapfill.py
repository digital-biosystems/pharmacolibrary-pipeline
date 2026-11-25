#!/usr/bin/env python3
"""
pk/strip_orphan_gapfill.py — remove imported values from records that have none of their own.

Gap-fill completes a paper's model from the review tier; it cannot BE the model. Until the
own-value gate in review_params.consolidate_review_models, a record whose extraction produced
no value at all was filled from whatever the drug's other papers reported, and then published
under its own name: allopurinol Chu_2022 showed V from Aksenov_2018 and ka/tlag from
Ekobena_2025, three papers' numbers on one record's page, with its own CL sitting at value
None after a unit-parse failure. 88 records KB-wide were in that state.

This removes the imported parameters from exactly those records, leaving the record as its
extraction actually left it — usually empty, which is a truthful outcome and routes to review.
Values gap-filled from the record's OWN stem are kept: the review extractor read the same
paper a different way, so they still describe that paper.

    python -m pharmacolib.pk.strip_orphan_gapfill --dry-run
    python -m pharmacolib.pk.strip_orphan_gapfill --drug allopurinol
"""
from __future__ import annotations

import argparse
from pathlib import Path

import yaml

from pharmacolib import paths
from pharmacolib.pk import scholarv2 as v2
from pharmacolib.pk.scholarv2 import _num

FLAG = ("imported values removed: this record carried no value of its own, and a model "
        "assembled entirely from other papers is not this paper's model")


def _load(p: Path) -> dict:
    if not p.is_file():
        return {}
    try:
        return yaml.safe_load(p.read_text(encoding="utf-8")) or {}
    except yaml.YAMLError:
        return {}


def orphan_gapfills(interp: dict) -> dict:
    """{key: [parameter_id, …]} — the imported values to remove, per record."""
    out: dict = {}
    for key, rec in (interp or {}).items():
        if not isinstance(rec, dict):
            continue
        if (rec.get("provenance") or {}).get("source") == "review-secondary":
            continue                       # a review-built record IS the review's, by design
        stem = str(key).split("::", 1)[0]
        # A value is a NUMBER. A covariate map (Q900) is a relationship, not an estimate, and
        # counting it would hide exactly the records this exists to find.
        valued = [p for p in (rec.get("parameters") or [])
                  if isinstance(p, dict) and _num(p.get("value")) is not None
                  and p.get("parameter_id") != "Q900"]
        if not valued:
            continue
        imported = [p for p in valued
                    if p.get("link_method") == "review_gapfill"
                    and p.get("origin_stem") not in (None, stem)]
        kept = [p for p in valued if p not in imported]
        if imported and not kept:          # nothing of its own would remain
            out[key] = [p.get("parameter_id") for p in imported]
    return out


def strip_drug(drug: str, *, dry_run: bool = False) -> dict:
    d = paths.find_drug_dir(drug)
    if d is None:
        return {}
    pdir = d / "papers"
    ip = pdir / v2.INTERPRET_FILE
    interp = _load(ip)
    plan = orphan_gapfills(interp)
    if plan or dry_run:
        pass
    if not plan or dry_run:
        return plan
    for key, codes in plan.items():
        rec = interp[key]
        stem = str(key).split("::", 1)[0]
        rec["parameters"] = [p for p in rec.get("parameters") or []
                             if not (p.get("link_method") == "review_gapfill"
                                     and p.get("origin_stem") not in (None, stem))]
        flags = [f for f in (rec.get("interpretation_flags") or [])
                 if not f.startswith("gap-filled ")]
        flags.append(FLAG + f" (removed {', '.join(str(c) for c in codes)})")
        rec["interpretation_flags"] = flags
    ip.write_text(yaml.safe_dump(interp, allow_unicode=True, sort_keys=True,
                                 default_flow_style=False), encoding="utf-8")
    return plan


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--drug", default=None)
    ap.add_argument("--source", default="all")
    ap.add_argument("--dry-run", action="store_true")
    a = ap.parse_args()

    names = [a.drug] if a.drug else [paths.entity_name(d)
                                     for d in paths.resolve_source_dirs(a.source) if d]
    n_rec = n_drug = 0
    for name in sorted(names):
        try:
            plan = strip_drug(name, dry_run=a.dry_run)
        except Exception as e:
            print(f"[strip-gapfill] {name}: FAILED ({type(e).__name__}: {e})")
            continue
        if not plan:
            continue
        n_drug += 1
        n_rec += len(plan)
        for key, codes in sorted(plan.items()):
            print(f"[strip-gapfill] {name}: {key} — removing {', '.join(str(c) for c in codes)}")
    verb = "would strip" if a.dry_run else "stripped"
    print(f"[strip-gapfill] {verb} imported values from {n_rec} record(s) across {n_drug} drug(s)"
          f"{' — dry run' if a.dry_run else ''}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
