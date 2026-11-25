#!/usr/bin/env python3
"""
pk/unit_census.py — why stored popPK parameters have no SI value, counted across drugs.

The engineer emits a parameter from its value_si; a numeric parameter without one is, in
practice, absent from every model built from the record (the library default stands in, and
the model is quarantined). The run logs undercount this — each process logs a (code, unit)
pair once — so this reads the records themselves (papers/_interpretv2.yaml) and sorts every
numeric, linked parameter into one bucket:

    ok                 value_si present
    dimensionless      a code the ontology gives no dimension (F, fm, n, exponents) without
                       an SI value — the engineer reads the value itself for these
    no unit            dimensioned code, no unit printed or captured
    unparsed           a unit pint cannot read
    dimension conflict the unit's dimension differs from the code's ('KA (L/h)')
    statistic          '%', 'CV%', 'fold' … as the unit of a clearance/volume/rate/time
    no conversion      dimension matches but nothing converted it (IU, molar units)

    python -m pharmacolib.pk.unit_census --source ddd
    python -m pharmacolib.pk.unit_census --source all --top 15 --json data/runs/unit_census.json
"""
from __future__ import annotations

import argparse
import collections
import json
from pathlib import Path

import yaml

from pharmacolib import paths
from pharmacolib.pk import scholarv2 as v2

BUCKETS = ("ok", "dimensionless", "no unit", "unparsed", "dimension conflict", "statistic",
           "no conversion")
_STRUCTURAL_CLASSES = ("clearance", "volume", "rate", "time")


def classify(p: dict, onto: dict) -> str | None:
    """The bucket of one stored parameter, or None when it is not a numeric linked value."""
    pid = p.get("parameter_id")
    if not pid or pid in (v2.NIL_ID, v2.EQVAR_ID) or v2._num(p.get("value")) is None:
        return None
    if p.get("value_si") is not None:
        return "ok"
    unit = str(p.get("unit_verbatim") or "").strip()
    onto_pdim = v2._ontology_pint_dim(pid, onto)
    if onto_pdim is None or onto_pdim == v2._ureg().get_dimensionality(""):
        return "dimensionless"
    pclass = v2._class_from_dim(onto["dim"].get(pid, ""),
                                onto["id_row"].get(pid, {}).get("parameter_name", ""))
    if (unit and pclass in _STRUCTURAL_CLASSES
            and v2._STAT_UNIT_RE.fullmatch(v2._norm(unit).replace(" ", ""))):
        return "statistic"
    return v2._unit_gap_kind(p.get("value"), unit, None, v2._unit_pint_dim(unit) if unit else None,
                             onto_pdim) or "ok"


def census(dirs) -> dict:
    onto = v2._load_ontology()
    counts: collections.Counter = collections.Counter()
    units: dict[str, collections.Counter] = collections.defaultdict(collections.Counter)
    example: dict = {}
    drugs = 0
    for d in dirs:
        f = d / "papers" / "_interpretv2.yaml"
        if not f.is_file():
            continue
        try:
            data = yaml.safe_load(f.read_text(encoding="utf-8")) or {}
        except Exception:
            continue
        drugs += 1
        for key, rec in data.items():
            if not isinstance(rec, dict):
                continue
            for p in rec.get("parameters") or []:
                if not isinstance(p, dict):
                    continue
                b = classify(p, onto)
                if b is None:
                    continue
                counts[b] += 1
                if b != "ok":
                    k = f"{p.get('parameter_id')} {str(p.get('unit_verbatim') or '')[:24]!r}"
                    units[b][k] += 1
                    example.setdefault((b, k), f"{d.name}/{key}: {p.get('label_verbatim')!r}")
    return {"drugs": drugs, "counts": {b: counts.get(b, 0) for b in BUCKETS},
            "top": {b: [(k, n, example[(b, k)]) for k, n in units[b].most_common(50)]
                    for b in BUCKETS if b != "ok"}}


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--source", default="all")
    ap.add_argument("--drug")
    ap.add_argument("--top", type=int, default=10, help="examples per bucket (default 10)")
    ap.add_argument("--json", metavar="PATH", help="also write the full census as JSON")
    args = ap.parse_args()
    dirs = ([paths.find_drug_dir(args.drug)] if args.drug
            else paths.resolve_source_dirs(args.source))
    res = census([d for d in dirs if d is not None])
    total = sum(res["counts"].values())
    print(f"[unit_census] {res['drugs']} drug(s), {total} numeric linked parameter(s)")
    for b in BUCKETS:
        n = res["counts"][b]
        print(f"  {b:<19} {n:>7}  {100 * n / max(1, total):5.1f} %")
    for b in BUCKETS[1:]:
        if not res["top"].get(b):
            continue
        print(f"\n== {b}")
        for k, n, ex in res["top"][b][:args.top]:
            print(f"  {n:>5}  {k:<34} {ex[:90]}")
    if args.json:
        Path(args.json).write_text(json.dumps(res, indent=1, ensure_ascii=False), encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
