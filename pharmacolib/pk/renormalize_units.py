#!/usr/bin/env python3
"""
pk/renormalize_units.py — recompute value_si for stored parameters whose unit now converts.

A parameter that reached interpret with a unit the converter did not know keeps its reported
value and its verbatim unit, but its value_si stays empty — and value_si is what the engineer
emits from. So the parameter is, in practice, absent from every model built afterwards.

Fixing the unit code does not repair those records: they were written before the fix. Re-running
interpret would, but it costs an LLM call per paper and re-rolls every other decision in that
stage, so a unit fix would arrive mixed with unrelated drift (the same argument
relink_ontology.py makes for ontology edits).

This recomputes value_si IN PLACE from the value and unit already on the record, using the
current conversion code. The reported value is never changed. Since 2026-11-03 it also applies
the interpret rules that need no LLM, each stamped in interpretation_flags ("re-normalised: …"):

  - a unit printed in the label ('Ka (1/h)', 'Qe ml/min/m2', 'F (%)') when the row had none
    (unit_source: label), or when the row kept only a fragment of it of another dimension
    ('V1 (mg/kg)/(μg/mL)' stored as 'μg/mL');
  - a parameter symbol stored as the unit ('TV (Tlag)' → 'Tlag') dropped;
  - a half-life linked to a rate or another phase ('t 1/2 beta' → kel) relinked to its
    half-life code (half_life_rule), unless that code is already taken in the record;
  - a variability / residual-error label linked as a structural parameter ('ERR ADD' → CL)
    moved to the record's iiv / residual_error list;
  - a statistic printed as the unit of a clearance/volume/rate/time row ('%', 'CV%', 'fold')
    dropped — the number is not the estimate;
  - dimension_ok re-checked against the current ontology (λ1/λ2 and Vmax were corrected);
  - fractions (value, % / 100) and any pint-readable unit whose dimension matches the code's.

A parameter whose unit still does not convert is left alone and counted. Follow it with
`revalidate_cache` (the validate rules version moved to 8), the engineer and the reviewer.

    python -m pharmacolib.pk.renormalize_units --drug allopurinol
    python -m pharmacolib.pk.renormalize_units --source all --dry-run
"""
from __future__ import annotations

import argparse

import yaml

from pharmacolib import paths
from pharmacolib.pk import scholarv2 as v2
from pharmacolib.pk.scholarv2 import canonicalize_unit

_ONTO = None


def _pclass(param: dict) -> str | None:
    """The parameter's unit class, derived exactly as interpret derives it: the ontology's
    `units` template for its Q-code, falling back to the parameter name."""
    global _ONTO
    if _ONTO is None:
        _ONTO = v2._load_ontology()
    pid = param.get("parameter_id") or ""
    name = param.get("parameter_name") or param.get("name") or ""
    try:
        return v2._class_from_dim((_ONTO.get("dim") or {}).get(pid, ""), name)
    except Exception:
        return None


_STRUCTURAL_CLASSES = ("clearance", "volume", "rate", "time")


def _relink(p: dict, pid: str, method: str) -> None:
    row = _ONTO["id_row"].get(pid, {})
    old_name = p.get("parameter_name")
    p["parameter_id"] = pid
    p["parameter_name"] = row.get("parameter_name", "")
    p["category_id"] = row.get("category_id", p.get("category_id"))
    if not p.get("name") or p.get("name") == old_name:
        p["name"] = p["parameter_name"]
    p["link_method"] = method


def _repair_param(p: dict, rec: dict, taken: set, flags: list, st: dict) -> bool:
    """Bring one stored parameter up to the current interpret rules. Returns False when the
    parameter must leave the structural list (a random effect or a statistic row)."""
    pid = p.get("parameter_id") or ""
    if pid in ("", v2.NIL_ID, v2.EQVAR_ID):
        return True
    label = str(p.get("label_verbatim") or "")
    name = p.get("parameter_name") or p.get("name") or pid

    # a variability / residual-error label is never a structural parameter
    rk = v2._random_effect_kind(v2._norm(label))
    if rk and pid not in v2._RANDOM_EFFECT_IDS:
        rec.setdefault(rk, []).append({"target": None, "value": p.get("value"),
                                       "rse_percent": p.get("rse_percent"),
                                       "compound": p.get("compound"), "label_verbatim": label,
                                       "source": p.get("source")})
        flags.append(f"re-normalised: {label!r} was linked to {pid} ({name}) — a {rk} "
                     f"label, moved to {rk}")
        st["moved_random_effect"] += 1
        return False

    changed_unit = changed_link = False
    # a unit printed in the label itself ('Ka (1/h)', 'Qe ml/min/m2', 'F (%)')
    unit = str(p.get("unit_verbatim") or "").strip()
    # a parameter symbol stored as the unit ('TV (Tlag)' → unit 'Tlag')
    if unit and v2._is_parameter_symbol(unit):
        flags.append(f"re-normalised: unit {unit!r} of {name} is a parameter symbol — dropped")
        p["unit_verbatim"] = unit = ""
        p.pop("unit_canonical", None)
        p["unit_dimension"], p["dimension_ok"] = "", None
        st["symbol_unit"] += 1
        changed_unit = True
    own = (v2._unit_from_label(label)
           if not v2._BARE_SYMBOL_RE.match(label.strip()) else "")
    # the row kept a fragment of the label's fuller unit ('(mg/kg)/(μg/mL)' → 'μg/mL')
    if unit and own and v2._truncated_unit(unit, own, v2._ontology_pint_dim(pid, _ONTO)):
        flags.append(f"re-normalised: unit {unit!r} of {name} is part of the label's {own!r}"
                     f" — the label's unit used")
        unit = ""
        st["truncated_unit"] += 1
    if not unit and not v2._BARE_SYMBOL_RE.match(label.strip()):
        if own:
            p["unit_verbatim"] = unit = own
            p["unit_source"] = "label"
            norm_fn = v2._unit_normaliser()
            uclean = v2._prenormalize_unit(own)
            if norm_fn and uclean:
                p["unit_canonical"] = norm_fn(uclean)
            flags.append(f"re-normalised: unit {own!r} read from the label of {name}")
            st["label_unit"] += 1
            changed_unit = True

    # a half-life is a time, not the rate constant it describes ('t 1/2 beta' was kel)
    hl = v2._half_life_code(v2._norm(v2._norm_label_token(label)))
    if hl and hl != pid:
        udim = v2._unit_pint_dim(unit) if unit else None
        if (udim is None or udim == v2._ureg().get_dimensionality("[time]")):
            key = (str(p.get("compound") or ""), hl)
            if key in taken:
                st["relink_conflict"] += 1
            else:
                flags.append(f"re-normalised: {label!r} relinked {pid} → {hl} — a half-life "
                             f"(half_life_rule)")
                taken.discard((str(p.get("compound") or ""), pid))
                taken.add(key)
                _relink(p, hl, "half_life_rule")
                pid, name = hl, p["parameter_name"]
                st["relinked"] += 1
                changed_link = True

    pclass = _pclass(p)
    # a statistic in place of the unit of a clearance/volume/rate/time row
    if (unit and pclass in _STRUCTURAL_CLASSES
            and v2._STAT_UNIT_RE.fullmatch(v2._norm(unit).replace(" ", ""))):
        flags.append(f"re-normalised: dropped {label!r} → {pid}: unit {unit!r} is a statistic, "
                     f"not a {pclass}")
        st["dropped_statistic"] += 1
        return False

    # dimension against the CURRENT ontology (λ1/λ2 and Vmax had wrong dimensions there)
    onto_pdim = v2._ontology_pint_dim(pid, _ONTO)
    if unit:
        udim = v2._unit_pint_dim(unit)
        p["unit_dimension"] = str(udim) if udim is not None else (p.get("unit_dimension") or "")
        dok = (udim == onto_pdim) if (udim is not None and onto_pdim is not None) else None
        if dok != p.get("dimension_ok"):
            p["dimension_ok"] = dok
            st["dimension_rechecked"] += 1
    if p.get("dimension_ok") is False:
        if p.get("value_si") is not None and (changed_link or changed_unit):
            p["value_si"] = None
        return True

    if p.get("value") is None or (p.get("value_si") is not None
                                  and not (changed_unit or changed_link)):
        return True
    st["checked"] += 1
    if not pclass:
        st["still_failing"] += 1
        return True
    try:
        canon, si, ok = canonicalize_unit(p.get("value"), unit, pclass, pid=pid)
    except Exception:
        st["still_failing"] += 1
        return True
    if si is None or not ok:
        st["still_failing"] += 1
        return True
    p["value_si"] = si
    if canon and pclass in _STRUCTURAL_CLASSES:
        p["unit_canonical"] = canon
    # Say so on the record: a value_si that appeared without the paper being re-read
    # should be traceable to this pass, not look like a fresh extraction.
    flags.append(f"unit re-normalised: {name} {unit!r} now converts (value unchanged)")
    st["recovered"] += 1
    return True


def renormalize_file(path, *, dry_run: bool = False) -> dict:
    """Repair every record of one _interpretv2.yaml in place (see the module docstring)."""
    global _ONTO
    if _ONTO is None:
        _ONTO = v2._load_ontology()
    st = {"checked": 0, "recovered": 0, "still_failing": 0, "label_unit": 0, "relinked": 0,
          "relink_conflict": 0, "dropped_statistic": 0, "moved_random_effect": 0,
          "dimension_rechecked": 0, "symbol_unit": 0, "truncated_unit": 0}
    try:
        data = yaml.safe_load(path.read_text(encoding="utf-8")) or {}
    except Exception:
        return st
    before = sum(v for k, v in st.items())
    for uid, rec in data.items():
        if not isinstance(rec, dict) or not isinstance(rec.get("parameters"), list):
            continue
        flags = rec.setdefault("interpretation_flags", [])
        taken = {(str(p.get("compound") or ""), p.get("parameter_id"))
                 for p in rec["parameters"] if isinstance(p, dict)}
        rec["parameters"] = [p for p in rec["parameters"]
                             if not isinstance(p, dict) or _repair_param(p, rec, taken, flags, st)]
    changed = any(st[k] for k in ("recovered", "label_unit", "relinked", "dropped_statistic",
                                  "moved_random_effect", "dimension_rechecked",
                                  "symbol_unit", "truncated_unit"))
    if changed and not dry_run:
        path.write_text(yaml.safe_dump(data, allow_unicode=True, sort_keys=True,
                                       default_flow_style=False), encoding="utf-8")
    return st


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--source", default="all")
    ap.add_argument("--drug")
    ap.add_argument("--dry-run", action="store_true")
    args = ap.parse_args()

    dirs = ([paths.find_drug_dir(args.drug)] if args.drug
            else paths.resolve_source_dirs(args.source))
    tot: dict = {}
    touched = 0
    for d in [x for x in dirs if x is not None]:
        f = d / "papers" / "_interpretv2.yaml"
        if not f.is_file():
            continue
        st = renormalize_file(f, dry_run=args.dry_run)
        moved = {k: v for k, v in st.items() if v and k not in ("checked", "still_failing")}
        if moved:
            touched += 1
            print(f"  {paths.entity_name(d)}: " + " ".join(f"{k}={v}" for k, v in moved.items()),
                  flush=True)
        for k, v in st.items():
            tot[k] = tot.get(k, 0) + v
    verb = "would change" if args.dry_run else "changed"
    print(f"[renormalize] {verb} {touched} drug(s): "
          + " ".join(f"{k}={v}" for k, v in tot.items()))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
