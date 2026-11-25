"""Units for a parameter table that prints none — decided by the LLM from the paper's context.

Many NONMEM papers print "Clearance from brexpiprazole to DM-3412 (CLM1)  0.0224" with no unit
anywhere in the table: the model ran in litres and hours and the authors never said so in the
table (brexpiprazole Frederiksen_2023_3, vortioxetine Frederiksen_2021_2, tramadol Healy_2025).
Without a unit there is no SI value, validate's C5 holds the record, and no model is built.

Policy (operator decision, 26 Sep 2026):
  priority 1 — the unit the paper itself states for that parameter or its table: in the text,
               the caption or the footnotes ("… fixed at 5 L/h", "volumes in litres");
  priority 2 — the unit most commonly used for that kind of parameter in population PK,
               consistent with the value's magnitude (CL/Q in L/h, V in L, ka in 1/h, lag in h).
The decision is the LLM's, not a rule's. Code only (a) chooses which text to show it and
(b) refuses an answer whose dimension disagrees with the ontology code (a "L" for a clearance).

Every inferred unit is stamped on the parameter — unit_source 'inferred_text' or
'inferred_convention' plus the model's evidence — and flagged, so a reader and the reviewer can
tell a printed unit from an inferred one.

Priority 0, before the LLM and without it: a RATE CONSTANT whose paper printed the matching
HALF-LIFE with a unit. λ·t½ = ln2 holds exactly, so the rate's time unit is the one that makes
that true — arithmetic, not a convention. cesium_137 Jo_2024 printed λ1 1.90, λ2 0.11 with no
unit beside Tb1 0.36 day, Tb2 6.27 day; the convention answer was 1/h for one tissue and 1/d for
the other (the model asked the same question twice), and 1/h would have emptied every pool 24×
too fast. Stamped 'inferred_half_life'.
"""
from __future__ import annotations

import json
import re

_SYSTEM = (
    "You assign units to population pharmacokinetic parameter estimates whose table printed no "
    "unit. For each numbered parameter decide its unit.\n"
    "Priority 1: a unit the paper itself states for this parameter or for its table — in the "
    "text, the table caption or the footnotes. Quote that evidence and set source='text'.\n"
    "Priority 2: only if the paper states none, the unit most commonly used for that kind of "
    "parameter in population PK, and consistent with the value's magnitude (clearances and "
    "intercompartmental clearances in L/h, volumes in L, first-order rate constants in 1/h, "
    "lag times and half-lives in h). Set source='convention' and say why in evidence.\n"
    "If neither is possible, source='none' and unit ''. Units in plain text such as L, L/h, "
    "mL/min, 1/h, h, L/kg, L/h/kg. Output JSON only.")

_SCHEMA = {
    "type": "object",
    "properties": {"units": {"type": "array", "items": {
        "type": "object",
        "properties": {"n": {"type": "integer"}, "unit": {"type": "string"},
                       "source": {"type": "string", "enum": ["text", "convention", "none"]},
                       "evidence": {"type": "string"}},
        "required": ["n", "unit", "source", "evidence"]}}},
    "required": ["units"],
}

_UNITISH = re.compile(r"\b(?:m?l|litres?|liters?|h|hr|hours?|min|minutes?)\b\s*(?:/|per|-1|⁻¹)|"
                      r"\bl/h\b|\bh-1\b|\bunits?\b", re.I)


def _targets(model: dict) -> list[dict]:
    """Dimensioned structural parameters with a number and no unit at all."""
    from pharmacolib.pk import scholarv2 as v2
    onto = v2._load_ontology()
    dimless = v2._ureg().get_dimensionality("")
    out = []
    for p in model.get("parameters") or []:
        pid = p.get("parameter_id")
        if not pid or pid in (v2.NIL_ID, v2.EQVAR_ID) or "orphan_covariate_effect" in p:
            continue
        if p.get("value_si") is not None:
            continue
        printed = str(p.get("unit_verbatim") or "").strip()
        # a "unit" with no physical dimension is the row's SYMBOL caught in the unit column
        # ('(V2)', '(CLM1)', 'QMET' — brexpiprazole's transcript), i.e. no unit at all
        if printed and v2._unit_pint_dim(printed) is not None:
            continue
        if v2._num(p.get("value")) is None:
            continue
        dim = v2._ontology_pint_dim(pid, onto)
        if dim is None or dim == dimless:
            continue
        out.append(p)
    return out


# rate constant → the half-life of the same phase (λ1/t½α, λ2/t½β, λ3/t½γ, kel/t½z, ka/t½ka)
_PHASE_HALF_LIFE = {"Q67": "Q59", "Q68": "Q60", "Q418": "Q89", "Q47": "Q57", "Q49": "Q95"}
_HALF_LIFE_IDS = {"Q57", "Q59", "Q60", "Q89", "Q95"}
_HALF_LIFE_RATE = {t: r for r, t in _PHASE_HALF_LIFE.items()}
_PER_TIME_S = (("1/s", 1.0), ("1/min", 60.0), ("1/h", 3600.0), ("1/d", 86400.0),
               ("1/wk", 604800.0), ("1/y", 365.25 * 86400.0))
_LN2 = 0.6931471805599453


def units_from_half_lives(model: dict, targets: list[dict]) -> tuple[list[dict], list[str]]:
    """Priority 0: give each unitless rate constant the time unit that makes λ·t½ = ln2 with a
    half-life the paper PRINTED. In place on *model*'s parameters.

    The half-life of the rate's own phase decides when the record has one; otherwise any printed
    half-life may, since a half-life linked as terminal can be the fast phase's. Exactly one time
    unit must fit, within 3 % plus the printed values' rounding (retention.ln2_tolerance) — two
    never can (the closest units differ 7×). Returns (targets still unresolved, flags).
    """
    from pharmacolib.pk import scholarv2 as v2
    from pharmacolib.pk.retention import ln2_tolerance

    def _fits(val, raw, sec, t):
        return (abs(_LN2 / ((val / sec) * v2._num(t["value_si"])) - 1.0)
                <= ln2_tolerance(raw, t.get("value")))

    params = model.get("parameters") or []
    printed = [p for p in params if p.get("parameter_id") in _HALF_LIFE_IDS
               and not str(p.get("unit_source") or "").startswith("inferred")
               and (v2._num(p.get("value_si")) or 0) > 0]
    if not printed:
        return targets, []
    onto = v2._load_ontology()
    rate_ids = {q.get("parameter_id") for q in params if v2._num(q.get("value")) is not None}
    left, flags = [], []
    for p in targets:
        pid = p.get("parameter_id")
        val = v2._num(p.get("value"))
        if pid not in _PHASE_HALF_LIFE or not val or val <= 0:
            left.append(p)
            continue
        own = [t for t in printed if t.get("parameter_id") == _PHASE_HALF_LIFE[pid]]
        # no half-life of its own phase: only an ORPHAN half-life may stand in — one whose own
        # phase has no rate in the record (a fast-phase t½ linked as terminal). A half-life whose
        # own rate is present belongs to that rate, never to this one.
        pool = own or [t for t in printed
                       if _HALF_LIFE_RATE.get(t.get("parameter_id")) not in rate_ids]
        fits = sorted({unit for unit, sec in _PER_TIME_S for t in pool
                       if _fits(val, p.get("value"), sec, t)})
        if len(fits) != 1:
            left.append(p)
            continue
        unit = fits[0]
        t = next(t for t in pool if _fits(val, p.get("value"), dict(_PER_TIME_S)[unit], t))
        pclass = v2._class_from_dim(onto["dim"].get(pid, ""),
                                    p.get("parameter_name") or p.get("name") or "")
        canon, value_si, _ok = v2.canonicalize_unit(p.get("value"), unit, pclass)
        if value_si is None:
            left.append(p)
            continue
        ev = (f"{p.get('label_verbatim')} = {p.get('value')} and "
              f"{t.get('label_verbatim') or t.get('name')} = {t.get('value')} "
              f"{t.get('unit_verbatim') or ''}: λ·t½ = ln2 only in {unit}")
        if str(p.get("unit_verbatim") or "").strip():
            p["unit_printed"] = p["unit_verbatim"]
        p.update(unit_verbatim=unit, unit_canonical=canon, value_si=value_si,
                 unit_dimension=str(v2._unit_pint_dim(unit)), dimension_ok=True,
                 unit_source="inferred_half_life", unit_evidence=ev[:300])
        flags.append(f"implicit units: {p.get('label_verbatim')!r} → {unit} (from the printed "
                     f"half-life: {ev[:140]!r})")
    return left, flags


def _context(paper_text: str, table_ctx: str, targets: list[dict], limit: int = 7000) -> str:
    """What the model reads: the tables' captions/footnotes, then the paragraphs of the paper
    that mention a target's symbol or a unit — the model decides what they mean."""
    syms = set()
    for p in targets:
        for tok in re.findall(r"[A-Za-z][A-Za-z0-9_]{0,8}", str(p.get("label_verbatim") or "")):
            if len(tok) >= 2:
                syms.add(tok.lower())
    paras = [x.strip() for x in re.split(r"\n\s*\n|(?<=\.)\s{2,}", paper_text or "") if x.strip()]
    scored = []
    for i, para in enumerate(paras):
        low = para.lower()
        score = 2 * bool(_UNITISH.search(para)) + sum(1 for s in syms if re.search(
            rf"(?<![a-z0-9]){re.escape(s)}(?![a-z0-9])", low))
        if score:
            scored.append((-score, i, para[:1200]))
    picked, used = [], len(table_ctx or "")
    for _, i, para in sorted(scored):
        if used + len(para) > limit:
            continue
        picked.append((i, para))
        used += len(para)
    body = "\n\n".join(p for _, p in sorted(picked))
    return (f"TABLE CAPTIONS / FOOTNOTES:\n{table_ctx or '(none)'}\n\n"
            f"PAPER TEXT (excerpts):\n{body or '(none)'}")


def infer_missing_units(model: dict, *, paper_text: str, table_ctx: str,
                        make_backend_fn) -> list[str]:
    """Fill units for the record's unitless dimensioned parameters. In place; returns flags.
    A no-op without an LLM backend (the deterministic regression keeps printed units only)."""
    targets = _targets(model)
    if not targets:
        return []
    # priority 0 is arithmetic, so it runs without a backend too (the deterministic regression
    # gets it as well) and the LLM is asked only about what it leaves
    targets, flags0 = units_from_half_lives(model, targets)
    if not targets or make_backend_fn is None:
        return flags0
    from pharmacolib.pk import scholarv2 as v2
    onto = v2._load_ontology()
    lines = []
    for n, p in enumerate(targets, start=1):
        lines.append(f"{n}. {p.get('label_verbatim')!s} = {p.get('value')}  "
                     f"[{p.get('parameter_name') or p.get('name')}: "
                     f"{(onto['id_row'].get(p['parameter_id']) or {}).get('parameter_description', '')[:90]}]")
    user = (f"{_context(paper_text, table_ctx, targets)}\n\nPARAMETERS WITHOUT A UNIT:\n"
            + "\n".join(lines))
    try:
        raw = make_backend_fn().complete_json(_SYSTEM, user, _SCHEMA)
        answers = json.loads(raw[raw.find("{"):raw.rfind("}") + 1]).get("units") or []
    except Exception as e:                       # the record stays as it was: C5 holds it
        return flags0 + [f"implicit units: LLM call failed ({type(e).__name__}: "
                         f"{str(e)[:160]}) — units left missing"]

    flags = list(flags0)
    for a in answers:
        try:
            p = targets[int(a.get("n")) - 1]
        except (TypeError, ValueError, IndexError):
            continue
        unit = str(a.get("unit") or "").strip()
        src = str(a.get("source") or "none")
        if src == "none" or not unit:
            continue
        want = v2._ontology_pint_dim(p["parameter_id"], onto)
        got = v2._unit_pint_dim(unit)
        if got is None or got != want:
            flags.append(f"implicit units: {p.get('label_verbatim')!r} — the LLM proposed "
                         f"{unit!r}, whose dimension does not fit {p['parameter_id']}; left unset")
            continue
        pclass = v2._class_from_dim(onto["dim"].get(p["parameter_id"], ""),
                                    p.get("parameter_name") or p.get("name") or "")
        canon, value_si, _ok = v2.canonicalize_unit(p.get("value"), unit, pclass)
        if str(p.get("unit_verbatim") or "").strip():
            p["unit_printed"] = p["unit_verbatim"]          # what the table cell carried
        p.update(unit_verbatim=unit, unit_canonical=canon, value_si=value_si,
                 unit_dimension=str(got), dimension_ok=True,
                 unit_source=f"inferred_{src}", unit_evidence=str(a.get("evidence") or "")[:300])
        flags.append(f"implicit units: {p.get('label_verbatim')!r} → {unit} "
                     f"(from the {'paper text' if src == 'text' else 'popPK convention'}: "
                     f"{str(a.get('evidence') or '')[:120]!r})")
    return flags
