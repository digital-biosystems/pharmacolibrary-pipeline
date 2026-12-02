#!/usr/bin/env python3
"""
pk/engineer_agent.py — turn extracted population-PK parameters into simulatable
models for one drug.

Input contract: the engineer consumes the scholar agent's interpret() records
(papers/_interpretv2.yaml) that validate() left at status `extracted` with
`route_to: engineer_replication`. Those records already carry canonical SI values
(value_si) and STRUCTURED covariate_effects, so the engineer never re-parses units
and never default-away a covariate — it emits the covariate model into the source.

  1. check_pk_params()           — read interpret() records, gate on validate()
                                    (extracted / engineer_replication only), one
                                    record per (source_paper, population).
  2. process_model_simulation_pk() — for each record:
       - render_model_body(): Modelica model with the structured covariate model
         (F2), 2C/3C k12=k21=Q, Vdp=Vp (F3), apparent invariant (F4), ModelCard (F5),
         template dispatch 1C/2C/3C · parent-metabolite · general-linear · nonlinear
         stub (I1/I2), result var read from the template (I4);
       - simulate_in_modelica() (OpenModelica via OMPython);
       - convert_to_websimulator() (I5: per-model param JSON + shared runtime).
     SBML/MATLAB emitters (I3), derived metrics (I6), deviation report (I7) are
     present as structured functions; SBML/MATLAB document build is scaffolded.
  3. pk.bundle — package each emitted format (model source + run script + a
     generated README) as a zip under the record's directory in docs/, which is
     where the record page's Models tab looks for it. --no-bundle skips it.

Usage:
  python -m pharmacolib.pk.engineer_agent tolvaptan
  python -m pharmacolib.pk.engineer_agent tolvaptan --force

Or from Python / a notebook:
  from pharmacolib.pk.engineer_agent import engineer_agent_create
  engineer_agent_create("tolvaptan")
"""

from __future__ import annotations

import argparse
import math
import os
import re
import sys
from dataclasses import dataclass, field, replace
from pathlib import Path

import yaml

from pharmacolib import paths
from pharmacolib.pk.agent import GROBID_DEFAULT_URL, record_quality, slugify
from pharmacolib.pk import doses, fm_scheme, molar_mass, retention
# The model identifier is shared with docs/build.py and pk/bundle.py — one definition, in
# pk/model_id.py, because a page finds the engineer's artifacts by matching this string.
from pharmacolib.pk.model_id import (      # noqa: F401  (re-exported for callers)
    camel, pk_model_id, population_slug as _slug, stem_author_year as _stem_author_year,
)

REPO_ROOT = paths.REPO_ROOT

EQVAR_ID = "Q900"          # generic equation-variable rows (scholarv2). Covariate scaling is now


def _eqvar_effects(params: list, pid: str) -> list:
    """Covariate-effect dicts (form/theta/covariate/center/reference_category) for structural
    parameter *pid*, reconstructed from the equation-variable (Q900) rows that reference it via
    appears_in and carry a structured `form`. Replaces the deprecated per-parameter
    covariate_effects list (kept local to avoid a circular import with scholarv2)."""
    out = []
    for r in params or []:
        if r.get("parameter_id") != EQVAR_ID or not r.get("form"):
            continue
        if pid not in (r.get("appears_in") or []):
            continue
        out.append({"form": r.get("form"), "theta": r.get("value"),
                    "covariate": r.get("covariate"), "center": r.get("center"),
                    "reference_category": r.get("reference_category", "")})
    return out

# ── Unit conversion tables (SI) ───────────────────────────────────────────────
# Kept because scholarv2's interpret()/canonicalize_unit imports _CL_FACTORS /
# _compute_cl_si / _convert / _unit_key from here to compute value_si upstream. The
# engineer itself no longer converts units — it reads value_si from the record (F1).

# clearance unit → m³·s⁻¹  (w = body weight kg, for per-kg units)
_CL_FACTORS = {
    "l/h":   lambda cl, w: cl * 1e-3 / 3600,
    "l/hr":  lambda cl, w: cl * 1e-3 / 3600,
    "l/hour": lambda cl, w: cl * 1e-3 / 3600,
    "l/day": lambda cl, w: cl * 1e-3 / 86400,
    "l/d":   lambda cl, w: cl * 1e-3 / 86400,
    "l/min": lambda cl, w: cl * 1e-3 / 60,
    "ml/min": lambda cl, w: cl * 1e-6 / 60,
    "ml/h":  lambda cl, w: cl * 1e-6 / 3600,
    "ml/hr": lambda cl, w: cl * 1e-6 / 3600,
    "ml/min/kg": lambda cl, w: cl * 1e-6 / 60 * w,
    "ml/kg/min": lambda cl, w: cl * 1e-6 / 60 * w,
    "l/h/kg":  lambda cl, w: cl * 1e-3 / 3600 * w,
    "l/kg/h":  lambda cl, w: cl * 1e-3 / 3600 * w,
    "l/hr/kg": lambda cl, w: cl * 1e-3 / 3600 * w,
    "l/h/70kg": lambda cl, w: cl * 1e-3 / 3600 * w / 70,
    "l/min/kg": lambda cl, w: cl * 1e-3 / 60 * w,
    "l/kg/min": lambda cl, w: cl * 1e-3 / 60 * w,
}
# volume unit → m³
_VOL_FACTORS = {"l": 1e-3, "liter": 1e-3, "ml": 1e-6, "dl": 1e-4,
                "l/kg": 1e-3, "ml/kg": 1e-6}   # per-kg multiplied by weight below
_VOL_PER_KG = {"l/kg", "ml/kg"}
# rate-constant unit → 1/s
_RATE_FACTORS = {"1/h": 1 / 3600, "1/hr": 1 / 3600, "1/min": 1 / 60,
                 "1/day": 1 / 86400, "1/d": 1 / 86400, "1/s": 1.0, "1/week": 1 / 604800}
# time unit → s
_TIME_FACTORS = {"s": 1.0, "sec": 1.0, "min": 60.0, "h": 3600.0,
                 "hr": 3600.0, "hour": 3600.0, "day": 86400.0, "d": 86400.0,
                 "week": 604800.0, "wk": 604800.0}
# mass unit → kg
_MASS_FACTORS = {"kg": 1.0, "g": 1e-3, "mg": 1e-6, "µg": 1e-9, "ug": 1e-9, "mcg": 1e-9}

_ENTERAL_ROUTES = {"oral", "po", "peroral", "sublingual", "buccal", "oromucosal",
                   "rectal", "enteral", "feeding-tube", "gastrostomy", "jejunal"}

# Defaults for parameters missing from the source record. Kept in sync with the MATLAB/
# SBML emitter (export.matlab.pk_params_from_record) so all three formats simulate the
# same numbers. Clinical units here; converted to SI at use (Modelica base classes are SI).
_DEFAULT_F_ORAL       = 0.9      # oral bioavailability (parenteral assumes F = 1)
_DEFAULT_KA_PER_H     = 0.5      # first-order absorption rate [1/h]
_DEFAULT_TLAG_S       = 0.0      # absorption lag [s]
_DEFAULT_DOSE_MG_ORAL = 100.0    # dose [mg]
_DEFAULT_DOSE_MG_IV   = 10.0


# SI factors for a generic unit decomposition (handles per-time / per-body-mass forms the
# static tables don't enumerate — e.g. 'cm3/day', 'ml/70kg', 'ml/h/g', '(l/kg/h)').
_VOL_SI  = {"l": 1e-3, "dl": 1e-4, "cl": 1e-5, "ml": 1e-6, "ul": 1e-9, "nl": 1e-12}
_TIME_SI = {"s": 1.0, "min": 60.0, "h": 3600.0, "day": 86400.0, "week": 604800.0}   # hr/hour→h, d→day (normalised)
_MASS_SI = {"kg": 1.0, "g": 1e-3, "mg": 1e-6}


def _unit_key(unit) -> str:
    """Normalise a unit string to a canonical lookup key.

    Beyond the old 'first token, lowercased': strips a wrapping paren ('(ml/h)'→'ml/h'),
    removes internal spaces ('ml / h'→'ml/h'), maps cm³→mL (cm3=ml — a form absent from the
    static tables, e.g. 'cm3/day'), µ→u, superscripts ³/²→3/2, and folds time-word spellings
    (hr/hour→h, d→day). This alone lets many previously-'not recognised' units hit the tables;
    the rest are caught by the generic _decompose() fallback."""
    if not isinstance(unit, str):
        return ""
    u = unit.strip().split(" ", 1)[0] if " " in unit.strip() else unit.strip()
    u = u.strip().strip("()").strip().lower().replace(" ", "")
    u = u.replace("³", "3").replace("²", "2")
    u = u.replace("µ", "u").replace("μ", "u")
    u = re.sub(r"\bcm3\b", "ml", u)                 # cm³ = mL
    u = u.replace("cm3", "ml")
    u = u.replace("litres", "l").replace("liters", "l").replace("litre", "l").replace("liter", "l")
    u = re.sub(r"\bhours?\b|\bhrs?\b", "h", u)       # hour/hours/hr/hrs → h
    u = re.sub(r"/hours?\b|/hrs?\b", "/h", u)
    u = re.sub(r"/d\b", "/day", u)                  # /d → /day
    # plural / spelled-out time words: 'minutes' 'days' 'weeks' 'seconds' ('min' already ok)
    u = re.sub(r"^(?:minutes?|mins)$", "min", u)
    u = re.sub(r"^(?:seconds?|secs)$", "s", u)
    u = re.sub(r"^days$", "day", u)
    u = re.sub(r"^(?:weeks?|wks)$", "week", u)
    u = re.sub(r"/(?:weeks?|wks?)\b", "/week", u)
    u = re.sub(r"/mins?\b", "/min", u)
    return u


def _decompose(key: str, val: float, weight: float, *, require_time: bool) -> float | None:
    """Generic SI conversion for a '{volume}[/{time}][/{mass}]...' unit the static tables miss.

    Splits on '/': the head must be a volume (l/ml/dl/…); each denominator is a time (→divide)
    or a body-mass, optionally with a leading amount ('kg','g','70kg','250g') → the value is
    per that mass, so scale to the whole body by ×weight/(n·massfactor). Any other denominator
    (e.g. '3310cells', a mangled 'mgperday') is unsupported → returns None (caller then defaults).
    *require_time* (clearance) rejects a form with no time component."""
    parts = [p for p in key.split("/") if p]
    if not parts or parts[0] not in _VOL_SI:
        return None
    si = val * _VOL_SI[parts[0]]
    saw_time = False
    for p in parts[1:]:
        if p in _TIME_SI:
            si /= _TIME_SI[p]
            saw_time = True
            continue
        m = re.match(r"^(\d+(?:\.\d+)?)?(kg|g|mg)$", p)
        if m:
            n = float(m.group(1)) if m.group(1) else 1.0
            si *= weight / (n * _MASS_SI[m.group(2)])
            continue
        return None                                 # unsupported denominator
    if require_time and not saw_time:
        return None
    return si


def _cl_recognised(unit) -> bool:
    key = _unit_key(unit)
    return key in _CL_FACTORS or _decompose(key, 1.0, 70.0, require_time=True) is not None


def _vol_recognised(unit) -> bool:
    key = _unit_key(unit)
    return key in _VOL_FACTORS or _decompose(key, 1.0, 70.0, require_time=False) is not None


# De-noise the run log (#6): the same unrecognised (label, unit) recurs across every paper,
# drug and requery iteration — 693 identical lines in one dbs run. Warn ONCE per distinct
# (label, unit) pair. An empty unit is the 'no unit captured' case, not an 'unrecognised unit'
# one, and is reported separately (once) so it is not confused with a genuinely bad unit token.
_WARNED_UNITS: set = set()


def _warn_unit_once(label: str, unit) -> None:
    if _is_non_unit(unit):
        return                     # a cohort size or count, not a unit: nothing to report
    key = (label, unit)
    if key in _WARNED_UNITS:
        return
    _WARNED_UNITS.add(key)
    if not str(unit or "").strip():
        print(f"[engineer_agent]   {label or 'value'}: no unit captured — defaulting "
              f"{label or 'value'} (source row had no parseable unit)")
    else:
        print(f"[engineer_agent]   {label or 'value'} unit {unit!r} not recognised — "
              f"defaulting {label or 'value'}")


# A non-unit token (cohort size 'n=1000', bare count, '%') that leaked into the unit field:
# it is not an unrecognised unit, it is not a unit at all, so skip conversion silently.
_NON_UNIT_RE = re.compile(
    r"^\s*(?:[nN]\s*[=:]\s*[\d,\s]+|\d[\d,\s]*|%|subjects?|patients?|participants?|cases?)\s*$"
)


def _is_non_unit(unit) -> bool:
    return bool(_NON_UNIT_RE.match(str(unit or "").strip()))


def _compute_cl_si(clearance, unit, weight: float = 70.0, *, warn: bool = True) -> float | None:
    """Clearance in *unit* → m³·s⁻¹. Returns None when the value is a covariate equation
    (string) or the unit is unknown (caller then treats the parameter as missing → base-
    class default applies)."""
    if not isinstance(clearance, (int, float)):
        return None                        # covariate equation / non-numeric: not converted here
    key = _unit_key(unit)
    fn = _CL_FACTORS.get(key)
    if fn is not None:
        return fn(clearance, weight)
    si = _decompose(key, clearance, weight, require_time=True)   # generic vol/time[/mass] fallback
    if si is not None:
        return si
    if warn:
        _warn_unit_once("clearance", unit)
    return None


def _convert(value, unit, table: dict, *, weight: float = 70.0,
             per_kg: set | None = None, label: str = "", warn: bool = True) -> float | None:
    if not isinstance(value, (int, float)):
        return None                        # covariate equation / non-numeric: skip conversion
    key = _unit_key(unit)
    factor = table.get(key)
    if factor is not None:
        out = value * factor
        if per_kg and key in per_kg:
            out *= weight
        return out
    # Generic fallback for a volume expressed per body-mass the table doesn't enumerate
    # ('ml/70kg', 'ml/250g', '(l/kg)', 'cm3'): only volume units decompose without a time.
    if table is _VOL_FACTORS:
        si = _decompose(key, value, weight, require_time=False)
        if si is not None:
            return si
    # scholarv2.canonicalize_unit passes warn=False and logs the miss itself, with the
    # parameter's Q-code and label (the old line read "[engineer_agent] value unit … not
    # recognised" although the engineer never ran — it was the scholar's interpret)
    if warn:
        _warn_unit_once(label, unit)
    return None




def _num(x: float) -> str:
    """Format a float for Modelica source (full precision, no thousands separators)."""
    return repr(float(x))


# ── helpers ──────────────────────────────────────────────────────────────────────



# ── PD emission for a PAPER WITH NO popPK MODEL (E1) ─────
#
# Minimal, narrowly-scoped path: the engineer is otherwise PK-only (see module docstring) and
# there is no general PD (concentration-driven Emax/indirect-response FROM A FITTED PK MODEL)
# emission pipeline at all today — building one is a separate, much larger feature and not
# what this covers. This only handles the two cases where a real PD effect exists but NO popPK
# model exists anywhere to drive it (scholarpd.resolve_driver's 'dose_only' and 'conc_no_pk'
# kinds, items #18 and the PartialConcEffect follow-up):
#   dose_only   — effect fit directly vs administered DOSE (no concentration at all) →
#                 Pharmacolibrary.Interfaces.PartialDoseEffect (D50).
#   conc_no_pk  — effect fit directly vs a REPORTED/measured concentration (e.g. NCA-derived
#                 Cp), with no compartmental PK model behind it → PartialConcEffect (EC50).
# Records with a concentration driver that DOES resolve to a real PK model (pk_record/
# cited_pk) are left untouched here — that is the mechanistic PartialEffect/
# PartialIndirectEffect case, unimplemented and out of scope (prefer it over either of these
# when a PK model exists — see each base class's own docstring).

_PD_EMAX_IDS = {"Q320", "Q323"}
_PD_BASELINE_IDS = {"Q324", "Q336"}
_PD_HILL_IDS = {"Q325"}


def _pd_common_params(record: dict, potency_usys: str) -> tuple[float, float | None, float | None, float]:
    """(E0, Emax, potency, gamma) common to both no-PK PD builders. *potency* is D50 or EC50
    depending on *potency_usys* ('driver_dose' or 'driver_concentration')."""
    params = record.get("parameters") or []
    emax_p = _first_by_ids(params, _PD_EMAX_IDS)
    e0_p = _first_by_ids(params, _PD_BASELINE_IDS)
    hill_p = _first_by_ids(params, _PD_HILL_IDS)
    pot_p = next((p for p in params if p.get("unit_system") == potency_usys
                 and p.get("value") is not None), None)
    emax = _num_f(emax_p.get("value")) if emax_p else None
    potency = _num_f(pot_p.get("value")) if pot_p else None
    e0 = _num_f(e0_p.get("value")) if e0_p else 0.0
    gamma = _num_f(hill_p.get("value")) if hill_p else 1.0
    return e0 or 0.0, emax, potency, gamma or 1.0


def _no_pk_effect_mo(name: str, comment: str, cls: str, driver: str, potency_name: str,
                     e0, emax, potency, gamma) -> str:
    """A no-PK PD model: INSTANTIATE the Pharmacodynamic template and drive it from here.

    Not `extends` — that was the earlier shape and it produced an inert model. The templates
    take their driver as an `input`, and a TOP-LEVEL input cannot be bound: it defaults to zero,
    so the model checked, simulated, reported success and returned E0 at every point, with Emax,
    the potency and the Hill coefficient having no effect on the output whatsoever. A
    sub-component's input IS a free variable of the enclosing model, so instantiating the
    template and binding its driver here is what makes the parameters matter.

    Time is the sweep axis: the record is a STATIC map with no kinetics, so what it supports is
    an exposure-response CURVE, not a time course. The run spans ten times the potency, far
    enough for the plateau to be visible.
    """
    stop = max(1.0, 10.0 * float(potency))
    return (
        f"model {name}\n"
        f"  // {comment}\n"
        f"  Pharmacolibrary.Pharmacodynamic.{cls} pd(\n"
        f"    E0 = {_num(e0)}, Emax = {_num(emax)}, {potency_name} = {_num(potency)}, "
        f"gamma = {_num(gamma)});\n"
        f"  parameter Real {driver}_per_s = 1.0\n"
        f'    "{driver} units per second of simulated time — time is the SWEEP AXIS here, not '
        f'time";\n'
        f"equation\n"
        f"  // Plot pd.effect against pd.{driver}: the x axis is {driver}, not time. Nothing in\n"
        f"  // this model evolves — a static map has no time course.\n"
        f"  pd.{driver} = {driver}_per_s * time;\n"
        f"  annotation(experiment(StartTime = 0, StopTime = {stop:g}, "
        f"Interval = {stop / 500.0:g}));\n"
        f"end {name};\n")


def build_dose_effect_mo(drug: str, stem: str, response_abbrev: str, record: dict
                        ) -> tuple[str, str | None]:
    """(model_name, mo_text) for a dose_only-driver PD record — a model instantiating
    Pharmacolibrary.Pharmacodynamic.DoseEffect and sweeping its dose. mo_text is None when Emax
    or D50 (the two parameters the template requires) weren't both captured."""
    name = f"{camel(drug)}_{_stem_author_year(stem)}_{_slug(response_abbrev)}"[:60].rstrip("_")
    e0, emax, d50, gamma = _pd_common_params(record, "driver_dose")
    if emax is None or d50 is None:
        return name, None
    mo = _no_pk_effect_mo(
        name,
        f"dose-driven PD, no PK model for this paper — {stem} :: {response_abbrev}",
        "DoseEffect", "dose", "D50", e0, emax, d50, gamma)
    return name, mo


def build_conc_effect_mo(drug: str, stem: str, response_abbrev: str, record: dict
                        ) -> tuple[str, str | None]:
    """(model_name, mo_text) for a conc_no_pk-driver PD record — a model instantiating
    Pharmacolibrary.Pharmacodynamic.ConcEffect and sweeping its concentration. mo_text is None
    when Emax or EC50 (the two parameters the template requires) weren't both captured."""
    name = f"{camel(drug)}_{_stem_author_year(stem)}_{_slug(response_abbrev)}"[:60].rstrip("_")
    e0, emax, ec50, gamma = _pd_common_params(record, "driver_concentration")
    if emax is None or ec50 is None:
        return name, None
    mo = _no_pk_effect_mo(
        name,
        f"concentration-driven PD fit directly vs a reported concentration, no PK model for "
        f"this paper — {stem} :: {response_abbrev}",
        "ConcEffect", "conc", "EC50", e0, emax, ec50, gamma)
    return name, mo


_NO_PK_BUILDERS = {
    "dose_only": ("DoseEffect", build_dose_effect_mo),
    "conc_no_pk": ("ConcEffect", build_conc_effect_mo),
}


def engineer_pd_no_pk_effects(drug: str, *, models_dir: Path | None = None) -> list[Path]:
    """Read papers/_interpretpd.yaml and emit a PartialDoseEffect or PartialConcEffect model
    for every dose_only/conc_no_pk-driver record left at status 'extracted' with its two
    defining parameters present. Returns the list of .mo files written. No PD equivalent of
    _validatev2.yaml/route_to gating exists yet (scholarpd has no validate-driven
    engineer_replication route) — gates on interpret_pd's own 'extracted' status only,
    matching the minimal scope of this path."""
    drug_dir = paths.find_drug_dir(slugify(drug))
    pdir = drug_dir / "papers"
    interp_path = pdir / "_interpretpd.yaml"
    if not interp_path.is_file():
        return []
    try:
        records = yaml.safe_load(interp_path.read_text(encoding="utf-8")) or {}
    except yaml.YAMLError:
        return []
    models_dir = models_dir or drug_dir / "models" / "modelica"
    written: list[Path] = []
    for key, rec in records.items():
        if not isinstance(rec, dict) or rec.get("status") != "extracted":
            continue
        kind = (rec.get("driver") or {}).get("kind")
        builder = _NO_PK_BUILDERS.get(kind)
        if builder is None:
            continue
        base_name, build_fn = builder
        stem = rec.get("stem") or key.split("::", 1)[0]
        abbrev = (rec.get("response") or {}).get("abbrev") or rec.get("response_abbrev") or "resp"
        name, mo = build_fn(drug, stem, abbrev, rec)
        if not mo:
            print(f"[engineer_agent pd] {key}: {kind} but Emax/potency not both present — skipped")
            continue
        models_dir.mkdir(parents=True, exist_ok=True)
        out_path = models_dir / f"{name}.mo"
        out_path.write_text(mo, encoding="utf-8")
        written.append(out_path)
        print(f"[engineer_agent pd] {key}: wrote {out_path} (extends {base_name})")
    return written


# ── 1. PK parameters ─────────────────────────────────────────────────────────────

NEEDS_REVIEW_BUILD_FLAG = ("engineer: built from a record validation left at needs_review "
                           "(toxins) — not yet confirmed by a reviewer")


def check_pk_params(drug: str) -> dict | None:
    """Read the scholar agent's interpret() records for *drug* — the new input contract.

    Reads papers/_interpretv2.yaml (structured, ontology-linked models with value_si and
    STRUCTURED covariate_effects) and gates on papers/_validatev2.yaml: a record is built
    only when the scholar left it at status `extracted` with `route_to:
    engineer_replication` (the engineer builds+simulates; it does not re-interpret or fix
    scholar numbers). Records routed elsewhere (needs_review/rejected/manual_model_class)
    are skipped with a reason.

    Returns {f"{paper}::{scenario}": interpret_record} or None (+ log) when no built-able
    record is available. The key is the INTERPRET KEY, normalised so a bare key becomes
    '{paper}::reference' — it is what every emitter turns into the model identifier, and the
    docs page derives the same string, so a page finds its model and its download bundles by
    matching it.

    It used to key on the record's population TEXT, which broke that match two ways. The
    interpret key is itself '{paper}::{scenario}', so the uid grew a third '::' segment and
    uid.partition("::") handed the emitters a population of '250_mg::pediatric patients with
    type 2 diabetes' — slugged into the id and truncated at 60 chars
    (Metformin_Ailabouni2026_250_mg_pediatric_patients_with_type against the page's
    Metformin_Ailabouni2026_250_mg). And population text is not unique: a model-stage split
    gives 'Wen_2023::base' and 'Wen_2023::final' the SAME population, so two records collapsed
    onto one identifier and one overwrote the other. The population text stays on the record
    and is what the ModelCard reports; it is simply not an identifier.
    """
    drug_dir = paths.find_drug_dir(slugify(drug))
    pdir = drug_dir / "papers"
    interp_path = pdir / "_interpretv2.yaml"
    if not interp_path.is_file():
        print(f"[engineer_agent] no interpret() records for {drug!r} (looked in {interp_path}).")
        print("[engineer_agent] run pk.scholarv2 (screen→locate→transcribe→interpret→validate) first.")
        return None

    interp = yaml.safe_load(interp_path.read_text(encoding="utf-8")) or {}
    validate = {}
    vpath = pdir / "_validatev2.yaml"
    if vpath.is_file():
        validate = yaml.safe_load(vpath.read_text(encoding="utf-8")) or {}

    out: dict = {}
    n_skipped = 0
    for stem, record in interp.items():
        if not isinstance(record, dict):
            continue
        sv = (validate.get(stem) or {}).get("scholar_validation") or {}
        status = sv.get("provisional_status")
        route = sv.get("route_to")
        # Toxins only: a needs_review record is built too, so its curve can be inspected while
        # it waits for a reviewer — flagged on the model and on the simulator. A toxin paper
        # rarely carries a fitted model, and most toxin records stop at needs_review on a
        # range midpoint or a missing pool fraction; drugs still build only `extracted`.
        review_build = (paths.toxin_mode() and status == "needs_review"
                        and bool(validate))
        if validate and not (status == "extracted" and route == "engineer_replication") \
                and not review_build:
            print(f"[engineer_agent] skip {stem}: scholar status={status!r} route={route!r} "
                  f"(not extracted/engineer_replication)")
            n_skipped += 1
            continue
        if not validate and record.get("status") != "extracted":
            print(f"[engineer_agent] skip {stem}: interpret status={record.get('status')!r}")
            n_skipped += 1
            continue
        paper, _, scenario = stem.partition("::")
        if review_build:
            why = "; ".join(str(x) for x in (sv.get("blocking_reasons") or [])[:3])
            flags = list(record.get("interpretation_flags") or [])
            flags.append(NEEDS_REVIEW_BUILD_FLAG + (f" ({why})" if why else ""))
            record = {**record, "interpretation_flags": flags, "build_status": "needs_review"}
            print(f"[engineer_agent] build {stem}: needs_review (toxin) — flagged")
        out[f"{paper}::{scenario or 'reference'}"] = record

    print(f"[engineer_agent] check_pk_params: {len(out)} build-able record(s), "
          f"{n_skipped} skipped")
    return out or None


# ── 2. model + simulation pipeline ───────────────────────────────────────────────

@dataclass
class ModelArtifacts:
    """Carries the per-record outputs of the model/simulate/websim chain so each
    stage can fill in the next path and process_model_simulation_pk() can collect a
    structured result (and isolate per-record failures)."""
    drug: str
    stem: str
    population: str
    record: dict                       # the reconciled PK record (with _-metadata)
    missing_params: list[str] = field(default_factory=list)
    defaulted: list[str] = field(default_factory=list)     # params left to base-class default
    deviation: dict = field(default_factory=dict)          # I7 structured deviation report
    modelica_path: Path | None = None
    sim_result_path: Path | None = None
    websim_path: Path | None = None
    deviation_path: Path | None = None
    error: str | None = None


def _mo_path(models_dir: Path, drug: str, stem: str, population: str) -> Path:
    return models_dir / f"{pk_model_id(drug, stem, population)}.mo"


# Fully-qualified base-class package. The generated models are written as top-level
# (no `within`), so the extends must be fully qualified from the library root —
# otherwise OpenModelica's loadFile() fails to resolve the base class (a relative
# `Pharmacokinetic.Models...` only resolves for a model nested inside Pharmacolibrary).
_LIB_ROOT = "Pharmacolibrary"
_BASE_PACKAGE = f"{_LIB_ROOT}.Pharmacokinetic.Models"


# ── interpret()-record consumption (new input contract) ──────────────────────
#
# The engineer reads scholar.interpret() records: parameters[] carry value_si (already
# converted upstream by the vendored normaliser + pint) and STRUCTURED covariate_effects.
# The engineer never re-parses units (F1) and never stringifies-and-defaults a covariate
# effect (F2) — it emits the covariate model into the Modelica source.

# canonical ontology ids → structural role (apparent + non-apparent variants)
_CL_IDS = {"Q22", "Q27", "Q23", "Q24"}
_VC_IDS = {"Q63", "Q290", "Q61", "Q76"}
_VP_IDS = {"Q64", "Q82"}
_VSS_IDS = {"Q65"}     # Vss: the distribution volume of last resort (S20) — a record with CL and
                       # Vss but no Vc/V builds as 1C (deviation `vss_as_v`: terminal phase and
                       # AUC exact, early distribution not). A reported Vc always wins.
# Q3 / Q3/F (ontology Q308 / Q309): the second peripheral's clearance. Unread, a 3C record with
# Q, V2, Q3 and V3 (Cefiderocol Bilal_2021, Cannabidiol Eichler_2023, 5-FU Deyme_2019) took the
# library's k13 = k31 = 1 m3/s, i.e. an instantly equilibrated third compartment.
_Q3_IDS = {"Q308", "Q309"}
_Q_IDS  = {"Q30", "Q99", "Q69", "Q80"} | _Q3_IDS
_KA_IDS = {"Q49"}
_TLAG_IDS = {"Q83"}
_FM_IDS = {"Q45"}
_KFM_IDS = {"Q305"}
# Metabolite disposition, reported under its own codes when the ANALYTE is the metabolite:
# CLm/F (Q351) and Vm/F (Q367), or normalised to a standard size CLm,norm/F (Q375) and
# Vm,norm/F (Q376) — the typical value at the paper's reference individual, built as is like
# the rest of the record. They were in no structural set, so a metabolite-measured record was
# built from whatever CL/V the gap-fill had imported for the PARENT.
_CLM_IDS = {"Q351", "Q375"}
_VM_IDS = {"Q367", "Q376"}


def _measures_metabolite(rec: dict) -> bool:
    """The record's analyte is not the dosed compound.

    Read off the record rather than re-derived: interpret already resolved the analyte, and
    a metabolite name is not something to guess at emit time.
    """
    analyte = str(rec.get("measured_compound") or "").strip().lower()
    if not analyte:
        return False
    meta = rec.get("metabolite") or {}
    named = str((meta or {}).get("name") or "").strip().lower()
    if named and analyte == named:
        return True
    # Q351/Q367/Q375/Q376 are metabolite-only codes: carrying one for this analyte settles it.
    return any(p.get("parameter_id") in (_CLM_IDS | _VM_IDS)
               and str(p.get("compound") or "").strip().lower() == analyte
               for p in rec.get("parameters") or [])


def _first_by_tiers(params: list, tiers: tuple, compound: str | None = None,
                    measured: str | None = None) -> dict | None:
    """First match, trying each id-set in PREFERENCE order rather than record order. With
    *measured*, an untagged parameter binds to the measured compound (see _bind_for_compound);
    without it the behaviour is the strict tag match it always was."""
    for ids in tiers:
        hit = (_bind_for_compound(params, ids, compound, measured) if measured is not None
               else _first_by_ids(params, ids, compound))
        if hit is not None:
            return hit
    return None


def _disposition_ids(rec: dict) -> tuple:
    """(clearance ids, central-volume ids, input-rate ids) for this record's analyte.

    When the metabolite is what was measured, its own CLm/F and Vm/F describe the compartment
    being simulated, and the formation rate is the input into it. The parent's CL/F and V/F —
    often only present because a review gap-filled them — describe a compartment this model
    does not represent.
    """
    if _measures_metabolite(rec):
        # Ordered preference, not a union: _first_by_ids returns the first match in RECORD
        # order, so a union would let a gap-filled parent CL/F win whenever it happened to be
        # listed first. The metabolite's own codes are tried before the parent's.
        return ((_CLM_IDS, _CL_IDS), (_VM_IDS, _VC_IDS, _VSS_IDS), (_KFM_IDS, _KA_IDS))
    return ((_CL_IDS,), (_VC_IDS, _VSS_IDS), (_KA_IDS,))


def _num_f(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return None


def _first_by_ids(params: list[dict], ids: set, compound: str | None = None) -> dict | None:
    for p in params:
        if p.get("parameter_id") in ids and (compound is None or p.get("compound") == compound):
            return p
    return None


_KTR_IDS = {"Q306"}          # transit-compartment rate constant
_NTR_IDS = {"Q311"}          # number of transit compartments
_KA_HALF_LIFE_IDS = {"Q95"}  # absorption half-life t1/2ka — ka = ln2 / t1/2ka, exactly


def absorption_input(rec: dict, ka_p: dict | None = None) -> dict:
    """Decide whether the record needs a DEPOT (first-order input) model, and with what rate.

    -> {"enteral": bool, "ka_si": float|None, "reason": str, "approximated": str|None,
        "derived": str|None}

    A paper that reports the absorption HALF-LIFE instead of ka (t1/2ka, Q95) states ka
    exactly: ka = ln2 / t1/2ka. That is a derivation, not an approximation — stamped in
    "derived" so the deviation report names the formula and the input.

    The depot decision used to be "a ka parameter is present". That is only half the
    evidence: a record whose parameters are APPARENT (CL/F, V/F) was, by definition, fitted
    to extravascular data — the /F is the unidentified bioavailability — so the paper's model
    had an input phase even when the table reports no ka (Sy_2015: CL/F, V/F and a transit
    chain). 287 such records were rendered as PK_nC, i.e. an IV bolus of an oral drug, with
    F=1 and the whole dose in the central compartment at t=0. A stated enteral route is the
    third signal. Any of the three selects PK_nC_enteral (Pharmacolibrary's first-order
    depot — the same structure serves SC/IM); mechanistic parameters with no input term stay
    IV, which is what they were fitted to.

    ka_si is the SI rate to emit. A transit chain (ktr, n) has no template; it is folded
    to first-order absorption with the same mean absorption time, ka = ktr/(n+1), and the
    approximation is named so the deviation report carries it. With neither, ka_si is None
    and the caller applies its default (and records it as defaulted).
    """
    params = rec.get("parameters", []) or []
    measured = rec.get("measured_compound")
    if ka_p is None:
        ka_p = _first_by_ids(params, _KA_IDS, measured) or _first_by_ids(params, _KA_IDS)
    apparent = str(rec.get("parameterization", "")).startswith("apparent")
    route = str((rec.get("study_population") or {}).get("route")
                or rec.get("route") or "").strip().lower()
    ktr_p = _first_by_ids(params, _KTR_IDS, measured) or _first_by_ids(params, _KTR_IDS)
    ntr_p = _first_by_ids(params, _NTR_IDS, measured) or _first_by_ids(params, _NTR_IDS)

    ka_si = _num_f(ka_p.get("value_si")) if ka_p else None
    approximated = None
    derived = None
    th_p = None
    if ka_si is None:
        th_p = (_first_by_ids(params, _KA_HALF_LIFE_IDS, measured)
                or _first_by_ids(params, _KA_HALF_LIFE_IDS))
        th_si = _num_f(th_p.get("value_si")) if th_p else None
        if th_si and th_si > 0:
            ka_si = math.log(2) / th_si
            derived = (f"ka = ln2 / t1/2ka = ln2 / {th_si:.4g} s = {ka_si:.4g}/s "
                       f"(absorption half-life {th_p.get('value')} "
                       f"{th_p.get('unit_verbatim') or ''} reported, ka not)").replace("  ", " ")
        else:
            th_p = None
    if ka_si is None and ktr_p is not None:
        ktr_si = _num_f(ktr_p.get("value_si"))
        n_tr = _num_f(ntr_p.get("value")) if ntr_p else None
        if ktr_si:
            n_tr = n_tr if n_tr is not None and n_tr >= 0 else 0.0
            ka_si = ktr_si / (n_tr + 1.0)
            approximated = (f"transit absorption (ktr={ktr_si:.4g}/s, n={n_tr:g}) folded to "
                            f"first-order ka = ktr/(n+1) = {ka_si:.4g}/s — same mean "
                            f"absorption time, no delay phase")

    if ka_p is not None:
        reason = "absorption rate constant reported"
    elif th_p is not None:
        reason = "absorption half-life reported"
    elif ktr_p is not None:
        reason = "transit-compartment absorption reported"
    elif apparent:
        reason = "apparent (/F) parameterization ⇒ extravascular dosing"
    elif route in _ENTERAL_ROUTES:
        reason = f"route {route!r}"
    else:
        reason = ""
    return {"enteral": bool(reason), "ka_si": ka_si, "reason": reason,
            "approximated": approximated, "derived": derived}


def _first_untagged(params: list[dict], ids: set) -> dict | None:
    """First match in *ids* whose compound tag is EMPTY ('' or the key absent — both occur:
    979 vs 91 across the KB)."""
    return next((p for p in params if p.get("parameter_id") in ids and not p.get("compound")),
                None)


def _bind_for_compound(params: list[dict], ids: set, compound: str | None,
                       measured: str | None) -> dict | None:
    """Bind a disposition parameter to *compound*, with ONE fallback: a parameter interpret
    left UNTAGGED binds to the MEASURED compound.

    A KB audit found 198 parent-metabolite models quarantined for defaulted core params, 86
    of them carrying a numeric CL AND V the model never read — in 46 the compound tag was
    empty on every one (clopidogrel Grafeneder_2024: CL=79, V=4128, extracted, 'extracted'
    on the site, both slots defaulted). An untagged disposition parameter in a record whose
    measured compound is X describes X: that is the only compound its concentration curve
    can be about. It is NEVER borrowed for a DIFFERENT compound — a parent's slots stay empty
    rather than take the metabolite's numbers, which would be a wrong curve that looks like a
    measurement. An explicitly-tagged parameter always wins over an untagged one.
    """
    hit = _first_by_ids(params, ids, compound)
    if hit is None and compound and measured and compound == measured:
        hit = _first_untagged(params, ids)
    return hit


# NONMEM numbering: ADVAN4 (a depot, then V2 central, V3 peripheral) names the central volume
# V2. The ontology links "V2" to Vp (Q64/Q82) and "V3" to Vp2 (Q77/Q78), so a record reporting
# V2/F, V3/F and one Q/F with no V1/Vc (Pomalidomide Li_2015, Fluticasone furoate Mehta_2018,
# Lorlatinib Chen_2021 — 55 records) read as a 3-compartment model without a central volume:
# a 3C model whose Vc was a library default. With a V1/Vc reported (propofol Eleveld_2018) the
# numbering is V1 central, V2/V3 peripheral and the record is left alone.
_NM_V2_RE = re.compile(r"^\s*(?:θ|theta|tv)?[\s_]*V[\s_]*2(?![\d.])", re.I)
_NM_V3_RE = re.compile(r"^\s*(?:θ|theta|tv)?[\s_]*V[\s_]*3(?![\d.])", re.I)
_NM_REMAP = {"Q64": "Q63", "Q82": "Q290", "Q77": "Q64", "Q78": "Q82"}


def nonmem_central_v2(record: dict) -> dict:
    """The record with V2 read as the central and V3 as the peripheral volume when its
    parameters follow ADVAN4 numbering (see _NM_V2_RE), else the record itself."""
    params = record.get("parameters", []) or []
    measured = record.get("measured_compound")
    mine = [p for p in params if measured is None or p.get("compound") in (None, measured)] or params
    # an explicit V1/Vc (Q63/Q290) means V1 central; a generic V (Q61/Q76) does not decide it:
    # Ciprofloxacin Hirt_2021's "total volume of distribution (V1 + V2)" and Chloroquine
    # Yao_2021's V/F of a co-administered piperaquine sit beside an ADVAN4 V_2/V_3
    if any(p.get("parameter_id") in ("Q63", "Q290") for p in mine):
        return record
    if len([p for p in mine if p.get("parameter_id") in _Q_IDS]) > 1:
        return record
    v2 = [p for p in mine if p.get("parameter_id") in _VP_IDS
          and _NM_V2_RE.search(str(p.get("label_verbatim") or ""))]
    v3 = [p for p in mine if p.get("parameter_id") in _VP2_IDS
          and _NM_V3_RE.search(str(p.get("label_verbatim") or ""))]
    if len(v2) != 1 or len(v3) != 1:
        return record
    moved = {id(v2[0]), id(v3[0])}
    new = [{**p, "parameter_id": _NM_REMAP[p["parameter_id"]],
            "remapped_from": p["parameter_id"]} if id(p) in moved else p for p in params]
    # the central volume is bound in RECORD order (_first_by_ids): put V2 ahead of a generic V
    new.sort(key=lambda p: p.get("remapped_from") not in _VP_IDS)
    flag = (f"nonmem_v2_central: {v2[0].get('label_verbatim')!r} read as the central volume and "
            f"{v3[0].get('label_verbatim')!r} as the peripheral one (ADVAN4 numbering, no V1/Vc "
            f"reported)")
    return {**record, "parameters": new,
            "interpretation_flags": list(record.get("interpretation_flags") or []) + [flag]}


def _derive_kel_clearance(record: dict) -> dict:
    """Add a build-time CL(/F) from a reported one-compartment Ke × V(/F), when exact.

    Ke (Q47) is the terminal elimination rate and only yields a clearance when paired with
    the same paper's matching central/one-compartment volume. Restrict this identity to 1C
    records, matched analytes, compatible units, and an explicit apparent/mechanistic class.
    It does not infer F, use a foreign review gap-fill, or reinterpret multicompartment beta
    rates as central elimination.
    """
    topology = str(record.get("topology_template") or "").lower()
    if topology not in {"1c", "1c_enteral"}:
        return record
    parameterization = str(record.get("parameterization") or "").lower()
    if parameterization.startswith("apparent"):
        clearance_id, clearance_name = "Q27", "CL/F"
        volume_ids = ("Q290", "Q76")
    elif parameterization == "mechanistic":
        clearance_id, clearance_name = "Q22", "CL"
        volume_ids = ("Q63", "Q61")
    else:
        return record

    params = list(record.get("parameters") or [])
    measured = str(record.get("measured_compound") or "").strip()
    stem = str(record.get("stem") or "").split("::", 1)[0]

    def own_for_id(pid: str) -> list[dict]:
        candidates = [p for p in params if p.get("parameter_id") == pid]
        if measured:
            tagged = [p for p in candidates
                      if str(p.get("compound") or "").strip().casefold() == measured.casefold()]
            if tagged:
                candidates = tagged
            else:
                candidates = [p for p in candidates if not p.get("compound")]
        else:
            candidates = [p for p in candidates if not p.get("compound")]
        candidates = [p for p in candidates if not (
            p.get("link_method") == "review_gapfill"
            and (not p.get("origin_stem")
                 or str(p.get("origin_stem")).split("::", 1)[0] != stem))]
        return candidates

    # Never replace an explicitly extracted clearance, even if its value is currently
    # unusable. That case needs unit/evidence review rather than an alternative estimate.
    if own_for_id(clearance_id):
        return record

    # Ke, or the TERMINAL HALF-LIFE that states it exactly (kel = ln2 / t½z). A toxicokinetic
    # paper reports a biological half-life where a drug popPK paper reports CL, and so do many
    # older drug papers: alfentanil Meistelman_1987 gives V/F and t½z and no clearance at all,
    # and rendered Cl from the library stand-in (1e-7 m3/s) and was quarantined. This is the
    # same exact identity the absorption side already uses for t1/2ka (_KA_HALF_LIFE_IDS,
    # ka = ln2 / t1/2ka), applied to elimination.
    #
    # Q57 (t½z) ONLY. t½β (Q60) and t½γ (Q89) are the terminal phases of a MULTICOMPARTMENT
    # fit, and this function's contract is not to reinterpret those as central elimination.
    rate_from_half_life = False
    rates = own_for_id("Q47")
    if len(rates) != 1:
        half_lives = own_for_id("Q57")
        if len(half_lives) != 1:
            return record
        th = half_lives[0]
        th_si = _num_f(th.get("value_si"))
        if (_num_f(th.get("value")) is None or th_si is None or th_si <= 0
                or th.get("dimension_ok") is False):
            return record
        rate = dict(th)
        rate["value_si"] = math.log(2) / th_si
        rate_from_half_life = True
    else:
        rate = rates[0]
    rate_si = _num_f(rate.get("value_si"))
    if (_num_f(rate.get("value")) is None or rate_si is None or rate_si <= 0
            or rate.get("dimension_ok") is False):
        return record

    volume = None
    for pid in volume_ids:
        candidates = own_for_id(pid)
        if candidates:
            if len(candidates) != 1:
                return record
            volume = candidates[0]
            break
    if volume is None:
        return record
    volume_si = _num_f(volume.get("value_si"))
    if (_num_f(volume.get("value")) is None or volume_si is None or volume_si <= 0
            or volume.get("dimension_ok") is False):
        return record

    clearance_si = rate_si * volume_si
    if not math.isfinite(clearance_si) or clearance_si <= 0:
        return record
    _rate_expr = "ln2/t½z" if rate_from_half_life else "Ke"
    formula = (f"{_rate_expr} × V/F = CL/F" if parameterization.startswith("apparent")
               else f"{_rate_expr} × V = CL")
    input_ids = [str(rate.get("parameter_id")), str(volume.get("parameter_id"))]
    input_sources = []
    for p in (rate, volume):
        sources = p.get("source") or []
        if not isinstance(sources, list):
            sources = [sources]
        input_sources.append({"parameter_id": p.get("parameter_id"),
                              "name": p.get("parameter_name") or p.get("name"),
                              "value": p.get("value"),
                              "unit": p.get("unit_verbatim"),
                              "source": sources})
    source_rows = list(dict.fromkeys(
        source for item in input_sources for source in item["source"] if source))
    derived = {
        "parameter_id": clearance_id,
        "parameter_name": clearance_name,
        "name": clearance_name,
        "modelica_parameter": "Cl",
        "category_id": "G3",
        "label_verbatim": f"{formula} (deterministically derived)",
        "compound": measured or rate.get("compound") or volume.get("compound"),
        "value": clearance_si * 3.6e6,             # canonical display unit L/h
        "value_expression": None,
        "value_kind": "derived",
        "unit_verbatim": "L/h",
        "unit_canonical": "L/h",
        "unit_dimension": "[length] ** 3 / [time]",
        "aggregation_key": "L/h",
        "value_si": clearance_si,
        "dimension_ok": True,
        "source": source_rows,
        "link_method": "deterministic_derived",
        "derivation": {"method": ("terminal_half_life_times_volume" if rate_from_half_life
                                  else "rate_constant_times_volume"),
                       "formula": formula,
                       "input_parameter_ids": input_ids,
                       "inputs": input_sources},
    }
    flags = list(record.get("interpretation_flags") or [])
    note = (f"derived {clearance_name}={derived['value']:.6g} L/h from {formula} "
            f"({input_ids[0]} × {input_ids[1]}); not separately reported")
    if note not in flags:
        flags.append(note)
    return {**record, "parameters": [derived, *params], "interpretation_flags": flags}


def _all_by_ids(params: list[dict], ids: set, compound: str | None = None) -> list[dict]:
    """All params matching *ids* (a compartment's Q / Vp variants), in record order — used
    to pair intercompartmental clearances with peripheral volumes for 2C/3C."""
    out = [p for p in params if p.get("parameter_id") in ids
           and (compound is None or p.get("compound") == compound)]
    out = out or [p for p in params if p.get("parameter_id") in ids]
    # Q3 pairs with the SECOND peripheral volume whatever its row order
    return sorted(out, key=lambda p: p.get("parameter_id") in _Q3_IDS)


def _si_or_default(param: dict | None, default_si, defaulted: list, name: str):
    """F1: read value_si straight from the record; missing → base default + record it."""
    if param is not None and param.get("value_si") is not None:
        return float(param["value_si"])
    defaulted.append(name)
    return default_si


def _covariate_model(base_var: str, param: dict, effects: list) -> tuple[list[str], str]:
    """F2: build the Modelica covariate expression + parameter declarations from the STRUCTURED
    covariate effects (power / additive_shift / categorical_fractional), in SI. *effects* is the
    reconstructed list from the equation-variable (Q900) rows (see _eqvar_effects). Additive
    shift thetas are scaled to SI by the parameter's own raw→SI ratio; power exponents/centres
    are dimensionless. Returns (decls, expression)."""
    raw = _num_f(param.get("value"))
    si = _num_f(param.get("value_si"))
    ratio = (si / raw) if (raw not in (None, 0) and si is not None) else 1.0
    decls: list[str] = []
    factors: list[str] = []
    addends: list[str] = []
    # covariate params are prefixed "cov_" so they never clash with base-class names
    # (weight, F, Cl, Vd, ka, …); additive categories are indexed so distinct disease
    # levels don't collapse onto one boolean when reference_category is sparse.
    for i, e in enumerate(effects or []):
        form = e.get("form")
        theta = _num_f(e.get("theta"))
        if theta is None:
            continue
        cov = _slug(e.get("covariate") or "cov") or "cov"
        # numeric literals are wrapped in () so a negative value never yields Modelica's
        # illegal "+ -x" / "^-x" (binary op immediately followed by a unary minus).
        if form == "power":
            center = _num_f(e.get("center")) or 1.0
            vname = f"cov_{cov}"
            decls.append(f'  parameter Real {vname} = {_num(center)} '
                         f'"{e.get("covariate")} covariate (reference {_num(center)})";')
            factors.append(f"({vname}/{_num(center)})^({_num(theta)})")
        elif form == "additive_shift":
            label = e.get("reference_category") or f"{e.get('covariate')} level {i}"
            # always index → distinct disease levels never collapse onto one boolean even
            # when the scholar's reference_category is coarse (e.g. 'chf' for both NYHA bands)
            # Name the indicator by its patient category only (NOT the θ): the same category
            # (e.g. NYHA 1/2) drives shifts on BOTH CL and Vd, so it must be ONE shared
            # boolean declared once — θ differs per parameter and lives in the expression.
            cat = f"cov_{_slug(e.get('reference_category') or cov)}_{i}"
            decls.append(f'  parameter Boolean {cat} = false "{label}";')
            addends.append(f"({_num(theta * ratio)})*(if {cat} then 1 else 0)")
        elif form in ("categorical_fractional", "linear_fractional"):
            vname = f"cov_{cov}_{i}"
            decls.append(f'  parameter Real {vname} = 0 "{e.get("covariate")} covariate";')
            factors.append(f"(1 + ({_num(theta)})*{vname})")
    expr = base_var
    for f in factors:
        expr = f"{expr}*{f}"
    for a in addends:
        expr = f"{expr} + {a}"
    return decls, expr


def metabolite_notes(rec: dict, drug: str) -> list[str]:
    """What a reader must know when the compartment is the metabolite, not the dose.

    The model doses the PARENT and simulates the METABOLITE: input at the formation rate,
    disposition from CLm/F and Vm/F. Three things follow, and all three are load-bearing:

      * F and fm are already inside the apparent parameters. CLm/F and Vm/F were estimated
        against the administered parent dose, so F stays 1 — applying a separate F or fm
        would count the same factor twice.
      * the molar step is inside them too. Parent and metabolite differ in molar mass
        (allopurinol 136.11, oxypurinol 152.11 g/mol), and a correction applied on top of
        parameters already fitted to the parent's mg dose introduces a bias, not a fix.
      * the parent's own curve is NOT produced. Only the metabolite is simulated.

    And a validity condition: first-order input reproduces the metabolite only while
    formation is fast relative to the metabolite's own elimination. When it is not, the two
    rates are interchangeable in the fitted curve (flip-flop) and the assignment is a guess,
    so the model says so instead of implying a result it cannot support.
    """
    if not _measures_metabolite(rec):
        return []
    analyte = rec.get("measured_compound") or "the metabolite"
    notes = [f"the dosed compound is {drug}; the compartment is {analyte}. Input enters at the "
             f"reported formation rate, so formation is already accounted for in the input "
             f"step and the simulated concentration is {analyte}, not {drug}",
             f"apparent parameters (CLm/F, Vm/F) already contain F and the metabolised "
             f"fraction, so F=1 and no molar correction is applied — adding either would "
             f"double-count it",
             f"{drug}'s own concentration-time course is not produced by this model"]

    params = rec.get("parameters") or []
    kfm = _num_f((_first_by_ids(params, _KFM_IDS) or {}).get("value_si"))
    clm = _num_f((_first_by_ids(params, _CLM_IDS) or {}).get("value_si"))
    vm = _num_f((_first_by_ids(params, _VM_IDS) or {}).get("value_si"))
    if kfm and clm and vm:
        ke = clm / vm
        ratio = kfm / ke if ke else 0.0
        if ratio >= 3.0:
            notes.append(f"formation is {ratio:.0f}x faster than {analyte} elimination "
                         f"(kfm {kfm * 3600:.3g}/h vs ke {ke * 3600:.3g}/h), so the metabolite "
                         f"is elimination-rate-limited and the input rate is identifiable")
        else:
            notes.append(f"CAUTION — formation ({kfm * 3600:.3g}/h) is not clearly faster than "
                         f"{analyte} elimination ({ke * 3600:.3g}/h): the two rates are "
                         f"interchangeable in the fitted curve (flip-flop), so which is which "
                         f"is not determined by these values")
    return notes


def _molar_masses_text(record: dict, drug: str) -> str:
    mm = dict(record.get("molar_masses") or {})
    if not mm:
        got = molar_mass.parent_molar_mass(drug)
        mm = {drug: got} if got else {}
    return "; ".join(f"{c} {v['g_per_mol']:g} g/mol ({v['source']})" for c, v in mm.items()
                     if isinstance(v, dict) and v.get("g_per_mol"))


def _model_card(record: dict, drug: str, stem: str, population: str,
                defaulted: list[str], result_var: str, input_model: str = "") -> str:
    """F5: ModelCard/provenance block (replaces the old _judge/_consensus HTML)."""
    prov = record.get("provenance") or {}
    # Metabolite notes FIRST: the card renders only the first 12 flags, Wen_2023 already has
    # 12, and "the compartment is oxypurinol, not allopurinol" is not a detail to truncate.
    flags = metabolite_notes(record, drug) + list(record.get("interpretation_flags") or [])
    esc = lambda s: str(s).replace('"', "&quot;")
    rows = "".join(f"<tr><td>{k}:</td><td>{esc(v)}</td></tr>" for k, v in [
        ("drug", drug), ("population", record.get("population") or population),
        ("source_paper", stem),
        ("measured_compound", record.get("measured_compound")),
        ("parameterization", record.get("parameterization")),
        ("template", record.get("topology_template")),
        ("result_var", result_var),
        ("final_model_source", (prov.get("final_model_source") or {}).get("id")),
    ] + ([("input", input_model)] if input_model else [])
      + ([("molar_masses", _molar_masses_text(record, drug))]
         if _molar_masses_text(record, drug) else []))
    dfl = (f"<p><b>Defaulted (base-class default used):</b> {', '.join(defaulted)}.</p>"
           if defaulted else "")
    fl = ("<h4>Interpretation flags</h4><ul>"
          + "".join(f"<li>{esc(f)}</li>" for f in flags[:16]) + "</ul>") if flags else ""
    return (f"<html><body><h3>ModelCard</h3><table>{rows}</table>{dfl}{fl}"
            f"</body></html>")


# result variable per template (I4) — the compound the paper measured
_TEMPLATE_RESULT_VAR = {
    "1C": "C_central", "2C": "C_central", "3C": "C_central",
    "parent_metabolite": "Metabolite_C", "general_linear": "C_central",
    # a retention function holds a burden, not a concentration: what it reports is the share
    # of the intake still in the body, R(t) after a single intake
    retention.TOPOLOGY: "retainedFraction",
}


def result_var_for(record: dict) -> str:
    if three_m_template(record):
        # PK_3M_*: C_central is the parent; the metabolites are C_M1 / C_M2 — report the one
        # the paper measured
        measured = str(record.get("measured_compound") or "").strip().lower()
        for i, m in enumerate((record.get("metabolites") or [])[:2], start=1):
            if str(m.get("name") or "").strip().lower() == measured:
                return f"C_M{i}"
        return "C_central"
    return _TEMPLATE_RESULT_VAR.get(str(record.get("topology_template") or "1C"), "C_central")


def result_var_of_model(mo_path, wanted: str) -> str:
    """The result variable the WRITTEN model has: *wanted*, unless it is a PK_3M metabolite
    output (C_M1/C_M2) and the model extends another template. A record whose template_fit is
    PK_3M but whose metabolite topology cannot be filled is rendered as the measured compound's
    own mammillary model (render_model_body's fallback); result_var_for still named C_M1, and
    OpenModelica's result had no such column (Modafinil Wu_2012: "omc result … lacks
    ['C_M1']"). That model's measured concentration is its C_central."""
    if not str(wanted).startswith("C_M"):
        return wanted
    try:
        from pharmacolib.export.fmu import model_template
        t = str(model_template(Path(mo_path)) or "")
    except Exception:
        return wanted
    return wanted if t.startswith("PK_3M") else "C_central"


_DOWNGRADE_FLAG = ("engineer: parent_metabolite composite downgraded to a 1C model of the "
                   "measured compound — the paper reports the metabolite's own CL and V but "
                   "neither the parent's disposition nor a formation rate, so the parent "
                   "sub-component could not be populated; the parent's concentration-time "
                   "course is NOT produced by this model")


def _as_pk3m9c(record: dict) -> dict | None:
    """A parent_metabolite record as a PK_3M_9C fit (one metabolite formed from central), or
    None when it names no parent -> metabolite link."""
    link = next((l for l in record.get("links") or [] if l.get("from") and l.get("to")), None)
    mets = [m for m in record.get("metabolites") or [] if m.get("name")]
    if not mets and link:
        mets = [{"name": link["to"], "formed_from": link["from"], "site": "central", "n_cmt": 1}]
    if len(mets) != 1:
        return None
    flags = list(record.get("interpretation_flags") or [])
    note = ("engineer: parent → metabolite built on PK_3M_9C (one metabolite, formed from "
            "central) — the template that replaced PK_Parent_Metabolite")
    if note not in flags:
        flags.append(note)
    return {**record, "metabolites": mets, "interpretation_flags": flags,
            "template_fit": {"template": "parent_metabolite_central", "pharmacolibrary": "PK_3M_9C",
                             "reason": "one metabolite formed from central (formerly "
                                       "PK_Parent_Metabolite)"}}


def resolve_buildable_template(record: dict) -> dict:
    """Return the record with its topology_template set to what the DATA can populate.

    Interpret picks `parent_metabolite` from the paper's PROSE ("clopidogrel → active
    metabolite"); the engineer builds from its NUMBERS. When the paper measured the
    metabolite and reported only its disposition — no parent CL/V, no formation rate — the
    composite would sit on library defaults for three of five core slots: a curve that looks
    like a measurement and is not. The data describe ONE compartment, so that is the model.

    Called ONCE, before anything reads the template: render_model_body, result_var_for (the
    composite's `Metabolite_C` does not exist on PK_1C — the simulation used to fail on it),
    the ModelCard, the exports and the docs all see the same, buildable record. The change is
    stamped as an interpretation flag so the reviewer and the page say what was built.
    Idempotent: a record already downgraded (flag present) is returned as-is.
    """
    resolved = _resolve_retention(record)
    if resolved is not record:
        return resolved
    if str(record.get("topology_template") or "") != "parent_metabolite":
        return record
    if three_m_template(record):
        return record                     # already a buildable PK_3M fit
    if _composite_is_populated(record):
        # PK_Parent_Metabolite is retired: the same parent -> metabolite model (formation from
        # central, one compartment each) is PK_3M_9C with one metabolite — which also has a
        # shared web-simulator template, an IV source and molar formation
        rec3 = _as_pk3m9c(record)
        if rec3 is not None:
            art = ModelArtifacts(drug="", stem="", population="", record=rec3)
            if _render_3m(art, model_name="M") is not None:
                return rec3
        why = three_m_refusal(ModelArtifacts(drug="", stem="", population="", record=rec3)) \
            if rec3 is not None else "no parent → metabolite link"
        flags = list(record.get("interpretation_flags") or [])
        note = (f"engineer: parent → metabolite not buildable on PK_3M_9C ({why}) — the "
                f"measured compound's 1-compartment model instead")
        if note not in flags:
            flags.append(note)
        return {**record, "topology_template": "1C", "interpretation_flags": flags}
    flags = list(record.get("interpretation_flags") or [])
    if _DOWNGRADE_FLAG not in flags:
        flags.append(_DOWNGRADE_FLAG)
    return {**record, "topology_template": "1C", "interpretation_flags": flags}


_RETENTION_FLAG = ("engineer: no volume and no clearance, only phase rates/half-lives — built as "
                   "a retention function on TK_Retention (burden and retained fraction; no "
                   "concentration)")


def _resolve_retention(record: dict) -> dict:
    """A record cached as '1C' that is really a retention function, re-read as one.

    Interpret sets topology 'retention' itself now; a record written before that still says
    '1C', and on PK_1C it builds on the library's stand-in volume and clearance and is
    quarantined. Same decision as validate's (retention.effective_topology), no model call.
    """
    topo = str(record.get("topology_template") or "")
    if topo == retention.TOPOLOGY:
        return record
    params = record.get("parameters") or []
    own = lambda ids: any(p.get("parameter_id") in ids and _num_f(p.get("value")) is not None
                          for p in params)
    eff = retention.effective_topology(
        record, toxin=paths.toxin_mode(),
        has_volume=own(_VC_IDS | _VP_IDS | _VSS_IDS),
        has_clearance=own(_CL_IDS | {"Q351", "Q375", "Q66"}))
    if eff != retention.TOPOLOGY:
        return record
    flags = list(record.get("interpretation_flags") or [])
    if _RETENTION_FLAG not in flags:
        flags.append(_RETENTION_FLAG)
    return {**record, "topology_template": retention.TOPOLOGY, "interpretation_flags": flags}


def render_model_body(artifacts: ModelArtifacts, *, model_name: str | None = None,
                      weight: float = 70.0, extra_params: dict | None = None) -> tuple[str, list[str]]:
    """Render ONE interpret() population-PK record as a Modelica `model … end;` block.
    Reads value_si (F1), emits the structured covariate model (F2), maps 2C/3C k12/k21 (and
    k13/k31) from Q and the peripheral volume from Vp (F3), enforces the apparent invariant (F4), and attaches a ModelCard (F5).
    Returns (model_source, defaulted_params)."""
    rec = artifacts.record
    tmpl = str(rec.get("topology_template") or "1C")

    # I1 — nonlinear / unrepresentable topology → do not build; stub + route to review.
    if tmpl == "route_to_review":
        name = model_name or pk_model_id(artifacts.drug, artifacts.stem, artifacts.population)
        stub = (f"// STUB — nonlinear/unrepresentable topology, routed to manual model class\n"
                f"model {name}\n  // route_to: manual_model_class\n"
                f"  annotation(Documentation(info=\"nonlinear topology — engineer did not "
                f"build; manual review required\"));\nend {name};\n")
        return stub, ["__manual_model_class__"]
    if tmpl == retention.TOPOLOGY:
        return _render_retention(artifacts, model_name=model_name)

    derived_record = _derive_kel_clearance(nonmem_central_v2(rec))
    if derived_record is not rec:
        # Derived values live on this build artifact only; the authored interpret cache remains
        # unchanged. The ModelCard and deviation report can nevertheless show the exact inputs.
        artifacts.record = derived_record
        rec = derived_record
        tmpl = str(rec.get("topology_template") or "1C")

    if three_m_template(rec):
        built = _render_3m(artifacts, model_name=model_name)
        if built is not None:
            return built
        why = three_m_refusal(artifacts)
        if why:                                  # the fallback model's card says why
            rec = {**rec, "interpretation_flags": [f"PK_3M template not built: {why}"]
                   + list(rec.get("interpretation_flags") or [])}
            artifacts = replace(artifacts, record=rec)
    if tmpl == "parent_metabolite":
        # PK_Parent_Metabolite is retired: resolve_buildable_template turns a composite into a
        # PK_3M_9C fit (handled above) or, when that cannot be filled, into the measured
        # compound's 1-compartment model. A direct render call that skipped resolution is
        # resolved here.
        resolved = resolve_buildable_template(rec)
        if resolved is not rec and (three_m_template(resolved)
                                    or resolved.get("topology_template") != "parent_metabolite"):
            return render_model_body(replace(artifacts, record=resolved), model_name=model_name,
                                     weight=weight, extra_params=extra_params)
        return render_model_body(replace(artifacts, record={**rec, "topology_template": "1C"}),
                                 model_name=model_name, weight=weight, extra_params=extra_params)
    if tmpl == "general_linear":
        return _render_general_linear(artifacts, model_name=model_name)
    return _render_mammillary(artifacts, model_name=model_name)


def _composite_is_populated(rec: dict) -> bool:
    """Does THIS record carry the numbers a parent→metabolite model needs (PK_3M_9C since
    PK_Parent_Metabolite was retired)?

    The composite has five core slots: CL and V for the parent, CL and V for the metabolite,
    and the formation rate. It is buildable when the PARENT's disposition is present — that is
    the half the plain metabolite model cannot express. The metabolite half is never the
    deciding factor: a record measured on the metabolite carries it (untagged or tagged), and
    a record measured on the parent can leave it to default with the reviewer told so. A
    formation rate alone does not make a composite buildable either — it is an input rate,
    and with no parent compartment there is nothing for it to drain.
    """
    params = rec.get("parameters") or []
    link = (rec.get("links") or [{}])[0]
    parent = str(link.get("from") or "").strip()
    measured = str(rec.get("measured_compound") or "").strip()
    if not parent:
        return False

    def _has_si(ids: set) -> bool:
        p = _bind_for_compound(params, ids, parent, measured)
        return p is not None and p.get("value_si") is not None

    return _has_si(_CL_IDS) and (_has_si(_VC_IDS) or _has_si(_VSS_IDS))


# ── Phase 2: parent + up to two metabolites (PK_3M_3C / PK_3M_9C) ──────────────
# Interpret's template_fit names the template (metabolite_topology.fit_template); the engineer
# builds it only when the record carries the numbers to fill it (metabolite_topology
# .completeness is empty) — otherwise the record keeps its previous template, exactly as
# before, rather than publishing a metabolite made of library defaults.
_3M_CLASS = {"parent_metabolite_hepatic": "PK_3M_3C", "parent_metabolite_central": "PK_3M_9C",
             # a record fitted before PK_Parent_Metabolite was retired (one metabolite formed
             # from central, 1-compartment each): the same model on PK_3M_9C
             "parent_metabolite": "PK_3M_9C"}
_VP2_IDS = {"Q77", "Q78"}
_ELIM_K_IDS = {"Q47", "Q51", "Q373"}
_VH_IDS, _QH_IDS = {"Q368"}, {"Q369"}
_CLFM_IDS, _CLMP_IDS, _KMP_IDS = {"Q370"}, {"Q371"}, {"Q372"}
# hepatic plasma flow when a hepatic-compartment paper does not report its exchange clearance
_DEFAULT_QH_SI = 90.0 / 1000.0 / 3600.0          # 90 L/h in m3/s


def _three_m_labels(rec: dict) -> dict:
    """{output variable: molecule name} for a PK_3M_* model — the legend of its plot."""
    links = rec.get("links") or []
    parent = next((l.get("from") for l in links if l.get("from")), None) \
        or rec.get("measured_compound") or "parent"
    out = {"C_central": str(parent)}
    for i, m in enumerate((rec.get("metabolites") or [])[:2], start=1):
        out[f"C_M{i}"] = str(m.get("name"))
    return out


def three_m_template(rec: dict) -> str | None:
    """The 3M template this record is BUILT with, or None (keep the previous template)."""
    from pharmacolib.pk import metabolite_topology as _mt
    t = (rec.get("template_fit") or {}).get("template")
    if t not in _3M_CLASS or rec.get("topology_template") in ("route_to_review",
                                                                 "manual_model_class"):
        return None
    return None if _mt.completeness(rec) else t


class _X:
    """A value in an emitted model: its typical number and, when a covariate model scales it,
    the Modelica expression that gives it. Arithmetic keeps both, so a formation clearance
    fm·CL or the remainder CL − Σ q1_m·1 stays an expression of the covariates instead of
    freezing at the typical subject. Without covariates it is just the number."""
    __slots__ = ("v", "e")

    def __init__(self, v, e=None):
        self.v, self.e = float(v), e

    @staticmethod
    def of(x):
        return x if isinstance(x, _X) else _X(x)

    def text(self) -> str:
        return self.e if self.e is not None else _num(self.v)

    def _t(self) -> str:                         # as an operand
        if self.e is not None:
            return f"({self.e})"
        return _num(self.v) if self.v >= 0 else f"({_num(self.v)})"

    def _op(self, o, f, sym, rev=False):
        o = _X.of(o)
        a, b = (o, self) if rev else (self, o)
        e = None if a.e is None and b.e is None else f"{a._t()}{sym}{b._t()}"
        return _X(f(a.v, b.v), e)

    def __mul__(self, o): return self._op(o, lambda a, b: a * b, "*")
    def __rmul__(self, o): return self._op(o, lambda a, b: a * b, "*", True)
    def __add__(self, o):
        if not isinstance(o, _X) and o == 0:     # sum()'s start value
            return self
        return self._op(o, lambda a, b: a + b, " + ")

    def __radd__(self, o):
        if not isinstance(o, _X) and o == 0:
            return self
        return self._op(o, lambda a, b: a + b, " + ", True)
    def __sub__(self, o): return self._op(o, lambda a, b: a - b, " - ")
    def __rsub__(self, o): return self._op(o, lambda a, b: a - b, " - ", True)
    def __truediv__(self, o): return self._op(o, lambda a, b: a / b, "/")
    def __float__(self): return self.v
    def __bool__(self): return bool(self.v)
    def __gt__(self, o): return self.v > float(o)
    def __lt__(self, o): return self.v < float(o)
    def __format__(self, spec): return format(self.v, spec)

    def floor0(self):
        """max(x, 0) — symbolic when x is."""
        return _X(max(self.v, 0.0), None if self.e is None else f"max({self.e}, 0)")


# (drug, stem, population) → where the rendered model's default dose came from, for the sim json
_LAST_DOSE_SOURCE: dict = {}
# (drug, stem, population) → how a missing peripheral volume was derived from Vss (deviation)
_LAST_VP_FROM_VSS: dict = {}
_LAST_3M_REFUSAL: dict[tuple, str] = {}


def _refuse(artifacts: ModelArtifacts, why: str):
    """_render_3m cannot map this record honestly: remember why (render_model_body puts it on
    the fallback model's card) and return None."""
    _LAST_3M_REFUSAL[(artifacts.drug, artifacts.stem, artifacts.population)] = why
    return None


def three_m_refusal(artifacts: ModelArtifacts) -> str | None:
    return _LAST_3M_REFUSAL.get((artifacts.drug, artifacts.stem, artifacts.population))


def _render_3m(artifacts: ModelArtifacts, *, model_name: str | None):
    """PK_3M_3C (hepatic / first-pass formation) or PK_3M_9C (formation from central).

    Returns (model_source, defaulted), or None when the record cannot be mapped honestly —
    the caller then falls back to the previous template. The mapping follows the library's
    own clopidogrel example: the parent's total clearance CL is split into formation
    clearances q1_m{i}1 = fm_i·CL and the rest, CL1 = CL − Σ q1_m{i}1; each metabolite gets its
    own V / Vp / Q / CL from the parameters tagged with it (compound_rows). A covariate effect
    (Q900 row) scales the parameter of its own compound tag — an untagged row the parent's,
    else the only parameter with that code; one that could belong to several (Jung_2024's
    fm effects, untagged, over two metabolites' fm) is not applied and is flagged."""
    rec = artifacts.record
    tmpl = three_m_template(rec)
    if not tmpl:
        return None
    hepatic = tmpl == "parent_metabolite_hepatic"
    base = _3M_CLASS[tmpl]
    params = rec.get("parameters") or []
    metabs = [m["name"] for m in rec.get("metabolites") or []][:2]
    mset = set(metabs)
    parent_ps = [p for p in params if p.get("compound") not in mset]

    def own(comp):
        return [p for p in params if p.get("compound") == comp]

    # covariate effects (Q900 rows with a structured form), resolved to ONE target parameter
    eff_rows = [r for r in params if r.get("parameter_id") == EQVAR_ID and r.get("form")]
    decls: list[str] = []
    cov_applied: list[str] = []
    cov_skipped: list[str] = []

    def _target(row):
        pid, tag = None, str(row.get("compound") or "")
        cands_all = []
        for pid in row.get("appears_in") or []:
            cands_all += [p for p in params if p.get("parameter_id") == pid
                          and _num_f(p.get("value_si")) is not None]
        if tag:
            c = [p for p in cands_all if p.get("compound") == tag]
        else:
            c = [p for p in cands_all if p.get("compound") not in mset] or cands_all
        return c[0] if len(c) == 1 else (None if c else False)

    targets: dict[int, list] = {}
    for r in eff_rows:
        t = _target(r)
        if t is None:
            cov_skipped.append(str(r.get("label_verbatim") or r.get("covariate")))
        elif t is not False:
            targets.setdefault(id(t), []).append(r)

    def si(p):
        if not p:
            return None
        v = _num_f(p.get("value_si"))
        if v is None and p.get("parameter_id") in _FM_IDS:
            # a fraction is dimensionless, so interpret leaves value_si empty by design — its
            # value IS the number (Jung_2024 fm1 = 0.125); a printed percentage is scaled
            v = _num_f(p.get("value"))
            if v is not None and (1.0 < v <= 100.0 or "%" in str(p.get("unit_verbatim") or "")):
                v = v / 100.0
        if v is None:
            return None
        rows = targets.get(id(p))
        if not rows:
            return _X(v)
        tag = str(p.get("compound") or "")
        ref = re.sub(r"\W+", "_", f"{p.get('parameter_id')}{'_' + tag if tag else ''}_ref")
        effs = [{"form": r.get("form"), "theta": r.get("value"), "covariate": r.get("covariate"),
                 "center": r.get("center"), "reference_category": r.get("reference_category", "")}
                for r in rows]
        cdecls, expr = _covariate_model(ref, p, effs)
        decls.append(f'  parameter Real {ref} = {_num(v)} "{p.get("label_verbatim") or ref} '
                     f'[SI]";')
        decls.extend(cdecls)
        cov_applied.extend(str(r.get("label_verbatim") or r.get("covariate")) for r in rows)
        return _X(v, expr)

    def first(ps, ids):
        return next((p for p in ps if p.get("parameter_id") in ids
                     and si(p) is not None), None)

    def allof(ps, ids):
        return [p for p in ps if p.get("parameter_id") in ids and si(p) is not None]

    defaulted: list[str] = []
    notes: list[str] = []
    mods: list[str] = []

    def put(name, value):
        if value is not None:
            mods.append(f"{name} = {_X.of(value).text()}")

    # ── parent ───────────────────────────────────────────────────────────────
    cl = si(first(parent_ps, _CL_IDS))
    vc = si(first(parent_ps, _VC_IDS))
    if cl is None and metabs and all(first(own(m), _CLFM_IDS) for m in metabs):
        # the parent is eliminated only by forming its metabolites (brexpiprazole
        # Frederiksen_2023_3: CL_BREX = CLM1 + CLM2), so its clearance is their sum
        cl = sum(si(first(own(m), _CLFM_IDS)) for m in metabs)
        notes.append("parent clearance = Σ formation clearances (no other elimination route)")
    vps = [si(p) for p in allof(parent_ps, _VP_IDS)]
    vp2 = si(first(parent_ps, _VP2_IDS))
    qs = [si(p) for p in allof(parent_ps, _Q_IDS)]
    if cl is None or vc is None:                 # no parent disposition → nothing to split
        return _refuse(artifacts, "the parent has no " + " and no ".join(
            n for n, v in (("clearance", cl), ("central volume", vc)) if v is None))
    if hepatic:
        vh = si(first(parent_ps, _VH_IDS))
        if vh is None:
            vh = vc
            notes.append("hepatic volume not reported separately — set equal to the central "
                         "volume (as Jung_2024 fixes Vc = VH)")
        put("Vd1", vh)
        put("Vd2", vc)
        put("Vd3", vps[0] if vps else None)
        qh = si(first(parent_ps, _QH_IDS))
        if qh is None:
            qh = _DEFAULT_QH_SI
            defaulted.append("q12/q21 (hepatic flow, 90 L/h)")
        put("q12", qh)
        put("q21", qh)
        if vps and qs:
            put("q23", qs[0])
            put("q32", qs[0])
        v_source = vh
    else:
        put("Vd1", vc)
        put("Vd2", vps[0] if vps else None)
        put("Vd3", vp2 if vp2 is not None else (vps[1] if len(vps) > 1 else None))
        if qs:
            put("q12", qs[0])
            put("q21", qs[0])
        if len(qs) > 1:
            put("q13", qs[1])
            put("q31", qs[1])
        v_source = vc

    # ── formation: one clearance per metabolite ─────────────────────────────────
    parent_fm = allof(parent_ps, _FM_IDS)
    # fm values that are not all fractions of CL (Jung_2024: fm1 is H4's share of fm2) combine
    # as the paper says — pk.fm_scheme read it; the builder only applies it
    nested = None
    if rec.get("fm_scheme"):
        nested = fm_scheme.fractions(rec, {})
    formation = []
    for i, m in enumerate(metabs, start=1):
        mine = own(m)
        q = si(first(mine, _CLFM_IDS))
        how = "CLfm"
        if q is None and nested and m in nested:
            q, how = cl * nested[m], (f"{rec['fm_scheme']['fractions'][m]} = "
                                      f"{nested[m]:.3g} of CL (the paper's fm scheme)")
        if q is None:
            fm = si(first(mine, _FM_IDS))
            if fm is None and len(metabs) == 1 and len(parent_fm) == 1:
                fm = si(parent_fm[0])
            if fm is not None:
                q, how = fm * cl, f"fm={fm:g} × CL"
        if q is None:
            k = si(first(mine, _KFM_IDS)) or (si(first(parent_ps, _KFM_IDS))
                                              if len(metabs) == 1 else None)
            if k is not None:
                q, how = k * v_source, "kfm × V"
        if q is None and len(metabs) == 1 and (
                first(mine, _CLM_IDS | _VM_IDS)
                or (first(mine, {"Q27"}) and not first(mine, _FM_IDS | _KFM_IDS | _CLFM_IDS))):
            # apparent metabolite parameters (CLm/F = CL/fm): fm is not identifiable, and the
            # reported metabolite values already absorb it — form the metabolite at CL. The
            # metabolite's own 'CLm/F' linked as CL/F (Q27, row_roles) is the same statement
            # (Balakirouchenane_2020: dabrafenib → hydroxy-dabrafenib, no fm in the model)
            q, how = cl, "fm not identifiable (CLm/F, Vm/F reported) — all of CL forms it"
        if q is None:                            # formation ambiguous — do not guess
            return _refuse(artifacts, f"formation of {m} is not quantified (no CLfm, fm, kfm)")
        formation.append(q)
        put(f"q1_m{i}1", q)
        notes.append(f"formation of {m}: {how}")
    if sum(formation) > cl * (1 + 1e-6):
        # e.g. Jung_2024's nested fm1 (a share OF fm2): the fms are not fractions of CL
        return _refuse(artifacts, f"the formation clearances ({float(sum(formation)):.3g} m3/s) "
                                  f"exceed the parent's clearance ({float(cl):.3g}) — nested or "
                                  f"non-additive fm")
    put("CL1", _X.of(cl - sum(formation)).floor0())

    # ── metabolites ─────────────────────────────────────────────────────────────
    for i, m in enumerate(metabs, start=1):
        mine = own(m)
        v1 = si(first(mine, _VC_IDS | _VM_IDS))
        vpm = [si(p) for p in allof(mine, _VP_IDS)]
        vpm2 = si(first(mine, _VP2_IDS))
        qm = [si(p) for p in allof(mine, _Q_IDS)]
        clm = si(first(mine, _CL_IDS | _CLM_IDS))
        if clm is None:
            k = si(first(mine, _ELIM_K_IDS))
            clm = k * v1 if (k is not None and v1) else None
        if v1 is None or clm is None:
            return _refuse(artifacts, f"{m} has no " + " and no ".join(
                n for n, v in (("central volume", v1), ("clearance", clm)) if v is None))
        put(f"Vd1m{i}", v1)
        put(f"CLm{i}", clm)
        if vpm and qm:
            put(f"Vd2m{i}", vpm[0])
            put(f"qm{i}1_m{i}2", qm[0])
            put(f"qm{i}2_m{i}1", qm[0])
        third = vpm2 if vpm2 is not None else (vpm[1] if len(vpm) > 1 else None)
        if third is not None and len(qm) > 1:
            if hepatic:                          # PK_3M_3C holds 2 compartments per metabolite
                return _refuse(artifacts, f"{m} has 3 compartments; PK_3M_3C holds 2")
            put(f"Vd3m{i}", third)
            put(f"qm{i}1_m{i}3", qm[1])
            put(f"qm{i}3_m{i}1", qm[1])
    if hepatic and metabs:
        back = si(first(own(metabs[0]), _CLMP_IDS))
        if back is None:
            k = si(first(own(metabs[0]), _KMP_IDS))
            v1 = si(first(own(metabs[0]), _VC_IDS | _VM_IDS))
            back = k * v1 if (k is not None and v1) else None
        put("qm11_1", back)

    # ── molar masses: C in mol/m3 too, and formation of MW_m/MW kg per kg converted ──────
    mw = molar_mass.kg_per_mol(rec, None, artifacts.drug)
    if mw > 0:
        put("MW", mw)
    for i, m in enumerate(metabs, start=1):
        mwm = molar_mass.kg_per_mol(rec, m, artifacts.drug)
        # unresolved = 0, stated explicitly: the template then neither reports this molecule
        # in mol/m3 nor converts its formation by molar mass (1 kg per kg)
        put(f"MW_m{i}", mwm if mwm > 0 else 0.0)
    missing = [m for m in metabs if not molar_mass.kg_per_mol(rec, m, artifacts.drug) > 0]
    if not mw > 0 or missing:
        notes.append("molar mass not resolved for "
                     + ", ".join((["the parent"] if not mw > 0 else []) + missing)
                     + " — set to 0: no molar concentration, formation converts mass 1:1")

    # ── input ─────────────────────────────────────────────────────────────────
    absorption = absorption_input(rec, first(parent_ps, _KA_IDS))
    enteral = absorption["enteral"] or hepatic
    # IV / parenteral when the paper says so (pk.doses) or the data has no absorption phase —
    # the templates' own IV source (infusionMass: parent central in PK_3M_9C, the hepatic
    # compartment in PK_3M_3C), no redeclare, so the model runs on the shared template FMU
    route = str((rec.get("doses") or {}).get("route") or "").lower()
    iv = route in ("iv", "intravenous", "infusion") or not enteral
    apparent = str(rec.get("parameterization", "")).startswith("apparent")
    if apparent or iv:
        mods.append("F = 1")
    else:
        ba = rec.get("bioavailability") or {}
        f_val = _num_f(ba.get("theta")) if ba.get("form") == "constant" else None
        if f_val is None and hepatic:
            # PK_3M_3C models first pass STRUCTURALLY: the dose is absorbed into the hepatic
            # compartment and the liver's extraction is its clearance there. A library oral F
            # on top would remove first pass twice (clopidogrel Jung_2024 had F = 0.9 for a
            # model that assumes complete absorption into the liver).
            notes.append("F = 1: first pass is the hepatic compartment (absorption complete, "
                         "no bioavailability reported)")
            f_val = 1.0
        if f_val is None:
            defaulted.append("F")
        mods.append(f"F = {_num(f_val if f_val is not None else _DEFAULT_F_ORAL)}")
    if not iv:
        ka = absorption["ka_si"]
        if ka is None:
            ka = _si_or_default(None, _DEFAULT_KA_PER_H / 3600.0, defaulted, "ka")
        mods.append(f"ka = {_num(ka)}")
        mods.append(f"Tlag = {_num(_si_or_default(first(parent_ps, _TLAG_IDS), _DEFAULT_TLAG_S, defaulted, 'Tlag'))}")
    # paper's dose → dose-power reference → WHO ATC DDD for the route → library default
    dose_mg, dose_src = doses.default_dose(rec, artifacts.drug, iv=iv)
    _LAST_DOSE_SOURCE[(artifacts.drug, artifacts.stem, artifacts.population)] = dose_src
    notes.append(f"dose {dose_mg:g} mg ({dose_src})")
    if iv:
        mods += ["adminMass = 0", f"infusionMass = {_num(dose_mg / 1e6)}", "infusionDuration = 600",
                 "adminCount = 1"]
    else:
        mods += ["adminDuration = 600", "adminCount = 1", f"adminMass = {_num(dose_mg / 1e6)}"]
    if cov_applied:
        applied = list(dict.fromkeys(cov_applied))
        notes.append(f"covariate effects applied ({len(applied)}): " + ", ".join(applied)
                     + " — typical subject by default")
    if cov_skipped:
        notes.append("covariate effects NOT applied (target parameter ambiguous): "
                     + ", ".join(dict.fromkeys(cov_skipped)))

    result_var = result_var_for(rec)
    name = model_name or pk_model_id(artifacts.drug, artifacts.stem,
                                     artifacts.population or "unspecified")
    card = _model_card(rec, artifacts.drug, artifacts.stem,
                       artifacts.population or "unspecified", defaulted, result_var,
                       input_model=f"{base}: " + "; ".join(
                           [("IV / parenteral into the parent central compartment"
                             + (" (bypasses the liver)" if hepatic else "")) if iv
                            else (absorption["reason"] or ("oral via hepatic compartment"
                                                           if hepatic else "oral"))] + notes))
    mod_block = ",\n    ".join(mods)
    decl_block = "".join(d + "\n" for d in dict.fromkeys(decls))   # a shared covariate once
    mo = (
        f"// parent + metabolites ({', '.join(metabs)}): {base} — "
        f"{(rec.get('template_fit') or {}).get('reason', '')}\n"
        f"model {name}\n"
        f"{decl_block}"
        f"  extends {_BASE_PACKAGE}.{base}(\n    {mod_block}\n  );\n\n"
        f'  annotation (Documentation(info = "{card}"),\n'
        f"    experiment(StartTime = 0, StopTime = {_exp_stop(rec)}, Tolerance = 1e-9, Interval = 1));\n"
        f"end {name};\n"
    )
    return mo, defaulted


def _render_general_linear(artifacts: ModelArtifacts, *, model_name: str | None) -> tuple[str, list[str]]:
    """I1 — 4C+/non-central linear disposition via PK_General_Linear. Matches the library
    signature: V[nComp], CLelim[nComp] (central elimination), and a directed edge list
    edge[nEdge,2]={from,to} with per-edge CLedge[nEdge]. Central↔peripheral transfers are
    emitted as bidirectional edges with clearance Qj; the topology is flagged for reviewer
    confirmation (non-mammillary edges can't be inferred from disposition params alone).

    The dose is the mammillary emitter's: the same depot decision (absorption_input), F, dose
    (doses.default_dose), ka and Tlag. An enteral record redeclares the class's replaceable
    `dose` as Sources.PeriodicDose_Enteral, as PK_2C_enteral does. Without them the model ran
    on the class defaults — 100 mg straight into central — while its SBML/CellML/MATLAB dosed
    the paper's amount through a depot: all 21 drug models failed the format consistency
    check, by exactly the dose ratio when dosed into central (cilazapril 2.5 mg: −97.5 %)."""
    rec = artifacts.record
    drug = artifacts.drug
    population = artifacts.population or "unspecified"
    params_list = rec.get("parameters", [])
    measured = rec.get("measured_compound")
    defaulted: list[str] = []

    cl_ids, vc_ids, ka_ids = _disposition_ids(rec)
    cl = _first_by_tiers(params_list, cl_ids, measured, measured=measured)
    cl_si = _si_or_default(cl, 1e-7, defaulted, "CLelim[central]")
    vols = [_num_f((_first_by_tiers(params_list, vc_ids, measured, measured=measured) or {}).get("value_si")) or 1e-3]
    vols += [_num_f(p.get("value_si")) or 1e-3 for p in _all_by_ids(params_list, _VP_IDS, measured)]
    qs = [_num_f(p.get("value_si")) for p in _all_by_ids(params_list, _Q_IDS, measured)]
    n = len(vols)

    clelim = [cl_si] + [0.0] * (n - 1)          # elimination from the central compartment
    edges, cledge = [], []                       # bidirectional central(1)↔peripheral(j+1)
    for j in range(1, n):
        q = qs[j - 1] if j - 1 < len(qs) else None
        if q is None:
            defaulted.append(f"Q{j}")
            q = 0.0
        edges += [(1, j + 1), (j + 1, 1)]
        cledge += [q, q]

    def _vec(xs):
        # An EMPTY array literal is written fill(0.0, 0), not {}. "{}" is not valid Modelica
        # ("Empty array constructors are not valid in Modelica") and the file then fails to
        # parse at all — no simulation, no MATLAB/SBML/CellML, no FMU. A general-linear model
        # with no inter-compartmental edges hits this: nEdge = 0 leaves CLedge empty, and
        # `edge` next to it already had the same guard as fill(0,0,2).
        if not xs:
            return "fill(0.0, 0)"
        return "{" + ", ".join(_num(x) for x in xs) + "}"

    edge_lit = "{" + ", ".join(f"{{{a}, {b}}}" for a, b in edges) + "}" if edges else "fill(0,0,2)"
    dose_mods = _general_linear_dose(artifacts, params_list, measured, ka_ids, defaulted)
    result_var = "C_central"
    name = model_name or pk_model_id(drug, artifacts.stem, population)
    card = _model_card(rec, drug, artifacts.stem, population, defaulted, result_var)
    mo = (
        f"// general-linear ({n} compartments) — non-mammillary/4C+; central↔peripheral\n"
        f"// edges with clearance Qj; topology flagged for reviewer confirmation.\n"
        f"model {name}\n"
        f"  extends {_BASE_PACKAGE}.PK_General_Linear(\n"
        f"    nComp = {n}, centralIdx = 1,\n"
        f"    V = {_vec(vols)},\n    CLelim = {_vec(clelim)},\n"
        f"    nEdge = {len(edges)},\n    edge = {edge_lit},\n    CLedge = {_vec(cledge)},\n"
        + "".join(f"    {m},\n" for m in dose_mods[:-1]) + f"    {dose_mods[-1]}\n  );\n\n"
        f'  annotation (Documentation(info = "{card}"),\n'
        f"    experiment(StartTime = 0, StopTime = {_exp_stop(rec)}, Tolerance = 1e-9, Interval = 1));\n"
        f"end {name};\n"
    )
    return mo, defaulted


def _general_linear_dose(artifacts: ModelArtifacts, params_list: list, measured, ka_ids,
                         defaulted: list[str]) -> list[str]:
    """The dose modifications of a PK_General_Linear model, decided as _render_mammillary
    decides them: F (apparent → 1; enteral → the constant bioavailability, else 0.9 defaulted),
    one 600 s administration of doses.default_dose, and for an enteral record the class's
    `dose` redeclared as Sources.PeriodicDose_Enteral with ka and Tlag."""
    rec = artifacts.record
    ka_p = _first_by_tiers(params_list, ka_ids, measured, measured=measured)
    absorption = absorption_input(rec, ka_p)
    is_enteral = absorption["enteral"]
    if str(rec.get("parameterization", "")).startswith("apparent") or not is_enteral:
        f_mod = "F = 1"
    else:
        ba = rec.get("bioavailability") or {}
        f_val = _num_f(ba.get("theta")) if ba.get("form") == "constant" else None
        f_mod = f"F = {_num(f_val)}" if f_val is not None else "F = 0.9"
        if f_val is None:
            defaulted.append("F")
    dose_mg, dose_src = doses.default_dose(rec, artifacts.drug, iv=not is_enteral)
    _LAST_DOSE_SOURCE[(artifacts.drug, artifacts.stem, artifacts.population)] = dose_src
    mods = [f_mod, f"adminMass = {_num(dose_mg / 1e6)}", "adminDuration = 600", "adminCount = 1"]
    if is_enteral:
        ka_val = absorption["ka_si"] if absorption["ka_si"] is not None else \
            _si_or_default(None, _DEFAULT_KA_PER_H / 3600.0, defaulted, "ka")
        tlag_val = _si_or_default(_first_by_ids(params_list, _TLAG_IDS, measured), _DEFAULT_TLAG_S,
                                  defaulted, "Tlag")
        # A redeclaration REPLACES the declaration's modifiers: without the schedule restated
        # here the depot ran on PeriodicDose_Enteral's own defaults (its adminMass, a dose every
        # 8 h) — the curve climbed to the end of the run. These are the class's own bindings.
        mods.append(f"redeclare {_LIB_ROOT}.Sources.PeriodicDose_Enteral dose("
                    "adminPeriod = adminPeriod, adminMass = adminMass, doseCount = adminCount, "
                    "adminDuration = adminDuration, F = F, firstAdminTime = adminTime, "
                    f"ka = {_num(ka_val)}, Tlag = {_num(tlag_val)})")
    return mods


def _render_retention(artifacts: ModelArtifacts, *, model_name: str | None) -> tuple[str, list[str]]:
    """A retention function R(t) = Σ A_i·exp(-ln2·t/Tb_i) on TK_Retention.

    The pools come from retention.fit — the same reading validate judged. A pool whose share
    or rate the paper did not give is DEFAULTED under the names A[i] / Tb[i], which are core
    names (_CORE_DEFAULT_NAMES), so such a model is quarantined like a compartmental model on a
    stand-in clearance — never shipped as if the paper had said it.
    """
    rec = artifacts.record
    drug = artifacts.drug
    population = artifacts.population or "unspecified"
    fit = retention.fit(rec)
    defaulted: list[str] = []
    n = max(1, fit["n_pool"])
    A = list(fit["A"]) if fit["A"] and len(fit["A"]) == n else None
    if A is None:
        A = [1.0 / n] * n
        defaulted += [f"A[{i}]" for i in range(1, n + 1)]
    tb = []
    for i in range(n):
        t = fit["Tb_s"][i] if i < len(fit["Tb_s"]) else None
        if not t:
            defaulted.append(f"Tb[{i + 1}]")
            t = 86400.0
        tb.append(t)
    mods = [f"nPool = {n}",
            "A = {" + ", ".join(_num(a) for a in A) + "}",
            "Tb = {" + ", ".join(_num(t) for t in tb) + "}"]
    mm = molar_mass.kg_per_mol(rec, rec.get("measured_compound"), drug)
    if mm > 0:
        mods.append(f"MM = {_num(mm)}")
    # R(t) does not depend on the dose; the burden does. Same dose sources as every template.
    dose_mg, dose_src = doses.default_dose(rec, drug, iv=True)
    _LAST_DOSE_SOURCE[(artifacts.drug, artifacts.stem, artifacts.population)] = dose_src
    mods += [f"adminMass = {_num(dose_mg / 1e6)}", "adminDuration = 600", "adminCount = 1"]
    result_var = _TEMPLATE_RESULT_VAR[retention.TOPOLOGY]
    name = model_name or pk_model_id(drug, artifacts.stem, population)
    card = _model_card(rec, drug, artifacts.stem, population, defaulted, result_var,
                       input_model=f"retention, {n} pool(s): {fit['basis'] or 'shares defaulted'}")
    stop = _exp_stop(rec)
    body = ",\n    ".join(mods)
    mo = (
        f"// retention function ({n} pool(s)) — R(t) = sum A_i exp(-ln2 t / Tb_i); burden, not\n"
        f"// concentration: the paper reports phases, no volume and no clearance.\n"
        f"model {name}\n"
        f"  extends {_BASE_PACKAGE}.TK_Retention(\n    {body}\n  );\n\n"
        f'  annotation (Documentation(info = "{card}"),\n'
        f"    experiment(StartTime = 0, StopTime = {stop}, Tolerance = 1e-9, "
        f"Interval = {_num(max(1.0, stop / 500.0))}));\n"
        f"end {name};\n"
    )
    return mo, defaulted


def _render_mammillary(artifacts: ModelArtifacts, *, model_name: str | None) -> tuple[str, list[str]]:
    """1C/2C/3C mammillary model from an interpret() record (I1 default path)."""
    rec = artifacts.record
    drug = artifacts.drug
    population = artifacts.population or "unspecified"
    params_list = rec.get("parameters", [])
    measured = rec.get("measured_compound")
    apparent = str(rec.get("parameterization", "")).startswith("apparent")
    n_comp, _topology_note = mammillary_compartments(rec)

    # route/enteral: an absorption (ka) parameter ⇒ enteral (depot) model. For a
    # metabolite-measured record the FORMATION rate plays that role — the metabolite appears
    # in its compartment at the rate it is formed, so a first-order input reproduces its
    # curve. Only valid while formation is fast relative to the metabolite's own elimination;
    # the guard below says so when it is not.
    _cl_ids, _vc_ids, ka_ids = _disposition_ids(rec)
    ka_p = _first_by_tiers(params_list, ka_ids, measured, measured=measured)
    absorption = absorption_input(rec, ka_p)
    is_enteral = absorption["enteral"]
    base_class = f"PK_{n_comp}C" + ("_enteral" if is_enteral else "")

    defaulted: list[str] = []
    decls: list[str] = []          # model-level parameter declarations (covariates, refs)
    mods: list[str] = [f"weight = {_num(70.0)}"]

    # F4 — apparent invariant: F=1, Fm=1, no molar correction. Mechanistic → real F.
    if apparent:
        mods.append("F = 1")
    elif is_enteral:
        ba = rec.get("bioavailability") or {}
        f_val = _num_f(ba.get("theta")) if ba.get("form") == "constant" else None
        mods.append(f"F = {_num(f_val)}" if f_val is not None else "F = 0.9")
        if f_val is None:
            defaulted.append("F")
    else:
        mods.append("F = 1")

    def _emit(param, ids, mod_name, ref_name, default_si, unit):
        """Emit one structural parameter: value_si ref + covariate model → extends modification.

        *ids* is a tuple of id-sets in preference order (see _disposition_ids), so a
        metabolite-measured record takes CLm/F and Vm/F ahead of a parent CL/F that a review
        gap-fill supplied.
        """
        p = _first_by_tiers(params_list, ids, measured, measured=measured)
        val = _si_or_default(p, default_si, defaulted, mod_name)
        decls.append(f'  parameter Real {ref_name} = {_num(val)} "{mod_name} [{unit}]";')
        effs = _eqvar_effects(params_list, p.get("parameter_id")) if p else []
        if p and effs:
            cov_decls, expr = _covariate_model(ref_name, p, effs)   # F2
            decls.extend(cov_decls)
            mods.append(f"{mod_name} = {expr}")
        else:
            mods.append(f"{mod_name} = {ref_name}")

    _cl_tiers, _vc_tiers, _ = _disposition_ids(rec)
    _emit(None, _cl_tiers, "Cl", "Cl_ref", 1e-7, "m3/s")
    _emit(None, _vc_tiers, "Vd", "Vd_ref", 1e-3, "m3")
    mods += ["adminDuration = 600", "adminCount = 1"]
    mm = molar_mass.kg_per_mol(rec, measured, drug)
    if mm > 0:                                   # 0 = not supplied: C_molar stays 0
        mods.append(f"MM = {_num(mm)}")
    # paper's dose → dose-power reference → WHO ATC DDD for the route → library default
    dose_mg, dose_src = doses.default_dose(rec, drug, iv=not is_enteral)
    _LAST_DOSE_SOURCE[(artifacts.drug, artifacts.stem, artifacts.population)] = dose_src
    mods.append(f"adminMass = {_num(dose_mg / 1e6)}")

    if is_enteral:
        if absorption["ka_si"] is not None:
            ka_val = absorption["ka_si"]
        else:
            ka_val = _si_or_default(None, _DEFAULT_KA_PER_H / 3600.0, defaulted, "ka")
        mods.append(f"ka = {_num(ka_val)}")
        tlag_p = _first_by_ids(params_list, _TLAG_IDS, measured)
        tlag_val = _si_or_default(tlag_p, _DEFAULT_TLAG_S, defaulted, "Tlag")
        mods.append(f"Tlag = {_num(tlag_val)}")

    # F3 — 2C/3C: peripheral compartment j exchanges with central through the template's
    # TransferFirstOrderNonSym, qm = C_central*CLa - C_peripheral*CLb, and CLa/CLb — the
    # template's k1(j+1)/k(j+1)1, declared as clearances (VolumeFlowRate, l/min) — are
    # CLEARANCES: k1(j+1) = k(j+1)1 = Qj [m3/s], and the peripheral volume is Vpj (Vdp, Vdp2).
    # Emitting the micro-constants Qj/Vc and Qj/Vpj [1/s] here, with Vdp left at the template's
    # 0.9 L/kg, made every 2C/3C model's distribution wrong: tolvaptan Van2013's Cmax came out
    # 7.8 % below the paper's Q/Vp (and the SBML/CellML/MATLAB exports, which use them).
    # Qj/Vpj are paired in record order across all Q/Vp variants.
    if n_comp >= 2:
        qs = _all_by_ids(params_list, _Q_IDS, measured)
        vps = _all_by_ids(params_list, _VP_IDS, measured)
        if n_comp == 2 and not vps:
            vps = _all_by_ids(params_list, _VP2_IDS, measured)     # the lone V3 (see above)
        if n_comp >= 3 and len(vps) < 2:
            # the deep compartment's volume is reported as Vp2/V3 (Q77/Q78), not a second Vp
            vps = vps[:1] + _all_by_ids(params_list, _VP2_IDS, measured)
            if not vps[:1]:
                vps = [{}] + vps
        vp_vals = [_num_f(vps[j - 1].get("value_si")) if j - 1 < len(vps) else None
                   for j in range(1, n_comp)]
        derived = vp_from_vss(params_list, measured, _vc_tiers, vp_vals)
        _key = (artifacts.drug, artifacts.stem, artifacts.population)
        _LAST_VP_FROM_VSS.pop(_key, None)
        if derived:
            vp_vals[derived[0]] = derived[1]
            _LAST_VP_FROM_VSS[_key] = derived[2]
        for j in range(1, n_comp):                     # peripheral j → compartment j+1
            q_si = _num_f(qs[j - 1].get("value_si")) if j - 1 < len(qs) else None
            vp_si = vp_vals[j - 1]
            kf, kr, vname = f"k1{j + 1}", f"k{j + 1}1", ("Vdp" if j == 1 else f"Vdp{j}")
            if q_si is not None and q_si > 0:
                mods.append(f"{kf} = {_num(q_si)}")
                mods.append(f"{kr} = {_num(q_si)}")
            else:
                defaulted += [kf, kr]
            if vp_si is not None and vp_si > 0:
                mods.append(f"{vname} = {_num(vp_si)}")
            else:
                defaulted.append(vname)

    result_var = result_var_for(rec)
    name = model_name or pk_model_id(drug, artifacts.stem, population)
    card = _model_card(rec, drug, artifacts.stem, population, defaulted, result_var,
                       input_model=(f"{base_class}: {absorption['reason']}"
                                    + (f"; {absorption['approximated']}"
                                       if absorption["approximated"] else "")
                                    if is_enteral else f"{base_class}: IV (no input phase)"))
    # global de-dup: a covariate (e.g. weight) shared across parameters is declared once
    seen, uniq = set(), []
    for d in decls:
        if d not in seen:
            seen.add(d)
            uniq.append(d)
    decl_block = ("\n".join(uniq) + "\n") if uniq else ""
    mod_block = ",\n    ".join(mods)
    mo = (
        f"model {name}\n"
        f"{decl_block}"
        f"  extends {_BASE_PACKAGE}.{base_class}(\n    {mod_block}\n  );\n\n"
        f'  annotation (Documentation(info = "{card}"),\n'
        f"    experiment(StartTime = 0, StopTime = {_exp_stop(rec)}, Tolerance = 1e-9, Interval = 1));\n"
        f"end {name};\n"
    )
    return mo, defaulted


def convert_to_modelica(artifacts: ModelArtifacts, *, models_dir: Path,
                        package: str = "",
                        weight: float = 70.0) -> Path:
    """Convert one population-PK record into a standalone Modelica .mo file at
    models_dir/{stem}__{population}.mo (top-level by default — package="" → no
    `within` — so it loads alongside the Pharmacolibrary library; pass package= to
    nest it). Thin wrapper around render_model_body(); the templating is deterministic —
    no LLM is involved anywhere in the engineer (O4)."""
    body, defaulted = render_model_body(artifacts, weight=weight)
    artifacts.defaulted = defaulted        # kept for the deviation report (I7)
    within_line = f"within {package};\n\n" if package else ""
    out_path = _mo_path(models_dir, artifacts.drug, artifacts.stem,
                        artifacts.population or "unspecified")
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(within_line + body, encoding="utf-8")
    # Emit a standalone OMPython runner next to top-level models (the engineer_agent
    # path uses package=""): simulate 0..24h -> {stem}.png/.csv/.json of central.C.
    if not package:
        try:
            _write_modelica_runner(out_path)
        except Exception as e:
            print(f"[engineer_agent]   WARNING: runner emit failed for {out_path.name}: {e}")
    return out_path


# Default simulation horizon and resolution (1 day, ~500 output points — matches
# the test/python_run_modelica/PK_3C_FentanylIV.py sample: 86400 / 173.146 ≈ 499).
_SIM_STOP_TIME = 86400.0
# ── how long to simulate ──────────────────────────────────────────────────────
#
# One day was the horizon for every model, which is right for ibuprofen and absurd for a
# weekly GLP-1 analogue: semaglutide Carlsson_2018 has CL/F 0.048 L/h and V/F 12.5 L, a
# terminal half-life of about 7.5 DAYS, so 24 h shows the absorption limb and nothing else.
# A monoclonal antibody is worse again.
#
# The horizon a reader wants is the study's own observation window — how long the paper
# actually followed the drug. That is a property of the PAPER, and capturing it belongs in
# the scholar (see `study_design.duration_s`, read here when present). Until a record carries
# it, the horizon is DERIVED from the model the record already defines, which needs no
# reading at all: absorption (3/ka) plus the dosing course plus five terminal half-lives —
# 5·t½ leaves under 4 % of the dose in the body, so the curve is visibly complete.
_HORIZON_MIN_S = 86400.0          # never shorter than the old default
_HORIZON_MAX_S = 180 * 86400.0    # and never longer than half a year


def _terminal_half_life_s(rec: dict) -> float | None:
    """The record's terminal half-life in seconds: as reported when the paper gives one,
    else ln2·V/CL for the central compartment (a 1C reading; for 2C/3C this is the
    DISTRIBUTION half-life and therefore an under-estimate, which the +5·t½ margin covers)."""
    if str(rec.get("topology_template") or "") == retention.TOPOLOGY:
        # the slowest pool sets the horizon; the record's 'terminal' half-life can be the fast
        # phase's (Jo_2024's t1/2z 0.30 d is λ1's)
        tbs = [t for t in retention.fit(rec)["Tb_s"] if t]
        if tbs:
            return float(max(tbs))
    params = rec.get("parameters") or []
    measured = rec.get("measured_compound")
    rep = _first_by_ids(params, {"Q57", "Q60"}, measured) or _first_by_ids(params, {"Q57", "Q60"})
    t = _num_f(rep.get("value_si")) if rep else None
    if t and t > 0:
        return float(t)
    cl_tiers, v_tiers, _ = _disposition_ids(rec)
    cl = _first_by_tiers(params, cl_tiers, measured, measured=measured)
    v = _first_by_tiers(params, v_tiers, measured, measured=measured)
    cl_si = _num_f(cl.get("value_si")) if cl else None
    v_si = _num_f(v.get("value_si")) if v else None
    if cl_si and v_si and cl_si > 0 and v_si > 0:
        return math.log(2) * v_si / cl_si
    return None


def _tidy_horizon(seconds: float) -> float:
    """Round up to a horizon a person would choose: whole hours, then days, then weeks."""
    if seconds <= 48 * 3600:
        return math.ceil(seconds / 3600.0) * 3600.0
    if seconds <= 21 * 86400:
        return math.ceil(seconds / 86400.0) * 86400.0
    return math.ceil(seconds / (7 * 86400.0)) * 7 * 86400.0


def _exp_stop(rec: dict) -> int:
    """The StopTime for a model's `experiment` annotation — the record's own horizon, so a
    reader who opens the .mo in OMEdit and presses Simulate sees the whole curve."""
    return int(round(simulation_horizon(rec)[0]))


def simulation_horizon(rec: dict) -> tuple[float, str]:
    """(stop_time_s, basis) for one record. basis: reported | derived | default.

    'reported' is the study's own follow-up, when the scholar has captured it; 'derived' is
    absorption + dosing course + 5 terminal half-lives; 'default' is the historical one day,
    used when the record defines neither.
    """
    design = rec.get("study_design") or {}
    reported = _num_f(design.get("duration_s"))
    if reported and reported > 0:
        return min(max(float(reported), _HORIZON_MIN_S), _HORIZON_MAX_S), "reported"
    half = _terminal_half_life_s(rec)
    if not half:
        return _SIM_STOP_TIME, "default"
    params = rec.get("parameters") or []
    measured = rec.get("measured_compound")
    ka_p = _first_by_ids(params, _KA_IDS, measured)
    ka_si = _num_f(ka_p.get("value_si")) if ka_p else None
    absorb = (3.0 / ka_si) if ka_si and ka_si > 0 else 0.0
    span = absorb + 5.0 * half
    return min(max(_tidy_horizon(span), _HORIZON_MIN_S), _HORIZON_MAX_S), "derived"

_SIM_POINTS = 500
_SIM_TOLERANCE = 1e-6
# Plasma-concentration variable to read from the solution. The generated models
# extend Pharmacokinetic.Models.PK_nC, whose central compartment exposes central.C
# (same as the fentanyl sample). Override via result_var / --result-var if a base
# class names it differently.
_SIM_RESULT_VAR = "C_central"


def _model_name_from_mo(mo_path: Path) -> str:
    """Read the `model <Name>` identifier from a .mo file."""
    for line in mo_path.read_text(encoding="utf-8").splitlines():
        m = re.match(r"\s*model\s+(\w+)", line)
        if m:
            return m.group(1)
    raise ValueError(f"no `model <name>` declaration found in {mo_path}")


# The Pharmacolibrary checkout is the one library the generated models are compiled against. It is
# found through paths.modelica_library_paths(): env PHARMACOLIBRARY_MO, then "modelica_library" in
# pharmacolibrary.local.json, then a checkout under ~/Projects or next to this repository.


def _default_libraries() -> list[str]:
    """Modelica library package.mo paths needed to resolve the model's base class.

    The generated models extend Pharmacokinetic.Models.PK_nC, so the library providing that
    must be on this list or the model will not compile. See paths.modelica_library_paths for
    where it is looked up; empty when it is nowhere."""
    return paths.modelica_library_paths()


# OpenModelica in a container, for a machine with no omc/OMPython of its own: PK_OMC_DOCKER names
# the image (e.g. openmodelica/openmodelica:v1.26.3-gui); engineer_agent_set --omc-docker sets it.
OMC_DOCKER_ENV = "PK_OMC_DOCKER"
OMC_DOCKER_TIMEOUT = 900   # s per model: compile + simulate


def _omc_docker_image() -> str | None:
    return os.environ.get(OMC_DOCKER_ENV, "").strip() or None


def _simulate_docker(image: str, mo_path: Path, model_name: str, libraries: list[str], *,
                     start_time: float, stop_time: float, points: int, tolerance: float,
                     variables: list[str]) -> tuple[list[float], dict[str, list[float]]]:
    """Compile and simulate one model with omc in `image`: a .mos script in a temporary build
    directory (the .c/.o/executable never reach the KB), the model, the libraries and the
    user's ~/.openmodelica (MSL and the other `uses` libraries) bind-mounted read-only at their
    own paths, run as the invoking user. Returns time and each of `variables` from the CSV."""
    import csv
    import shutil
    import subprocess
    import tempfile
    q = lambda s: '"' + str(s).replace("\\", "/").replace('"', '\\"') + '"'
    with tempfile.TemporaryDirectory(prefix="pk_omc_") as build:
        script = [f"loadFile({q(lib)}); getErrorString();" for lib in libraries]
        script += [f"loadFile({q(mo_path)}); getErrorString();",
                   f"simulate({model_name}, startTime={start_time!r}, stopTime={stop_time!r}, "
                   f"numberOfIntervals={max(points - 1, 1)}, tolerance={tolerance!r}, "
                   f'outputFormat="csv"); getErrorString();']
        (Path(build) / "run.mos").write_text("\n".join(script) + "\n", encoding="utf-8")
        mounts = {Path(build): False, mo_path.parent: True,
                  **{Path(lib).resolve().parent: True for lib in libraries}}
        om_home = Path.home() / ".openmodelica"
        if om_home.is_dir():
            mounts[om_home] = True
        cmd = [shutil.which("docker") or "docker", "run", "--rm",
               "--user", f"{os.getuid()}:{os.getgid()}", "-e", f"HOME={Path.home()}",
               "-w", build]
        for src, ro in mounts.items():
            cmd += ["--mount", f"type=bind,src={src},dst={src}" + (",readonly" if ro else "")]
        cmd += [image, "omc", "run.mos"]
        out = subprocess.run(cmd, capture_output=True, text=True, timeout=OMC_DOCKER_TIMEOUT)
        res = Path(build) / f"{model_name}_res.csv"
        if not res.is_file():
            detail = " ".join((out.stdout + out.stderr).split())[-1500:]
            raise RuntimeError(f"omc in {image} produced no result for {model_name}: {detail}")
        with res.open(newline="", encoding="utf-8") as f:
            rows = list(csv.reader(f))
    head, data = rows[0], rows[1:]
    col = {name: i for i, name in enumerate(head)}
    missing = [v for v in ["time", *variables] if v not in col]
    if missing:
        raise RuntimeError(f"omc result for {model_name} lacks {missing}")
    cols = {v: [float(r[col[v]]) for r in data] for v in variables}
    return [float(r[col["time"]]) for r in data], cols


_MODELICA_RUNNER_PY = '''\
#!/usr/bin/env python3
"""Run {name}.mo with OpenModelica/OMPython over 0..{stop:g}s (= {hours:g} h) and write
results of the central-compartment concentration ({result_var}).

Headless-friendly: writes {name}.png, {name}.csv (time_s, central_conc) and {name}.json
next to this script (no interactive window). Requires OpenModelica + `pip install OMPython`.
The model's base-class library (Pharmacolibrary) must be on the PHARMACOLIBRARY_MO env
var (os.pathsep-separated) or edited into LIBS below.
"""
import json
import os

import matplotlib
matplotlib.use("Agg")                 # non-interactive backend: render straight to PNG
import matplotlib.pyplot as plt
from OMPython import ModelicaSystem

HERE   = os.path.dirname(os.path.abspath(__file__))
BASE   = os.path.join(HERE, "{name}")
MODEL  = "{model_name}"
RESULT = "{result_var}"
STOP   = {stop:g}
POINTS = {points}

LIBS = [p for p in os.environ.get("PHARMACOLIBRARY_MO", "{default_libs}").split(os.pathsep) if p]
if not LIBS:
    print("WARNING: no Modelica library on PHARMACOLIBRARY_MO — the base class may not resolve")

# OpenModelica compiles into the cwd; run inside this script's dir to contain artifacts.
cwd = os.getcwd()
try:
    os.chdir(HERE)
    mod = ModelicaSystem(BASE + ".mo", MODEL, LIBS or None)
    step = STOP / max(POINTS - 1, 1)
    mod.simulate(simargs={{"startTime": 0, "stopTime": STOP, "stepSize": step, "tolerance": 1e-6}})
    t = [float(x) for x in mod.getSolutions("time")[0]]
    C = [float(x) for x in mod.getSolutions(RESULT)[0]]
finally:
    os.chdir(cwd)

with open(BASE + ".csv", "w") as f:
    f.write("time_s,central_conc\\n")
    for ti, ci in zip(t, C):
        f.write("%r,%r\\n" % (ti, ci))
with open(BASE + ".json", "w") as f:
    json.dump({{"model": MODEL, "variable": RESULT, "stop_time_s": STOP,
               "time_s": t, "central_concentration": C}}, f, indent=2)

plt.figure()
plt.plot([ti / 3600.0 for ti in t], C, linewidth=1.5)   # x axis in hours
plt.xlabel("time [h]"); plt.ylabel("central concentration (%s)" % RESULT)
plt.title(MODEL); plt.grid(True); plt.tight_layout()
plt.savefig(BASE + ".png", dpi=150)
print("wrote %s.csv, %s.json, %s.png" % (BASE, BASE, BASE))
'''


def _write_modelica_runner(mo_path: Path, *, result_var: str = _SIM_RESULT_VAR,
                           stop_time: float = _SIM_STOP_TIME,
                           points: int = _SIM_POINTS) -> Path:
    """Emit run_{stem}.py next to a top-level model .mo — an OMPython script that
    simulates it (0..stop_time) and writes {stem}.png/.csv/.json of the central
    concentration. The library list defaults to PHARMACOLIBRARY_MO at run time (with the
    generation-time value baked in as a fallback)."""
    model_name = _model_name_from_mo(mo_path)
    run_path = mo_path.parent / f"run_{mo_path.stem}.py"
    run_path.write_text(_MODELICA_RUNNER_PY.format(
        name=mo_path.stem, model_name=model_name, result_var=result_var,
        stop=stop_time, hours=stop_time / 3600.0, points=points,
        default_libs="",             # the script's own PHARMACOLIBRARY_MO; no path of this machine
    ), encoding="utf-8")
    return run_path


def simulate_in_modelica(
    artifacts: ModelArtifacts, *,
    libraries: list[str] | None = None,
    result_var: str = _SIM_RESULT_VAR,
    start_time: float = 0.0,
    stop_time: float = _SIM_STOP_TIME,
    points: int = _SIM_POINTS,
    tolerance: float = _SIM_TOLERANCE,
    sim_dir: Path | None = None,
    make_plot: bool = True,
) -> Path:
    """Simulate the Modelica model at artifacts.modelica_path over [start_time,
    stop_time] (default 0..86400 s = 1 day) and write the concentration time course
    to sim_dir/{stem}__{population}.json (+ .png).

    Generalised from test/python_run_modelica/PK_3C_FentanylIV.py: drives OpenModelica
    via OMPython.ModelicaSystem, reads "time" and *result_var*, dumps a
    {"series": {"name", "variable", "points": [{"x","y"}, ...]}} JSON and a matplotlib
    PNG. Returns the JSON path (also set as artifacts.sim_result_path).

    Requires OpenModelica + OMPython, and the Modelica library providing the model's
    base class on *libraries* (or env PHARMACOLIBRARY_MO).
    """
    mo_path = artifacts.modelica_path
    if mo_path is None or not Path(mo_path).is_file():
        raise FileNotFoundError(f"no Modelica model to simulate for {artifacts.stem}::{artifacts.population}")
    mo_path = Path(mo_path).resolve()

    image = _omc_docker_image()
    if image is None:
        try:
            from OMPython import ModelicaSystem
        except ImportError as e:
            raise RuntimeError(
                "OMPython not available — install OpenModelica and `pip install OMPython`, or "
                f"set {OMC_DOCKER_ENV} to an OpenModelica image, to run simulate_in_modelica()"
            ) from e

    libraries = libraries if libraries is not None else _default_libraries()
    if not libraries:
        print("[engineer_agent]   WARNING: no Modelica libraries given (PHARMACOLIBRARY_MO "
              "unset) — the model's base class may not resolve")

    model_name = _model_name_from_mo(mo_path)
    sim_dir = Path(sim_dir) if sim_dir else (mo_path.parent.parent / "sim")
    sim_dir.mkdir(parents=True, exist_ok=True)
    step_size = (stop_time - start_time) / max(points - 1, 1)

    # PK_3M_*: every molecule's curve, so the browser simulator can check each against
    # its own reference peak (the result variable is only the one the paper measured)
    extra_vars = []
    # ...when the written model IS a PK_3M network: a PK_3M fit whose metabolite topology could
    # not be filled is rendered as a mammillary model (no C_M1), and asking for C_M1 failed
    # it ("omc result for Modafinil_Wu2012_base lacks ['C_M1']")
    if three_m_template(artifacts.record or {}) \
            and result_var_of_model(mo_path, "C_M1") == "C_M1":
        n_m = len((artifacts.record.get("metabolites") or [])[:2])
        same = {result_var} | ({"C_central"} if result_var in ("central.C", "C_central")
                               else set())      # central.C IS the parent's C_central
        extra_vars = [v for v in ["C_central"] + [f"C_M{i}" for i in range(1, n_m + 1)]
                      if v not in same]
    if image is not None:
        t, cols = _simulate_docker(image, mo_path, model_name, libraries,
                                   start_time=start_time, stop_time=stop_time, points=points,
                                   tolerance=tolerance, variables=[result_var, *extra_vars])
        y, extra = cols[result_var], {v: cols[v] for v in extra_vars}
        return _write_simulation(artifacts, sim_dir, model_name, result_var, t, y, extra,
                                 make_plot)

    # OpenModelica compiles into the current working directory; run inside sim_dir so
    # the build artifacts (.c/.o/executable) stay contained, then restore.
    cwd = os.getcwd()
    mod = None
    try:
        os.chdir(sim_dir)
        mod = ModelicaSystem(str(mo_path), model_name, libraries or None)
        mod.simulate(simargs={"startTime": start_time, "stopTime": stop_time,
                              "stepSize": step_size, "tolerance": tolerance})
        t = mod.getSolutions("time")[0]
        y = mod.getSolutions(result_var)[0]
        extra = {v: mod.getSolutions(v)[0] for v in extra_vars}
    except Exception as e:
        # Surface OMC's own diagnostic (the raw ModelicaSystemError is opaque, e.g.
        # "Error executing buildModel(...)") and hint at the usual cause: no library,
        # so the model's base class (Pharmacokinetic.Models.PK_*) can't be resolved.
        omc_err = ""
        try:
            omc_err = (mod.sendExpression("getErrorString()") or "").strip() if mod else ""
        except Exception:
            pass
        hint = ("" if libraries else
                " — no Modelica library provided: set PHARMACOLIBRARY_MO (or pass "
                "--library <package.mo>) so the base class resolves")
        detail = f": {omc_err}" if omc_err else ""
        raise RuntimeError(
            f"OpenModelica build/simulate failed for {model_name}{hint}{detail}") from e
    finally:
        os.chdir(cwd)
        # Stop this model's omc now. OMPython quits it only when the ModelicaSystem is
        # garbage-collected, and a raised error keeps it alive through the traceback: a
        # 4-worker resimulate held 16 omc (~11 GB) on 25 Sep and the OOM killer took the
        # desktop session. After quit() OMPython's own __del__ sees no socket and skips.
        if mod is not None:
            try:
                mod._getconn.sendExpression("quit()")
            except Exception:
                pass
    return _write_simulation(artifacts, sim_dir, model_name, result_var, t, y, extra, make_plot)


def _write_simulation(artifacts: ModelArtifacts, sim_dir: Path, model_name: str,
                      result_var: str, t, y, extra: dict, make_plot: bool) -> Path:
    """The simulated trace as sim_dir/{model id}.json (+ .png), whichever omc produced it."""
    base = sim_dir / pk_model_id(artifacts.drug, artifacts.stem, artifacts.population)
    result = {
        "drug": artifacts.drug,
        "stem": artifacts.stem,
        "population": artifacts.population,
        "model": model_name,
        "series": {
            "name": model_name,
            "variable": result_var,
            "points": [{"x": float(xi), "y": float(yi)} for xi, yi in zip(t, y)],
        },
        # I6 — Tier-B derived metrics for the reviewer (the scholar's closed-form
        # validate() could not produce these; they need the simulated trace).
        "derived_metrics": compute_derived_metrics(t, y),
        **({"outputs": {result_var: {k: v for k, v in compute_derived_metrics(t, y).items()
                                     if k in ("cmax", "tmax")},
                        **{v: {k: x for k, x in compute_derived_metrics(t, yy).items()
                               if k in ("cmax", "tmax")} for v, yy in extra.items()}}}
           if extra else {}),
        **({"output_labels": _three_m_labels(artifacts.record)} if extra else {}),
        # where the default dose came from (paper / WHO ATC DDD / library default)
        **({"dose_source": _src} if (_src := _LAST_DOSE_SOURCE.get(
            (artifacts.drug, artifacts.stem, artifacts.population))) else {}),
        # a toxin record built while it waits for review (check_pk_params): the simulator says so
        **({"build_status": artifacts.record["build_status"]}
           if (artifacts.record or {}).get("build_status") else {}),
        # the doses the paper gave (mg), for the web simulator's dose choices
        **({"paper_doses_mg": ((artifacts.record.get("doses") or {}).get("values_mg")),
            "paper_doses_kind": ((artifacts.record.get("doses") or {}).get("kind") or "discrete")}
           if (artifacts.record.get("doses") or {}).get("values_mg") else {}),
    }
    json_path = base.with_suffix(".json")
    import json
    json_path.write_text(json.dumps(result, indent=2), encoding="utf-8")

    if make_plot:
        try:
            import matplotlib
            matplotlib.use("Agg")
            import matplotlib.pyplot as plt
            plt.figure()
            plt.plot(t, y)
            plt.xlabel("time (s)")
            plt.ylabel(result_var)
            plt.title(f"{artifacts.drug} — {artifacts.population}")
            plt.grid(True)
            plt.tight_layout()
            plt.savefig(base.with_suffix(".png"), dpi=150)
            plt.close()
        except Exception as e:
            print(f"[engineer_agent]   plot skipped: {e}")

    return json_path


def convert_to_websimulator(artifacts: ModelArtifacts, *, websim_dir: Path) -> Path:
    """I5 — package the model for the web simulator as a per-model parameter JSON that a
    single shared runtime consumes (codegen-JS style: one runtime + per-drug params, NOT
    one FMU per drug). Emits {pk_model_id}.json into the static-site structure."""
    import json
    rec = artifacts.record
    websim_dir = Path(websim_dir)
    websim_dir.mkdir(parents=True, exist_ok=True)
    mid = pk_model_id(artifacts.drug, artifacts.stem, artifacts.population)
    params = []
    _all_params = rec.get("parameters", [])
    for p in _all_params:
        if p.get("parameter_id") == EQVAR_ID:          # equation-variable rows aren't structural
            continue
        params.append({"id": p.get("parameter_id"), "name": p.get("name"),
                       "value_si": p.get("value_si"), "unit": p.get("unit_canonical"),
                       "covariate_effects": _eqvar_effects(_all_params, p.get("parameter_id"))})
    payload = {
        "model_id": mid, "drug": artifacts.drug, "population": artifacts.population,
        "template": rec.get("topology_template"),
        "parameterization": rec.get("parameterization"),
        "measured_compound": rec.get("measured_compound"),
        "result_var": result_var_for(rec),
        "bioavailability": rec.get("bioavailability"),
        "parameters": params, "links": rec.get("links") or [],
        "runtime": "pk-shared-runtime@1",   # one shared template runtime for all drugs
    }
    out = websim_dir / f"{mid}.json"
    out.write_text(json.dumps(payload, indent=2, ensure_ascii=False), encoding="utf-8")
    return out


# ── I6 / I7 — derived metrics + deviation report ─────────────────────────────
# (SBML/MATLAB emission — I3 — is done by export.sbml / export.matlab, which share
#  pk_params_from_record and now read interpret() records; not re-emitted here.)

def compute_derived_metrics(time, conc) -> dict:
    """I6 — Tier-B quantities the scholar's closed-form validate() could not produce:
    Cmax, Tmax, terminal t½ (log-linear tail slope), AUC (trapezoid). From a simulated
    trace (arrays), for the reviewer. Returns {} if the trace is unusable."""
    try:
        import numpy as np
        t = np.asarray(time, float); c = np.asarray(conc, float)
        if t.size < 3 or c.size != t.size:
            return {}
        imax = int(np.argmax(c))
        _trap = getattr(np, "trapezoid", None) or np.trapz   # numpy 2.0 renamed trapz
        auc = float(_trap(c, t))
        # terminal half-life from the log-linear tail (last third, positive concs)
        tail = slice(int(2 * t.size / 3), t.size)
        tt, cc = t[tail], c[tail]
        thalf = None
        mask = cc > 0
        if mask.sum() >= 2:
            k = -np.polyfit(tt[mask], np.log(cc[mask]), 1)[0]
            if k > 0:
                thalf = float(np.log(2) / k)
        return {"cmax": float(c[imax]), "tmax": float(t[imax]), "auc": auc,
                "t_half_terminal": thalf}
    except Exception:
        return {}


_DEFAULT_VALUE_NOTES = {
    "Tlag": f"{_DEFAULT_TLAG_S:g} s (convention: no lag unless reported)",
    "F": f"{_DEFAULT_F_ORAL:g} (library default oral bioavailability)",
    "ka": f"{_DEFAULT_KA_PER_H:g}/h (library default absorption rate)",
    "Cl": "1e-7 m3/s (library stand-in — not this drug's clearance)",
    "Vd": "1e-3 m3 (library stand-in — not this drug's volume)",
}


def _model_structure(mo_text: str) -> str:
    """The .mo minus its ModelCard/experiment annotation — declarations and the extends
    modification list, which is what decides what the model computes."""
    out = []
    for line in mo_text.splitlines():
        if line.lstrip().startswith("annotation ("):
            break
        out.append(line.rstrip())
    return "\n".join(out).strip()


def _refresh_deviation_report(artifacts: ModelArtifacts, dev_path: Path) -> None:
    """Rewrite the deviation report beside an unchanged model when its content differs —
    the report's shape can change (a field added, a value quantified) without the model
    changing, and the reviewer reads the report."""
    import json as _json
    try:
        artifacts.deviation = deviation_report(artifacts, artifacts.defaulted)
        old = dev_path.read_text(encoding="utf-8") if dev_path.exists() else ""
        # An unchanged quarantined model keeps the engineer's reason for refusing it: the
        # report is re-derived from the record, which does not carry the refusal.
        if dev_path.parent.name == "_needs_review" and old:
            try:
                kept = [d for d in _json.loads(old).get("deviations", [])
                        if d.get("kind") == "not_a_result"]
            except ValueError:
                kept = []
            artifacts.deviation.setdefault("deviations", []).extend(kept)
        new = _json.dumps(artifacts.deviation, indent=2, ensure_ascii=False)
        if new != old:
            dev_path.write_text(new, encoding="utf-8")
            print(f"[engineer_agent]   refreshed {dev_path.name}")
        artifacts.deviation_path = dev_path
    except Exception as e:      # never let the report block the skip path
        print(f"[engineer_agent]   deviation report not refreshed: {type(e).__name__}: {e}")


def mammillary_compartments(rec: dict) -> tuple[int, str | None]:
    """(compartments, why the record's topology label was overridden or None) for a 1C/2C/3C
    build. The count is the PARAMETERS', not topology_template's: interpret labels the topology
    from each parameter's compartment identity, else the family text, else 1C, and the labels
    and the numbers disagreed in 91 models — 34 records with Q and Vp (Ciprofloxacin Hirt_2021,
    Chloroquine Yao_2021, a parent_metabolite record built as a mammillary model) were 1C
    models while their MATLAB/SBML/CellML exports were 2C; 2C labels with no peripheral
    parameter at all (Amisulpride Li_2023: CL/F, V/F, ka) were peripheral compartments made of
    library defaults. A peripheral compartment exists when the record reports its Q or its Vp;
    a second one when it reports Vp2 (Q77/Q78) or a second Vp row. A Vss-as-volume record is 1C
    (S20)."""
    tmpl = str(rec.get("topology_template") or "1C")
    labelled = {"1C": 1, "2C": 2, "3C": 3}.get(tmpl)
    if _vss_as_v(rec):
        n = 1
    else:
        params = [p for p in rec.get("parameters", []) or []
                  if _num_f(p.get("value_si")) not in (None, 0.0)]
        measured = rec.get("measured_compound")
        # the measured compound's rows, as the F3 pairing reads them (_all_by_ids)
        qs, vps, vp2 = (_all_by_ids(params, ids, measured) for ids in (_Q_IDS, _VP_IDS, _VP2_IDS))
        # a lone V3/Vp2 beside an explicit Vc and one Q is the ONLY peripheral volume
        # (Cabozantinib Ly_2023: Vc/F, Q/F, V3/F), not a second one
        second = len(vps) >= 2 or (bool(vp2) and (bool(vps) or len(qs) >= 2))
        n = 1 + (1 if (qs or vps or vp2) else 0) + (1 if second else 0)
    if labelled == n:
        return n, None
    return n, (f"topology {tmpl} but the record's peripheral parameters describe {n} "
               f"compartment(s) — built as {n}C")


# Vc ids a reported Vss may be subtracted from: Vss (Q65) has no apparent (/F) variant, so a
# V1/F or V/F (Q290, Q76) is not on its scale.
_VSS_COMPATIBLE_VC_IDS = {"Q63", "Q61"}


def vp_from_vss(params: list[dict], measured, vc_tiers, vp_vals: list) -> tuple | None:
    """(index, Vp [m3], note) for the ONE peripheral volume a record leaves out, from
    Vss = V1 + Vp (2C) or V1 + V2 + V3 (3C); None when it cannot be derived honestly.

    A record with Q but no Vp (Ciprofloxacin Forrest_1993: CL 17, Q 37, V 46, Vss 121 L) is
    otherwise refused for a defaulted Vdp, though its model is fully determined. Derived only
    when exactly one volume is missing, Vc is not apparent (Vss has no /F code), and the
    remainder is positive: Flumequine Mevius_1990 (Vss 1.07 < V1 1.57 L/kg) stays refused."""
    missing = [i for i, v in enumerate(vp_vals) if v is None or v <= 0]
    if len(missing) != 1:
        return None
    vss = _first_by_ids(params, _VSS_IDS, measured)
    vc = _first_by_tiers(params, vc_tiers, measured, measured=measured)
    vss_si, vc_si = _num_f((vss or {}).get("value_si")), _num_f((vc or {}).get("value_si"))
    if not vss_si or not vc_si or (vc or {}).get("parameter_id") not in _VSS_COMPATIBLE_VC_IDS:
        return None
    others = sum(v for i, v in enumerate(vp_vals) if i != missing[0])
    vp = vss_si - vc_si - others
    if vp <= 0:
        return None
    name = "Vdp" if missing[0] == 0 else f"Vdp{missing[0] + 1}"
    terms = " − ".join(["Vss", "V1"] + [("Vdp" if i == 0 else f"Vdp{i + 1}")
                                        for i in range(len(vp_vals)) if i != missing[0]])
    note = (f"{name} = {terms} = {vss_si * 1e3:.4g} − {vc_si * 1e3:.4g}"
            + (f" − {others * 1e3:.4g}" if others else "") + f" = {vp * 1e3:.4g} L "
            "(not reported; derived from the paper's Vss)")
    return missing[0], vp, note


def _vss_as_v(rec: dict) -> bool:
    """True when the volume the template binds is Vss because the record has no Vc/V (S20)."""
    params = rec.get("parameters", [])
    measured = rec.get("measured_compound")
    _, vc_tiers, _ = _disposition_ids(rec)
    bound = _first_by_tiers(params, vc_tiers, measured, measured=measured)
    return bool(bound) and bound.get("parameter_id") in _VSS_IDS


def deviation_report(artifacts: ModelArtifacts, defaulted: list[str]) -> dict:
    """I7 — structural differences from the published model, as structured data for the
    reviewer (not prose): defaulted parameters, apparent assumptions, invented parameters,
    interpretation flags carried through, and any manual-review routing."""
    rec = artifacts.record
    apparent = str(rec.get("parameterization", "")).startswith("apparent")
    deviations = []
    derived_parameters = []
    for p in rec.get("parameters") or []:
        derivation = p.get("derivation") or {}
        if not derivation:
            continue
        derived_parameters.append({
            "parameter_id": p.get("parameter_id"),
            "name": p.get("parameter_name") or p.get("name"),
            "modelica_parameter": p.get("modelica_parameter"),
            "value": p.get("value"),
            "unit": p.get("unit_canonical") or p.get("unit_verbatim"),
            "value_si": p.get("value_si"),
            "formula": derivation.get("formula"),
            "method": derivation.get("method"),
            "input_parameter_ids": derivation.get("input_parameter_ids") or [],
            "inputs": derivation.get("inputs") or [],
        })
    if defaulted:
        default_provenance = {}
        for name in defaulted:
            klass = _default_provenance_class(name)
            default_provenance[name] = {
                "class": klass,
                "source": "model_convention" if klass == "convention" else "base_class_default",
                "reason": _DEFAULT_VALUE_NOTES.get(
                    name, "base-class default; no source estimate was bound"),
            }
        # `detail` stays the bare name list — the reviewer's T3 coverage matches Modelica
        # tokens against it. The VALUE each default took goes beside it, so the deviation is
        # quantified (T6 counts a deviation with no number as undocumented). `provenance`
        # separates a documented no-lag convention from defaults that stand in for a missing
        # estimate; the reviewer must not treat all quantified defaults as equally acceptable.
        deviations.append({"kind": "defaulted_parameters", "detail": defaulted,
                           "values": {n: _DEFAULT_VALUE_NOTES.get(n, "base-class default")
                                       for n in defaulted},
                           "provenance": default_provenance,
                           "impact": "defaults or conventions used instead of an explicit estimate"})
    if apparent:
        deviations.append({"kind": "apparent_assumption",
                           "detail": "F=1, Fm=1, no molar correction (parameterization=apparent)",
                           "provenance": {"F": {"class": "parameterization_invariant",
                                                "source": "apparent_parameterization",
                                                "value": 1.0},
                                          "Fm": {"class": "parameterization_invariant",
                                                 "source": "apparent_parameterization",
                                                 "value": 1.0}}})
    if str(rec.get("topology_template") or "") == retention.TOPOLOGY:
        fit = retention.fit(rec)
        deviations.append({
            "kind": "retention_function",
            "detail": (f"{fit['n_pool']} pool(s); shares: {fit['basis'] or 'not reported'}; "
                       f"half-times: " + "; ".join(f"pool {x['pool']} from {x['lambda_source']}"
                                                   for x in fit["inputs"])),
            "impact": "the model reports body burden and the retained fraction of the intake; "
                      "it has no volume, so no concentration unless one is supplied"})
        if fit["rate_unit_correction"]:
            c = fit["rate_unit_correction"]
            deviations.append({
                "kind": "rate_unit_corrected",
                "detail": (f"rate constants of inferred unit {c['read_as']} taken as "
                           f"{c['corrected_to']} (× {c['factor']:.6g}) — the only reading that "
                           f"agrees with the printed half-life: {'; '.join(c['evidence'])}"),
                "impact": "without it every pool would empty "
                          f"{1 / c['factor']:.3g}× too fast"})
    if "ka" in defaulted:
        deviations.append({"kind": "invented_absorption",
                           "detail": "ka defaulted — not reported in source"})
    absorption = absorption_input(rec)
    if absorption["approximated"]:
        deviations.append({"kind": "absorption_approximation",
                           "detail": absorption["approximated"],
                           "impact": "Cmax/tmax differ from a transit-chain input; AUC is unchanged"})
    if absorption.get("derived"):
        deviations.append({"kind": "ka_from_half_life", "detail": absorption["derived"],
                           "impact": "none — ka and t1/2ka are the same quantity"})
    if absorption["enteral"] and "reported" not in absorption["reason"]:
        # A depot model chosen on evidence other than a reported ka — the reviewer and
        # the page should see why the base class is PK_nC_enteral.
        deviations.append({"kind": "input_model",
                           "detail": f"first-order depot input — {absorption['reason']}"})
    if rec.get("topology_template") == "route_to_review":
        deviations.append({"kind": "manual_model_class",
                           "detail": "nonlinear/unrepresentable topology — not built"})
    _n, topo_note = mammillary_compartments(rec)
    if topo_note and not three_m_template(rec) and str(rec.get("topology_template") or "") \
            in ("1C", "2C", "3C", "parent_metabolite", "", "unknown"):
        deviations.append({"kind": "topology_from_parameters", "detail": topo_note,
                           "impact": "the compartments are the ones the reported parameters fill"})
    if (_vpn := _LAST_VP_FROM_VSS.get((artifacts.drug, artifacts.stem, artifacts.population))):
        deviations.append({"kind": "vp_from_vss", "detail": _vpn,
                           "impact": "exact when the paper's Vss is the model's own; an NCA "
                                     "Vss makes the peripheral volume an estimate"})
    if _vss_as_v(rec):
        deviations.append({"kind": "vss_as_v",
                           "detail": "Vss (Q65) used as the distribution volume — no Vc/V reported",
                           "impact": "1C from CL + Vss: AUC and terminal half-life reproduced; "
                                     "the early distribution phase is not"})
    return {"model_id": pk_model_id(artifacts.drug, artifacts.stem, artifacts.population),
            "measured_compound": rec.get("measured_compound"),
            "parameterization": rec.get("parameterization"),
            "deviations": deviations,
            "derived_parameters": derived_parameters,
            "interpretation_flags": rec.get("interpretation_flags") or []}


# ── core-parameter gate ──────────────────────────────────────────────────────────
# _si_or_default substitutes a base-class value for any parameter a record does not carry
# and records the name in `defaulted`. That is right for conventions (F = 1, Tlag = 0) and
# wrong for the parameters that ARE the pharmacokinetics: a model whose clearance and volume
# came from the library is the default drug wearing this drug's name, and it simulates and
# plots exactly like a real result. export.matlab / sbml / cellml already refuse such records
# ("no usable Vc/CL"), so Modelica was the odd one out — allopurinol built 13 models where
# the other three emitted 11.
_CORE_DEFAULT_NAMES = {"cl", "clelim", "vd", "v", "formation_rate",
                       "a", "tb"}          # TK_Retention: a pool's share and half-time


def _default_provenance_class(name: str) -> str:
    """Classify a rendered default so reviewers can distinguish conventions from missing data."""
    base = str(name).split("[", 1)[0].strip().rstrip(".").lower()
    if base == "tlag":
        return "convention"
    if base in _CORE_DEFAULT_NAMES:
        return "missing_core"
    return "library_default"


def _core_defaults(defaulted: list[str]) -> list[str]:
    """The entries of *defaulted* that are core PK parameters, e.g. 'Cl[oxypurinol]'."""
    out = []
    for name in defaulted or []:
        base = str(name).split("[", 1)[0].strip().rstrip(".").lower()
        if base in _CORE_DEFAULT_NAMES:
            out.append(name)
    return out


# A 2C/3C model's peripheral parameters are its pharmacokinetics too. Defaulted, the library's
# k12 = k21 = 1 m3/s (3.6e6 L/h) equilibrates instantly and Vdp = 0.9 L/kg invents a volume the
# paper never gave: Flumequine Mevius_1990 (no Q, no Vp) then peaks at dose/Vc in the first
# second and 45 % higher than in the model's own distribution, and Carteolol Ishizaki_1983 114 %.
_PERIPHERAL_DEFAULT_NAMES = {"k12", "k21", "k13", "k31", "vdp", "vdp2"}
_MAMMILLARY_TEMPLATE_RE = re.compile(r"Models\.PK_[23]C(?:_enteral)?\s*\(")

# Parameters that are a rate, a volume, a fraction or a delay: a negative value is not a
# pharmacokinetic model. Ixazomib Gupta_2017 bound F = -0.55, ka = -1.09 1/h, Tlag = -1.52 h
# (covariate shifts read as estimates) and every format simulated a curve of zeros.
_NONNEGATIVE_NAMES = {"F", "ka", "Tlag", "Cl", "Vd", "VdPerKg", "Vdp", "VdpPerKg", "Vdp2",
                      "Vdp2PerKg", "k12", "k21", "k13", "k31", "adminMass", "adminDuration"}


_ANY_MAMMILLARY_RE = re.compile(r"Models\.PK_[123]C(?:_enteral)?\s*\(")


def topology_refusal(rec: dict, mo_text: str) -> str:
    """Why a record labelled 2C/3C is refused when its parameters fill fewer compartments
    ('' otherwise). Built as the smaller model, Carteolol Ishizaki_1983 (a 2C paper; V1, V,
    CL reported, no Q, no Vp) became a 1C model the paper never fitted."""
    if not _ANY_MAMMILLARY_RE.search(mo_text or "") or three_m_template(rec):
        return ""
    tmpl = str(rec.get("topology_template") or "")
    labelled = {"2C": 2, "3C": 3}.get(tmpl)
    n, _ = mammillary_compartments(rec)
    if not labelled or n >= labelled:
        return ""
    lack = "no peripheral parameter (Q, Vp)" if n == 1 else \
        "no second peripheral compartment (Q3, V3)"
    return (f"the record is a {tmpl} model but reports {lack}: its parameters fill "
            f"{n} compartment(s)")


def _quarantined(art) -> bool:
    """The engineer built this record's model and refused to ship it (_needs_review/)."""
    p = getattr(art, "modelica_path", None)
    return bool(p) and Path(p).parent.name == "_needs_review"


def _peripheral_defaults(defaulted: list[str], mo_text: str) -> list[str]:
    """Defaulted peripheral parameters of a PK_2C/PK_3C[_enteral] model ([] otherwise)."""
    if not _MAMMILLARY_TEMPLATE_RE.search(mo_text or ""):
        return []
    return [n for n in defaulted or []
            if "[" not in str(n) and str(n).strip().lower() in _PERIPHERAL_DEFAULT_NAMES]


def _negative_parameters(mo_path: Path) -> list[str]:
    """'name=value' for each rate / volume / fraction / delay the model binds below zero."""
    try:
        from pharmacolib.export.fmu import model_parameters
        params = model_parameters(mo_path) or {}
    except Exception:                                                  # noqa: BLE001
        return []
    return [f"{k}={v:.4g}" for k, v in params.items()
            if k in _NONNEGATIVE_NAMES and isinstance(v, (int, float)) and v < 0]


def _prune_stale_models(models_dir: Path, drug: str, keep_uids,
                        quarantine_keep_uids=None) -> int:
    """Delete models in *models_dir* that no longer correspond to a current record.

    A record that stops being build-able — rejected by validate, or newly gated — leaves its
    .mo behind, so the KB accumulates models for records the pipeline now refuses. Allopurinol
    still carried Wright2013/2016/2017 and Stocker2012_reference from earlier runs while the
    current run skipped all four as 'rejected'.

    Only files whose stem is a model id OF THIS DRUG are considered, so nothing else in the
    directory is ever at risk.
    """
    keep = {pk_model_id(drug, u.partition("::")[0], u.partition("::")[2] or "unspecified")
            for u in keep_uids}
    # hand-authored exemplars are not the engineer's: their files (the curated web-simulator
    # payload in fmu_params/) must survive a --force run, as pk.bundle already keeps theirs
    try:
        from pharmacolib.pk.bundle import curated_ids
        keep |= set(curated_ids(drug))
    except Exception:
        pass
    prefix = f"{camel(drug)}_"
    removed = 0
    for f in sorted(models_dir.glob("*")):
        if not f.is_file() or not f.name.startswith(prefix):
            continue
        stem = f.name.split(".", 1)[0]
        if stem in keep:
            continue
        print(f"[engineer_agent] prune stale {f.name}")
        f.unlink()
        removed += 1

    # A model that GRADUATED out of quarantine leaves a ghost behind: the earlier NOT-A-RESULT
    # copy in _needs_review/ is never touched by the build (which writes to models_dir) and
    # the sweep above never enters the subdirectory. Two copies of one model id then disagree
    # about whether it is a result, and the skip check (existing = shipped or quarantined)
    # can pick up the ghost on the next non-forced run. Clopidogrel Grafeneder_2024::hv, on
    # the run that first bound its CL/V: shipped .mo at 09:10, quarantined .mo at 09:03, both
    # present. When a shipped copy exists, the quarantined one is by definition superseded.
    review_dir = models_dir / "_needs_review"
    if review_dir.is_dir():
        # the .mo only: a file beside it ({id}.README.md, {id}.deviation.json) is not a model
        shipped = {f.name.split(".", 1)[0] for f in models_dir.glob(f"{prefix}*.mo") if f.is_file()}
        quarantined_keep = None
        if quarantine_keep_uids is not None:
            quarantined_keep = {
                pk_model_id(drug, u.partition("::")[0], u.partition("::")[2] or "unspecified")
                for u in quarantine_keep_uids
            }
            try:
                from pharmacolib.pk.bundle import curated_ids
                quarantined_keep |= set(curated_ids(drug))
            except Exception:
                pass
        for f in sorted(review_dir.glob(f"{prefix}*")):
            if not f.is_file():
                continue
            mid = f.name.split(".", 1)[0]
            stale_copy = mid in shipped
            stale_record = quarantined_keep is not None and mid not in quarantined_keep
            if stale_copy or stale_record:
                reason = "superseded quarantine copy" if stale_copy else "stale quarantined model"
                print(f"[engineer_agent] prune {reason} {f.name}")
                f.unlink()
                removed += 1
    return removed


def process_model_simulation_pk(
    drug: str, pk_records: dict, *,
    models_dir: Path | None = None, websim_dir: Path | None = None,
    sim_dir: Path | None = None, libraries: list[str] | None = None,
    stop_time: float = _SIM_STOP_TIME, result_var: str = _SIM_RESULT_VAR,
    simulate: bool = True, force: bool = False,
    allow_defaulted_core: bool = False, prune: bool = True,
) -> dict:
    """For each reconciled record run convert_to_modelica() -> simulate_in_modelica()
    -> convert_to_websimulator() in order.

    pk_records: {uid: record} from check_pk_params().
    allow_defaulted_core: build and simulate even when CL/Vd/formation_rate were left to the
    base-class default (default False — such a model is quarantined to _needs_review/).
    prune: delete models of this drug that no longer correspond to a build-able record.
    Per-record failures are isolated (logged, stored on the artifact) so one bad
    record does not abort the drug. Records whose Modelica output already exists are
    skipped unless force=True. simulate=False stops after convert_to_modelica()
    (useful when OpenModelica/OMPython is not available).

    Returns {uid: ModelArtifacts}.
    """
    drug_dir = paths.find_drug_dir(slugify(drug))
    models_dir = models_dir or drug_dir / "models" / "modelica"
    websim_dir = websim_dir or drug_dir / "websim"
    sim_dir = sim_dir or drug_dir / "sim"

    results: dict[str, ModelArtifacts] = {}
    for uid, record in sorted(pk_records.items()):
        # uid = "{paper}::{scenario}". `population` here is the SCENARIO — the identifying
        # half of the record key, which every emitter turns into the model id. The record's
        # population text is reported by the ModelCard and is deliberately not part of the id.
        stem, _, population = uid.partition("::")
        # Resolve the template to what the data can populate BEFORE anything reads it — the
        # renderer, result_var_for, the ModelCard, the exports. Doing it here, once, is what
        # keeps them all in agreement (see resolve_buildable_template).
        record = resolve_buildable_template(record)
        art = ModelArtifacts(drug=drug, stem=stem, population=population, record=record)
        # I4 — result variable read from the template, not hardcoded (caller may override)
        rec_result_var = result_var if result_var != _SIM_RESULT_VAR else result_var_for(record)
        # engineer_agent_set's --result-var defaults to central.C, which a retention function
        # (TK_Retention: pools, no `central` compartment) does not have — every toxin retention
        # model failed to simulate with "omc result … lacks ['central.C']". Its burden variable
        # is the template's own; the compartment default is not a choice made for it.
        if (result_var == "central.C"
                and str(record.get("topology_template") or "") == retention.TOPOLOGY):
            rec_result_var = result_var_for(record)

        mo_path = _mo_path(models_dir, drug, stem, population)
        # A quarantined model is BUILT — it just did not qualify to ship. Testing only the
        # shipped path meant every run re-rendered all 337 of them, re-derived the same
        # deviation report and moved them back to _needs_review/ to reach the same verdict,
        # since the quarantine reason (core parameters left at base-class defaults) is a
        # property of the record and cannot change unless the record does. The churn also
        # reset their mtimes, which is what any downstream mtime-based skip reads as "stale".
        quarantined = mo_path.parent / "_needs_review" / mo_path.name
        existing = mo_path if mo_path.exists() else (quarantined if quarantined.exists() else None)
        if existing is not None and not force:
            # Skip on CONTENT, not on existence. Rendering is deterministic and free; only
            # the OpenModelica simulation costs anything. So re-render, and skip only when
            # the model on disk has the same structure — a code change that moves a record
            # to another base class (apparent ⇒ PK_nC_enteral) or alters a parameter
            # expression is then rebuilt on a plain run, instead of needing --force across
            # 168 drugs to reach 293 records. The ModelCard annotation is excluded from the
            # comparison: it carries interpretation flags, not structure. The deviation
            # report is refreshed in place when it alone changed shape.
            body, dfl = render_model_body(art)
            # a SHIPPED model the refusal gate now catches is rebuilt (and so quarantined)
            gated = existing == mo_path and (_peripheral_defaults(dfl, body)
                                             or _negative_parameters(existing)
                                             or topology_refusal(record, body))
            if not gated and _model_structure(body) == _model_structure(
                    existing.read_text(encoding="utf-8")):
                where = "" if existing == mo_path else " (quarantined)"
                print(f"[engineer_agent] skip {uid} — {existing.name} unchanged{where} "
                      f"(use --force)")
                art.modelica_path = existing
                art.defaulted = dfl
                _refresh_deviation_report(art, existing.with_suffix(".deviation.json"))
                results[uid] = art
                continue
            print(f"[engineer_agent] rebuild {uid} — rendered model differs from {existing.name}")

        print(f"[engineer_agent] model {uid} (result_var={rec_result_var})")
        try:
            art.modelica_path = convert_to_modelica(art, models_dir=models_dir)
            # I7 — structured deviation report for the reviewer (uses the defaulted list
            # captured during rendering); written alongside the model.
            art.deviation = deviation_report(art, art.defaulted)
            import json as _json
            dev_path = models_dir / f"{pk_model_id(drug, stem, population)}.deviation.json"
            dev_path.write_text(_json.dumps(art.deviation, indent=2, ensure_ascii=False),
                                encoding="utf-8")
            art.deviation_path = dev_path
            core = _core_defaults(art.defaulted)
            mo_text = art.modelica_path.read_text(encoding="utf-8")
            peripheral = _peripheral_defaults(art.defaulted, mo_text)
            negative = _negative_parameters(art.modelica_path)
            topo = topology_refusal(record, mo_text)
            refusal = [topo] if topo else []
            if core:
                refusal.append("core parameter(s) left to base-class default: " + ", ".join(core))
            if peripheral:
                refusal.append("peripheral parameter(s) of a multi-compartment model left to "
                               "base-class default: " + ", ".join(peripheral))
            if negative:
                refusal.append("negative parameter value(s): " + ", ".join(negative))
            # allow_defaulted_core admits a library CL/V for a test build; an invented
            # peripheral, a negative rate or an unfilled 2C/3C label is refused whatever the flag
            if refusal and (negative or peripheral or topo or not allow_defaulted_core):
                # Keep the model and its deviation report for a reviewer, but move them out of
                # the results path and do NOT simulate: a curve from library defaults is worse
                # than no curve, because it looks like a measurement.
                review_dir = models_dir / "_needs_review"
                review_dir.mkdir(parents=True, exist_ok=True)
                for f in (art.modelica_path, art.deviation_path):
                    if f and f.exists():
                        f.replace(review_dir / f.name)
                art.modelica_path = review_dir / mo_path.name
                art.deviation_path = review_dir / dev_path.name
                art.error = "; ".join(refusal)
                # the reviewer reads the reason from the deviation report (model_quarantined)
                art.deviation.setdefault("deviations", []).append(
                    {"kind": "not_a_result", "detail": art.error,
                     "impact": "the model is not simulated or shipped"})
                art.deviation_path.write_text(_json.dumps(art.deviation, indent=2,
                                                          ensure_ascii=False), encoding="utf-8")
                print(f"[engineer_agent]   NOT A RESULT — {art.error}"
                      f" → moved to {review_dir.name}/")
                results[uid] = art
                continue
            if simulate:
                # Per RECORD, not per run: a weekly GLP-1 analogue and an ibuprofen tablet
                # do not share a horizon. An explicit --stop-time still wins.
                rec_stop, basis = (stop_time, "caller") if stop_time != _SIM_STOP_TIME \
                    else simulation_horizon(record)
                if basis != "default" and rec_stop != _SIM_STOP_TIME:
                    print(f"[engineer_agent]   horizon {rec_stop / 3600:.0f} h ({basis})")
                fitted = result_var_of_model(art.modelica_path, rec_result_var)
                if fitted != rec_result_var:
                    print(f"[engineer_agent]   result_var {rec_result_var} → {fitted} "
                          f"(the model is not a PK_3M network)")
                    rec_result_var = fitted
                art.sim_result_path = simulate_in_modelica(
                    art, libraries=libraries, result_var=rec_result_var,
                    stop_time=rec_stop, sim_dir=sim_dir)
                art.websim_path = convert_to_websimulator(art, websim_dir=websim_dir)
                # The simulator's parameter file (models/fmu_params/{id}_params.json) follows
                # the model it was just rebuilt from: it used to be rewritten only by a
                # separate `export.fmu --payloads`, so a dg re-run changed metformin
                # Chae_2012's model (CL 52.6 L/h) while the web simulator kept the old one
                # (29.7 L/h), and the reverse for clopidogrel Jung_2024.
                try:
                    from pharmacolib.export.fmu import write_param_payload
                    write_param_payload(models_dir.parent.parent if models_dir.name == "modelica"
                                        else models_dir.parent, art.modelica_path.stem)
                except Exception as _e:                              # noqa: BLE001
                    print(f"[engineer_agent]   payload not refreshed: {type(_e).__name__}: {_e}")
        except Exception as e:
            art.error = f"{type(e).__name__}: {e}"
            print(f"[engineer_agent]   FAILED: {art.error}")
        results[uid] = art

    if prune:
        # Keep a record when its MODEL WAS WRITTEN — not when everything downstream succeeded.
        # art.error is set by any failure in the chain, and simulation is the last and most
        # fragile link (OpenModelica compile, a missing library, a solver that will not
        # converge). Gating on `not a.error` therefore deleted .mo files that had just been
        # rendered correctly, because a later step failed: over a full sweep an OpenModelica
        # hiccup silently discards good models.
        #
        # A quarantined record (core parameters left at library defaults) has been MOVED to
        # _needs_review/, so its path no longer sits in models_dir and it is correctly not kept.
        kept = [u for u, a in results.items()
                if a.modelica_path and a.modelica_path.is_file()
                and a.modelica_path.parent == models_dir]
        n = _prune_stale_models(models_dir, drug, kept, quarantine_keep_uids=results.keys())
        if n:
            print(f"[engineer_agent] pruned {n} stale model file(s) from {models_dir.name}/")

    return results


# ── orchestration ────────────────────────────────────────────────────────────────

def _retire_drug(drug: str, *, docs_dir: str | None = None,
                 bundle: bool = True, refresh_docs: bool = True) -> None:
    """Remove every emitted model, export and bundle of a drug that has no build-able record.

    The normal prune paths all run inside a build, so a drug that lost its LAST record was
    never swept: check_pk_params returns None and the run stops before them.
    """
    try:
        drug_dir = paths.find_drug_dir(slugify(drug))
        models_dir = drug_dir / "models" / "modelica"
        n = _prune_stale_models(models_dir, drug, [], quarantine_keep_uids=[])
        if not models_dir.is_dir():
            n = 0
        from pharmacolib.pk.bundle import (bundle_drug as _bundle_drug,
                                                    prune_exports as _prune_exports)
        n += len(_prune_exports(drug, []))
        if n:
            print(f"[engineer_agent] retired {n} model/export file(s) for {drug!r} "
                  f"— no build-able record remains")
        if bundle:
            _bundle_drug(drug, docs_dir=Path(docs_dir) if docs_dir else None)
            if refresh_docs:
                from pharmacolib.docs.build import build_docs as _build_docs
                _build_docs(drug, docs_dir=Path(docs_dir) if docs_dir else paths.docs_dir())
    except Exception as e:
        print(f"[engineer_agent] retiring {drug!r} failed: {e}")




def engineer_agent_create(
    drug: str, *,
    out_dir: str | None = None,
    libraries: list[str] | None = None,
    stop_time: float = _SIM_STOP_TIME,
    result_var: str = _SIM_RESULT_VAR,
    simulate: bool = True,
    force: bool = False,
    matlab: bool = True,
    matlab_variant: str = "both",
    sbml: bool = True,
    cellml: bool = True,
    allow_defaulted_core: bool = False,
    prune: bool = True,
    bundle: bool = True,
    docs_dir: str | None = None,
    refresh_docs: bool = True,
    graph: bool = True,
) -> dict | None:
    """Run the engineer pipeline for one drug: check_pk_params() ->
    process_model_simulation_pk() (Modelica) [-> MATLAB export].

    Callable from a notebook / script — e.g. ``engineer_agent_create("tolvaptan")``
    — or via the command line (``main()`` forwards parsed args here).

    The engineer is deterministic — it reads value_si from the interpret records and
    renders templates; there is no backend/model to choose (O4). out_dir
    overrides the Modelica output directory (default: the drug's models/modelica/ dir).
    libraries / stop_time / result_var tune the OpenModelica simulation; simulate=False
    generates the .mo files only (no OpenModelica/OMPython needed).
    matlab: also emit MATLAB simulation code (ode + SimBiology) into
    models/matlab/{ode,simbiology}/ via export.matlab; matlab_variant selects which.
    sbml / cellml: also emit SBML and CellML 2.0 into models/{sbml,cellml}/.
    bundle: after the emitters run, package each format as a zip under the record's docs
    directory so the site can serve it (pk.bundle; docs_dir overrides ./docs).
    refresh_docs: re-render this drug's docs pages after bundling, so the Models tab links
    what was just written instead of waiting for the next full site build.
    graph: last, on both exits, bring the drug's Neo4j subgraph in line with its files
    (export.graph_sync; a no-op unless a graph is configured, never raises).
    """
    # PD exposure-response sweeps (PD4a) — independent of the PK records: a sweep is a static
    # map and needs no PK model, so it runs whether or not this drug has a buildable popPK
    # record. Isolated: the PK pass below must not be lost to a PD binding error.
    pd_ids: list[str] = []
    try:
        from pharmacolib.pk.engineer_pd import engineer_pd_sweeps
        _pd = engineer_pd_sweeps(drug, write=True, prune=prune)
        pd_ids = [e["model_id"] for e in _pd if e.get("model_id") and not e["binding"].get("refused")]
        _n = {a: sum(1 for e in _pd if e["action"] == a)
              for a in ("written", "unchanged", "refused")}
        if _pd:
            print(f"[engineer_agent pd] {drug}: {_n['written']} sweep model(s) written, "
                  f"{_n['unchanged']} unchanged, {_n['refused']} record(s) refused "
                  f"→ models/modelica/pd/")
        if pd_ids:
            # PD4d — the same formats the PK models get, from the sweep's deviation record
            from pharmacolib.export.pd_sweep import export_drug as _pd_export
            _pd_export(drug, sbml=sbml, cellml=cellml, matlab=matlab)
            # PD5 — the arithmetic review of every sweep (closed form, sign, defaults, driver)
            from pharmacolib.pk.reviewer_pd import review_drug as _pd_review
            _pd_review(drug)
    except Exception as e:
        print(f"[engineer_agent pd] sweep emission failed for {drug!r}: {e}")

    pk_records = check_pk_params(drug)
    if pk_records is None:
        if pd_ids and not out_dir:
            _write_payloads(drug)
        # Nothing build-able — but this drug may still be CARRYING models from when it was.
        # mirtazapine's Yan_2026 is now rejected by validate, and returning here left its .mo,
        # its exports and five downloadable bundles in place: a model on offer for a record the
        # pipeline refuses, which is worse than no model at all. Retire them.
        if prune:
            _retire_drug(drug, docs_dir=docs_dir, bundle=bundle, refresh_docs=refresh_docs)
        # Still synced: its papers, rejected records, checks and screening decisions are what
        # the graph answers "why is there no model" with.
        if graph:
            _sync_graph(drug)
        return None

    result = process_model_simulation_pk(
        drug, pk_records,
        models_dir=Path(out_dir) if out_dir else None,
        libraries=libraries, stop_time=stop_time, result_var=result_var,
        simulate=simulate, force=force,
        allow_defaulted_core=allow_defaulted_core, prune=prune,
    )
    # The simulator payloads (and the PGx models write_param_payload renders) are copies of the
    # .mo files just written, so they are rewritten here, with them. They used to come only from
    # a separate `export.fmu --payloads` stage, and a run without it (a re-emission of a group
    # on 2026-11-20/24) left 16 PD and 2 PK payloads on the previous model's values.
    if not out_dir:
        _write_payloads(drug)

    # MATLAB / SBML / CellML exports run alongside Modelica (deterministic, no OpenModelica
    # needed); failures are isolated and never fail the Modelica pipeline. They are handed the
    # records this function already read: each used to call check_pk_params itself, so one run
    # parsed _interpretv2.yaml + _validatev2.yaml four times (~0.6 s and a full block of skip
    # lines each) and — worse — the four emitters read the file independently, so nothing
    # guaranteed they were building from the same records.
    if matlab:
        try:
            from pharmacolib.export.matlab import export_drug as _matlab_export
            _matlab_export(drug, variant=matlab_variant, tstop=stop_time / 3600.0,
                           records=pk_records)
        except Exception as e:
            print(f"[engineer_agent] MATLAB export failed for {drug!r}: {e}")
    if sbml:
        try:
            from pharmacolib.export.sbml import export_drug as _sbml_export
            _sbml_export(drug, tstop=stop_time / 3600.0, records=pk_records)
        except Exception as e:
            print(f"[engineer_agent] SBML export failed for {drug!r}: {e}")
    if cellml:
        try:
            from pharmacolib.export.cellml import export_drug as _cellml_export
            _cellml_export(drug, tstop=stop_time / 3600.0, records=pk_records)
        except Exception as e:
            print(f"[engineer_agent] CellML export failed for {drug!r}: {e}")
    if sbml or cellml or matlab:
        # the PGx models (models/modelica/pgx, written with the payloads above) in the same
        # formats, the phenotype as a parameter — from the same records the emitters just used
        try:
            from pharmacolib.export.pgx_formats import export_drug as _pgx_formats
            for _mid, _res in _pgx_formats(drug, records=pk_records,
                                           tstop=stop_time / 3600.0).items():
                print(f"[engineer_agent pgx] {_mid}: "
                      + ", ".join(f"{k} {v}" for k, v in _res.items()))
        except Exception as e:
            print(f"[engineer_agent] PGx format export failed for {drug!r}: {e}")

    # Package what the emitters just wrote into the download bundles the record pages serve.
    # Last, so it sees every format; isolated, because a packaging failure must not discard a
    # run whose models are already safely in the KB — the bundles can be rebuilt from those at
    # any time with `python -m pharmacolib.pk.bundle --drug <name>`.
    if bundle:
        try:
            from pharmacolib.pk.bundle import (bundle_drug as _bundle_drug,
                                                        prune_exports as _prune_exports)
            # process_model_simulation_pk prunes models/modelica only; the MATLAB, SBML and
            # CellML emitters have no equivalent, so a record whose id changed leaves old files
            # in those three that look like current output and get packaged for a page that
            # will never link them.
            if prune and result:
                # Every CURRENT record, not just the ones that produced a .mo: the MATLAB, SBML
                # and CellML emitters run over the whole record set independently of Modelica,
                # so keying this on Modelica success would delete exports that are perfectly
                # good just because OpenModelica or the renderer failed for that record.
                # ...except a record the engineer REFUSED (quarantined to _needs_review/):
                # its exports would ship the model the engineer would not.
                stale = _prune_exports(drug, [pk_model_id(drug, u.partition("::")[0],
                                                          u.partition("::")[2] or "unspecified")
                                              for u, a in result.items()
                                              if not _quarantined(a)] + pd_ids)
                if stale:
                    print(f"[engineer_agent] pruned {len(stale)} stale export file(s) "
                          f"from matlab/sbml/cellml")
            # The unlinked check is deferred when the docs are about to be re-rendered: the
            # pages it compares against are still the old ones, so every id this run changed
            # would be reported as having no page.
            _bundle_drug(drug, docs_dir=Path(docs_dir) if docs_dir else None,
                         report_unlinked=not refresh_docs)
        except Exception as e:
            print(f"[engineer_agent] bundling failed for {drug!r}: {e}")

        # Re-render this drug's pages so the Models tab lists what was just written. The docs
        # builder stays the only thing that writes a page — the engineer asks it to run rather
        # than editing pages itself, so there is one writer and one deterministic result.
        # Without it a page keeps saying "not generated yet" until the next full site build,
        # and the bundles sit there unreachable.
        if refresh_docs:
            try:
                from pharmacolib.docs.build import build_docs as _build_docs
                st = _build_docs(drug, docs_dir=Path(docs_dir) if docs_dir else paths.docs_dir())
                print(f"[engineer_agent] docs refreshed for {drug!r}: "
                      f"{len(st.get('written') or [])} page(s) written")
                from pharmacolib.pk.bundle import (model_ids as _mids,
                                                            unlinked_ids as _unlinked)
                orphans = _unlinked(drug, _mids(drug),
                                    docs_dir=Path(docs_dir) if docs_dir else paths.docs_dir())
                if orphans:
                    print(f"[engineer_agent] {len(orphans)} bundle(s) still with NO page: "
                          f"{', '.join(orphans[:4])}")
            except Exception as e:
                print(f"[engineer_agent] docs refresh failed for {drug!r}: {e}")

    if graph:
        _sync_graph(drug)
    return result


def _write_payloads(drug: str) -> None:
    """export.fmu.write_payloads for this drug's PK and PD models; isolated like the exports."""
    try:
        from pharmacolib.export.fmu import write_payloads
        d = paths.find_drug_dir(drug)
        if d is not None:
            st = write_payloads(paths.entity_name(d), d)
            print(f"[engineer_agent] payloads for {drug!r}: {st}")
    except Exception as e:
        print(f"[engineer_agent] payload write failed for {drug!r}: {e}")


def _sync_graph(drug: str) -> None:
    """Ask export.graph_sync — the graph's only writer — to bring this drug's subgraph in line
    with what the scholar and this run left on disk, as the docs refresh above asks the docs
    builder. Quiet when no graph is configured; a graph that is down is reported, not raised."""
    from pharmacolib.export.graph_sync import sync_drug_safe
    sync_drug_safe(drug)


# ── CLI ───────────────────────────────────────────────────────────────────────

def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("drug", help="drug generic name (resolved to knowledgebase/drugs/drug_<slug>)")
    ap.add_argument("--out-dir", help="Modelica output directory (default: the drug's models/modelica/ dir)")
    ap.add_argument("--library", action="append", dest="libraries", metavar="PACKAGE_MO",
                    help="path to a Modelica library package.mo needed to resolve the "
                         "model's base class (repeatable; default: env PHARMACOLIBRARY_MO)")
    ap.add_argument("--stop-time", type=float, default=_SIM_STOP_TIME,
                    help=f"simulation stop time in seconds (default {int(_SIM_STOP_TIME)} = 1 day)")
    ap.add_argument("--result-var", default=_SIM_RESULT_VAR,
                    help=f"solution variable to plot/export (default {_SIM_RESULT_VAR})")
    ap.add_argument("--no-simulate", action="store_true",
                    help="generate the .mo files only; skip OpenModelica simulation")
    ap.add_argument("--force", action="store_true",
                    help="re-model records whose Modelica output already exists")
    ap.add_argument("--no-matlab", action="store_true",
                    help="skip the MATLAB export (models/matlab/)")
    ap.add_argument("--matlab-variant", choices=["both", "ode", "simbiology"], default="both",
                    help="which MATLAB code to emit (default: both)")
    ap.add_argument("--allow-defaulted-core", action="store_true",
                    help="build and simulate even when CL/Vd/formation_rate came from the "
                         "base-class default (by default such a model is quarantined to "
                         "models/modelica/_needs_review/ and never simulated)")
    ap.add_argument("--no-prune", action="store_true",
                    help="keep model files of records that are no longer build-able")
    ap.add_argument("--no-cellml", action="store_true",
                    help="skip the CellML 2.0 export into models/cellml/")
    ap.add_argument("--no-sbml", action="store_true",
                    help="skip the SBML export (models/sbml/)")
    ap.add_argument("--no-bundle", action="store_true",
                    help="skip packaging the emitted models into docs/drugs/<card>/<model_id>/")
    ap.add_argument("--docs-dir", help="docs site root for the bundles (default: ./docs)")
    ap.add_argument("--no-docs-refresh", action="store_true",
                    help="do not re-render this drug's docs pages after bundling")
    ap.add_argument("--no-graph", action="store_true",
                    help="do not sync the drug's Neo4j subgraph (export.graph_sync)")
    ap.add_argument("--pd", action="store_true",
                    help="emit PartialDoseEffect/PartialConcEffect PD model(s) for papers with "
                         "NO popPK model (from _interpretpd.yaml) instead of the PK flow "
                         "(E1 — .mo generation only, no simulate/"
                         "matlab/sbml export yet)")
    args = ap.parse_args()

    if args.pd:
        out_dir = Path(args.out_dir) if args.out_dir else None
        written = engineer_pd_no_pk_effects(args.drug, models_dir=out_dir)
        if not written:
            print("No no-PK-model PD parameters available — nothing to model.")
            sys.exit(1)
        print(f"\nDone: {len(written)} PD model(s) written.")
        return

    result = engineer_agent_create(
        args.drug,
        out_dir=args.out_dir, libraries=args.libraries,
        stop_time=args.stop_time, result_var=args.result_var,
        simulate=not args.no_simulate, force=args.force,
        matlab=not args.no_matlab, matlab_variant=args.matlab_variant,
        sbml=not args.no_sbml,
        cellml=not args.no_cellml,
        allow_defaulted_core=args.allow_defaulted_core, prune=not args.no_prune,
        bundle=not args.no_bundle, docs_dir=args.docs_dir,
        refresh_docs=not args.no_docs_refresh, graph=not args.no_graph,
    )

    if not result:
        print("No PK parameters available — nothing to model.")
        sys.exit(1)
    failed = sum(1 for a in result.values() if a.error)
    print(f"\nDone: {len(result)} record(s) processed, {failed} failed.")


if __name__ == "__main__":
    main()
