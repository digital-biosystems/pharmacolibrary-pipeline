"""
pk/engineer_pd.py — PD exposure-response SWEEP emission (IMPROVEMENTS_2609 PD1–PD3).

A PD record of a sweepable family (emax / sigmoid_emax / indirect_response_* / linear /
log_linear) is a STATIC map response = f(exposure). It needs no PK model to be drawn, so it
is built for every `extracted` record of those families whatever the driver kind
(`pk_record`, `cited_pk`, `conc_no_pk`, `dose_only`) — the driver kind decides only what the
x axis means (a concentration → EC50, a dose → D50) and, later, whether a coupled PK→PD
model is possible (tier b, not here).

Three steps, each a pure function so the fixtures under test/fixtures/pd_sweep gate them:

  bind_pd_sweep(record)            PD2 — the parameter binding table, with the P9 column
                                   preference (final > full > estimate > base; never an
                                   SD / RSE / CI column), variability rows skipped, every
                                   default recorded, the sign folded in (Imax → −Emax).
  (inside it) to_si(...)           PD3 — SI inside, paper units on display: kg/m³ for a
                                   mass concentration, mol/m³ molar, s for time; a count,
                                   a score or a % stays as it is, flagged `display_only`.
  render_pd_sweep_mo(...)          PD1 — one Modelica model per record, `extends` the
                                   library sweep class (SigmoidEmaxSweep /
                                   IndirectTurnoverSweep) or, for the turnover algebras the
                                   library has no class for yet, extends the partial and
                                   states the steady-state equation itself.
  check_points(binding)            PD5's arithmetic — response at exposure 0, EC50 and ∞
                                   in the record's own algebra, so a reviewer (or the wasm
                                   simulator) can check the curve without simulating.

Turnover steady states (Hill fraction f = C^γ/(EC50^γ + C^γ)), per indirect-response type:
  I   inhibit kin   R = E0·(1 − Imax·f)        III  stimulate kin   R = E0·(1 + Smax·f)
  II  inhibit kout  R = E0/(1 − Imax·f)        IV   stimulate kout  R = E0/(1 + Smax·f)
Only IV has a library class today (IndirectTurnoverSweep — the clopidogrel example). A record
labelled II whose "Imax" is > 1 cannot be an inhibition fraction; it is the reciprocal
stimulation form the paper actually fitted (Jung_2024: Emax 57.84), so it is bound as IV and
flagged.

Writes nothing unless asked (engineer_pd_sweeps(..., write=True)). `engineer_agent_create`
calls it with `write=True` for each drug (PD4a): Modelica sources and deviation reports land in
`models/modelica/pd/`; the bundle, FMI payload and docs paths consume that subdirectory (PD4b–e).
Each `.deviation.json` records the binding, units, defaults, flags and closed-form check points.
No OpenModelica simulation is needed to verify the static sweep: `check_points()` is its
arithmetic check. A full time-varying PK→PD coupling is a separate model path.
"""
from __future__ import annotations

import argparse
import json
import math
import re
from pathlib import Path

import yaml

from pharmacolib import paths
from pharmacolib.pk.model_id import camel, population_slug, stem_author_year
from pharmacolib.pk import biomarker_turnover

# ── families → templates ───────────────────────────────────────────────────────────────────

SWEEP_FAMILIES = {
    "emax": "sigmoid_emax", "sigmoid_emax": "sigmoid_emax",
    "indirect_response_i": "turnover", "indirect_response_ii": "turnover",
    "indirect_response_iii": "turnover", "indirect_response_iv": "turnover",
    "indirect_response": "turnover",
    "linear": "linear", "log_linear": "log_linear",
}
LIBRARY = "Pharmacolibrary.Pharmacodynamic"
PARTIAL = "Pharmacolibrary.Interfaces.PartialExposureResponseSweep"

# PD2 — the binding table (Q-codes, in preference order)
_E0_IDS = ("Q324", "Q336")
_EMAX_IDS = ("Q320",)          # Emax / Smax — positive effect term
_IMAX_IDS = ("Q323",)          # Imax — inhibition: enters SigmoidEmax as −Emax
_EC50_IDS = ("Q321",)
_IC50_IDS = ("Q322",)
_GAMMA_IDS = ("Q325",)
_SLOPE_IDS = ("Q335",)
_KIN_IDS = ("Q327",)
_KOUT_IDS = ("Q328",)

_TURNOVER_TYPE = {"indirect_response_i": "I", "indirect_response_ii": "II",
                  "indirect_response_iii": "III", "indirect_response_iv": "IV"}
_TURNOVER_FORM = {"I": "E0*(1 - Emax*frac)", "II": "E0/(1 - Emax*frac)",
                  "III": "E0*(1 + Emax*frac)", "IV": "E0/(1 + Emax*frac)"}

# ── P9 — column preference, and rows that are not estimates at all ───────────────────────

# A transcribed label is '{row label} — {column}'. Uncertainty / diagnostic columns never hold
# the estimate; among estimate columns the paper's FINAL model wins over its base model.
_UNC_COL_RE = re.compile(r"\b(standard\s*deviation|std|sd|se|rse|cv|ci|iiv|bsv|shrink\w*|"
                         r"p[- ]?value|95\s*%)\b|\(se\)\s*$|%\s*rse", re.I)
_COL_RANK = (
    (re.compile(r"\bfinal\b", re.I), 0),
    (re.compile(r"\bfull\b", re.I), 1),
    (re.compile(r"\b(estimate|population\s*mean|typical|mean|value|theta|θ)\b", re.I), 2),
    (re.compile(r"\bbase\b", re.I), 4),
)
# Rows that carry a structural Q-code but are its variability, not its estimate
# ('BSV on baseline (%)' linked to Q324; 'σ PRU'). Skipped outright.
_VAR_ROW_RE = re.compile(r"\b(bsv|iiv|iov|omega|ω|sigma|σ|cv\s*%|%\s*cv|shrink\w*|error|"
                         r"residual|variance|variability)\b|\bon\s+\w+\s*\(%\)", re.I)


def _split_label(label: str) -> tuple[str, str]:
    """('row label', 'column') from the transcribed '{row} — {column}' form."""
    s = str(label or "")
    if " — " in s:
        row, col = s.rsplit(" — ", 1)
        return row.strip(), col.strip()
    return s.strip(), ""


def column_rank(label: str) -> int | None:
    """P9: lower is better; None = not an estimate column (SD / RSE / CI …) or a variability
    row — never bind it."""
    row, col = _split_label(label)
    if _VAR_ROW_RE.search(row):
        return None
    if col and _UNC_COL_RE.search(col) and not re.search(r"\(se\)\s*$", col, re.I):
        return None
    for rx, rank in _COL_RANK:
        if col and rx.search(col):
            return rank
    return 3 if col else 2          # an unlabelled single-column value is an estimate


def _num(x) -> float | None:
    try:
        v = float(str(x).replace(",", "").replace("−", "-").replace("–", "-"))
    except (TypeError, ValueError):
        return None
    return v if math.isfinite(v) else None


def _pick(params: list[dict], ids: tuple, *, unit_system: str | None = None) -> dict | None:
    """Best estimate row for the first id in *ids* that has one (ids are a preference list)."""
    for pid in ids:
        best, best_rank = None, 99
        for p in params:
            if p.get("parameter_id") != pid or _num(p.get("value")) is None:
                continue
            if unit_system and p.get("unit_system") and p.get("unit_system") != unit_system:
                continue
            r = column_rank(p.get("label_verbatim", ""))
            if r is None:
                continue
            if r < best_rank:
                best, best_rank = p, r
        if best is not None:
            return best
    return None


# ── PD3 — units: SI inside, paper units on display ────────────────────────────────────────

_SI_BY_DIM = {
    "[mass] / [length] ** 3": "kg/m3",
    "[length] ** 3": "m3",
    "[length] ** 3 / [time]": "m3/s",
    "[mass] / [time]": "kg/s",
    "[substance] / [length] ** 3": "mol/m3",
    "[time]": "s",
    "1 / [time]": "1/s",
    "[mass]": "kg",
    "dimensionless": "1",
}
_SLOPE_UNIT_RE = re.compile(r"^\s*([^/]+)\s*/\s*([^/]+)\s*/\s*([^/]+)\s*$")   # 'ms/ng/mL'


def to_si(value, unit: str, *, slope: bool = False) -> dict:
    """{'value_si', 'si_unit', 'display_unit', 'factor', 'display_only'} for one parameter.

    Converts with pint through scholarv2's unit prenormaliser (h−1, µg, 'sec' …). A unit pint
    cannot read, or one whose dimension is not a PK/PD one (a count, a score, 'PRU', 'bpm'),
    is kept as a DISPLAY quantity: value_si = value, factor 1, display_only True. 'A/B/C' on a
    slope is 'A per (B/C)' — response per exposure — not A/B/C (the pint reading, off by 1e12
    for ms/ng/mL)."""
    from pharmacolib.pk.scholarv2 import _prenormalize_unit, _ureg
    v = _num(value)
    u = str(unit or "").strip()
    out = {"value_si": v, "si_unit": "1", "display_unit": u, "factor": 1.0, "display_only": True}
    if v is None or not u:
        out["si_unit"] = "1" if not u else u
        return out
    expr = _prenormalize_unit(u)
    a, sep, b = u.partition(" per ")
    if slope and sep and a.strip() and b.strip():
        # 'mL/hr per ng/mL' (the engineer's own display form, and many papers'): response unit
        # over exposure unit — read as (A)/(B), not left as a display-only number (Van_2006
        # UFR: a slope of 0.941 then entered an SI line as if it were m3/s per kg/m3)
        expr = f"({_prenormalize_unit(a)})/({_prenormalize_unit(b)})"
    elif slope:
        m = _SLOPE_UNIT_RE.match(expr)
        if m:
            expr = f"{m.group(1)}/({m.group(2)}/{m.group(3)})"
    try:
        q = _ureg().Quantity(1.0, expr).to_base_units()
    except Exception:
        return out
    dim = str(q.dimensionality)
    if slope:
        # response per exposure: accept whatever pint gives, name it by its parts
        out.update({"value_si": v * q.magnitude, "si_unit": str(q.units),
                    "factor": q.magnitude, "display_only": False})
        return out
    si = _SI_BY_DIM.get(dim)
    if si is None:
        return out
    out.update({"value_si": v * q.magnitude, "si_unit": si, "factor": q.magnitude,
                "display_only": False})
    return out


# ── PD2 — the binding ─────────────────────────────────────────────────────────────────────

# A potency on a log scale: "log M" (log10 of the molar concentration, −9.4 = 0.40 nM) or
# "−log M" / "pEC50" (its negative). Read as is, the EC50 was negative and the sweep's stop time
# (10×EC50) with it: AngiotensinII Baan_1997 (−9.4 log M) and Amlodipine Bai_2010 (−8.17,
# −6.98, −6.88 log M) had StopTime < 0 and never simulated.
_LOG_UNIT_RE = re.compile(r"^\s*(?P<neg>[-−–]\s*)?log(?:10)?\s*[\(\[]?\s*(?P<unit>[^\)\]]*?)\s*[\)\]]?\s*$",
                          re.IGNORECASE)
_MOLAR_SCALE = (("M", 1.0), ("mM", 1e-3), ("µM", 1e-6), ("nM", 1e-9), ("pM", 1e-12), ("fM", 1e-15))


def log_potency(value, unit: str | None) -> tuple[float, str] | None:
    """(value, unit) on a linear scale for a potency reported on a log10 scale, else None.
    Molar results are put in the largest of M … fM that keeps the number ≥ 1 (0.40 nM, not
    4.0e-10 M), because the sweep runs one display unit of exposure per second."""
    v = _num(value)
    u = str(unit or "").strip()
    if v is None or not u:
        return None
    if u.lower() in ("pec50", "pic50", "pkd", "pki"):
        neg, inner = True, "M"
    else:
        m = _LOG_UNIT_RE.match(u)
        if not m:
            return None
        neg, inner = bool(m.group("neg")), (m.group("unit") or "").strip()
    inner = {"mol/l": "M", "mol l-1": "M", "mol·l-1": "M", "molar": "M", "": "M"}.get(inner.lower(), inner)
    lin = 10.0 ** (-v if neg else v)
    if inner == "M":
        for name, scale in _MOLAR_SCALE:
            if lin / scale >= 1.0 or name == _MOLAR_SCALE[-1][0]:
                return lin / scale, name
    return lin, inner


def known_compounds(drug: str, drug_dir: Path | None = None) -> set[str]:
    """Normalised names a driver may legitimately carry for *drug*: the manifest's generic
    name, synonyms and brands (scholarv2._drug_name_set) plus every compound the drug's own
    popPK records name (measured_compound, parameter.compound) — that is where the
    metabolites live (oxypurinol under allopurinol, clopidogrel H4), and a metabolite driver
    is legitimate and common. Case-folded; an empty set when the drug dir is unknown."""
    d = drug_dir if drug_dir is not None else paths.find_drug_dir(drug)
    names: set[str] = {str(drug or "").lower().replace("_", " ")}
    if d is None:
        return {n for n in names if n}
    try:
        from pharmacolib.pk.scholarv2 import _drug_name_set
        names |= {str(n).lower() for n in _drug_name_set(d, drug)}
    except Exception:
        pass
    f = d / "papers" / "_interpretv2.yaml"
    if f.is_file():
        try:
            for r in (yaml.safe_load(f.read_text(encoding="utf-8")) or {}).values():
                if not isinstance(r, dict):
                    continue
                names.add(str(r.get("measured_compound") or "").lower())
                for q in r.get("parameters") or []:
                    names.add(str((q or {}).get("compound") or "").lower())
        except Exception:
            pass
    return {n for n in names if n and n not in ("none", "unknown")}


def is_on_target(compound: str, names: set[str]) -> bool:
    """True when *compound* is the drug, a synonym / brand, one of its own records'
    compounds (a metabolite), or unnamed."""
    c = str(compound or "").strip().lower()
    if not c or c in ("unknown", "none"):
        return True
    return any(c == n or (len(n) >= 4 and (n in c or c in n)) for n in names)


def infer_family(record: dict) -> tuple[str | None, str]:
    """(model family, why) read from the record's PARAMETER SIGNATURE, for a record whose
    family the screen and interpret left unknown — typically because the paper states its PD
    equation in prose or a figure that locate did not reach (clopidogrel Jung_2024 PRU:
    "effect_form unknown — PD equation not located"), while the table carries a complete,
    unambiguous parameter set. (None, '') when the parameters do not decide it.

      kin + kout + (Emax | Imax) [+ EC50/IC50]   → an indirect-response (turnover) model;
          its type from the effect term and the direction:
          Emax > 1 cannot be an inhibition fraction → a stimulation form: III when the
          response rises, else IV (stimulated loss — the response falls: Jung_2024 PRU);
          Imax, or an effect ≤ 1 → an inhibition form: II when the response rises, else I
      (Emax | Imax) + (EC50 | IC50), no turnover rates → sigmoid_emax (a Hill row) / emax
      a slope alone                                    → linear
    """
    # a curve of a continuous response only: survival, events and grades have no
    # concentration→response sweep (Yao_2023 survival, Franken_2026 hallucinations)
    rtype = str((record.get("response") or {}).get("type") or "continuous").lower()
    if rtype not in ("continuous", "unknown", ""):
        return None, ""
    params = [p for p in (record.get("parameters") or []) if isinstance(p, dict)]
    has = lambda ids: _pick(params, ids) is not None                          # noqa: E731
    # effect_direction is the DRUG's action on the rate it targets (the screen defines it so):
    # 'stimulation' is III or IV alike. Only an explicit response-rises cue picks III / II.
    resp_change = str(record.get("response_change") or "").lower()
    rises = resp_change in ("rises", "increase", "increases")
    direction = str(record.get("effect_direction") or "unknown").lower()
    effect_p = _pick(params, _EMAX_IDS) or _pick(params, _IMAX_IDS)
    pot_p = _pick(params, _EC50_IDS) or _pick(params, _IC50_IDS)
    # the potency must be an exposure — a concentration (or a dose for a dose-driven record);
    # a unitless or scaled 'EC50' is not the driver axis a sweep plots against
    pu = str((pot_p or {}).get("unit_verbatim") or "")
    potency = pot_p is not None and bool(re.search(r"/|mol|\bm?g\b|\bmg/kg", pu, re.I))
    if has(_KIN_IDS) and has(_KOUT_IDS) and effect_p is not None:
        m = _num(effect_p.get("value"))
        is_imax = effect_p.get("parameter_id") in _IMAX_IDS
        if not is_imax and m is not None and m > 1.0:
            t = "iii" if rises else "iv"
            why = (f"kin, kout and Emax {m:g} (> 1, a stimulation term) — indirect response "
                   f"{t.upper()} ({'response rises' if rises else 'stimulated loss assumed'})")
        else:
            t = "ii" if rises else "i"
            why = (f"kin, kout and {'Imax' if is_imax else 'Emax'} {m if m is not None else '?'} "
                   f"(≤ 1, an inhibition fraction) — indirect response {t.upper()}")
        return f"indirect_response_{t}", why
    if effect_p is not None and potency:
        if has(_GAMMA_IDS):
            return "sigmoid_emax", "Emax/Imax, EC50/IC50 and a Hill coefficient — sigmoid Emax"
        return "emax", "Emax/Imax and EC50/IC50 without a Hill coefficient — Emax"
    if has(_SLOPE_IDS) and effect_p is None:
        return "linear", "a slope and no Emax — linear"
    return None, ""


def bind_pd_sweep(record: dict, *, drug: str | None = None) -> dict | None:
    """The sweep parameters of one PD interpret record, or None when the family is not a
    sweep (effect_compartment, tmdd, disease_progression, unknown …).

    Returns {template, family, mechanism, ss_form, E0, Emax, EC50, gamma, slope, units{...},
    exposure_kind, driver_compound, defaulted[], flags[], bound{name: source}} — every value
    SI where the unit has a dimension, the paper's unit beside it."""
    family = str(record.get("model_family") or "").lower()
    inferred = ""
    if family not in SWEEP_FAMILIES:
        guess, why = infer_family(record)
        if guess:
            family, inferred = guess, why
    template = SWEEP_FAMILIES.get(family)
    if template is None:
        return None
    params = [p for p in (record.get("parameters") or []) if isinstance(p, dict)]
    driver = record.get("driver") or {}
    response = record.get("response") or {}
    direction = str(record.get("effect_direction") or "unknown").lower()
    kind = str(driver.get("kind") or "unknown")
    exposure_kind = "dose" if kind == "dose_only" else "concentration"
    resp_unit = str(response.get("unit_verbatim") or "").strip()
    if resp_unit.lower() in ("unknown", "none"):
        resp_unit = ""

    defaulted: list[str] = []
    flags: list[str] = []
    if inferred:
        flags.append(f"family_inferred: the record's model family is "
                     f"{record.get('model_family') or 'unknown'}; read from the parameters: "
                     f"{inferred}")
    bound: dict = {}
    units: dict = {}

    # driver compound — an off-target driver (paroxetine under tamoxifen) is a curve of
    # another drug's exposure; it is bound (the algebra is the same) and flagged (S12)
    comp = str(driver.get("driver_compound") or "").strip()
    if comp and drug and not is_on_target(comp, known_compounds(drug)):
        flags.append(f"off_target_driver: driver compound {comp!r} is not {drug!r} nor one of "
                     f"its metabolites — the curve belongs to that compound's exposure (S12)")

    def take(name: str, p: dict | None, *, slope: bool = False, default=None,
             unit_override: str | None = None):
        if p is None:
            if default is not None:
                defaulted.append(name)
            return default
        conv = to_si(p.get("value"), unit_override if unit_override is not None
                     else p.get("unit_verbatim"), slope=slope)
        units[name] = {k: conv[k] for k in ("si_unit", "display_unit", "factor", "display_only")}
        bound[name] = {"parameter_id": p.get("parameter_id"), "label": p.get("label_verbatim"),
                       "value": _num(p.get("value")), "source": p.get("source")}
        return conv["value_si"]

    # E0 — a baseline row; a turnover record without one has E0 = kin/kout
    e0_p = _pick(params, _E0_IDS)
    e0 = take("E0", e0_p, unit_override=(e0_p or {}).get("unit_verbatim") or resp_unit)
    if e0 is None and template == "turnover":
        kin_p, kout_p = _pick(params, _KIN_IDS), _pick(params, _KOUT_IDS)
        kin, kout = (_num((kin_p or {}).get("value")), _num((kout_p or {}).get("value")))
        if kin is not None and kout not in (None, 0):
            e0 = kin / kout
            bound["E0"] = {"parameter_id": "Q327/Q328", "label": "kin/kout",
                           "value": e0, "source": f"{kin_p.get('source')} ; {kout_p.get('source')}"}
            units["E0"] = {"si_unit": "1", "display_unit": resp_unit, "factor": 1.0,
                           "display_only": True}
            flags.append("e0_from_kin_kout: no baseline row; E0 = kin/kout "
                         f"({kin:g}/{kout:g} = {e0:.4g}) — the paper's stated baseline may differ")
    if template == "turnover" and (e0 is None or e0 == 0):
        # An indirect-response steady state is a MULTIPLE of its baseline (E0*(1 ± Emax*frac),
        # E0/(1 ± Emax*frac)): with E0 = 0 the response is 0 at every exposure and the library's
        # inhibition_pct is 0/0 — 8 such sweeps never simulated (Alirocumab Nolain_2022 …). With
        # no baseline the curve is drawn relative to it, E0 = 1.
        if e0 is None:
            defaulted.append("E0")
        flags.append("e0_relative_baseline: no drug-free baseline "
                     + ("reported" if e0 is None else "(the record's E0 is 0)")
                     + "; E0 = 1, so the response is a fraction of the baseline")
        e0 = 1.0
    if e0 is None:
        e0 = 0.0
        defaulted.append("E0")

    # the effect term and its sign
    emax_p, imax_p = _pick(params, _EMAX_IDS), _pick(params, _IMAX_IDS)
    mechanism = None
    if template == "turnover":
        ttype = _TURNOVER_TYPE.get(family)
        p = emax_p or imax_p
        emax = take("Emax", p, unit_override="")
        if emax is None:
            emax, mechanism = 1.0, ttype
            defaulted.append("Emax")
        if ttype in ("I", "II") and emax is not None and emax > 1.0:
            flags.append(f"emax_not_a_fraction: type {ttype} needs Imax ≤ 1 but the record has "
                         f"{emax:g}; bound as the reciprocal stimulation form (IV) the paper "
                         f"fitted")
            ttype = "IV"
        if ttype is None:
            ttype = "IV"
            flags.append("turnover_type_unknown: indirect-response type not classified; "
                         "reciprocal (IV) form assumed")
        mechanism = ttype
    else:
        if imax_p is not None and (emax_p is None or direction == "inhibition"):
            emax = take("Emax", imax_p, unit_override=imax_p.get("unit_verbatim") or resp_unit)
            if emax is not None:
                emax = -abs(emax)
                flags.append("imax_as_negative_emax: Imax (Q323) enters SigmoidEmaxSweep as −Emax")
        else:
            emax = take("Emax", emax_p, unit_override=(emax_p or {}).get("unit_verbatim") or resp_unit)
            if emax is not None and direction == "inhibition" and emax > 0 \
                    and template == "sigmoid_emax":
                emax = -emax
                flags.append("inhibition_sign: effect_direction=inhibition with a positive "
                             "Emax (Q320) — sign flipped")
        if emax is None and template == "sigmoid_emax":
            return _refuse(record, "no Emax/Imax (Q320/Q323) — the effect term is missing")

    # potency (x axis)
    ec50 = gamma = slope = None
    if template in ("sigmoid_emax", "turnover"):
        pot_p = _pick(params, _EC50_IDS, unit_system="driver_concentration") \
            or _pick(params, _IC50_IDS, unit_system="driver_concentration") \
            or _pick(params, _EC50_IDS) or _pick(params, _IC50_IDS)
        if pot_p is None:
            return _refuse(record, "no EC50/IC50 (Q321/Q322) — nothing to sweep against")
        lin = log_potency(pot_p.get("value"), pot_p.get("unit_verbatim"))
        if lin is not None:
            flags.append(f"log_potency: EC50 reported as {_num(pot_p.get('value')):g} "
                         f"{pot_p.get('unit_verbatim')!r} (log10 scale); bound as "
                         f"{lin[0]:.4g} {lin[1]}")
            pot_p = {**pot_p, "value": lin[0], "unit_verbatim": lin[1]}
        ec50 = take("EC50", pot_p)
        if ec50 is None or ec50 <= 0:
            # Not a potency: a Hill term needs EC50 > 0. Piperaquine Wicha_2022's "EC50"
            # (−0.355 nM) is the INTERACTION of artefenomel on piperaquine's EC50, a covariate
            # coefficient the extraction labelled Q321; its stop time came out −3.55.
            return _refuse(record, f"EC50/IC50 = {_num(pot_p.get('value'))!r} "
                                   f"{pot_p.get('unit_verbatim') or ''} is not > 0 on a linear "
                                   "scale — not a potency (an interaction or covariate term?)")
        if units["EC50"]["display_only"]:
            flags.append(f"exposure_unit_unresolved: {pot_p.get('unit_verbatim')!r} — the x "
                         f"axis is in the paper's unit, not SI")
        gamma = take("gamma", _pick(params, _GAMMA_IDS), default=1.0, unit_override="")
        if gamma is not None and gamma < 0:
            # A NEGATIVE Hill slope is how a curve-fitting convention (GraphPad's "Hill slope")
            # writes a DECREASING curve. The sweep's frac = C^γ/(EC50^γ + C^γ) needs γ > 0: with
            # γ < 0, 0^γ is infinite at exposure 0 (Alprazolam Witt_2026, Furosemide
            # Neelands_1999 never simulated), and an Imax already bound as −Emax was then flipped
            # a second time. The decrease is put in Emax once, γ is bound as |γ|.
            gamma = -gamma
            if template == "sigmoid_emax" and emax is not None and emax > 0:
                emax = -emax
                flags.append(f"hill_slope_sign: Hill coefficient {-gamma:g} (a decreasing curve) "
                             f"bound as γ = {gamma:g} with the decrease in Emax (−Emax)")
            else:
                flags.append(f"hill_slope_sign: Hill coefficient {-gamma:g} (a decreasing curve) "
                             f"bound as γ = {gamma:g}; the decrease is already in "
                             + ("−Emax" if template == "sigmoid_emax" else "the turnover type"))
    else:
        sl_p = _pick(params, _SLOPE_IDS)
        if sl_p is None:
            return _refuse(record, "no slope (Q335) — a linear record needs one")
        slope = take("slope", sl_p, slope=True)

    # the x axis: the potency's unit, else the driver's own unit (a line has no EC50)
    exp_unit = (units.get("EC50") or {}).get("display_unit") or \
        str(driver.get("driver_unit_verbatim") or "").strip()
    if exp_unit.lower() in ("unknown", "none"):
        exp_unit = ""
    if "EC50" in units and not units["EC50"]["display_only"]:
        exposure = {"display_unit": exp_unit, "si_unit": units["EC50"]["si_unit"],
                    "factor": units["EC50"]["factor"], "display_only": False}
    else:
        conv = to_si(1.0, exp_unit) if exp_unit else None
        exposure = ({"display_unit": exp_unit, "si_unit": conv["si_unit"],
                     "factor": conv["factor"], "display_only": conv["display_only"]}
                    if conv else {"display_unit": "", "si_unit": "1", "factor": 1.0,
                                  "display_only": True})
    units["exposure"] = exposure

    # A slope whose unit is missing or unreadable ('ms/[ng/mL]', 'mmHg ng-1 ml-1') is per ONE
    # display unit of exposure in the response's own unit — the only reading under which the
    # paper's line holds. Left as a bare number it entered an SI line against an SI exposure
    # (ng/mL → kg/m3, ×1e-6) and the curve came out 1e6 too flat or too steep.
    if slope is not None and (units.get("slope") or {}).get("display_only"):
        e0u = units.get("E0") or {}
        yf = e0u.get("factor") if not e0u.get("display_only", True) else 1.0
        xf = exposure.get("factor") if not exposure.get("display_only", True) else 1.0
        if (yf or 1.0) != 1.0 or (xf or 1.0) != 1.0:
            raw = (bound.get("slope") or {}).get("value")
            raw = slope if raw is None else raw
            slope = raw * (yf or 1.0) / (xf or 1.0)
            units["slope"] = {**units["slope"], "factor": (yf or 1.0) / (xf or 1.0),
                              "display_only": False,
                              "si_unit": f"({e0u.get('si_unit') or '1'})/({exposure.get('si_unit') or '1'})"}
            flags.append(f"slope_unit_assumed: slope unit {units['slope'].get('display_unit') or '(none)'!r} "
                         f"read as {e0u.get('display_unit') or 'response'} per {exposure.get('display_unit') or 'exposure unit'}")

    ss_form = _TURNOVER_FORM.get(mechanism) if template == "turnover" else (
        "E0 + Emax*frac" if template == "sigmoid_emax" else
        "E0 + slope*exposure" if template == "linear" else LOG_LINEAR_FORM)
    return {
        "template": template, "family": family, "mechanism": mechanism, "ss_form": ss_form,
        "E0": e0, "Emax": emax, "EC50": ec50, "gamma": gamma, "slope": slope,
        "exposure_kind": exposure_kind, "driver_kind": kind, "driver_compound": comp or None,
        "response": {"abbrev": response.get("abbrev") or record.get("response_abbrev"),
                     "name": response.get("name"), "unit": resp_unit},
        "units": units, "bound": bound, "defaulted": defaulted, "flags": flags,
        "refused": None,
    }


# log(exposure) is −inf at the sweep's start (exposure = 0): OpenModelica stopped at t = 0, the
# CellML script raised "math domain error", SBML and MATLAB wrote −inf (all 13 drug log-linear
# sweeps). The line is held at its value at the first sweep point (1/500 of the range) below
# it. Interim — the log-linear family is due a closer review (how the papers define the
# exposure axis, a reference concentration C0 in log(C/C0), the range swept).
LOG_LINEAR_FORM = "E0 + slope*log(max(exposure, exposure_min))"
LOG_LINEAR_POINTS = 500


def log_linear_floor(stop: float, exposure_per_s: float) -> float:
    """exposure_min of a log-linear sweep [kg/m3]: its first sweep point."""
    return float(stop) * float(exposure_per_s) / LOG_LINEAR_POINTS


def _refuse(record: dict, why: str) -> dict:
    return {"template": SWEEP_FAMILIES.get(str(record.get("model_family") or "").lower()),
            "family": record.get("model_family"), "refused": why, "flags": [], "defaulted": []}


# ── PD5's arithmetic — closed-form check points ────────────────────────────────────────────

def check_points(b: dict) -> dict:
    """response at exposure 0, EC50 and ∞ (SI response units) in the record's algebra.
    Linear: at 0 and at one display unit of exposure (no plateau)."""
    e0, emax, g = b.get("E0") or 0.0, b.get("Emax"), b.get("gamma") or 1.0
    t, form = b.get("template"), b.get("mechanism")
    if t == "sigmoid_emax":
        return {"at_0": e0, "at_EC50": e0 + emax / 2.0, "at_inf": e0 + emax}
    if t == "turnover":
        def r(f):
            if form == "I":
                return e0 * (1 - emax * f)
            if form == "II":
                return e0 / (1 - emax * f) if emax * f < 1 else math.inf
            if form == "III":
                return e0 * (1 + emax * f)
            return e0 / (1 + emax * f)
        return {"at_0": r(0.0), "at_EC50": r(0.5), "at_inf": r(1.0)}
    if t == "linear":
        return {"at_0": e0, "per_exposure_unit": b.get("slope")}
    if t == "log_linear":
        return {"at_1": e0, "per_e_fold": b.get("slope")}
    return {}


def sweep_stop(b: dict) -> float | None:
    """The swept exposure range (SI) — where the curve moves, not a fixed 10×EC50.

    In an indirect-response steady state with a large Emax the response has finished falling
    long before EC50: Jung_2024 (IDR-IV, Emax 57.84, EC50 67.32 ng/mL) is halfway down at about
    7.4 ng/mL, so a 0..673 ng/mL sweep drew a cliff at the left edge and a flat line over 95 %
    of the axis — the web simulator looked constant. The range is 10× the exposure at HALF the
    response change (solved in the record's own algebra), and at least 1.5×EC50 so the
    parameter the paper reports is on the axis (Jung_2024: 0..101 ng/mL; Pharmacolibrary's
    hand-written PD_dose_response sweeps 0..100)."""
    ec50, g = b.get("EC50"), b.get("gamma") or 1.0
    if not ec50 or ec50 <= 0:
        return None
    if b.get("template") == "sigmoid_emax":
        return 10.0 * ec50
    if b.get("template") != "turnover":
        return None
    pts = check_points(b)
    r0, rinf = pts.get("at_0"), pts.get("at_inf")
    if r0 is None or rinf is None or not math.isfinite(rinf) or r0 == rinf:
        return 10.0 * ec50
    target = (r0 + rinf) / 2.0
    # the response is monotonic in frac: bisect frac for the half-change point
    def r_of(f):
        e0, emax, form = b.get("E0") or 0.0, b.get("Emax"), b.get("mechanism")
        if form == "I":
            return e0 * (1 - emax * f)
        if form == "II":
            return e0 / (1 - emax * f) if emax * f < 1 else math.inf
        if form == "III":
            return e0 * (1 + emax * f)
        return e0 / (1 + emax * f)
    lo, hi = 0.0, 1.0
    for _ in range(80):
        mid = (lo + hi) / 2.0
        if (r_of(mid) - target) * (r_of(lo) - target) <= 0:
            hi = mid
        else:
            lo = mid
    f = min(max((lo + hi) / 2.0, 1e-12), 1 - 1e-12)
    c_half = ec50 * (f / (1.0 - f)) ** (1.0 / g)
    return max(10.0 * c_half, 1.5 * ec50)


def _nice_up(x: float) -> float:
    """x rounded UP to two significant digits (101.0 → 110, 673.2 → 680)."""
    if x <= 0:
        return x
    k = 10 ** (math.floor(math.log10(x)) - 1)
    return math.ceil(x / k - 1e-9) * k


# ── PD1 — the Modelica model ──────────────────────────────────────────────────────────────

def pd_sweep_model_id(drug: str, stem: str, abbrev: str, key: str | None = None) -> str:
    """{Drug}_{AuthorYear}_PD_{response}; a second record of the same response in one paper
    ({stem}::{abbrev}::2 — brexpiprazole Wong_2021 fits occupancy in putamen and caudate) gets
    its index, or the two models share one id and the second overwrites the first."""
    base = f"{camel(drug)}_{stem_author_year(stem)}_PD_{population_slug(abbrev or 'resp')}"
    tail = str(key or "").rsplit("::", 1)[-1] if key and str(key).count("::") >= 2 else ""
    if tail.isdigit():
        return f"{base[:57].rstrip('_')}_{tail}"
    return base[:60].rstrip("_")


def _f(x: float) -> str:
    # 12 significant digits: 67.32 × 1e-06 prints 6.732e-05, not 6.731999999999999e-05
    return f"{float(x):.12g}"


def _paper_citation(drug: str, stem: str) -> tuple[str, str]:
    """('Jung YS et al., <i>journal</i> 2024', doi) from the paper's metadata, else (stem, '')."""
    d = paths.find_drug_dir(drug)
    md = {}
    if d is not None:
        try:
            md = yaml.safe_load((d / "papers" / f"{stem}_metadata.yaml").read_text(
                encoding="utf-8")) or {}
        except (OSError, yaml.YAMLError):
            md = {}
    authors = [a.strip() for a in str(md.get("authors") or "").split(";") if a.strip()]
    who = (authors[0] + (" et al." if len(authors) > 1 else "")) if authors else stem
    j = str(md.get("journal") or "").strip()
    yr = str(md.get("year") or "").strip()
    return (f"{_esc(who)}, <i>{_esc(j)}</i> {_esc(yr)}".replace("<i></i> ", "").strip(),
            str(md.get("doi") or ""))


def _esc(t) -> str:
    return (str(t).replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")
            .replace('"', "&quot;"))


_DOC_ROLE = {"E0": "drug-free response (baseline)", "Emax": "maximal effect term",
             "EC50": "exposure at half of the maximal effect term", "gamma": "Hill coefficient",
             "slope": "change in response per unit of exposure"}


def _pd_doc_html(drug: str, stem: str, b: dict, name: str) -> str:
    """The model's Documentation, in the shape of Pharmacolibrary.Examples.Clopidogrel.
    PD_dose_response: the source, the parameters in the PAPER's units, how to read the sweep,
    and the curve's anchor points — so the generated model reads like the hand-written one."""
    cit, doi = _paper_citation(drug, stem)
    resp = b.get("response") or {}
    rname = _esc(resp.get("name") or resp.get("abbrev") or "response")
    runit = resp.get("unit") or ""
    exp_u = (b.get("units") or {}).get("exposure") or {}
    xdisp = exp_u.get("display_unit") or ""
    xsi = exp_u.get("si_unit") or ""
    driver = _esc(b.get("driver_compound") or ("dose" if b.get("exposure_kind") == "dose"
                                               else "the driver"))
    cls = {"sigmoid_emax": "SigmoidEmaxSweep", "linear": "LinearSweep"}.get(b.get("template")) or (
        "IndirectTurnoverSweep" if b.get("template") == "turnover" and b.get("mechanism") == "IV"
        else "PartialExposureResponseSweep")
    rows = []
    for pname in ("E0", "Emax", "EC50", "gamma", "slope"):
        bd = (b.get("bound") or {}).get(pname)
        if bd is None and pname not in (b.get("defaulted") or []):
            continue
        u = ((b.get("units") or {}).get(pname) or {}).get("display_unit") or ""
        if bd is not None:
            rows.append(f"  {pname:<6}= {_f(bd.get('value')):>10} {_esc(u):<8} "
                        f"{_DOC_ROLE.get(pname, '')} ({_esc(bd.get('label') or '')}, "
                        f"{_esc(bd.get('parameter_id') or '')})")
        else:
            rows.append(f"  {pname:<6}= (library default) {_DOC_ROLE.get(pname, '')}")
    pts = check_points(b)
    ec = (b.get("bound") or {}).get("EC50") or {}
    anchors = []
    if "at_0" in pts:
        anchors.append(f"  exposure = 0{' ' * 9}response {pts['at_0']:.4g}   (drug-free)")
    if "at_EC50" in pts and ec:
        anchors.append(f"  exposure = EC50 ({_f(ec.get('value'))} {_esc(xdisp)})  "
                       f"response {pts['at_EC50']:.4g}")
    if "at_inf" in pts:
        anchors.append(f"  exposure -> infinity  response {pts['at_inf']:.4g}")
    note = ""
    if cls == "IndirectTurnoverSweep":
        note = ("<p>The effect term enters as a reciprocal (steady state of "
                "<code>der(R) = Kin - Kout*(1 + Emax*frac)*R</code>), so EC50 is the exposure at "
                "half the maximal STIMULATION of turnover, not at half the response.</p>")
    xaxis = (f"one {_esc(xdisp)} of {driver} per second of simulated time"
             + (f" (exposure is in {_esc(xsi)})" if xsi and xsi != "1" and xdisp else ""))
    src = cit + (f' (<a href="https://doi.org/{_esc(doi)}">doi:{_esc(doi)}</a>)' if doi else "")
    against = (f"{rname}{' [' + _esc(runit) + ']' if runit else ''} against {driver}"
               f"{' ' + _esc(xdisp) if xdisp else ''}")
    algebra = (f'<a href="modelica://{LIBRARY}.{cls}">{cls}</a>'
               if cls != "PartialExposureResponseSweep"
               else f"<code>response = {_esc(b.get('ss_form'))}</code>")
    html = (f"<html><body><h4>{name}</h4>"
            f"<p>The steady-state exposure-response curve of {src} — {against} — obtained by "
            f"sweeping the driver instead of simulating a dose. Model family: "
            f"{_esc(b.get('family'))}.</p>"
            f"<h4>The parameters, in the paper's terms</h4><pre>" + "\n".join(rows) + "</pre>"
            f"<p>The algebra is {algebra}; this model only supplies the numbers. The x axis is "
            f"{xaxis}: there is no state, no dose and no kinetics — plot <code>response</code> "
            f"against <code>exposure</code> (or <code>time</code>).</p>{note}")
    if anchors:
        html += "<h4>What it reproduces</h4><pre>" + "\n".join(anchors) + "</pre>"
    html += "</body></html>"
    # a Modelica string literal: backslashes and double quotes escaped, newlines kept
    return html.replace("\\", "\\\\").replace('"', '\\"')


def render_pd_sweep_mo(drug: str, stem: str, binding: dict) -> tuple[str, str]:
    """(model_id, Modelica text). `extends` the library class when one carries the algebra
    (SigmoidEmaxSweep; IndirectTurnoverSweep for the reciprocal-stimulation steady state),
    else the partial plus the one equation the class would hold. Values are SI; the paper's
    unit is in the comment beside each so the plot can be read in it (PD3)."""
    b = binding
    abbrev = (b.get("response") or {}).get("abbrev") or "resp"
    name = pd_sweep_model_id(drug, stem, abbrev, b.get("record_key"))
    u = b.get("units") or {}

    def disp(pname: str) -> str:
        m = u.get(pname) or {}
        du, si = m.get("display_unit") or "", m.get("si_unit") or "1"
        if not du or m.get("display_only"):
            return f"[{du or '1'}]"
        return f"[{si}; {du} × {m.get('factor'):g}]"

    exp_u = u.get("exposure") or {}
    exp_disp = exp_u.get("display_unit") or ""
    # sweep one DISPLAY unit of exposure per simulated second: StopTime reads in ng/mL etc.
    exposure_per_s = (exp_u.get("factor") or 1.0) if not exp_u.get("display_only", True) else 1.0
    lines = [f"model {name}",
             f'  "{b["family"]} exposure-response sweep — {stem} :: {abbrev}'
             f' ({(b.get("response") or {}).get("name") or ""})"']
    rng = sweep_stop(b)
    if rng:   # in display units of exposure (one per second), rounded up to 2 digits
        rng = _nice_up(rng / exposure_per_s)
    if b["template"] == "sigmoid_emax":
        stop = rng or 10.0 * (b["EC50"] or 1.0) / exposure_per_s
        lines += [f"  extends {LIBRARY}.SigmoidEmaxSweep(",
                  f"    E0 = {_f(b['E0'])},      // {disp('E0')}",
                  f"    Emax = {_f(b['Emax'])},  // {disp('Emax')}",
                  f"    EC50 = {_f(b['EC50'])},  // {disp('EC50')}",
                  f"    gamma = {_f(b['gamma'])},",
                  f"    exposure_per_s = {_f(exposure_per_s)});   // 1 {exp_disp or 'unit'} per second"]
    elif b["template"] == "turnover":
        stop = rng or 10.0 * (b["EC50"] or 1.0) / exposure_per_s
        if b["mechanism"] == "IV":
            lines += [f"  extends {LIBRARY}.IndirectTurnoverSweep("]
        else:
            lines += [f"  extends {PARTIAL}("]
        lines += [f"    E0 = {_f(b['E0'])},      // {disp('E0')}",
                  f"    Emax = {_f(b['Emax'])},  // type {b['mechanism']} effect term",
                  f"    EC50 = {_f(b['EC50'])},  // {disp('EC50')}",
                  f"    gamma = {_f(b['gamma'])},",
                  f"    exposure_per_s = {_f(exposure_per_s)});   // 1 {exp_disp or 'unit'} per second"]
        if b["mechanism"] != "IV":
            lines += ["equation",
                      f"  response = {b['ss_form']};   // steady state, indirect response type "
                      f"{b['mechanism']}"]
    elif b["template"] == "linear":   # the library's LinearSweep: response = E0 + slope*exposure
        stop = 1000.0
        lines += [f"  extends {LIBRARY}.LinearSweep(",
                  f"    E0 = {_f(b['E0'])},      // {disp('E0')}",
                  f"    slope = {_f(b['slope'])},  // {disp('slope')}",
                  f"    exposure_per_s = {_f(exposure_per_s)});   // 1 {exp_disp or 'unit'} per second"]
    else:   # log_linear — no library class yet (PL5): partial + the line
        stop = 1000.0
        lines += [f"  extends {PARTIAL}(",
                  f"    E0 = {_f(b['E0'])},      // {disp('E0')}",
                  "    Emax = 0, EC50 = 1,      // unused by a line",
                  f"    exposure_per_s = {_f(exposure_per_s)});",
                  f"  parameter Real slope = {_f(b['slope'])}   \"{disp('slope')}\";",
                  f"  parameter Real exposure_min = {_f(log_linear_floor(stop, exposure_per_s))}"
                  "   \"[kg/m3] the first sweep point: log(0) is -inf, the curve starts here\";",
                  "equation",
                  f"  response = {b['ss_form']};"]
    for fl in b.get("flags") or []:
        lines.append(f"  // {fl}")
    for d in b.get("defaulted") or []:
        lines.append(f"  // defaulted: {d}")
    lines += [f"  annotation(experiment(StartTime = 0, StopTime = {stop:g}, "
              f"Interval = {stop / 500.0:g}),",
              f'    Documentation(info = "{_pd_doc_html(drug, stem, b, name)}"));',
              f"end {name};", ""]
    return name, "\n".join(lines)


# ── per drug ──────────────────────────────────────────────────────────────────────────────


def _deviation_report(drug: str, key: str, mid: str, b: dict) -> dict:
    devs = []
    if b.get("defaulted"):
        devs.append({"kind": "defaulted_parameters", "detail": list(b["defaulted"]),
                     "values": {n: ("1 (plain Emax)" if n == "gamma" else
                                    ("1 (relative to the baseline)" if b.get("template") == "turnover"
                                     else "0 (no baseline row)") if n == "E0" else "1")
                                for n in b["defaulted"]},
                     "impact": "library convention substituted for a value the record lacks"})
    for fl in b.get("flags") or []:
        kind, _, detail = fl.partition(":")
        devs.append({"kind": f"pd_binding_{kind.strip()}", "detail": detail.strip()})
    return {"model_id": mid, "kind": "pd_sweep", "drug": drug, "record": key,
            "family": b["family"], "template": b["template"], "mechanism": b.get("mechanism"),
            "ss_form": b.get("ss_form"),
            "driver": {"kind": b.get("driver_kind"), "compound": b.get("driver_compound")},
            "response": b.get("response"),
            "parameters": {k: b.get(k) for k in ("E0", "Emax", "EC50", "gamma", "slope")},
            "units": b.get("units"), "bound": b.get("bound"),
            "check_points": check_points(b), "deviations": devs}


def engineer_pd_sweeps(drug: str, *, write: bool = False, models_dir: Path | None = None,
                       prune: bool = True) -> list[dict]:
    """Bind (and optionally write) every sweepable extracted PD record of *drug*.
    Returns one entry per record: {key, model_id, binding, check_points, path, action}.

    write=True: models/modelica/pd/{model_id}.mo + .deviation.json, written only when the
    content differs (a re-run on unchanged records touches nothing — the same content-aware
    skip the PK pass has); prune=True then removes PD sweep files in that directory whose id
    no record produced this time."""
    ddir = paths.find_drug_dir(drug)
    if ddir is None:
        return []
    ipath = ddir / "papers" / "_interpretpd.yaml"
    if not ipath.is_file():
        return []
    recs = yaml.safe_load(ipath.read_text(encoding="utf-8")) or {}
    models_dir = models_dir or ddir / "models" / "modelica" / "pd"
    out = []
    current: set[str] = set()
    for key, rec in recs.items():
        if not isinstance(rec, dict) or rec.get("status") != "extracted":
            continue
        if rec.get("paper_class") == "biomarker_turnover":
            import copy
            bio_record = biomarker_turnover.resolve_driver_models(ddir, copy.deepcopy(rec))
            rendered = biomarker_turnover.render_modelica(bio_record)
            if rendered is None:
                out.append({"key": key, "binding": bio_record.get("biomarker_model") or {},
                            "model_id": None, "check_points": {}, "path": None,
                            "action": "refused", "reason": "biomarker kinetics are incomplete"})
                continue
            mid, mo = rendered
            entry = {"key": key, "binding": bio_record.get("biomarker_model") or {},
                     "model_id": mid, "check_points": {}, "path": None, "action": "bound",
                     "kind": "biomarker_turnover"}
            current.add(mid)
            if write:
                models_dir.mkdir(parents=True, exist_ok=True)
                p = models_dir / f"{mid}.mo"
                dev = models_dir / f"{mid}.biomarker.json"
                payload = {"kind": "biomarker_turnover", "drug": drug, "record": key,
                           "model_id": mid, "model": bio_record.get("biomarker_model"),
                           "review": biomarker_turnover.review_blocks(bio_record)}
                dev_text = json.dumps(payload, indent=1, ensure_ascii=False, default=str) + "\n"
                changed = False
                if not p.is_file() or p.read_text(encoding="utf-8") != mo:
                    p.write_text(mo, encoding="utf-8"); changed = True
                if not dev.is_file() or dev.read_text(encoding="utf-8") != dev_text:
                    dev.write_text(dev_text, encoding="utf-8"); changed = True
                entry["path"] = str(p)
                entry["action"] = "written" if changed else "unchanged"
            out.append(entry)
            continue
        b = bind_pd_sweep(rec, drug=drug)
        if b is None:
            continue
        stem = rec.get("stem") or key.split("::", 1)[0]
        entry = {"key": key, "binding": b, "model_id": None, "check_points": {}, "path": None,
                 "action": "refused" if b.get("refused") else "bound"}
        if b.get("refused"):
            out.append(entry)
            continue
        b["record_key"] = key
        mid, mo = render_pd_sweep_mo(drug, stem, b)
        entry.update({"model_id": mid, "check_points": check_points(b)})
        current.add(mid)
        if write:
            models_dir.mkdir(parents=True, exist_ok=True)
            p = models_dir / f"{mid}.mo"
            dev = models_dir / f"{mid}.deviation.json"
            dev_text = json.dumps(_deviation_report(drug, key, mid, b), indent=1,
                                  ensure_ascii=False, default=str) + "\n"
            changed = False
            if not p.is_file() or p.read_text(encoding="utf-8") != mo:
                p.write_text(mo, encoding="utf-8"); changed = True
            if not dev.is_file() or dev.read_text(encoding="utf-8") != dev_text:
                dev.write_text(dev_text, encoding="utf-8"); changed = True
            entry["path"] = str(p)
            entry["action"] = "written" if changed else "unchanged"
        out.append(entry)
    if write and prune and models_dir.is_dir():
        for source in sorted(models_dir.glob("*.mo")):
            mid = source.stem
            if mid in current:
                continue
            dev = models_dir / f"{mid}.deviation.json"
            bio = models_dir / f"{mid}.biomarker.json"
            owned = False
            if dev.is_file():
                try:
                    owned = json.loads(dev.read_text(encoding="utf-8")).get("kind") == "pd_sweep"
                except (OSError, ValueError):
                    owned = False
            if bio.is_file():
                try:
                    owned = owned or json.loads(bio.read_text(encoding="utf-8")).get("kind") == \
                        "biomarker_turnover"
                except (OSError, ValueError):
                    pass
            if owned:
                for stale in (source, dev, bio):
                    if stale.is_file():
                        print(f"[engineer_pd] prune stale {stale.name}")
                        stale.unlink()
    return out


def rebuild_drug(drug: str, *, bundle: bool = True) -> dict:
    """Everything downstream of a drug's PD records, in the pipeline's order: the sweep models
    (engineer_pd_sweeps), their SBML / CellML / MATLAB (export.pd_sweep), the simulator
    payloads (export.fmu.write_payloads), the review (reviewer_pd) and the download bundles the
    record page links (pk.bundle).

    The engineer stage of a pipeline run does all five (engineer_agent). A PD-only rebuild that
    called engineer_pd_sweeps and stopped at payloads + review left the Models tab saying 'not
    generated yet' (allopurinol Graham_1996) — the bundles, and the exports they package, were
    never refreshed. Every PD-only rebuild goes through here instead.
    Returns {sweeps, review, bundles}."""
    from pharmacolib.export.fmu import write_payloads
    from pharmacolib.pk import reviewer_pd
    d = paths.find_drug_dir(drug)
    if d is None:
        return {}
    sweeps = engineer_pd_sweeps(drug, write=True)
    live = [e for e in sweeps if e.get("model_id") and not e["binding"].get("refused")]
    if live:
        from pharmacolib.export.pd_sweep import export_drug as pd_export
        pd_export(drug)
    write_payloads(drug, d)
    review = reviewer_pd.review_drug(drug, write=True) or {}
    bundles = {}
    if bundle:
        from pharmacolib.pk.bundle import bundle_drug
        bundles = bundle_drug(drug, quiet=True, report_unlinked=False)
    return {"sweeps": sweeps, "review": review, "bundles": bundles}


def main() -> None:
    ap = argparse.ArgumentParser(description="PD exposure-response sweep emission (PD1–PD3).")
    ap.add_argument("--drug", required=True)
    ap.add_argument("--write", action="store_true", help="write the .mo files into models/modelica/")
    args = ap.parse_args()
    for e in engineer_pd_sweeps(args.drug, write=args.write):
        b = e["binding"]
        if e.get("action") in ("written", "unchanged"):
            print(f"  [{e['action']}]", end="")
        if b.get("refused"):
            print(f"  {e['key']:<40} {b.get('family')!s:<22} refused: {b['refused']}")
            continue
        cp = e["check_points"]
        print(f"  {e['key']:<40} {b['template']:<13} {b.get('mechanism') or '':<3} "
              f"E0={b['E0']:.4g} Emax={b.get('Emax')} EC50={b.get('EC50')} γ={b.get('gamma')} "
              f"slope={b.get('slope')}  → {e['model_id']}"
              + (f"  [{e['path']}]" if e["path"] else ""))
        print(f"      check {cp}  flags={len(b['flags'])} defaulted={b['defaulted']}")


if __name__ == "__main__":
    main()
