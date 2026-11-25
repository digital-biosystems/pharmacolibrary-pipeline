#!/usr/bin/env python3
"""
pk/drugbank_estimate.py — deterministic 1-compartment PK estimate from DrugBank label
fields, used as the FALLBACK model when no accepted population-PK record exists.

A 1-compartment disposition model needs only clearance (CL) and volume of distribution
(Vd). DrugBank's free-text `clearance` / `volume_of_distribution` / `half_life` fields
carry population-average adult values for ~1400 drugs. This module parses them into the
same record schema render_model_body() consumes — no LLM, so no fabrication (the
ibuprofen failure mode where the model invented CL=35/Vd=100 labelled "literature").

When only one of CL/Vd is present plus a half-life, the missing one is derived via
  t½ = ln2 · Vd / CL.

The record is flagged source="estimated", _model="drugbank"; it is a generic adult
average (no populations/covariates) and ranks below any paper popPK model.
"""

from __future__ import annotations

import math
import re
from pathlib import Path

import yaml

# value→absolute converters (L, L/h, h) for the half-life derivation; the generator's
# render_model_body does the final SI conversion from the (value, unit) we emit.
_VD_TO_L = {"l": 1.0, "liter": 1.0, "ml": 1e-3, "dl": 0.1, "l/kg": 1.0, "ml/kg": 1e-3}
_VD_PERKG = {"l/kg", "ml/kg"}
_CL_TO_LH = {
    "l/h": 1.0, "l/hr": 1.0, "l/hour": 1.0, "l/day": 1/24, "l/d": 1/24,
    "l/min": 60.0, "ml/min": 0.06, "ml/h": 1e-3, "ml/hr": 1e-3,
    "ml/min/kg": 0.06, "ml/kg/min": 0.06, "l/h/kg": 1.0, "l/kg/h": 1.0,
    "l/hr/kg": 1.0, "l/min/kg": 60.0, "l/kg/min": 60.0,
}
_CL_PERKG = {"ml/min/kg", "ml/kg/min", "l/h/kg", "l/kg/h", "l/hr/kg",
             "l/min/kg", "l/kg/min"}
_T_TO_H = {"h": 1.0, "hr": 1.0, "hrs": 1.0, "hour": 1.0, "hours": 1.0,
           "min": 1/60, "minute": 1/60, "minutes": 1/60, "day": 24.0, "days": 24.0,
           "d": 24.0}

_NUM = r"(\d+(?:\.\d+)?)"


def _first_qty(text: str, unit_map: dict) -> tuple[float, str] | None:
    """First 'value unit' in *text*. Ranges (3-13) → mean; '± sd' → the central value.
    Returns (value, normalized_unit_key) using the keys of *unit_map*."""
    if not text:
        return None
    units = sorted(unit_map, key=len, reverse=True)
    upat = "|".join(re.escape(u) for u in units)
    # number, optional (range|±|to) second number, optional space, unit
    pat = rf"{_NUM}\s*(?:([-–]|±|\+/-|to)\s*{_NUM}\s*)?\s*({upat})\b"
    m = re.search(pat, text, re.I)
    if not m:
        return None
    v1 = float(m.group(1))
    sep, v2, unit = m.group(2), m.group(3), m.group(4).lower()
    if sep in ("-", "–", "to") and v2:
        v1 = (v1 + float(v2)) / 2.0          # range → midpoint
    # '±' → keep central value v1
    return v1, unit


def drugbank_pk_estimate(drug_dir: Path, generic: str, *, weight: float = 70.0
                         ) -> dict | None:
    """Parse sources/drugbank.yaml PK fields into a 1-compartment record, or None when
    CL and Vd can be neither parsed nor derived."""
    db_path = drug_dir / "sources" / "drugbank.yaml"
    if not db_path.is_file():
        return None
    try:
        db = yaml.safe_load(db_path.read_text(encoding="utf-8")) or {}
    except yaml.YAMLError:
        return None

    cl = _first_qty(db.get("clearance") or "", _CL_TO_LH)
    vd = _first_qty(db.get("volume_of_distribution") or "", _VD_TO_L)
    t12 = _first_qty(db.get("half_life") or "", _T_TO_H)

    raw_cl = (db.get("clearance") or "").strip()
    raw_vd = (db.get("volume_of_distribution") or "").strip()
    derived = []

    def _abs_L(qty):
        v, u = qty
        return v * _VD_TO_L[u] * (weight if u in _VD_PERKG else 1.0)

    def _abs_Lh(qty):
        v, u = qty
        return v * _CL_TO_LH[u] * (weight if u in _CL_PERKG else 1.0)

    # derive the missing one from t½ = ln2 · Vd / CL
    if cl and not vd and t12:
        vd_L = _abs_Lh(cl) * (_t := t12[0] * _T_TO_H[t12[1]]) / math.log(2)
        vd = (vd_L, "l")
        derived.append(f"Vd derived from CL and t½ ({raw_cl or '?'}; t½)")
    elif vd and not cl and t12:
        cl_Lh = math.log(2) * _abs_L(vd) / (t12[0] * _T_TO_H[t12[1]])
        cl = (cl_Lh, "l/h")
        derived.append(f"CL derived from Vd and t½ ({raw_vd or '?'}; t½)")

    if not (cl and vd):
        return None

    # optional oral bioavailability from the absorption text ("bioavailability of 80%")
    F = None
    absn = db.get("absorption") or ""
    mb = re.search(r"bioavailab\w*[^%\d]{0,40}?(\d{1,3}(?:\.\d+)?)\s*%", absn, re.I)
    if mb:
        try:
            F = max(0.0, min(1.0, float(mb.group(1)) / 100.0))
        except ValueError:
            F = None

    note = ("1-compartment estimate from DrugBank label PK fields (population-average "
            f"adult; assumed weight {weight:.0f} kg). "
            f"CL source: '{raw_cl[:80] or 'derived'}'. Vd source: '{raw_vd[:80] or 'derived'}'.")
    if derived:
        note += " " + "; ".join(derived) + "."

    return {
        "drug": generic,
        "pk_description": "DrugBank label estimate (typical adult)",
        "number_of_compartments": 1,
        "volume_of_distribution": round(vd[0], 4),
        "volume_of_distribution_unit": vd[1],
        "volume_of_distribution_notes": "from DrugBank label",
        "clearance": round(cl[0], 4),
        "clearance_unit": cl[1],
        "clearance_notes": "from DrugBank label",
        "peripheral_vd": [], "peripheral_vd_unit": [],
        "central_peripheral_clearance": [], "central_peripheral_clearance_unit": [],
        "routes": [{
            "administering_route": "oral",
            "bioavailability": F,
            "ka": None, "ka_unit": "1/h", "Tlag": None, "Tlag_unit": "min",
            "dose": None, "dose_unit": "mg", "dose_duration": None,
            "source": "drugbank", "notes": "",
        }],
        "source": "estimated",
        "notes": note,
        "llm_id": "drugbank-label",
        "_source_paper": "DrugBankEstimate",
        "_population": "DrugBank label estimate",
        "_model": "drugbank",
    }
