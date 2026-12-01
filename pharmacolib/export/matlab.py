#!/usr/bin/env python3
"""
export/matlab.py — generate MATLAB simulation code for a drug's population-PK models.

Two emitters share one parameter struct (pk_params_from_record):

  ode        — portable, NO toolbox: a generic linear-compartment ODE (pk_rhs.m) +
               driver (simulate_pk.m), integrated with ode15s.
  simbiology — richer, requires the SimBiology toolbox: builds the model with
               PKModelDesign (build_sb_pk.m) + driver (simulate_sb.m).

For each reconciled PK record (from engineer_agent.check_pk_params) both emitters get:
  {name}_params.m   a struct with Vc, CL, Vp[], Q[], ka, F, Tlag, dose, route, ncmt
  run_{name}.m      a one-line runner that builds + simulates + plots

Handles 1-, 2-, 3-…-compartment models and the two common routes (oral first-order
absorption, IV bolus). Values are in clinical units (L, L/h, mg, 1/h, h).

Output (default): knowledgebase/drugs/drug_<slug>/models/matlab/{ode,simbiology}/
(sibling of models/modelica/).

Usage:
  python -m pharmacolib.export.matlab tolvaptan
  python -m pharmacolib.export.matlab ibuprofen --variant ode --out /tmp/mlab
"""

from __future__ import annotations

import argparse
import math
import re
from pathlib import Path

from pharmacolib import paths
from pharmacolib.export.network import model_network, runner_words
from pharmacolib.pk.engineer_agent import (
    camel, check_pk_params, pk_model_id, _slug, slugify,
    _CL_IDS, _VC_IDS, _VP_IDS, _Q_IDS, _KA_IDS, _TLAG_IDS, _VSS_IDS, _first_by_ids, _num_f,
    absorption_input, simulation_horizon,
)

# ── unit conversion to clinical units ─────────────────────────────────────────
# volume → L (per-kg multiplied by weight)
_VOL_L = {"l": 1.0, "liter": 1.0, "litre": 1.0, "ml": 1e-3, "dl": 0.1,
          "l/kg": 1.0, "ml/kg": 1e-3}
_VOL_PERKG = {"l/kg", "ml/kg"}
# clearance → L/h
_CL_LH = {"l/h": 1.0, "l/hr": 1.0, "l/hour": 1.0, "l/day": 1/24, "l/d": 1/24,
          "l/min": 60.0, "ml/min": 0.06, "ml/h": 1e-3, "ml/hr": 1e-3,
          "ml/min/kg": 0.06, "ml/kg/min": 0.06, "l/h/kg": 1.0, "l/kg/h": 1.0,
          "l/hr/kg": 1.0, "l/min/kg": 60.0, "l/kg/min": 60.0}
_CL_PERKG = {"ml/min/kg", "ml/kg/min", "l/h/kg", "l/kg/h", "l/hr/kg",
             "l/min/kg", "l/kg/min"}
# first-order rate → 1/h
_RATE_H = {"1/h": 1.0, "1/hr": 1.0, "1/hour": 1.0, "1/min": 60.0, "1/day": 1/24,
           "1/d": 1/24, "1/s": 3600.0}
# time → h
_TIME_H = {"h": 1.0, "hr": 1.0, "hour": 1.0, "min": 1/60, "minute": 1/60,
           "s": 1/3600, "sec": 1/3600, "day": 24.0, "d": 24.0}
# mass → mg
_MASS_MG = {"mg": 1.0, "g": 1000.0, "µg": 1e-3, "ug": 1e-3, "mcg": 1e-3, "kg": 1e6,
            "ng": 1e-6}


def _uk(unit) -> str:
    return re.sub(r"\s+", "", str(unit or "").strip().lower())


# ── record → clean parameter struct ───────────────────────────────────────────

def pk_params_from_record(record: dict, *, weight: float = 70.0, drug: str = "") -> dict | None:
    """Extract a MATLAB/SBML-ready PK parameter dict (clinical units) from a scholar
    interpret() record. Reads value_si (already canonicalised upstream) and converts to
    clinical units; never re-parses raw unit strings. Returns None when the mandatory
    central Vc and CL are absent.

    Keys: ncmt, route ('oral'|'iv_bolus'), Vc[L], CL[L/h], Vp[L list], Q[L/h list],
    ka[1/h], F, Tlag[h], dose[mg]. Peripheral compartments are included only for
    complete (Vp,Q) pairs, so ncmt is trimmed to what the data supports.
    """
    params = record.get("parameters", []) or []
    measured = record.get("measured_compound")

    def _si(ids):
        p = _first_by_ids(params, ids, measured) or _first_by_ids(params, ids)
        return _num_f(p.get("value_si")) if p else None

    cl_si, vc_si = _si(_CL_IDS), _si(_VC_IDS)
    # Vss is the distribution volume of last resort (S20): a record carrying CL and Vss but
    # no Vc/V is a one-compartment model whose volume is Vss. The Modelica emitter has taken
    # that route since S20 (engineer_agent._disposition_ids tiers Vc before Vss, deviation
    # `vss_as_v`), but this struct — which MATLAB, SBML and CellML all share — still demanded
    # a central volume, so those three silently emitted nothing for such a record. Ibuprofen
    # DeGraves_1993_2 had a Modelica model and an FMU on the site with no MATLAB, SBML or
    # CellML beside them for exactly this reason.
    vss_as_v = False
    if not vc_si or vc_si <= 0:
        vss_si = _si(_VSS_IDS)
        if vss_si and vss_si > 0:
            vc_si, vss_as_v = vss_si, True
    if not cl_si or not vc_si or cl_si <= 0 or vc_si <= 0:
        return None
    CL = cl_si * 3.6e6          # m³/s → L/h
    Vc = vc_si * 1e3           # m³   → L

    # peripheral compartment: only when both Q and Vp resolve (single 2nd compartment)
    Vp, Q = [], []
    q_si, vp_si = (None, None) if vss_as_v else (_si(_Q_IDS), _si(_VP_IDS))
    if q_si and vp_si and q_si > 0 and vp_si > 0:
        Vp.append(vp_si * 1e3)
        Q.append(q_si * 3.6e6)
    ncmt = 1 + len(Vp)

    # Same depot decision as the Modelica emitter (engineer_agent.absorption_input): a
    # reported ka, a transit chain, an apparent (/F) parameterization or an enteral route
    # all mean the data had an input phase. 'oral' is this struct's name for that depot.
    ka_p = _first_by_ids(params, _KA_IDS, measured)
    absorption = absorption_input(record, ka_p)
    oral = absorption["enteral"]
    ka_si = absorption["ka_si"]
    ka = ka_si * 3600.0 if ka_si else None            # 1/s → 1/h
    tlag_p = _first_by_ids(params, _TLAG_IDS, measured)
    tlag_si = _num_f(tlag_p.get("value_si")) if tlag_p else None
    Tlag = (tlag_si / 3600.0) if tlag_si is not None else 0.0   # s → h

    # apparent parameterization ⇒ F = 1 (F=Fm=1 invariant); mechanistic ⇒ constant-F if given
    apparent = str(record.get("parameterization", "")).startswith("apparent")
    ba = record.get("bioavailability") or {}
    F = 1.0 if apparent else (_num_f(ba.get("theta")) if ba.get("form") == "constant" else None)
    # A bioavailability is a FRACTION, but interpret stores the number as the paper printed
    # it, and 58 records in the KB print a percentage ("99 %", "43.0"). Taken verbatim that
    # is a 99-fold dose in every emitted model. Convert a plainly-percent value, and refuse
    # anything still outside (0, 1] rather than emit a model nobody could trust.
    if F is not None and F > 1.0:
        F = F / 100.0 if F <= 100.0 else None
    if F is not None and not (0.0 < F <= 1.0):
        F = None
    # the same default the engineer's Modelica model uses: paper → dose-power reference →
    # WHO ATC DDD for the route → 100 mg oral / 10 mg IV (pk.doses.default_dose)
    from pharmacolib.pk import doses as _doses
    dose, _dose_src = _doses.default_dose(record, drug, iv=not oral)

    return {
        "ncmt": ncmt,
        "route": "oral" if oral else "iv_bolus",
        "Vc": round(Vc, 6), "CL": round(CL, 6),
        "Vp": [round(v, 6) for v in Vp], "Q": [round(q, 6) for q in Q],
        "ka": round(ka, 6) if ka else (0.5 if oral else 0.0),
        "F": round(F, 4) if F is not None else (0.9 if oral else 1.0),
        "Tlag": round(Tlag, 6),
        "dose": round(dose, 6),
        "ka_estimated": oral and not ka,
        "F_estimated": F is None,
        "dose_estimated": _dose_src == "library default",
        "dose_source": _dose_src,
        "vss_as_v": vss_as_v,      # Vc is the record's Vss (S20) — a 1C reading of a
                                   # steady-state volume, which the emitters note in their header
    }


_TEMPLATE_DEFAULTS: dict = {}
_MAMMILLARY_RE = re.compile(r"^PK_([123])C(_enteral)?$")


def template_defaults(template: str) -> dict:
    """{parameter: start value} of a library template, read from its compiled FMU's
    modelDescription.xml (knowledgebase/_templates/fmu/<template>.fmu, else the site's
    models/fmu/, where the mammillary templates are published); {} when absent."""
    if template in _TEMPLATE_DEFAULTS:
        return _TEMPLATE_DEFAULTS[template]
    import xml.etree.ElementTree as ET
    import zipfile
    from pharmacolib.export.fmu import templates_dir
    out: dict = {}
    f = templates_dir() / f"{template}.fmu"
    if not f.is_file():
        f = paths.docs_dir() / "models" / "fmu" / f"{template}.fmu"
    try:
        with zipfile.ZipFile(f) as z:
            root = ET.fromstring(z.read("modelDescription.xml"))
        for sv in root.iter("ScalarVariable"):
            real = sv.find("Real")
            if real is not None and real.get("start") is not None:
                out[sv.get("name")] = float(real.get("start"))
    except Exception:
        out = {}
    _TEMPLATE_DEFAULTS[template] = out
    return out


_GL_NUM = r"[-+0-9.eE]+"


def _gl_vec(text: str, name: str) -> list[float] | None:
    """A PK_General_Linear array modifier: `V = {0.1, 0.2}` → [0.1, 0.2]; `fill(0.0, 0)` → []."""
    m = re.search(rf"\b{name}\s*=\s*(\{{[^}}]*\}}|fill\([^)]*\))", text)
    if not m:
        return None
    if m.group(1).startswith("fill"):
        return []
    return [float(x) for x in re.findall(_GL_NUM, m.group(1))]


def _gl_scalar(text: str, name: str) -> float | None:
    m = re.search(rf"\b{name}\s*=\s*({_GL_NUM})\s*[,)]", text)
    return float(m.group(1)) if m else None


def general_linear_from_mo(mo: Path, base: dict | None = None) -> dict | None:
    """The export struct read from a PK_General_Linear model the engineer wrote MAMMILLARY:
    compartment 1 central and the only one eliminated, every other compartment exchanging
    with it through a pair of equal clearances {1, j} / {j, 1}. None for any other shape (a
    real non-mammillary graph has no translation in this struct) or another class.

    The exports read the record with their own resolver while engineer_agent rendered the
    .mo: once the .mo carried its dose, two models still differed — Elinzanetant Willmann_2024
    (4 compartments in the .mo, the first peripheral only in the exports) and Midazolam
    Seng_2014 (V 36.1 L in the .mo, 90 L in the exports)."""
    text = Path(mo).read_text(encoding="utf-8", errors="replace")
    if not re.search(r"extends\s+[\w.]*PK_General_Linear\s*\(", text):
        return None
    n = _gl_scalar(text, "nComp")
    V, CLe, CLg = _gl_vec(text, "V"), _gl_vec(text, "CLelim"), _gl_vec(text, "CLedge")
    edges = [tuple(int(x) for x in e) for e in re.findall(r"\{\s*(\d+)\s*,\s*(\d+)\s*\}",
             (re.search(r"\bedge\s*=\s*(\{.*?\}\s*\})", text, re.S) or [None, ""])[1])]
    if n is None or V is None or CLe is None or CLg is None or len(V) != int(n) or len(CLe) != int(n):
        return None
    n = int(n)
    if (_gl_scalar(text, "centralIdx") or 1) != 1 or any(c for c in CLe[1:]) or CLe[0] <= 0:
        return None
    if len(edges) != len(CLg) or len(edges) != 2 * (n - 1):
        return None
    q = {}
    for (a, b), c in zip(edges, CLg):
        q[(a, b)] = c
    Q = []
    for j in range(2, n + 1):
        if (1, j) not in q or (j, 1) not in q or q[(1, j)] != q[(j, 1)]:
            return None
        Q.append(q[(1, j)])
    oral = "PeriodicDose_Enteral" in text
    ka, tlag = _gl_scalar(text, "ka"), _gl_scalar(text, "Tlag")
    F, dose = _gl_scalar(text, "F"), _gl_scalar(text, "adminMass")
    if dose is None:
        return None
    b = dict(base or {})
    return {
        **b,
        "ncmt": n, "route": "oral" if oral else "iv_bolus",
        "Vc": round(V[0] * 1e3, 6), "CL": round(CLe[0] * 3.6e6, 6),
        "Vp": [round(v * 1e3, 6) for v in V[1:]], "Q": [round(c * 3.6e6, 6) for c in Q],
        "ka": round((ka or 0.0) * 3600.0, 6) if oral else 0.0,
        "F": round(F if F is not None else 1.0, 4) if oral else 1.0,
        "Tlag": round((tlag or 0.0) / 3600.0, 6) if oral else 0.0,
        "dose": round(dose * 1e6, 6),
        "ka_estimated": b.get("ka_estimated", False), "F_estimated": b.get("F_estimated", False),
        "dose_estimated": b.get("dose_estimated", False),
        "dose_source": b.get("dose_source", "the Modelica model"),
        "vss_as_v": b.get("vss_as_v", False),
        "source_model": str(mo),
    }


def pk_params_from_mo(mo: Path, base: dict | None = None) -> dict | None:
    """The export struct read from the CANONICAL Modelica model of a 1C/2C/3C template.

    The exports used to resolve the record themselves (pk_params_from_record) while the
    engineer resolved it for the .mo, and the two resolvers disagreed: different clearance
    ids, F as a percentage, a 2-compartment record built as PK_1C beside a 2-compartment
    MATLAB/SBML/CellML (91 models). The .mo is the model; the exports are its translations, so
    every number here is the .mo's (its value, else the template's default), and *base* (the
    record's struct) only lends its provenance flags. A PK_General_Linear model of mammillary
    shape is read too (general_linear_from_mo). None for a non-mammillary template."""
    from pharmacolib.export.fmu import model_parameters, model_template
    try:
        gl = general_linear_from_mo(mo, base)
    except Exception:
        gl = None
    if gl is not None:
        return gl
    try:
        tmpl = model_template(mo)
    except Exception:
        return None
    m = _MAMMILLARY_RE.match(str(tmpl or ""))
    if not m:
        return None
    v = {**template_defaults(tmpl), **model_parameters(mo)}
    w = v.get("weight", 70.0)
    vol = lambda abs_k, per_kg: v[abs_k] if abs_k in v and per_kg not in v else (   # noqa: E731
        v.get(per_kg, 0.0) * w)
    ncmt = int(m.group(1))
    oral = bool(m.group(2))
    Vc, CL = vol("Vd", "VdPerKg") * 1e3, v.get("Cl", 0.0) * 3.6e6
    if Vc <= 0 or CL <= 0:
        return None
    Q = [v.get(k, 0.0) * 3.6e6 for k in ("k12", "k13")[:ncmt - 1]]
    Vp = [vol(a, b) * 1e3 for a, b in (("Vdp", "VdpPerKg"), ("Vdp2", "Vdp2PerKg"))[:ncmt - 1]]
    b = dict(base or {})
    return {
        **b,
        "ncmt": ncmt, "route": "oral" if oral else "iv_bolus",
        "Vc": round(Vc, 6), "CL": round(CL, 6),
        "Vp": [round(x, 6) for x in Vp], "Q": [round(x, 6) for x in Q],
        "ka": round(v.get("ka", 0.0) * 3600.0, 6) if oral else 0.0,
        "F": round(v.get("F", 1.0), 4) if oral else 1.0,
        "Tlag": round(v.get("Tlag", 0.0) / 3600.0, 6),
        "dose": round(v.get("adminMass", 0.0) * 1e6, 6),
        "ka_estimated": b.get("ka_estimated", False), "F_estimated": b.get("F_estimated", False),
        "dose_estimated": b.get("dose_estimated", False),
        "dose_source": b.get("dose_source", "the Modelica model"),
        "vss_as_v": b.get("vss_as_v", False),
        "source_model": str(mo),
    }


def pk_params_canonical(record: dict, *, drug: str, stem: str, population: str,
                        weight: float = 70.0) -> dict | None:
    """The struct MATLAB, SBML and CellML emit: the canonical .mo's values when the drug has
    that model (models/modelica/<id>.mo on a 1C/2C/3C template), else the record's."""
    base = pk_params_from_record(record, weight=weight, drug=drug)
    try:
        d = paths.find_drug_dir(slugify(drug))
        mo = d / "models" / "modelica" / f"{_model_name(drug, stem, population)}.mo" if d else None
    except Exception:
        mo = None
    if mo is not None and mo.is_file():
        p = pk_params_from_mo(mo, base)
        if p is not None:
            return p
    elif mo is not None and (mo.parent / "_needs_review" / mo.name).is_file():
        return None        # the engineer refused this record: no format ships it
    return base


def output_points(p: dict, tstop_h: float, *, base: int = 500, per_tau: int = 20,
                  cap: int = 20001) -> int:
    """Output points for a 0..tstop_h run: *base*, or enough for *per_tau* samples per time
    constant of the model's fastest process (CL/Vc, Q/Vc, Q/Vp, ka) when *base* is coarser.

    The shipped scripts wrote a fixed grid (500 points; MATLAB every 0.05 h), and a fast IV
    curve decays within a few of those steps: the trapezoid AUC of Clevidipine Ericsson_2001,
    Tetracaine Sam_2009 and 18 others came out > 2 % off a curve that was right at every sample
    (the consistency check's "sampling" FAILs)."""
    try:
        vc = float(p["Vc"])
        rates = [float(p["CL"]) / vc]
        for q, vp in zip(p.get("Q") or [], p.get("Vp") or []):
            rates += [float(q) / vc, float(q) / float(vp)]
        if p.get("route") == "oral" and p.get("ka"):
            rates.append(float(p["ka"]))
        k = max(r for r in rates if r > 0)                          # 1/h
    except (KeyError, TypeError, ValueError, ZeroDivisionError):
        return base
    need = int(math.ceil(tstop_h * k * per_tau)) + 1
    return max(base, min(need, cap))


def _mrow(xs) -> str:
    """MATLAB row vector literal from a list of numbers."""
    return "[" + ", ".join(repr(float(x)) for x in xs) + "]"


def params_m(func_name: str, drug: str, p: dict, source: str) -> str:
    est = [k[:-10] for k in ("ka_estimated", "F_estimated", "dose_estimated") if p.get(k)]
    est_note = f"  % estimated (absent from source): {', '.join(est)}\n" if est else ""
    # A reader must not mistake a steady-state volume for a central one: the record had no
    # Vc/V, so this 1C model is Vss (S20, the same reading the Modelica model records as the
    # `vss_as_v` deviation).
    if p.get("vss_as_v"):
        est_note += ("  % Vc is the record's Vss — no central volume was reported; "
                     "1-compartment reading\n")
    return (
        f"function p = {func_name}()\n"
        f"% Auto-generated population-PK parameters (clinical units).\n"
        f"%   drug: {drug}   source: {source}   route: {p['route']}\n"
        f"{est_note}"
        f"  p.name  = '{func_name}';\n"
        f"  p.drug  = '{drug}';\n"
        f"  p.ncmt  = {p['ncmt']};              % disposition compartments (central + peripheral)\n"
        f"  p.route = '{p['route']}';        % 'oral' | 'iv_bolus'\n"
        f"  p.depot = {'true' if p['route']=='oral' else 'false'};             % oral -> first-order absorption depot\n"
        f"  p.Vc = {float(p['Vc'])};                % central volume [L]\n"
        f"  p.CL = {float(p['CL'])};                % clearance [L/h]\n"
        f"  p.Vp = {_mrow(p['Vp'])};             % peripheral volumes [L]\n"
        f"  p.Q  = {_mrow(p['Q'])};             % inter-compartmental clearances [L/h]\n"
        f"  p.ka = {float(p['ka'])};                % absorption rate [1/h]\n"
        f"  p.F  = {float(p['F'])};                 % bioavailability [0-1]\n"
        f"  p.Tlag = {float(p['Tlag'])};             % absorption lag [h]\n"
        f"  p.dose = {float(p['dose'])};             % dose [mg]\n"
        f"end\n"
    )


def network_params_m(func_name: str, drug: str, net: dict, source: str) -> str:
    """A PK_3M model (export.network) as a MATLAB parameter struct: the linear system
    dA/dt = K*A (+ first-order absorption from a depot) over every compartment of the parent
    and its metabolites, and the compartments whose concentration is reported."""
    from pharmacolib.export.network import family, rate_matrix
    ids, K = rate_matrix(net)
    V = [c["V"] for c in net["compartments"]]
    outs = list(net["outputs"])
    rows = ";\n         ".join(", ".join(repr(float(x)) for x in row) for row in K)
    mw = " ".join(f"{o}={net['molar_masses'][o] * 1000:g} g/mol" for o in net["molar_masses"])

    def q(x):                                        # a MATLAB char literal
        return "'" + str(x).replace("'", "''") + "'"

    return (
        f"function p = {func_name}()\n"
        f"% Auto-generated parent-metabolite PK model (clinical units: mg, L, h).\n"
        f"%   drug: {drug}   source: {source}   {family(net)}\n"
        f"%   dA/dt = K*A; C = A./V. K(i,j) is the rate [1/h] at which compartment j feeds i:\n"
        f"%   a metabolic conversion carries MW_dst/MW_src, so one molecule forms one molecule.\n"
        + (f"%   molar masses: {mw}\n" if mw else "")
        + f"  p.name  = '{func_name}';\n"
        f"  p.drug  = '{drug}';\n"
        f"  p.kind  = 'network';\n"
        f"  p.template = '{net['template']}';\n"
        f"  p.states = {{{', '.join(q(i) for i in ids)}}};\n"
        f"  p.V = {_mrow(V)};          % compartment volumes [L]\n"
        f"  p.K = [{rows}];\n"
        f"  p.route = '{net['route']}';        % 'oral' | 'iv_bolus'\n"
        f"  p.depot = {'true' if net['route'] == 'oral' else 'false'};\n"
        + (f"  p.dose_into = {_mrow([ids.index(c) + 1 for c in net['dose_split']])};   % pools\n"
           f"  p.dose_frac = {_mrow(list(net['dose_split'].values()))};   % fraction A_i of the intake\n"
           if net.get("dose_split") else
           f"  p.dose_into = {ids.index(net['dose_into']) + 1};   % {net['dose_into']}\n") +
        f"  p.ka = {float(net['ka'])};                % absorption rate [1/h]\n"
        f"  p.F  = {float(net['F'])};                 % bioavailability [0-1]\n"
        f"  p.Tlag = {float(net['Tlag'])};             % absorption lag [h] (in dose_start)\n"
        f"  p.dose = {float(net['dose'])};             % dose [mg]\n"
        f"  p.dose_start = {float(net['dose_start'])};   % dose enters from [h] ...\n"
        f"  p.dose_duration = {float(net['dose_duration'])};   % ... at a constant rate for [h]\n"
        f"  p.out_idx = {_mrow([ids.index(net['outputs'][o]) + 1 for o in outs])};\n"
        f"  p.out_names = {{{', '.join(q(o) for o in outs)}}};\n"
        f"  p.out_labels = {{{', '.join(q(net['labels'][o]) for o in outs)}}};\n"
        f"end\n"
    )


# ── static templates (shipped once per variant dir) ───────────────────────────

_PK_RHS_M = """\
function dA = pk_rhs(t, A, p)
% Generic linear PK ODE right-hand side for a 1..N-compartment model.
%   State A = [A_depot(if oral); A_central; A_peripheral_1 ... A_peripheral_{ncmt-1}]
%   Micro-constants from clinical params: k10 = CL/Vc, k1j = Q(j)/Vc, kj1 = Q(j)/Vp(j).
  dA = zeros(numel(A), 1);
  ic = double(p.depot) + 1;                 % index of the central compartment
  if p.depot                                % first-order oral absorption
     dA(1)  = -p.ka * A(1);
     dA(ic) =  p.ka * A(1);
  end
  dA(ic) = dA(ic) - (p.CL / p.Vc) * A(ic);  % elimination from central
  for j = 1:(p.ncmt - 1)                     % peripheral exchanges
     cj  = ic + j;
     k1j = p.Q(j) / p.Vc;
     kj1 = p.Q(j) / p.Vp(j);
     dA(ic) = dA(ic) - k1j * A(ic) + kj1 * A(cj);
     dA(cj) =          k1j * A(ic) - kj1 * A(cj);
  end
end
"""

_SIMULATE_PK_M = """\
function out = simulate_pk(p, tspan)
% Simulate a PK model built from a parameter struct p (see *_params.m).
%   tspan: e.g. 0:0.1:24 (hours). Returns out.t, out.C (central conc [mg/L]),
%   out.Cmax, out.Tmax, out.AUC.
  nstate = double(p.depot) + p.ncmt;        % depot? + central + peripherals
  A0 = zeros(nstate, 1);
  ic = double(p.depot) + 1;
  switch p.route
    case 'iv_bolus'
      A0(ic) = p.dose;                       % straight into central
    case 'oral'
      A0(1)  = p.F * p.dose;                 % F*dose into the depot
    otherwise
      error('unknown route: %s', p.route);
  end
  % No 'NonNegative' mask: it makes Octave's ode15s (IDA) fail at t=0; the linear PK
  % ODEs stay non-negative anyway. ode15s handles stiff (multi-compartment) cases;
  % fall back to ode45 if ode15s is unavailable/unhappy (portable MATLAB + Octave).
  % RelTol 1e-8 and AbsTol a 1e-10 share of the dose (as simulate_network.m). A fixed AbsTol of
  % 1e-12 mg made Octave's ode15s (IDA) fail at t = 0 for every model, so each run fell back
  % to ode45, which crawls on a stiff one (a Q of 3.6e6 L/h ran > 30 min); 1e-6 mg/L was
  % loose for low concentrations.
  % InitialStep: an IV dose into a stiff model (a Q of 3.6e6 L/h, the library default when the
  % paper gives none) made Octave's ode15s (IDA) fail its first step at any tolerance.
  % 1e-6 of the fastest time constant (it must sit well under it: 1e-9 h passed and 7.2e-9 h
  % failed for Flumequine Mevius_1990, whose Q/Vp is 5.7e4 1/h).
  kmax = max([p.CL / p.Vc, p.Q(:).' ./ p.Vc, p.Q(:).' ./ p.Vp(:).', p.ka, 1e-12]);
  opts = odeset('RelTol', 1e-8, 'AbsTol', 1e-10 * max(p.dose, realmin), ...
                'InitialStep', 1e-6 / kmax);
  odef = @(t,A) pk_rhs(t, A, p);
  % Lag time: nothing is absorbed before Tlag, so the dose is given AT Tlag and the samples
  % before it are zero (the Modelica template doses at adminTime + Tlag; this script used to
  % ignore p.Tlag and peak Tlag early).
  tlag = 0;
  if isfield(p, 'Tlag') && ~isempty(p.Tlag), tlag = max(p.Tlag, 0); end
  tspan = tspan(:);
  pre = tspan(tspan < tlag);
  post = tspan(tspan >= tlag);
  if isempty(post)              % the lag outlasts the horizon: nothing absorbed yet
    out.t = tspan; out.C = zeros(numel(tspan), 1);
    out.Cmax = 0; out.Tmax = tspan(1); out.AUC = 0;
    return
  end
  ts = unique([tlag; post]);
  if numel(ts) == 1, ts = [tlag; tlag]; end
  if numel(ts) == 2, ts = linspace(ts(1), ts(2), 3).'; end   % 2 points = solver's own steps
  try
    [t, A] = ode15s(odef, ts, A0, opts);
  catch
    [t, A] = ode45(odef, ts, A0, opts);
  end
  keep = ismember(t, post);
  t = [pre; t(keep)];
  A = [zeros(numel(pre), nstate); A(keep, :)];
  C = A(:, ic) / p.Vc;                        % plasma concentration [mg/L]
  out.t = t; out.C = C;
  [out.Cmax, imax] = max(C);
  out.Tmax = t(imax);
  out.AUC = trapz(t, C);
end
"""

_NETWORK_RHS_M = """\
function dA = network_rhs(t, A, p, dosing)
% Parent-metabolite network: state A = [A_depot (if oral); A_1 ... A_n] in mg.
% dA/dt = K*A over the compartments; while dosing, the dose (F*dose when oral) enters at
% a constant rate (into the depot when oral, then ka*A_depot into p.dose_into).
  off = double(p.depot);
  dA = zeros(numel(A), 1);
  dA(off+1:end) = p.K * A(off+1:end);
  rin = 0;
  if dosing, rin = p.F * p.dose / p.dose_duration; end
  if p.depot
     r = p.ka * A(1);
     dA(1) = rin - r;
     dA(off + p.dose_into) = dA(off + p.dose_into) + r;
  else
     f = 1;
     if isfield(p, 'dose_frac'), f = p.dose_frac(:); end   % a retention function's pools
     dA(off + p.dose_into) = dA(off + p.dose_into) + rin * f;
  end
end
"""

_SIMULATE_NETWORK_M = """\
function out = simulate_network(p, tspan)
% Simulate a parent-metabolite network model (see *_params.m with p.kind = 'network').
%   tspan in hours. Returns out.t, out.C (one column per reported compartment [mg/L]),
%   out.names, out.Cmax, out.Tmax (per column).
  off = double(p.depot);
  A = zeros(off + numel(p.V), 1);
  % integrate piecewise between the dose pulse's edges, so no solver can step across it
  t1 = p.dose_start; t2 = p.dose_start + p.dose_duration;
  edges = unique([tspan(1), min(max([t1, t2], tspan(1)), tspan(end)), tspan(end)]);
  % AbsTol a 1e-10 share of the dose: a fixed 1e-12 mg failed Octave's ode15s (IDA) at t = 0
  kmax = max([abs(diag(p.K)).', p.ka * double(p.depot), 1e-12]);   % InitialStep: see simulate_pk.m
  opts = odeset('RelTol', 1e-8, 'AbsTol', 1e-10 * max(p.dose, realmin), ...
                'InitialStep', 1e-6 / kmax);
  t = []; Y = [];
  for s = 1:numel(edges) - 1
    a = edges(s); b = edges(s + 1);
    ts = unique([a, tspan(tspan > a & tspan < b), b]);
    dosing = (a >= t1) && (b <= t2);
    odef = @(tt, AA) network_rhs(tt, AA, p, dosing);
    if numel(ts) == 2, ts = linspace(a, b, 3); end
    try
      [tt, AA] = ode15s(odef, ts, A(:, end), opts);
    catch
      [tt, AA] = ode45(odef, ts, A(:, end), opts);
    end
    if numel(ts) == 3 && ~any(tspan == ts(2)), tt = tt([1 end]); AA = AA([1 end], :); end
    keep = ismember(tt, tspan);
    if s > 1, keep(1) = false; end
    t = [t; tt(keep)]; Y = [Y; AA(keep, :)];
    A = AA(end, :).';
  end
  C = Y(:, off + p.out_idx) ./ p.V(p.out_idx);
  out.t = t; out.C = C; out.names = p.out_names;
  [out.Cmax, imax] = max(C, [], 1);
  out.Tmax = t(imax).';
end
"""

_RUN_NETWORK_M = """\
% Run: build params, simulate 0..{tstop} h, plot every molecule + save {name}.png/.csv/.json.
% Interactive display (keep the window open):  octave --persist run_{name}.m
here = fileparts(mfilename('fullpath'));
p = {func}();
out = simulate_network(p, linspace(0, {tstop}, {npts}));   % SBML/CellML: 2001 points, at most 0.05 h apart

fig = figure; semilogy(out.t, max(out.C, 1e-12), 'LineWidth', 1.5); grid on;
legend(p.out_labels, 'Location', 'northeast');
xlabel('time [h]'); ylabel('{ylabel}');
title('{drug} — {source} ({title_tail})');
print(fig, fullfile(here, '{name}.png'), '-dpng', '-r150');

fid = fopen(fullfile(here, '{name}.csv'), 'w');
fprintf(fid, 'time_h');
fprintf(fid, ',%s_{suffix}', p.out_names{{:}});
fprintf(fid, '\\n');
fmt = ['%.10g', repmat(',%.10g', 1, numel(p.out_names)), '\\n'];
fprintf(fid, fmt, [out.t(:), out.C].');
fclose(fid);

fid = fopen(fullfile(here, '{name}.json'), 'w');
try
  s.model = '{name}'; s.outputs = p.out_names; s.labels = p.out_labels;
  s.Cmax = out.Cmax; s.Tmax = out.Tmax; s.time_h = out.t(:).';
  for j = 1:numel(p.out_names), s.([p.out_names{{j}} '_{suffix}']) = out.C(:, j).'; end
  fprintf(fid, '%s', jsonencode(s));
catch
  fprintf(fid, '{{"model":"{name}"}}');
end
fclose(fid);

for j = 1:numel(p.out_names)
  fprintf('%s (%s): {peak}=%.4g {unit}  Tmax=%.3g h\\n', p.out_names{{j}}, p.out_labels{{j}}, out.Cmax(j), out.Tmax(j));
end
fprintf('wrote {name}.png, {name}.csv, {name}.json\\n');
"""

_BUILD_SB_M = """\
function [model, dose, variant, obs] = build_sb_pk(p)
% Build a SimBiology PK model from a parameter struct p (see *_params.m).
% Requires the SimBiology toolbox. Uses PKModelDesign for a 1..N-compartment,
% linear-clearance model with IV-bolus or first-order-oral dosing.
  isOral = strcmp(p.route, 'oral');
  pkm = PKModelDesign;
  addCompartment(pkm, 'Central', ...
      'DosingType',          ternary(isOral, 'FirstOrder', 'Bolus'), ...
      'EliminationType',     'linear-clearance', ...
      'HasResponseVariable', true, ...
      'HasLag',              p.Tlag > 0);
  for j = 1:(p.ncmt - 1)
      addCompartment(pkm, sprintf('Peripheral%d', j), ...
          'DosingType', '', 'EliminationType', '', 'HasResponseVariable', false);
  end
  [model, pkmap] = construct(pkm);

  % Names come from the PKModelMap construct() returns, not from guesses: its properties
  % are Dosed (dose targets), Observed (response species), Estimated (parameter names)
  % and LagParameter. PKModelDesign names the clearance Cl_Central, the absorption rate
  % ka_Central and the inter-compartmental clearances Q12, Q13, ... (one per peripheral,
  % in order) — read from Estimated so a renaming SimBiology release cannot break it.
  est = pkmap.Estimated;
  qnames = est(strncmp(est, 'Q', 1));

  % Parameter values via a Variant.
  variant = addvariant(model, [p.name '_params']);
  addcontent(variant, {'compartment', 'Central', 'Capacity', p.Vc});
  addcontent(variant, {'parameter',   'Cl_Central', 'Value', p.CL});
  if isOral
      addcontent(variant, {'parameter', 'ka_Central', 'Value', p.ka});
  end
  for j = 1:(p.ncmt - 1)
      addcontent(variant, {'compartment', sprintf('Peripheral%d', j), 'Capacity', p.Vp(j)});
      addcontent(variant, {'parameter',   qnames{j},                  'Value',    p.Q(j)});
  end

  % Dose (IV bolus or first-order oral; bioavailability folded into the amount).
  dose = sbiodose('dose');
  dose.TargetName = firstname(pkmap.Dosed);
  if isOral
      dose.Amount = p.F * p.dose;
  else
      dose.Amount = p.dose;
  end
  dose.StartTime = 0;
  if p.Tlag > 0
      % the lag parameter exists (HasLag above); give it its value and attach it to the dose
      lag = firstname(pkmap.LagParameter);
      addcontent(variant, {'parameter', lag, 'Value', p.Tlag});
      dose.LagParameterName = lag;
  end
  % Repeated dosing: set dose.Interval = tau; dose.RepeatCount = n-1;

  obs = firstname(pkmap.Observed);
end

function n = firstname(x)
  % a PKModelMap name property is a cell array of names (or one char name)
  if iscell(x), n = x{1}; else, n = x; end
end

function y = ternary(c, a, b)
  if c, y = a; else, y = b; end
end
"""

_SIMULATE_SB_M = """\
function sd = simulate_sb(model, variant, dose, tstop)
% Simulate a SimBiology PK model to tstop hours; plot and return SimData.
  cs = getconfigset(model);
  cs.StopTime = tstop;
  cs.SolverType = 'ode15s';
  sd = sbiosimulate(model, cs, variant, dose);
  sbioplot(sd);
  % Non-compartmental metrics (Cmax/Tmax/AUC/t1/2): nca = sbionca(sd);
end
"""

_RUN_ODE_M = """\
% Run: build params, simulate 0..{tstop} h, plot + save {name}.png/.csv/.json.
% Interactive display (keep the window open):  octave --persist run_{name}.m
here = fileparts(mfilename('fullpath'));
p = {func}();
out = simulate_pk(p, linspace(0, {tstop}, {npts}));   % every 0.05 h, finer for a fast model

% figure (shown on screen if interactive) and PNG (works in MATLAB and Octave)
fig = figure; plot(out.t, out.C, 'LineWidth', 1.5); grid on;
xlabel('time [h]'); ylabel('central concentration [mg/L]');
title('{drug} — {source} ({route})');
print(fig, fullfile(here, '{name}.png'), '-dpng', '-r150');

% CSV (time_h, Cc_mg_per_L)
fid = fopen(fullfile(here, '{name}.csv'), 'w');
fprintf(fid, 'time_h,Cc_mg_per_L\\n');
fprintf(fid, '%.10g,%.10g\\n', [out.t(:), out.C(:)].');
fclose(fid);

% JSON (summary + arrays; jsonencode with a manual fallback for older versions)
fid = fopen(fullfile(here, '{name}.json'), 'w');
try
  s.model = '{name}'; s.Cmax = out.Cmax; s.Tmax = out.Tmax; s.AUC = out.AUC;
  s.time_h = out.t(:).'; s.Cc_mg_per_L = out.C(:).';
  fprintf(fid, '%s', jsonencode(s));
catch
  fprintf(fid, '{{"model":"{name}","Cmax":%g,"Tmax":%g,"AUC":%g}}', out.Cmax, out.Tmax, out.AUC);
end
fclose(fid);

fprintf('Cmax=%.3g mg/L  Tmax=%.3g h  AUC=%.3g mg*h/L\\n', out.Cmax, out.Tmax, out.AUC);
fprintf('wrote {name}.png, {name}.csv, {name}.json\\n');
"""

_RUN_SB_M = """\
% Run (SimBiology): build model + dose, simulate 0..{tstop} h, plot.
p = {func}();
[model, dose, variant] = build_sb_pk(p);
sd = simulate_sb(model, variant, dose, {tstop});
"""


# ── per-drug driver ───────────────────────────────────────────────────────────

def _model_name(drug: str, stem: str, population: str) -> str:
    # Shared canonical id (DrugPascal_AuthorYear_PopulationSlug) — same across Modelica,
    # MATLAB and SBML so a model has one name everywhere.
    return pk_model_id(drug, stem, population)


def export_drug(drug: str, *, out_root: Path | None = None,
                variant: str = "both", tstop: float = 24.0,
                weight: float = 70.0, records: dict | None = None) -> dict:
    """Emit MATLAB code for every reconciled PK record of *drug*. Returns a summary.

    *records* is {uid: interpret_record} from engineer_agent.check_pk_params(). Pass it when
    the caller already has it — engineer_agent_create does — so the two YAML files are read and
    logged ONCE per run instead of once per emitter; omit it and this reads them itself, which
    keeps the standalone CLI working.
    """
    drug_dir = paths.find_drug_dir(slugify(drug))
    base = out_root if out_root else drug_dir / "models" / "matlab"
    records = check_pk_params(drug) if records is None else records
    stats = {"records": 0, "written": 0, "skipped": 0, "variants": []}
    if not records:
        print(f"[matlab] no PK records for {drug!r} (run pk.agent / scholar_agent first).")
        return stats

    do_ode = variant in ("both", "ode")
    do_sb = variant in ("both", "simbiology")
    ode_dir = base / "ode"
    sb_dir = base / "simbiology"
    if do_ode:
        ode_dir.mkdir(parents=True, exist_ok=True)
        (ode_dir / "pk_rhs.m").write_text(_PK_RHS_M, encoding="utf-8")
        (ode_dir / "simulate_pk.m").write_text(_SIMULATE_PK_M, encoding="utf-8")
        (ode_dir / "network_rhs.m").write_text(_NETWORK_RHS_M, encoding="utf-8")
        (ode_dir / "simulate_network.m").write_text(_SIMULATE_NETWORK_M, encoding="utf-8")
        stats["variants"].append("ode")
    if do_sb:
        sb_dir.mkdir(parents=True, exist_ok=True)
        (sb_dir / "build_sb_pk.m").write_text(_BUILD_SB_M, encoding="utf-8")
        (sb_dir / "simulate_sb.m").write_text(_SIMULATE_SB_M, encoding="utf-8")
        stats["variants"].append("simbiology")

    for uid in sorted(records):
        rec = records[uid]
        stats["records"] += 1
        stem, _, population = uid.partition("::")     # uid = "{stem}::{population}"
        population = population or "unspecified"
        # A parent–metabolite record built with PK_3M_*: the whole network, not the parent's
        # mammillary disposition alone. SimBiology's PKModelDesign cannot express a conversion,
        # so that variant is not written for it (the ODE variant is).
        net = model_network(rec, drug, stem, population)
        if net is not None:
            name = _model_name(drug, stem, population)
            func = f"{name}_params"
            rec_tstop = round(max(tstop, simulation_horizon(rec)[0] / 3600.0), 3)
            if do_ode:
                (ode_dir / f"{func}.m").write_text(
                    network_params_m(func, drug, net, source=f"{stem} / {population}"),
                    encoding="utf-8")
                (ode_dir / f"run_{name}.m").write_text(_RUN_NETWORK_M.format(**runner_words(net),
                    func=func, tstop=rec_tstop, drug=drug, source=stem, name=name,
                    # a 0.05 h (180 s) grid clipped a short infusion's peak: Midazolam Xie_2025
                    # Cmax −2.3 %, Doxorubicin PérezBlanco_2016 −10 % ("sampling" FAILs)
                    npts=max(2001, int(round(rec_tstop / 0.05)) + 1)),
                    encoding="utf-8")
            if do_sb:                   # an earlier parent-only SimBiology export is wrong now
                for f in (sb_dir / f"{func}.m", sb_dir / f"run_{name}.m"):
                    f.unlink(missing_ok=True)
            stats["written"] += 1
            print(f"[matlab] {name}  ({net['template']}, {len(net['outputs'])} molecules)")
            continue
        p = pk_params_canonical(rec, drug=drug, stem=stem, population=population, weight=weight)
        if p is None:
            print(f"[matlab] skip {uid} — no usable Vc/CL, or the engineer refused the model")
            stats["skipped"] += 1
            continue
        name = _model_name(drug, stem, population)
        func = f"{name}_params"
        pm = params_m(func, drug, p, source=f"{stem} / {population}")
    # tstop is the FLOOR, not the horizon: a record whose own model needs weeks (a weekly
    # GLP-1 analogue, a monoclonal antibody) gets its own, from
    # engineer_agent.simulation_horizon. A caller that asks for a longer run still wins.
        rec_tstop = round(max(tstop, simulation_horizon(rec)[0] / 3600.0), 3)
        run_ode = _RUN_ODE_M.format(func=func, tstop=rec_tstop, npts=output_points(p, rec_tstop, base=int(round(rec_tstop / 0.05)) + 1), drug=drug,
                                    source=stem, route=p["route"], name=name)
        run_sb = _RUN_SB_M.format(func=func, tstop=rec_tstop)
        if do_ode:
            (ode_dir / f"{func}.m").write_text(pm, encoding="utf-8")
            (ode_dir / f"run_{name}.m").write_text(run_ode, encoding="utf-8")
        if do_sb:
            (sb_dir / f"{func}.m").write_text(pm, encoding="utf-8")
            (sb_dir / f"run_{name}.m").write_text(run_sb, encoding="utf-8")
        stats["written"] += 1
        print(f"[matlab] {name}  ({p['ncmt']}-cmt, {p['route']})")

    print(f"[matlab] {drug}: {stats['written']} model(s) → {base} "
          f"[{', '.join(stats['variants'])}]")
    return stats


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("drug", help="drug generic name (resolved under knowledgebase/drugs/)")
    ap.add_argument("--variant", choices=["both", "ode", "simbiology"], default="both")
    ap.add_argument("--out", help="output root (default: the drug's models/matlab/ dir)")
    ap.add_argument("--stop-time", type=float, default=24.0, help="simulation stop time [h]")
    ap.add_argument("--weight", type=float, default=70.0, help="body weight for per-kg params [kg]")
    args = ap.parse_args()
    export_drug(args.drug, out_root=Path(args.out) if args.out else None,
                variant=args.variant, tstop=args.stop_time, weight=args.weight)


if __name__ == "__main__":
    main()
