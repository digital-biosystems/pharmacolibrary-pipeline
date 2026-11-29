#!/usr/bin/env python3
"""
export/cellml.py — generate CellML 2.0 models for a drug's population-PK parameter sets.

The fourth emitter, after Modelica, MATLAB and SBML, and like SBML it is a pure consumer
of export.matlab.pk_params_from_record: the SAME clinical-unit parameter struct and the
SAME micro-rate constants, so all four formats stay numerically identical by construction
rather than by agreement.

Model (amounts; volumes live in the micro-rate constants, exactly as in export.sbml):
  variables   A_depot (oral only), A_central, A_p1 … A_p{ncmt-1}, Cc
  constants   Vc, k10 = CL/Vc, ka, kcp{j} = Q(j)/Vc, kpc{j} = Q(j)/Vp(j)
  ODEs        d(A_depot)/dt   = -ka·A_depot          (0 while t < Tlag)
              d(A_central)/dt =  ka·A_depot - k10·A_central - Σ(kcp_j·A_central - kpc_j·A_pj)
              d(A_pj)/dt      =  kcp_j·A_central - kpc_j·A_pj
  output      Cc = A_central / Vc
  dose        IV bolus → A_central(0) = dose ; oral → A_depot(0) = F·dose

Everything lives in ONE component, so no <connection> plumbing is needed.

UNITS ARE REAL, not dimensionless. CellML validates units, which SBML does not, so a unit
slip here is caught at validation rather than surviving into a plot. Time hours, volume
litres, amount milligrams, Cc mg/L.

Tlag IS applied, as a MathML piecewise guard on the absorption flux: nothing leaves the depot
before the lag, and the dose is not rescaled, so all of it still arrives — only later. CellML
2.0 has no events, and it does not need them for this. export.sbml gates its absorption
kinetic law with the identical construct, so the two formats stay in step.

Each model also gets a headless runner (run_{name}.py) that simulates it and writes
{name}.csv, {name}.json and {name}.png next to the .cellml — the same shape export.sbml
emits. scripts/cellml/runcellml.sh is the general-purpose equivalent for any CellML file.
Both need `pip install libcellml` (0.6 or 0.7+).

Usage:
  python -m pharmacolib.export.cellml tolvaptan
  python -m pharmacolib.export.cellml ibuprofen --out /tmp/cellml
"""
from __future__ import annotations

import argparse
from pathlib import Path
from xml.sax.saxutils import escape

from pharmacolib import paths
from pharmacolib.pk.engineer_agent import check_pk_params, slugify
from pharmacolib.export.matlab import output_points, pk_params_canonical, pk_params_from_record, _model_name
from pharmacolib.export.network import model_network, runner_words
from pharmacolib.pk.engineer_agent import simulation_horizon

CELLML_NS = "http://www.cellml.org/cellml/2.0#"
MATHML_NS = "http://www.w3.org/1998/Math/MathML"

# Standard CellML 2.0 units cover second, gram and litre; hour is not standard, so it is
# derived. Everything else is built from those three.
_UNITS = """  <units name="hour">
    <unit units="second" multiplier="3600"/>
  </units>
  <units name="milligram">
    <unit units="gram" prefix="milli"/>
  </units>
  <units name="per_hour">
    <unit units="hour" exponent="-1"/>
  </units>
  <units name="mg_per_hour">
    <unit units="milligram"/>
    <unit units="hour" exponent="-1"/>
  </units>
  <units name="mg_per_litre">
    <unit units="milligram"/>
    <unit units="litre" exponent="-1"/>
  </units>
"""


def _model_family(p: dict) -> str:
    route = "oral" if p["route"] == "oral" else "IV bolus"
    return f"{p['ncmt']}-compartment {route}"


def _var(name: str, units: str, init=None) -> str:
    iv = f' initial_value="{init:.10g}"' if isinstance(init, (int, float)) else ""
    return f'    <variable name="{name}" units="{units}"{iv}/>\n'


def _ci(n: str) -> str:
    return f"<ci>{n}</ci>"


def _times(*terms: str) -> str:
    return "<apply><times/>" + "".join(terms) + "</apply>"


def _ode(state: str, rhs: str) -> str:
    """d(state)/dt = rhs, as MathML content markup."""
    return ("      <apply><eq/>\n"
            "        <apply><diff/><bvar><ci>t</ci></bvar>"
            f"<ci>{state}</ci></apply>\n"
            f"        {rhs}\n"
            "      </apply>\n")


def build_pk_cellml(p: dict, *, name: str = "pk_model", notes: str = "") -> str:
    """Build a CellML 2.0 document string for the PK parameter struct *p*.

    Generic over (ncmt, route), like build_pk_sbml: oral adds an absorption depot and each
    peripheral adds a reversible distribution term.
    """
    oral = p["route"] == "oral"
    ncmt = int(p["ncmt"])
    dose, F = float(p["dose"]), float(p["F"])

    vars_: list[str] = [_var("t", "hour")]
    if oral:
        vars_.append(_var("A_depot", "milligram", F * dose))
    vars_.append(_var("A_central", "milligram", 0.0 if oral else dose))
    for j in range(1, ncmt):
        vars_.append(_var(f"A_p{j}", "milligram", 0.0))
    vars_.append(_var("Cc", "mg_per_litre"))
    vars_.append(_var("Vc", "litre", float(p["Vc"])))
    vars_.append(_var("k10", "per_hour", float(p["CL"]) / float(p["Vc"])))
    if oral:
        vars_.append(_var("ka", "per_hour", float(p["ka"])))
        vars_.append(_var("Tlag", "hour", float(p.get("Tlag") or 0.0)))
    for j in range(1, ncmt):
        vars_.append(_var(f"kcp{j}", "per_hour", float(p["Q"][j - 1]) / float(p["Vc"])))
        vars_.append(_var(f"kpc{j}", "per_hour", float(p["Q"][j - 1]) / float(p["Vp"][j - 1])))

    tlag = float(p.get("Tlag") or 0.0)

    def _absorption() -> str:
        """ka*A_depot, gated on t >= Tlag. Nothing leaves the depot before the lag; the dose
        is not rescaled, so all of it still arrives, only later. Identical in effect to the
        piecewise kinetic law export.sbml uses, so the formats stay in step."""
        flux = _times(_ci("ka"), _ci("A_depot"))
        if not tlag:
            return flux
        return ("<piecewise>"
                '<piece><cn cellml:units="mg_per_hour">0</cn>' 
                "<apply><lt/><ci>t</ci><ci>Tlag</ci></apply></piece>"
                f"<otherwise>{flux}</otherwise>"
                "</piecewise>")

    eqs: list[str] = []
    if oral:
        eqs.append(_ode("A_depot", f"<apply><minus/>{_absorption()}</apply>"))

    # central: + absorption, - elimination, -/+ each peripheral exchange
    terms: list[str] = []
    if oral:
        terms.append(("+", _absorption()))
    terms.append(("-", _times(_ci("k10"), _ci("A_central"))))
    for j in range(1, ncmt):
        terms.append(("-", _times(_ci(f"kcp{j}"), _ci("A_central"))))
        terms.append(("+", _times(_ci(f"kpc{j}"), _ci(f"A_p{j}"))))
    rhs = terms[0][1] if terms[0][0] == "+" else f"<apply><minus/>{terms[0][1]}</apply>"
    for sign, term in terms[1:]:
        op = "plus" if sign == "+" else "minus"
        rhs = f"<apply><{op}/>{rhs}{term}</apply>"
    eqs.append(_ode("A_central", rhs))

    for j in range(1, ncmt):
        eqs.append(_ode(f"A_p{j}",
                        "<apply><minus/>" +
                        _times(_ci(f"kcp{j}"), _ci("A_central")) +
                        _times(_ci(f"kpc{j}"), _ci(f"A_p{j}")) + "</apply>"))

    eqs.append("      <apply><eq/><ci>Cc</ci>"
               "<apply><divide/><ci>A_central</ci><ci>Vc</ci></apply></apply>\n")

    note = (f"{notes} Family: {_model_family(p)}. Units: time hours, volume L, amount mg; "
            f"Cc in mg/L. Tlag is not applied (matches export.sbml).").strip()
    return (
        '<?xml version="1.0" encoding="UTF-8"?>\n'
        f'<!-- {escape(note)} -->\n'
        f'<model xmlns="{CELLML_NS}" name="{name}">\n'
        + _UNITS +
        '  <component name="pk">\n'
        + "".join(vars_) +
        f'    <math xmlns="{MATHML_NS}" xmlns:cellml="{CELLML_NS}">\n'
        + "".join(eqs) +
        "    </math>\n"
        "  </component>\n"
        "</model>\n")


def build_network_cellml(net: dict, *, name: str = "pk_model", notes: str = "") -> str:
    """A PK_3M parent–metabolite model (export.network) as CellML 2.0: one amount ODE per
    compartment (plus the absorption depot when oral), the dose as a zero-order input over the
    template's own pulse, and C_* = A/V per reported molecule. A metabolic conversion
    forms r = MW_dst/MW_src mg per mg converted."""
    from pharmacolib.export.network import family

    oral = net["route"] == "oral"
    vars_: list[str] = [_var("t", "hour")]
    if oral:
        vars_ += [_var("A_depot", "milligram", 0.0), _var("ka", "per_hour", float(net["ka"]))]
    for c in net["compartments"]:
        vars_ += [_var(f"A_{c['id']}", "milligram", 0.0),
                  _var(f"V_{c['id']}", "litre", float(c["V"]))]
    vars_ += [_var("dose", "milligram", float(net["dose"])),
              _var("F", "dimensionless", float(net["F"])),
              _var("t_dose", "hour", float(net["dose_start"])),
              _var("dose_duration", "hour", float(net["dose_duration"])),
              _var("rate_in", "mg_per_hour")]
    split = net.get("dose_split") if not oral else None
    for cid, frac in (split or {}).items():
        vars_.append(_var(f"frac_{cid}", "dimensionless", float(frac)))
    for t in net["transfers"]:
        vars_.append(_var(f"k_{t['src']}_{t['dst']}", "per_hour", float(t["k"])))
        if abs(t["ratio"] - 1.0) >= 1e-12:
            vars_.append(_var(f"r_{t['src']}_{t['dst']}", "dimensionless", float(t["ratio"])))
    for e in net["eliminations"]:
        vars_.append(_var(f"kel_{e['src']}", "per_hour", float(e["k"])))
    for o in net["outputs"]:
        vars_.append(_var(o, "mg_per_litre"))

    # dose pulse: F*dose/dose_duration on [t_dose, t_dose + dose_duration)
    eqs = ["      <apply><eq/><ci>rate_in</ci><piecewise><piece>"
           "<apply><divide/>" + _times(_ci("F"), _ci("dose")) + "<ci>dose_duration</ci></apply>"
           "<apply><and/><apply><geq/><ci>t</ci><ci>t_dose</ci></apply>"
           "<apply><lt/><ci>t</ci><apply><plus/><ci>t_dose</ci><ci>dose_duration</ci></apply>"
           "</apply></apply></piece>"
           '<otherwise><cn cellml:units="mg_per_hour">0</cn></otherwise></piecewise></apply>\n']
    if split:
        # a retention function: the intake divides into its pools by their fractions A_i
        terms: dict[str, list] = {cid: [("+", _times(_ci(f"frac_{cid}"), _ci("rate_in")))]
                                  for cid in split}
    else:
        terms = {("depot" if oral else net["dose_into"]): [("+", _ci("rate_in"))]}
    if oral:
        flux = _times(_ci("ka"), _ci("A_depot"))
        terms["depot"].append(("-", flux))
        terms.setdefault(net["dose_into"], []).append(("+", flux))
    for t in net["transfers"]:
        flux = _times(_ci(f"k_{t['src']}_{t['dst']}"), _ci(f"A_{t['src']}"))
        terms.setdefault(t["src"], []).append(("-", flux))
        gain = flux if abs(t["ratio"] - 1.0) < 1e-12 else \
            _times(_ci(f"r_{t['src']}_{t['dst']}"), _ci(f"k_{t['src']}_{t['dst']}"), _ci(f"A_{t['src']}"))
        terms.setdefault(t["dst"], []).append(("+", gain))
    for e in net["eliminations"]:
        terms.setdefault(e["src"], []).append(
            ("-", _times(_ci(f"kel_{e['src']}"), _ci(f"A_{e['src']}"))))
    states = (["depot"] if oral else []) + [c["id"] for c in net["compartments"]]
    for sid in states:
        ts = terms.get(sid) or []
        if not ts:
            rhs = '<cn cellml:units="mg_per_hour">0</cn>'
        else:
            rhs = ts[0][1] if ts[0][0] == "+" else f"<apply><minus/>{ts[0][1]}</apply>"
            for sign, term in ts[1:]:
                rhs = f"<apply><{'plus' if sign == '+' else 'minus'}/>{rhs}{term}</apply>"
        eqs.append(_ode(f"A_{sid}", rhs))
    for o, cid in net["outputs"].items():
        eqs.append(f"      <apply><eq/><ci>{o}</ci>"
                   f"<apply><divide/><ci>A_{cid}</ci><ci>V_{cid}</ci></apply></apply>\n")

    labels = ", ".join(f"{o} = {net['labels'][o]}" for o in net["outputs"])
    note = (f"{notes} Family: {family(net)}. Outputs: {labels}. Units: time hours, volume L, "
            f"amount mg; concentrations in mg/L.").strip()
    return (
        '<?xml version="1.0" encoding="UTF-8"?>\n'
        f'<!-- {escape(note)} -->\n'
        f'<model xmlns="{CELLML_NS}" name="{name}">\n'
        + _UNITS +
        '  <component name="pk">\n'
        + "".join(vars_) +
        f'    <math xmlns="{MATHML_NS}" xmlns:cellml="{CELLML_NS}">\n'
        + "".join(eqs) +
        "    </math>\n"
        "  </component>\n"
        "</model>\n")


# ── named family wrappers (thin; the generic builder does the work) ───────────

def _fixed(ncmt: int, route: str, **overrides) -> dict:
    p = {"ncmt": ncmt, "route": route, "Vc": 10.0, "CL": 5.0, "Vp": [], "Q": [],
         "ka": 0.5, "F": 1.0, "Tlag": 0.0, "dose": 100.0}
    p.update(overrides)
    return p


def one_compartment_iv(**kw):    return build_pk_cellml(_fixed(1, "iv_bolus", **kw))
def one_compartment_oral(**kw):  return build_pk_cellml(_fixed(1, "oral", **kw))
def two_compartment_iv(**kw):    return build_pk_cellml(_fixed(2, "iv_bolus", **kw))
def two_compartment_oral(**kw):  return build_pk_cellml(_fixed(2, "oral", **kw))


# ── per-model runner ─────────────────────────────────────────────────────────
# Self-contained, like export.sbml's, so a model directory is runnable on its own. CellML
# needs one more step than the other formats: libCellML deliberately does not solve anything,
# it parses/validates/analyses and GENERATES CODE, so the runner generates the Python and
# integrates it with SciPy. scripts/cellml/runcellml.py is the general-purpose version of the
# same pipeline for any CellML file.
_RUNNER_PY = '''\
#!/usr/bin/env python3
"""Simulate {name}.cellml (0..{tstop} h) and write results.

Headless-friendly: writes {name}.csv, {name}.json and {name}.png next to this script
(no interactive window). Requires `libcellml` (pip install libcellml), scipy and matplotlib.
"""
import json
import os

import matplotlib
matplotlib.use("Agg")                 # non-interactive backend: render straight to PNG
import matplotlib.pyplot as plt
import numpy as np
import libcellml as lc
from scipy.integrate import solve_ivp

BASE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "{name}")

# CellML -> Python with libCellML; validation or analysis failing means the model is not a
# solvable ODE system. The generated code's API changed in libCellML 0.7 (separate constant,
# computed-constant and algebraic arrays; implementationCode(model, profile)): both are handled,
# so this runs with libCellML 0.6 and 0.7+.
NAME = os.path.basename(BASE)
model = lc.Parser().parseModel(open(BASE + ".cellml").read())
validator = lc.Validator(); validator.validateModel(model)
if validator.errorCount():
    raise SystemExit(NAME + ".cellml is not valid: " + validator.error(0).description())
analyser = lc.Analyser(); analyser.analyseModel(model)
if analyser.errorCount():
    raise SystemExit(NAME + ".cellml is not solvable: " + analyser.error(0).description())
profile = lc.GeneratorProfile(lc.GeneratorProfile.Profile.PYTHON)
generator = lc.Generator()
if hasattr(generator, "setModel"):                         # libCellML < 0.7
    generator.setProfile(profile)
    generator.setModel(analyser.model())
    code = generator.implementationCode()
else:                                                      # libCellML >= 0.7
    code = generator.implementationCode(analyser.analyserModel(), profile)
ns = {{}}
exec(compile(code, "<generated>", "exec"), ns)
new_states = ns["create_states_array"]
if "create_variables_array" in ns:                         # < 0.7: one variables array
    states, _v = new_states(), ns["create_variables_array"]()
    ns["initialise_variables"](states, new_states(), _v)
    ns["compute_computed_constants"](_v)
    _names = [i["name"] for i in ns.get("VARIABLE_INFO", [])]

    def rhs(t, y):
        r = new_states()
        ns["compute_rates"](t, list(y), r, _v)
        return list(r)

    def values_at(t, y):
        v = list(_v)
        ns["compute_variables"](t, list(y), new_states(), v)
        return dict(zip(_names, v))
else:
    _pick = lambda *ks: next(ns[k] for k in ks if k in ns)   # noqa: E731
    states, _r0 = new_states(), new_states()
    _c = ns["create_constants_array"]()
    _cc = ns["create_computed_constants_array"]()
    _a = _pick("create_algebraic_variables_array", "create_algebraic_array")()
    _pick("initialise_arrays", "initialise_variables")(states, _r0, _c, _cc, _a)
    ns["compute_computed_constants"](0.0, states, _r0, _c, _cc, _a)
    _info = (ns.get("CONSTANT_INFO", []), ns.get("COMPUTED_CONSTANT_INFO", []),
             ns.get("ALGEBRAIC_VARIABLE_INFO", ns.get("ALGEBRAIC_INFO", [])))

    def rhs(t, y):
        r = new_states()
        ns["compute_rates"](t, list(y), r, _c, _cc, _a)
        return list(r)

    def values_at(t, y):
        a = list(_a)
        ns["compute_variables"](t, list(y), new_states(), _c, _cc, a)
        out = {{}}
        for info, arr in zip(_info, (_c, _cc, a)):
            out.update({{i["name"]: x for i, x in zip(info, arr)}})
        return out

t_eval = np.linspace(0.0, {tstop}, {npts})
sol = solve_ivp(rhs, (0.0, {tstop}), list(states), t_eval=t_eval,
                method="LSODA", rtol=1e-8, atol=1e-10)
if not sol.success:
    raise SystemExit("integration failed: " + sol.message)

# Cc is algebraic (Cc = A_central/Vc), so it is recomputed along the trajectory rather than
# integrated.
if "Cc" not in values_at(0.0, states):
    raise SystemExit("no Cc variable in {name}.cellml")
Cc = [float(values_at(tk, sol.y[:, k])["Cc"]) for k, tk in enumerate(sol.t)]
t = [float(x) for x in sol.t]

# machine-readable outputs
with open(BASE + ".csv", "w") as f:
    f.write("time_h,Cc_mg_per_L\\n")
    for ti, ci in zip(t, Cc):
        f.write("%r,%r\\n" % (ti, ci))
with open(BASE + ".json", "w") as f:
    json.dump({{"model": "{name}", "stop_time_h": {tstop},
               "time_h": t, "Cc_mg_per_L": Cc}}, f, indent=2)

# plot to PNG (named after the model)
plt.figure()
plt.plot(t, Cc, linewidth=1.5)
plt.xlabel("time [h]"); plt.ylabel("central concentration [mg/L]")
plt.title("{name}"); plt.grid(True, alpha=0.3); plt.tight_layout()
plt.savefig(BASE + ".png", dpi=150)

print("wrote %s.csv, %s.json, %s.png" % (BASE, BASE, BASE))
'''


_RUNNER_NETWORK_PY = '''\
#!/usr/bin/env python3
"""Simulate {name}.cellml (0..{tstop} h) — {what} — and write
{name}.csv, {name}.json and {name}.png. Requires libcellml, scipy and matplotlib."""
import json
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import libcellml as lc
from scipy.integrate import solve_ivp

BASE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "{name}")
OUT = {outs!r}                        # output -> molecule
EDGES = {edges!r}                     # the dose pulse [h]: integrated piecewise across it

# CellML -> Python with libCellML; validation or analysis failing means the model is not a
# solvable ODE system. The generated code's API changed in libCellML 0.7 (separate constant,
# computed-constant and algebraic arrays; implementationCode(model, profile)): both are handled,
# so this runs with libCellML 0.6 and 0.7+.
NAME = os.path.basename(BASE)
model = lc.Parser().parseModel(open(BASE + ".cellml").read())
validator = lc.Validator(); validator.validateModel(model)
if validator.errorCount():
    raise SystemExit(NAME + ".cellml is not valid: " + validator.error(0).description())
analyser = lc.Analyser(); analyser.analyseModel(model)
if analyser.errorCount():
    raise SystemExit(NAME + ".cellml is not solvable: " + analyser.error(0).description())
profile = lc.GeneratorProfile(lc.GeneratorProfile.Profile.PYTHON)
generator = lc.Generator()
if hasattr(generator, "setModel"):                         # libCellML < 0.7
    generator.setProfile(profile)
    generator.setModel(analyser.model())
    code = generator.implementationCode()
else:                                                      # libCellML >= 0.7
    code = generator.implementationCode(analyser.analyserModel(), profile)
ns = {{}}
exec(compile(code, "<generated>", "exec"), ns)
new_states = ns["create_states_array"]
if "create_variables_array" in ns:                         # < 0.7: one variables array
    states, _v = new_states(), ns["create_variables_array"]()
    ns["initialise_variables"](states, new_states(), _v)
    ns["compute_computed_constants"](_v)
    _names = [i["name"] for i in ns.get("VARIABLE_INFO", [])]

    def rhs(t, y):
        r = new_states()
        ns["compute_rates"](t, list(y), r, _v)
        return list(r)

    def values_at(t, y):
        v = list(_v)
        ns["compute_variables"](t, list(y), new_states(), v)
        return dict(zip(_names, v))
else:
    _pick = lambda *ks: next(ns[k] for k in ks if k in ns)   # noqa: E731
    states, _r0 = new_states(), new_states()
    _c = ns["create_constants_array"]()
    _cc = ns["create_computed_constants_array"]()
    _a = _pick("create_algebraic_variables_array", "create_algebraic_array")()
    _pick("initialise_arrays", "initialise_variables")(states, _r0, _c, _cc, _a)
    ns["compute_computed_constants"](0.0, states, _r0, _c, _cc, _a)
    _info = (ns.get("CONSTANT_INFO", []), ns.get("COMPUTED_CONSTANT_INFO", []),
             ns.get("ALGEBRAIC_VARIABLE_INFO", ns.get("ALGEBRAIC_INFO", [])))

    def rhs(t, y):
        r = new_states()
        ns["compute_rates"](t, list(y), r, _c, _cc, _a)
        return list(r)

    def values_at(t, y):
        a = list(_a)
        ns["compute_variables"](t, list(y), new_states(), _c, _cc, a)
        out = {{}}
        for info, arr in zip(_info, (_c, _cc, a)):
            out.update({{i["name"]: x for i, x in zip(info, arr)}})
        return out

t_eval = np.linspace(0.0, {tstop}, 2001)
cuts = sorted({{0.0, {tstop}, *[e for e in EDGES if 0.0 < e < {tstop}]}})
ts, ys, y0 = [], [], list(states)
for a, b in zip(cuts[:-1], cuts[1:]):
    te = t_eval[(t_eval >= a) & (t_eval <= b)]
    sol = solve_ivp(rhs, (a, b), y0, t_eval=np.unique(np.r_[a, te, b]),
                    method="LSODA", rtol=1e-10, atol=1e-12)
    if not sol.success:
        raise SystemExit("integration failed: " + sol.message)
    keep = np.isin(sol.t, t_eval) & ((sol.t > a) if ts else True)
    ts += list(sol.t[keep]); ys += list(sol.y[:, keep].T); y0 = list(sol.y[:, -1])

cols = {{o: [] for o in OUT}}
for tk, yk in zip(ts, ys):
    v = values_at(tk, yk)
    for o in OUT:
        cols[o].append(float(v[o]))
t = [float(x) for x in ts]

with open(BASE + ".csv", "w") as f:
    f.write("time_h," + ",".join(o + "_{suffix}" for o in OUT) + "\\n")
    for k, ti in enumerate(t):
        f.write("%r," % ti + ",".join("%r" % cols[o][k] for o in OUT) + "\\n")
with open(BASE + ".json", "w") as f:
    json.dump({{"model": "{name}", "stop_time_h": {tstop}, "labels": OUT, "time_h": t,
               **{{o + "_{suffix}": cols[o] for o in OUT}}}}, f, indent=2)
plt.figure()
for o in OUT:
    plt.semilogy(t, [max(c, 1e-12) for c in cols[o]], linewidth=1.5, label=f"{{OUT[o]}} ({{o}})")
plt.xlabel("time [h]"); plt.ylabel("{ylabel}"); plt.legend()
plt.title("{name}"); plt.grid(True, alpha=0.3); plt.tight_layout()
plt.savefig(BASE + ".png", dpi=150)
print("wrote %s.csv, %s.json, %s.png" % (BASE, BASE, BASE))
'''


def export_drug(drug: str, *, out_root: Path | None = None, tstop: float = 24.0,
                runner: bool = True, weight: float = 70.0,
                records: dict | None = None) -> dict:
    """Emit a .cellml file per reconciled PK record of *drug*. Returns a summary.

    Deliberately the same record selection and the same model NAME as export.sbml — it walks
    check_pk_params(drug) and calls the shared _model_name — so a record yields the same model
    id in every format and the outputs can be compared file for file.

    *records* is {uid: interpret_record} from engineer_agent.check_pk_params(). Pass it when
    the caller already has it — engineer_agent_create does — so the two YAML files are read and
    logged ONCE per run instead of once per emitter; omit it and this reads them itself, which
    keeps the standalone CLI working.
    """
    drug_dir = paths.find_drug_dir(slugify(drug))
    base = out_root if out_root else drug_dir / "models" / "cellml"
    records = check_pk_params(drug) if records is None else records
    stats = {"records": 0, "written": 0, "skipped": 0}
    if not records:
        print(f"[cellml] no PK records for {drug!r} (run pk.agent / scholar_agent first).")
        return stats

    base.mkdir(parents=True, exist_ok=True)
    for uid in sorted(records):
        rec = records[uid]
        stats["records"] += 1
        stem, _, population = uid.partition("::")
        population = population or "unspecified"
        net = model_network(rec, drug, stem, population)
        if net is not None:                           # parent + metabolites (PK_3M_*)
            name = _model_name(drug, stem, population)
            try:
                xml = build_network_cellml(net, name=name,
                                           notes=f"{drug}; source {stem}; {population}.")
            except Exception as e:
                print(f"[cellml] skip {uid} — build failed: {e}")
                stats["skipped"] += 1
                continue
            (base / f"{name}.cellml").write_text(xml, encoding="utf-8")
            rec_tstop = round(max(tstop, simulation_horizon(rec)[0] / 3600.0), 3)
            if runner:
                (base / f"run_{name}.py").write_text(_RUNNER_NETWORK_PY.format(**runner_words(net), 
                    name=name, tstop=rec_tstop, outs=net["labels"],
                    edges=[net["dose_start"], net["dose_start"] + net["dose_duration"]]),
                    encoding="utf-8")
            stats["written"] += 1
            print(f"[cellml] {name}  ({net['template']}, {len(net['outputs'])} molecules)")
            continue
        p = pk_params_canonical(rec, drug=drug, stem=stem, population=population, weight=weight)
        if p is None:
            print(f"[cellml] skip {uid} — no usable Vc/CL, or the engineer refused the model")
            stats["skipped"] += 1
            continue
        name = _model_name(drug, stem, population)
        try:
            xml = build_pk_cellml(p, name=name,
                                  notes=f"{drug}; source {stem}; {population}.")
        except Exception as e:
            print(f"[cellml] skip {uid} — build failed: {e}")
            stats["skipped"] += 1
            continue
        (base / f"{name}.cellml").write_text(xml, encoding="utf-8")
        # tstop is the FLOOR, not the horizon: a record whose own model needs weeks (a
        # weekly GLP-1 analogue, a monoclonal antibody) gets its own, from
        # engineer_agent.simulation_horizon. A caller asking for longer still wins.
        rec_tstop = round(max(tstop, simulation_horizon(rec)[0] / 3600.0), 3)
        if runner:
            (base / f"run_{name}.py").write_text(
                _RUNNER_PY.format(name=name, tstop=rec_tstop, npts=output_points(p, rec_tstop)), encoding="utf-8")
        stats["written"] += 1
        print(f"[cellml] {name}  ({_model_family(p)})")

    print(f"[cellml] {drug}: {stats['written']} model(s) → {base}")
    return stats


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("drug")
    ap.add_argument("--out", type=Path, help="output directory (default: models/cellml/)")
    ap.add_argument("--tstop", type=float, default=24.0, help="runner stop time in hours")
    ap.add_argument("--no-runner", action="store_true", help="do not write run_*.py")
    a = ap.parse_args()
    export_drug(a.drug, out_root=a.out, tstop=a.tstop, runner=not a.no_runner)


if __name__ == "__main__":
    main()
