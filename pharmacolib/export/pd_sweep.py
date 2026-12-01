"""
export/pd_sweep.py — SBML, CellML and MATLAB for the engineer's PD exposure-response sweep
models (IMPROVEMENTS_2609 PD4d), mirroring what export.sbml / export.cellml / export.matlab do
for the PK models.

The source of truth is the `.deviation.json` the engineer writes beside each sweep
(models/modelica/pd/{model_id}.deviation.json, `kind: pd_sweep`): the bound values in SI,
the algebra (`ss_form`, in terms of E0 / Emax / EC50 / gamma / slope and the Hill fraction
`frac`), and the display units. Every format states the same two equations:

    d(exposure)/dt = exposure_per_s          — the sweep: time stands in for exposure
    response       = f(exposure)             — the record's algebra

so COPASI / roadrunner (SBML), OpenCOR (CellML) and ode15s-free MATLAB (a vectorised curve)
reproduce the same curve as the Modelica model and the wasm simulator. Files land in the
same format directories as the PK models (models/sbml, models/cellml, models/matlab/ode), so
pk.bundle packages them with the record's other formats.

    python -m pharmacolib.export.pd_sweep --drug argatroban
"""
from __future__ import annotations

import argparse
import json
import re
from pathlib import Path
from xml.sax.saxutils import escape

from pharmacolib import paths
from pharmacolib.pk.engineer_pd import LOG_LINEAR_FORM, log_linear_floor

# ── the algebra, in each syntax ───────────────────────────────────────────────────────────

# ss_form as pk.engineer_pd writes it → the response expression with `frac` expanded.
_FRAC = "(exposure^gamma / (EC50^gamma + exposure^gamma))"


def _expr_infix(ss_form: str, *, pow_op: str = "^", log_fn: str = "log", piecewise_max: bool = False) -> str:
    """The response as an infix expression (SBML/roadrunner and MATLAB read this form)."""
    e = ss_form.replace("frac", _FRAC)
    if pow_op != "^":
        e = e.replace("^", pow_op)
    if log_fn != "log":
        e = e.replace("log(", f"{log_fn}(")
    if piecewise_max:       # SBML: max() as piecewise, which every SBML level and roadrunner read
        e = e.replace("max(exposure, exposure_min)", "piecewise(exposure, exposure > exposure_min, exposure_min)")
    return e


def _mathml(ss_form: str) -> str:
    """The response as MathML content markup for CellML — built from the five shapes the
    engineer emits rather than a general parser."""
    def ci(n):
        return f"<ci>{n}</ci>"
    frac = ("<apply><divide/>"
            "<apply><power/><ci>exposure</ci><ci>gamma</ci></apply>"
            "<apply><plus/><apply><power/><ci>EC50</ci><ci>gamma</ci></apply>"
            "<apply><power/><ci>exposure</ci><ci>gamma</ci></apply></apply>"
            "</apply>")
    ef = f"<apply><times/>{ci('Emax')}{frac}</apply>"
    forms = {
        "E0 + Emax*frac": f"<apply><plus/>{ci('E0')}{ef}</apply>",
        "E0*(1 - Emax*frac)": f"<apply><times/>{ci('E0')}<apply><minus/><cn>1</cn>{ef}</apply></apply>",
        "E0/(1 - Emax*frac)": f"<apply><divide/>{ci('E0')}<apply><minus/><cn>1</cn>{ef}</apply></apply>",
        "E0*(1 + Emax*frac)": f"<apply><times/>{ci('E0')}<apply><plus/><cn>1</cn>{ef}</apply></apply>",
        "E0/(1 + Emax*frac)": f"<apply><divide/>{ci('E0')}<apply><plus/><cn>1</cn>{ef}</apply></apply>",
        "E0 + slope*exposure": f"<apply><plus/>{ci('E0')}<apply><times/>{ci('slope')}{ci('exposure')}</apply></apply>",
        "E0 + slope*log(exposure)": f"<apply><plus/>{ci('E0')}<apply><times/>{ci('slope')}<apply><ln/>{ci('exposure')}</apply></apply></apply>",
        # max() as a piecewise: CellML 2.0's MathML subset has no <max/>
        LOG_LINEAR_FORM: f"<apply><plus/>{ci('E0')}<apply><times/>{ci('slope')}<apply><ln/>"
                         f"<piecewise><piece>{ci('exposure')}<apply><gt/>{ci('exposure')}{ci('exposure_min')}</apply></piece>"
                         f"<otherwise>{ci('exposure_min')}</otherwise></piecewise></apply></apply></apply>",
    }
    if ss_form not in forms:
        raise ValueError(f"unknown sweep form {ss_form!r}")
    return forms[ss_form]


# ── reading the engineer's record ─────────────────────────────────────────────────────────

def sweep_models(drug: str) -> list[dict]:
    """[{model_id, dev (the deviation json), stop_time, exposure_per_s}] for every sweep the
    engineer emitted for *drug*."""
    d = paths.find_drug_dir(drug)
    if d is None:
        return []
    pdir = d / "models" / "modelica" / "pd"
    out = []
    for mo in sorted(pdir.glob("*.mo")) if pdir.is_dir() else []:
        dev = mo.with_suffix(".deviation.json")
        if not dev.is_file():
            continue
        try:
            j = json.loads(dev.read_text(encoding="utf-8"))
        except (OSError, ValueError):
            continue
        text = mo.read_text(encoding="utf-8", errors="replace")
        m = re.search(r"StopTime\s*=\s*([-\d.eE+]+)", text)
        m2 = re.search(r"exposure_per_s\s*=\s*([-\d.eE+]+)", text)
        m3 = re.search(r"exposure_min\s*=\s*([-\d.eE+]+)", text)
        out.append({"model_id": mo.stem, "dev": j,
                    "stop_time": float(m.group(1)) if m else 1000.0,
                    "exposure_per_s": float(m2.group(1)) if m2 else 1.0,
                    "exposure_min": float(m3.group(1)) if m3 else None})
    return out


def _params(entry: dict) -> dict:
    p = dict(entry["dev"].get("parameters") or {})
    return {"E0": float(p.get("E0") or 0.0), "Emax": float(p.get("Emax") or 0.0),
            "EC50": float(p.get("EC50") or 1.0), "gamma": float(p.get("gamma") or 1.0),
            "slope": float(p.get("slope") or 0.0), "exposure_per_s": entry["exposure_per_s"],
            # the log-linear floor (engineer_pd.LOG_LINEAR_FORM): the .mo's own value, else the
            # same rule from its range — every format holds the line at the same point
            "exposure_min": entry.get("exposure_min")
            or log_linear_floor(entry.get("stop_time") or 1000.0, entry["exposure_per_s"])}


def _note(entry: dict) -> str:
    j = entry["dev"]
    u = j.get("units") or {}
    xu = (u.get("exposure") or {}).get("display_unit") or "SI"
    resp = j.get("response") or {}
    return (f"{j.get('drug')} {j.get('record')}: {j.get('family')} exposure-response sweep "
            f"(response = {j.get('ss_form')}). Simulated time IS the swept exposure: exposure = "
            f"exposure_per_s * time, one {xu} per second, in SI inside (kg/m3, s). Response "
            f"{resp.get('abbrev') or ''} in {resp.get('unit') or 'its own unit'}. Driver: "
            f"{(j.get('driver') or {}).get('compound')} ({(j.get('driver') or {}).get('kind')}).")


# ── SBML ──────────────────────────────────────────────────────────────────────────────────

def build_sbml(entry: dict) -> str:
    import simplesbml
    p, j = _params(entry), entry["dev"]
    m = simplesbml.SbmlModel()
    m.addCompartment(1.0, comp_id="sweep")
    for k in ("E0", "Emax", "EC50", "gamma", "slope", "exposure_per_s", "exposure_min"):
        m.addParameter(k, p[k])
    m.addParameter("exposure", 0.0)
    m.addRateRule("exposure", "exposure_per_s")
    m.addParameter("response", p["E0"])
    m.addAssignmentRule("response", _expr_infix(j["ss_form"], pow_op="^", log_fn="ln", piecewise_max=True))
    xml = m.toSBML()
    try:
        import libsbml
        doc = libsbml.readSBMLFromString(xml)
        model = doc.getModel()
        if model is not None:
            model.setId(entry["model_id"])
            model.setNotes(libsbml.XMLNode.convertStringToXMLNode(
                f"<body xmlns='http://www.w3.org/1999/xhtml'><p>{escape(_note(entry))}</p></body>"))
            xml = libsbml.writeSBMLToString(doc)
    except Exception:
        pass
    return xml


_RUN_SBML = '''\
#!/usr/bin/env python3
"""Sweep {name}.sbml with Tellurium/libRoadRunner: response against exposure.

Simulated time is the swept exposure (exposure = exposure_per_s * time), so the x axis of the
plot is `exposure`, not time. Writes {name}.csv/.json/.png next to this script.
"""
import json, os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import tellurium as te

BASE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "{name}")
r = te.loadSBMLModel(BASE + ".sbml")
res = r.simulate(0, {stop}, 500, ["time", "exposure", "response"])
x = [float(v) for v in res[:, 1]]; y = [float(v) for v in res[:, 2]]
with open(BASE + ".csv", "w") as f:
    f.write("exposure_si,response\\n")
    for xi, yi in zip(x, y):
        f.write("%r,%r\\n" % (xi, yi))
with open(BASE + ".json", "w") as f:
    json.dump({{"model": "{name}", "exposure_si": x, "response": y}}, f, indent=2)
plt.figure(); plt.plot(x, y, linewidth=1.5)
plt.xlabel("exposure [{xunit}]"); plt.ylabel("response [{yunit}]")
plt.title("{name}"); plt.grid(True, alpha=0.3); plt.tight_layout(); plt.savefig(BASE + ".png", dpi=150)
print("wrote %s.csv, %s.json, %s.png" % (BASE, BASE, BASE))
'''


# ── CellML ────────────────────────────────────────────────────────────────────────────────

_CELLML_NS = "http://www.cellml.org/cellml/2.0#"
_MATHML_NS = "http://www.w3.org/1998/Math/MathML"


def build_cellml(entry: dict) -> str:
    p, j = _params(entry), entry["dev"]

    def var(name, init=None):
        iv = f' initial_value="{init:.10g}"' if isinstance(init, (int, float)) else ""
        return f'    <variable name="{name}" units="dimensionless"{iv}/>\n'
    vars_ = [var("t"), var("exposure", 0.0), var("response")]
    vars_ += [var(k, p[k]) for k in ("E0", "Emax", "EC50", "gamma", "slope", "exposure_per_s", "exposure_min")]
    ode = ("      <apply><eq/>\n"
           "        <apply><diff/><bvar><ci>t</ci></bvar><ci>exposure</ci></apply>\n"
           "        <ci>exposure_per_s</ci>\n"
           "      </apply>\n")
    alg = f"      <apply><eq/><ci>response</ci>{_mathml(j['ss_form'])}</apply>\n"
    return (
        '<?xml version="1.0" encoding="UTF-8"?>\n'
        f'<!-- {escape(_note(entry))} Units are SI throughout (kg/m3, s); declared '
        f'dimensionless so the file needs no units block. -->\n'
        f'<model xmlns="{_CELLML_NS}" name="{entry["model_id"]}">\n'
        '  <component name="pd_sweep">\n'
        + "".join(vars_) +
        f'    <math xmlns="{_MATHML_NS}">\n' + ode + alg +
        "    </math>\n  </component>\n</model>\n")


_RUN_CELLML = '''\
#!/usr/bin/env python3
"""Sweep {name}.cellml — the curve is evaluated directly (one ODE for the swept exposure and
one algebraic response), so no CellML tooling is needed; OpenCOR opens the file as-is.
Writes {name}.csv/.json/.png next to this script."""
import json, os, math
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

BASE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "{name}")
E0, Emax, EC50, gamma, slope, exposure_per_s = {E0!r}, {Emax!r}, {EC50!r}, {gamma!r}, {slope!r}, {per_s!r}
exposure_min = {exposure_min!r}   # a log-linear line is held at the first sweep point (log(0) = -inf)
def response(exposure):
    frac = exposure**gamma / (EC50**gamma + exposure**gamma) if exposure > 0 else 0.0
    log = math.log
    return {expr}
x = [exposure_per_s * {stop} * i / 500 for i in range(501)]
y = [response(v) for v in x]
with open(BASE + ".csv", "w") as f:
    f.write("exposure_si,response\\n")
    for xi, yi in zip(x, y):
        f.write("%r,%r\\n" % (xi, yi))
with open(BASE + ".json", "w") as f:
    json.dump({{"model": "{name}", "exposure_si": x, "response": y}}, f, indent=2)
plt.figure(); plt.plot(x, y, linewidth=1.5)
plt.xlabel("exposure [{xunit}]"); plt.ylabel("response [{yunit}]")
plt.title("{name}"); plt.grid(True, alpha=0.3); plt.tight_layout(); plt.savefig(BASE + ".png", dpi=150)
print("wrote %s.csv, %s.json, %s.png" % (BASE, BASE, BASE))
'''


# ── MATLAB ────────────────────────────────────────────────────────────────────────────────

_PARAMS_M = '''\
function p = {name}_params()
% {name}_params  PD exposure-response sweep parameters (SI: kg/m3, s).
% {note}
p.E0 = {E0!r};
p.Emax = {Emax!r};
p.EC50 = {EC50!r};
p.gamma = {gamma!r};
p.slope = {slope!r};
p.exposure_per_s = {per_s!r};
p.exposure_min = {exposure_min!r};
p.stop_time = {stop!r};
p.form = '{form}';
end
'''

_RUN_M = '''\
% run_{name}  Evaluate the exposure-response curve and plot response against exposure.
% A sweep is a static map: no ODE solver is needed. exposure runs 0..stop_time*exposure_per_s.
p = {name}_params();
exposure = linspace(0, p.stop_time * p.exposure_per_s, 501);
frac = exposure.^p.gamma ./ (p.EC50^p.gamma + exposure.^p.gamma);
E0 = p.E0; Emax = p.Emax; slope = p.slope; exposure_min = p.exposure_min;
response = {expr_m};
figure; plot(exposure, response, 'LineWidth', 1.5); grid on;
xlabel('exposure [{xunit}]'); ylabel('response [{yunit}]'); title('{name}', 'Interpreter', 'none');
% fopen/fprintf, not writematrix: GNU Octave has no writematrix
M = [exposure(:) response(:)];
fid = fopen('{name}.csv', 'w');
fprintf(fid, [repmat('%.10g,', 1, size(M, 2) - 1) '%.10g\\n'], M.');
fclose(fid);
'''


def _expr_matlab(ss_form: str) -> str:
    e = ss_form.replace("Emax*frac", "Emax.*frac").replace("slope*exposure", "slope.*exposure") \
        .replace("slope*log(exposure)", "slope.*log(exposure)") \
        .replace("slope*log(max(", "slope.*log(max(")
    return e.replace("E0*(", "E0.*(").replace("E0/(", "E0./(")


# ── per drug ──────────────────────────────────────────────────────────────────────────────

def export_drug(drug: str, *, sbml: bool = True, cellml: bool = True, matlab: bool = True) -> dict:
    """Emit every format for every sweep of *drug*. Content-aware: a file is rewritten only
    when its bytes differ. Returns {"models": n, "sbml": n, "cellml": n, "matlab": n}."""
    d = paths.find_drug_dir(drug)
    st = {"models": 0, "sbml": 0, "cellml": 0, "matlab": 0}
    if d is None:
        return st
    entries = sweep_models(drug)
    st["models"] = len(entries)
    if not entries:
        return st
    try:
        import simplesbml  # noqa: F401
    except ImportError:
        sbml = False
        print("[pd_sweep] simplesbml not installed — SBML skipped")

    def put(path: Path, text: str) -> bool:
        path.parent.mkdir(parents=True, exist_ok=True)
        if path.is_file() and path.read_text(encoding="utf-8") == text:
            return False
        path.write_text(text, encoding="utf-8")
        return True

    for e in entries:
        mid, j, p = e["model_id"], e["dev"], _params(e)
        u = j.get("units") or {}
        xunit = (u.get("exposure") or {}).get("display_unit") or "SI"
        yunit = (j.get("response") or {}).get("unit") or ""
        # the Python runners put the units in "…" literals
        fmt = dict(name=mid, stop=e["stop_time"], xunit=xunit.replace('"', '\\"'),
                   yunit=yunit.replace('"', '\\"'), per_s=p["exposure_per_s"],
                   E0=p["E0"], Emax=p["Emax"], EC50=p["EC50"], gamma=p["gamma"], slope=p["slope"],
                   exposure_min=p["exposure_min"])
        if sbml:
            try:
                put(d / "models" / "sbml" / f"{mid}.sbml", build_sbml(e))
                put(d / "models" / "sbml" / f"run_{mid}.py", _RUN_SBML.format(**fmt))
                st["sbml"] += 1
            except Exception as ex:
                print(f"[pd_sweep] {mid}: SBML failed: {ex}")
        if cellml:
            try:
                put(d / "models" / "cellml" / f"{mid}.cellml", build_cellml(e))
                put(d / "models" / "cellml" / f"run_{mid}.py",
                    _RUN_CELLML.format(expr=_expr_infix(j["ss_form"], pow_op="**"), **fmt))
                st["cellml"] += 1
            except Exception as ex:
                print(f"[pd_sweep] {mid}: CellML failed: {ex}")
        if matlab:
            try:
                put(d / "models" / "matlab" / "ode" / f"{mid}_params.m",
                    _PARAMS_M.format(note=_note(e).replace("\n", " "), form=j["ss_form"], **fmt))
                # a quote in a unit ("pmol mg-' protein", Salbutamol Ellis_1995) ended the
                # MATLAB string literal: the script did not parse
                fmt_m = {**fmt, "xunit": xunit.replace("'", "''"),
                         "yunit": yunit.replace("'", "''")}
                put(d / "models" / "matlab" / "ode" / f"run_{mid}.m",
                    _RUN_M.format(expr_m=_expr_matlab(j["ss_form"]), **fmt_m))
                st["matlab"] += 1
            except Exception as ex:
                print(f"[pd_sweep] {mid}: MATLAB failed: {ex}")
    print(f"[pd_sweep] {drug}: {st['models']} sweep(s) → sbml {st['sbml']}, cellml {st['cellml']}, "
          f"matlab {st['matlab']}")
    return st


def main() -> None:
    ap = argparse.ArgumentParser(description="SBML / CellML / MATLAB for PD sweep models.")
    ap.add_argument("--drug", required=True)
    args = ap.parse_args()
    export_drug(args.drug)


if __name__ == "__main__":
    main()
