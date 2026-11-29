"""Build the download bundles for a hand-authored exemplar model.

The engineer's emitters cannot be reused here. They are parameterised by (ncmt, route) — one
central compartment plus peripherals of a single moiety — and an exemplar like clopidogrel's
Jung_2024 is three moieties over six compartments with one-way metabolite formation. So the
derived formats are built from the `structure` block of _curated_models.yaml, which states the
compartments, their volumes, and every flow between them.

    .mo        the AUTHORED file, copied verbatim, plus a generated OMPython runner
    .sbml      built from the structure (simplesbml)
    .cellml    built from the structure (CellML 2.0 + MathML)
    MATLAB     an ode15s right-hand side, its parameters, and a driver
    SimBiology a script that assembles the same system through the toolbox API

All five describe ONE system of linear ODEs, assembled once here, so they cannot drift apart:

    C_i = A_i / V_i
    two-way transfer  (i,j,CL):  CL * (C_i - C_j)     out of i, into j
    one-way formation (i,j,CL):  CL * C_i             out of i, into j
    elimination       (i,CL):    CL * C_i             out of i
    oral absorption:             depot D, ka after Tlag, into the dosing compartment

Everything is SI internally (kg, m^3, s), matching the Modelica; the yaml states L and L/h.

    python -m pharmacolib.export.curated --drug clopidogrel
    python -m pharmacolib.export.curated --drug clopidogrel --validate
"""
from __future__ import annotations

import argparse
import io
import shutil
import zipfile
from dataclasses import dataclass, field
from pathlib import Path

import yaml

from pharmacolib import paths

CURATED_FILE = "_curated_models.yaml"
TRUTH_FILE = "_truth_pk.yaml"
ZIP_EPOCH = (1980, 1, 1, 0, 0, 0)

L_TO_M3 = 1e-3
LH_TO_M3S = 1e-3 / 3600.0


def truth_root() -> Path:
    import os
    env = os.environ.get("PHARMACOLIB_TRUTH_ROOT")
    return Path(env) if env else paths.TRUTH_ROOT


@dataclass
class System:
    """One linear compartment system, in SI units."""
    name: str
    comps: list = field(default_factory=list)        # [(id, V_m3, moiety)]
    two_way: list = field(default_factory=list)      # [(i, j, CL_m3s, symbol)]
    one_way: list = field(default_factory=list)      # [(i, j, CL_m3s, symbol)]
    elim: list = field(default_factory=list)         # [(i, CL_m3s, symbol)]
    dose_comp: str = ""
    dose_kg: float = 0.0
    F: float = 1.0
    ka: float = 0.0
    tlag_s: float = 0.0
    observables: list = field(default_factory=list)  # [(compartment id, label)]

    @property
    def ids(self) -> list:
        return [c[0] for c in self.comps]

    def volume(self, cid: str) -> float:
        return next(v for i, v, _ in self.comps if i == cid)

    def rhs(self, t: float, y):
        """dy/dt for [depot, *amounts]. Pure python so the emitted code can be checked
        against it without importing anything."""
        idx = {c: k + 1 for k, c in enumerate(self.ids)}
        dy = [0.0] * (len(self.comps) + 1)
        conc = {c: y[idx[c]] / self.volume(c) for c in self.ids}
        if self.ka:
            absorbed = self.ka * y[0] if t >= self.tlag_s else 0.0
            dy[0] -= absorbed
            dy[idx[self.dose_comp]] += absorbed
        for i, j, cl, _ in self.two_way:
            f = cl * (conc[i] - conc[j])
            dy[idx[i]] -= f
            dy[idx[j]] += f
        for i, j, cl, _ in self.one_way:
            f = cl * conc[i]
            dy[idx[i]] -= f
            dy[idx[j]] += f
        for i, cl, _ in self.elim:
            dy[idx[i]] -= cl * conc[i]
        return dy

    def y0(self) -> list:
        return [self.F * self.dose_kg] + [0.0] * len(self.comps)


def build_system(spec: dict, model_id: str) -> System:
    st = spec["structure"]
    s = System(name=model_id)
    for m in st["moieties"]:
        for c in m["detail"]:
            s.comps.append((c["id"], float(c["volume_L"]) * L_TO_M3, m["name"]))
        for tr in (m.get("transfers") or []):
            a, b = tr["between"]
            s.two_way.append((a, b, float(tr["clearance_L_h"]) * LH_TO_M3S, tr.get("symbol", "")))
        for e in (m.get("elimination") or []):
            if "clearance_L_h" in e:
                s.elim.append((e["from"], float(e["clearance_L_h"]) * LH_TO_M3S, e.get("symbol", "")))
            else:
                # stated as a fraction of the parent clearance (fmother*CLC)
                s.elim.append((e["from"], float(e["clearance_resolved_L_h"]) * LH_TO_M3S,
                               e.get("symbol", "")))
    for c in st.get("conversions") or []:
        cl = c.get("clearance_L_h", c.get("clearance_resolved_L_h"))
        s.one_way.append((c["from"], c["to"], float(cl) * LH_TO_M3S, c.get("symbol", "")))

    d = spec["dosing"]
    s.dose_comp = d.get("into") or st.get("dose_compartment") or s.ids[0]
    s.dose_kg = float(d["admin_mass_kg"])
    s.F = float(d.get("bioavailability", 1))
    s.ka = float(spec["absorption"]["ka_per_h"]) / 3600.0
    s.tlag_s = float(spec["absorption"]["tlag_h"]) * 3600.0
    s.observables = [(o["variable"].split(".")[0], o["label"]) for o in spec["observables"]]
    return s


# ── the web simulator: the curated system on the shared PK_3M_3C template ──────────

def pk3m_parameters(s: System) -> dict | None:
    """The PK_3M_3C parameter set (SI) that IS this system, or None when it does not have that
    shape: a parent dosed into a hepatic compartment (+ central, + peripheral), up to two
    metabolites formed from the hepatic compartment with one or two compartments each."""
    mo = []                                           # moieties in order of appearance
    for cid, _, m in s.comps:
        if m not in mo:
            mo.append(m)
    if not (2 <= len(mo) <= 3) or s.dose_comp != "hepatic":
        return None
    parent = [c for c, _, m in s.comps if m == mo[0]]
    if parent[:2] != ["hepatic", "central"] or len(parent) > 3:
        return None
    p = {"Vd1": s.volume("hepatic"), "Vd2": s.volume("central")}
    if len(parent) == 3:
        p["Vd3"] = s.volume(parent[2])
    met_c = {}
    for i, m in enumerate(mo[1:], start=1):
        cs = [c for c, _, mm in s.comps if mm == m]
        if not (1 <= len(cs) <= 2):
            return None
        met_c[cs[0]] = i
        p[f"Vd1m{i}"] = s.volume(cs[0])
        if len(cs) == 2:
            p[f"Vd2m{i}"] = s.volume(cs[1])
    for a, b, cl, _ in s.two_way:
        pair = {a, b}
        if pair == {"hepatic", "central"}:
            p["q12"] = p["q21"] = cl
        elif len(parent) == 3 and pair == {"central", parent[2]}:
            p["q23"] = p["q32"] = cl
        else:
            i = next((met_c[x] for x in pair if x in met_c), None)
            if i is None:
                return None
            p[f"qm{i}1_m{i}2"] = p[f"qm{i}2_m{i}1"] = cl
    for a, b, cl, _ in s.one_way:
        if a != "hepatic" or b not in met_c:
            return None
        p[f"q1_m{met_c[b]}1"] = cl
    for a, cl, _ in s.elim:
        if a == "hepatic":
            p["CL1"] = cl
        elif a in met_c:
            p[f"CLm{met_c[a]}"] = cl
        else:
            return None
    p.update(adminMass=s.dose_kg, F=s.F, ka=s.ka, Tlag=s.tlag_s, adminCount=1.0,
             adminDuration=600.0)
    return p


def write_sim_payload(drug: str, spec: dict, model_id: str, s: System,
                      stop_h: float = 24.0) -> Path | None:
    """fmu_params/<model_id>_params.json for the docs simulator: the curated system as the
    shared PK_3M_3C template, with reference peaks from the template FMU at a step fine enough
    for the dose pulse (the browser's own computation)."""
    import json
    params = pk3m_parameters(s)
    if params is None:
        return None
    from pharmacolib.export import fmu as fmu_mod
    tfmu = fmu_mod.templates_dir() / "PK_3M_3C.fmu"
    obs = ["C_central", "C_M1", "C_M2"][:1 + sum(1 for k in params if k.startswith("Vd1m"))]
    ref, tpeak = {}, {}
    try:
        from fmpy import read_model_description, simulate_fmu
        names = {v.name for v in read_model_description(str(tfmu)).modelVariables}
        step = 2.4                                   # the browser's own step (fmusim pickStep, 24 h)
        r = simulate_fmu(str(tfmu), start_values={k: v for k, v in params.items() if k in names},
                         stop_time=stop_h * 3600, output_interval=step, step_size=step,
                         output=obs)
        for o in obs:
            k = int(r[o].argmax())
            ref[o], tpeak[o] = float(r[o][k]), float(r["time"][k])
    except Exception as e:                            # no FMPy / no template: no verdict, still runs
        print(f"[curated] {model_id}: reference peaks not computed ({type(e).__name__}: {e})")
    labels = {}
    for (cid, label), o in zip(s.observables, obs):
        labels[o] = label
    payload = {"model_id": model_id, "template": "PK_3M_3C", "template_fmu": "PK_3M_3C.fmu",
               "parameters": params, "observables": obs, "reference_peaks": ref,
               "reference_peak_times": tpeak, "observable_labels": labels,
               "stop_time": stop_h * 3600,
               # the hand-built model's own dose (from the paper), not a simulator default
               "dose_source": "curated model",
               "note": ("The curated exemplar's own structure, expressed on the shared "
                        "PK_3M_3C template (export.curated.pk3m_parameters).")}
    d = paths.find_drug_dir(drug)
    out = d / "models" / "fmu_params" / f"{model_id}_params.json"
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    # PGx scenarios are separate payloads: a Normal selection must reproduce this curated
    # reference, without replacing its dose/bindings with an extracted model's values.
    try:
        from pharmacolib.pk.engineer_pgx import write_curated_scenarios
        write_curated_scenarios(d, model_id)
    except Exception as ex:
        print(f"[curated] {model_id}: PGx scenarios not written ({type(ex).__name__}: {ex})")
    print(f"[curated] {model_id}: web-simulator payload {out.name} (PK_3M_3C, {len(obs)} molecules)")
    return out


# ── emitters ─────────────────────────────────────────────────────────────────
#
# One system, five renderings. Each emitter walks the same System, so a flow that exists in
# one exists in all of them; nothing re-derives the pharmacology.


def emit_sbml(s: System) -> str:
    import simplesbml
    m = simplesbml.SbmlModel()
    m.addCompartment(1.0, comp_id="body")            # amounts are tracked, not concentrations
    m.addSpecies("$A_depot" if False else "A_depot", s.F * s.dose_kg, comp="body")
    for cid, V, _ in s.comps:
        m.addSpecies(f"A_{cid}", 0.0, comp="body")
        m.addParameter(f"V_{cid}", V)
    m.addParameter("ka", s.ka)
    m.addParameter("Tlag", s.tlag_s)
    # absorption, held off until the lag has passed
    m.addReaction(["A_depot"], [f"A_{s.dose_comp}"],
                  f"piecewise(0, time < Tlag, ka * A_depot)", rxn_id="absorption")
    for n, (i, j, cl, sym) in enumerate(s.two_way):
        m.addParameter(f"CL_{sym or n}", cl)
        m.addReaction([f"A_{i}"], [f"A_{j}"],
                      f"CL_{sym or n} * (A_{i}/V_{i} - A_{j}/V_{j})", rxn_id=f"transfer_{sym or n}")
    for n, (i, j, cl, sym) in enumerate(s.one_way):
        m.addParameter(f"CL_{sym or n}", cl)
        m.addReaction([f"A_{i}"], [f"A_{j}"],
                      f"CL_{sym or n} * A_{i}/V_{i}", rxn_id=f"formation_{sym or n}")
    for n, (i, cl, sym) in enumerate(s.elim):
        m.addParameter(f"CLel_{sym or n}", cl)
        m.addReaction([f"A_{i}"], [], f"CLel_{sym or n} * A_{i}/V_{i}", rxn_id=f"elim_{sym or n}")
    return m.toSBML()


_CELLML_HEAD = """<?xml version="1.0" encoding="UTF-8"?>
<model xmlns="http://www.cellml.org/cellml/2.0#" name="{name}">
  <component name="{name}">
"""


def _mathml(expr_lines: list) -> str:
    return ("    <math xmlns=\"http://www.w3.org/1998/Math/MathML\">\n"
            + "\n".join(expr_lines) + "\n    </math>\n")


def emit_cellml(s: System) -> str:
    """CellML 2.0, one component, states as amounts. MathML is written directly — the flows
    are simple products and differences, so a generator is clearer than a dependency."""
    def var(name, units, init=None, iv=""):
        i = f' initial_value="{init}"' if init is not None else ""
        return f'    <variable name="{name}" units="{units}"{i}{iv}/>\n'

    out = [_CELLML_HEAD.format(name=s.name)]
    out.append(var("time", "second"))
    out.append(var("A_depot", "kilogram", init=repr(s.F * s.dose_kg)))
    out.append(var("ka", "per_second", init=repr(s.ka)))
    out.append(var("Tlag", "second", init=repr(s.tlag_s)))
    for cid, V, _ in s.comps:
        out.append(var(f"A_{cid}", "kilogram", init="0"))
        out.append(var(f"V_{cid}", "metre3", init=repr(V)))
        out.append(var(f"C_{cid}", "kilogram_per_metre3"))
    flows = []
    for k, (i, j, cl, sym) in enumerate(s.two_way):
        out.append(var(f"CL_{sym or k}", "metre3_per_second", init=repr(cl)))
    for k, (i, j, cl, sym) in enumerate(s.one_way):
        out.append(var(f"CLf_{sym or k}", "metre3_per_second", init=repr(cl)))
    for k, (i, cl, sym) in enumerate(s.elim):
        out.append(var(f"CLe_{sym or k}", "metre3_per_second", init=repr(cl)))

    eqs = []
    for cid, _, _ in s.comps:
        eqs.append(f"      <apply><eq/><ci>C_{cid}</ci>"
                   f"<apply><divide/><ci>A_{cid}</ci><ci>V_{cid}</ci></apply></apply>")
    absorb = ("<apply><times/><ci>ka</ci><ci>A_depot</ci></apply>")
    eqs.append("      <apply><eq/><apply><diff/><bvar><ci>time</ci></bvar><ci>A_depot</ci></apply>"
               f"<apply><minus/>{absorb}</apply></apply>")
    terms = {cid: [] for cid, _, _ in s.comps}
    terms[s.dose_comp].append(("+", absorb))
    for k, (i, j, cl, sym) in enumerate(s.two_way):
        f = (f"<apply><times/><ci>CL_{sym or k}</ci>"
             f"<apply><minus/><ci>C_{i}</ci><ci>C_{j}</ci></apply></apply>")
        terms[i].append(("-", f)); terms[j].append(("+", f))
    for k, (i, j, cl, sym) in enumerate(s.one_way):
        f = f"<apply><times/><ci>CLf_{sym or k}</ci><ci>C_{i}</ci></apply>"
        terms[i].append(("-", f)); terms[j].append(("+", f))
    for k, (i, cl, sym) in enumerate(s.elim):
        f = f"<apply><times/><ci>CLe_{sym or k}</ci><ci>C_{i}</ci></apply>"
        terms[i].append(("-", f))
    for cid, _, _ in s.comps:
        body = terms[cid]
        expr = body[0][1] if body and body[0][0] == "+" else f"<apply><minus/>{body[0][1]}</apply>"
        for sign, f in body[1:]:
            expr = f"<apply><{'plus' if sign == '+' else 'minus'}/>{expr}{f}</apply>"
        eqs.append(f"      <apply><eq/><apply><diff/><bvar><ci>time</ci></bvar>"
                   f"<ci>A_{cid}</ci></apply>{expr}</apply>")
    out.append(_mathml(eqs))
    out.append("  </component>\n</model>\n")
    return "".join(out)


def emit_matlab_params(s: System) -> str:
    L = [f"function p = {s.name}_params()",
         f"% Parameters for {s.name} — SI units (kg, m^3, s).",
         "% Generated from the authored Modelica exemplar via its curated structure.", ""]
    L.append("p.comps = {" + ", ".join(f"'{c}'" for c in s.ids) + "};")
    L.append("p.V = [" + ", ".join(repr(v) for _, v, _ in s.comps) + "];")
    L.append(f"p.dose = {s.F * s.dose_kg!r};   p.ka = {s.ka!r};   p.Tlag = {s.tlag_s!r};")
    L.append(f"p.dose_idx = {s.ids.index(s.dose_comp) + 1};")
    L.append("% [from to CL]  two-way distribution")
    L.append("p.two_way = [" + "; ".join(
        f"{s.ids.index(i)+1} {s.ids.index(j)+1} {cl!r}" for i, j, cl, _ in s.two_way) + "];")
    L.append("% [from to CL]  ONE-WAY metabolite formation")
    L.append("p.one_way = [" + "; ".join(
        f"{s.ids.index(i)+1} {s.ids.index(j)+1} {cl!r}" for i, j, cl, _ in s.one_way) + "];")
    L.append("% [comp CL]     elimination")
    L.append("p.elim = [" + "; ".join(
        f"{s.ids.index(i)+1} {cl!r}" for i, cl, _ in s.elim) + "];")
    L.append("end")
    return "\n".join(L) + "\n"


def emit_matlab_rhs(s: System) -> str:
    return f"""function dy = {s.name}_rhs(t, y, p)
% Right-hand side of the {s.name} system. y = [depot; amounts in p.comps order].
dy = zeros(numel(y), 1);
C = y(2:end) ./ p.V(:);
if t >= p.Tlag
    absorbed = p.ka * y(1);
else
    absorbed = 0;
end
dy(1) = -absorbed;
dy(1 + p.dose_idx) = dy(1 + p.dose_idx) + absorbed;
for k = 1:size(p.two_way, 1)
    i = p.two_way(k,1); j = p.two_way(k,2); f = p.two_way(k,3) * (C(i) - C(j));
    dy(1+i) = dy(1+i) - f;  dy(1+j) = dy(1+j) + f;
end
for k = 1:size(p.one_way, 1)
    i = p.one_way(k,1); j = p.one_way(k,2); f = p.one_way(k,3) * C(i);
    dy(1+i) = dy(1+i) - f;  dy(1+j) = dy(1+j) + f;
end
for k = 1:size(p.elim, 1)
    i = p.elim(k,1);  dy(1+i) = dy(1+i) - p.elim(k,2) * C(i);
end
end
"""


def emit_matlab_driver(s: System, tstop: float) -> str:
    obs = "\n".join(
        f"    plot(t/3600, y(:, 1+{s.ids.index(cid)+1})/p.V({s.ids.index(cid)+1}), "
        f"'DisplayName', '{label}'); hold on;" for cid, label in s.observables)
    return f"""% Simulate {s.name} over 0..{tstop:g} s and plot the observed concentrations.
p = {s.name}_params();
y0 = zeros(1 + numel(p.V), 1);  y0(1) = p.dose;
opts = odeset('RelTol', 1e-8, 'AbsTol', 1e-14);
[t, y] = ode15s(@(t, y) {s.name}_rhs(t, y, p), [0 {tstop:g}], y0, opts);
figure;
{obs}
xlabel('time (h)'); ylabel('concentration (kg/m^3 = g/L)'); legend show; grid on;
title('{s.name}');
% fopen/fprintf, not writematrix: GNU Octave has no writematrix
M = [t, y];
fid = fopen('{s.name}.csv', 'w');
fprintf(fid, [repmat('%.10g,', 1, size(M, 2) - 1) '%.10g\\n'], M.');
fclose(fid);
fprintf('wrote {s.name}.csv (%d rows)\\n', size(t, 1));
"""


def emit_simbio(s: System, tstop: float) -> str:
    L = [f"% Build {s.name} as a SimBiology model and simulate it.",
         "% Amounts in kg, volumes in m^3, time in seconds — the same system as the other",
         "% formats in this bundle.", "",
         f"m = sbiomodel('{s.name}');",
         "c = addcompartment(m, 'body', 1);", ""]
    L.append(f"addspecies(c, 'A_depot', {s.F * s.dose_kg!r});")
    for cid, V, _ in s.comps:
        L.append(f"addspecies(c, 'A_{cid}', 0);")
        L.append(f"addparameter(m, 'V_{cid}', {V!r});")
    L.append(f"addparameter(m, 'ka', {s.ka!r});")
    L.append(f"addparameter(m, 'Tlag', {s.tlag_s!r});")
    L.append("")
    L.append(f"r = addreaction(m, 'A_depot -> A_{s.dose_comp}');")
    L.append("k = addkineticlaw(r, 'Unknown');")
    L.append("set(k, 'ParameterVariableNames', {});")
    L.append("% absorption starts after the lag")
    L.append("set(r, 'ReactionRate', 'ka * A_depot * (time >= Tlag)');")
    for k_, (i, j, cl, sym) in enumerate(s.two_way):
        n = sym or f"t{k_}"
        L.append(f"addparameter(m, 'CL_{n}', {cl!r});")
        L.append(f"r = addreaction(m, 'A_{i} -> A_{j}');")
        L.append(f"set(r, 'ReactionRate', 'CL_{n} * (A_{i}/V_{i} - A_{j}/V_{j})');")
    for k_, (i, j, cl, sym) in enumerate(s.one_way):
        n = sym or f"f{k_}"
        L.append(f"addparameter(m, 'CLf_{n}', {cl!r});")
        L.append(f"r = addreaction(m, 'A_{i} -> A_{j}');   % ONE-WAY formation")
        L.append(f"set(r, 'ReactionRate', 'CLf_{n} * A_{i}/V_{i}');")
    for k_, (i, cl, sym) in enumerate(s.elim):
        n = sym or f"e{k_}"
        L.append(f"addparameter(m, 'CLe_{n}', {cl!r});")
        L.append(f"r = addreaction(m, 'A_{i} -> null');")
        L.append(f"set(r, 'ReactionRate', 'CLe_{n} * A_{i}/V_{i}');")
    L += ["",
          "cs = getconfigset(m);",
          f"set(cs, 'StopTime', {tstop:g});",
          "set(cs.SolverOptions, 'AbsoluteTolerance', 1e-14, 'RelativeTolerance', 1e-8);",
          "[t, x, names] = sbiosimulate(m);",
          "figure; plot(t/3600, x); xlabel('time (h)'); ylabel('amount (kg)');",
          "legend(names, 'Interpreter', 'none'); grid on;",
          f"title('{s.name}');"]
    return "\n".join(L) + "\n"


_MODELICA_RUNNER = '''"""Simulate {name}.mo with OpenModelica and write {name}.csv/.png.

Needs OMPython and an OpenModelica install, plus the Pharmacolibrary Modelica library the
model's components come from:  https://github.com/digital-biosystems/Pharmacolibrary

    export PHARMACOLIBRARY_MO=/path/to/Pharmacolibrary/package.mo
    python run_{name}.py
"""
import os
import sys

from OMPython import ModelicaSystem

LIB = os.environ.get("PHARMACOLIBRARY_MO", "{lib}")
VARS = {vars!r}

if not os.path.exists(LIB):
    sys.exit("Pharmacolibrary not found. Set PHARMACOLIBRARY_MO to its package.mo — the model "
             "extends classes from that library and cannot be built without it.")

m = ModelicaSystem("{name}.mo", "{cls}", [LIB])
m.setSimulationOptions(["startTime=0", "stopTime={stop:g}", "tolerance=1e-8", "stepSize=5"])
m.simulate()
sol = m.getSolutions(["time"] + VARS)
t, curves = sol[0], sol[1:]

with open("{name}.csv", "w") as fh:
    fh.write("time," + ",".join(VARS) + "\\n")
    for k in range(len(t)):
        fh.write(",".join(["%.10g" % float(t[k])]
                          + ["%.10g" % float(c[k]) for c in curves]) + "\\n")
print("wrote {name}.csv (%d rows)" % len(t))

try:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    for name, c in zip(VARS, curves):
        plt.plot([x / 3600 for x in t], c, label=name)
    plt.xlabel("time (h)"); plt.ylabel("concentration (kg/m3 = g/L)")
    plt.legend(); plt.grid(True); plt.title("{cls}")
    plt.tight_layout(); plt.savefig("{name}.png", dpi=150)
    print("wrote {name}.png")
except ImportError:
    print("matplotlib not installed — skipped the plot")
'''


_PY_RUNNER = '''"""Simulate {name} from its {fmt} description and write {name}.csv/.png.

{needs}
"""
{body}
'''

_SBML_RUNNER = '''"""Simulate {name}.sbml and write {name}.csv/.png.

Needs libroadrunner:  pip install libroadrunner matplotlib
Any SBML-capable simulator will also load the file — it is plain SBML L3 with no extensions.
"""
import roadrunner

rr = roadrunner.RoadRunner("{name}.sbml")
sel = ["time"] + {sel!r}
rr.selections = sel
res = rr.simulate(0, {stop:g}, 4001)

with open("{name}.csv", "w") as fh:
    fh.write(",".join(sel) + "\\n")
    for row in res:
        fh.write(",".join("%.10g" % float(v) for v in row) + "\\n")
print("wrote {name}.csv")

try:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    for k, name in enumerate(sel[1:], start=1):
        plt.plot(res[:, 0] / 3600, res[:, k], label=name)
    plt.xlabel("time (h)"); plt.ylabel("concentration (kg/m3 = g/L)")
    plt.legend(); plt.grid(True); plt.tight_layout()
    plt.savefig("{name}.png", dpi=150)
    print("wrote {name}.png")
except ImportError:
    print("matplotlib not installed — skipped the plot")
'''

_CELLML_RUNNER = '''"""Simulate {name}.cellml and write {name}.csv/.png.

The .cellml file is CellML 2.0 and opens in OpenCOR as it is. This runner does not need a
CellML runtime: it integrates the same system directly with SciPy, so the bundle is runnable
with  pip install scipy matplotlib  alone.
"""
import numpy as np
from scipy.integrate import solve_ivp

V = {V!r}                    # m^3, in compartment order
NAMES = {names!r}
DOSE, KA, TLAG, DOSE_IDX = {dose!r}, {ka!r}, {tlag!r}, {dose_idx}
TWO_WAY = {two_way!r}        # (i, j, CL)  two-way distribution
ONE_WAY = {one_way!r}        # (i, j, CL)  ONE-WAY metabolite formation
ELIM = {elim!r}              # (i, CL)

def rhs(t, y):
    dy = np.zeros_like(y)
    C = y[1:] / np.asarray(V)
    absorbed = KA * y[0] if t >= TLAG else 0.0
    dy[0] -= absorbed
    dy[1 + DOSE_IDX] += absorbed
    for i, j, cl in TWO_WAY:
        f = cl * (C[i] - C[j]);  dy[1+i] -= f;  dy[1+j] += f
    for i, j, cl in ONE_WAY:
        f = cl * C[i];           dy[1+i] -= f;  dy[1+j] += f
    for i, cl in ELIM:
        dy[1+i] -= cl * C[i]
    return dy

y0 = np.zeros(1 + len(V));  y0[0] = DOSE
t_eval = np.linspace(0, {stop:g}, 4001)
sol = solve_ivp(rhs, (0, {stop:g}), y0, t_eval=t_eval, method="LSODA", rtol=1e-8, atol=1e-16)
conc = {{n: sol.y[1+k] / V[k] for k, n in enumerate(NAMES)}}

with open("{name}.csv", "w") as fh:
    fh.write("time," + ",".join(NAMES) + "\\n")
    for k in range(len(sol.t)):
        fh.write(",".join(["%.10g" % float(sol.t[k])]
                          + ["%.10g" % float(conc[n][k]) for n in NAMES]) + "\\n")
print("wrote {name}.csv")

try:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    for n in {observed!r}:
        plt.plot(sol.t / 3600, conc[n], label=n)
    plt.xlabel("time (h)"); plt.ylabel("concentration (kg/m3 = g/L)")
    plt.legend(); plt.grid(True); plt.tight_layout(); plt.savefig("{name}.png", dpi=150)
    print("wrote {name}.png")
except ImportError:
    print("matplotlib not installed — skipped the plot")
'''


FORMATS = ("modelica", "fmi", "sbml", "cellml", "matlab", "matlab_simbio")

_TOOLCHAIN = {
    "modelica": "OpenModelica (or Dymola) with OMPython, plus the Pharmacolibrary Modelica "
                "library the model's components come from.",
    "fmi": "Python with fmpy (pip install fmpy matplotlib). The .fmu is FMI 2.0 "
           "co-simulation and also loads in any FMI-capable tool — but see the step-size note "
           "in the README before trusting another tool's defaults.",
    "sbml": "Python with libroadrunner (pip install libroadrunner matplotlib), or any "
            "SBML-capable simulator.",
    "cellml": "Python with scipy and matplotlib. OpenCOR opens the .cellml file directly.",
    "matlab": "MATLAB (no toolbox needed — plain ode15s).",
    "matlab_simbio": "MATLAB with the SimBiology toolbox.",
}
_HOWTO = {
    "modelica": "python run_{id}.py",
    "fmi": "python run_{id}.py",
    "sbml": "python run_{id}.py",
    "cellml": "python run_{id}.py",
    "matlab": "run_{id}        % in MATLAB, from this directory",
    "matlab_simbio": "run_{id}        % in MATLAB, from this directory",
}


def readme(fmt: str, s: System, spec: dict, drug: str, files: list) -> str:
    authored = fmt == "modelica"
    L = [f"# {drug} — `{s.name}` ({fmt})", "",
         "**This is a hand-authored reference model, not a machine extraction.**", ""]
    L.append("The Modelica file in the Modelica bundle is written and checked by a person. "
             + ("This bundle IS that file, verbatim, with a script to run it."
                if authored else
                f"This bundle is DERIVED from it: the same compartments, volumes and flows "
                f"re-expressed as {fmt}, generated from the model's curated structure so it "
                f"cannot drift from the original."))
    L += ["",
          f"- **population:** {spec.get('population')}",
          f"- **source:** {spec.get('source_checked')}",
          f"- **parameterisation:** {spec.get('parameterization')} "
          f"(F = {s.F}, so volumes and clearances are apparent)",
          "",
          "## Structure", ""]
    for m in spec["structure"]["moieties"]:
        vols = ", ".join(f"{c['id']} {c['volume_L']} L" for c in m["detail"])
        L.append(f"- **{m['name']}** ({m['role']}) — {m['compartments']}C: {vols}")
    L.append("")
    L.append("Transfers within a moiety are two-way; metabolite formation is **one-way** out "
             "of the hepatic compartment, so nothing flows back into the pro-drug.")
    L += ["", "## Observed", ""]
    L += [f"- `{c}` — {lab}" for c, lab in s.observables]
    L += ["", "## Files", ""]
    for f in files:
        if f.name.endswith(".mo"):
            what = "the authored model (the reference)"
        elif f.name.startswith("run_"):
            what = "run script — simulates and writes a CSV and a plot"
        elif f.name.endswith("_params.m"):
            what = "the parameters, as a struct"
        elif f.name.endswith("_rhs.m"):
            what = "the right-hand side of the ODE system"
        elif f.name.endswith((".sbml", ".cellml")):
            what = "the model"
        else:
            what = "supporting file"
        L.append(f"- `{f.name}` — {what}")
    L += ["", "## Running it", "", _TOOLCHAIN[fmt], "", "```bash",
          _HOWTO[fmt].format(id=s.name), "```", ""]
    v = spec.get("verification") or {}
    if v.get("peaks"):
        L += ["## What a correct run produces", "",
              f"Dose {spec['dosing']['admin_mass_kg']} kg "
              f"({spec['dosing'].get('dose_basis', '')}), 0–{int(spec['simulation']['stop_time'])} s:",
              "", "| variable | Cmax (kg/m³ = g/L) | t_max | at 24 h |", "|---|---|---|---|"]
        for k, d in v["peaks"].items():
            L.append(f"| `{k}` | {d['value']:.6g} ({d.get('clinical', '')}) | "
                     f"{d.get('t_hours')} h | {d.get('c_24h')} |")
        L.append("")
        L.append("Units are SI throughout: amounts in kg, volumes in m³, time in seconds, so a "
                 "concentration in kg/m³ is the same number as g/L.")
    L += ["", "---", "",
          f"Curated by {spec.get('curated_by', 'unknown')} ({spec.get('curated_at', '')}). "
          "Packaged by `pharmacolib.export.curated`.", ""]
    return "\n".join(L)


def _zip_bytes(files: list, extra: dict) -> bytes:
    buf = io.BytesIO()
    with zipfile.ZipFile(buf, "w", zipfile.ZIP_DEFLATED, compresslevel=9) as z:
        items = [(f.name, f.read_bytes()) for f in files]
        items += [(n, c.encode("utf-8")) for n, c in extra.items()]
        for name, data in sorted(items):
            info = zipfile.ZipInfo(name, date_time=ZIP_EPOCH)
            info.compress_type = zipfile.ZIP_DEFLATED
            info.external_attr = 0o644 << 16
            z.writestr(info, data)
    return buf.getvalue()


def build_bundles(drug: str, *, docs_dir: Path | None = None, staging: Path | None = None,
                  record: str | None = None, dry_run: bool = False) -> dict:
    """Emit all five formats for every curated exemplar of *drug* and zip them into the
    record's directory under docs/. Returns {record_key: {fmt: path}}."""
    docs_dir = Path(docs_dir) if docs_dir else paths.docs_dir()
    tdir = truth_root() / "drugs" / f"drug_{paths._slug(drug) if hasattr(paths, '_slug') else drug}"
    if not tdir.is_dir():
        tdir = truth_root() / "drugs" / f"drug_{drug}"
    cfile = tdir / "papers" / CURATED_FILE
    if not cfile.is_file():
        print(f"[curated] no {CURATED_FILE} for {drug!r} (looked in {cfile})")
        return {}
    specs = yaml.safe_load(cfile.read_text(encoding="utf-8")) or {}
    out = {}
    for key, spec in specs.items():
        if record and key != record:
            continue
        model_id = spec["model_id"]
        s = build_system(spec, model_id)
        # the docs' in-browser simulator runs shared WebAssembly templates; a curated system of
        # the PK_3M_3C shape gets that template's parameter set (else no simulator tab)
        if not dry_run:
            try:
                write_sim_payload(drug, spec, model_id, s)
            except Exception as e:
                print(f"[curated] {model_id}: web-simulator payload skipped ({type(e).__name__}: {e})")
        mo_src = tdir / "models" / "curated" / spec["model_file"]
        if not mo_src.is_file():
            print(f"[curated] {key}: authored model missing ({mo_src})")
            continue
        stop = float(spec["simulation"]["stop_time"])
        obs_vars = [f"{c}.C" for c, _ in s.observables]

        work = Path(staging) if staging else Path(
            io.BytesIO() and (docs_dir / ".curated_staging"))
        work = work / model_id
        if work.exists():
            shutil.rmtree(work)
        (work).mkdir(parents=True, exist_ok=True)

        made: dict = {}
        # 1. Modelica — the authored file, verbatim, plus a runner
        d = work / "modelica"; d.mkdir()
        shutil.copy2(mo_src, d / f"{model_id}.mo")
        (d / f"run_{model_id}.py").write_text(_MODELICA_RUNNER.format(
            name=model_id, cls=spec["modelica_class"], stop=stop, vars=obs_vars,
            lib=""), encoding="utf-8")                  # the runner reads PHARMACOLIBRARY_MO
        made["modelica"] = sorted(d.iterdir())
        # 2. FMI — the same authored model, compiled to an FMU. Built from the .mo, so it
        # cannot drift from it; skipped (with a message) when OpenModelica is unavailable,
        # since every other format must still be produced.
        try:
            from pharmacolib.export.fmu import (DEFAULT_RECORD_EVERY, DEFAULT_STEP,
                                                         DRIVER, build_fmu)
            d = work / "fmi"; d.mkdir()
            fmu = build_fmu(mo_src, spec["modelica_class"], d)
            if fmu:
                if fmu.name != f"{model_id}.fmu":
                    fmu = fmu.rename(d / f"{model_id}.fmu")
                ref = {k: v["value"] for k, v in
                       ((spec.get("verification") or {}).get("peaks") or {}).items()}
                (d / f"run_{model_id}.py").write_text(DRIVER.format(
                    name=model_id, obs=obs_vars, ref=ref, stop=stop, hours=stop / 3600.0,
                    step=DEFAULT_STEP, every=DEFAULT_RECORD_EVERY), encoding="utf-8")
                # OMC leaves its build products in the output directory (.log, .makefile,
                # _info.json, index.html, .libs). Ship only the artifact and its driver —
                # 1.5 MB of compiler leavings help nobody debug an FMU they did not build.
                keep = {fmu.name, f"run_{model_id}.py"}
                for junk in [f for f in d.iterdir() if f.name not in keep]:
                    junk.unlink() if junk.is_file() else shutil.rmtree(junk, ignore_errors=True)
                made["fmi"] = sorted(d.iterdir())
            else:
                shutil.rmtree(d, ignore_errors=True)
        except Exception as e:
            print(f"[curated] {key}: FMU export skipped ({type(e).__name__}: {e})")
            shutil.rmtree(work / "fmi", ignore_errors=True)
        # 3. SBML
        d = work / "sbml"; d.mkdir()
        (d / f"{model_id}.sbml").write_text(emit_sbml(s), encoding="utf-8")
        (d / f"run_{model_id}.py").write_text(_SBML_RUNNER.format(
            name=model_id, stop=stop,
            sel=[f"[A_{c}]" if False else f"A_{c}" for c, _ in s.observables]), encoding="utf-8")
        made["sbml"] = sorted(d.iterdir())
        # 4. CellML
        d = work / "cellml"; d.mkdir()
        (d / f"{model_id}.cellml").write_text(emit_cellml(s), encoding="utf-8")
        ids = s.ids
        (d / f"run_{model_id}.py").write_text(_CELLML_RUNNER.format(
            name=model_id, stop=stop, V=[v for _, v, _ in s.comps], names=ids,
            dose=s.F * s.dose_kg, ka=s.ka, tlag=s.tlag_s, dose_idx=ids.index(s.dose_comp),
            two_way=[(ids.index(i), ids.index(j), cl) for i, j, cl, _ in s.two_way],
            one_way=[(ids.index(i), ids.index(j), cl) for i, j, cl, _ in s.one_way],
            elim=[(ids.index(i), cl) for i, cl, _ in s.elim],
            observed=[c for c, _ in s.observables]), encoding="utf-8")
        made["cellml"] = sorted(d.iterdir())
        # 5. MATLAB (plain)
        d = work / "matlab"; d.mkdir()
        (d / f"{model_id}_params.m").write_text(emit_matlab_params(s), encoding="utf-8")
        (d / f"{model_id}_rhs.m").write_text(emit_matlab_rhs(s), encoding="utf-8")
        (d / f"run_{model_id}.m").write_text(emit_matlab_driver(s, stop), encoding="utf-8")
        made["matlab"] = sorted(d.iterdir())
        # 6. MATLAB (SimBiology)
        d = work / "matlab_simbio"; d.mkdir()
        (d / f"{model_id}_params.m").write_text(emit_matlab_params(s), encoding="utf-8")
        (d / f"run_{model_id}.m").write_text(emit_simbio(s, stop), encoding="utf-8")
        made["matlab_simbio"] = sorted(d.iterdir())

        dest_dir = docs_dir / "drugs" / f"drug_{drug}" / model_id
        paths_out = {}
        for fmt, files in made.items():
            data = _zip_bytes(files, {"README.md": readme(fmt, s, spec, drug, files)})
            dest = dest_dir / f"{model_id}_{fmt}.zip"
            if dry_run:
                print(f"  would write {dest} ({len(data)/1024:.1f} kB, {len(files)+1} files)")
            else:
                dest.parent.mkdir(parents=True, exist_ok=True)
                dest.write_bytes(data)
                print(f"  wrote {dest} ({len(data)/1024:.1f} kB, {len(files)+1} files)")
            paths_out[fmt] = dest
        out[key] = paths_out
    return out


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--drug", required=True)
    ap.add_argument("--record", help="one record key (default: every exemplar of the drug)")
    ap.add_argument("--docs-dir", help="site root (default: paths.docs_dir())")
    ap.add_argument("--staging", help="where to assemble the files (default: under docs)")
    ap.add_argument("--dry-run", action="store_true")
    ap.add_argument("--no-promote", action="store_true",
                    help="do not write _curatedv2.yaml into the knowledge base")
    args = ap.parse_args()
    if not args.no_promote:
        promote(args.drug, dry_run=args.dry_run)
    res = build_bundles(args.drug, docs_dir=Path(args.docs_dir) if args.docs_dir else None,
                        staging=Path(args.staging) if args.staging else None,
                        record=args.record, dry_run=args.dry_run)
    print(f"\n{len(res)} exemplar(s), {sum(len(v) for v in res.values())} bundle(s)")
    return 0


# ── promotion into the knowledge base ────────────────────────────────────────

CURATED_CACHE = "_curatedv2.yaml"


def promote(drug: str, *, kb_dir: Path | None = None, dry_run: bool = False) -> Path | None:
    """Write the curated exemplars into the drug's papers/ as _curatedv2.yaml.

    A SEPARATE cache, deliberately not _interpretv2.yaml. eval_truth scores the extraction
    against _truth_pk.yaml, and these records ARE that truth assembled into a model — filing
    them with the extraction would have the pipeline scored against its own answer key. The
    docs and the bundler read this file; the scorers never do.
    """
    tdir = truth_root() / "drugs" / f"drug_{drug}"
    cfile = tdir / "papers" / CURATED_FILE
    if not cfile.is_file():
        return None
    specs = yaml.safe_load(cfile.read_text(encoding="utf-8")) or {}
    truth = {}
    tf = tdir / "papers" / TRUTH_FILE
    if tf.is_file():
        truth = yaml.safe_load(tf.read_text(encoding="utf-8")) or {}

    out = {}
    for key, spec in specs.items():
        # Parameters come from the authored truth: the exemplar's own record, plus the record
        # its structure is taken from (the phenotype record carries only the fractions).
        params = []
        for src in ([spec["structure_from"]] if spec.get("structure_from") else []) + [key]:
            for p in ((truth.get(src) or {}).get("params") or []):
                params.append({**p, "source": [{"kind": "curated_truth", "record": src}],
                               "link_method": "curated", "link_confidence": 1.0})
        out[key] = {
            "status": "curated",
            "stem": key.split("::", 1)[0],
            "population": spec.get("population"),
            "study_population": spec.get("study_population"),
            "measured_compound": spec.get("measured_compound"),
            "topology_template": spec.get("topology_template"),
            "parameterization": spec.get("parameterization"),
            "parameters": params,
            "model_id": spec["model_id"],
            "modelica_class": spec.get("modelica_class"),
            "observables": spec.get("observables"),
            "structure": spec.get("structure"),
            "provenance": {"source": "curated-exemplar", "model_file": spec.get("model_file"),
                           "curated_by": spec.get("curated_by"),
                           "curated_at": str(spec.get("curated_at") or ""),
                           "source_checked": spec.get("source_checked"),
                           "reason": spec.get("reason")},
            "verification": spec.get("verification"),
        }
    kb = Path(kb_dir) if kb_dir else None
    ddir = (kb / f"drug_{drug}") if kb else paths.find_drug_dir(drug)
    if ddir is None:
        print(f"[curated] {drug!r} not in the knowledge base — nothing to promote into")
        return None
    dest = ddir / "papers" / CURATED_CACHE
    text = yaml.safe_dump(out, allow_unicode=True, sort_keys=False, default_flow_style=False)
    if dry_run:
        print(f"  would write {dest} ({len(out)} record(s))")
        return dest
    dest.parent.mkdir(parents=True, exist_ok=True)
    dest.write_text(text, encoding="utf-8")
    print(f"  promoted {len(out)} curated record(s) → {dest}")
    return dest


if __name__ == "__main__":
    raise SystemExit(main())
