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

The spec (papers/_curated_models.yaml) and the authored .mo (models/curated/) live in the truth
tree, tracked in git; promote() copies the spec into the KB's papers/_curatedv2.yaml. The
formats are written into the KB's models/ beside every other model's (emit_kb), a curated PGx
scenario's too (emit_pgx_kb), and pk.bundle packages them: the archives under docs/, each
archive's README also in the KB as {id}.README.md.

    python -m pharmacolib.export.curated --drug clopidogrel
    python -m pharmacolib.export.curated --drug clopidogrel --no-fmu --dry-run
"""
from __future__ import annotations

import argparse
import math
import re
from dataclasses import dataclass, field
from pathlib import Path

import yaml

from pharmacolib import paths

CURATED_FILE = "_curated_models.yaml"
TRUTH_FILE = "_truth_pk.yaml"

L_TO_M3 = 1e-3
CURATED_FMU_STEP = 0.005      # s, the FMU driver's default step (emit_kb)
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
  <units name="per_second"><unit units="second" exponent="-1"/></units>
  <units name="metre3"><unit units="metre" exponent="3"/></units>
  <units name="kilogram_per_metre3"><unit units="kilogram"/><unit units="metre" exponent="-3"/></units>
  <units name="kilogram_per_second"><unit units="kilogram"/><unit units="second" exponent="-1"/></units>
  <units name="metre3_per_second"><unit units="metre" exponent="3"/><unit units="second" exponent="-1"/></units>
  <component name="{name}">
"""


def _mathml(expr_lines: list) -> str:
    # the cellml prefix is declared for <cn cellml:units>; a PGx merge (export.pgx_formats)
    # adds its piecewise selections inside this block
    return ("    <math xmlns=\"http://www.w3.org/1998/Math/MathML\" "
            "xmlns:cellml=\"http://www.cellml.org/cellml/2.0#\">\n"
            + "\n".join(expr_lines) + "\n    </math>\n")


def emit_cellml(s: System) -> str:
    """CellML 2.0, one component, states as amounts. MathML is written directly — the flows
    are simple products and differences, so a generator is clearer than a dependency. Valid
    for libCellML's validator and analyser (the derived units are declared), so the runner
    simulates this file and nothing else."""
    def var(name, units, init=None, iv=""):
        i = f' initial_value="{init}"' if init is not None else ""
        return f'    <variable name="{name}" units="{units}"{i}{iv}/>\n'

    out = [_CELLML_HEAD.format(name=s.name)]
    out.append(var("time", "second"))
    out.append(var("A_depot", "kilogram", init=repr(s.F * s.dose_kg)))
    out.append(var("ka", "per_second", init=repr(s.ka)))
    out.append(var("Tlag", "second", init=repr(s.tlag_s)))
    out.append(var("absorption", "kilogram_per_second"))
    for cid, V, _ in s.comps:
        out.append(var(f"A_{cid}", "kilogram", init="0"))
        out.append(var(f"V_{cid}", "metre3", init=repr(V)))
        out.append(var(f"C_{cid}", "kilogram_per_metre3"))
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
    # absorption is held off until the lag time has passed, as in the Modelica model's
    # PeriodicDose_Enteral and the SBML, MATLAB and SimBiology renderings
    eqs.append("      <apply><eq/><ci>absorption</ci><piecewise><piece>"
               "<apply><times/><ci>ka</ci><ci>A_depot</ci></apply>"
               "<apply><geq/><ci>time</ci><ci>Tlag</ci></apply></piece>"
               "<otherwise><cn cellml:units=\"kilogram_per_second\">0</cn></otherwise>"
               "</piecewise></apply>")
    absorb = "<ci>absorption</ci>"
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

_SBML_RUNNER = '''\"\"\"Simulate {name}.sbml and write {name}.csv/.png.

Needs libroadrunner:  pip install libroadrunner matplotlib
Any SBML-capable simulator will also load the file — it is plain SBML L3 with no extensions.
The species are AMOUNTS (kg) in one unit compartment; the concentration of a compartment is
its amount over its volume parameter V_<compartment> (m^3), and that is what this writes.
\"\"\"
import os

import roadrunner

BASE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "{name}")
OBSERVED = {observed!r}            # compartment ids
xml = open(BASE + ".sbml").read()
rr = roadrunner.RoadRunner(xml)
rr.selections = ["time"] + ["A_" + c for c in OBSERVED]
res = rr.simulate(0, {stop:g}, {npts})
t = res[:, 0]
conc = [res[:, k + 1] / rr["V_" + c] for k, c in enumerate(OBSERVED)]

with open(BASE + ".csv", "w") as fh:
    fh.write("time," + ",".join("C_" + c for c in OBSERVED) + "\\n")
    for i in range(len(t)):
        fh.write(",".join(["%.10g" % float(t[i])] + ["%.10g" % float(c[i]) for c in conc]) + "\\n")
print("wrote " + BASE + ".csv")

try:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    for c, y in zip(OBSERVED, conc):
        plt.plot(t / 3600, y, label="C_" + c)
    plt.xlabel("time (h)"); plt.ylabel("concentration (kg/m3 = g/L)")
    plt.legend(); plt.grid(True); plt.tight_layout()
    plt.savefig(BASE + ".png", dpi=150)
    print("wrote " + BASE + ".png")
except ImportError:
    print("matplotlib not installed — skipped the plot")
'''

_CELLML_RUNNER = '''\"\"\"Simulate {name}.cellml and write {name}.csv/.png.

The .cellml file is CellML 2.0 (it opens in OpenCOR as it is). This runner turns that file
into Python with libCellML and integrates it with SciPy, so what it simulates is the file
itself:  pip install libcellml scipy matplotlib  (libCellML 0.6 and 0.7+).
\"\"\"
import os

import numpy as np
import libcellml as lc
from scipy.integrate import solve_ivp

BASE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "{name}")
OBSERVED = {observed!r}            # compartment ids; the outputs are C_<id>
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

# integrated in two pieces, split at the lag time, so the solver sees the absorption start
TLAG = values_at(0.0, list(states))["Tlag"]
t_eval = np.linspace(0.0, {stop:g}, {npts})
ts, ys, y0 = [], [], list(states)
cuts = sorted({{0.0, {stop:g}, *([TLAG] if 0.0 < TLAG < {stop:g} else [])}})
for a, b in zip(cuts[:-1], cuts[1:]):
    te = t_eval[(t_eval >= a) & (t_eval <= b)]
    sol = solve_ivp(rhs, (a, b), y0, t_eval=np.unique(np.r_[a, te, b]),
                    method="LSODA", rtol=1e-10, atol=1e-16)
    if not sol.success:
        raise SystemExit("integration failed: " + sol.message)
    keep = np.isin(sol.t, t_eval) & ((sol.t > a) if ts else True)
    ts += list(sol.t[keep]); ys += list(sol.y[:, keep].T); y0 = list(sol.y[:, -1])
cols = {{c: [float(values_at(tk, yk)["C_" + c]) for tk, yk in zip(ts, ys)] for c in OBSERVED}}

with open(BASE + ".csv", "w") as fh:
    fh.write("time," + ",".join("C_" + c for c in OBSERVED) + "\\n")
    for k, tk in enumerate(ts):
        fh.write(",".join(["%.10g" % float(tk)] + ["%.10g" % cols[c][k] for c in OBSERVED]) + "\\n")
print("wrote " + BASE + ".csv")

try:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    for c in OBSERVED:
        plt.plot(np.asarray(ts) / 3600, cols[c], label="C_" + c)
    plt.xlabel("time (h)"); plt.ylabel("concentration (kg/m3 = g/L)")
    plt.legend(); plt.grid(True); plt.tight_layout(); plt.savefig(BASE + ".png", dpi=150)
    print("wrote " + BASE + ".png")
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
    """The archive's README of one format of a curated exemplar (pk.bundle packages it and keeps
    it in the KB as {id}.README.md beside the files)."""
    authored = fmt == "modelica"
    L = [f"# {drug} — `{s.name}` ({fmt})", "",
         "**This is a hand-authored reference model, not a machine extraction.**", ""]
    L.append("The Modelica file in the Modelica bundle is written and checked by a person. "
             + ("This bundle IS that file, verbatim, with a script to run it."
                if authored else
                "This bundle is that model compiled to an FMU by OpenModelica."
                if fmt == "fmi" and any(f.suffix == ".fmu" for f in files) else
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
        elif f.name.endswith(".fmu"):
            what = "the authored model compiled to an FMU (FMI 2.0 co-simulation)"
        elif f.name.endswith("_params.json"):
            what = ("the model's parameters on the shared PK_3M_3C template FMU (the template is "
                    "linked on the record's page)")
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
          "Emitted by `pharmacolib.export.curated`, packaged by `pharmacolib.pk.bundle`.", ""]
    return "\n".join(L)


def _write(f: Path, text, *, dry_run: bool = False) -> str:
    """Write *text* to *f* unless it already holds exactly that.
    Returns 'written' | 'unchanged' | 'would write'."""
    data = text.encode("utf-8") if isinstance(text, str) else text
    if f.is_file() and f.read_bytes() == data:
        return "unchanged"
    if dry_run:
        return "would write"
    f.parent.mkdir(parents=True, exist_ok=True)
    f.write_bytes(data)
    return "written"


def _npts(stop: float) -> int:
    """Output points: 30 s or finer, so the 0.2-0.6 h peaks are resolved (AUC by trapezoid)."""
    return max(4001, int(stop / 30.0) + 1)


def emit_kb(drug: str, spec: dict, s: System, mroot: Path, mo_src: Path, *,
            fmu: bool = True, dry_run: bool = False) -> dict:
    """Write the exemplar's formats into the KB, where every other model's are (pk.bundle
    packages them and writes each README beside them):

        models/curated/{id}.mo, run_{id}.py         the authored model, verbatim, + OMPython runner
        models/fmu/{id}.fmu, run_{id}.py            the authored model compiled (needs OpenModelica)
        models/sbml/{id}.sbml, run_{id}.py          libroadrunner
        models/cellml/{id}.cellml, run_{id}.py      libCellML + SciPy, from the file
        models/matlab/ode/{id}_params.m, {id}_rhs.m, run_{id}.m
        models/matlab/simbiology/{id}_params.m, run_{id}.m

    Returns {path: 'written'|'unchanged'|'would write'}."""
    mid, stop = s.name, float(spec["simulation"]["stop_time"])
    obs = [c for c, _ in s.observables]
    out = {}

    def put(rel: str, text):
        f = mroot / rel
        out[f] = _write(f, text, dry_run=dry_run)

    put(f"curated/{mid}.mo", mo_src.read_bytes())
    put(f"curated/run_{mid}.py", _MODELICA_RUNNER.format(
        name=mid, cls=spec["modelica_class"], stop=stop, vars=[f"{c}.C" for c in obs], lib=""))
    put(f"sbml/{mid}.sbml", emit_sbml(s))
    put(f"sbml/run_{mid}.py", _SBML_RUNNER.format(name=mid, observed=obs, stop=stop,
                                                  npts=_npts(stop)))
    put(f"cellml/{mid}.cellml", emit_cellml(s))
    put(f"cellml/run_{mid}.py", _CELLML_RUNNER.format(name=mid, observed=obs, stop=stop,
                                                      npts=_npts(stop)))
    put(f"matlab/ode/{mid}_params.m", emit_matlab_params(s))
    put(f"matlab/ode/{mid}_rhs.m", emit_matlab_rhs(s))
    put(f"matlab/ode/run_{mid}.m", emit_matlab_driver(s, stop))
    put(f"matlab/simbiology/{mid}_params.m", emit_matlab_params(s))
    put(f"matlab/simbiology/run_{mid}.m", emit_simbio(s, stop))
    if fmu and not dry_run:
        # the FMI download is the authored model compiled: built from the .mo, it cannot
        # drift from it. Skipped (with a message) without OpenModelica; the FMI archive then
        # falls back to the template payload (fmu_params/) and its driver.
        import tempfile
        try:
            from pharmacolib.export.fmu import (DEFAULT_RECORD_EVERY, DEFAULT_STEP, DRIVER,
                                                build_fmu)
            with tempfile.TemporaryDirectory() as td:
                built = build_fmu(mroot / "curated" / f"{mid}.mo", spec["modelica_class"], Path(td))
                if built:
                    put(f"fmu/{mid}.fmu", built.read_bytes())
                    ref = {f"{k}": v["value"] for k, v in
                           ((spec.get("verification") or {}).get("peaks") or {}).items()}
                    # the authored dose is a 1 s pulse: a step overshoots it by one step, so
                    # DEFAULT_STEP (0.02 s) puts every peak 2.0 % high, the edge of the formats'
                    # 2 % agreement; 0.005 s is 0.5 % (a 24 h run in about a minute)
                    step = min(DEFAULT_STEP, CURATED_FMU_STEP)
                    put(f"fmu/run_{mid}.py", DRIVER.format(
                        name=mid, obs=[f"{c}.C" for c in obs], ref=ref, stop=stop,
                        hours=stop / 3600.0, step=step,
                        every=max(1, round(DEFAULT_RECORD_EVERY * DEFAULT_STEP / step))))
                else:
                    print(f"[curated] {mid}: FMU not built")
        except Exception as e:
            print(f"[curated] {mid}: FMU export skipped ({type(e).__name__}: {e})")
    return out


def _with_pk3m(s: System, overrides: dict) -> System:
    """A copy of *s* with PK_3M_3C parameter overrides applied to its flows (pk3m_parameters,
    inverted): CL1 = elimination from hepatic, q1_m{i}1 = formation into metabolite i,
    CLm{i} = elimination of metabolite i. A PGx payload (engineer_pgx) names the parameters a
    phenotype changes in the template's terms; the curated emitters need the flows."""
    import copy
    v = copy.deepcopy(s)
    parent = v.comps[0][2]
    first_comp, seen = {}, []
    for cid, _, m in v.comps:
        if m != parent and m not in seen:
            seen.append(m)
            first_comp[len(seen)] = cid
    for k, val in overrides.items():
        if k == "CL1":
            v.elim = [(a, val if a == "hepatic" else cl, sym) for a, cl, sym in v.elim]
            continue
        mt = re.fullmatch(r"q1_m(\d)1", k)
        if mt and int(mt[1]) in first_comp:
            to = first_comp[int(mt[1])]
            v.one_way = [(a, b, val if (a == "hepatic" and b == to) else cl, sym)
                         for a, b, cl, sym in v.one_way]
            continue
        mt = re.fullmatch(r"CLm(\d)", k)
        if mt and int(mt[1]) in first_comp:
            to = first_comp[int(mt[1])]
            v.elim = [(a, val if a == to else cl, sym) for a, cl, sym in v.elim]
            continue
        raise ValueError(f"PGx override {k} has no flow in the curated structure")
    got = pk3m_parameters(v)
    if got is None:
        raise ValueError("a PGx variant lost the PK_3M_3C shape")
    for k, val in overrides.items():
        if not math.isclose(got[k], val, rel_tol=1e-12):
            raise ValueError(f"PGx override {k} was not applied")
    return v


def _pgx_python_runner(text: str, gene: str, name: str, fmt: str) -> str:
    """A curated Python runner that takes the phenotype as its argument (python run_X.py 2):
    the `metabolizer` value in the file is set before it is loaded, and the outputs are named
    {id}_{Phenotype}.csv/.png — as export.pgx_formats does for an extracted model."""
    from pharmacolib.export import pgx_formats as PF
    if fmt == "sbml":
        load = 'xml = open(BASE + ".sbml").read()\n'
        pat = r'(<parameter\b[^>]*\bid="metabolizer"[^>]*\bvalue=")[^"]*'
        sub = (load + "xml = re.sub(r'" + pat + "', r\"\\g<1>%d\" % METABOLIZER, xml)\n"
               'BASE += "_" + PHENOTYPES[METABOLIZER - 1]\n')
    else:
        load = 'model = lc.Parser().parseModel(open(BASE + ".cellml").read())\n'
        pat = r'(<variable name="metabolizer" units="dimensionless" initial_value=")[^"]*'
        sub = ("_text = re.sub(r'" + pat + "', r\"\\g<1>%d\" % METABOLIZER, "
               'open(BASE + ".cellml").read())\n'
               "model = lc.Parser().parseModel(_text)\n"
               'BASE += "_" + PHENOTYPES[METABOLIZER - 1]\n')
    if load not in text or "\nimport " not in text:
        raise PF.MergeError(f"{fmt} runner has an unexpected shape")
    text = text.replace(load, sub, 1)
    i = text.index("\nimport ") + 1
    return text[:i] + PF._py_header(gene, name) + text[i:]


def emit_pgx_kb(drug: str, s: System, spec: dict, mroot: Path, *, dry_run: bool = False) -> dict:
    """SBML, CellML and MATLAB of each curated PGx scenario ({id}_PGx_{gene}, whose payload
    engineer_pgx.write_curated_pgx_payload wrote): every phenotype is rendered by the curated
    emitters and the renderings are merged into one model with `metabolizer` as a parameter
    (export.pgx_formats.merge_*, as for an extracted model). SimBiology is not written: its
    script carries the values in reactions, not in a parameter function. Returns
    {pgx id: {format: 'written'|'unchanged'|'would write'|'refused: …'}}."""
    import json
    from pharmacolib.export import pgx_formats as PF
    mid, stop = s.name, float(spec["simulation"]["stop_time"])
    obs = [c for c, _ in s.observables]
    result = {}
    for jf in sorted((mroot / "fmu_params").glob(f"{mid}_PGx_*_params.json")):
        try:
            payload = json.loads(jf.read_text(encoding="utf-8"))
        except (OSError, ValueError):
            continue
        block = payload.get("pgx") or {}
        if block.get("baseline_model") != mid or block.get("baseline_status") != "curated":
            continue
        name = payload["model_id"]
        gene = block.get("gene") or name.rpartition("_PGx_")[2]
        res = result[name] = {}
        try:
            variants = {ph: _with_pk3m(s, ov) for ph, ov in (block.get("phenotypes") or {}).items()}
        except ValueError as e:
            res["all"] = f"refused: {e}"
            continue
        if PF.REFERENCE not in variants or len(variants) < 2:
            res["all"] = "refused: no reference phenotype or no variant"
            continue
        texts = {
            "sbml": lambda: PF.merge_sbml({ph: emit_sbml(v) for ph, v in variants.items()},
                                          name, gene),
            "cellml": lambda: PF.merge_cellml({ph: emit_cellml(v) for ph, v in variants.items()},
                                              name, mid, gene),
            "matlab": lambda: PF.merge_matlab({ph: emit_matlab_params(v)
                                               for ph, v in variants.items()}, name, mid, gene),
        }
        for key, merge in texts.items():
            try:
                merged = merge()
                if key == "sbml":
                    run = _pgx_python_runner(_SBML_RUNNER.format(
                        name=name, observed=obs, stop=stop, npts=_npts(stop)), gene, name, "sbml")
                    files = {mroot / "sbml" / f"{name}.sbml": merged,
                             mroot / "sbml" / f"run_{name}.py": run}
                elif key == "cellml":
                    run = _pgx_python_runner(_CELLML_RUNNER.format(
                        name=name, observed=obs, stop=stop, npts=_npts(stop)), gene, name, "cellml")
                    files = {mroot / "cellml" / f"{name}.cellml": merged,
                             mroot / "cellml" / f"run_{name}.py": run}
                else:
                    d = mroot / "matlab" / "ode"
                    files = {d / f"{name}_params.m": merged,
                             d / f"{name}_rhs.m": emit_matlab_rhs(s).replace(f"{mid}_rhs", f"{name}_rhs"),
                             d / f"run_{name}.m": PF.runner_matlab(emit_matlab_driver(s, stop),
                                                                   mid, name, gene)}
            except PF.MergeError as e:
                res[key] = f"refused: {e}"
                continue
            acts = [_write(f, t, dry_run=dry_run) for f, t in files.items()]
            res[key] = ("written" if "written" in acts else
                        "would write" if "would write" in acts else "unchanged")
    return result


def kb_spec(drug: str, model_id: str) -> dict | None:
    """The exemplar's spec as the KB holds it (papers/_curatedv2.yaml, written by promote):
    enough to rebuild its System and its README without the truth tree."""
    d = paths.find_drug_dir(f"drug_{drug}") or paths.find_drug_dir(drug)
    f = d / "papers" / CURATED_CACHE if d else None
    if f is None or not f.is_file():
        return None
    for rec in (yaml.safe_load(f.read_text(encoding="utf-8")) or {}).values():
        if isinstance(rec, dict) and rec.get("model_id") == model_id:
            prov = rec.get("provenance") or {}
            spec = {**{k: prov.get(k) for k in ("model_file", "curated_by", "curated_at",
                                                 "source_checked", "reason")}, **rec}
            if all(spec.get(k) for k in ("structure", "dosing", "absorption", "simulation")):
                return spec
            return None
    return None


def build_bundles(drug: str, *, docs_dir: Path | None = None, record: str | None = None,
                  dry_run: bool = False, fmu: bool = True) -> dict:
    """Emit every curated exemplar of *drug* (and its PGx scenarios) into the KB, then package
    them with pk.bundle like every other model: the archives go to the record's directory
    under docs/, each README also beside the files in the KB. Returns {record_key: {...}}."""
    from pharmacolib.pk import bundle as B
    docs_dir = Path(docs_dir) if docs_dir else paths.docs_dir()
    tdir = truth_root() / "drugs" / f"drug_{drug}"
    cfile = tdir / "papers" / CURATED_FILE
    if not cfile.is_file():
        print(f"[curated] no {CURATED_FILE} for {drug!r} (looked in {cfile})")
        return {}
    kb_dir = paths.find_drug_dir(f"drug_{drug}") or paths.find_drug_dir(drug)
    if kb_dir is None:
        print(f"[curated] {drug!r} not in the knowledge base")
        return {}
    mroot = kb_dir / "models"
    specs = yaml.safe_load(cfile.read_text(encoding="utf-8")) or {}
    out = {}
    for key, spec in specs.items():
        if record and key != record:
            continue
        model_id = spec["model_id"]
        s = build_system(spec, model_id)
        mo_src = tdir / "models" / "curated" / spec["model_file"]
        if not mo_src.is_file():
            print(f"[curated] {key}: authored model missing ({mo_src})")
            continue
        files = emit_kb(drug, spec, s, mroot, mo_src, fmu=fmu, dry_run=dry_run)
        # the docs' in-browser simulator runs the shared PK_3M_3C template; the payload also
        # seeds the curated PGx scenarios (engineer_pgx.write_curated_scenarios)
        if not dry_run:
            try:
                write_sim_payload(drug, spec, model_id, s)
            except Exception as e:
                print(f"[curated] {model_id}: web-simulator payload skipped ({type(e).__name__}: {e})")
        pgx = emit_pgx_kb(drug, s, spec, mroot, dry_run=dry_run)
        for name, res in pgx.items():
            print(f"[curated] {name}: " + ", ".join(f"{k} {v}" for k, v in res.items()))
        bundles = {}
        for mid in [model_id, *pgx]:
            bundles[mid] = B.bundle_record(drug, mid, docs_dir=docs_dir, dry_run=dry_run)
            for _fmt, (act, path) in sorted(bundles[mid].items()):
                print(f"  {act:11s} {path}")
        n = sum(1 for a in files.values() if a != "unchanged")
        print(f"[curated] {model_id}: {len(files)} KB file(s), {n} changed")
        out[key] = {"files": files, "pgx": pgx, "bundles": bundles}
    return out


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--drug", required=True)
    ap.add_argument("--record", help="one record key (default: every exemplar of the drug)")
    ap.add_argument("--docs-dir", help="site root (default: paths.docs_dir())")
    ap.add_argument("--dry-run", action="store_true")
    ap.add_argument("--no-fmu", action="store_true",
                    help="do not compile the authored model to an FMU (needs OpenModelica)")
    ap.add_argument("--no-promote", action="store_true",
                    help="do not write _curatedv2.yaml into the knowledge base")
    args = ap.parse_args()
    if not args.no_promote:
        promote(args.drug, dry_run=args.dry_run)
    res = build_bundles(args.drug, docs_dir=Path(args.docs_dir) if args.docs_dir else None,
                        record=args.record, dry_run=args.dry_run, fmu=not args.no_fmu)
    print(f"\n{len(res)} exemplar(s)")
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
            # the rest of the spec, so the KB alone rebuilds the system, its formats and their
            # READMEs (kb_spec; pk.bundle) — the truth tree is not shipped
            "dosing": spec.get("dosing"),
            "absorption": spec.get("absorption"),
            "simulation": spec.get("simulation"),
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
