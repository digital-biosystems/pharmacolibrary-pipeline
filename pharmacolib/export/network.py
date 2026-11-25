"""The parent–metabolite templates (PK_3M_3C / PK_3M_9C) as a linear compartment network —
the one structure MATLAB, SBML and CellML are generated from.

WHY

The three exporters were written around one mammillary struct (Vc, CL, Vp, Q, ka) from
matlab.pk_params_from_record. Handed a PK_3M record, that struct is the PARENT's
disposition alone: the metabolites the Modelica model and the web simulator show were
silently missing from every other format.

The network is read from the model the engineer rendered (engineer_agent._render_3m), not
re-derived from the record, so the four formats carry the same numbers by construction:
the library's own component graph (_TOPOLOGY, transcribed from the .mo sources) plus the
parameter values of the `extends PK_3M_*(…)` clause. A compartment whose volume is 0 is
not used by the model and is dropped with every transfer touching it.

Units (clinical, as in the other exporters): amount mg, volume L, time h, rate constants
1/h. A transfer src→dst runs at k·A_src with k = CL/V_src; the destination gains ratio·k·A_src
— ratio = MW_dst/MW_src for a metabolic conversion (one molecule becomes one molecule),
1 for distribution. Dosing is the Modelica model's own schedule, so the formats agree to
solver precision: the dose (F·dose when oral) enters at a constant rate over `dose_duration`
from `dose_start` = adminTime (+ Tlag when oral — the library applies the lag by starting the
pulse later) — into the absorption depot (first order ka) when oral, straight into the
dosing compartment when IV.
"""
from __future__ import annotations

import math
import re

# (component graph of Pharmacolibrary.Pharmacokinetic.Models.PK_3M_*)
# compartments: (id, volume parameter, molecule 0 = parent / 1 = M1 / 2 = M2)
# transfers:    (src, dst, clearance parameter, conversion?)  conversion: ratio MW_dst/MW_src
# eliminations: (compartment, clearance parameter)
_TOPOLOGY = {
    "PK_3M_3C": {
        "compartments": [("hepatic", "Vd1", 0), ("central", "Vd2", 0), ("peripheral", "Vd3", 0),
                         ("central_M1", "Vd1m1", 1), ("peripheral_M1", "Vd2m1", 1),
                         ("central_M2", "Vd1m2", 2), ("peripheral_M2", "Vd2m2", 2)],
        "transfers": [("hepatic", "central", "q12", False), ("central", "hepatic", "q21", False),
                      ("central", "peripheral", "q23", False), ("peripheral", "central", "q32", False),
                      ("hepatic", "central_M1", "q1_m11", True), ("central_M1", "hepatic", "qm11_1", True),
                      ("central_M1", "peripheral_M1", "qm11_m12", False),
                      ("peripheral_M1", "central_M1", "qm12_m11", False),
                      ("hepatic", "central_M2", "q1_m21", True), ("central_M2", "hepatic", "qm21_1", True),
                      ("central_M2", "peripheral_M2", "qm21_m22", False),
                      ("peripheral_M2", "central_M2", "qm22_m21", False)],
        "eliminations": [("hepatic", "CL1"), ("central_M1", "CLm1"), ("central_M2", "CLm2")],
        "dose": "hepatic",
    },
    "PK_3M_9C": {
        "compartments": [("central", "Vd1", 0), ("peripheral", "Vd2", 0), ("peripheral2", "Vd3", 0),
                         ("central_M1", "Vd1m1", 1), ("peripheral_M1", "Vd2m1", 1),
                         ("peripheral2_M1", "Vd3m1", 1),
                         ("central_M2", "Vd1m2", 2), ("peripheral_M2", "Vd2m2", 2),
                         ("peripheral2_M2", "Vd3m2", 2)],
        "transfers": [("central", "peripheral", "q12", False), ("peripheral", "central", "q21", False),
                      ("central", "peripheral2", "q13", False), ("peripheral2", "central", "q31", False),
                      ("central", "central_M1", "q1_m11", True), ("central", "central_M2", "q1_m21", True)]
                     + [t for i in (1, 2) for t in (
                         (f"central_M{i}", f"peripheral_M{i}", f"qm{i}1_m{i}2", False),
                         (f"peripheral_M{i}", f"central_M{i}", f"qm{i}2_m{i}1", False),
                         (f"central_M{i}", f"peripheral2_M{i}", f"qm{i}1_m{i}3", False),
                         (f"peripheral2_M{i}", f"central_M{i}", f"qm{i}3_m{i}1", False))],
        "eliminations": [("central", "CL1"), ("central_M1", "CLm1"), ("central_M2", "CLm2")],
        "dose": "central",
    },
}
_OUTPUTS = {"C_central": "central", "C_M1": "central_M1", "C_M2": "central_M2"}
_MW = {0: "MW", 1: "MW_m1", 2: "MW_m2"}
_MOD_RE = re.compile(r"extends\s+[\w.]+\.(PK_3M_\w+)\s*\((.*?)\)\s*;", re.S)


def parameters_from_mo(mo_text: str) -> tuple[str | None, dict, bool]:
    """(template, {parameter: SI value}, iv) from a rendered PK_3M model's extends clause —
    covariate expressions evaluated at the declared (typical-subject) values, exactly as the
    FMU payload reads them (export.fmu.parameters_from_text)."""
    from pharmacolib.export.fmu import parameters_from_text
    m = _MOD_RE.search(mo_text)
    if not m:
        return None, {}, False
    p = parameters_from_text(mo_text)
    # IV: the templates' infusion source (infusionMass > 0 with no oral dose), or a model
    # written before it existed (a redeclared PeriodicDose)
    iv = bool(re.search(r"\bredeclare\b", m.group(2))) or (
        p.get("infusionMass", 0) > 0 and not p.get("adminMass", 1e-4))
    return m.group(1), p, iv


def network_from_params(template: str, p: dict, *, iv: bool, labels: dict | None = None) -> dict:
    """The clinical-unit network of a PK_3M template with parameter values *p* (SI)."""
    topo = _TOPOLOGY[template]
    mw = {i: p.get(_MW[i], 0.0) for i in _MW}
    comps = [(cid, p.get(vpar, 0.0) * 1e3, mol) for cid, vpar, mol in topo["compartments"]]
    used = {cid for cid, v, _ in comps if v > 0}
    mol_of = {cid: mol for cid, _, mol in comps}
    vol = {cid: v for cid, v, _ in comps}

    def ratio(src, dst):
        a, b = mw[mol_of[src]], mw[mol_of[dst]]
        return b / a if a > 0 and b > 0 else 1.0

    transfers = []
    for src, dst, par, conv in topo["transfers"]:
        cl = p.get(par, 0.0) * 3.6e6                    # m3/s -> L/h
        if cl > 0 and src in used and dst in used:
            transfers.append({"src": src, "dst": dst, "k": cl / vol[src], "CL": cl,
                              "ratio": ratio(src, dst) if conv else 1.0, "param": par})
    elims = []
    for cid, par in topo["eliminations"]:
        cl = p.get(par, 0.0) * 3.6e6
        if cl > 0 and cid in used:
            elims.append({"src": cid, "k": cl / vol[cid], "CL": cl, "param": par})
    labels = labels or {}
    infusion = iv and p.get("infusionMass", 0) > 0     # the template's own IV source
    return {
        "template": template,
        "route": "iv_bolus" if iv else "oral",
        "dose": (p["infusionMass"] if infusion else p.get("adminMass", 1e-4)) * 1e6,   # kg -> mg
        "F": 1.0 if iv else p.get("F", 1.0),
        "ka": p.get("ka", 1 / 60) * 3600.0,              # 1/s -> 1/h
        "Tlag": 0.0 if iv else p.get("Tlag", 600.0) / 3600.0,
        # the template's pulse: from adminTime (default 60 s) + Tlag, lasting adminDuration
        "dose_start": (p.get("adminTime", 60.0) + (0.0 if iv else p.get("Tlag", 600.0))) / 3600.0,
        "dose_duration": max(p.get("infusionDuration", p.get("adminDuration", 1.0)) if infusion
                             else p.get("adminDuration", 1.0), 1e-3) / 3600.0,
        "compartments": [{"id": cid, "V": v, "molecule": mol} for cid, v, mol in comps if cid in used],
        "transfers": transfers,
        "eliminations": elims,
        # an IV dose enters the parent central compartment (PK_3M_3C: bypassing the liver)
        "dose_into": "central" if iv else topo["dose"],
        "outputs": {o: c for o, c in _OUTPUTS.items() if c in used},
        "labels": {o: labels.get(o, o) for o, c in _OUTPUTS.items() if c in used},
        "molar_masses": {o: mw[mol_of[c]] for o, c in _OUTPUTS.items()
                         if c in used and mw[mol_of[c]] > 0},
    }


def three_m_network(record: dict, drug: str, stem: str, population: str) -> dict | None:
    """The network of the PK_3M model the engineer builds for *record*, or None when the
    record is not built with a PK_3M template (the caller keeps its mammillary path)."""
    from pharmacolib.pk import engineer_agent as ea
    if not ea.three_m_template(record):
        return None
    art = ea.ModelArtifacts(drug=drug, stem=stem, population=population, record=record)
    out = ea._render_3m(art, model_name="M")
    if not out:
        return None
    template, params, iv = parameters_from_mo(out[0])
    if template not in _TOPOLOGY:
        return None
    return network_from_params(template, params, iv=iv, labels=ea._three_m_labels(record))


def rate_matrix(net: dict) -> tuple[list[str], list[list[float]]]:
    """(state ids, K) with dA/dt = K·A over the network's compartments (depot excluded)."""
    ids = [c["id"] for c in net["compartments"]]
    ix = {c: i for i, c in enumerate(ids)}
    K = [[0.0] * len(ids) for _ in ids]
    for t in net["transfers"]:
        s, d = ix[t["src"]], ix[t["dst"]]
        K[s][s] -= t["k"]
        K[d][s] += t["k"] * t["ratio"]
    for e in net["eliminations"]:
        s = ix[e["src"]]
        K[s][s] -= e["k"]
    return ids, K


def family(net: dict) -> str:
    if net["template"] == "TK_Retention":
        n = len(net["compartments"])
        return f"TK_Retention retention function, {n} pool{'s' if n != 1 else ''} (V = 1 L each: A/V = burden in mg)"
    mols = sorted({c["molecule"] for c in net["compartments"]})
    return (f"{net['template']} parent + {len(mols) - 1} metabolite(s), "
            f"{len(net['compartments'])} compartments, "
            f"{'oral' if net['route'] == 'oral' else 'IV bolus'}")


# ── toxin retention functions (TK_Retention) ───────────────────────────────────────────────
#
# R(t) = sum_i A_i exp(-ln2 t / Tb_i) is a set of independent pools with no volume, each
# receiving the fraction A_i of the absorbed intake and losing it at lambda_i = ln2/Tb_i. As a
# network: one compartment per pool, no transfers, one elimination per pool, the dose split
# A_i into the pools (dose_split). A pool has no measured volume, so V = 1 L: the exporters'
# "concentration" A/V is then numerically the pool's burden in mg. The retained fraction
# R(t) = burden / (F·dose) after the intake is what the Modelica model and the web simulator
# report.
_RET_MOD_RE = re.compile(r"extends\s+[\w.]+\.TK_Retention\s*\((.*?)\)\s*;", re.S)


def retention_network_from_mo(mo_text: str) -> dict | None:
    """The network of a rendered TK_Retention model, or None for any other model."""
    from pharmacolib.export.fmu import parameters_from_text
    m = _RET_MOD_RE.search(mo_text)
    if not m:
        return None
    n = re.search(r"\bnPool\s*=\s*(\d+)", m.group(1))
    npool = int(n.group(1)) if n else 2
    p = parameters_from_text(mo_text)
    a = [p.get(f"A[{i}]") for i in range(1, npool + 1)]
    tb = [p.get(f"Tb[{i}]") for i in range(1, npool + 1)]
    if any(x is None for x in a + tb) or any(x <= 0 for x in tb):
        return None
    pools = [f"pool_{i}" for i in range(1, npool + 1)]
    single = npool == 1
    return {
        "template": "TK_Retention",
        "route": "iv_bolus",                       # the intake enters the pools directly
        "dose": p.get("adminMass", 1e-6) * 1e6,    # kg -> mg
        "F": p.get("F", 1.0),
        "ka": 0.0,
        "Tlag": 0.0,
        "dose_start": p.get("adminTime", 60.0) / 3600.0,
        "dose_duration": max(p.get("adminDuration", 600.0), 1e-3) / 3600.0,
        "compartments": [{"id": c, "V": 1.0, "molecule": 0} for c in pools],
        "transfers": [],
        "eliminations": [{"src": c, "k": math.log(2) / (t / 3600.0), "CL": None,
                          "param": f"Tb[{i}]"} for i, (c, t) in enumerate(zip(pools, tb), 1)],
        "dose_into": pools[0],
        "dose_split": dict(zip(pools, a)),
        "outputs": {("burden" if single else f"burden_{c}"): c for c in pools},
        "labels": ({"burden": "whole-body burden (mg)"} if single else
                   {f"burden_{c}": f"burden of {c} (mg; A = {f:g}, Tb = {t / 86400:g} d)"
                    for c, f, t in zip(pools, a, tb)}),
        "molar_masses": {},
        "half_lives_h": [t / 3600.0 for t in tb],
    }


def retention_network(record: dict, drug: str, stem: str, population: str) -> dict | None:
    """The network of the TK_Retention model the engineer builds for *record*, or None when
    the record is not built as a retention function."""
    from pharmacolib.pk import engineer_agent as ea
    from pharmacolib.pk import retention
    rec = ea.resolve_buildable_template(record)
    if str(rec.get("topology_template") or "") != retention.TOPOLOGY:
        return None
    art = ea.ModelArtifacts(drug=drug, stem=stem, population=population, record=rec)
    body, _ = ea.render_model_body(art)
    return retention_network_from_mo(body)


def model_network(record: dict, drug: str, stem: str, population: str) -> dict | None:
    """A record's network for MATLAB/SBML/CellML: PK_3M parent–metabolite or TK_Retention;
    None keeps the exporter's mammillary path."""
    return (three_m_network(record, drug, stem, population)
            or retention_network(record, drug, stem, population))


def runner_words(net: dict) -> dict:
    """Words the generated runners use for a network's outputs: a PK_3M network reports
    concentrations (mg/L) of a parent and its metabolites; a retention function reports the
    body burden (mg) in its pools (V = 1 L, so A/V is the amount)."""
    if net.get("template") == "TK_Retention":
        return {"what": "a toxin retention function", "ylabel": "body burden [mg]",
                "unit": "mg", "suffix": "mg", "title_tail": "retention function",
                "peak": "peak"}
    return {"what": "a parent and its metabolites", "ylabel": "concentration [mg/L]",
            "unit": "mg/L", "suffix": "mg_per_L", "title_tail": "parent + metabolites",
            "peak": "Cmax"}
