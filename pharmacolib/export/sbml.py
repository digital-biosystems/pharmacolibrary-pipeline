#!/usr/bin/env python3
"""
export/sbml.py — generate SBML models for a drug's population-PK parameter sets.

SBML is the interchange standard for systems-biology / PK models: the emitted .sbml
files run in COPASI, Tellurium/libRoadRunner, VCell, etc. One generic reaction-based
builder parameterised by (ncmt, route) covers the whole model family — 1-/2-/3-…-
compartment × {IV bolus, oral first-order} — reusing the SAME clinical-unit parameter
struct as the MATLAB export (export.matlab.pk_params_from_record), so Modelica / MATLAB
/ SBML stay numerically identical.

Model (amounts, one dimensionless 'body' compartment; volumes live in the micro-rate
constants):
  species     A_depot (oral only), A_central, A_p1 … A_p{ncmt-1}
  parameters  Vc, k10 = CL/Vc, ka, kcp{j} = Q(j)/Vc, kpc{j} = Q(j)/Vp(j)
  reactions   absorption (oral, gated on time >= Tlag), elimination,
              central<->peripheral distribution
  output      assignment rule Cc = A_central / Vc   (plasma concentration)
  dose        IV bolus -> A_central(0)=dose ; oral -> A_depot(0)=F*dose
Time unit is hours, volumes L, amounts mg by convention (values carry the units).

Each model also gets a headless Tellurium runner (run_{name}.py) that simulates it and
writes {name}.csv, {name}.json and {name}.png next to the .sbml (no interactive window).

Requires the optional `simplesbml` package (pip install simplesbml → pulls
python-libsbml); if absent, export is skipped with a note. The runner additionally
needs `tellurium` at run time.

Usage:
  python -m pharmacolib.export.sbml tolvaptan
  python -m pharmacolib.export.sbml ibuprofen --out /tmp/sbml --no-runner
"""

from __future__ import annotations

import argparse
from pathlib import Path

from pharmacolib import paths
from pharmacolib.pk.engineer_agent import check_pk_params, slugify
from pharmacolib.export.matlab import output_points, pk_params_canonical, pk_params_from_record, _model_name
from pharmacolib.export.network import model_network, runner_words
from pharmacolib.pk.engineer_agent import simulation_horizon


def _model_family(p: dict) -> str:
    """Human label for the structural family, e.g. '2-compartment oral'."""
    route = "oral" if p["route"] == "oral" else "IV bolus"
    return f"{p['ncmt']}-compartment {route}"


def build_pk_sbml(p: dict, *, name: str = "pk_model", notes: str = "") -> str:
    """Build an SBML (L3) document string for the PK parameter struct *p*.

    Generic over (ncmt, route): oral adds an absorption depot; each peripheral adds a
    reversible distribution reaction. Raises ImportError if simplesbml is unavailable.
    """
    import simplesbml

    m = simplesbml.SbmlModel()
    m.addCompartment(1.0, comp_id="body")           # dimensionless; amounts tracked
    oral = p["route"] == "oral"
    ncmt = int(p["ncmt"])

    # species (amounts) with route-specific initial dose
    if oral:
        m.addSpecies("A_depot", float(p["F"]) * float(p["dose"]), comp="body")
    m.addSpecies("A_central", 0.0 if oral else float(p["dose"]), comp="body")
    for j in range(1, ncmt):
        m.addSpecies(f"A_p{j}", 0.0, comp="body")

    # parameters (micro-constants carry the volumes)
    m.addParameter("Vc", float(p["Vc"]))
    m.addParameter("k10", float(p["CL"]) / float(p["Vc"]))
    if oral:
        m.addParameter("ka", float(p["ka"]))
        m.addParameter("Tlag", float(p.get("Tlag") or 0.0))
    for j in range(1, ncmt):
        m.addParameter(f"kcp{j}", float(p["Q"][j - 1]) / float(p["Vc"]))
        m.addParameter(f"kpc{j}", float(p["Q"][j - 1]) / float(p["Vp"][j - 1]))

    # reactions
    if oral:
        # Absorption lag. SBML has events, but a piecewise kinetic law expresses the same
        # thing without one and is the identical construct export.cellml uses, so the two
        # formats cannot drift. Nothing leaves the depot before Tlag; the dose is not
        # rescaled, so the whole of it still arrives, only later.
        rate = ("ka * A_depot" if not float(p.get("Tlag") or 0.0)
                else "piecewise(0, time < Tlag, ka * A_depot)")
        m.addReaction(["A_depot"], ["A_central"], rate, rxn_id="absorption")
    m.addReaction(["A_central"], [], "k10 * A_central", rxn_id="elimination")
    for j in range(1, ncmt):
        m.addReaction(["A_central"], [f"A_p{j}"], f"kcp{j} * A_central",
                      rxn_id=f"dist{j}_out")
        m.addReaction([f"A_p{j}"], ["A_central"], f"kpc{j} * A_p{j}",
                      rxn_id=f"dist{j}_in")

    # plasma concentration output
    m.addParameter("Cc", 0.0)
    m.addAssignmentRule("Cc", "A_central / Vc")

    xml = m.toSBML()
    # annotate name + notes/units in the model element (light touch via libsbml)
    try:
        import libsbml
        doc = libsbml.readSBMLFromString(xml)
        model = doc.getModel()
        if model is not None:
            model.setId(name)
            note = (f"{notes} Family: {_model_family(p)}. Units: time hours, volume L, "
                    f"amount mg; concentration Cc in mg/L.").strip()
            model.setNotes(libsbml.XMLNode.convertStringToXMLNode(
                f"<body xmlns='http://www.w3.org/1999/xhtml'><p>{note}</p></body>"))
            xml = libsbml.writeSBMLToString(doc)
    except Exception:
        pass
    return xml


def build_network_sbml(net: dict, *, name: str = "pk_model", notes: str = "") -> str:
    """A PK_3M parent–metabolite model (export.network) as SBML: one amount species per
    compartment, one reaction per transfer / elimination, the dose as a zero-order input over
    the template's own pulse, and an assignment rule C_* = A/V per reported molecule.

    A metabolic conversion forms MW_dst/MW_src mg per mg converted: its product's
    stoichiometry is that ratio (set through libsbml — simplesbml parses integers only)."""
    import simplesbml
    from pharmacolib.export.network import family

    m = simplesbml.SbmlModel()
    m.addCompartment(1.0, comp_id="body")
    oral = net["route"] == "oral"
    if oral:
        m.addSpecies("A_depot", 0.0, comp="body")
        m.addParameter("ka", float(net["ka"]))
    for c in net["compartments"]:
        m.addSpecies(f"A_{c['id']}", 0.0, comp="body")
        m.addParameter(f"V_{c['id']}", float(c["V"]))
    t1, dur = float(net["dose_start"]), float(net["dose_duration"])
    m.addParameter("dose", float(net["dose"]))
    m.addParameter("F", float(net["F"]))
    m.addParameter("t_dose", t1)
    m.addParameter("dose_duration", dur)
    target = "A_depot" if oral else f"A_{net['dose_into']}"
    # the pulse's edges as EVENTS (root-found by the solver) switching a rate parameter — a
    # piecewise() rate law with these edges stalled CVODE at the pulse start (h -> 1e-22)
    m.addParameter("rate_in", 0.0)
    split = net.get("dose_split")
    if split and not oral:
        # a retention function: the intake divides into its pools by their fractions A_i
        for cid, frac in split.items():
            m.addParameter(f"frac_{cid}", float(frac))
            m.addReaction([], [f"A_{cid}"], f"frac_{cid} * rate_in", rxn_id=f"dosing_{cid}")
    else:
        m.addReaction([], [target], "rate_in", rxn_id="dosing")
    m.addEvent("time >= t_dose", {"rate_in": "F * dose / dose_duration"}, event_id="dose_on")
    m.addEvent("time >= t_dose + dose_duration", {"rate_in": "0"}, event_id="dose_off")
    if oral:
        m.addReaction(["A_depot"], [f"A_{net['dose_into']}"], "ka * A_depot", rxn_id="absorption")
    stoich = {}                                   # conversion reaction -> product stoichiometry
    for t in net["transfers"]:
        k = f"k_{t['src']}_{t['dst']}"
        m.addParameter(k, float(t["k"]))
        rid = f"{t['src']}_to_{t['dst']}"
        m.addReaction([f"A_{t['src']}"], [f"A_{t['dst']}"], f"{k} * A_{t['src']}", rxn_id=rid)
        if abs(t["ratio"] - 1.0) >= 1e-12:
            stoich[rid] = float(t["ratio"])
    for e in net["eliminations"]:
        k = f"kel_{e['src']}"
        m.addParameter(k, float(e["k"]))
        m.addReaction([f"A_{e['src']}"], [], f"{k} * A_{e['src']}", rxn_id=f"elim_{e['src']}")
    for o, cid in net["outputs"].items():
        m.addParameter(o, 0.0)
        m.addAssignmentRule(o, f"A_{cid} / V_{cid}")

    import libsbml
    doc = libsbml.readSBMLFromString(m.toSBML())
    model = doc.getModel()
    model.getParameter("rate_in").setConstant(False)              # the events assign it
    for rid, ratio in stoich.items():
        model.getReaction(rid).getProduct(0).setStoichiometry(ratio)
    xml = libsbml.writeSBMLToString(doc)
    try:
        doc = libsbml.readSBMLFromString(xml)
        model = doc.getModel()
        if model is not None:
            model.setId(name)
            labels = ", ".join(f"{o} = {net['labels'][o]}" for o in net["outputs"])
            note = (f"{notes} Family: {family(net)}. Outputs: {labels}. Units: time hours, "
                    f"volume L, amount mg; concentrations in mg/L.").strip()
            model.setNotes(libsbml.XMLNode.convertStringToXMLNode(
                f"<body xmlns='http://www.w3.org/1999/xhtml'><p>{note}</p></body>"))
            xml = libsbml.writeSBMLToString(doc)
    except Exception:
        pass
    return xml


# ── named family wrappers (thin; the generic builder does the work) ───────────

def _fixed(ncmt: int, route: str, **overrides) -> dict:
    p = {"ncmt": ncmt, "route": route, "Vc": 10.0, "CL": 5.0, "Vp": [], "Q": [],
         "ka": 0.5, "F": 1.0, "Tlag": 0.0, "dose": 100.0}
    p.update(overrides)
    return p


def one_compartment_iv(**kw):    return build_pk_sbml(_fixed(1, "iv_bolus", **kw))
def one_compartment_oral(**kw):  return build_pk_sbml(_fixed(1, "oral", **kw))
def two_compartment_iv(**kw):    return build_pk_sbml(_fixed(2, "iv_bolus", **kw))
def two_compartment_oral(**kw):  return build_pk_sbml(_fixed(2, "oral", **kw))


_RUNNER_PY = '''\
#!/usr/bin/env python3
"""Simulate {name}.sbml (0..{tstop} h) with Tellurium/libRoadRunner and write results.

Headless-friendly: writes {name}.csv, {name}.json and {name}.png next to this script
(no interactive window). Requires `tellurium` (bundles libRoadRunner + matplotlib).
"""
import json
import os

import matplotlib
matplotlib.use("Agg")                 # non-interactive backend: render straight to PNG
import matplotlib.pyplot as plt
import tellurium as te

BASE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "{name}")

r = te.loadSBMLModel(BASE + ".sbml")
# absolute tolerance a 1e-10 share of the dose (as the MATLAB scripts): CVODE's fixed 1e-12
# stalled at the Tlag switch for a gram dose (CV_TOO_MUCH_WORK, Triheptanoin Lee_2022)
dose = float(sum(r.model.getFloatingSpeciesInitAmounts()))    # 0 when dosed by an infusion
r.integrator.relative_tolerance = 1e-8
r.integrator.absolute_tolerance = 1e-10 * dose if dose > 0 else 1e-12
res = r.simulate(0, {tstop}, {npts}, ["time", "Cc"])   # Cc = central concentration [mg/L]
t = [float(x) for x in res[:, 0]]
Cc = [float(x) for x in res[:, 1]]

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
"""Simulate {name}.sbml (0..{tstop} h) — {what} — with Tellurium/
libRoadRunner; writes {name}.csv, {name}.json and {name}.png next to this script."""
import json
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import tellurium as te

BASE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "{name}")
OUT = {outs!r}                        # output -> molecule
r = te.loadSBMLModel(BASE + ".sbml")
dose = float(sum(r.model.getFloatingSpeciesInitAmounts()))    # 0 when dosed by an infusion
r.integrator.relative_tolerance = 1e-8
# a fixed 1e-12 stalled CVODE for gram doses: a 1e-10 share of the dose (see the PK runner)
r.integrator.absolute_tolerance = 1e-10 * dose if dose > 0 else 1e-12
res = r.simulate(0, {tstop}, 2001, ["time"] + list(OUT))
t = [float(x) for x in res[:, 0]]
cols = {{o: [float(x) for x in res[:, i + 1]] for i, o in enumerate(OUT)}}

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


# ── per-drug driver ───────────────────────────────────────────────────────────

def export_drug(drug: str, *, out_root: Path | None = None, tstop: float = 24.0,
                runner: bool = True, weight: float = 70.0,
                records: dict | None = None) -> dict:
    """Emit an .sbml file per reconciled PK record of *drug*. Returns a summary.

    *records* is {uid: interpret_record} from engineer_agent.check_pk_params(). Pass it when
    the caller already has it — engineer_agent_create does — so the two YAML files are read and
    logged ONCE per run instead of once per emitter; omit it and this reads them itself, which
    keeps the standalone CLI working.
    """
    try:
        import simplesbml  # noqa: F401
    except ImportError:
        print("[sbml] simplesbml not installed (pip install simplesbml) — skipping.")
        return {"records": 0, "written": 0, "skipped": 0}

    drug_dir = paths.find_drug_dir(slugify(drug))
    base = out_root if out_root else drug_dir / "models" / "sbml"
    records = check_pk_params(drug) if records is None else records
    stats = {"records": 0, "written": 0, "skipped": 0}
    if not records:
        print(f"[sbml] no PK records for {drug!r} (run pk.agent / scholar_agent first).")
        return stats

    base.mkdir(parents=True, exist_ok=True)
    for uid in sorted(records):
        rec = records[uid]
        stats["records"] += 1
        stem, _, population = uid.partition("::")     # uid = "{stem}::{population}"
        population = population or "unspecified"
        net = model_network(rec, drug, stem, population)
        if net is not None:                           # parent + metabolites (PK_3M_*)
            name = _model_name(drug, stem, population)
            try:
                xml = build_network_sbml(net, name=name, notes=f"{drug}; source {stem}; {population}.")
            except Exception as e:
                print(f"[sbml] skip {uid} — build failed: {e}")
                stats["skipped"] += 1
                continue
            (base / f"{name}.sbml").write_text(xml, encoding="utf-8")
            rec_tstop = round(max(tstop, simulation_horizon(rec)[0] / 3600.0), 3)
            if runner:
                (base / f"run_{name}.py").write_text(_RUNNER_NETWORK_PY.format(**runner_words(net),
                    name=name, tstop=rec_tstop, outs=net["labels"]), encoding="utf-8")
            stats["written"] += 1
            print(f"[sbml] {name}  ({net['template']}, {len(net['outputs'])} molecules)")
            continue
        p = pk_params_canonical(rec, drug=drug, stem=stem, population=population, weight=weight)
        if p is None:
            print(f"[sbml] skip {uid} — no usable Vc/CL, or the engineer refused the model")
            stats["skipped"] += 1
            continue
        name = _model_name(drug, stem, population)
        try:
            xml = build_pk_sbml(p, name=name, notes=f"{drug}; source {stem}; {population}.")
        except Exception as e:
            print(f"[sbml] skip {uid} — build failed: {e}")
            stats["skipped"] += 1
            continue
        (base / f"{name}.sbml").write_text(xml, encoding="utf-8")
        # tstop is the FLOOR, not the horizon: a record whose own model needs weeks (a
        # weekly GLP-1 analogue, a monoclonal antibody) gets its own, from
        # engineer_agent.simulation_horizon. A caller asking for longer still wins.
        rec_tstop = round(max(tstop, simulation_horizon(rec)[0] / 3600.0), 3)
        if runner:
            (base / f"run_{name}.py").write_text(
                _RUNNER_PY.format(name=name, tstop=rec_tstop, npts=output_points(p, rec_tstop)), encoding="utf-8")
        stats["written"] += 1
        print(f"[sbml] {name}  ({_model_family(p)})")

    print(f"[sbml] {drug}: {stats['written']} model(s) → {base}")
    return stats


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("drug", help="drug generic name (resolved under knowledgebase/drugs/)")
    ap.add_argument("--out", help="output root (default: the drug's models/sbml/ dir)")
    ap.add_argument("--stop-time", type=float, default=24.0, help="runner simulation stop time [h]")
    ap.add_argument("--no-runner", action="store_true", help="don't emit the Tellurium run_*.py scripts")
    ap.add_argument("--weight", type=float, default=70.0, help="body weight for per-kg params [kg]")
    args = ap.parse_args()
    export_drug(args.drug, out_root=Path(args.out) if args.out else None,
                tstop=args.stop_time, runner=not args.no_runner, weight=args.weight)


if __name__ == "__main__":
    main()
