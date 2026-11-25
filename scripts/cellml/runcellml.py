#!/usr/bin/env python3
"""
runcellml.py — simulate a CellML model headlessly and write a table and a chart.

    runcellml <model.cellml> [--stop 24] [--points 500] [--var Cc] [--out DIR]

CellML, unlike SBML, has no widely installed headless simulator: OpenCOR is a ~200 MB
desktop application, and libCellML itself deliberately does NOT solve anything — it
parses, validates, analyses and GENERATES CODE. So this driver does the last step:

    parse -> validate -> analyse -> generate Python -> integrate with SciPy -> CSV/PNG/JSON

The generated module always exposes the same interface (create_states_array,
initialise_variables, compute_computed_constants, compute_rates, compute_variables,
plus STATE_INFO / VARIABLE_INFO), so this driver is model-agnostic: it works on any
valid CellML 2.0 model, not only the PK ones this repo emits.

Install:  pip install libcellml       (scipy + matplotlib are already dependencies here)
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")                      # headless: render straight to PNG
import matplotlib.pyplot as plt
import numpy as np


def generate_python(path: Path) -> tuple[str, list, list]:
    """CellML file → (generated python source, STATE_INFO, VARIABLE_INFO)."""
    try:
        import libcellml as lc
    except ImportError:
        sys.exit("runcellml: libcellml is not installed — pip install libcellml")

    model = lc.Parser().parseModel(path.read_text(encoding="utf-8"))
    validator = lc.Validator()
    validator.validateModel(model)
    if validator.errorCount():
        for i in range(validator.errorCount()):
            print(f"  validation: {validator.error(i).description()}", file=sys.stderr)
        sys.exit(f"runcellml: {path.name} is not a valid CellML model")

    analyser = lc.Analyser()
    analyser.analyseModel(model)
    if analyser.errorCount():
        for i in range(analyser.errorCount()):
            print(f"  analysis: {analyser.error(i).description()}", file=sys.stderr)
        sys.exit(f"runcellml: {path.name} cannot be solved as an ODE system")

    generator = lc.Generator()
    profile = lc.GeneratorProfile(lc.GeneratorProfile.Profile.PYTHON)
    generator.setProfile(profile)
    generator.setModel(analyser.model())
    return generator.implementationCode(), None, None


def simulate(src: str, stop: float, points: int) -> tuple:
    """Run the generated module over [0, stop]. Returns (t, states, variables, info)."""
    ns: dict = {}
    exec(compile(src, "<cellml-generated>", "exec"), ns)     # trusted: we just generated it

    states, rates = ns["create_states_array"](), ns["create_states_array"]()
    variables = ns["create_variables_array"]()
    ns["initialise_variables"](states, rates, variables)
    ns["compute_computed_constants"](variables)

    def rhs(t, y):
        r = ns["create_states_array"]()
        ns["compute_rates"](t, list(y), r, variables)
        return list(r)

    from scipy.integrate import solve_ivp
    t_eval = np.linspace(0.0, stop, points)
    sol = solve_ivp(rhs, (0.0, stop), list(states), t_eval=t_eval,
                    method="LSODA", rtol=1e-8, atol=1e-10)
    if not sol.success:
        sys.exit(f"runcellml: integration failed — {sol.message}")

    # algebraic variables are not integrated; recompute them along the trajectory
    var_trace = []
    for k, t in enumerate(sol.t):
        v = list(variables)
        ns["compute_variables"](t, list(sol.y[:, k]), ns["create_states_array"](), v)
        var_trace.append(v)
    info = {"states": ns.get("STATE_INFO", []), "variables": ns.get("VARIABLE_INFO", [])}
    return sol.t, sol.y, np.array(var_trace), info


def _name(entry) -> str:
    return entry.get("name", "?") if isinstance(entry, dict) else str(entry)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("model", type=Path, help="a .cellml file")
    ap.add_argument("--stop", type=float, default=24.0, help="stop time (model time units)")
    ap.add_argument("--points", type=int, default=500)
    ap.add_argument("--var", action="append",
                    help="variable to chart (repeatable); default: every state plus any "
                         "algebraic variable whose name starts with C")
    ap.add_argument("--out", type=Path, help="output directory (default: next to the model)")
    a = ap.parse_args()

    if not a.model.is_file():
        sys.exit(f"runcellml: no such file: {a.model}")
    out = a.out or a.model.parent
    out.mkdir(parents=True, exist_ok=True)
    stem = a.model.stem

    src, _, _ = generate_python(a.model)
    (out / f"{stem}_generated.py").write_text(src, encoding="utf-8")
    t, y, vt, info = simulate(src, a.stop, a.points)

    state_names = [_name(s) for s in info["states"]]
    var_names = [_name(v) for v in info["variables"]]
    series: dict = {n: y[i] for i, n in enumerate(state_names)}
    for i, n in enumerate(var_names):
        if vt.size and not np.allclose(vt[:, i], vt[0, i]):     # skip constants
            series[n] = vt[:, i]

    wanted = a.var or ([n for n in series if n.upper().startswith("C")] or list(series))
    wanted = [w for w in wanted if w in series] or list(series)

    csv = out / f"{stem}.csv"
    cols = ["time"] + wanted
    with csv.open("w", encoding="utf-8") as fh:
        fh.write(",".join(cols) + "\n")
        for k in range(len(t)):
            fh.write(",".join([f"{t[k]:.6g}"] + [f"{series[w][k]:.6g}" for w in wanted]) + "\n")

    plt.figure(figsize=(8, 4.5))
    for w in wanted:
        plt.plot(t, series[w], label=w)
    plt.xlabel("time"); plt.ylabel("value"); plt.title(stem)
    plt.grid(alpha=.3); plt.legend(); plt.tight_layout()
    png = out / f"{stem}.png"
    plt.savefig(png, dpi=140); plt.close()

    summary = {"model": str(a.model), "stop": a.stop, "points": a.points,
               "states": state_names, "charted": wanted,
               "peak": {w: float(np.max(series[w])) for w in wanted},
               "final": {w: float(series[w][-1]) for w in wanted}}
    (out / f"{stem}.json").write_text(json.dumps(summary, indent=1) + "\n", encoding="utf-8")

    print(f"[runcellml] {stem}: {len(t)} points over 0..{a.stop:g}")
    for w in wanted:
        print(f"    {w:<16} peak={np.max(series[w]):.6g}  final={series[w][-1]:.6g}")
    print(f"[runcellml] wrote {csv.name}, {png.name}, {stem}.json to {out}")


if __name__ == "__main__":
    main()
