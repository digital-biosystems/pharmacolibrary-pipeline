#!/usr/bin/env python3
"""
export/format_consistency.py — do all the formats a model ships in simulate the same model?

For every emitted model (a KB payload models/fmu_params/{model}_params.json, and every
models/modelica[/pd]/{model}.mo with no payload — see MODELS WITHOUT A PAYLOAD), run:

  omc       the authored Modelica model, models/modelica[/pd]/{model}.mo, with OpenModelica
            (Docker image or omc on PATH). THE CANONICAL RUN: every other format is compared
            with it.
  fmpy      the shared template FMU ({template}.fmu) with the record's parameters, in FMPy —
            the same model a reader downloads from the record page.
  wasm      the template's WebAssembly build the docs site's Simulation tab runs
            (scripts/docs/check-wasm-fmu.mjs --dump), on the same time grid as fmpy.
  sbml      models/sbml/run_{model}.py as shipped (libRoadRunner; tellurium when installed,
            else a two-line shim that gives tellurium.loadSBMLModel from roadrunner).
  cellml    models/cellml/run_{model}.py as shipped (libcellml + SciPy).
  matlab    models/matlab/ode/run_{model}.m as shipped, in GNU Octave (Docker image or octave
            on PATH). The SimBiology variant needs MATLAB's SimBiology and is not run.

DOSING (--dose bolus, the default). The single-molecule PK exports (SBML, CellML, MATLAB of
PK_1C/2C/3C[_enteral]) give the dose as a bolus at t = 0 (into central, or into the depot of
an enteral model); the templates give it as a 600 s pulse from adminTime = 60 s. For the
comparison only, those models are dosed like the exports — the .mo files are not changed:
  omc     simflags -override=adminTime=0,adminDuration=--bolus-duration (1 s)
  FMI     (fmpy, wasm) adminDuration = --bolus-duration set as a parameter; the FMU
          step follows it (adminDuration/50 = 0.02 s inside the pulse, then dbs-fmusim's
          adaptive grid growing ×1.1 to stop/8000 — check-wasm-fmu.mjs --grid). adminTime stays
          60 s: a co-simulation pulse starting at t = 0 is held one step too long (+2 %). The run
          is adminTime longer and its time axis shifted back by adminTime — exact, the models
          are linear and time-invariant.
PK_3M_* and TK_Retention_* exports reproduce adminTime and the pulse, so they keep both.
--dose native compares every model as authored.

MODELS WITHOUT A PAYLOAD. A model that extends no shared template gets no payload (fmu.py
write_param_payload): the PD sweeps on PartialExposureResponseSweep (indirect response I–III,
log-linear) and PK_General_Linear (nComp is structural). Their SBML/CellML/MATLAB exports are
still checked against the .mo: the run settings a payload gives come from the .mo instead —
stop_time from annotation(experiment(StopTime)), the observable from the class (response;
C_central), a sweep's exposure_per_s from its modifier. fmpy runs the model's own
models/fmu/{model}.fmu when there is one, else it is "missing"; wasm is "missing" (the site
builds templates only). --mo-only selects these models alone.

The shipped scripts write next to themselves, so each runs in a copy under --work; the KB is
never written. Each format's curve is converted to SI on the same axes as the Modelica model
(mg/L → kg/m3, the library's MassConcentration; hours → seconds; a toxin's per-pool burdens in
mg → retainedFraction; a PD sweep's exposure → its time axis) and compared, per observable:

  Cmax   peak value of the curve (a PD sweep: the maximum response)
  AUC    trapezoidal area under the curve over the time both runs cover

A model × format passes when both differ from the canonical run by at most --tol (2 %). A
peak after the end of a format's run is not compared (note "horizon"); AUC still is.

Outputs (--out, default --work):
  report.md     per format and per template: compared, pass, fail, % pass
  summary.tsv   one row per model × format × observable: Cmax and AUC, canonical and
                format value, difference %, PASS / FAIL, or why it was not compared
  series/       (in --work) every run's curve, reused on a re-run unless --force
  verdicts.json (in --work) per model × format: PASS / FAIL and the failing differences, merged
                over runs — the docs build reads it for the Models tab's consistency column

    python -m pharmacolib.export.format_consistency --drug tolvaptan
    python -m pharmacolib.export.format_consistency --template PK_1C_enteral --limit 50 --jobs 8
    python -m pharmacolib.export.format_consistency --formats omc,fmpy,wasm      # all models
    python -m pharmacolib.export.format_consistency --report-only               # re-tabulate

Needs: pip install fmpy libroadrunner libcellml scipy numpy; node (wasm, with the docs site's
assets/fmu/ next to this repo or at PHARMACOLIB_DOCS_DIR); Docker images for OpenModelica
(--omc-docker) and GNU Octave (--octave-docker), or omc / octave on PATH with "none". A format
whose tool is missing is reported as skipped, not as a failure.
"""
from __future__ import annotations

import argparse
import csv
import importlib.util
import json
import math
import os
import re
import shutil
import subprocess
import sys
import tempfile
import time
import zipfile
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor, ProcessPoolExecutor, as_completed
from pathlib import Path

import numpy as np

_trapz = getattr(np, "trapezoid", None) or np.trapz

from pharmacolib import paths

REPO = paths.REPO_ROOT
FORMATS = ("omc", "fmpy", "wasm", "sbml", "cellml", "matlab")
DEFAULT_OMC_IMAGE = "openmodelica/openmodelica:v1.26.3-gui"
DEFAULT_OCTAVE_IMAGE = "gnuoctave/octave:9.4.0"
TOL = 0.02


# ── targets ─────────────────────────────────────────────────────────────────────────────────

def entity_dirs(drugs: list[str] | None, toxins: bool, sources: list[str] | None = None) -> list[Path]:
    """The union of --drug names and --source selectors (a dg-*/tg-* run group, a panel such as
    dbs, or 'toxins'; paths.resolve_source_dirs); with neither, every drug (+ every toxin with
    --toxins)."""
    if sources or drugs:
        out = []
        for src in sources or []:
            out.extend(d for d in paths.resolve_source_dirs(src) if d is not None and d.is_dir())
        for drug in drugs or []:
            for root in [*paths.drug_roots(), paths.TOXINS]:
                for slug in (drug, f"drug_{drug}", f"toxin_{drug}"):
                    if (root / slug).is_dir():
                        out.append(root / slug)
        return sorted(set(out), key=lambda d: d.name)
    return list(paths.iter_drug_dirs()) + (list(paths.iter_toxin_dirs()) if toxins else [])


def find_mo(d: Path, mid: str) -> Path | None:
    for f in (d / "models" / "modelica" / f"{mid}.mo", d / "models" / "modelica" / "pd" / f"{mid}.mo"):
        if f.is_file():
            return f
    return None


_MODEL_ID_RE = re.compile(r"[A-Za-z_][A-Za-z0-9_]*")


_EXTENDS_RE = re.compile(r"^\s*extends\s+([\w.]+)", re.M)
_STOP_RE = re.compile(r"experiment\s*\([^)]*?StopTime\s*=\s*([-+0-9.eE]+)")
_PER_S_RE = re.compile(r"\bexposure_per_s\s*=\s*([-+0-9.eE]+)")

# Classes a payload-less .mo can be checked through: {extends class (last name): (template
# label, observables)}. The label is what the report groups by; a PD_ label makes kind() "pd".
MO_CLASSES = {
    "PartialExposureResponseSweep": ("PD_PartialExposureResponseSweep", ["response"]),
    "PK_General_Linear": ("PK_General_Linear", ["C_central"]),
}


def mo_settings(mo: Path) -> dict | None:
    """The payload fields the checker reads (template, observables, stop_time, a sweep's
    exposure_per_s), read from a .mo that has no payload; None for a class it cannot check."""
    try:
        src = mo.read_text(encoding="utf-8", errors="replace")
    except OSError:
        return None
    m = _EXTENDS_RE.search(src)
    cls = MO_CLASSES.get(m.group(1).rsplit(".", 1)[-1]) if m else None
    if not cls:
        return None
    p = {"model_id": mo.stem, "template": cls[0], "observables": list(cls[1]), "parameters": {},
         "source": "mo"}
    st = _STOP_RE.search(src)
    if st:
        p["stop_time"] = float(st.group(1))
    if cls[0].startswith("PD_"):
        ps = _PER_S_RE.search(src)
        if not ps:
            return None
        p["parameters"]["exposure_per_s"] = float(ps.group(1))
    return p


def targets(args) -> list[dict]:
    out = []
    mo_only = getattr(args, "mo_only", False)
    for d in entity_dirs(args.drug, args.toxins, args.source):
        with_payload = set()
        for pj in sorted((d / "models" / "fmu_params").glob("*_params.json")):
            try:
                p = json.loads(pj.read_text(encoding="utf-8"))
            except (OSError, ValueError):
                continue
            mid = p.get("model_id") or pj.name[:-len("_params.json")]
            with_payload.add(mid)
            if mo_only:
                continue
            if not _MODEL_ID_RE.fullmatch(mid):
                # an ownCloud "(conflicted copy …)" file: not a Modelica name, and its loadFile
                # parse error ("Missing token: EQUALS") failed every model in its OMC batch
                print(f"[targets] skipped {d.name}/{pj.name}: not a model identifier")
                continue
            if args.template and p.get("template") not in args.template:
                continue
            if args.model and not any(re.search(m, mid) for m in args.model):
                continue
            out.append({"entity": d.name, "dir": str(d), "model": mid, "template": p.get("template"),
                        "payload": str(pj), "params": p, "mo": str(find_mo(d, mid) or ""),
                        "bolus": args.bolus_duration if args.dose == "bolus" and dose_at_zero(p.get("template")) else None})
            out[-1]["dosing"] = f"bolus{out[-1]['bolus']:g}" if out[-1]["bolus"] else "native"
        mdir = d / "models" / "modelica"
        for mo in sorted([*mdir.glob("*.mo"), *(mdir / "pd").glob("*.mo")]):
            mid = mo.stem
            if mid in with_payload or not _MODEL_ID_RE.fullmatch(mid):
                continue
            p = mo_settings(mo)
            if p is None:
                continue
            if args.template and p["template"] not in args.template:
                continue
            if args.model and not any(re.search(m, mid) for m in args.model):
                continue
            own = d / "models" / "fmu" / f"{mid}.fmu"
            out.append({"entity": d.name, "dir": str(d), "model": mid, "template": p["template"],
                        "payload": "", "params": p, "mo": str(mo), "fmu": str(own) if own.is_file() else "",
                        "bolus": args.bolus_duration if args.dose == "bolus" and dose_at_zero(p["template"]) else None})
            out[-1]["dosing"] = f"bolus{out[-1]['bolus']:g}" if out[-1]["bolus"] else "native"
    if args.limit:
        out = out[:args.limit]
    return out


# Templates whose SBML/CellML/MATLAB exports give the dose at t = 0 (one molecule, bolus into
# central or depot). PK_3M_* and TK_Retention_* exports reproduce adminTime + the pulse.
# PK_General_Linear (no payload, own FMU) exports its dose as an initial amount too.
DOSE_AT_ZERO = ("PK_1C", "PK_1C_enteral", "PK_2C", "PK_2C_enteral", "PK_3C", "PK_3C_enteral",
                "PK_General_Linear")


# The runs --dose changes; the shipped scripts (sbml, cellml, matlab) run as exported.
DOSE_SHIFTED_FORMATS = ("omc", "fmpy", "wasm")


def dose_at_zero(template: str | None) -> bool:
    return template in DOSE_AT_ZERO


def admin_time(t: dict, defaults: dict | None = None) -> float:
    """The native first-dose time of a record: its payload, else the template default (60 s)."""
    p = t["params"].get("parameters") or {}
    v = p.get("adminTime", (defaults or {}).get("adminTime", 60.0))
    return float(v if v is not None else 60.0)


def shift_back(tt, ser: dict, a0: float) -> tuple[np.ndarray, dict]:
    """A run dosed at a0, re-timed as if dosed at 0: t − a0, the points before 0 dropped."""
    tt = np.asarray(tt, float) - a0
    keep = tt >= -1e-9
    tt = np.where(np.abs(tt) < 1e-9, 0.0, tt)[keep]
    return tt, {o: np.asarray(v, float)[keep] for o, v in ser.items()}


def kind(template: str | None) -> str:
    t = template or ""
    return "pd" if t.startswith("PD_") else "tk" if t.startswith("TK_") else "pk"


# ── series store ────────────────────────────────────────────────────────────────────────────

def series_path(work: Path, t: dict, fmt: str) -> Path:
    return work / "series" / t["entity"] / t["model"] / f"{fmt}.json"


def save_series(work: Path, t: dict, fmt: str, time=None, series=None, error=None, note=None):
    f = series_path(work, t, fmt)
    f.parent.mkdir(parents=True, exist_ok=True)
    rec = {"format": fmt, "model": t["model"], "error": error, "note": note,
           "dosing": t.get("dosing", "native"),
           "time": [float(x) for x in time] if time is not None else None,
           "series": {k: [float(x) for x in v] for k, v in (series or {}).items()} or None}
    f.write_text(json.dumps(rec), encoding="utf-8")


def load_series(work: Path, t: dict, fmt: str) -> dict | None:
    """The stored run, or None when there is none or it was made with another dose start."""
    f = series_path(work, t, fmt)
    try:
        rec = json.loads(f.read_text(encoding="utf-8")) if f.is_file() else None
    except (OSError, ValueError):
        return None
    if rec is not None and fmt in DOSE_SHIFTED_FORMATS \
            and rec.get("dosing", "native") != t.get("dosing", "native"):
        return None
    return rec


def pending(work: Path, ts: list[dict], fmt: str, force: bool) -> list[dict]:
    """The targets with no stored *fmt* run. A model with no payload always redoes fmpy and wasm
    (a file check, or its own FMU): a curve stored while it had a payload ran a template that
    no longer stands for it."""
    return [t for t in ts if force or load_series(work, t, fmt) is None
            or (fmt in ("fmpy", "wasm") and not t.get("payload"))]


# ── unit conversion of the shipped scripts' outputs ─────────────────────────────────────────

def _first_obs(p: dict) -> str:
    return (p.get("observables") or ["central.C"])[0]


def to_si(t: dict, raw: dict) -> tuple[np.ndarray, dict, str | None]:
    """A format's JSON (time_h / time_s / exposure_si + *_mg_per_L / *_mg / response) →
    (time [s], {payload observable: SI values (kg/m3, or the response / fraction as is)}, note)."""
    p = t["params"]
    k = kind(t["template"])
    obs = p.get("observables") or []
    if k == "pd":
        x = raw.get("exposure_si") or raw.get("exposure")
        per_s = (p.get("parameters") or {}).get("exposure_per_s") or (p.get("x_axis") or {}).get("per_s")
        if x is None or not per_s:
            raise ValueError("no exposure axis in the output")
        y = raw.get("response")
        if y is None:
            raise ValueError("no response in the output")
        return np.asarray(x, float) / float(per_s), {obs[0] if obs else "response": np.asarray(y, float)}, None
    if "time_h" in raw:
        tt = np.asarray(raw["time_h"], float) * 3600.0
    elif "time_s" in raw:
        tt = np.asarray(raw["time_s"], float)
    else:
        raise ValueError("no time axis in the output")
    if k == "tk":
        pools = [np.asarray(v, float) for key, v in raw.items() if key.endswith("_mg") and isinstance(v, list)]
        if not pools:
            raise ValueError("no *_mg burden in the output")
        dose_mg = float((p.get("parameters") or {}).get("adminMass", 0)) * 1e6
        if not dose_mg:
            raise ValueError("payload has no adminMass")
        return tt, {obs[0] if obs else "retainedFraction": sum(pools) / dose_mg}, None
    out = {}
    for key, v in raw.items():
        if not key.endswith("_mg_per_L") or not isinstance(v, list):
            continue
        name = key[:-len("_mg_per_L")]
        o = _first_obs(p) if name in ("Cc", "C_central", "central") else name
        if o not in obs:
            continue
        # The library's C is a MassConcentration (kg/m3); mg/L = g/m3 = 1e-3 kg/m3. The payload's
        # molar_masses are for a molar display only — dividing by them was a factor 1/MM off.
        out[o] = np.asarray(v, float) / 1000.0
    if not out:
        raise ValueError("no *_mg_per_L series matching the payload's observables")
    return tt, out, None


# ── omc (canonical) ─────────────────────────────────────────────────────────────────────────

def _omc_filter(obs: list[str]) -> str:
    return "time|" + "|".join(re.escape(o) for o in obs)


def _intervals(stop: float) -> int:
    return int(min(20000, max(500, stop / 5.0)))


def run_omc_batch(batch: list[dict], work: Path, lib_pkg: Path, image: str | None, timeout: int) -> None:
    from pharmacolib.export import fmu as fmux
    from pharmacolib.export.pharmacolibrary_check import run_omc
    bdir = Path(tempfile.mkdtemp(prefix="omc_", dir=work / "tmp"))
    lines = ['loadModel(Modelica,{"4.0.0"});getErrorString();\n',
             f'loadFile("{lib_pkg}");print("LOAD " + getErrorString() + "\\n");\n']
    extra = sorted({str(fmux.TEMPLATE_SOURCES[t["template"]]) for t in batch if t["template"] in fmux.TEMPLATE_SOURCES})
    for i, t in enumerate(batch):
        mdir = bdir / f"m{i}"
        mdir.mkdir()
        shutil.copy2(t["mo"], mdir / Path(t["mo"]).name)
        stop = float(t["params"].get("stop_time") or 86400)
        obs = t["params"].get("observables") or ["central.C"]
        # The SimulationResult record is printed, not read: omc's scripting cannot take a field
        # of a variable (res.resultFile is "not found in scope"). The result file's presence is
        # the verdict; the printed record and getErrorString() are the error text.
        lines.append(
            f'print("\\n## {i}\\n");cd("{mdir}");loadFile("{mdir / Path(t["mo"]).name}");getErrorString();\n'
            f'simulate({t["model"]}, startTime=0, stopTime={stop!r}, '
            f'numberOfIntervals={_intervals(stop)}, tolerance=1e-8, outputFormat="csv", '
            + (f'simflags="-override=adminTime=0,adminDuration={t["bolus"]:g}", ' if t.get("bolus") else "")
            + f'variableFilter="{_omc_filter(obs)}");\n'
            f'print(getErrorString() + "\\n##END\\n");\n'
            f'deleteClass({t["model"]});\n')
    script = bdir / "run.mos"
    script.write_text("".join(lines), encoding="utf-8")
    mounts_lib = lib_pkg.parent.parent
    # TEMPLATE_SOURCES files live in this repo: copy them in so the container sees them.
    for src in extra:
        dst = bdir / Path(src).name
        shutil.copy2(src, dst)
        script.write_text(script.read_text().replace(
            f'loadFile("{lib_pkg}");print("LOAD " + getErrorString() + "\\n");\n',
            f'loadFile("{lib_pkg}");loadFile("{dst}");print("LOAD " + getErrorString() + "\\n");\n', 1))
    out = run_omc(script, bdir, mounts_lib, image, timeout)
    (bdir / "omc.out").write_text(out, encoding="utf-8")
    blocks = {m.group(1): m.group(2) for m in re.finditer(r"\n## (\d+)\n(.*?)\n##END", out, re.S)}
    for i, t in enumerate(batch):
        body = blocks.get(str(i))
        res = bdir / f"m{i}" / f"{t['model']}_res.csv"
        if not res.is_file():
            errs = re.findall(r"Error: ([^\n]*)", body or out) or re.findall(r'messages = "([^"]*)', body or "")
            save_series(work, t, "omc", error=(errs[0] if errs else "omc produced no result")[:300])
            continue
        try:
            tt, ser = read_csv(res, t["params"].get("observables") or ["central.C"])
            save_series(work, t, "omc", tt, ser)
        except Exception as e:          # noqa: BLE001 — recorded as this model's error
            save_series(work, t, "omc", error=f"result unreadable: {e}")
    shutil.rmtree(bdir, ignore_errors=True)


def read_csv(f: Path, obs: list[str]) -> tuple[np.ndarray, dict]:
    with f.open(encoding="utf-8", newline="") as fh:
        r = csv.reader(fh)
        head = [h.strip().strip('"') for h in next(r)]
        rows = [list(map(float, row)) for row in r if row]
    a = np.atleast_2d(np.asarray(rows, float))        # one row when omc stopped at t = 0
    if a.shape[0] < 2:
        raise ValueError(f"{a.shape[0]} row(s) — the run ended at t = {a[0, 0] if a.size else 0:g}")
    ser = {o: a[:, head.index(o)] for o in obs if o in head}
    if not ser:
        raise ValueError(f"none of {obs} in {head}")
    return a[:, head.index("time")], ser


# ── FMI (fmpy) — the same grid rules as dbs-fmusim / check-wasm-fmu.mjs ────────────────────

def pick_step(p: dict, defaults: dict) -> float:
    dur = p.get("adminDuration", 600)
    first = p.get("adminTime", defaults.get("adminTime", 60)) + p.get("Tlag", defaults.get("Tlag", 0))
    period = p.get("adminPeriod", defaults.get("adminPeriod", 0))
    count = p.get("adminCount", 1)
    on = lambda x, h: abs(x / h - round(x / h)) < 1e-6        # noqa: E731
    for n in range(50, 5001, 50):
        h = dur / n
        if h < 0.02:
            break
        if on(first, h) and (count == 1 or not period or on(period, h)):
            return min(30.0, h)
    return min(30.0, max(0.02, dur / 50))


def time_grid(p: dict, defaults: dict, stop: float, fine: float) -> list[float] | None:
    """dbs-fmusim's adaptive grid on a long horizon (check-wasm-fmu.mjs --grid), else None."""
    max_steps, grow = 8000, 1.1
    if stop / fine <= max_steps:
        return None
    pick = lambda k, d: p[k] if p.get(k) is not None else defaults.get(k, d)   # noqa: E731
    dur, first = pick("adminDuration", 600), pick("adminTime", 60) + pick("Tlag", 0)
    period, count = pick("adminPeriod", 0), max(1, round(pick("adminCount", 1)))
    coarse = max(fine, stop / max_steps)
    pulses = []
    for i in range(count if period > 0 else 1):
        a = first + i * period
        if a >= stop:
            break
        pulses.append((a, min(a + dur, stop)))
    out, state = [], {"t": 0.0, "h": coarse}

    def walk(to):
        while to - state["t"] > 1e-9 * max(1, to):
            state["h"] = min(coarse, state["h"])
            nx = to if to - state["t"] <= state["h"] * 1.5 else state["t"] + state["h"]
            out.append(nx)
            state["t"] = nx
            state["h"] *= grow
        state["t"] = to

    for a0, b in pulses:
        a = max(a0, state["t"])
        if b <= a:
            continue
        walk(a)
        k = max(1, round((b - a) / fine))
        for j in range(1, k + 1):
            out.append(b if j == k else a + j * (b - a) / k)
        state["t"], state["h"] = b, fine
    walk(stop)
    out[-1] = stop
    return out


SWEEP_POINTS = 500     # a PD sweep has no dose: 500 steps over the swept range, as the exports


def simulate_fmu(fmu_path: str, params: dict, obs: list[str], stop: float, name: str,
                 shift: bool = False, sweep: bool = False) -> tuple:
    """(time, {observable: values}, note). shift: run adminTime longer and re-time the curve as
    if the dose started at 0 (see DOSING in the module docstring)."""
    from fmpy import extract, read_model_description
    from fmpy.fmi2 import FMU2Slave
    md = read_model_description(fmu_path)
    vr = {v.name: v.valueReference for v in md.modelVariables}
    types = {v.name: v.type for v in md.modelVariables}
    defaults = {}
    for v in md.modelVariables:
        try:
            defaults[v.name] = float(v.start) if v.start is not None else None
        except (TypeError, ValueError):
            pass
    unknown = sorted(set(params) - set(vr))
    if unknown:
        raise ValueError(f"FMU has no parameter(s) {unknown}")
    eff = {**{k: v for k, v in defaults.items() if v is not None}, **params}
    a0 = float(eff.get("adminTime", 60.0)) if shift else 0.0
    stop = stop + a0
    if sweep:
        # no dose pulse to resolve; the dose rule's 12 s step gave a 0.98 s sweep two points
        step, grid = stop / SWEEP_POINTS, None
    else:
        # pickStep() in pk-sim.js reads the payload's adminDuration (600 s when it has none),
        # NOT the FMU's default: with eff, a PK_3M_9C IV payload (no adminDuration; the
        # template's default is the 1 s oral bolus) ran at 0.02 s where the browser runs 12 s.
        step = pick_step(params, defaults)
        grid = time_grid(eff, defaults, stop, step)
    tmp = extract(fmu_path)
    try:
        f = FMU2Slave(guid=md.guid, unzipDirectory=tmp, modelIdentifier=md.coSimulation.modelIdentifier,
                      instanceName=name)
        f.instantiate(loggingOn=False)
        # The tolerance MUST be passed, as dbs-fmi does (meta.tolerance): without it this OMC FMU
        # integrates the dose pulse's last communication step without the dose, so a 12 s step
        # gave every peak exactly 1/50 (−2.0 %) low; with the default experiment's 1e-9 it
        # matches the browser to 1e-6.
        de = md.defaultExperiment
        tol = float(de.tolerance) if de is not None and de.tolerance else 1e-9
        f.setupExperiment(tolerance=tol, startTime=0.0, stopTime=stop)
        by = {"Real": ([], []), "Integer": ([], []), "Boolean": ([], [])}
        for k, v in params.items():
            ty = types.get(k, "Real")
            refs, vals = by.get(ty, by["Real"])
            refs.append(vr[k])
            vals.append(bool(v) if ty == "Boolean" else int(round(v)) if ty == "Integer" else float(v))
        if by["Real"][0]:
            f.setReal(*by["Real"])
        if by["Integer"][0]:
            f.setInteger(*by["Integer"])
        if by["Boolean"][0]:
            f.setBoolean(*by["Boolean"])
        f.enterInitializationMode()
        f.exitInitializationMode()
        names = [o for o in obs if o in vr]
        refs = [vr[o] for o in names]
        ts, rows = [0.0], [list(f.getReal(refs))]
        t, n = 0.0, 0
        while t < stop - 1e-9:
            nxt = grid[n] if grid else min((n + 1) * step, stop)       # n*step, as the browser
            f.doStep(currentCommunicationPoint=t, communicationStepSize=nxt - t)
            n += 1
            t = nxt
            ts.append(t)
            rows.append(list(f.getReal(refs)))
        f.terminate()
        f.freeInstance()
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    a = np.asarray(rows, float)
    tt, ser = np.asarray(ts), {o: a[:, i] for i, o in enumerate(names)}
    if a0:
        tt, ser = shift_back(tt, ser, a0)
    return tt, ser, f"step {step:g} s" + (" adaptive" if grid else "") + (f"; shifted −{a0:g} s" if a0 else "")


def _quiet_stdout() -> None:
    """The FMU's CVODE prints LOG_SOLVER lines straight to fd 1, whatever loggingOn says; a
    worker process sends its results back through a pipe, so its stdout can go."""
    try:
        fd = os.open(os.devnull, os.O_WRONLY)
        os.dup2(fd, 1)
    except OSError:
        pass


def _fmpy_job(work: str, t: dict, fmu_path: str) -> str:
    w = Path(work)
    p = t["params"]
    stop = float(p.get("stop_time") or 86400)
    fmt = "fmpy"
    try:
        params = dict(p.get("parameters") or {})
        if t.get("bolus"):
            params["adminDuration"] = float(t["bolus"])     # pick_step/time_grid follow it
        tt, ser, note = simulate_fmu(fmu_path, params, p.get("observables") or ["central.C"], stop, t["model"],
                                     shift=bool(t.get("bolus")), sweep=kind(t["template"]) == "pd")
        save_series(w, t, fmt, tt, ser, note=note)
        return "ok"
    except Exception as e:          # noqa: BLE001
        save_series(w, t, fmt, error=f"{type(e).__name__}: {e}"[:300])
        return "error"


def template_fmu(template: str, dirs: list[Path]) -> Path | None:
    for d in dirs:
        f = d / f"{template}.fmu"
        if f.is_file():
            return f
    return None


# ── wasm ────────────────────────────────────────────────────────────────────────────────────

def _wasm_job(work: Path, t: dict, site: Path, timeout: int) -> str:
    p = t["params"]
    if not t["payload"]:        # the site builds WebAssembly for templates only
        save_series(work, t, "wasm", error="not exported", note="missing")
        return "missing"
    if not (site / "assets" / "fmu" / f"{t['template']}.js").is_file():
        save_series(work, t, "wasm", error=f"no WebAssembly build {t['template']}.js in {site}/assets/fmu")
        return "error"
    out = series_path(work, t, "wasm").with_suffix(".raw.json")
    out.parent.mkdir(parents=True, exist_ok=True)
    stop = float(p.get("stop_time") or 86400)
    defaults = {}
    try:
        vrj = json.loads((site / "assets" / "fmu" / f"{t['template']}.vr.json").read_text(encoding="utf-8"))
        defaults = {k: v for k, v in (vrj.get("parameters") or {}).items() if isinstance(v, (int, float))}
    except (OSError, ValueError):
        pass
    eff = {**defaults, **(p.get("parameters") or {})}
    payload = t["payload"]
    a0 = 0.0
    if t.get("bolus"):
        # the near-bolus as a payload copy: check-wasm-fmu.mjs reads parameters from the file and
        # its pickStep() takes adminDuration/50 from them, as dbs-fmusim does
        eff["adminDuration"] = float(t["bolus"])
        q = {**p, "parameters": {**(p.get("parameters") or {}), "adminDuration": float(t["bolus"])}}
        payload = str(out.with_suffix(".payload.json"))
        Path(payload).write_text(json.dumps(q), encoding="utf-8")
        a0 = admin_time(t, defaults)
    stop += a0
    cmd = ["node", str(REPO / "scripts" / "docs" / "check-wasm-fmu.mjs"), payload,
           "--stop", repr(stop), "--dump", str(out)]
    if kind(t["template"]) == "pd":
        cmd += ["--step", repr(stop / SWEEP_POINTS)]
    elif time_grid(eff, defaults, stop, pick_step(eff, defaults)):
        cmd.append("--grid")
    env = {**os.environ, "PHARMACOLIB_DOCS_DIR": str(site)}
    try:
        r = subprocess.run(cmd, capture_output=True, text=True, timeout=timeout, env=env)
    except subprocess.TimeoutExpired:
        save_series(work, t, "wasm", error=f"timeout after {timeout} s")
        return "error"
    finally:
        if payload != t["payload"]:
            Path(payload).unlink(missing_ok=True)
    if not out.is_file():
        err = [ln for ln in (r.stderr + r.stdout).splitlines() if "LOG_SOLVER" not in ln]
        save_series(work, t, "wasm", error=(" ".join(err[-3:]) or f"exit {r.returncode}")[:300])
        return "error"
    d = json.loads(out.read_text(encoding="utf-8"))
    out.unlink()
    tt, ser = shift_back(d["time"], d["series"], a0) if a0 else (d["time"], d["series"])
    save_series(work, t, "wasm", tt, ser, note=f"step {d['step']:g} s" + (" adaptive" if d.get("grid") else "")
                + (f"; shifted −{a0:g} s" if a0 else ""))
    return "ok"


# ── sbml / cellml: the shipped Python run scripts ───────────────────────────────────────────

SHIM = '"""tellurium stand-in for the checker: loadSBMLModel is libRoadRunner\'s constructor."""\n' \
       'import roadrunner\n\n\ndef loadSBMLModel(path):\n    return roadrunner.RoadRunner(path)\n'


def _py_has(python: str, mod: str) -> bool:
    try:
        return subprocess.run([python, "-c", f"import {mod}"], capture_output=True, timeout=120).returncode == 0
    except (OSError, subprocess.TimeoutExpired):
        return False


def _script_job(work: Path, t: dict, fmt: str, python: str, shim: Path | None, timeout: int) -> str:
    d = Path(t["dir"]) / "models" / fmt
    ext = {"sbml": ".sbml", "cellml": ".cellml"}[fmt]
    run, model = d / f"run_{t['model']}.py", d / f"{t['model']}{ext}"
    if not run.is_file() or not model.is_file():
        save_series(work, t, fmt, error="not exported", note="missing")
        return "missing"
    wd = Path(tempfile.mkdtemp(prefix=f"{fmt}_", dir=work / "tmp"))
    try:
        shutil.copy2(run, wd / run.name)
        shutil.copy2(model, wd / model.name)
        env = {**os.environ, "MPLBACKEND": "Agg"}
        if shim:
            env["PYTHONPATH"] = str(shim) + os.pathsep + env.get("PYTHONPATH", "")
        try:
            r = subprocess.run([python, "-I" if not shim else "-s", str(wd / run.name)], cwd=wd,
                               capture_output=True, text=True, timeout=timeout, env=env)
        except subprocess.TimeoutExpired:
            save_series(work, t, fmt, error=f"timeout after {timeout} s")
            return "error"
        js = wd / f"{t['model']}.json"
        if not js.is_file():
            tail = [ln for ln in r.stderr.strip().splitlines() if ln.strip()][-1:] or [f"exit {r.returncode}"]
            save_series(work, t, fmt, error=tail[0][:300])
            return "error"
        try:
            tt, ser, note = to_si(t, json.loads(js.read_text(encoding="utf-8")))
            save_series(work, t, fmt, tt, ser, note=note)
            return "ok"
        except Exception as e:          # noqa: BLE001
            save_series(work, t, fmt, error=f"output: {e}"[:300])
            return "error"
    finally:
        shutil.rmtree(wd, ignore_errors=True)


# ── matlab (Octave) ─────────────────────────────────────────────────────────────────────────

# Octave 9 has no writematrix (MATLAB R2019a+), which the PD sweep exports call to write their
# CSV: without it every PD MATLAB run stopped there. The shim lives in the run copy, never in
# the KB (a function file in the run directory shadows a builtin of a newer Octave, harmlessly);
# a row that needed it says so (note "writematrix shimmed").
OCTAVE_WRITEMATRIX = """\
function writematrix(A, f, varargin)
  fid = fopen(f, 'w');
  fprintf(fid, [repmat('%.10g,', 1, columns(A) - 1) '%.10g\\n'], A.');
  fclose(fid);
end
"""


OCTAVE_DRIVER = """\
graphics_toolkit('gnuplot'); set(0, 'defaultfigurevisible', 'off');
ids__ = {%s};
for k__ = 1:numel(ids__)
  id__ = ids__{k__};
  try
    run(fullfile(pwd, ['run_' id__ '.m']));
    printf('\\n## OK %%s\\n', id__);
  catch err__
    printf('\\n## ERR %%s %%s\\n', id__, strrep(err__.message, sprintf('\\n'), ' '));
  end
  close all;
  clearvars -except ids__ k__
end
"""


def run_octave_entity(entity_ts: list[dict], work: Path, image: str | None, timeout: int) -> None:
    d = Path(entity_ts[0]["dir"]) / "models" / "matlab" / "ode"
    todo = []
    for t in entity_ts:
        if (d / f"run_{t['model']}.m").is_file():
            todo.append(t)
        else:
            save_series(work, t, "matlab", error="not exported", note="missing")
    if not todo:
        return
    wd = Path(tempfile.mkdtemp(prefix="oct_", dir=work / "tmp"))
    try:
        for f in d.glob("*.m"):
            shutil.copy2(f, wd / f.name)
        (wd / "writematrix.m").write_text(OCTAVE_WRITEMATRIX, encoding="utf-8")
        (wd / "consistency_driver.m").write_text(
            OCTAVE_DRIVER % ", ".join(f"'{t['model']}'" for t in todo), encoding="utf-8")
        oc = ["octave-cli", "--no-gui", "--quiet", "--no-window-system", "consistency_driver.m"]
        if image:
            cmd = [shutil.which("docker") or "docker", "run", "--rm", "--user", f"{os.getuid()}:{os.getgid()}",
                   "-e", "HOME=/tmp", "--mount", f"type=bind,src={wd},dst={wd}", "-w", str(wd), image, *oc]
        else:
            cmd = oc
        try:
            r = subprocess.run(cmd, cwd=wd, capture_output=True, text=True, timeout=timeout)
            out = r.stdout + r.stderr
        except subprocess.TimeoutExpired as e:
            out = f"TIMEOUT after {timeout} s\n" + (e.stdout if isinstance(e.stdout, str) else "")
        status = {m.group(2): (m.group(1), m.group(3) or "") for m in re.finditer(r"## (OK|ERR) (\S+) ?([^\n]*)", out)}
        for t in todo:
            st, msg = status.get(t["model"], ("ERR", "octave stopped before this model"))
            js, cs = wd / f"{t['model']}.json", wd / f"{t['model']}.csv"
            try:
                if js.is_file():
                    tt, ser, note = to_si(t, json.loads(js.read_text(encoding="utf-8")))
                elif cs.is_file() and kind(t["template"]) == "pd":
                    a = np.loadtxt(cs, delimiter=",", ndmin=2)
                    tt, ser, note = to_si(t, {"exposure_si": a[:, 0].tolist(), "response": a[:, 1].tolist()})
                    if "writematrix" in (d / f"run_{t['model']}.m").read_text(encoding="utf-8", errors="replace"):
                        note = "; ".join(x for x in (note, "writematrix shimmed (Octave has none)") if x)
                else:
                    save_series(work, t, "matlab", error=(msg or "no output written")[:300])
                    continue
                save_series(work, t, "matlab", tt, ser,
                            note=(note or "") + (f" (octave: {msg[:120]})" if st == "ERR" else ""))
            except Exception as e:          # noqa: BLE001
                save_series(work, t, "matlab", error=f"output: {e}"[:300])
    finally:
        shutil.rmtree(wd, ignore_errors=True)


# ── comparison ──────────────────────────────────────────────────────────────────────────────

def _rel(a: float, c: float) -> float | None:
    return None if c == 0 or not math.isfinite(c) else (a - c) / abs(c)


def compare(ct: np.ndarray, cy: np.ndarray, ft: np.ndarray, fy: np.ndarray, tol: float) -> dict:
    """Cmax and AUC of a format's curve (ft, fy) against the canonical one (ct, cy):
    {metric: {canonical, value, rel_diff, pass, note}}. AUC is over the time both cover."""
    ok = np.isfinite(fy)
    ft, fy = ft[ok], fy[ok]
    if len(ft) < 2:
        return {"Cmax": {"canonical": None, "value": None, "rel_diff": None, "pass": None, "note": "empty curve"}}
    T = float(min(ct[-1], ft[-1]))
    cw, fw = ct <= T + 1e-9, ft <= T + 1e-9

    # A curve around zero (a PD response that crosses it, a change from baseline) has a Cmax or
    # AUC near 0, and any relative difference of it is huge: such a value also passes when the
    # difference is within tol of the curve's own scale — max|y| for Cmax, ∫|y|dt for AUC. For a
    # curve that stays ≥ 0 these ARE Cmax and AUC, so the rule is then the plain relative one.
    yscale = float(np.max(np.abs(cy[cw]))) if np.any(cw) else 0.0
    ascale = float(_trapz(np.abs(cy[cw]), ct[cw])) if np.count_nonzero(cw) > 1 else 0.0

    def metric(c, v, scale, note=""):
        r = _rel(v, c)
        passed = (r is not None and abs(r) <= tol) or abs(v - c) <= max(tol * scale, 1e-300)
        if passed and (r is None or abs(r) > tol) and v != c:
            note = "; ".join(x for x in (note, f"near zero: |Δ| ≤ {100 * tol:g} % of the curve's scale") if x)
        return {"canonical": c, "value": v, "rel_diff": r, "pass": passed, "note": note}

    ci = int(np.argmax(cy))
    out = {}
    if ct[ci] > ft[-1] + 1e-9:
        out["Cmax"] = {"canonical": float(cy[ci]), "value": None, "rel_diff": None, "pass": None,
                       "note": f"horizon: format stops at {ft[-1]:g} s, canonical peak at {ct[ci]:g} s"}
    else:
        out["Cmax"] = metric(float(cy[ci]), float(np.max(fy[fw])), yscale)
    out["AUC"] = metric(float(_trapz(cy[cw], ct[cw])), float(_trapz(fy[fw], ft[fw])), ascale, f"0–{T:g} s")
    return out


def resolution_note(ct: np.ndarray, cy: np.ndarray, ft: np.ndarray, fy, tol: float) -> str:
    """Whether a FAIL is the sampling, not the model: the .mo curve read on THIS format's output
    grid (as the format's own script samples it) gives the format's Cmax and AUC within *tol*.
    Then the two runs agree and the output step (a shipped script's fixed 500 points, say) is too
    coarse for the curve; '' otherwise. A format curve that starts at its peak (an IV bolus
    export holds Cmax at t = 0) is matched with the .mo curve shifted by the .mo's Tmax (the
    near-bolus pulse's 1 s)."""
    ct, cy = np.asarray(ct, float), np.asarray(cy, float)
    ft, fy = np.asarray(ft, float), np.asarray(fy, float)
    ok = np.isfinite(fy)
    ft, fy = ft[ok], fy[ok]
    T = float(min(ct[-1], ft[-1]))
    w = ft <= T + 1e-9
    ft, fy = ft[w], fy[w]
    if len(ft) < 2:
        return ""
    lag = float(ct[int(np.argmax(cy))]) if int(np.argmax(fy)) == 0 else 0.0
    rc = np.interp(np.minimum(ft + lag, ct[-1]), ct, cy)
    same = lambda a, b: abs(a - b) <= tol * max(abs(b), 1e-300)     # noqa: E731
    if same(float(np.max(fy)), float(np.max(rc))) and same(float(_trapz(fy, ft)), float(_trapz(rc, ft))):
        return (f"sampling: on this format's {float(np.median(np.diff(ft))):.3g} s output grid the .mo "
                f"curve gives the same Cmax and AUC")
    return ""


# ── tabulation ──────────────────────────────────────────────────────────────────────────────

def _fmt(x) -> str:
    if x is None:
        return ""
    if isinstance(x, bool):
        return "PASS" if x else "FAIL"
    return f"{x:.6g}" if isinstance(x, float) else str(x)


SUMMARY_COLUMNS = ["entity", "model", "template", "format", "observable", "status",
                   "Cmax_canonical", "Cmax", "Cmax_diff_pct", "AUC_canonical", "AUC", "AUC_diff_pct", "note"]


def tabulate(work: Path, ts: list[dict], formats: list[str], tol: float, out: Path | None = None) -> dict:
    """summary.tsv and report.md of the stored curves of *ts*, written to *out* (default *work*).
    status: PASS / FAIL (Cmax and AUC within tol), or not compared: ERROR, missing (format not
    exported), no canonical (the .mo did not simulate), not run (tool absent)."""
    out = out or work
    out.mkdir(parents=True, exist_ok=True)
    summ = []
    for t in ts:
        can = load_series(work, t, "omc")
        base = {"entity": t["entity"], "model": t["model"], "template": t["template"]}
        if not can or can.get("error") or not can.get("series"):
            err = (can or {}).get("error") or "not run"
            summ.append({**base, "format": "omc", "status": "ERROR" if can else "not run", "note": err})
            summ += [{**base, "format": f, "status": "no canonical", "note": f"omc: {err}"}
                     for f in formats if f != "omc"]
            continue
        ct = np.asarray(can["time"], float)
        cy = {o: np.asarray(v, float) for o, v in can["series"].items()}
        for o, y in cy.items():
            summ.append({**base, "format": "omc", "observable": o, "status": "canonical",
                         "Cmax_canonical": float(np.max(y)), "AUC_canonical": float(_trapz(y, ct))})
        for fmt in formats:
            if fmt == "omc":
                continue
            s = load_series(work, t, fmt)
            if s is None:
                summ.append({**base, "format": fmt, "status": "not run"})
                continue
            if s.get("error"):
                summ.append({**base, "format": fmt, "status": "missing" if s.get("note") == "missing" else "ERROR",
                             "note": s["error"]})
                continue
            ft = np.asarray(s["time"], float)
            for o, y in cy.items():
                if o not in (s.get("series") or {}):
                    summ.append({**base, "format": fmt, "observable": o, "status": "ERROR",
                                 "note": "observable not in this format's output"})
                    continue
                m = compare(ct, y, ft, np.asarray(s["series"][o], float), tol)
                c, a = m.get("Cmax", {}), m.get("AUC", {})
                verdicts = [x["pass"] for x in (c, a) if x.get("pass") is not None]
                pct = lambda r: None if r is None else 100 * r     # noqa: E731
                status = ("PASS" if all(verdicts) else "FAIL") if verdicts else "ERROR"
                grid = resolution_note(ct, y, ft, s["series"][o], tol) if status == "FAIL" else ""
                summ.append({**base, "format": fmt, "observable": o, "status": status,
                             "Cmax_pass": c.get("pass"), "AUC_pass": a.get("pass"), "grid": grid,
                             "Cmax_canonical": c.get("canonical"), "Cmax": c.get("value"),
                             "Cmax_diff_pct": pct(c.get("rel_diff")),
                             "AUC_canonical": a.get("canonical"), "AUC": a.get("value"),
                             "AUC_diff_pct": pct(a.get("rel_diff")),
                             "note": "; ".join(x for x in (grid, c.get("note"), s.get("note")) if x)})
    with (out / "summary.tsv").open("w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(SUMMARY_COLUMNS)
        for r in summ:
            w.writerow([_fmt(r.get(c)) for c in SUMMARY_COLUMNS])
    update_verdicts(work, summ, tol)
    return report(out, ts, summ, formats, tol)


VERDICTS = "verdicts.json"


def model_verdicts(summ: list[dict]) -> dict:
    """{model: {format: verdict}} from summary rows, one verdict per model × format over its
    observables: PASS when all pass; FAIL with the worst failing observable (largest |Δ|);
    else the status that kept it from being compared (ERROR, missing, no canonical, not run;
    the omc row: canonical or ERROR)."""
    rows = defaultdict(list)
    for r in summ:
        rows[(r["model"], r["format"])].append(r)
    out = defaultdict(dict)
    for (model, fmt), rs in rows.items():
        st = {r["status"] for r in rs}
        pick = rs[0]
        if "FAIL" in st:
            status = "FAIL"
            fails = [r for r in rs if r["status"] == "FAIL"]
            pick = max(fails, key=lambda r: max(abs(r.get("Cmax_diff_pct") or 0), abs(r.get("AUC_diff_pct") or 0)))
        elif st == {"PASS"}:
            status = "PASS"
        else:
            status = next(x for x in ("ERROR", "no canonical", "missing", "not run", "canonical", "PASS") if x in st)
            pick = next(r for r in rs if r["status"] == status)
        v = {"status": status, "observable": pick.get("observable")}
        if status in ("PASS", "FAIL"):
            v.update({k: pick.get(k) for k in ("Cmax_diff_pct", "AUC_diff_pct", "Cmax_pass", "AUC_pass")})
            if pick.get("grid"):
                v["grid"] = pick["grid"]
        elif pick.get("note"):
            v["note"] = str(pick["note"])[:200]
        out[model][fmt] = v
    return out


def update_verdicts(work: Path, summ: list[dict], tol: float) -> Path:
    """Merge this tabulation's per-model verdicts into <work>/verdicts.json, the file the docs
    build reads for the Models tab's consistency column. A run of a group or of some formats
    replaces only the model × format verdicts it tabulated."""
    f = work / VERDICTS
    try:
        store = json.loads(f.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        store = {}
    models = store.get("models") or {}
    today = time.strftime("%Y-%m-%d")
    for model, fmts in model_verdicts(summ).items():
        m = models.setdefault(model, {"formats": {}})
        m["formats"].update(fmts)
        m["checked"] = today
    store = {"tol": tol, "updated": today, "models": models}
    tmp = f.with_suffix(".tmp")
    tmp.write_text(json.dumps(store, indent=0, sort_keys=True), encoding="utf-8")
    tmp.replace(f)
    return f


def _pct(n: int, d: int) -> str:
    return f"{100 * n / d:.1f} %" if d else "–"


def report(out: Path, ts: list[dict], summ: list[dict], formats: list[str], tol: float) -> dict:
    """report.md: per format and per template, the model × observable rows compared with the
    canonical .mo run, how many pass (Cmax and AUC within tol), fail, and the pass rate."""
    by_fmt, by_tpl = defaultdict(Counter), defaultdict(Counter)
    for r in summ:
        by_fmt[r["format"]][r["status"]] += 1
        if r["status"] in ("PASS", "FAIL"):
            by_tpl[(r["template"], r["format"])][r["status"]] += 1
    cmp_fmts = [f for f in formats if f != "omc"]
    oc = by_fmt.get("omc", Counter())
    L = [f"# Format consistency — {len(ts)} models, tolerance {100 * tol:g} %", "",
         f"Reference: the authored `.mo` in OpenModelica ({oc['canonical']} curves; "
         f"{oc['ERROR'] + oc['not run']} models did not simulate). Pass: Cmax and AUC both within "
         f"{100 * tol:g} % of it. One row per model × observable.", "",
         "| format | compared | pass | fail | pass % |", "|---|---|---|---|---|"]
    for f in cmp_fmts:
        c = by_fmt.get(f, Counter())
        n = c["PASS"] + c["FAIL"]
        L.append(f"| {f} | {n} | {c['PASS']} | {c['FAIL']} | {_pct(c['PASS'], n)} |")
    skipped = [f"{f}: " + ", ".join(f"{c[k]} {k}" for k in ("ERROR", "missing", "no canonical", "not run") if c[k])
               for f in cmp_fmts if any((c := by_fmt.get(f, Counter()))[k] for k in ("ERROR", "missing", "no canonical", "not run"))]
    if skipped:
        L += ["", "Not compared (see summary.tsv): " + "; ".join(skipped) + "."]
    L += ["", "## Per template (pass / compared, pass %)", "",
          "| template | " + " | ".join(cmp_fmts) + " |", "|---|" + "---|" * len(cmp_fmts)]
    for tpl in sorted({k[0] for k in by_tpl}, key=str):
        cells = []
        for f in cmp_fmts:
            c = by_tpl.get((tpl, f), Counter())
            n = c["PASS"] + c["FAIL"]
            cells.append(f"{c['PASS']} / {n} ({_pct(c['PASS'], n)})" if n else "")
        L.append(f"| {tpl} | " + " | ".join(cells) + " |")
    (out / "report.md").write_text("\n".join(L) + "\n", encoding="utf-8")
    print("\n".join(L))
    return {f: dict(c) for f, c in by_fmt.items()}


# ── main ────────────────────────────────────────────────────────────────────────────────────

def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0], formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--drug", action="append", help="an entity (drug or toxin name, with or without its prefix); repeatable")
    ap.add_argument("--template", action="append", help="only payloads of this template (repeatable)")
    ap.add_argument("--model", action="append", help="regex on the model id (repeatable)")
    ap.add_argument("--source", action="append",
                    help="a run group (dg-C09A, tg-PEST-1) or panel (dbs, dph, dse, pgx, toxins, …); repeatable")
    ap.add_argument("--limit", type=int, default=0)
    ap.add_argument("--mo-only", action="store_true",
                    help="only the models with no payload, checked through their .mo (see MODELS WITHOUT A PAYLOAD)")
    ap.add_argument("--toxins", action="store_true",
                    help="with no --drug/--source: every toxin too (default: drugs only)")
    ap.add_argument("--formats", default=",".join(FORMATS), help=f"comma list from {','.join(FORMATS)}")
    ap.add_argument("--work", default=str(paths.KB / "_eval" / "format_consistency"),
                    help="curve cache and scratch (shared between runs)")
    ap.add_argument("--out", help="where summary.tsv / report.md go (default: --work)")
    ap.add_argument("--tol", type=float, default=TOL, help="relative tolerance (default 0.02)")
    ap.add_argument("--dose", choices=("bolus", "native"), default="bolus",
                    help="bolus (default): single-molecule PK models dosed like their SBML/CellML/MATLAB exports — "
                         "a --bolus-duration pulse at t = 0; native: every model as authored")
    ap.add_argument("--bolus-duration", type=float, default=1.0,
                    help="seconds of the near-bolus pulse (default 1; the FMU step is 1/50 of it inside the pulse)")
    ap.add_argument("--jobs", type=int, default=max(1, (os.cpu_count() or 2) // 2))
    ap.add_argument("--force", nargs="?", const="all", default="",
                    help="re-run stored curves: all formats, or a comma list (--force sbml,cellml)")
    ap.add_argument("--report-only", action="store_true", help="only re-tabulate the stored curves")
    ap.add_argument("--omc-docker", default=os.environ.get("PK_OMC_DOCKER") or DEFAULT_OMC_IMAGE,
                    help="OpenModelica image, or 'none' for omc on PATH")
    ap.add_argument("--octave-docker", default=os.environ.get("PK_OCTAVE_DOCKER") or DEFAULT_OCTAVE_IMAGE,
                    help="GNU Octave image, or 'none' for octave on PATH")
    ap.add_argument("--omc-batch", type=int, default=20, help="models per omc call")
    ap.add_argument("--fmu-dir", action="append",
                    help="where the template FMUs are (default: knowledgebase/_templates/fmu, then the docs site's models/fmu)")
    ap.add_argument("--site", default=str(paths.docs_dir()), help="docs site checkout with assets/fmu/*.js")
    ap.add_argument("--python", default=sys.executable, help="interpreter for the SBML/CellML run scripts")
    ap.add_argument("--timeout", type=int, default=900, help="seconds per external run")
    args = ap.parse_args(argv)

    formats = [f.strip() for f in args.formats.split(",") if f.strip()]
    forced = set(FORMATS) if args.force == "all" else {f.strip() for f in args.force.split(",") if f.strip()}
    bad = set(formats) - set(FORMATS)
    if bad:
        ap.error(f"unknown format(s) {sorted(bad)}")
    if "omc" not in formats:
        formats.insert(0, "omc")        # the canonical run is always tabulated (and run if missing)
    work = Path(args.work).expanduser().resolve()
    (work / "tmp").mkdir(parents=True, exist_ok=True)
    ts = targets(args)
    print(f"[consistency] {len(ts)} models, formats {','.join(formats)}, work {work}", flush=True)
    if not ts:
        return 1
    out = Path(args.out).expanduser().resolve() if args.out else work
    if args.report_only:
        tabulate(work, ts, formats, args.tol, out)
        return 0

    omc_img = None if args.omc_docker == "none" else args.omc_docker
    oct_img = None if args.octave_docker == "none" else args.octave_docker

    # 1. omc — canonical
    todo = [t for t in pending(work, ts, "omc", "omc" in forced)]
    for t in [t for t in todo if not t["mo"]]:
        save_series(work, t, "omc", error="no .mo for this payload")
    todo = [t for t in todo if t["mo"]]
    if todo:
        libs = paths.modelica_library_paths()
        if not libs:
            print("[consistency] no Pharmacolibrary on PHARMACOLIBRARY_MO — omc skipped", flush=True)
        else:
            lib_pkg = Path(libs[0]).resolve()
            batches = [todo[i:i + args.omc_batch] for i in range(0, len(todo), args.omc_batch)]
            print(f"[omc] {len(todo)} models in {len(batches)} batches", flush=True)
            with ThreadPoolExecutor(args.jobs) as ex:
                futs = [ex.submit(run_omc_batch, b, work, lib_pkg, omc_img, args.timeout * len(b)) for b in batches]
                for n, f in enumerate(as_completed(futs), 1):
                    f.result()
                    print(f"[omc] batch {n}/{len(batches)}", flush=True)

    # 2. fmpy (template FMU + parameters)
    fmu_dirs = [Path(d) for d in (args.fmu_dir or [])] or \
        [paths.KB / "_templates" / "fmu", Path(args.site) / "models" / "fmu"]
    if "fmpy" in formats:
        if importlib.util.find_spec("fmpy") is None:
            print("[fmpy] fmpy is not installed — skipped (pip install fmpy)", flush=True)
        else:
            jobs = []
            for t in pending(work, ts, "fmpy", "fmpy" in forced):
                if not t["payload"]:            # no template: the model's own FMU, if built
                    if t.get("fmu"):
                        jobs.append((t, t["fmu"]))
                    else:
                        save_series(work, t, "fmpy", error="not exported", note="missing")
                    continue
                f = template_fmu(t["template"], fmu_dirs)
                if not f:
                    save_series(work, t, "fmpy", error=f"no {t['template']}.fmu in {', '.join(map(str, fmu_dirs))}")
                    continue
                jobs.append((t, str(f)))
            if jobs:
                print(f"[fmpy] {len(jobs)} runs", flush=True)
                with ProcessPoolExecutor(args.jobs, initializer=_quiet_stdout) as ex:
                    futs = [ex.submit(_fmpy_job, str(work), t, f) for t, f in jobs]
                    st = Counter(f.result() for f in as_completed(futs))
                print(f"[fmpy] {dict(st)}", flush=True)

    # 3. wasm
    if "wasm" in formats:
        site = Path(args.site).expanduser()
        if not shutil.which("node"):
            print("[wasm] node is not on PATH — skipped", flush=True)
        else:
            todo = pending(work, ts, "wasm", "wasm" in forced)
            if todo:
                print(f"[wasm] {len(todo)} runs ({site}/assets/fmu)", flush=True)
                with ThreadPoolExecutor(args.jobs) as ex:
                    st = Counter(ex.map(lambda t: _wasm_job(work, t, site, args.timeout), todo))
                print(f"[wasm] {dict(st)}", flush=True)

    # 4. sbml / cellml
    shim = None
    for fmt, mods in (("sbml", ("roadrunner",)), ("cellml", ("libcellml", "scipy"))):
        if fmt not in formats:
            continue
        missing = [m for m in mods if not _py_has(args.python, m)]
        if missing:
            print(f"[{fmt}] {args.python} lacks {missing} — skipped", flush=True)
            continue
        use_shim = None
        if fmt == "sbml" and not _py_has(args.python, "tellurium"):
            shim = shim or (work / "tmp" / "shim")
            shim.mkdir(parents=True, exist_ok=True)
            (shim / "tellurium.py").write_text(SHIM, encoding="utf-8")
            use_shim = shim
            print("[sbml] tellurium not installed — run scripts use roadrunner through a shim", flush=True)
        todo = pending(work, ts, fmt, fmt in forced)
        if todo:
            print(f"[{fmt}] {len(todo)} runs", flush=True)
            with ThreadPoolExecutor(args.jobs) as ex:
                st = Counter(ex.map(lambda t, f=fmt, s=use_shim: _script_job(work, t, f, args.python, s, args.timeout), todo))
            print(f"[{fmt}] {dict(st)}", flush=True)

    # 5. matlab (Octave), one container per entity
    if "matlab" in formats:
        if not oct_img and not shutil.which("octave-cli"):
            print("[matlab] octave-cli not on PATH and no --octave-docker — skipped", flush=True)
        else:
            todo = pending(work, ts, "matlab", "matlab" in forced)
            groups = defaultdict(list)
            for t in todo:
                groups[t["dir"]].append(t)
            if groups:
                print(f"[matlab] {len(todo)} runs in {len(groups)} Octave sessions", flush=True)
                with ThreadPoolExecutor(args.jobs) as ex:
                    futs = [ex.submit(run_octave_entity, g, work, oct_img, args.timeout * len(g)) for g in groups.values()]
                    for f in as_completed(futs):
                        f.result()

    tabulate(work, ts, formats, args.tol, out)
    return 0


if __name__ == "__main__":
    sys.exit(main())
