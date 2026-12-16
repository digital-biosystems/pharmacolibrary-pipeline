"""Export an authored Modelica model to an FMU, for distribution as FMI 2.0.

    python -m pharmacolib.export.fmu --mo path/to/Model.mo --out-dir DIR

WHY THE SOLVER SETTINGS MATTER HERE

    Pharmacolibrary doses through Modelica.Blocks.Sources.Pulse: a RECTANGULAR pulse of
    amplitude adminMass/adminDuration and width adminDuration, which defaults to ONE SECOND
    inside a 24-hour simulation. OpenModelica's own solver detects the pulse edges as time
    events and integrates it exactly. An FMU does not carry that: OMC's co-simulation FMU
    steps on an equidistant grid with root finding OFF, so any communication step wider than
    the pulse smears it and delivers too much drug.

    Measured on clopidogrel Jung_2024 (H4 peak against the Modelica reference):

        176 s (the model's own Interval)   89x too high
          1 s                              2.09x too high
        0.1 s                              1.04x
        0.02 s                             1.01x

    So the FMU embeds CVODE (--fmiFlags=s:cvode) and the generated driver steps at 0.02 s,
    recording every 250th step to keep the output the same 5 s grid as the other formats.
    The step is the accuracy knob, not a performance detail: a reader who widens it gets a
    quietly overdosed curve, which is why the driver checks its own peaks and says so.
"""
from __future__ import annotations

import argparse
import re
import json
import os
import shutil
from pathlib import Path

# The pulse is 1 s wide; this resolves it to 1%. Recording every 250th step puts the output
# back on the 5 s grid the Modelica/SBML/CellML bundles use.
DEFAULT_STEP = 0.02
DEFAULT_RECORD_EVERY = 250


def libraries() -> list:
    from pharmacolib import paths
    return paths.modelica_library_paths()


def _build_fmu_docker(image: str, mo_path: Path, model_name: str, out_dir: Path, *,
                      fmu_type: str, cvode: bool) -> Path | None:
    """build_fmu() with omc in a container (PK_OMC_DOCKER), for a machine without OMPython:
    the same .mos sequence the engineer's _simulate_docker uses, run in a temporary build
    directory with the library, the model and ~/.openmodelica mounted read-only."""
    import subprocess
    import tempfile
    q = lambda s: '"' + str(s).replace("\\", "/").replace('"', '\\"') + '"'
    mo_path = Path(mo_path).resolve()
    libs = [str(Path(p).resolve()) for p in libraries()]
    with tempfile.TemporaryDirectory(prefix="pk_fmu_") as build:
        script = [f"loadFile({q(lib)}); getErrorString();" for lib in libs]
        if str(mo_path) not in libs:
            script.append(f"loadFile({q(mo_path)}); getErrorString();")
        script += [f'setCommandLineOptions("--fmiFlags={"s:cvode" if cvode else ""}");',
                   f'buildModelFMU({model_name}, version="2.0", fmuType="{fmu_type}", '
                   f'fileNamePrefix="{model_name}"); getErrorString();']
        (Path(build) / "build.mos").write_text("\n".join(script) + "\n", encoding="utf-8")
        mounts = {Path(build): False, mo_path.parent: True,
                  **{Path(lib).parent: True for lib in libs}}
        om_home = Path.home() / ".openmodelica"
        if om_home.is_dir():
            mounts[om_home] = True
        cmd = [shutil.which("docker") or "docker", "run", "--rm",
               "--user", f"{os.getuid()}:{os.getgid()}", "-e", f"HOME={Path.home()}",
               "-w", build]
        for src, ro in mounts.items():
            cmd += ["--mount", f"type=bind,src={src},dst={src}" + (",readonly" if ro else "")]
        cmd += [image, "omc", "build.mos"]
        r = subprocess.run(cmd, capture_output=True, text=True, timeout=1800)
        built = Path(build) / f"{model_name}.fmu"
        if not built.is_file():
            print(f"[fmu] build failed for {model_name} in {image}: "
                  + " ".join((r.stdout + r.stderr).split())[-800:])
            return None
        out_dir.mkdir(parents=True, exist_ok=True)
        dest = out_dir / f"{model_name}.fmu"
        shutil.move(str(built), dest)
        return dest


def build_fmu(mo_path: Path, model_name: str, out_dir: Path, *,
              fmu_type: str = "cs", cvode: bool = True) -> Path | None:
    """Compile *mo_path* to an FMU in *out_dir*. Returns the .fmu path, or None on failure.
    Uses OMPython when installed, else omc in the PK_OMC_DOCKER image."""
    out_dir = Path(out_dir)
    try:
        from OMPython import OMCSessionZMQ
    except ImportError:
        image = os.environ.get("PK_OMC_DOCKER", "").strip()
        if not image:
            raise
        return _build_fmu_docker(image, mo_path, model_name, out_dir,
                                 fmu_type=fmu_type, cvode=cvode)

    out_dir.mkdir(parents=True, exist_ok=True)
    omc = OMCSessionZMQ()
    try:
        # OMPython RAISES on a compiler error rather than returning False, so every call goes
        # through the same guard: one unparsable model must not end a sweep of hundreds.
        # Carbamazepine_Yip2021_reference is such a model — the engineer emitted an empty
        # array constructor, which is not valid Modelica, and it already fails to simulate.
        def ask(expr):
            try:
                return omc.sendExpression(expr)
            except Exception as e:
                msg = str(e).replace("\n", " ")
                print(f"[fmu] {Path(mo_path).stem}: {msg[-160:]}", flush=True)
                return None

        for lib in libraries():
            if not ask(f'loadFile("{lib}")'):
                print(f"[fmu] could not load library {lib}")
                return None
        if not ask(f'loadFile("{Path(mo_path).resolve()}")'):
            print(f"[fmu] could not load {Path(mo_path).name}")
            return None
        ask(f'cd("{out_dir.resolve()}")')
        # CVODE inside the FMU rather than the default fixed-step integrator.
        ask(f'setCommandLineOptions("--fmiFlags={"s:cvode" if cvode else ""}")')
        res = ask(f'buildModelFMU({model_name}, version="2.0", fmuType="{fmu_type}", '
                  f'fileNamePrefix="{model_name}")')
        if not res or not str(res).endswith(".fmu") or not Path(str(res)).is_file():
            err = ask("getErrorString()")
            print(f"[fmu] build failed for {model_name}: {str(err)[:300]}")
            return None
        dest = out_dir / f"{model_name}.fmu"
        if Path(str(res)) != dest:
            shutil.move(str(res), dest)
        return dest
    finally:
        try:
            omc.sendExpression("quit()")
        except Exception:
            pass


# ─────────────────────────────────────────────────────────────────────────────────────────
# GENERIC TEMPLATE FMUs
#
# A per-model FMU is ~1.22 MB and 99% of it is boilerplate: 466 emitted models use just SIX
# base classes, and only the parameter VALUES differ. Shipping one FMU per model put 566 MB
# of near-identical binaries on a 658 MB site — 86% of it — and GitHub Pages stops at 1 GB.
#
# So the base class is compiled ONCE per template and the model becomes a parameter file.
# Verified equal, not assumed: the generic FMU driven with a model's parameters reproduces
# that model's own FMU pointwise (0.0000% deviation on Abacavir_Zhang2015_reference).
#
# PK_General_Linear is deliberately NOT here. Its compartment count is a STRUCTURAL parameter
# (V[nComp]), and FMI 2.0 cannot resize an array at runtime, so it would need one FMU per
# nComp. Only 11 models use it, so they keep a full per-model FMU — 13 MB, against the 553 MB
# the other 455 stop costing.
# PD exposure-response sweeps (IMPROVEMENTS_2609 PD4b) are templates of the same kind: the
# engineer's pd/ models `extends` one library class with a parameter list, so one FMU per
# class serves every record — {E0, Emax, EC50, gamma, exposure_per_s}, and `time` is the swept
# exposure. The turnover types I–III and the line extend the PARTIAL with their own equation
# and get no shared FMU until the library carries a class for them (PL5).
TEMPLATE_CLASSES = {
    "PK_1C": "Pharmacolibrary.Pharmacokinetic.Models.PK_1C",
    "PK_1C_enteral": "Pharmacolibrary.Pharmacokinetic.Models.PK_1C_enteral",
    "PK_2C": "Pharmacolibrary.Pharmacokinetic.Models.PK_2C",
    "PK_2C_enteral": "Pharmacolibrary.Pharmacokinetic.Models.PK_2C_enteral",
    "PK_3C": "Pharmacolibrary.Pharmacokinetic.Models.PK_3C",
    "PK_3C_enteral": "Pharmacolibrary.Pharmacokinetic.Models.PK_3C_enteral",
    # Parent + up to two metabolites. 3M_3C forms them in a hepatic (first-pass) compartment,
    # 3M_9C from the parent's central one. No emitted model extends either yet; they are here
    # so the simulator exists before the engineer starts writing them.
    "PK_3M_3C": "Pharmacolibrary.Pharmacokinetic.Models.PK_3M_3C",
    "PK_3M_9C": "Pharmacolibrary.Pharmacokinetic.Models.PK_3M_9C",
    # Not here: PK_General_Linear (nComp and the edge list are structural — fixed when the
    # FMU is compiled — so one template cannot serve records of different sizes; those keep
    # a per-model FMU) and PK_Parent_Metabolite (no emitted model uses it; 3M_9C covers it).
    "PD_SigmoidEmaxSweep": "Pharmacolibrary.Pharmacodynamic.SigmoidEmaxSweep",
    "PD_IndirectTurnoverSweep": "Pharmacolibrary.Pharmacodynamic.IndirectTurnoverSweep",
    "PD_LinearSweep": "Pharmacolibrary.Pharmacodynamic.LinearSweep",
    # Toxin retention functions (R(t) = sum A_i exp(-ln2 t/Tb_i)). nPool sizes the arrays, so,
    # as with PK_General_Linear, one FMU cannot serve every record — but the pool count is
    # small (1–3), so each count gets its own template, defined in TEMPLATE_SOURCES' file.
    "TK_Retention_1": "TK_Retention_1",
    "TK_Retention_2": "TK_Retention_2",
    "TK_Retention_3": "TK_Retention_3",
}
TEMPLATES = tuple(TEMPLATE_CLASSES)
PD_TEMPLATES = tuple(t for t in TEMPLATES if t.startswith("PD_"))
# A template whose class is not in the library but in a file of this package (loaded after it)
_TK_RETENTION_MO = Path(__file__).resolve().parent / "templates" / "modelica" / "TK_Retention_n.mo"
TEMPLATE_SOURCES = {f"TK_Retention_{n}": _TK_RETENTION_MO for n in (1, 2, 3)}
# Integer parameters that size arrays: fixed when the template is compiled, never in a payload
STRUCTURAL_PARAMS = {"nPool"}
# class short name (what `extends` names) → template name
_TEMPLATE_BY_CLASS = {cls.rsplit(".", 1)[-1]: t for t, cls in TEMPLATE_CLASSES.items()}
TEMPLATE_PREFIX = "Pharmacolibrary.Pharmacokinetic.Models."      # kept for callers; see TEMPLATE_CLASSES

# Parameters a model sets directly but the template computes from another (Modelica binding
# equations become FMI calculatedParameters, which cannot be set). The model's absolute value
# is converted to the settable per-kg parameter the template actually reads.
#   PK_1C:  Vd  = VdPerKg  * weight
#   PK_2C:  Vdp = VdpPerKg * weight
#   PK_3C:  Vdp2 = Vdp2PerKg * weight
DERIVED_PARAMS = {
    "Vd": ("VdPerKg", "weight"),
    "Vdp": ("VdpPerKg", "weight"),
    "Vdp2": ("Vdp2PerKg", "weight"),
}


def templates_dir() -> Path:
    from pharmacolib import paths
    return paths.KB / "_templates" / "fmu"


def strip_sources(fmu: Path) -> int:
    """Drop sources/ from an FMU, keeping the compiled binary. Returns bytes saved.

    NOT used when building the templates, and that is deliberate. OMC ships the generated C
    tree so the FMU can be rebuilt elsewhere — which is exactly what compiling to WebAssembly
    (emscripten) or to any platform without a prebuilt binary needs. Stripping it saves
    0.8 MB per file, which mattered when every model carried its own FMU (465 x 0.8 MB) and
    does not now that five templates serve them all: 6.4 MB with sources against 2.3 MB
    without, on a site that shed 550 MB by sharing them.

    Kept for callers that want a runtime-only FMU (an embedded viewer, say) and know they
    will never recompile it.
    """
    import zipfile
    before = fmu.stat().st_size
    tmp = fmu.with_suffix(".fmu.tmp")
    with zipfile.ZipFile(fmu) as zin, zipfile.ZipFile(tmp, "w", zipfile.ZIP_DEFLATED) as zout:
        for item in zin.infolist():
            if item.filename.startswith("sources/"):
                continue
            zout.writestr(item, zin.read(item.filename))
    tmp.replace(fmu)
    return before - fmu.stat().st_size


# OMC copies its whole simulation runtime into sources/, including files the generated model
# never uses. Two of those unused files carry a stricter licence than the rest of the runtime:
#   simulation/solver/sundials_util.h        AGPL-3.0 or OSMC-PL 1.8
#   simulation/solver/nonlinearValuesList.h  GPL-3.0 and OSMC-PL
# No other file in the FMU includes or names them (checked on OpenModelica 1.26.7, all 14
# templates), so they add a licence to every FMU without adding any code to it. The templates
# drop them; prune_unused_sources() checks again before removing anything.
UNUSED_COPYLEFT_SOURCES = ("sources/simulation/solver/sundials_util.h",
                           "sources/simulation/solver/nonlinearValuesList.h")


def prune_unused_sources(fmu: Path) -> list[str]:
    """Remove UNUSED_COPYLEFT_SOURCES from an FMU when no other file in it names them.

    A file is kept, with a warning, when any other archive entry mentions its file name: then
    it may be compiled in after all, and its licence must stay listed. Every other entry is
    copied unchanged (same order, timestamps and compression), so the result is deterministic
    and two identical FMUs stay byte-identical. Returns the removed paths, [] when none.
    """
    import zipfile
    with zipfile.ZipFile(fmu) as zin:
        names = zin.namelist()
        present = [n for n in UNUSED_COPYLEFT_SOURCES if n in names]
        if not present:
            return []
        data = {n: zin.read(n) for n in names}
        infos = zin.infolist()
    drop = []
    for n in present:
        base = n.rsplit("/", 1)[-1].encode()
        users = [m for m in names if m != n and base in data[m]]
        if users:
            print(f"[fmu] {fmu.name}: keeping {n}, named by {users[0]}")
            continue
        drop.append(n)
    if not drop:
        return []
    tmp = fmu.with_suffix(".fmu.tmp")
    with zipfile.ZipFile(tmp, "w") as zout:
        for item in infos:
            if item.filename in drop:
                continue
            zout.writestr(item, data[item.filename])
    tmp.replace(fmu)
    return drop


def _prune_and_refresh_digest(fmu: Path) -> list[str]:
    """prune_unused_sources(), then carry the new FMU digest into the template's .vr.json.

    build_wasm() skips a template whose .vr.json records the FMU's sha256. The removed files
    are compiled into nothing, so the published .js is still the build of this FMU: the
    recorded digest moves with it instead of forcing a WebAssembly rebuild.
    """
    old = _sha256(fmu)
    removed = prune_unused_sources(fmu)
    if removed:
        meta_path = wasm_dir() / f"{fmu.stem}.vr.json"
        if meta_path.is_file():
            meta = json.loads(meta_path.read_text())
            if meta.get("fmu_sha256") == old:
                meta["fmu_sha256"] = _sha256(fmu)
                meta_path.write_text(json.dumps(meta, indent=1) + "\n")
    return removed


def build_templates(force: bool = False, strip: bool = False,
                    only: list[str] | None = None) -> dict:
    """Compile each generic template once into knowledgebase/_templates/fmu/.

    sources/ is KEPT: the C sources are what let a reader recompile the template for another
    platform, or to WebAssembly via emscripten. Pass strip=True only for a runtime-only copy.
    """
    out = templates_dir()
    out.mkdir(parents=True, exist_ok=True)
    lib = libraries()
    if not lib:
        print("[fmu] no Modelica library on PHARMACOLIBRARY_MO — cannot build templates")
        return {"built": 0, "skipped": 0, "failed": 0}
    st = {"built": 0, "skipped": 0, "failed": 0}
    for name in [t for t in TEMPLATES if not only or t in only]:
        dest = out / f"{name}.fmu"
        if dest.is_file() and not force:
            st["skipped"] += 1
            continue
        built = build_fmu(TEMPLATE_SOURCES.get(name, Path(lib[0])), TEMPLATE_CLASSES[name], out)
        if not built:
            st["failed"] += 1
            continue
        # OMC names the file after the FULL class path; the template is addressed by its
        # short name everywhere else (bundles, page links), so rename once here.
        if built != dest:
            built.replace(dest)
        for junk in list(out.iterdir()):
            if junk.suffix == ".fmu":
                continue
            junk.unlink() if junk.is_file() else shutil.rmtree(junk, ignore_errors=True)
        if strip:
            strip_sources(dest)
        else:
            prune_unused_sources(dest)
        st["built"] += 1
        import zipfile as _z
        with _z.ZipFile(dest) as _zf:
            has_src = any(n.startswith("sources/") for n in _zf.namelist())
        print(f"  built template {name} ({dest.stat().st_size / 1048576:.2f} MB, "
              f"sources {'included' if has_src else 'stripped'})", flush=True)
    return st


DRIVER = '''"""Simulate {name}.fmu (FMI 2.0, co-simulation) and write {name}.csv/.png.

    pip install fmpy matplotlib
    python run_{name}.py [--step 0.02] [--record-every 250] [--stop {stop:g}]

WHY THE STEP IS SMALL

The dose is a RECTANGULAR PULSE one second wide (amplitude = dose / adminDuration) inside a
{hours:g}-hour simulation. This FMU embeds CVODE but steps on an equidistant grid with root
finding OFF, so it cannot detect the pulse edges: a communication step wider than the pulse
integrates it for longer than it lasts and delivers too much drug. Measured against the
authored Modelica model, the peak comes out 89x too high at the model's own 176 s interval,
2.1x too high at 1 s, and within about 1% at 0.02 s.

So the step below is an ACCURACY setting. Widening it does not trade a little precision for
speed — it silently overdoses the model. The run prints a check against the reference peaks
at the end; if those lines say FAIL, the step is too wide.
"""
import argparse
import re
import numpy as np
from fmpy import extract, read_model_description
from fmpy.fmi2 import FMU2Slave, fmi2OK

NAME = "{name}"
OBSERVABLES = {obs!r}
REFERENCE = {ref!r}          # peak values from the authored Modelica model
STOP, STEP, EVERY = {stop:g}, {step!r}, {every}

ap = argparse.ArgumentParser()
ap.add_argument("--step", type=float, default=STEP, help="communication step (s)")
ap.add_argument("--record-every", type=int, default=EVERY, help="keep every Nth step")
ap.add_argument("--stop", type=float, default=STOP, help="stop time (s)")
a = ap.parse_args()

md = read_model_description(NAME + ".fmu")
vr = {{v.name: v.valueReference for v in md.modelVariables}}
missing = [o for o in OBSERVABLES if o not in vr]
if missing:
    raise SystemExit("not in the FMU: " + ", ".join(missing))

s = FMU2Slave(guid=md.guid, unzipDirectory=extract(NAME + ".fmu"),
              modelIdentifier=md.coSimulation.modelIdentifier, instanceName="run")
s.instantiate()
s.setupExperiment(startTime=0.0, stopTime=a.stop)
s.enterInitializationMode()
s.exitInitializationMode()

t, n, rows, failures = 0.0, 0, [], 0
while t < a.stop - 1e-9:
    h = min(a.step, a.stop - t)
    st = s.doStep(currentCommunicationPoint=t, communicationStepSize=h)
    if st is not None and st != fmi2OK:
        failures += 1
    t += h
    n += 1
    if n % a.record_every == 0 or t >= a.stop - 1e-9:
        rows.append((t,) + tuple(s.getReal([vr[o]])[0] for o in OBSERVABLES))
s.terminate()
s.freeInstance()

data = np.array(rows)
with open(NAME + ".csv", "w") as fh:
    fh.write("time," + ",".join(OBSERVABLES) + "\\n")
    for r in data:
        fh.write(",".join("%.10g" % v for v in r) + "\\n")
print("wrote %s.csv (%d rows, step %g s)" % (NAME, len(data), a.step))
if failures:
    print("WARNING: %d solver step(s) did not return fmi2OK" % failures)

print("peak check against the authored Modelica model:")
worst = 0.0
for k, o in enumerate(OBSERVABLES, start=1):
    peak = float(data[:, k].max())
    ref = REFERENCE.get(o)
    if not ref:
        print("  %-30s %.6g  (no reference)" % (o, peak))
        continue
    dev = abs(peak - ref) / ref * 100
    worst = max(worst, dev)
    print("  %-30s %.6g vs %.6g  %5.1f%%  %s"
          % (o, peak, ref, dev, "ok" if dev <= 5 else "FAIL - widen? see the docstring"))
if worst > 5:
    print("The step (%g s) is too wide to resolve the 1 s dose pulse." % a.step)

try:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    for k, o in enumerate(OBSERVABLES, start=1):
        plt.plot(data[:, 0] / 3600, data[:, k], label=o)
    plt.xlabel("time (h)"); plt.ylabel("concentration (kg/m3 = g/L)")
    plt.legend(); plt.grid(True); plt.tight_layout()
    plt.savefig(NAME + ".png", dpi=150)
    print("wrote %s.png" % NAME)
except ImportError:
    print("matplotlib not installed - skipped the plot")
'''


# ── batch: the engineer's emitted models ─────────────────────────────────────

def _reference(drug_dir: Path, model_id: str) -> tuple:
    """(observables, {name: peak}, stop_time) for a model, from its recorded simulation.

    The engineer already simulated each model and stored the curve plus derived metrics, so
    the FMU driver can check itself against the same numbers the Modelica run produced —
    which is the only way a reader can tell a mis-stepped FMU from a correct one.
    """
    import json
    f = drug_dir / "sim" / f"{model_id}.json"
    obs, ref, stop, tpeak = ["central.C"], {}, 86400.0, {}
    if not f.is_file():
        return obs, ref, stop, tpeak
    try:
        d = json.loads(f.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return obs, ref, stop, tpeak
    series = d.get("series") or {}
    var = series.get("variable")
    if var:
        obs = [var]
    metrics = d.get("derived_metrics") or {}
    cmax = metrics.get("cmax")
    if var and isinstance(cmax, (int, float)):
        ref = {var: float(cmax)}
    # WHEN the reference peak occurs. A browser run that stops before it cannot reproduce it,
    # and comparing the two is not a failure of the model but of the comparison: semaglutide
    # peaks at 3.4 DAYS, so a 24 h run reports the rising limb (1.63e-3 against 5.86e-3) and
    # called it FAIL. The component withholds the verdict instead when its run ends earlier.
    tm = metrics.get("tmax")
    if var and isinstance(tm, (int, float)):
        tpeak = {var: float(tm)}
    # A parent–metabolite model (PK_3M_*) records every molecule's peak under `outputs`: each
    # becomes an observable with its own reference, the measured one first.
    for v, om in (d.get("outputs") or {}).items():
        if v == var or not isinstance((om or {}).get("cmax"), (int, float)):
            continue
        obs.append(v)
        ref[v] = float(om["cmax"])
        if isinstance(om.get("tmax"), (int, float)):
            tpeak[v] = float(om["tmax"])
    # The recorded curve says how long the engineer actually simulated. Its points are
    # {"x": t, "y": v} dicts; this read them as pairs, raised TypeError on the first one and
    # silently kept the 86400 default — so EVERY payload claimed a one-day horizon no matter
    # what was run, and the browser simulator inherited it (semaglutide simulated 3 weeks and
    # published 24 h).
    pts = series.get("points") or series.get("t") or []
    try:
        if pts:
            first = pts[0]
            if isinstance(first, dict):
                stop = float(max(float(p.get("x", 0)) for p in pts))
            elif isinstance(first, (list, tuple)):
                stop = float(max(p[0] for p in pts))
            else:
                stop = float(max(pts))
    except (TypeError, ValueError, AttributeError):
        pass
    return obs, ref, stop, tpeak


def build_drug(drug: str, *, drug_dir: Path | None = None,
               force: bool = False, limit: int = 0) -> dict:
    """Compile every emitted Modelica model of *drug* to an FMU in models/fmu/.

    Skips a model whose .fmu is newer than its .mo, so a long sweep resumes where it stopped.
    _needs_review/ is left alone: those models were quarantined for having core parameters at
    library defaults, and shipping them as a runnable artifact would dress that up as a result.
    """
    from pharmacolib import paths

    # Take the directory the CALLER already resolved. Re-resolving by name reaches the toxin
    # store only under PHARMACOLIB_TOXIN_MODE, and 781 toxins are also drug_* directories — so
    # a toxin sweep without the flag silently compiled the DRUG of the same name instead.
    ddir = drug_dir if drug_dir is not None else paths.find_drug_dir(drug)
    if ddir is None:
        return {"built": 0, "skipped": 0, "failed": 0}
    mdir = ddir / "models" / "modelica"
    if not mdir.is_dir():
        return {"built": 0, "skipped": 0, "failed": 0}
    out_dir = ddir / "models" / "fmu"
    st = {"built": 0, "skipped": 0, "failed": 0}
    for mo in sorted(mdir.glob("*.mo")):
        if limit and st["built"] >= limit:
            break
        model_id = mo.stem
        fmu = out_dir / f"{model_id}.fmu"
        if fmu.is_file() and not force and fmu.stat().st_mtime >= mo.stat().st_mtime:
            st["skipped"] += 1
            continue
        built = build_fmu(mo, model_id, out_dir)
        if not built:
            st["failed"] += 1
            continue
        # OMC drops its build products here (_info.json, .log, .makefile, .libs, index.html,
        # and a temp directory). This directory holds nothing but FMUs and their drivers, so
        # whitelist those two shapes rather than trying to enumerate the leavings — an earlier
        # blacklist missed _info.json through operator precedence and shipped 47 kB of it.
        for junk in list(out_dir.iterdir()):
            if junk.suffix == ".fmu" or junk.name.startswith("run_"):
                continue
            junk.unlink() if junk.is_file() else shutil.rmtree(junk, ignore_errors=True)
        obs, ref, stop, _tpeak = _reference(ddir, model_id)
        (out_dir / f"run_{model_id}.py").write_text(DRIVER.format(
            name=model_id, obs=obs, ref=ref, stop=stop, hours=stop / 3600.0,
            step=DEFAULT_STEP, every=DEFAULT_RECORD_EVERY), encoding="utf-8")
        st["built"] += 1
        print(f"  built {drug}/{model_id}", flush=True)
    return st


# ── WebAssembly (the browser Simulation tab) ─────────────────────────────────────────────
# The docs site runs a template in the reader's browser: the same C sources OMC put into the
# FMU, compiled with emscripten by Bodylight.js-FMU-Compiler (docker, pinned emsdk image).
# One JS per template — the page applies a record's fmu_params on top, exactly as the FMPy
# driver does. Output: docs/assets/fmu/<T>.js (WASM embedded) + <T>.vr.json, the name→
# valueReference map and guid the page needs to set parameters and read concentrations.

WASM_COMPILER = Path(os.environ.get("BODYLIGHT_FMU_COMPILER",
                                    Path.home() / "Bodylight.js-FMU-Compiler"))


def wasm_dir() -> Path:
    from pharmacolib import paths
    return paths.docs_dir() / "assets" / "fmu"


def _sha256(path: Path) -> str:
    import hashlib
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def vr_map(model_description: str) -> dict:
    """{guid, model, vr: {name: valueReference}, parameters: {name: start}, outputs: [...]}
    from an FMI 2.0 modelDescription.xml. `outputs` are the concentration variables a
    Simulation tab plots: every `*.C` plus the C_* outputs the templates declare."""
    import xml.etree.ElementTree as ET
    root = ET.fromstring(model_description)
    vr: dict[str, int] = {}
    params: dict[str, float] = {}
    for sv in root.iter("ScalarVariable"):
        name, ref = sv.get("name"), int(sv.get("valueReference"))
        vr[name] = ref
        if sv.get("causality") == "parameter":
            real = sv.find("Real")
            if real is not None and real.get("start") is not None:
                try:
                    params[name] = float(real.get("start"))
                except ValueError:
                    pass
    outputs = sorted(n for n in vr if n.endswith(".C") or n.startswith("C_"))
    exp = root.find("DefaultExperiment")
    cs = root.find("CoSimulation")
    ident = (cs.get("modelIdentifier") if cs is not None else None) or root.get("modelName")
    return {"guid": root.get("guid"), "model": root.get("modelName"),
            # the C symbol prefix AND the emscripten module's export name (`fminame` on the page)
            "model_identifier": ident,
            "generation_tool": root.get("generationTool"),
            "start_time": float((exp.get("startTime") if exp is not None else None) or 0),
            "stop_time": float((exp.get("stopTime") if exp is not None else None) or 86400),
            "tolerance": float((exp.get("tolerance") if exp is not None else None) or 1e-6),
            "vr": vr, "parameters": params, "outputs": outputs}


def build_wasm(force: bool = False, optimize: bool = True,
               only: list[str] | None = None) -> dict:
    """Compile every template FMU to JS+WASM into docs/assets/fmu/. Skips a template whose
    .vr.json records the sha256 of the FMU it was built from."""
    import subprocess
    import zipfile
    script = WASM_COMPILER / "compile_docker.sh"
    if not script.is_file():
        print(f"[fmu] {script} missing — clone Bodylight.js-FMU-Compiler or set BODYLIGHT_FMU_COMPILER")
        return {"built": 0, "skipped": 0, "failed": 0}
    out = wasm_dir()
    out.mkdir(parents=True, exist_ok=True)
    st = {"built": 0, "skipped": 0, "failed": 0}
    for t in [x for x in TEMPLATES if not only or x in only]:
        fmu = templates_dir() / f"{t}.fmu"
        if not fmu.is_file():
            print(f"[fmu] {t}: no template FMU (run --templates first)")
            st["failed"] += 1
            continue
        digest = _sha256(fmu)
        meta_path = out / f"{t}.vr.json"
        if meta_path.is_file() and (out / f"{t}.js").is_file() and not force:
            try:
                if json.loads(meta_path.read_text()).get("fmu_sha256") == digest:
                    st["skipped"] += 1
                    continue
            except ValueError:
                pass
        print(f"[fmu] {t}: compiling to WebAssembly ({'optimized' if optimize else 'debug'}) ...",
              flush=True)
        with zipfile.ZipFile(fmu) as zf:
            ident = vr_map(zf.read("modelDescription.xml").decode("utf-8"))["model_identifier"]
        cmd = [str(script)] + (["-o"] if optimize else []) + [str(fmu)]
        r = subprocess.run(cmd, cwd=WASM_COMPILER, capture_output=True, text=True)
        z = WASM_COMPILER / f"{ident}.zip"          # the compiler names outputs by modelIdentifier
        if r.returncode != 0 or not z.is_file():
            print(f"[fmu] {t}: WASM build FAILED (exit {r.returncode})\n"
                  + "\n".join(r.stdout.splitlines()[-15:]) + "\n"
                  + "\n".join(r.stderr.splitlines()[-15:]))
            st["failed"] += 1
            continue
        with zipfile.ZipFile(z) as zf:
            js = zf.read(f"{ident}.js")
            xml = zf.read(f"{ident}.xml").decode("utf-8")
        z.unlink()
        (out / f"{t}.js").write_bytes(js)
        meta = vr_map(xml)
        meta["fmu_sha256"] = digest
        meta["js_bytes"] = len(js)
        meta_path.write_text(json.dumps(meta, indent=1) + "\n")
        print(f"[fmu] {t}: {len(js) / 1e6:.1f} MB js, {len(meta['vr'])} variables, "
              f"outputs {meta['outputs']} → {out}", flush=True)
        st["built"] += 1
    return st


def _bundle_pgx(drug_dir: Path) -> None:
    """Package the PGx models (models/modelica/pgx) a payload write just (re)created.

    write_param_payload renders {pk}_PGx_{gene}.mo beside the payload, but every pipeline
    runs this --payloads step AFTER the engineer's bundle step (orchestrate.sh, dg
    post-group.sh), so the PGx archives never reached the site: clopidogrel Jung_2024's
    CYP2C19 page said 'No model archives available' (2026-11-14) with the .mo on disk.
    Bundling is idempotent ('unchanged' when the zip already matches)."""
    pgx_dir = drug_dir / "models" / "modelica" / "pgx"
    if not pgx_dir.is_dir():
        return
    try:
        from pharmacolib import paths
        from pharmacolib.pk.bundle import bundle_record
        drug = paths.entity_name(drug_dir)
        # their SBML, CellML and MATLAB, the phenotype as a parameter (export.pgx_formats)
        from pharmacolib.export.pgx_formats import export_drug as pgx_formats
        for mid, res in pgx_formats(drug).items():
            print(f"[fmu] {mid}: " + ", ".join(f"{k} {v}" for k, v in res.items()))
        n = 0
        for mo in sorted(pgx_dir.glob("*_PGx_*.mo")):
            res = bundle_record(drug, mo.stem, docs_dir=paths.docs_dir())
            n += sum(1 for a, _ in res.values() if a not in ("unchanged",))
        if n:
            print(f"[fmu] {drug}: {n} PGx model archive(s) written")
    except Exception as ex:                        # never cost the payloads themselves
        print(f"[fmu] {drug_dir.name}: PGx archives not bundled ({type(ex).__name__}: {ex})")


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--mo", help="one .mo file")
    ap.add_argument("--model", help="Modelica class name (default: the file stem)")
    ap.add_argument("--out-dir", default=".")
    ap.add_argument("--drug", help="build every emitted model of this drug")
    ap.add_argument("--source", help="build every emitted model of a panel/group")
    ap.add_argument("--force", action="store_true", help="rebuild even when the .fmu is current")
    ap.add_argument("--limit", type=int, default=0, help="stop after N builds per entity")
    ap.add_argument("--payloads", action="store_true",
                    help="write the per-model parameter payload for the generic template FMUs")
    ap.add_argument("--strip-sources", action="store_true",
                    help="drop sources/ from the template FMUs (runtime only — they can then "
                         "NOT be recompiled for another platform or to WebAssembly)")
    ap.add_argument("--templates", action="store_true",
                    help="build the generic template FMUs (one per base class) and stop")
    ap.add_argument("--wasm", action="store_true",
                    help="compile the template FMUs to JS+WebAssembly for the docs site and stop")
    ap.add_argument("--no-optimize", action="store_true", help="--wasm: debug build (-O0)")
    ap.add_argument("--template", action="append", choices=TEMPLATES, metavar="NAME",
                    help="--templates/--wasm: only this template (repeatable), so building a "
                         "new one does not recompile the published others")
    ap.add_argument("--prune-sources", nargs="*", metavar="FMU",
                    help="remove the unused AGPL/GPL runtime files (UNUSED_COPYLEFT_SOURCES) "
                         "from these FMUs, or from every template FMU when none is given, "
                         "and stop")
    args = ap.parse_args()

    if args.prune_sources is not None:
        fmus = ([Path(p) for p in args.prune_sources] if args.prune_sources
                else sorted(templates_dir().glob("*.fmu")))
        for f in fmus:
            removed = _prune_and_refresh_digest(f)
            print(f"[fmu] {f}: " + (f"removed {', '.join(removed)}" if removed
                                    else "nothing to remove"))
        return 0

    if args.wasm:
        st = build_wasm(force=args.force, optimize=not args.no_optimize, only=args.template)
        print(f"[fmu] wasm: built={st['built']} skipped={st['skipped']} failed={st['failed']} "
              f"-> {wasm_dir()}")
        return 0 if not st["failed"] else 1

    if args.payloads:
        from pharmacolib import paths
        from pharmacolib.pk.agent import slugify
        # find_drug_dir takes the directory slug; a generic name with a hyphen or a space
        # ('4-aminosalicylic acid') resolved to no directory and wrote no payload, which is
        # why orchestrate.sh's fmu stage silently left that drug's Simulation tab empty.
        dirs = ([paths.find_drug_dir(slugify(args.drug))] if args.drug
                else paths.resolve_source_dirs(args.source or "all"))
        tot = {"written": 0, "full_fmu": 0}
        for d in [x for x in dirs if x is not None]:
            st = write_payloads(paths.entity_name(d), d)
            for k in tot:
                tot[k] += st[k]
            _bundle_pgx(d)
        print(f"[fmu] payloads: {tot['written']} parameter set(s) written, "
              f"{tot['full_fmu']} model(s) keep a full FMU (no generic template)")
        return 0

    if args.templates:
        st = build_templates(force=args.force, strip=args.strip_sources, only=args.template)
        print(f"[fmu] templates: built={st['built']} skipped={st['skipped']} "
              f"failed={st['failed']} -> {templates_dir()}")
        return 0 if not st["failed"] else 1

    if args.drug or args.source:
        from pharmacolib import paths
        from pharmacolib.pk.agent import slugify
        dirs = ([paths.find_drug_dir(slugify(args.drug))] if args.drug
                else paths.resolve_source_dirs(args.source))
        dirs = [d for d in dirs if d is not None]
        tot = {"built": 0, "skipped": 0, "failed": 0}
        for k, d in enumerate(dirs, start=1):
            n = paths.entity_name(d)
            st = build_drug(n, drug_dir=d, force=args.force, limit=args.limit)
            for key in tot:
                tot[key] += st[key]
            if any(st.values()):
                print(f"[fmu] [{k}/{len(dirs)}] {n}: built={st['built']} "
                      f"skipped={st['skipped']} failed={st['failed']}", flush=True)
        print(f"\n[fmu] done: built={tot['built']} skipped={tot['skipped']} "
              f"failed={tot['failed']}")
        return 0

    if not args.mo:
        ap.error("one of --mo, --drug or --source is required")
    mo = Path(args.mo)
    out = build_fmu(mo, args.model or mo.stem, Path(args.out_dir))
    print(f"  {out}" if out else "  build failed")
    return 0 if out else 1





# ─────────────────────────────────────────────────────────────────────────────────────────
# PER-MODEL PARAMETER PAYLOAD (the small half of the two-file download)

_MOD_RE = re.compile(r"extends\s+([\w.]+)\s*\((.*?)\)\s*;", re.S)


def model_template(mo_path: Path) -> str | None:
    """The short template name a model extends, or None if it is not a generic template."""
    m = _MOD_RE.search(Path(mo_path).read_text(encoding="utf-8", errors="replace"))
    if not m:
        return None
    # A redeclared component (an IV PK_3M_9C swaps its oral dose source for
    # Sources.PeriodicDose) is a different structure from the compiled template, which a
    # parameter set cannot express — such a model keeps an FMU of its own.
    if re.search(r"\bredeclare\b", m.group(2)):
        return None
    name = m.group(1).split(".")[-1]
    if name == "TK_Retention":
        # one template per pool count (TEMPLATE_CLASSES); the library default is 2 pools
        n = re.search(r"\bnPool\s*=\s*(\d+)", m.group(2))
        t = f"TK_Retention_{n.group(1) if n else 2}"
        return t if t in TEMPLATE_CLASSES else None
    return _TEMPLATE_BY_CLASS.get(name)


def model_parameters(mo_path: Path) -> dict:
    """The parameter values a model sets on its template, ready for fmpy's start_values.

    Reads the `extends Template(a = 1, b = 2)` modification list. Named constants the emitter
    declares above the extends (`parameter Real Cl_ref = 1.9e-05; ... Cl = Cl_ref`) are
    resolved to their numbers, because an FMU takes values, not expressions.

    A parameter the template COMPUTES rather than stores is rewritten to the one it reads:
    Vd = VdPerKg*weight is a binding equation, so the FMU exposes Vd as a calculatedParameter
    and setting it is rejected. The absolute value is divided by weight instead.
    """
    return parameters_from_text(Path(mo_path).read_text(encoding="utf-8", errors="replace"))


def split_top(s: str) -> list[str]:
    """Split a modification list at its top-level commas (a max(a, 0) stays one item)."""
    out, cur, depth = [], [], 0
    for ch in s:
        depth += (ch in "([{") - (ch in ")]}")
        if ch == "," and depth == 0:
            out.append("".join(cur))
            cur = []
        else:
            cur.append(ch)
    out.append("".join(cur))
    return [x.strip() for x in out if x.strip()]


_IF_RE = re.compile(r"\bif\s+(\w+)\s+then\s+([^\s()]+)\s+else\s+([^\s()]+)")


def eval_modelica(expr: str, consts: dict) -> float | None:
    """The value of a parameter expression the engineer emits — numbers, declared constants,
    + - * / ^, max/min/abs/exp/log/sqrt/logit/invlogit and `if flag then a else b` — or None. Whitelisted AST:
    nothing else is evaluated. The constants are the emitter's own declarations, i.e. the
    typical subject: Cl = Cl_ref*(1 + 0.315*cov_gender_0) with cov_gender_0 = 0 is Cl_ref."""
    import ast
    import math
    e = _IF_RE.sub(r"(\2 if \1 else \3)", expr.strip()).replace("^", "**")
    e = re.sub(r"\btrue\b", "True", re.sub(r"\bfalse\b", "False", e))
    fns = {"max": max, "min": min, "abs": abs, "exp": math.exp, "log": math.log,
           "sqrt": math.sqrt,
           # a fraction bounded to (0, 1) is modelled on the logit scale (Jung_2024's fm1/fm2)
           "logit": lambda x: math.log(x / (1.0 - x)),
           "invlogit": lambda y: 1.0 / (1.0 + math.exp(-y))}
    ops = {ast.Add: lambda a, b: a + b, ast.Sub: lambda a, b: a - b,
           ast.Mult: lambda a, b: a * b, ast.Div: lambda a, b: a / b,
           ast.Pow: lambda a, b: a ** b}

    def ev(n):
        if isinstance(n, ast.Expression):
            return ev(n.body)
        if isinstance(n, ast.Constant) and isinstance(n.value, (int, float, bool)):
            return n.value
        if isinstance(n, ast.Name) and n.id in consts:
            return consts[n.id]
        if isinstance(n, ast.BinOp) and type(n.op) in ops:
            return ops[type(n.op)](ev(n.left), ev(n.right))
        if isinstance(n, ast.UnaryOp) and isinstance(n.op, (ast.USub, ast.UAdd)):
            v = ev(n.operand)
            return -v if isinstance(n.op, ast.USub) else v
        if isinstance(n, ast.IfExp):
            return ev(n.body) if ev(n.test) else ev(n.orelse)
        if isinstance(n, ast.Call) and isinstance(n.func, ast.Name) and n.func.id in fns \
                and not n.keywords:
            return fns[n.func.id](*[ev(a) for a in n.args])
        raise ValueError(ast.dump(n))

    try:
        v = ev(ast.parse(e, mode="eval"))
        return float(v)
    except (SyntaxError, ValueError, TypeError, ZeroDivisionError, OverflowError):
        return None


def strip_comments(text: str) -> str:
    """Modelica source without // line and /* block */ comments (quoted strings kept).

    The PD sweep emitter annotates each modification (`E0 = 204.2,  // [1]`); left in, a
    comment rode on the NEXT item after the comma split (`// [1]\n Emax = 57.84`), failed
    the `name = value` match and was dropped — every PD sweep payload lost Emax, EC50 and
    gamma, and its FMU ran on library defaults."""
    out, i, n, in_str = [], 0, len(text), False
    while i < n:
        ch = text[i]
        if in_str:
            out.append(ch)
            if ch == "\\" and i + 1 < n:
                out.append(text[i + 1])
                i += 2
                continue
            in_str = ch != '"'
            i += 1
        elif ch == '"':
            in_str = True
            out.append(ch)
            i += 1
        elif text.startswith("//", i):
            j = text.find("\n", i)
            i = n if j < 0 else j
        elif text.startswith("/*", i):
            j = text.find("*/", i + 2)
            i = n if j < 0 else j + 2
        else:
            out.append(ch)
            i += 1
    return "".join(out)


def parameters_from_text(text: str) -> dict:
    """model_parameters() on model source text."""
    text = strip_comments(text)
    consts: dict = {}
    for k, v in re.findall(r"parameter\s+\w[\w.]*\s+(\w+)\s*=\s*([-\d.eE+]+|true|false)"
                           r"\s*(?:\"[^\"]*\")?\s*;", text):
        consts[k] = {"true": True, "false": False}.get(v) if v in ("true", "false") else float(v)
    m = _MOD_RE.search(text)
    if not m:
        return {}
    raw: dict[str, float] = {}
    for item in split_top(m.group(2)):
        mm = re.match(r"(\w+)\s*=\s*(.+)$", item, re.S)
        if not mm:
            continue                      # a redeclare, or a sub-component's own modification
        if mm.group(1) in STRUCTURAL_PARAMS:
            continue                      # sizes the arrays: the template FMU fixes it
        rhs = mm.group(2).strip()
        if rhs.startswith("{") and rhs.endswith("}"):
            # an array modification (TK_Retention's A = {0.6, 0.4}): FMI names each element
            # A[1], A[2]; an element outside the whitelist leaves the whole array at its default
            vals = [eval_modelica(x, consts) for x in split_top(rhs[1:-1])]
            if vals and all(x is not None for x in vals):
                raw.update({f"{mm.group(1)}[{i}]": x for i, x in enumerate(vals, start=1)})
            continue
        v = eval_modelica(mm.group(2), consts)
        if v is not None:
            raw[mm.group(1)] = v
        # an expression outside the whitelist keeps the template default (none is emitted)

    out: dict[str, float] = {}
    weight = raw.get("weight", 70.0)
    for key, val in raw.items():
        if key in DERIVED_PARAMS:
            target, divisor = DERIVED_PARAMS[key]
            out[target] = val / (raw.get(divisor, weight) or 1.0)
        else:
            out[key] = val
    return out


PARAM_DRIVER = '''"""Simulate {name} — a parameter set for the generic {template} FMU.

    pip install fmpy matplotlib
    python run_{name}.py [--fmu PATH] [--step 0.02] [--stop {stop:g}]

TWO FILES, ONE MODEL

This archive holds no binary. The model is {template}.fmu — one compiled template shared by
every model of this structure — plus the parameter values in {name}_params.json. Download the
template once from the record page and keep it next to this script (or point --fmu at it).

Why: the template FMU is ~0.46 MB and identical for hundreds of models; shipping one per
model meant 566 MB of near-identical binaries. Applying the parameters at run time gives a
result identical to a model-specific FMU — verified pointwise, not approximately.

WHY THE STEP IS SMALL

The dose is a RECTANGULAR PULSE one second wide inside a {hours:g}-hour simulation. The FMU
embeds CVODE but steps on an equidistant grid with root finding OFF, so a communication step
wider than the pulse integrates it for longer than it lasts and delivers too much drug —
89x too high at 176 s, 2.1x at 1 s, ~1% at 0.02 s. The step is an ACCURACY setting; the run
checks its own peaks and says FAIL if the step was too wide.
"""
import argparse
import re
import json
import json
import os
import numpy as np
from fmpy import extract, read_model_description
from fmpy.fmi2 import FMU2Slave, fmi2OK

NAME = "{name}"
TEMPLATE = "{template}"
OBSERVABLES = {obs!r}
REFERENCE = {ref!r}          # peak values from the authored Modelica model
STOP, STEP, EVERY = {stop:g}, {step!r}, {every}

ap = argparse.ArgumentParser()
ap.add_argument("--fmu", default=None, help=f"path to {{TEMPLATE}}.fmu (default: alongside this script)")
ap.add_argument("--step", type=float, default=STEP, help="communication step (s)")
ap.add_argument("--record-every", type=int, default=EVERY, help="keep every Nth step")
ap.add_argument("--stop", type=float, default=STOP, help="stop time (s)")
args = ap.parse_args()

here = os.path.dirname(os.path.abspath(__file__))
fmu_path = args.fmu or os.path.join(here, TEMPLATE + ".fmu")
if not os.path.isfile(fmu_path):
    raise SystemExit(
        f"{{TEMPLATE}}.fmu not found at {{fmu_path}}.\\n"
        f"It is a separate download — the 'generic FMU' link on this model's page — "
        f"because one template serves every model of this structure. "
        f"Put it beside this script, or pass --fmu PATH.")

with open(os.path.join(here, NAME + "_params.json"), encoding="utf-8") as fh:
    params = json.load(fh)["parameters"]

md = read_model_description(fmu_path)
vrs = {{v.name: v.valueReference for v in md.modelVariables}}
types = {{v.name: v.type for v in md.modelVariables}}
unknown = sorted(set(params) - set(vrs))
if unknown:
    raise SystemExit(f"{{TEMPLATE}}.fmu has no parameter(s) {{unknown}} — wrong template?")

tmp = extract(fmu_path)
fmu = FMU2Slave(guid=md.guid, unzipDirectory=tmp,
                modelIdentifier=md.coSimulation.modelIdentifier, instanceName=NAME)
fmu.instantiate()
# Parameters are set in the SETUP phase, before initialization: they are variability="fixed",
# so this is the only window in which the FMU accepts them.
fmu.setupExperiment(startTime=0.0, stopTime=args.stop)
# Split by DECLARED type. adminCount is an Integer parameter, and setReal on an Integer is
# rejected by the FMU — the run then aborts on its first step and writes an empty result.
_by_type = {{"Real": ([], []), "Integer": ([], []), "Boolean": ([], [])}}
for _k, _v in params.items():
    _t = types.get(_k, "Real")
    _refs, _vals = _by_type.get(_t, _by_type["Real"])
    _refs.append(vrs[_k])
    _vals.append(bool(_v) if _t == "Boolean" else int(_v) if _t == "Integer" else float(_v))
if _by_type["Real"][0]:
    fmu.setReal(*_by_type["Real"])
if _by_type["Integer"][0]:
    fmu.setInteger(*_by_type["Integer"])
if _by_type["Boolean"][0]:
    fmu.setBoolean(*_by_type["Boolean"])
fmu.enterInitializationMode()
fmu.exitInitializationMode()

obs_vrs = [vrs[o] for o in OBSERVABLES if o in vrs]
obs_names = [o for o in OBSERVABLES if o in vrs]
t, rows, k, failures = 0.0, [], 0, 0
while t < args.stop - 1e-9:
    h = min(args.step, args.stop - t)
    # fmpy RAISES on a real error and returns None on success in current versions, so a
    # plain `!= fmi2OK` treats every good step as a failure — which ends the loop at t=0 and
    # writes an empty result.
    st = fmu.doStep(currentCommunicationPoint=t, communicationStepSize=h)
    if st is not None and st != fmi2OK:
        failures += 1
    t += h
    k += 1
    if k % args.record_every == 0 or t >= args.stop - 1e-9:
        rows.append([t] + list(fmu.getReal(obs_vrs)))
fmu.terminate(); fmu.freeInstance()
if failures:
    print(f"warning: {{failures}} solver step(s) reported a non-OK status")

data = np.array(rows)
np.savetxt(NAME + ".csv", data, delimiter=",", header=",".join(["time"] + obs_names), comments="")
print(f"wrote {{NAME}}.csv ({{len(data)}} rows, step {{args.step}} s)")

print("peak check against the authored Modelica model:")
ok = True
for i, name in enumerate(obs_names, start=1):
    ref = REFERENCE.get(name)
    if ref is None:
        continue
    got = float(data[:, i].max())
    dev = abs(got - ref) / ref * 100 if ref else 0.0
    flag = "ok" if dev <= 5 else "FAIL — widen? no: narrow --step"
    ok = ok and dev <= 5
    print(f"  {{name:30s}} {{got:.6g}} vs {{ref:.6g}}   {{dev:.1f}}%  {{flag}}")
if not ok:
    print("a FAIL here means the communication step was too wide, not that the model is wrong")

try:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    for i, name in enumerate(obs_names, start=1):
        plt.plot(data[:, 0] / 3600.0, data[:, i], label=name)
    plt.xlabel("time (h)"); plt.ylabel("concentration"); plt.legend(); plt.tight_layout()
    plt.savefig(NAME + ".png", dpi=120)
    print(f"wrote {{NAME}}.png")
except ImportError:
    pass
'''


# TK_Retention outputs → the simulator's y axis (factor = SI per display unit)
_TK_Y_AXIS = {
    "retainedFraction": {"label": "retained fraction of the intake", "display_unit": "%",
                         "factor": 0.01},
    "burden": {"label": "whole-body burden", "display_unit": "mg", "factor": 1e-6},
    "specificBurden": {"label": "burden per body mass", "display_unit": "mg/kg",
                       "factor": 1e-6},
}


def write_param_payload(drug_dir: Path, model_id: str) -> Path | None:
    """Write the parameter half of the two-file FMI download for one model.

    models/fmu_params/{id}_params.json  the values, the template they belong to, the
                                        reference peaks the driver checks itself against
    models/fmu_params/run_{id}.py       loads the shared template FMU and applies them

    Returns the json path, or None when the model does not extend a generic template
    (PK_General_Linear keeps a full per-model FMU — see TEMPLATES).
    """
    mo = drug_dir / "models" / "modelica" / f"{model_id}.mo"
    is_pd = False
    if not mo.is_file():
        mo = drug_dir / "models" / "modelica" / "pd" / f"{model_id}.mo"      # PD4b: sweeps
        is_pd = mo.is_file()
    if not mo.is_file():
        return None
    template = model_template(mo)
    if not template:
        return None
    params = model_parameters(mo)
    if not params:
        return None

    out = drug_dir / "models" / "fmu_params"
    out.mkdir(parents=True, exist_ok=True)
    if is_pd:
        obs, ref, stop, axis, units = _pd_reference(mo, params)
        # y axis: the response in the record's own unit (E0's, else Emax's, else the response
        # unit with factor 1 — a count or a score is already what it is)
        yu = units.get("E0") if (units.get("E0") or {}).get("display_unit") else units.get("Emax") or {}
        lab = pd_labels(drug_dir, mo)
        # axis labels say what was extracted; x_axis.variable stays the simulator's sweep flag
        if lab.get("x_label"):
            axis = {**axis, "label": lab["x_label"]}
        y_axis = {"label": lab.get("y_label") or "response",
                  "display_unit": yu.get("display_unit") or units.get("response_unit") or "",
                  "factor": (yu.get("factor") or 1.0) if not yu.get("display_only", True) else 1.0}
        payload = {
            "model_id": model_id,
            "template": template,
            "template_fmu": f"{template}.fmu",
            "parameters": params,
            "observables": list(obs),
            "reference_points": ref,          # {exposure (SI): response} — the closed form
            "reference_peaks": {},            # a curve has no peak; kept for the driver's shape
            "stop_time": stop,
            "x_axis": axis,                   # time IS the swept exposure in this FMU
            "y_axis": y_axis,
            **{k: lab[k] for k in ("title", "subtitle") if k in lab},   # in the paper's own term
            "units": units,                   # per parameter: si_unit / display_unit / factor
            "note": ("Values for the shared {t}.fmu. A sweep is a static map: simulated time "
                     "is the exposure (exposure = exposure_per_s * time), so plot `response` "
                     "against `exposure`, not time. reference_points are the record's own "
                     "algebra at exposure 0, EC50 and the end of the sweep.").format(t=template),
        }
    else:
        obs, ref, stop, tpeak = _reference(drug_dir, model_id)
        payload = {
            "model_id": model_id,
            "template": template,
            "template_fmu": f"{template}.fmu",
            "parameters": params,
            "observables": list(obs),
            "reference_peaks": ref,
            "reference_peak_times": tpeak,   # when each peak occurs — a shorter run cannot check it
            **({"observable_labels": _labels} if (_labels := _output_labels(drug_dir, model_id))
               else {}),
            **({"molar_masses": _mm} if (_mm := molar_masses(params, obs)) else {}),
            **({"dose_source": _ds} if (_ds := _sim_field(drug_dir, model_id, "dose_source"))
               else {}),
            **({"review_status": _rs} if (_rs := _sim_field(drug_dir, model_id, "build_status"))
               else {}),
            **({"paper_doses_mg": _pd,
                "paper_doses_kind": _sim_field(drug_dir, model_id, "paper_doses_kind") or "discrete"}
               if (_pd := _sim_field(drug_dir, model_id, "paper_doses_mg")) else {}),
            "stop_time": stop,
            "note": ("Values for the shared {t}.fmu. Vd/Vdp appear as VdPerKg/VdpPerKg because "
                     "the template computes the absolute volume from body weight and FMI cannot "
                     "set a calculated parameter.").format(t=template),
        }
        # A retention function's output is not a concentration: the simulator would otherwise
        # show the retained fraction 0.99 as "990 mg/L". y_axis names what it is, in the
        # sweeps' convention (factor = SI per display unit); dbs-fmusim reads it for a time
        # course too.
        if template.startswith("TK_Retention") and obs and obs[0] in _TK_Y_AXIS:
            payload["y_axis"] = dict(_TK_Y_AXIS[obs[0]])
            payload["title"] = "Body burden simulated by the retention function"
        # A paper that states a gene's effect on this model (CYP2C19 phenotype on Jung_2024's
        # fm): the parameters per phenotype, for the simulator's phenotype select, and the
        # inherited PGx model beside it (pk.engineer_pgx).
        try:
            from pharmacolib import paths
            from pharmacolib.pk import engineer_pgx
            block = engineer_pgx.pgx_block(paths.entity_name(drug_dir), drug_dir, model_id, params)
        except Exception as ex:                    # never cost the PK payload itself
            block = None
            print(f"[fmu] {model_id}: PGx scenarios not built ({type(ex).__name__}: {ex})")
        if block:
            payload["pgx"] = block
            name, mo_text = engineer_pgx.render_pgx_mo(model_id, {**block, "_published": params})
            pgx_dir = drug_dir / "models" / "modelica" / "pgx"
            pgx_dir.mkdir(parents=True, exist_ok=True)
            (pgx_dir / f"{name}.mo").write_text(mo_text, encoding="utf-8")
    jf = out / f"{model_id}_params.json"
    jf.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    (out / f"run_{model_id}.py").write_text(PARAM_DRIVER.format(
        name=model_id, template=template, obs=obs, ref=ref, stop=stop,
        hours=stop / 3600.0, step=DEFAULT_STEP, every=DEFAULT_RECORD_EVERY), encoding="utf-8")
    return jf


_MOLAR_PARAM = {"C_central": "MW", "central.C": "MW", "C_M1": "MW_m1", "C_M2": "MW_m2"}


def molar_masses(params: dict, observables) -> dict:
    """{observable: kg/mol} for the observables whose molecule has a molar mass — the model's
    own MM (mammillary templates) or MW / MW_m1 / MW_m2 (PK_3M_*). The simulator divides a
    mass concentration (kg/m3) by it to show mol/m3; an observable without one stays
    mass-only. 0 is the templates' 'not supplied'."""
    out = {}
    for o in observables:
        v = params.get(_MOLAR_PARAM.get(o, "")) if "MW" in params else params.get("MM")
        if isinstance(v, (int, float)) and v > 0:
            out[o] = float(v)
    return out


def _sim_field(drug_dir: Path, model_id: str, key: str):
    """One field of the engineer's recorded simulation (sim/<model_id>.json), or None."""
    import json
    try:
        return json.loads((drug_dir / "sim" / f"{model_id}.json").read_text(encoding="utf-8")).get(key)
    except (OSError, ValueError):
        return None


def _output_labels(drug_dir: Path, model_id: str) -> dict:
    """{observable: molecule name} for a parent–metabolite model (the simulator's legend)."""
    import json
    try:
        d = json.loads((drug_dir / "sim" / f"{model_id}.json").read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return {}
    return d.get("output_labels") or {}


# The relation a PD chart shows, named as the paper names it. A dose-driven model is a
# dose–response whatever the paper calls it; a concentration-driven one takes the paper's most
# frequent term among these, else 'Exposure–response'.
_PD_RELATIONS = (
    ("Exposure–response", r"exposure[\s\-‐–—]*response"),
    ("Concentration–response", r"concentration[\s\-‐–—]*response"),
    ("Concentration–effect", r"concentration[\s\-‐–—]*effect"),
)
_DOSE_DRIVERS = {"dose_only", "dose"}


def _paper_text(drug_dir: Path, stem: str) -> str:
    for f in (drug_dir / "extracted" / f"{stem}_extracted.txt",
              drug_dir / "extracted" / f"{stem}_extracted.tei.xml"):
        if f.is_file():
            try:
                return re.sub(r"<[^>]+>", " ", f.read_text(encoding="utf-8", errors="replace"))
            except OSError:
                pass
    return ""


def pd_labels(drug_dir: Path, mo: Path) -> dict:
    """{title, subtitle, x_label, y_label} for a PD sweep's chart, from the engineer's
    deviation report beside the model (driver kind + compound, response) and the paper's own
    wording: x is what drives the response as extracted ('clopidogrel H4 concentration',
    'dose'), y the extracted response ('P2Y12 reaction unit (PRU)'). {} when the report is
    missing — the simulator then keeps its generic PD title and axes."""
    try:
        d = json.loads(mo.with_suffix(".deviation.json").read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return {}
    drv = d.get("driver") or {}
    resp = d.get("response") or {}
    stem = str(d.get("record") or "").split("::")[0]
    if str(drv.get("kind") or "") in _DOSE_DRIVERS:
        rel, x = "Dose–response", "dose"
    else:
        text = _paper_text(drug_dir, stem).lower() if stem else ""
        counts = [(len(re.findall(rx, text)), i) for i, (_, rx) in enumerate(_PD_RELATIONS)]
        n, i = max(counts, key=lambda c: (c[0], -c[1])) if counts else (0, 0)
        rel = _PD_RELATIONS[i][0] if n else "Exposure–response"
        comp = str(drv.get("compound") or "").replace("_", " ").strip()
        x = f"{comp} concentration" if comp else "concentration"
    name, ab = str(resp.get("name") or "").strip(), str(resp.get("abbrev") or "").strip()
    who = f"{name} ({ab})" if name and ab and ab.lower() != name.lower() else (name or ab or "response")
    return {"title": f"{rel} simulated by the PD model", "subtitle": f"{who} against {x}",
            "x_label": x, "y_label": who}


def pd_title(drug_dir: Path, mo: Path) -> dict:
    """{title, subtitle} of pd_labels — the payload's top-level chart heading."""
    lab = pd_labels(drug_dir, mo)
    return {k: lab[k] for k in ("title", "subtitle") if k in lab}


def _pd_reference(mo: Path, params: dict) -> tuple:
    """(observables, {exposure: response}, stop_time, x_axis, units) for a PD sweep model from the
    engineer's .deviation.json beside it (pk.engineer_pd check_points: at 0, EC50, ∞) and
    the model's own experiment annotation. The ∞ point is evaluated at the sweep's end."""
    obs = ["response"]
    stop = 1000.0
    text = mo.read_text(encoding="utf-8", errors="replace")
    m = re.search(r"StopTime\s*=\s*([-\d.eE+]+)", text)
    if m:
        stop = float(m.group(1))
    axis = {"variable": "exposure", "per_s": params.get("exposure_per_s", 1.0),
            "display_unit": "", "factor": 1.0}
    ref: dict = {}
    units: dict = {}
    dev = mo.with_suffix(".deviation.json")
    if dev.is_file():
        try:
            d = json.loads(dev.read_text(encoding="utf-8"))
        except (OSError, ValueError):
            d = {}
        cp = d.get("check_points") or {}
        ec50 = (d.get("parameters") or {}).get("EC50")
        units = dict(d.get("units") or {})
        units["response_unit"] = ((d.get("response") or {}).get("unit")) or ""
        exp_u = (units.get("exposure") or {})
        axis["display_unit"] = exp_u.get("display_unit") or ""
        axis["factor"] = exp_u.get("factor") or 1.0
        if "at_0" in cp:
            ref["0"] = cp["at_0"]
        if ec50 is not None and "at_EC50" in cp:
            ref[repr(float(ec50))] = cp["at_EC50"]
        if "per_exposure_unit" in cp:            # a line: response at one display unit
            ref[repr(float(axis["factor"]))] = (cp.get("at_0") or 0.0) + cp["per_exposure_unit"] * axis["factor"]
    return obs, ref, stop, axis, units


def payload_source(drug_dir: Path, model_id: str) -> Path | None:
    """The .mo a model's payload is read from (models/modelica/ or, for a PD sweep, pd/)."""
    for mo in (drug_dir / "models" / "modelica" / f"{model_id}.mo",
               drug_dir / "models" / "modelica" / "pd" / f"{model_id}.mo"):
        if mo.is_file():
            return mo
    return None


def payload_is_stale(drug_dir: Path, model_id: str) -> bool:
    """True when the model's payload exists but does not carry its current .mo's template and
    parameter values. A payload is a COPY of them, and a .mo re-emitted without its payload left
    the simulator, the FMI download and the consistency check on the old values (amifampridine
    Thakkar_2017: dose 40 mg, not the model's 5 mg; 16 PD sweeps). Values, not a file hash: the
    .mo's Documentation is rewritten by other steps (the drug-about block) without changing the
    model. False without either file."""
    jf = drug_dir / "models" / "fmu_params" / f"{model_id}_params.json"
    mo = payload_source(drug_dir, model_id)
    if mo is None or not jf.is_file():
        return False
    try:
        payload = json.loads(jf.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return True
    if payload.get("template") != model_template(mo):
        return True
    want, have = model_parameters(mo) or {}, payload.get("parameters") or {}
    if set(want) != set(have):
        return True
    for k, v in want.items():
        h = have[k]
        if isinstance(v, (int, float)) and isinstance(h, (int, float)):
            if abs(float(v) - float(h)) > 1e-12 * max(abs(float(v)), abs(float(h)), 1e-300):
                return True
        elif v != h:
            return True
    return False


def _prune_stale_payloads(drug_dir: Path, live: set[str]) -> int:
    """Remove the payload (and its driver) of a model that no longer gets one: the model was
    rebuilt on a template without a shared FMU, or is gone. Left in place, the old file kept
    describing another model — acenocoumarol Delavenne_2009 became PK_General_Linear and its
    PK_1C_enteral payload stayed, so the simulator and the library check read peaks that were
    not this model's."""
    pdir = drug_dir / "models" / "fmu_params"
    n = 0
    for p in sorted(pdir.glob("*_params.json")) if pdir.is_dir() else []:
        mid = p.name[:-len("_params.json")]
        if mid in live:
            continue
        for stale in (p, pdir / f"run_{mid}.py"):
            if stale.is_file():
                stale.unlink()
        n += 1
    return n


def write_payloads(drug: str, drug_dir: Path) -> dict:
    """Write the parameter payload for every generic-template model of one entity — the PK
    models in models/modelica/ and the PD sweeps in models/modelica/pd/ (PD4b)."""
    mdir = drug_dir / "models" / "modelica"
    st = {"written": 0, "full_fmu": 0, "pd_written": 0, "pd_no_template": 0}
    if not mdir.is_dir():
        return st
    live: set[str] = set()                      # models that have a payload after this pass
    for mo in sorted(mdir.glob("*.mo")):
        if write_param_payload(drug_dir, mo.stem):
            st["written"] += 1
            live.add(mo.stem)
        else:
            st["full_fmu"] += 1
    for mo in sorted((mdir / "pd").glob("*.mo")) if (mdir / "pd").is_dir() else []:
        if write_param_payload(drug_dir, mo.stem):
            st["pd_written"] += 1
            live.add(mo.stem)
        else:
            st["pd_no_template"] += 1           # extends the partial (turnover I–III, a line)
    # Payloads this pass does not write but must keep: a hand-authored exemplar's (written by
    # export.curated, its .mo is in models/curated/) and a PGx model's own payload (a curated
    # PGx scenario, engineer_pgx.write_curated_pgx_payload). Pruned as stale, clopidogrel lost
    # Clopidogrel_Jung2024_params.json and with it the web simulator and the PGx scenarios.
    from pharmacolib import paths
    from pharmacolib.pk.bundle import curated_ids
    live |= set(curated_ids(paths.entity_name(drug_dir)))
    pgx = mdir / "pgx"
    live |= {mo.stem for mo in pgx.glob("*_PGx_*.mo")} if pgx.is_dir() else set()
    st["stale_removed"] = _prune_stale_payloads(drug_dir, live)
    return st


if __name__ == "__main__":
    raise SystemExit(main())
