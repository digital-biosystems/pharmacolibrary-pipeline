#!/usr/bin/env python3
"""
export/pharmacolibrary_check.py — release check of the Pharmacolibrary Modelica library with
OpenModelica: does it load, does every model check, and does each exported PK model reproduce
the peaks the pipeline's own simulation gave.

  load      loadFile(Pharmacolibrary/package.mo) with MSL 4.0.0 — a syntax error or a
            package.order that names a missing class fails here, for the whole library.
  check     checkModel of every class file under Drugs (not Substances), NonDrugs and every
            non-package class of Examples (--also DevModels adds a package, reported apart:
            it never fails the run).
  simulate  every PK model of Resources/Models/index.csv whose KB payload
            (models/fmu_params/{model}_params.json) carries reference_peaks: simulated to the
            payload's stop time, the maximum of each observable compared with the reference.
            The reference comes from the engineer's FMU run of the template with the record's
            parameters, so a deviation means the exported class no longer is that model
            (a parameter lost on the way, a changed template, a Substances molar mass).

omc runs in a Docker image (--omc-docker, env PK_OMC_DOCKER) or, with --omc-docker none, from
PATH. Simulation compiles each model, so it is split over --jobs containers.

Writes {work}/report.tsv (kind, class, verdict, detail) and prints a summary; exit status 1
when the library does not load, a class fails its check, or a model deviates by more than
--tolerance (default 2 %) or does not simulate.

    python -m pharmacolib.export.pharmacolibrary_check --lib ~/Projects/Pharmacolibrary --work /tmp/libcheck
    python -m pharmacolib.export.pharmacolibrary_check --lib ~/Projects/Pharmacolibrary --work /tmp/libcheck --no-simulate --also DevModels
"""
from __future__ import annotations

import argparse
import csv
import json
import os
import re
import shutil
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from pharmacolib import paths
from pharmacolib.export import pharmacolibrary_models as pm

DEFAULT_IMAGE = "openmodelica/openmodelica:v1.26.3-gui"
_HEAD = 'loadModel(Modelica,{"4.0.0"});getErrorString();\n'


def run_omc(script: Path, work: Path, lib_root: Path, image: str | None, timeout: int) -> str:
    """Run *script* with omc in *work*; returns stdout+stderr."""
    if image:
        cmd = [shutil.which("docker") or "docker", "run", "--rm",
               "--user", f"{os.getuid()}:{os.getgid()}", "-e", f"HOME={Path.home()}", "-w", str(work)]
        mounts = {script.parent: True, lib_root: True, work: False}     # work last: it may hold the script
        om_home = Path.home() / ".openmodelica"
        if om_home.is_dir():
            mounts[om_home] = True
        for src, ro in mounts.items():
            cmd += ["--mount", f"type=bind,src={src},dst={src}" + (",readonly" if ro else "")]
        cmd += [image, "omc", str(script)]
    else:
        cmd = ["omc", str(script)]
    try:
        r = subprocess.run(cmd, capture_output=True, text=True, timeout=timeout, cwd=work)
    except subprocess.TimeoutExpired as e:
        return (e.stdout or "") + f"\nTIMEOUT after {timeout} s\n" if isinstance(e.stdout, str) else f"TIMEOUT after {timeout} s\n"
    return r.stdout + r.stderr


def _load_line(lib_root: Path) -> str:
    return f'loadFile("{lib_root}/Pharmacolibrary/package.mo");print("LOAD " + getErrorString() + "\\n");\n'


def file_classes(lib_root: Path, top: str) -> list[str]:
    """One class per stored file under *top* (package.mo and Drugs.Substances left out)."""
    out = []
    for f in sorted((lib_root / "Pharmacolibrary" / top).rglob("*.mo")):
        if f.name == "package.mo" or "Substances" in f.parts:
            continue
        out.append(pm.modelica_path(lib_root, f))
    return out


def listed_classes(lib_root: Path, pkg: str, work: Path, image, timeout: int) -> tuple[bool, str, list[str]]:
    """(loaded, load errors, leaf classes of Pharmacolibrary.<pkg>) — a package such as Examples
    holds classes nested in one file, so its classes are asked from omc, not read from files."""
    s = work / f"list_{pkg}.mos"
    s.write_text(_HEAD + _load_line(lib_root)
                 + f'print("CLASSES\\n");getClassNames(Pharmacolibrary.{pkg}, recursive=true, qualified=true);\n',
                 encoding="utf-8")
    out = run_omc(s, work, lib_root, image, timeout)
    m = re.search(r"LOAD (.*?)\nCLASSES", out, re.S)
    err = (m.group(1) if m else out).strip()
    loaded = bool(m) and "Error" not in err
    names = re.findall(rf"Pharmacolibrary\.{pkg}\.[\w.]+", out.split("CLASSES", 1)[-1])
    leaves = [n for n in names if not any(o.startswith(n + ".") for o in names)]
    return loaded, err, leaves


def check_classes(lib_root: Path, names: list[str], work: Path, image, timeout: int, tag: str) -> dict[str, str]:
    """{class → '' when checkModel succeeded, else the first error line}."""
    s = work / f"check_{tag}.mos"
    s.write_text(_HEAD + _load_line(lib_root)
                 + "".join(f'print("\\n## {n}\\n");checkModel({n});getErrorString();\n' for n in names),
                 encoding="utf-8")
    out = run_omc(s, work, lib_root, image, timeout)
    (work / f"check_{tag}.out").write_text(out, encoding="utf-8")
    res = {n: "not reached (omc stopped)" for n in names}
    for sec in re.split(r"\n## ", out)[1:]:
        n, _, body = sec.partition("\n")
        if n.strip() not in res:
            continue
        if "completed successfully" in body:
            res[n.strip()] = ""
        else:
            e = re.findall(r"Error: ([^\n]*)", body)
            res[n.strip()] = (e[0] if e else " ".join(body.split())[:200]) or "check failed"
    return res


def payload(entity: str, mid: str) -> dict:
    d = (paths.find_toxin_dir(entity) if entity.startswith("toxin_") else paths.find_drug_dir(entity))
    f = Path(d) / "models" / "fmu_params" / f"{mid}_params.json" if d else None
    try:
        return json.loads(f.read_text(encoding="utf-8")) if f and f.is_file() else {}
    except (OSError, ValueError):
        return {}


def sim_targets(lib_root: Path) -> tuple[list[dict], int, list[str]]:
    """PK models of the index with reference peaks; how many PK models have none; and the
    models whose payload is of another template than the class (a payload left behind when the
    model was rebuilt on another template: acenocoumarol Delavenne_2009, PK_General_Linear with
    a PK_1C_enteral payload) — its peaks are not this model's, so it is not compared."""
    idx = lib_root / "Pharmacolibrary" / pm.INDEX_REL
    out, none, stale = [], 0, []
    with idx.open(encoding="utf-8", newline="") as fh:
        for r in csv.DictReader(fh):
            if r["kind"] != "pk":
                continue
            mid = r["model"].split(".")[-1]
            p = payload(r["entity"], mid)
            ref = {k: v for k, v in (p.get("reference_peaks") or {}).items() if v}
            if not ref:
                none += 1
                continue
            if re.sub(r"_\d+$", "", str(p.get("template") or "")) != r["template"]:
                stale.append(f"{r['model']} (class {r['template']}, payload {p.get('template')})")
                continue
            out.append({"model": r["model"], "mid": mid, "ref": ref,
                        "tpeak": p.get("reference_peak_times") or {},
                        "stop": float(p.get("stop_time") or 86400)})
    return out, none, stale


def value_at_peak(rows: list[dict], col: str, t_peak) -> float:
    """The observable where the reference has its peak: interpolated at the reference's peak
    time when the payload gives one, else the maximum. The maximum alone depends on the output
    grid — a retention function with a 318 s half-life (alteplase) 'peaks' 10 % higher on a
    43 s grid than on the reference's 173 s grid, with identical parameters."""
    if t_peak is None or "time" not in rows[0]:
        return max(float(x[col]) for x in rows)
    tp = float(t_peak)
    prev = None
    for x in rows:
        cur = (float(x["time"]), float(x[col]))
        if cur[0] >= tp:
            if prev is None or cur[0] == prev[0]:
                return cur[1]
            return prev[1] + (cur[1] - prev[1]) * (tp - prev[0]) / (cur[0] - prev[0])
        prev = cur
    return prev[1] if prev else float("nan")


def simulate_chunk(lib_root: Path, chunk: list[dict], work: Path, image, timeout: int) -> dict[str, tuple[str, str]]:
    """{class → (verdict, detail)}: verdict 'ok' / 'deviates' / 'sim-fail'; detail = worst
    relative deviation, or the reason."""
    work.mkdir(parents=True, exist_ok=True)
    lines = [_HEAD, _load_line(lib_root)]
    for t in chunk:
        # a regular expression inside a Modelica string: the backslash is doubled
        flt = "|".join(re.escape(k) for k in t["ref"]).replace("\\", "\\\\")
        lines.append(f'print("\\n## {t["model"]}\\n");simulate({t["model"]}, stopTime={t["stop"]!r}, '
                     f'numberOfIntervals=2000, outputFormat="csv", fileNamePrefix="{t["mid"]}", '
                     f'variableFilter="{flt}");getErrorString();\n')
    s = work / "sim.mos"
    s.write_text("".join(lines), encoding="utf-8")
    out = run_omc(s, work, lib_root, image, timeout * max(len(chunk), 1))
    (work / "sim.out").write_text(out, encoding="utf-8")
    res = {}
    for t in chunk:
        f = work / f"{t['mid']}_res.csv"
        if not f.is_file():
            sec = out.split(f"## {t['model']}\n", 1)
            e = re.findall(r"Error: ([^\n]*)", sec[1].split("\n## ", 1)[0]) if len(sec) > 1 else []
            res[t["model"]] = ("sim-fail", (e[0] if e else "no result file")[:300])
            continue
        with f.open(newline="", encoding="utf-8") as fh:
            rows = list(csv.DictReader(fh))
        worst, miss = 0.0, []
        for obs, pk in t["ref"].items():
            col = obs if rows and obs in rows[0] else None
            if col is None:
                miss.append(obs)
                continue
            worst = max(worst, abs(value_at_peak(rows, col, t["tpeak"].get(obs)) - pk) / abs(pk))
        if miss and len(miss) == len(t["ref"]):
            res[t["model"]] = ("sim-fail", f"observable(s) not in the result: {', '.join(miss)}")
        else:
            res[t["model"]] = ("", f"{worst:.6f}" + (f" (not in result: {', '.join(miss)})" if miss else ""))
    for junk in work.iterdir():                 # generated C, objects, executables
        if junk.name not in ("sim.mos", "sim.out") and not junk.name.endswith("_res.csv"):
            junk.unlink() if junk.is_file() else shutil.rmtree(junk, ignore_errors=True)
    return res


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--lib", required=True, help="Pharmacolibrary repository root")
    ap.add_argument("--work", required=True, help="scratch directory for scripts, results and the report")
    ap.add_argument("--omc-docker", default=os.environ.get("PK_OMC_DOCKER") or DEFAULT_IMAGE,
                    help=f"Docker image with omc (default {DEFAULT_IMAGE}); 'none' = omc from PATH")
    ap.add_argument("--also", action="append", default=[], help="another package to check, report only (DevModels)")
    ap.add_argument("--no-simulate", action="store_true")
    ap.add_argument("--no-check", action="store_true", help="skip checkModel (load and simulate only)")
    ap.add_argument("--jobs", type=int, default=max(1, (os.cpu_count() or 2) // 2))
    ap.add_argument("--tolerance", type=float, default=0.02, help="largest accepted relative peak deviation")
    ap.add_argument("--limit", type=int, default=0, help="simulate at most N models (0 = all)")
    ap.add_argument("--timeout", type=int, default=600, help="s per model simulated; the checks get 20x")
    a = ap.parse_args()
    lib_root = Path(a.lib).expanduser().resolve()
    work = Path(a.work).expanduser().resolve()
    work.mkdir(parents=True, exist_ok=True)
    image = None if a.omc_docker == "none" else a.omc_docker
    rows: list[tuple[str, str, str, str]] = []

    loaded, err, examples = listed_classes(lib_root, "Examples", work, image, a.timeout)
    print(f"load: {'ok' if loaded else 'FAILED'}" + (f"\n{err[:2000]}" if not loaded else ""), flush=True)
    if not loaded:
        return 1
    names = examples + file_classes(lib_root, "Drugs") + file_classes(lib_root, "NonDrugs")
    res = {} if a.no_check else check_classes(lib_root, names, work, image, a.timeout * 20, "library")
    bad = {n: e for n, e in res.items() if e}
    rows += [("check", n, "fail" if e else "ok", e) for n, e in res.items()]
    print("check: skipped" if a.no_check else f"check: {len(res) - len(bad)}/{len(res)} ok", flush=True)
    for n, e in bad.items():
        print(f"  FAIL {n}: {e[:200]}")
    for pkg in a.also:
        _, _, extra = listed_classes(lib_root, pkg, work, image, a.timeout)
        r2 = check_classes(lib_root, extra, work, image, a.timeout * 20, pkg)
        b2 = {n: e for n, e in r2.items() if e}
        rows += [(f"check-{pkg}", n, "fail" if e else "ok", e) for n, e in r2.items()]
        print(f"check {pkg} (report only): {len(r2) - len(b2)}/{len(r2)} ok", flush=True)
        for n, e in b2.items():
            print(f"  fail {n}: {e[:160]}")

    sim_bad = 0
    if not a.no_simulate:
        targets, none, stale = sim_targets(lib_root)
        for s_ in stale:
            rows.append(("simulate", s_.split(" ")[0], "stale-payload", s_.split(" ", 1)[1]))
            print(f"  stale payload, not compared: {s_}")
        if a.limit:
            targets = targets[:a.limit]
        jobs = max(1, min(a.jobs, len(targets)))
        chunks = [targets[i::jobs] for i in range(jobs)]
        print(f"simulate: {len(targets)} PK model(s) with reference peaks in {jobs} job(s); "
              f"{none} PK model(s) have none", flush=True)
        sims: dict[str, tuple[str, str]] = {}
        with ThreadPoolExecutor(max_workers=jobs) as ex:
            for r in ex.map(lambda ic: simulate_chunk(lib_root, ic[1], work / f"sim_{ic[0]:02d}", image, a.timeout),
                            enumerate(chunks)):
                sims.update(r)
        n_ok = 0
        for n, (v, d) in sorted(sims.items()):
            if not v:
                dev = float(d.split()[0])
                v = "ok" if dev <= a.tolerance else "deviates"
            n_ok += v == "ok"
            rows.append(("simulate", n, v, d))
            if v != "ok":
                sim_bad += 1
                print(f"  {v} {n}: {d[:200]}")
        print(f"simulate: {n_ok}/{len(sims)} within {a.tolerance:.0%} of the reference peaks", flush=True)

    with (work / "report.tsv").open("w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["kind", "class", "verdict", "detail"])
        w.writerows(rows)
    print(f"report: {work / 'report.tsv'}")
    return 1 if (bad or sim_bad) else 0


if __name__ == "__main__":
    sys.exit(main())
