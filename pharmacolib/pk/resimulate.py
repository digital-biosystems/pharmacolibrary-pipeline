"""Re-simulate every emitted PK model against the CURRENT Pharmacolibrary, in place.

    python -m pharmacolib.pk.resimulate --source all --workers 4
    python -m pharmacolib.pk.resimulate --drug marstacimab
    python -m pharmacolib.pk.resimulate --source all --dry-run      # list, run nothing

WHY THIS EXISTS

sim/{model_id}.json is the engineer's reference: the curve, cmax/tmax/AUC, and — through
export.fmu._reference — the reference_peaks every FMU payload and the browser Simulation tab
check themselves against. It is computed once, when the engineer writes the model, against
whatever library was installed then. When the library changes, the models do not, but what
they MEAN does: 93676321b changed the per-kg volume defaults from 0.9 m3/kg (900 L/kg) to
0.0009, and 7b2ca8956 moved the enteral lag from the pulse to the dose schedule. A model that
leaves a volume or a lag at its default now simulates differently, and a template FMU rebuilt
on the new library disagrees with a reference simulated on the old one (marstacimab: 1.5e-3
against 1.75e-6).

This re-runs ONLY the simulation, with the same horizon and output variable the engineer
chose for that model (both read back from the existing sim file), so nothing about the model
changes except the library it is simulated against. No LLM, no extraction.

It writes a report — data/runs/resimulate-<date>.json — with the old and new cmax per model,
so the effect of a library change is measured, not assumed.
"""
from __future__ import annotations

import argparse
import json
import os
import sys
from concurrent.futures import ProcessPoolExecutor, as_completed
from datetime import datetime, timezone
from pathlib import Path

from pharmacolib import paths


def _jobs(dirs: list[Path]) -> list[dict]:
    """One job per emitted model that has both a .mo and a previous simulation."""
    jobs = []
    for d in dirs:
        mdir, sdir = d / "models" / "modelica", d / "sim"
        if not mdir.is_dir() or not sdir.is_dir():
            continue
        for mo in sorted(mdir.glob("*.mo")):
            sim = sdir / f"{mo.stem}.json"
            if not sim.is_file():
                continue
            try:
                old = json.loads(sim.read_text(encoding="utf-8"))
            except (OSError, ValueError):
                continue
            series = old.get("series") or {}
            pts = series.get("points") or []
            if not pts or not series.get("variable"):
                continue
            jobs.append({
                "mo": str(mo), "sim_dir": str(sdir), "model_id": mo.stem,
                "drug": old.get("drug") or paths.entity_name(d),
                "stem": old.get("stem") or "", "population": old.get("population") or "",
                "variable": series["variable"],
                "stop": float(max(float(p.get("x", 0)) for p in pts)),
                "old": old.get("derived_metrics") or {},
            })
    return jobs


def _run(job: dict) -> dict:
    """Simulate one model. Runs in a worker process: OpenModelica compiles into the cwd."""
    from pharmacolib.pk import engineer_agent as ea
    art = ea.ModelArtifacts(drug=job["drug"], stem=job["stem"],
                            population=job["population"], record={},
                            modelica_path=Path(job["mo"]))
    out = {"model_id": job["model_id"], "drug": job["drug"], "variable": job["variable"],
           "stop": job["stop"], "old_cmax": job["old"].get("cmax"),
           "old_tmax": job["old"].get("tmax")}
    try:
        p = ea.simulate_in_modelica(art, result_var=job["variable"], stop_time=job["stop"],
                                    sim_dir=Path(job["sim_dir"]))
        new = (json.loads(Path(p).read_text(encoding="utf-8")).get("derived_metrics") or {})
        out.update(new_cmax=new.get("cmax"), new_tmax=new.get("tmax"), ok=True)
    except Exception as e:                        # one model must not end a sweep of hundreds
        out.update(ok=False, error=f"{type(e).__name__}: {str(e)[-300:]}")
    return out


def _ratio(r: dict):
    a, b = r.get("old_cmax"), r.get("new_cmax")
    if isinstance(a, (int, float)) and isinstance(b, (int, float)) and a:
        return b / a
    return None


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--source", help="panel/group, or 'all'")
    ap.add_argument("--drug", help="one drug")
    ap.add_argument("--workers", type=int, default=4, help="parallel OpenModelica runs")
    ap.add_argument("--dry-run", action="store_true")
    ap.add_argument("--report", help="report path (default data/runs/resimulate-<date>.json)")
    ap.add_argument("--omc-docker", metavar="IMAGE",
                    help="simulate with omc in this OpenModelica Docker image (env PK_OMC_DOCKER)")
    a = ap.parse_args()
    if a.omc_docker:
        os.environ["PK_OMC_DOCKER"] = a.omc_docker
    if not (a.source or a.drug):
        ap.error("--source or --drug is required")
    from pharmacolib.pk.agent import slugify
    dirs = ([paths.find_drug_dir(slugify(a.drug))] if a.drug
            else paths.resolve_source_dirs(a.source))
    jobs = _jobs([d for d in dirs if d is not None])
    print(f"[resimulate] {len(jobs)} model(s) with a previous simulation", flush=True)
    if a.dry_run:
        for j in jobs:
            print(f"  {j['drug']}/{j['model_id']}  {j['variable']}  {j['stop'] / 3600:g} h")
        return 0

    results = []
    with ProcessPoolExecutor(max_workers=max(1, a.workers)) as pool:
        futs = {pool.submit(_run, j): j for j in jobs}
        for k, f in enumerate(as_completed(futs), start=1):
            r = f.result()
            results.append(r)
            q = _ratio(r)
            tag = ("FAILED " + r.get("error", "")[:120]) if not r["ok"] else (
                f"cmax x{q:.4g}" if q is not None else "no previous cmax")
            print(f"[resimulate] [{k}/{len(jobs)}] {r['drug']}/{r['model_id']}: {tag}",
                  flush=True)

    ok = [r for r in results if r["ok"]]
    changed = [r for r in ok if (_ratio(r) is not None and abs(_ratio(r) - 1) > 0.01)]
    summary = {"models": len(results), "ok": len(ok), "failed": len(results) - len(ok),
               "cmax_changed_gt_1pct": len(changed)}
    rep = Path(a.report) if a.report else (
        paths.REPO_ROOT / "data" / "runs"
        / f"resimulate-{datetime.now(timezone.utc):%Y%m%d-%H%M}.json")
    rep.parent.mkdir(parents=True, exist_ok=True)
    rep.write_text(json.dumps({"summary": summary, "results": sorted(
        results, key=lambda r: (r["drug"], r["model_id"]))}, indent=1) + "\n", encoding="utf-8")
    print(f"[resimulate] done: {summary} -> {rep}")
    return 0 if summary["failed"] == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
