#!/usr/bin/env python3
"""
scripts/fmu/resimulate.py — re-run the engineer's Modelica simulation for existing models
and refresh their FMU parameter payloads, without re-extracting or re-emitting anything.

    python scripts/fmu/resimulate.py --template enteral          # every *_enteral record
    python scripts/fmu/resimulate.py --drug abacavir
    python scripts/fmu/resimulate.py --template enteral --workers 4 --dry-run

WHY THIS EXISTS

The recorded curve (sim/<model_id>.json, with cmax/tmax/auc) is what the FMU driver, the
WebAssembly build and the reviewer check themselves against. When the Modelica LIBRARY
changes — the 2026-09-15 fix that made enteral models dose what the record says instead of
the partial's defaults — every one of those references is stale, but the extracted records
and the emitted .mo files are not. This re-simulates the .mo as it stands and rewrites the
payload (reference_peaks) from the new curve. The engineer's full pipeline would do the
same after re-emitting MATLAB/SBML/CellML bundles it has no reason to touch.
"""
from __future__ import annotations

import argparse
import json
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO))

from pharmacolib import paths                                       # noqa: E402


def targets(template: str | None, drug: str | None) -> list[tuple[Path, Path, dict]]:
    """(drug_dir, params.json, params) for every payload whose template matches."""
    dirs = [paths.find_drug_dir(drug)] if drug else list(paths.iter_drug_dirs())
    out = []
    for d in dirs:
        for pj in sorted((d / "models" / "fmu_params").glob("*_params.json")):
            try:
                p = json.loads(pj.read_text())
            except ValueError:
                continue
            if template and template.lower() not in (p.get("template") or "").lower():
                continue
            out.append((d, pj, p))
    return out


def resimulate_one(drug_dir: str, model_id: str, variable: str) -> tuple[str, str]:
    """Runs in a worker process: OMC simulate the model's .mo, rewrite sim/<id>.json."""
    from pharmacolib.pk.engineer_agent import ModelArtifacts, simulate_in_modelica
    from pharmacolib.export.fmu import libraries
    d = Path(drug_dir)
    mo = d / "models" / "modelica" / f"{model_id}.mo"
    if not mo.is_file():
        return model_id, "no .mo"
    sim = d / "sim" / f"{model_id}.json"
    meta = json.loads(sim.read_text()) if sim.is_file() else {}
    stem, pop = meta.get("stem"), meta.get("population")
    if not stem or not pop:
        return model_id, "sim json lacks stem/population"
    # The variable the engineer recorded, verbatim — the payload's observable is derived
    # from it, so this keeps the new curve on the same variable as the old one.
    variable = ((meta.get("series") or {}).get("variable")) or variable
    art = ModelArtifacts(drug=paths.entity_name(d), stem=stem, population=pop, record={},
                         modelica_path=mo)
    t0 = time.perf_counter()
    simulate_in_modelica(art, libraries=libraries(), result_var=variable or "C_central",
                         sim_dir=d / "sim", make_plot=True)
    return model_id, f"ok {time.perf_counter() - t0:.0f}s"


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--template", help="substring of the template name, e.g. enteral")
    ap.add_argument("--drug")
    ap.add_argument("--workers", type=int, default=3)
    ap.add_argument("--dry-run", action="store_true")
    args = ap.parse_args()

    jobs = targets(args.template, args.drug)
    print(f"[resim] {len(jobs)} model(s)" + (f" on template ~{args.template}" if args.template else ""))
    if args.dry_run:
        for d, pj, p in jobs[:10]:
            print("   ", p["model_id"], p["template"])
        return 0

    from pharmacolib.export.fmu import write_payloads
    ok = fail = 0
    touched: set[Path] = set()
    t0 = time.perf_counter()
    with ProcessPoolExecutor(max_workers=args.workers) as ex:
        futs = {ex.submit(resimulate_one, str(d), p["model_id"], "C_central"): (d, p)
                for d, pj, p in jobs}
        for i, f in enumerate(as_completed(futs), 1):
            d, p = futs[f]
            try:
                mid, msg = f.result()
            except Exception as e:
                mid, msg = p["model_id"], f"FAILED {type(e).__name__}: {e}"
            if msg.startswith("ok"):
                ok += 1
                touched.add(d)
            else:
                fail += 1
            print(f"[resim] {i}/{len(jobs)} {mid}: {msg}", flush=True)

    # Payloads are per drug; rewrite every drug that got a new curve.
    n = 0
    for d in sorted(touched):
        st = write_payloads(paths.entity_name(d), d)
        n += st["written"]
    print(f"[resim] done in {(time.perf_counter() - t0) / 60:.1f} min — "
          f"simulated={ok} failed={fail}, {n} payload(s) rewritten for {len(touched)} drug(s)")
    return 0 if not fail else 1


if __name__ == "__main__":
    raise SystemExit(main())
