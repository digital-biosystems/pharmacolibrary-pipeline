"""
pk/reviewer_pd.py — the reviewer for PD exposure-response sweep models (IMPROVEMENTS_2609 PD5).

A sweep is algebra, so its review is arithmetic — no OpenModelica, no LLM. For every sweep
the engineer emitted (models/modelica/pd/{model_id}.deviation.json) it runs:

  T0_driver        the driver compound is the drug (or unnamed): an off-target driver
                   (paroxetine under tamoxifen) is a curve of another drug's exposure →
                   `rejected: off_target_driver` (S12).
  T1_closed_form   the response at exposure 0, EC50 and ∞ recomputed HERE from the bound
                   parameters and the record's algebra, against the engineer's check points —
                   the two must agree to 1e-6 or the deviation record does not describe the
                   model it sits beside.
  T1b_fmu          when the template FMU is on disk and fmpy is importable, the shared FMU run
                   with the record's payload is read at the same exposures (± 2 %). Advisory
                   when neither is available; never a blocker on its own absence.
  T2_direction     the sign of (response(∞) − response(0)) against what the model predicts:
                   a turnover model's mechanism (IDR-I/IV fall, II/III rise — effect_direction
                   is what the drug does to the RATE, so a stimulation of loss falls), a
                   direct Emax's effect_direction (stimulation rises). A curve against it, or
                   an effect_direction contradicting the record's own mechanism → blocker.
  T3_plausibility  EC50 > 0, 0.1 ≤ γ ≤ 10, a turnover Imax ≤ 1, and a baseline that is not
                   negative for a count / concentration / score → blocker.
  T4_defaults      what the engineer had to assume: γ = 1 is the library convention (advisory);
                   E0 or Emax defaulted means the record is missing a row the paper has →
                   needs_review, route scholar.

Verdicts use the PK reviewer's vocabulary so the docs badges are shared:
  simulated              every check passes (an assumption worth reading stays in
                         advisory_reasons: γ defaulted, unit display-only) — but no check
                         compares the sweep with a value the paper reported, so it is never
                         'reproduces the paper' (curated_candidate / accepted_with_caveats)
  needs_review           a missing row or an unresolved unit — the scholar's to recover
  rejected               off-target driver, a contradicted direction, an impossible value

Writes papers/_reviewpd.yaml for PD sweeps and _reviewbiomarker.yaml for linked biomarker-
turnover records. docs.build uses the matching reviewer verdict ahead of the scholar validate
status.
"""
from __future__ import annotations

import argparse
import json
import math
from pathlib import Path

import yaml

from pharmacolib import paths

REVIEW_FILE = "_reviewpd.yaml"
_TOL_FMU = 0.02



# how the response moves under each indirect-response mechanism, and what the drug does
_MECH_SIGN = {"I": -1, "II": 1, "III": 1, "IV": -1}
_MECH_DIRECTION = {"I": "inhibition", "II": "inhibition", "III": "stimulation", "IV": "stimulation"}

def _chk(cid: str, status: str, **kw) -> dict:
    """A check entry. `severity` is 'advisory' for a check whose failure cannot set a status
    (a convention default such as gamma = 1, the optional FMU run) and 'blocking' otherwise."""
    sev = kw.pop("severity", None) or ("advisory" if status == "advisory" or cid == "T1b_fmu"
                                       else "blocking")
    return {"id": cid, "status": status, "severity": sev, **kw}


def _response(form: str, e0: float, emax: float, ec50: float, gamma: float, slope: float,
              x: float) -> float:
    if x == math.inf:
        frac = 1.0
    elif x > 0 and ec50 > 0:
        frac = x ** gamma / (ec50 ** gamma + x ** gamma)
    else:
        frac = 0.0
    if form == "E0 + Emax*frac":
        return e0 + emax * frac
    if form == "E0*(1 - Emax*frac)":
        return e0 * (1 - emax * frac)
    if form == "E0/(1 - Emax*frac)":
        return e0 / (1 - emax * frac) if emax * frac < 1 else math.inf
    if form == "E0*(1 + Emax*frac)":
        return e0 * (1 + emax * frac)
    if form == "E0/(1 + Emax*frac)":
        return e0 / (1 + emax * frac)
    if form == "E0 + slope*exposure":
        return e0 + slope * x if x != math.inf else math.inf
    if form in ("E0 + slope*log(exposure)", "E0 + slope*log(max(exposure, exposure_min))"):
        # the paper's line; exposure_min only keeps the sweep's first point finite
        return e0 + slope * math.log(x) if 0 < x < math.inf else (e0 if x == 0 else math.inf)
    raise ValueError(form)


def _close(a, b, rel=1e-6, abs_=1e-9) -> bool:
    if a is None or b is None:
        return False
    if math.isinf(a) or math.isinf(b):
        return a == b
    return abs(a - b) <= max(abs_, rel * max(abs(a), abs(b)))


def review_sweep(dev: dict, *, drug: str, drug_dir: Path | None = None,
                 names: set | None = None) -> dict:
    """The review of one sweep from its deviation record. Returns
    {model_id, record, checks, blocking_reasons, advisory_reasons, final_status, route_to}.
    *names*: the on-target compound set (default: known_compounds(drug) from the KB)."""
    p = dev.get("parameters") or {}
    e0, emax = float(p.get("E0") or 0.0), float(p.get("Emax") or 0.0)
    ec50, gamma = float(p.get("EC50") or 0.0), float(p.get("gamma") or 1.0)
    slope = float(p.get("slope") or 0.0)
    form = str(dev.get("ss_form") or "")
    template = dev.get("template")
    checks: list[dict] = []
    blocking: list[str] = []
    advisory: list[str] = []
    route = "none"

    # T0 — driver
    from pharmacolib.pk.engineer_pd import is_on_target, known_compounds
    drv = dev.get("driver") or {}
    comp = str(drv.get("compound") or "").strip()
    off = not is_on_target(comp, names if names is not None else known_compounds(drug, drug_dir))
    checks.append(_chk("T0_driver", "fail" if off else "pass",
                       expected=drug, obtained=comp or "(unnamed)",
                       note="off-target driver — the curve belongs to that compound" if off
                       else "driver is the drug, a synonym or one of its metabolites (or unnamed)"))
    if off:
        blocking.append(f"off_target_driver: {comp!r} is not {drug!r} (S12)")
        route = "scholar"

    # T1 — closed form vs the engineer's check points
    cp = dev.get("check_points") or {}
    if template in ("sigmoid_emax", "turnover"):
        mine = {"at_0": _response(form, e0, emax, ec50, gamma, slope, 0.0),
                "at_EC50": _response(form, e0, emax, ec50, gamma, slope, ec50),
                "at_inf": _response(form, e0, emax, ec50, gamma, slope, math.inf)}
    elif template == "linear":
        mine = {"at_0": e0, "per_exposure_unit": slope}
    else:
        mine = {"at_1": e0, "per_e_fold": slope}
    bad = [k for k, v in mine.items() if not _close(v, cp.get(k))]
    checks.append(_chk("T1_closed_form", "fail" if bad else "pass",
                       expected={k: cp.get(k) for k in mine}, obtained=mine,
                       note=("check points do not match the bound algebra: " + ", ".join(bad))
                       if bad else "engineer's check points reproduced from the bound parameters"))
    if bad:
        blocking.append("T1 closed-form check points disagree with the bound parameters")

    # T1b — the shared FMU, when it can be run
    fmu_note = "template FMU / fmpy not available — advisory only"
    fmu_status = "skipped"
    if template in ("sigmoid_emax", "turnover") and drug_dir is not None:
        try:
            from fmpy import simulate_fmu
            jf = drug_dir / "models" / "fmu_params" / f"{dev['model_id']}_params.json"
            pl = json.loads(jf.read_text(encoding="utf-8")) if jf.is_file() else None
            fmu = paths.KB / "_templates" / "fmu" / (pl or {}).get("template_fmu", "")
            if pl and fmu.is_file():
                res = simulate_fmu(str(fmu), start_values=pl["parameters"], stop_time=pl["stop_time"],
                                   output=["exposure", "response"], output_interval=pl["stop_time"] / 500)
                worst = 0.0
                for xs, want in (pl.get("reference_points") or {}).items():
                    x = float(xs)
                    i = min(range(len(res["exposure"])), key=lambda k: abs(res["exposure"][k] - x))
                    got = float(res["response"][i])
                    worst = max(worst, abs(got - float(want)) / max(abs(float(want)), 1e-12))
                fmu_status = "pass" if worst <= _TOL_FMU else "fail"
                fmu_note = f"shared {pl['template']} FMU reproduces the reference points (worst {worst:.2%})"
                if fmu_status == "fail":
                    blocking.append(f"T1b the template FMU departs from the closed form by {worst:.1%}")
        except Exception as ex:               # fmpy missing, FMU unreadable — not the record's fault
            fmu_note = f"FMU check not run: {ex}"
    checks.append(_chk("T1b_fmu", fmu_status, note=fmu_note))

    # T2 — direction. effect_direction is what the DRUG does to the process it acts on (the PD
    # v3 definition), not which way the response moves: in a turnover model the two differ by
    # the rate it acts on — clopidogrel Jung_2024 STIMULATES the loss of PRU (IDR-IV), so PRU
    # FALLS, and was rejected here as a sign error. The expected movement of the response is
    # therefore the mechanism's:
    #   IDR-I  inhibits production → falls     IDR-II  inhibits loss       → rises
    #   IDR-III stimulates production → rises  IDR-IV  stimulates loss     → falls
    # and for a direct (sigmoid) Emax the effect is added to the baseline: stimulation rises,
    # inhibition falls. A turnover record whose effect_direction contradicts its own mechanism
    # (IV but 'inhibition') is reported as that, not as a curve sign error.
    direction = str(dev.get("effect_direction") or (dev.get("response") or {}).get("direction") or "").lower()
    mech = str(dev.get("mechanism") or "").upper()
    if template in ("sigmoid_emax", "turnover"):
        delta = mine["at_inf"] - mine["at_0"]
        mech_dir = _MECH_DIRECTION.get(mech) if template == "turnover" else None
        fam = str(dev.get("family") or "").lower()
        fam_mech = fam.rsplit("_", 1)[-1].upper() if fam.startswith("indirect_response_") else ""
        if template == "turnover" and mech in _MECH_SIGN:
            exp_sign, basis = _MECH_SIGN[mech], f"IDR-{mech}"
        else:
            exp_sign, basis = {"inhibition": -1, "stimulation": 1}.get(direction), "direct effect"
        if exp_sign is None or delta == 0 or math.isinf(delta):
            checks.append(_chk("T2_direction", "skipped", note=f"effect_direction {direction or 'unknown'!r}"))
        elif mech_dir and direction in ("inhibition", "stimulation") and direction != mech_dir \
                and fam_mech in ("", mech):
            # (when the engineer re-bound the family — an IDR-II whose Emax > 1 is built as the
            # IV reciprocal form, flag emax_not_a_fraction — the record's direction describes
            # its own family, consistent there; only the curve is judged, by the bound mechanism)
            checks.append(_chk("T2_direction", "fail", expected=mech_dir, obtained=direction,
                               note=f"effect_direction {direction!r} contradicts the record's own "
                                    f"mechanism IDR-{mech} ({mech_dir})"))
            blocking.append(f"T2 the record says {direction} but its mechanism IDR-{mech} is {mech_dir}")
            route = route if route != "none" else "scholar"
        else:
            ok = (delta < 0) == (exp_sign < 0)
            want = "falls" if exp_sign < 0 else "rises"
            got = "falls" if delta < 0 else "rises"
            checks.append(_chk("T2_direction", "pass" if ok else "fail",
                               expected=f"{want} ({basis}{', ' + direction if direction else ''})",
                               obtained=got,
                               note=f"the response {got}, as {basis} predicts" if ok else
                               f"the response {got} but {basis} predicts it {want} — sign error"))
            if not ok:
                blocking.append(f"T2 curve {got} but {basis} predicts it {want}")
                route = route if route != "none" else "scholar"
    else:
        checks.append(_chk("T2_direction", "skipped", note="a line has no plateau to compare"))

    # T3 — plausibility
    bad3 = []
    if template in ("sigmoid_emax", "turnover"):
        if not ec50 > 0:
            bad3.append("EC50 ≤ 0")
        if not (0.1 <= gamma <= 10):
            bad3.append(f"gamma {gamma:g} outside 0.1–10")
        if dev.get("mechanism") in ("I", "II") and emax > 1:
            bad3.append(f"turnover type {dev['mechanism']} with Imax {emax:g} > 1")
    yunit = str((dev.get("response") or {}).get("unit") or "")
    if e0 < 0 and yunit and not any(t in yunit.lower() for t in ("change", "δ", "delta", "%")):
        bad3.append(f"negative baseline {e0:g} for a response in {yunit}")
    checks.append(_chk("T3_plausibility", "fail" if bad3 else "pass",
                       note="; ".join(bad3) if bad3 else "EC50, gamma, Imax and baseline in range"))
    if bad3:
        blocking.append("T3 " + "; ".join(bad3))

    # T4 — defaults and units
    defaulted = []
    for dv in dev.get("deviations") or []:
        if dv.get("kind") == "defaulted_parameters":
            defaulted = list(dv.get("detail") or [])
    core = [d for d in defaulted if d in ("E0", "Emax", "EC50", "slope")]
    unit_flags = [dv for dv in (dev.get("deviations") or [])
                  if str(dv.get("kind", "")).startswith("pd_binding_exposure_unit_unresolved")]
    if core:
        checks.append(_chk("T4_defaults", "fail", obtained=defaulted,
                           note="a core parameter took a library default: " + ", ".join(core)))
        advisory.append(f"defaulted: {', '.join(core)} — a row the paper has and the record lacks")
        route = route if route != "none" else "scholar"
    else:
        checks.append(_chk("T4_defaults", "pass" if not defaulted else "advisory", obtained=defaulted,
                           note="only convention defaults (gamma = 1)" if defaulted else "nothing defaulted"))
        if defaulted:
            advisory.append(f"defaulted: {', '.join(defaulted)} (convention)")
    if unit_flags:
        advisory.append("exposure unit not resolved to SI — the x axis is in the paper's unit")

    # verdict
    if blocking:
        status = "rejected"
        route = route if route != "none" else "human_review"
    elif core or unit_flags:
        status = "needs_review"
        route = route if route != "none" else "scholar"
    else:
        # no check here compares the sweep with the paper's values: the model runs and is
        # consistent, which is 'simulated', never 'reproduces the paper' (reviewer_agent.decide)
        status = "simulated"
        route = "none"
    from pharmacolib import status_vocab
    from pharmacolib.pk.reviewer_agent import REVIEW_SCHEMA_VERSION, check_counts
    return {"review_schema_version": REVIEW_SCHEMA_VERSION,
            "model_id": dev.get("model_id"), "record": dev.get("record"), "kind": "pd_sweep",
            "checks": checks, "check_counts": check_counts(checks),
            "blocking_reasons": blocking, "advisory_reasons": advisory,
            "final_status": status, "public_status": status_vocab.label(status),
            "route_to": route}


def review_drug(drug: str, *, write: bool = True) -> dict:
    """Review PD sweeps and biomarker-turnover records for *drug*."""
    d = paths.find_drug_dir(drug)
    if d is None:
        return {}
    pdir = d / "models" / "modelica" / "pd"
    out: dict = {}
    for dev_f in sorted(pdir.glob("*.deviation.json")) if pdir.is_dir() else []:
        try:
            dev = json.loads(dev_f.read_text(encoding="utf-8"))
        except (OSError, ValueError):
            continue
        if dev.get("kind") != "pd_sweep":
            continue
        # the direction lives on the interpret record, not the deviation — read it once
        rev = review_sweep({**dev, "effect_direction": _direction_of(d, dev.get("record"))},
                           drug=drug, drug_dir=d)
        out[str(dev.get("record"))] = rev
    f = d / "papers" / REVIEW_FILE
    # the file holds the review of EVERY current sweep and nothing else: when the engineer no
    # longer emits a model (refused, pruned) its old verdict must go too — abacavir Xia_2022 and
    # finerenone Goulooze_2022 kept a 'rejected' review for models that no longer existed
    if write and (out or f.is_file()):
        text = yaml.safe_dump(out, allow_unicode=True, sort_keys=True) if out else "{}\n"
        if not f.is_file() or f.read_text(encoding="utf-8") != text:
            f.write_text(text, encoding="utf-8")
    from pharmacolib.pk import biomarker_turnover
    biomarker_reviews = biomarker_turnover.review_all(d)
    f = d / "papers" / "_reviewbiomarker.yaml"
    if write and (biomarker_reviews or f.is_file()):
        text = yaml.safe_dump(biomarker_reviews, allow_unicode=True, sort_keys=True) or "{}\n"
        if not f.is_file() or f.read_text(encoding="utf-8") != text:
            f.write_text(text, encoding="utf-8")
    n = {s: sum(1 for r in out.values() if r["final_status"] == s)
         for s in ("simulated", "needs_review", "rejected")}
    if out:
        print(f"[reviewer_pd] {drug}: {len(out)} sweep(s) — " + ", ".join(f"{k} {v}" for k, v in n.items() if v))
    return out


def _direction_of(drug_dir: Path, key: str | None) -> str:
    f = drug_dir / "papers" / "_interpretpd.yaml"
    if not key or not f.is_file():
        return ""
    try:
        rec = (yaml.safe_load(f.read_text(encoding="utf-8")) or {}).get(key) or {}
    except Exception:
        return ""
    return str(rec.get("effect_direction") or "")


def main() -> None:
    ap = argparse.ArgumentParser(description="Review PD sweep models (arithmetic; no LLM).")
    ap.add_argument("--drug", required=True)
    ap.add_argument("--dry-run", action="store_true")
    args = ap.parse_args()
    for key, r in review_drug(args.drug, write=not args.dry_run).items():
        print(f"  {key:<36} {r['final_status']:<22} route={r['route_to']}"
              + (f"  blocking: {'; '.join(r['blocking_reasons'])}" if r["blocking_reasons"] else "")
              + (f"  advisory: {'; '.join(r['advisory_reasons'])}" if r["advisory_reasons"] else ""))


if __name__ == "__main__":
    main()
