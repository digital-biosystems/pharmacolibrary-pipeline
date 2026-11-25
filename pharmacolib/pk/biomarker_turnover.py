"""Linked biomarker-turnover PD records (IMPROVEMENTS_2609 B2–B4).

These records describe an endogenous analyte's turnover plus one or more perturbing-drug
effects. They are distinct from drug PK and from a conventional static E-R sweep: the
biomarker's V/production/elimination belong to the response, while each effect block carries
its own driver and target process.
"""
from __future__ import annotations

import math
import re
from pathlib import Path

import yaml


def _num(value):
    try:
        result = float(str(value).replace(",", "").replace("−", "-"))
    except (TypeError, ValueError):
        return None
    return result if math.isfinite(result) else None


def _label(param: dict) -> str:
    return str(param.get("label_verbatim") or param.get("parameter_name") or "").strip()


def _has(label: str, pattern: str) -> bool:
    return re.search(pattern, label, re.IGNORECASE) is not None


def assemble_blocks(record: dict) -> dict:
    """Build B2's linked kinetics/effect/driver blocks from interpreted parameter rows.

    The raw parameter list remains intact as provenance. Only positively identified values are
    promoted into a block; absent kinetics or effects stay absent rather than receiving defaults.
    """
    params = [p for p in (record.get("parameters") or []) if isinstance(p, dict)]
    kinetics = {"biomarker": record.get("response") or {}, "parameters": {}}
    driver = dict(record.get("driver") or {})
    kind = str(driver.get("kind") or "not_resolved")
    driver["tier"] = {"pk_record": "kb_driver", "cited_pk": "cited_driver"}.get(kind, "none")
    effects: dict[str, dict] = {}
    for param in params:
        label = _label(param)
        value = param.get("value")
        if value is None:
            continue
        low = label.lower()
        if _has(label, r"\b(v\s*[_ ]?(?:ua|urate)|volume\b.*\b(?:ua|urate))"):
            kinetics["parameters"]["volume"] = param
        elif _has(label, r"\b(k\s*p\s*,?\s*0|kin|k\s*in|production\s+rate)\b"):
            kinetics["parameters"]["production_rate"] = param
        elif _has(label, r"\b(k\s*out|kout|loss\s+rate)\b"):
            kinetics["parameters"]["loss_rate"] = param
        elif _has(label, r"\b(cl\s*[_ ]?i|clearance)\b"):
            kinetics["parameters"]["clearance"] = param
        elif _has(label, r"\b(f\s*e\s*,?\s*0|fe\s*[_ ]?0|fraction\s+(?:excreted|eliminated))\b"):
            kinetics["parameters"]["fraction_excreted"] = param
        elif _has(label, r"\b(bl\w*|baseline|e\s*0|r\s*0)\b"):
            kinetics["parameters"]["baseline"] = param

        effect_match = re.search(r"\b(rmax|fmax|imax|smax|emax)\b", low)
        potency_match = re.search(r"\b(c50|ec\s*50|ic\s*50|k\s*50)\b|\[\s*p\s*\]\s*50", low)
        gamma_match = re.search(r"\b(gamma|hill|γ)\b", low)
        if effect_match or potency_match or gamma_match:
            compound = str(param.get("compound") or
                           (record.get("driver") or {}).get("driver_compound") or "").strip()
            family = str(record.get("model_family") or "").lower()
            target = "production" if family.endswith(("_i", "_iii")) else \
                "loss" if family.endswith(("_ii", "_iv")) else None
            global_driver = driver
            driver_matches = (not compound or not global_driver.get("driver_compound") or
                              _norm_name(compound) == _norm_name(global_driver.get("driver_compound")))
            effect_driver = dict(global_driver) if driver_matches else {
                "kind": "not_resolved", "driver_compound": compound,
                "driver_unit_verbatim": "", "pk_stem": None, "tier": "none"}
            block = effects.setdefault(compound or "unspecified", {
                "perturbing_drug": compound or None,
                "mechanism": record.get("model_family"),
                "effect_direction": record.get("effect_direction"),
                "target_process": target,
                "parameters": {},
                "driver": effect_driver,
            })
            if effect_match:
                block["parameters"]["effect_max"] = param
            if potency_match:
                block["parameters"]["concentration_50"] = param
            if gamma_match:
                block["parameters"]["gamma"] = param

    for block in effects.values():
        block.setdefault("driver", dict(driver))
    return {"biomarker_kinetics": kinetics, "drug_effects": list(effects.values()),
            "driver": driver}


def annotate_record(record: dict, *, paper_class: str | None = None) -> dict:
    """Annotate an interpreted PD record when its parent screen identifies turnover kinetics."""
    if str(paper_class or "").strip().lower() != "biomarker_turnover":
        return record
    record["paper_class"] = "biomarker_turnover"
    record["biomarker_model"] = assemble_blocks(record)
    record.setdefault("interpretation_flags", []).append(
        "biomarker turnover: analyte kinetics and perturbing-drug effects are separate blocks")
    return record


def _param_value(block: dict, name: str):
    return _num(((block.get("parameters") or {}).get(name) or {}).get("value"))


def _norm_name(value) -> str:
    return re.sub(r"[^a-z0-9]+", " ", str(value or "").lower()).strip()


def steady_state(model: dict) -> float | None:
    """Drug-free concentration at steady state from the reported kinetic parameters."""
    kin = _param_value(model.get("biomarker_kinetics") or {}, "production_rate")
    if kin is None:
        return None
    kinetics = model.get("biomarker_kinetics") or {}
    kout = _param_value(kinetics, "loss_rate")
    if kout not in (None, 0):
        return kin / kout
    clearance = _param_value(kinetics, "clearance")
    fe = _param_value(kinetics, "fraction_excreted")
    if clearance not in (None, 0) and fe not in (None, 0):
        return kin / (clearance * fe)
    return None


def review_blocks(record: dict) -> dict:
    """B4 deterministic baseline/effect/link checks; unavailable inputs are explicitly skipped."""
    model = record.get("biomarker_model") or assemble_blocks(record)
    checks = []
    kinetics = model.get("biomarker_kinetics") or {}
    reported = _param_value(kinetics, "baseline")
    predicted = steady_state(model)
    if predicted is None:
        checks.append({"id": "B4_steady_state", "status": "skipped",
                       "note": "production and loss/clearance parameters are incomplete"})
    elif reported is None:
        checks.append({"id": "B4_steady_state", "status": "skipped",
                       "expected": predicted, "note": "paper does not report an independent baseline"})
    else:
        rel = abs(predicted - reported) / max(abs(reported), 1e-12)
        checks.append({"id": "B4_steady_state", "status": "pass" if rel <= 0.1 else "fail",
                       "expected": reported, "obtained": predicted,
                       "note": f"kinetics-derived baseline differs by {rel:.1%}"})

    effects = model.get("drug_effects") or []
    if not effects:
        checks.append({"id": "B4_effect_link", "status": "skipped",
                       "note": "no per-perturbing-drug effect block is linked"})

    def _linked(source: dict) -> bool:
        return source.get("tier") == "cited_driver" or \
            (source.get("tier") == "kb_driver" and bool(source.get("pk_model_id")))

    for i, effect in enumerate(effects):
        effect_driver = effect.get("driver") or model.get("driver") or {}
        if not _linked(effect_driver):
            checks.append({"id": f"B4_effect_{i+1}", "status": "skipped",
                           "note": "the perturbing compound has no resolved concentration source"})
            continue
        p = effect.get("parameters") or {}
        rmax = _num((p.get("effect_max") or {}).get("value"))
        c50 = _num((p.get("concentration_50") or {}).get("value"))
        css = _num(effect.get("driver_css"))
        if None in (reported if reported is not None else predicted, rmax, c50, css) or c50 == 0:
            checks.append({"id": f"B4_effect_{i+1}", "status": "skipped",
                           "note": "effect size, potency, baseline or driver Css unavailable"})
            continue
        base = reported if reported is not None else predicted
        expected_change = effect.get("reported_fractional_change")
        frac = css / (c50 + css)
        direction = str(effect.get("effect_direction") or record.get("effect_direction") or "inhibition")
        sign = 1.0 if direction == "stimulation" else -1.0
        if effect.get("target_process") == "loss":
            denominator = 1.0 + sign * rmax * frac
            if denominator <= 0:
                checks.append({"id": f"B4_effect_{i+1}", "status": "fail",
                               "note": "loss-process effect gives a nonpositive steady-state denominator"})
                continue
            response_at_css = base / denominator
        else:
            response_at_css = base * (1.0 + sign * rmax * frac)
        predicted_change = response_at_css / base - 1.0
        if expected_change is None:
            checks.append({"id": f"B4_effect_{i+1}", "status": "skipped",
                           "obtained": response_at_css,
                           "note": "steady-state effect computed; paper provides no comparable change"})
        else:
            delta = abs(predicted_change - float(expected_change))
            checks.append({"id": f"B4_effect_{i+1}", "status": "pass" if delta <= 0.1 else "fail",
                           "expected": expected_change, "obtained": predicted_change,
                           "note": "driver-Css effect compared with reported fractional change"})

    driver = model.get("driver") or {}
    linked = _linked(driver) and all(_linked(effect.get("driver") or driver) for effect in effects)
    checks.append({"id": "B4_driver_link", "status": "pass" if linked else "skipped",
                   "obtained": driver.get("tier", "none"),
                   "note": "driver source is linked" if linked else "no driver PK source is available"})
    failed = any(c["status"] == "fail" for c in checks)
    no_driver = not linked
    missing_effect = not effects
    return {"checks": checks, "final_status": "rejected" if failed else
            "needs_review" if no_driver or missing_effect else
            # reproduces the paper only where a reported change was compared (B4_effect_*);
            # a linked driver that runs but meets no reported value is 'simulated'
            "accepted_with_caveats" if any(c["status"] == "pass" and str(c.get("id", ""))
                                           .startswith("B4_effect") for c in checks)
            else "simulated" if any(c["status"] == "pass" for c in checks) else "needs_review",
            "route_to": "human_review" if failed else "scholar" if no_driver or missing_effect else "none"}


def modelica_id(record: dict) -> str:
    """Stable Modelica id shared by emission, docs, and bundling."""
    stem = str(record.get("stem") or "paper")
    response = (record.get("response") or {}).get("abbrev") or record.get("response_abbrev") or "biomarker"
    ident = re.sub(r"[^A-Za-z0-9_]", "_", f"{stem}_{response}").strip("_")
    ident = "Biomarker_IR_" + ident
    import hashlib
    ident = ident[:48] + "_" + hashlib.sha1(f"{stem}::{response}".encode()).hexdigest()[:6]
    return ident


def render_modelica(record: dict) -> tuple[str, str] | None:
    """Emit the turnover response component, retaining its driver linkage as a tiered input."""
    model = record.get("biomarker_model") or {}
    kinetics = model.get("biomarker_kinetics") or {}
    pars = kinetics.get("parameters") or {}
    from pharmacolib.pk.engineer_pd import to_si

    def si(name: str, unit: str):
        p = pars.get(name) or {}
        return to_si(p.get("value"), p.get("unit_verbatim") or unit)["value_si"]

    kin = si("production_rate", "mg/h")
    volume = si("volume", "L")
    clearance = si("clearance", "L/h")
    fe = si("fraction_excreted", "1")
    kout = si("loss_rate", "1/h")
    if kin is None or volume is None or not volume > 0 or (kout is None and
                                                            (clearance is None or fe is None)):
        return None
    stem = str(record.get("stem") or "paper")
    response = (record.get("response") or {}).get("abbrev") or record.get("response_abbrev") or "biomarker"
    ident = modelica_id(record)
    driver = model.get("driver") or {}
    tier = driver.get("tier", "none")
    lines = [f"model {ident} \"{response} biomarker turnover from {stem}\""]
    effects = model.get("drug_effects") or []
    effect_specs = []
    unresolved_effects = []
    for index, effect in enumerate(effects, 1):
        ep = effect.get("parameters") or {}
        rmax = _num((ep.get("effect_max") or {}).get("value"))
        c50 = _num((ep.get("concentration_50") or {}).get("value"))
        effect_driver = effect.get("driver") or driver
        effect_tier = effect_driver.get("tier", "none")
        if rmax is None or c50 is None or c50 <= 0 or effect_tier == "none":
            vals = ", ".join(f"{n}={p.get('value')} {p.get('unit_verbatim') or ''}".strip()
                              for n, p in ep.items()) or "effect values not linked"
            unresolved_effects.append(f"{effect.get('perturbing_drug') or 'unspecified'}: {vals}")
            continue
        driver_unit = str(effect_driver.get("driver_unit_verbatim") or "")
        c50_p = ep.get("concentration_50") or {}
        c50_unit = c50_p.get("unit_verbatim") or driver_unit
        c50_si = to_si(c50, c50_unit)["value_si"]
        driver_factor = to_si(1.0, driver_unit)["factor"] if driver_unit else 1.0
        sign = "+" if str(effect.get("effect_direction") or record.get("effect_direction")) == "stimulation" else "-"
        target = "loss" if effect.get("target_process") == "loss" else "production"
        effect_specs.append({"index": index, "effect": effect, "rmax": rmax,
                             "c50": c50_si, "driver_factor": driver_factor,
                             "driver_unit": driver_unit, "sign": sign, "target": target,
                             "tier": effect_tier, "driver_stem": effect_driver.get("pk_stem")})

    driver_equations = []
    pk_instances: dict[str, str] = {}
    production_terms, loss_terms = [], []
    for spec in effect_specs:
        i = spec["index"]
        lines += [f"  parameter Real Rmax_{i} = {spec['rmax']!r};",
                  f"  parameter Real C50_{i} = {spec['c50']!r} \"driver concentration (SI)\";",
                  f"  parameter Real driver_to_si_{i} = {spec['driver_factor']!r};",
                  f"  Real driver_concentration_{i};"]
        if spec["tier"] == "cited_driver":
            effect = spec["effect"]
            css = _num(effect.get("driver_css")) or 0.0
            css_si = to_si(css, spec["driver_unit"])["value_si"] if spec["driver_unit"] else css
            lines += [f"  parameter Real driver_Css_{i} = {css_si!r} \"cited-model steady-state concentration (SI)\";",
                      f"  parameter Real driver_onset_{i}(unit=\"s\") = 0;"]
            driver_equations.append(
                f"  driver_concentration_{i} = if time >= driver_onset_{i} then driver_Css_{i} else 0;")
        else:
            linked = spec.get("driver_stem") or stem
            pkid = (spec["effect"].get("driver") or {}).get("pk_model_id")
            if pkid:
                instance = pk_instances.setdefault(pkid, f"pk_driver_{len(pk_instances) + 1}")
                lines.append(f"  {pkid} {instance}();")
                output = (spec["effect"].get("driver") or {}).get("pk_output") or "C_central"
                driver_equations.append(f"  driver_concentration_{i} = {instance}.{output};")
            else:
                lines.append(f"  input Real driver_input_{i} \"concentration supplied by linked PK record ({linked})\";")
                driver_equations.append(f"  driver_concentration_{i} = driver_input_{i};")
        term = (f"(1 {spec['sign']} Rmax_{i}*(driver_concentration_{i}*driver_to_si_{i})/"
                f"(C50_{i} + driver_concentration_{i}*driver_to_si_{i}))")
        (loss_terms if spec["target"] == "loss" else production_terms).append(term)

    if not effect_specs:
        effect_notes = []
        for effect in effects:
            values = []
            for name, param in (effect.get("parameters") or {}).items():
                value = param.get("value")
                unit = str(param.get("unit_verbatim") or "").strip()
                values.append(f"{name}={value}{' ' + unit if unit else ''}")
            effect_notes.append(f"{effect.get('perturbing_drug') or 'unspecified'}: "
                                f"{', '.join(values) or 'effect values not linked'}")
        effect_notes = effect_notes or ["effect values not linked"]
        lines.append(f"  // driver tier: {tier}; documentation-only effect blocks: {'; '.join(effect_notes)}")
    elif unresolved_effects:
        lines.append("  // documentation-only unresolved effect blocks: " + "; ".join(unresolved_effects))
    lines += ["  Real production_modifier;", "  Real loss_modifier;"]
    if kout is not None:
        lines += [f"  parameter Real V = {volume!r} \"biomarker distribution volume (m3)\";",
                  f"  parameter Real kin = {kin!r} \"zero-order biomarker production (kg/s)\";",
                  f"  parameter Real kout = {kout!r} \"biomarker loss rate (1/s)\";",
                  "  Real amount(start = 0);", "  Real concentration;"]
        lines.append("equation")
        lines += driver_equations
        lines += ["  concentration = amount/V;",
                  f"  production_modifier = {'*'.join(production_terms) if production_terms else '1'};",
                  f"  loss_modifier = {'*'.join(loss_terms) if loss_terms else '1'};",
                  "  der(amount) = kin*production_modifier - kout*amount*loss_modifier;"]
    else:
        lines += ["  Pharmacolibrary.Pharmacodynamic.TurnoverCompartment turnover(",
                  f"    V = {volume!r}, kin = {kin!r}, CL_I = {clearance!r}, FE = {fe!r});",
                  "  Real concentration;"]
        lines.append("equation")
        lines += driver_equations
        lines += [f"  production_modifier = {'*'.join(production_terms) if production_terms else '1'};",
                  f"  loss_modifier = {'*'.join(loss_terms) if loss_terms else '1'};",
                  "  turnover.production_modifier = production_modifier;",
                  "  turnover.loss_modifier = loss_modifier;",
                  "  concentration = turnover.concentration;"]
    lines += [f"  // driver {driver.get('driver_compound') or '(none)'}; tier={tier}",
              f"end {ident};", ""]
    return ident, "\n".join(lines)


def resolve_driver_models(drug_dir: Path, record: dict) -> dict:
    """Attach emitted PK model ids to linked biomarker drivers when those sources exist.

    This turns the tier-a model into an actual PK→PD composite. Missing emitted source models
    remain explicitly external inputs instead of creating broken Modelica references.
    """
    model = record.get("biomarker_model")
    if not isinstance(model, dict):
        return record
    root = drug_dir / "models" / "modelica"
    if not root.is_dir():
        return record
    candidates = []
    for source in root.glob("*.mo"):
        dev_path = root / f"{source.stem}.deviation.json"
        try:
            import json
            dev = json.loads(dev_path.read_text(encoding="utf-8"))
        except (OSError, ValueError):
            continue
        if dev.get("kind") == "pd_sweep":
            continue
        candidates.append((source.stem, dev))

    def _resolve(driver: dict) -> None:
        if driver.get("kind") not in ("pk_record", "cited_pk"):
            return
        pk_stem = re.sub(r"[^a-z0-9]+", "", _norm_name(driver.get("pk_stem")))
        compound = _norm_name(driver.get("driver_compound"))
        ranked = []
        for model_id, dev in candidates:
            norm_id = _norm_name(model_id)
            compact_id = re.sub(r"[^a-z0-9]+", "", norm_id)
            model_compound = _norm_name(dev.get("measured_compound"))
            if pk_stem and pk_stem not in compact_id:
                continue
            if compound and model_compound and compound != model_compound:
                continue
            rank = (4 if "final" in norm_id else 2 if "base" in norm_id else 1)
            if compound and model_compound == compound:
                rank += 4
            ranked.append((rank, model_id))
        if ranked:
            driver["pk_model_id"] = sorted(ranked, reverse=True)[0][1]
            driver["pk_output"] = "C_M1" if driver.get("resolved_via") == "metabolite_block" else "C_central"
            driver["tier"] = "kb_driver"

    _resolve(model.get("driver") or {})
    for effect in model.get("drug_effects") or []:
        _resolve(effect.get("driver") or {})
    return record


def review_all(drug_dir: Path) -> dict:
    """Review every biomarker-turnover record in one drug's interpret cache."""
    path = drug_dir / "papers" / "_interpretpd.yaml"
    try:
        records = yaml.safe_load(path.read_text(encoding="utf-8")) or {}
    except (OSError, yaml.YAMLError):
        return {}
    out = {}
    for key, rec in records.items():
        if isinstance(rec, dict) and rec.get("paper_class") == "biomarker_turnover":
            out[key] = review_blocks(resolve_driver_models(drug_dir, rec))
    return out
