#!/usr/bin/env python3
"""
pk/reviewer_agent.py — the third, INDEPENDENT agent: judge the scholar's extraction and
the engineer's construction against each other and against the paper's reported values.

The reviewer NEVER re-extracts or re-interprets from the paper and NEVER mutates a scholar
or engineer artifact. It reads agent OUTPUTS only (scholar's _interpretv2/_validatev2/
_xcheckv2/_locatev2/_transcribev2 and the engineer's .mo / .deviation.json / sim JSON),
runs deterministic checks (T1 replication, T2 covariate scenarios, T3 construction
consistency), scores five independent components (T4), and routes each (paper, population)
record (T5). An LLM is used ONLY to adjudicate whether the engineer's deviations are
documented+quantified (T6) and to write an advisory narrative — it can never set a pass/fail
status. All gating is arithmetic/rules, because all three agents share LLM failure modes and
the reviewer's independence is the whole point of the split.

Gate: only records the scholar left at provisional_status=extracted / route_to=
engineer_replication are reviewed. Anything else passes through unchanged (route preserved).

Usage:
  python -m pharmacolib.pk.reviewer_agent tolvaptan --backend ollama
  python -m pharmacolib.pk.reviewer_agent ibuprofen --backend openai --force
"""

from __future__ import annotations

from pharmacolib.llm_defaults import ollama_host

from pharmacolib.llm_defaults import DEFAULT_BACKEND
import argparse
import json
import os
import re
import sys
from datetime import datetime, timezone
from pathlib import Path

import yaml

from pharmacolib import paths
from pharmacolib.pk.engineer_agent import (
    pk_model_id, slugify, compute_derived_metrics, result_var_for)
from pharmacolib.pk.agent import make_backend, DEFAULT_MODELS
from pharmacolib.pk import review_text
from pharmacolib.pk import review_freshness
from pharmacolib.pk.analyte import (biomarker_paper_reason, disposition_labels,
                                             label_names_biomarker, poppk_verdict,
                                             subject_mismatch_reason)
from pharmacolib.pk.engineer_agent import _CL_IDS as _DISP_CL_IDS, _VC_IDS as _DISP_VC_IDS

REVIEW_FILE = "_reviewv2.yaml"
REVIEW_SCHEMA_VERSION = 2      # 2: severity + units on checks, public_status, nullable replication_fidelity

# Metrics the reviewer GATES on (pass/fail). AUC is deliberately excluded — AUC∞ = F·Dose/CL
# is structure-invariant, so a collapsed 2C→1C model matches AUC exactly while Cmax is off
# several-fold; gating on AUC would bless the wrong structure.
GATED_METRICS = {"cmax", "cmin_ss", "tmax", "t_half_terminal", "t_half_alpha", "t_half_beta"}
_REFERENCE = "reference"

# Concentration units → SI (kg·m⁻³). The simulated trace is in SI (volumes m³, so
# concentration = amount/volume in kg·m⁻³); reported values are converted to the same basis.
_CONC_TO_SI = {
    "kg/m3": 1.0, "kg/m^3": 1.0, "g/l": 1.0, "mg/ml": 1.0,
    "mg/l": 1e-3, "ug/ml": 1e-3, "µg/ml": 1e-3, "mcg/ml": 1e-3,
    "ug/l": 1e-6, "µg/l": 1e-6, "ng/ml": 1e-6, "mcg/l": 1e-6,
    "ng/l": 1e-9, "pg/ml": 1e-9,
}
# Time units → hours (the reviewer compares time metrics in hours; the sim trace is seconds).
_TIME_TO_H = {"h": 1.0, "hr": 1.0, "hrs": 1.0, "hour": 1.0, "hours": 1.0,
              "min": 1 / 60, "mins": 1 / 60, "minute": 1 / 60, "minutes": 1 / 60,
              "s": 1 / 3600, "sec": 1 / 3600, "second": 1 / 3600, "seconds": 1 / 3600,
              "day": 24.0, "days": 24.0, "d": 24.0}

# Parameter provenance tags that count as "not sourced from the paper" for the penalty rule.
_UNSOURCED = ("assumed", "generated", "defaulted", "invented", "estimate")

# Ontology id → the Modelica base-class token(s) it should surface as in the emitted .mo
# (Cl/Vd/ka/Tlag/k12/k21/Vdp). Used for T3 parameter-coverage — the .mo never carries the
# scholar's parameter names, and value_si is transformed on emission.
_MO_TOKENS = {
    "Q22": ("cl",), "Q27": ("cl",), "Q23": ("cl",), "Q24": ("cl",), "Q79": ("cl",),
    "Q30": ("k12", "k21", "vdp", "q", "qm"), "Q99": ("k12", "k21", "q"),
    "Q69": ("k12", "k21", "vdp", "q"), "Q80": ("k12", "k21", "q"),
    "Q61": ("vd",), "Q63": ("vd",), "Q290": ("vd",),
    "Q76": ("vd", "vdp", "v2"),          # V/F: central in 1C, peripheral in multi-compartment
    # peripheral volume; in a parent–metabolite template the parent's is Vd3, a metabolite's Vd2m<i>
    "Q64": ("vdp", "v2", "k12", "k21", "vd3", "vd2m"), "Q82": ("vdp", "v2", "k12", "k21", "vd3", "vd2m"),
    "Q49": ("ka",), "Q83": ("tlag",),
    "Q47": ("k10", "kel", "cl"), "Q302": ("k21",), "Q301": ("k12",), "Q48": ("k12", "k21"),
}


# ── small helpers ─────────────────────────────────────────────────────────────

def _num(x):
    if x is None:
        return None
    if isinstance(x, (int, float)):
        return float(x)
    m = re.search(r"[-+]?\d*\.?\d+(?:[eE][-+]?\d+)?", str(x).replace(",", ""))
    return float(m.group(0)) if m else None


def _load_yaml(path: Path) -> dict:
    if path and path.is_file():
        try:
            return yaml.safe_load(path.read_text(encoding="utf-8")) or {}
        except yaml.YAMLError:
            return {}
    return {}


def _load_json(path: Path) -> dict:
    if path and path.is_file():
        try:
            return json.loads(path.read_text(encoding="utf-8"))
        except (json.JSONDecodeError, OSError):
            return {}
    return {}


def _chk(cid: str, kind: str, status: str, *, expected=None, obtained=None, ratio=None,
         tolerance=None, scenario=None, source=None, note="", blocking_reason=None,
         severity=None, expected_unit=None, obtained_unit=None, reason=None) -> dict:
    """One check entry. `severity` says whether a FAIL of this check can set a status
    ('blocking') or is only recorded and scored ('advisory': T2 covariates, molar masses, a
    reported-but-ungated metric). `expected_unit` / `obtained_unit` name the unit of any
    numeric `expected` / `obtained` (T1 values are stored in SI: kg/m3, h, …). `reason` is the
    short machine-readable cause of a skipped / not_run entry."""
    if severity is None:
        severity = "advisory" if (kind in ADVISORY_CHECK_KINDS or status == "reported_not_gated") \
            else "blocking"
    c = {"id": cid, "kind": kind, "status": status, "severity": severity, "expected": expected,
         "obtained": obtained, "ratio": (round(ratio, 4) if isinstance(ratio, float) else ratio),
         "tolerance": tolerance, "scenario": scenario, "source": source, "note": note}
    if expected_unit is not None:
        c["expected_unit"] = expected_unit
    if obtained_unit is not None:
        c["obtained_unit"] = obtained_unit
    if reason:
        c["reason"] = reason
    if blocking_reason:
        c["blocking_reason"] = blocking_reason
    return c


def _norm_unit(u: str) -> str:
    return re.sub(r"\s+", "", (u or "").lower()).replace("μ", "µ")


def _canon_quantity(label: str) -> str | None:
    """Map a reported-value label to a canonical metric name (or None if not a target)."""
    s = (label or "").lower()
    if "auc" in s:
        return "auc"
    if re.search(r"c\s*max|cmax|peak (?:plasma )?concentration|c\s*peak", s):
        return "cmax"
    if re.search(r"c\s*min|cmin|c\s*trough|trough|css,?\s*min|c\s*ss\s*min", s):
        return "cmin_ss"
    if re.search(r"t\s*max|tmax|time to (?:peak|c\s*max)", s):
        return "tmax"
    if re.search(r"half.?life|t\s*1\s*/?\s*2|t½|t1/2", s):
        if re.search(r"alpha|α|distribution", s):
            return "t_half_alpha"
        if re.search(r"beta|β|terminal|elimination|λz|lambda", s):
            return "t_half_beta"
        return "t_half_terminal"
    return None


def _scenario_of(label: str, section: str = "") -> str:
    """Best-effort covariate-scenario tag from a reported-value label; else 'reference'."""
    s = (label or "").lower()
    m = re.search(r"nyha\s*([1-4](?:\s*[-/]\s*[1-4])?)", s)
    if m:
        return "nyha_" + re.sub(r"\s*", "", m.group(1))
    if re.search(r"cirrho|child[-\s]?pugh|hepatic impair|cp\s*[≥>]?\s*\d", s):
        return "cirrhosis"
    if "prophylactic" in s:
        return "prophylactic"
    if "curative" in s:
        return "curative"
    m = re.search(r"\bga\s*(\d{2})\s*w|gestational age\s*(\d{2})", s)
    if m:
        return f"ga_{m.group(1) or m.group(2)}wk"
    m = re.search(r"renal impair|crcl\s*[<>]?\s*(\d+)|egfr\s*[<>]?\s*(\d+)", s)
    if m:
        return "renal_impairment"
    return _REFERENCE


# the SI unit every gated metric is stored in on a T1 check
_T1_UNIT = {"cmax": "kg/m3", "cmin_ss": "kg/m3", "tmax": "h", "t_half_terminal": "h",
            "t_half_alpha": "h", "t_half_beta": "h"}


def _reconcile(quantity: str, exp_val, exp_unit: str, obt_val, obt_unit: str):
    """Bring reported (expected) and simulated (obtained) onto a common basis. Returns
    (exp_norm, obt_norm, ok, note). ok=False → the check cannot be made, and the note says
    precisely why (→ skipped)."""
    e, o = _num(exp_val), _num(obt_val)
    if e is None:
        return None, None, False, ("the transcribed record carries no number for this value"
                                   if exp_val in (None, "", "None") else
                                   f"reported value {exp_val!r} is not a single number")
    if o is None:
        return None, None, False, "the simulation gives no number for this metric"
    eu, ou = _norm_unit(exp_unit), _norm_unit(obt_unit)
    if quantity in ("tmax", "t_half_terminal", "t_half_alpha", "t_half_beta"):
        # obtained is already hours; expected → hours
        if eu and eu not in _TIME_TO_H:
            return None, None, False, f"unresolved time unit {exp_unit!r}"
        return e * _TIME_TO_H.get(eu, 1.0), o, True, ""
    if quantity in ("cmax", "cmin_ss"):
        if eu not in _CONC_TO_SI or ou not in _CONC_TO_SI:
            return None, None, False, f"unresolved concentration unit (exp {exp_unit!r}, sim {obt_unit!r})"
        return e * _CONC_TO_SI[eu], o * _CONC_TO_SI[ou], True, ""
    return e, o, True, ""


# ── sim trace / metrics ───────────────────────────────────────────────────────

def _sim_trace(sim: dict):
    """Extract (time_seconds, concentration) from either sim-JSON format:
    A) simulate_in_modelica: {series:{points:[{x,y}]}}   B) runner: {time_s, <conc-array>}."""
    if not sim:
        return None, None
    if isinstance(sim.get("series"), dict):
        pts = sim["series"].get("points") or []
        if pts:
            return [p.get("x") for p in pts], [p.get("y") for p in pts]
    t = sim.get("time_s") or sim.get("time")
    if isinstance(t, list) and t:
        for key in ("central_concentration", "C_central", "Metabolite_C", "concentration", "y"):
            v = sim.get(key)
            if isinstance(v, list) and len(v) == len(t):
                return t, v
        for k, v in sim.items():
            if k not in ("time_s", "time") and isinstance(v, list) and len(v) == len(t):
                return t, v
    return None, None


def _sim_metrics(sim: dict) -> dict:
    """Reviewer-side derived metrics from a sim trace, in reviewer units (conc SI kg·m⁻³,
    time in HOURS). Reuses the engineer's compute_derived_metrics (which returns seconds)."""
    t, c = _sim_trace(sim)
    if not t or not c:
        # a runner JSON may already carry derived_metrics (seconds); fall back to those
        dm = (sim or {}).get("derived_metrics") or {}
        if not dm:
            return {}
        out = {}
        if dm.get("cmax") is not None:
            out["cmax"] = {"value": float(dm["cmax"]), "unit": "kg/m3"}
        if dm.get("tmax") is not None:
            out["tmax"] = {"value": float(dm["tmax"]) / 3600.0, "unit": "h"}
        if dm.get("t_half_terminal") is not None:
            out["t_half_terminal"] = {"value": float(dm["t_half_terminal"]) / 3600.0, "unit": "h"}
        if dm.get("auc") is not None:
            out["auc"] = {"value": float(dm["auc"]), "unit": "kg·s/m3"}
        return out
    return _trace_metrics(t, c)


def _trace_metrics(t, c) -> dict:
    """Reviewer metrics (conc kg·m⁻³, time in hours) of one concentration curve."""
    dm = compute_derived_metrics(t, c)
    if not dm:
        return {}
    out = {}
    if dm.get("cmax") is not None:
        out["cmax"] = {"value": dm["cmax"], "unit": "kg/m3"}
    if dm.get("tmax") is not None:
        out["tmax"] = {"value": dm["tmax"] / 3600.0, "unit": "h"}
    if dm.get("t_half_terminal") is not None:
        th = dm["t_half_terminal"] / 3600.0
        out["t_half_terminal"] = {"value": th, "unit": "h"}
        out["t_half_beta"] = {"value": th, "unit": "h"}   # terminal slope serves β for mammillary
    if dm.get("auc") is not None:
        out["auc"] = {"value": dm["auc"], "unit": "kg·s/m3"}
    return out


# ── target extraction (reported paper values — agent output only, never re-read the PDF) ──

_NUM_RE = r"[-+]?\d+(?:[.,]\d+)?"


def _parse_value(v):
    """(number | None, unit written beside it | None) from a transcribed reference value.

    A number is taken as it is. A string is read only where the value is unambiguous: a lone
    number ('1.8'), a number with its unit ('1.8 mg/L'), or a central value with a spread
    ('1.8 (1.2-2.4)', '1.8 ± 0.4', '1.8 [IQR …]'). A bare range ('1.2-2.4'), several numbers
    or prose without a leading number give None (the check is then skipped with that reason)."""
    if isinstance(v, bool):
        return None, None
    if isinstance(v, (int, float)):
        return float(v), None
    if not isinstance(v, str):
        return None, None
    t = v.strip().replace("\u2212", "-").replace("\u2013", "-")
    if not t or re.fullmatch(rf"{_NUM_RE}\s*-\s*{_NUM_RE}", t):
        return None, None                              # a bare range has no central value
    m = re.match(rf"^(?:median|mean|geometric mean)?\s*({_NUM_RE})\s*(?P<rest>.*)$", t, re.I)
    if not m:
        # prose with exactly one number: 'Cmax of 1.8 mg/L', 'a half-life of 1.5 h'
        if len(re.findall(_NUM_RE, t)) == 1:
            pm = re.search(rf"(?:\bof|\bwas|\bwere|=|:)\s*({_NUM_RE})\s*"
                           r"([A-Za-zµμ][A-Za-zµμ0-9/^.\-·*]{0,15})?(?:[\s.,;)]|$)", t)
            if pm:
                return float(pm.group(1).replace(",", ".")), (pm.group(2) or None)
        return None, None
    rest = (m.group("rest") or "").strip()
    if rest and re.match(r"^[(\[±]|^\+/-", rest):
        return float(m.group(1).replace(",", ".")), None   # value with a spread
    um = re.fullmatch(r"([A-Za-zµμ][A-Za-zµμ0-9/^.\-·* ]{0,20})", rest)
    if um:
        return float(m.group(1).replace(",", ".")), um.group(1).strip()
    return (float(m.group(1).replace(",", ".")), None) if not rest else (None, None)


def _reported_targets(transcribe_rec: dict, locate_manifest: dict) -> list[dict]:
    """Reported validation values for this paper, from the scholar's transcribe records
    (role_hint=validation) tagged with the locate manifest's expected quantities. Each target
    carries {quantity, value, unit, scenario, source, source_section}."""
    targets: list[dict] = []
    for r in (transcribe_rec or {}).get("records", []):
        if r.get("role_hint") != "validation":
            continue
        label = str(r.get("label_verbatim", "")).split(" — ", 1)[0].strip()
        q = _canon_quantity(label)
        if q is None:
            continue
        val, unit_in_text = _parse_value(r.get("value"))
        targets.append({
            "quantity": q,
            "value": val,
            "value_raw": r.get("value"),
            "unit": r.get("unit_verbatim", "") or unit_in_text or "",
            "scenario": _scenario_of(label, r.get("source_section", "")),
            "source": r.get("source"),
            "source_section": r.get("source_section"),
            "label": label,
        })
    return targets


# ── T1 — replication ──────────────────────────────────────────────────────────

def check_analyte_identity(record: dict, drug: str, drug_names: set, papers_dir: Path | None,
                           pd_keys: list[str] | None = None) -> list[dict]:
    """T0 — are the record's V and CL the DRUG's disposition at all?

    A paper that models an endogenous biomarker's turnover under the drug (uric acid under
    allopurinol, Aksenov_2018: V_UA 19 L, CL_I 0.27 L/h) reports a volume and a clearance
    that pass every arithmetic check downstream — they are a real V and CL, of the wrong
    substance. Two deterministic signals, either is enough (pk.analyte):
      (a) a clearance/volume label names a biomarker and not the drug;
      (b) the record is review-secondary and the popPK screen classified the paper
          biomarker_turnover (or judged it not drug PK, naming the biomarker).
    A hit is a hard reject: nothing built from this record describes the drug. The PD records
    of the same paper, if any, are named so the reader is sent where the science is.
    """
    labs = disposition_labels(record, _DISP_CL_IDS | _DISP_VC_IDS)
    hits = [l for l in labs if label_names_biomarker(l, drug_names)]
    prov = record.get("provenance") or {}
    secondary = str(prov.get("source") or "").lower() == "review-secondary"
    why = None
    subject = None
    if papers_dir is not None:
        subject = subject_mismatch_reason(
            papers_dir, str(record.get("stem") or prov.get("stem") or ""), drug_names,
            record.get("measured_compound"))
    own = None
    if not hits:
        # a class entry holds only members without an entry of their own: a paper about one
        # that has its own belongs to that entry (one paper, one folder)
        from pharmacolib import drug_classes
        if drug_classes.is_class(drug):
            title = ""
            try:
                title = str((yaml.safe_load((papers_dir / f"{str(record.get('stem') or prov.get('stem') or '').split('::', 1)[0]}_metadata.yaml")
                             .read_text(encoding="utf-8")) or {}).get("title") or "") if papers_dir else ""
            except Exception:
                pass
            own = drug_classes.own_entry_of(drug, str(record.get("measured_compound") or ""))
            if own is None and not drug_classes.member_names(drug) == []:
                t = drug_classes.own_entry_of(drug, title)
                if t and not any(m.lower() in title.lower() for m in drug_classes.member_names(drug)):
                    own = t
    if own:
        return [_chk("T0_analyte_identity", "identity", "fail", expected=f"{drug} (class: a member without its own entry)",
                     obtained=own[1], blocking_reason="member_has_own_entry",
                     note=f"the paper is about {own[1]}, which has its own entry ({own[0]}) — it is collected there, not in the {drug} class")]
    if not subject and not hits:
        # the folder's drug may be only a co-medication: a record that measures another compound
        # (and whose title never names the drug) describes that compound, not this drug
        from pharmacolib.pk.analyte import measured_compound_mismatch
        subject = measured_compound_mismatch(record, drug_names, papers_dir)
    if hits:
        why = f"disposition label(s) name a biomarker, not {drug}: " + "; ".join(repr(h) for h in hits[:3])
    elif subject:
        why = f"paper subject is not {drug}: {subject}"
    elif secondary and papers_dir is not None:
        stem = str(record.get("stem") or prov.get("stem") or "")
        r = biomarker_paper_reason(poppk_verdict(papers_dir, stem))
        if r:
            why = f"review-secondary record on a paper the screen excluded from drug PK — {r}"
    if not why:
        return [_chk("T0_analyte_identity", "identity", "pass",
                     note="V/CL labels are the drug's (or a metabolite's), no biomarker signal")]
    note = why
    if pd_keys:
        note += " · the biomarker kinetics are in the PD record(s) " + ", ".join(pd_keys[:4])
    return [_chk("T0_analyte_identity", "identity", "fail", expected=f"{drug} (or metabolite)",
                 obtained=(hits[0] if hits else ("paper about another drug" if subject
                                                else "review-secondary")), note=note,
                 blocking_reason=("paper_subject_is_other_drug" if subject and not hits
                                  else "biomarker_kinetics_as_drug_pk"))]


def xcheck_min_agreement() -> float:
    """Below this agreement rate between the primary and a second reader a record is not
    given a verdict that says it reproduces its paper (thresholds.yaml `xcheck_min_agreement`)."""
    from pharmacolib.config_loader import THRESHOLDS
    try:
        return float(THRESHOLDS.get("xcheck_min_agreement", 0.5))
    except (TypeError, ValueError):
        return 0.5


def reader_summaries(cc: dict) -> list[dict]:
    """One summary per DISTINCT second-reader model of a record's `cross_check` block.

    {model, n_compared, n_agree, n_mismatch, n_one_sided, rate, contradicts}. A field counts as
    agreeing when the two values are equal after numeric normalisation (type, rounding to the
    fewer significant figures, 1 % tolerance) — a stored 'mismatch' of 0.312 against 0.312 is
    read as agreement. A reader CONTRADICTS the primary when a field still differs after that
    (a structural mismatch the stored verdict called 'block'); a field only one reader
    extracted is a coverage difference, not a contradiction. Models are canonical
    (`gpt-oss-120b` = `gpt-oss:120b`); the primary's own model is not a reader; a reader that
    answered nothing is not counted."""
    from pharmacolib.pk import scholarv2 as v2
    from pharmacolib.pk import model_ids
    readers = v2.canonical_readers((cc or {}).get("readers") or {})
    primary = (cc or {}).get("primary_model")
    if primary:
        readers.pop(model_ids.canonical(primary), None)
    out = []
    for model, e in sorted(readers.items()):
        if v2.reader_is_empty(e) or not e.get("status_effect"):
            continue
        n_cmp = int(e.get("n_compared") or 0)
        n_ok = int(e.get("n_agree") or 0)
        n_bad = n_one = 0
        for f in e.get("fields") or []:
            ag = f.get("agreement")
            if ag == "mismatch":
                if v2._num(f.get("primary")) is not None and v2._num(f.get("secondary")) is not None \
                        and v2._numeric_agreement(f.get("primary"), f.get("secondary")) in (
                            "exact", "within_tolerance"):
                    n_ok += 1             # equal numbers wrongly stored as a mismatch
                else:
                    n_bad += 1
            elif ag == "only_one_extracted":
                n_one += 1
        out.append({"model": model, "n_compared": n_cmp, "n_agree": n_ok, "n_mismatch": n_bad,
                    "n_one_sided": n_one,
                    "rate": round(n_ok / n_cmp, 3) if n_cmp else None,
                    # an old-format reader that was blocked but lists no field still contradicts
                    "contradicts": n_bad > 0 or (e.get("status_effect") == "block"
                                                 and not e.get("fields"))})
    return out


def check_cross_check(record: dict, min_agreement: float | None = None) -> list[dict]:
    """X1 — did a second reader contradict this extraction?

    Semantics (also in DATA_DICTIONARY.md):
    * skipped — no second reader answered (not cross-checked, or every reader returned nothing).
      The absence of a second reading is not evidence against the first.
    * fail — at least one reader CONTRADICTS the primary on a value (a field differs after
      numeric normalisation) and fewer readers back the primary than contradict it, or the
      lowest reader's agreement rate (agreeing fields over compared fields) is below
      `xcheck_min_agreement` (0.5). A fail caps the record at Needs review.
    * pass (majority) — readers contradict, but at least as many readers back the primary (no
      contradiction, rate at the threshold): with the first reading they outvote it. The
      agreement rate is then the backing readers' lowest.
    * pass — at least one reader answered, none contradicts, the agreement rate reaches the
      threshold. Fields only one reader extracted lower the rate and are counted, but do not
      contradict.
    `obtained` always reads: verdict, agreement rate with its field counts, readers without a
    contradiction out of readers."""
    cc = (record or {}).get("cross_check") or {}
    thr = xcheck_min_agreement() if min_agreement is None else min_agreement
    rs = reader_summaries(cc)
    comb = cc.get("combined") or {}
    if not rs and comb.get("verdict") in ("confirmed", "partial", "disputed") \
            and (comb.get("n_readers") if comb.get("n_readers") is not None else 1) > 0:
        # an older block with the combined verdict but no per-reader fields: use it as it is
        rate0 = cc.get("agreement_rate")
        rs = [{"model": m, "n_compared": 0, "n_agree": 0, "n_mismatch": 0, "n_one_sided": 0,
               "rate": (float(rate0) if rate0 is not None else None),
               "contradicts": comb["verdict"] == "disputed"}
              for m in (comb.get("models") or ["second reader"])[: int(comb.get("n_readers") or 1)]]
    if not rs:
        return [_chk("X1_cross_check", "cross_check", "skipped", severity="blocking",
                     note="no second reading of this record")]
    n_agree = sum(1 for r in rs if not r["contradicts"])
    rates = [r["rate"] for r in rs if r["rate"] is not None]
    rate = min(rates) if rates else None
    n_cmp = sum(r["n_compared"] for r in rs)
    n_fok = sum(r["n_agree"] for r in rs)
    one = sum(r["n_one_sided"] for r in rs)
    contra = [r for r in rs if r["contradicts"]]
    backing = [r for r in rs if not r["contradicts"] and (r["rate"] is None or r["rate"] >= thr)]
    if contra and backing and len(backing) >= len(contra):
        # Outvoted (operator policy 2026-12-03): the first reading and at least as many other
        # readers against the contradicting ones — a second reading disputed, a third agreed.
        # The agreement rate is the backing readers'; the contradiction stays in `obtained`.
        verdict = "majority"
        rates = [r["rate"] for r in backing if r["rate"] is not None]
        rate = min(rates) if rates else None
    elif contra:
        verdict = "disputed"
    elif one:
        verdict = "partial"
    else:
        verdict = "confirmed"
    if comb.get("verdict") == "disputed" and not any(r["contradicts"] for r in rs):
        pass                                   # every stored 'mismatch' was an equal number
    desc = (f"verdict {verdict}; agreement {rate if rate is not None else 'n/a'} "
            f"({n_fok} of {n_cmp} compared fields agree"
            + (f", {one} extracted by one reader only" if one else "")
            + f"); {n_agree} of {len(rs)} reader(s) without a contradiction "
            f"({', '.join(r['model'] for r in rs)})"
            + (f"; outvoted: {', '.join(r['model'] for r in contra)} contradicted, "
               f"{', '.join(r['model'] for r in backing)} agreed with the first reading"
               if verdict == "majority" else ""))
    if verdict == "disputed" or (rate is not None and rate < thr):
        why = "contradicted by a second reader" if verdict == "disputed" else \
            f"agreement {rate} is below {thr}"
        return [_chk("X1_cross_check", "cross_check", "fail", expected="no second reader contradicts",
                     obtained=desc, ratio=rate, tolerance=thr, severity="blocking",
                     note=f"cross-check {why}: {desc}", blocking_reason="cross_check_disputed")]
    return [_chk("X1_cross_check", "cross_check", "pass", obtained=desc, ratio=rate, tolerance=thr,
                 severity="blocking",
                 note=("a reader contradicted the extraction, but the first reading and at least as "
                       "many other readers agree: outvoted" if verdict == "majority"
                       else "a second reader did not contradict the extraction"))]


def check_replication(record: dict, targets: list[dict], sim_metrics: dict,
                      tolerance: float) -> list[dict]:
    """T1. Compare each reference-scenario reported value to the matching simulated metric.
    AUC is recorded but never gated. A value that cannot be compared is `skipped` with the
    precise reason. Always returns at least one entry: a record whose paper gives no
    reference value gets a single `not_run` entry (reason 'no reference values').
    Values are stored in SI with their unit (`expected_unit` / `obtained_unit`)."""
    checks: list[dict] = []
    for tgt in targets:
        q = tgt["quantity"]
        if tgt["scenario"] != _REFERENCE:
            continue                              # covariate scenarios → T2
        if q == "auc":
            sm = sim_metrics.get("auc") or {}
            checks.append(_chk("T1_auc", "replication", "reported_not_gated",
                               expected=tgt["value"], obtained=sm.get("value"), tolerance=tolerance,
                               scenario=_REFERENCE, source=tgt["source"],
                               expected_unit=tgt.get("unit") or None,
                               obtained_unit=sm.get("unit") or None,
                               note="AUC∞=F·Dose/CL is structure-invariant — reported, never gated "
                                    "(values as printed / simulated, not converted)"))
            continue
        if q not in GATED_METRICS:
            continue
        sm = sim_metrics.get(q)
        if sm is None:
            checks.append(_chk(f"T1_{q}", "replication", "skipped", expected=tgt["value"],
                               tolerance=tolerance, scenario=_REFERENCE, source=tgt["source"],
                               expected_unit=tgt.get("unit") or None,
                               reason="no simulated metric",
                               note="no simulated metric for this quantity (single reference sim)"))
            continue
        en, on, ok, note = _reconcile(q, tgt["value"], tgt["unit"], sm["value"], sm["unit"])
        if not ok:
            checks.append(_chk(f"T1_{q}", "replication", "skipped", expected=tgt["value"],
                               obtained=sm["value"], tolerance=tolerance, scenario=_REFERENCE,
                               source=tgt["source"], expected_unit=tgt.get("unit") or None,
                               obtained_unit=sm.get("unit") or None,
                               reason="not comparable", note=note))
            continue
        ratio = on / en if en else None
        status = "pass" if (ratio is not None and abs(ratio - 1.0) <= tolerance) else "fail"
        checks.append(_chk(f"T1_{q}", "replication", status, expected=en, obtained=on,
                           ratio=ratio, tolerance=tolerance, scenario=_REFERENCE,
                           source=tgt["source"], expected_unit=_T1_UNIT.get(q),
                           obtained_unit=_T1_UNIT.get(q),
                           note=f"reported {tgt['value']} {tgt['unit']}→SI vs simulated {sm['unit']}"))
    if not checks:
        checks.append(_chk("T1_replication", "replication", "not_run", reason="no reference values",
                           note="the paper reports no reference value (Cmax, Tmax, half-life, …) "
                                "that this simulation can be compared with"))
    return checks


# ── T2 — covariate scenarios (mandatory when covariates exist) ─────────────────

def check_covariate_scenarios(record: dict, targets: list[dict],
                              metrics_by_scenario: dict, tolerance: float) -> list[dict]:
    """Every covariate scenario the paper reports must be exercised by a matching engineer
    simulation. A record with covariate_effects but no non-reference scenario simulated is a
    FAIL (covariates_not_exercised) — the engineer's single biggest failure mode. A scenario
    whose simulated metrics equal the reference within 1e-6 while the paper differs is a FAIL
    (covariates_defaulted_away)."""
    # covariate effects now live as equation-variable (Q900) rows carrying a structured `form`
    has_cov = any(p.get("parameter_id") == "Q900" and p.get("form")
                  for p in record.get("parameters", []))
    cov_defs = record.get("covariate_definitions") or {}
    if not (has_cov or cov_defs):
        return [_chk("T2_covariates", "covariate", "skipped", note="no covariate effects in record")]

    scen_targets = [t for t in targets
                    if t["scenario"] != _REFERENCE and t["quantity"] in GATED_METRICS]
    simulated = {s for s in metrics_by_scenario if s != _REFERENCE}
    # Phenotype runs (pgx:<phenotype>, phenotype_runs) exercise a covariate only when every
    # covariate of the record is one of those phenotypes: a genotype run says nothing about a
    # weight or age effect the same record carries.
    pgx_codes = {_pheno_code(s[4:]) for s in simulated if s.startswith("pgx:")} - {None}
    if pgx_codes:
        covs = {str(p.get("covariate")) for p in record.get("parameters", [])
                if p.get("parameter_id") == "Q900" and p.get("form") and p.get("covariate")}
        covs |= {str(k) for k in cov_defs}
        uncovered = sorted(c for c in covs if _pheno_code(c) not in pgx_codes)
        if uncovered:
            return [_chk("T2_covariates_not_exercised", "covariate", "fail",
                         scenario="(all)", tolerance=tolerance,
                         note=("the phenotype scenarios were simulated, but not the covariates "
                               + ", ".join(uncovered)),
                         blocking_reason="covariates_not_exercised")]
    if not simulated:
        return [_chk("T2_covariates_not_exercised", "covariate", "fail",
                     scenario="(all)", tolerance=tolerance,
                     note=("record has covariate_effects but the engineer simulated only the "
                           "reference individual — covariate scenarios were not exercised"),
                     blocking_reason="covariates_not_exercised")]

    ref = metrics_by_scenario.get(_REFERENCE, {})
    checks: list[dict] = []
    for tgt in scen_targets:
        scen, q = tgt["scenario"], tgt["quantity"]
        sm = (metrics_by_scenario.get(scen) or {}).get(q)
        if sm is None:
            checks.append(_chk(f"T2_{scen}_{q}", "covariate", "fail", scenario=scen,
                               expected=tgt["value"], tolerance=tolerance, source=tgt["source"],
                               note=f"paper reports scenario {scen} but it was not simulated",
                               blocking_reason="covariates_not_exercised"))
            continue
        rm = (ref or {}).get(q)
        # degeneracy: scenario identical to reference while the paper says it differs
        if rm is not None and abs(_num(sm["value"]) - _num(rm["value"])) <= 1e-6:
            en, _, ok, _ = _reconcile(q, tgt["value"], tgt["unit"], rm["value"], rm["unit"])
            differs = ok and en and abs((_num(rm["value"]) / en) - 1.0) > tolerance
            if differs:
                checks.append(_chk(f"T2_{scen}_{q}", "covariate", "fail", scenario=scen,
                                   expected=tgt["value"], obtained=sm["value"], tolerance=tolerance,
                                   source=tgt["source"],
                                   note="scenario metric identical to reference — covariate defaulted away",
                                   blocking_reason="covariates_defaulted_away"))
                continue
        en, on, ok, note = _reconcile(q, tgt["value"], tgt["unit"], sm["value"], sm["unit"])
        if not ok:
            checks.append(_chk(f"T2_{scen}_{q}", "covariate", "skipped", scenario=scen,
                               expected=tgt["value"], obtained=sm["value"], source=tgt["source"],
                               tolerance=tolerance, note=note))
            continue
        ratio = on / en if en else None
        status = "pass" if (ratio is not None and abs(ratio - 1.0) <= tolerance) else "fail"
        checks.append(_chk(f"T2_{scen}_{q}", "covariate", status, scenario=scen, expected=en,
                           obtained=on, ratio=ratio, tolerance=tolerance, source=tgt["source"]))
    return checks


# ── T2b — phenotype scenarios (PGx) ───────────────────────────────────────────

def _pheno_code(label) -> str | None:
    """'Poor' / 'pm' / 'Poor metabolizer' → 'PM' (NM for EM), else None."""
    from pharmacolib.pgx_phenotypes import code_of
    s = str(label or "").strip()
    return code_of(s) or code_of(f"{s} metabolizer")


def _template_fmu(name: str) -> Path | None:
    """A model template's FMU: the KB's template cache, else the site's published copy."""
    for d in (paths.KB / "_templates" / "fmu", paths.docs_dir() / "models" / "fmu"):
        if name and (d / name).is_file():
            return d / name
    return None


def phenotype_runs(params_json: Path) -> tuple[dict, str]:
    """({phenotype: {observable: metrics}}, note) for a model whose payload carries a PGx
    phenotype block (pk.engineer_pgx): the template FMU run once per phenotype, the reference
    phenotype included, each with that phenotype's parameter overrides — what the site's
    phenotype simulator runs. Empty when there is no block, FMU or fmpy."""
    try:
        pl = json.loads(params_json.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return {}, ""
    pg = pl.get("pgx") or {}
    phen = pg.get("phenotypes") or {}
    if not phen or not any(phen.values()):
        return {}, ""
    fmu = _template_fmu(str(pl.get("template_fmu") or ""))
    if fmu is None:
        return {}, f"template FMU {pl.get('template_fmu')!r} not found"
    try:
        from fmpy import simulate_fmu
    except ImportError:
        return {}, "fmpy not installed"
    obs = [str(o) for o in pl.get("observables") or []]
    stop = float(pl.get("stop_time") or 86400.0)
    out = {}
    for ph, over in phen.items():
        try:
            res = simulate_fmu(str(fmu), start_values={**pl.get("parameters", {}), **(over or {})},
                               stop_time=stop, output=obs, output_interval=stop / 2000,
                               logger=lambda *a, **k: None)
        except Exception as e:                     # an FMU that will not run is not the record's fault
            return {}, f"phenotype run failed: {type(e).__name__}: {e}"
        t = [float(x) for x in res["time"]]
        out[str(ph)] = {o: _trace_metrics(t, [float(x) for x in res[o]]) for o in obs}
    return out, f"{fmu.name}, {len(out)} phenotypes"


def check_phenotype_scenarios(runs: dict, reference: str, note: str = "") -> list[dict]:
    """Every non-reference phenotype must move the model: some observable's Cmax or AUC differs
    from the reference phenotype's run (same FMU, same regimen) by more than 0.1 %. A phenotype
    whose run equals the reference had its effect lost on the way into the model
    (covariates_defaulted_away). The paper reports no per-phenotype curve to compare with, so
    this is about the effect being there, not its size."""
    ref = runs.get(reference) or {}
    checks = []
    for ph, by_obs in runs.items():
        if ph == reference:
            continue
        moved = []
        for o, m in by_obs.items():
            for q in ("cmax", "auc"):
                v, r = (m.get(q) or {}).get("value"), ((ref.get(o) or {}).get(q) or {}).get("value")
                if v is not None and r:
                    moved.append((abs(v / r - 1.0), f"{o} {q} {100 * (v / r - 1.0):+.0f} %"))
        moved.sort(reverse=True)
        if moved and moved[0][0] > 1e-3:
            checks.append(_chk(f"T2_pgx_{ph}", "covariate", "pass", scenario=f"pgx:{ph}",
                               note=f"{ph} vs {reference}: " + ", ".join(t for _, t in moved[:3])
                               + (f" ({note})" if note else "")))
        else:
            checks.append(_chk(f"T2_pgx_{ph}", "covariate", "fail", scenario=f"pgx:{ph}",
                               note=f"{ph} runs identical to {reference} — the phenotype's "
                                    "effect does not reach the model",
                               blocking_reason="covariates_defaulted_away"))
    return checks


# ── T3 — construction consistency (scholar → engineer faithfulness) ────────────

# The same concentration has several spellings. PK_1C declares `C_central` as an alias of
# `central.cport.c` (PK_1C.mo:36), the engineer simulates the compartment variable `central.C`,
# and result_var_for() names the alias — so a correct model reported `central.C` against an
# expected `C_central` and failed. That was every one of the 222 T3_output_variable failures in
# the first corpus-wide review: alias noise, not a single real mismatch.
#
# Comparing the COMPARTMENT the variable belongs to keeps the check's teeth: what it exists to
# catch is a model that outputs the dosed parent where the record measures the metabolite, and
# central vs metabolite still differ after normalisation.
def _canon_output_var(v: object) -> str:
    s = str(v or "").strip()
    s = re.sub(r"\.cport\.c$", "", s, flags=re.I)   # central.cport.c -> central
    s = re.sub(r"\.C$", "", s)                       # central.C       -> central
    s = re.sub(r"^C_", "", s)                        # C_central       -> central
    s = re.sub(r"_C$", "", s)                        # Metabolite_C    -> Metabolite
    return s.lower()


def _same_output_var(obtained: object, expected: object) -> bool:
    return _canon_output_var(obtained) == _canon_output_var(expected)


def check_construction_consistency(record: dict, mo_text: str, deviation: dict,
                                   sim: dict) -> list[dict]:
    """Faithfulness of the engineer's model to the scholar record — neither agent can
    self-detect these. Reads the emitted .mo and .deviation.json; never the paper."""
    checks: list[dict] = []
    mo = mo_text or ""
    mo_low = mo.lower()
    defaulted: list = []
    for d in (deviation or {}).get("deviations", []):     # engineer's defaulted list
        if d.get("kind") == "defaulted_parameters":
            defaulted = list(d.get("detail") or [])

    # (a) parameter coverage — every scholar structural param is emitted OR defaulted-with-
    # reason. Match by the Modelica base-class token the id maps to (the .mo uses Cl/Vd/ka/
    # Tlag/k12/k21, NOT the scholar names, and value_si is transformed on emission), never a
    # brittle name/number match.
    # Structural disposition params only — residual-error / PD / dosing-design params
    # (add_error, EC50, D1, …) are legitimately absent from the structural PK model.
    params = [p for p in record.get("parameters", []) if p.get("value") is not None
              and p.get("parameter_id") in _MO_TOKENS]
    if str(record.get("topology_template") or "") == "retention" and mo:
        # A retention function's parameters (λ_i or t½_i, A_i) have no Cl/Vd token: the model
        # carries them as the arrays nPool / A / Tb, which must equal the scholar record's fit.
        from pharmacolib.pk import retention as _ret
        fit = _ret.fit(record)

        def _arr(name):
            m = re.search(rf"\b{name}\s*=\s*\{{([^}}]*)\}}", mo)
            return [_num(x) for x in m.group(1).split(",")] if m else None

        n_m = re.search(r"\bnPool\s*=\s*(\d+)", mo)
        got_a, got_tb = _arr("A"), _arr("Tb")
        want_tb = fit["Tb_s"]
        bad = []
        if not n_m or int(n_m.group(1)) != fit["n_pool"]:
            bad.append(f"nPool {n_m.group(1) if n_m else None} vs {fit['n_pool']} pool(s)")
        for name, got, want in (("A", got_a, fit["A"]), ("Tb", got_tb, want_tb)):
            if want is None or any(w is None for w in want):
                if not any(str(d).startswith(f"{name}[") for d in defaulted):
                    bad.append(f"{name} not reported and not declared defaulted")
            elif got is None or len(got) != len(want) or any(
                    g is None or abs(g - w) > 1e-9 * max(abs(w), 1e-300)
                    for g, w in zip(got, want)):
                bad.append(f"{name} emitted {got} vs record {want}")
        checks.append(_chk("T3_param_coverage", "construction", "fail" if bad else "pass",
                           expected=f"{fit['n_pool']} pool(s) with their shares and half-times",
                           obtained="; ".join(bad) or "nPool, A and Tb match the record",
                           note=("retention arrays differ from the scholar record: "
                                 + "; ".join(bad)) if bad else
                                "retention pools emitted as read (nPool, A, Tb)"))
        params = []                     # handled above; skip the token coverage below
    elif not params:
        checks.append(_chk("T3_param_coverage", "construction", "skipped",
                           note="no structural disposition parameters in record"))
    elif not mo:
        checks.append(_chk("T3_param_coverage", "construction", "skipped",
                           note="no emitted model to inspect (engineer build absent)"))
    else:
        missing = []
        for p in params:
            pid = p.get("parameter_id")
            toks = _MO_TOKENS.get(pid, ())
            name_tok = re.sub(r"[^a-z0-9]", "", (p.get("name") or "").lower())
            # a parent–metabolite template numbers its slots (Vd1, Vd2m2, CLm1, qm21_m22):
            # the token may carry a compartment number and a metabolite suffix
            covered = any(re.search(rf"\b{t}\d*(?:m\d+)?(?![a-z])", mo_low) for t in toks) \
                or (name_tok and name_tok in re.sub(r"[^a-z0-9]", "", mo_low)) \
                or any(name_tok and name_tok in re.sub(r"[^a-z0-9]", "", str(x).lower())
                       for x in defaulted)
            if not covered:
                missing.append(p.get("name") or pid)
        checks.append(_chk("T3_param_coverage", "construction",
                           "fail" if missing else "pass",
                           expected=f"{len(params)} scholar param(s) emitted or defaulted",
                           obtained=f"{len(params) - len(missing)} covered",
                           note=(f"neither emitted nor in defaulted[]: {missing}" if missing
                                  else "all structural parameters accounted for")))

    derived_params = (deviation or {}).get("derived_parameters") or []
    if derived_params:
        missing_derived = []
        for d in derived_params:
            token = re.sub(r"[^A-Za-z0-9_]", "", str(d.get("modelica_parameter") or "Cl"))
            ref = f"{token}_ref"
            match = re.search(rf"\bparameter\s+Real\s+{re.escape(ref)}\s*=\s*"
                              r"([-+]?\d+(?:\.\d*)?(?:[eE][-+]?\d+)?)", mo)
            bound = re.search(rf"\b{re.escape(token)}\s*=\s*{re.escape(ref)}\b", mo)
            expected_si = _num(d.get("value_si"))
            emitted_si = _num(match.group(1)) if match else None
            matches_value = (expected_si is not None and emitted_si is not None
                             and abs(expected_si - emitted_si)
                             <= max(1e-14, abs(expected_si) * 1e-8))
            if not (bound and matches_value):
                missing_derived.append(d.get("name") or d.get("parameter_id") or token)
        checks.append(_chk("T3_derived_parameters", "construction",
                           "fail" if missing_derived else "pass",
                           expected=f"{len(derived_params)} deterministic parameter derivation(s) emitted",
                           obtained=(f"not correctly bound: {missing_derived}" if missing_derived
                                     else "derived values and bindings match the report"),
                           note="rate-derived clearance must be the value the Modelica model uses"))

    # (b) apparent invariant — apparent parameterization ⇒ F==1, Fm==1, no molar correction
    if str(record.get("parameterization", "")).startswith("apparent"):
        viol = []
        ba = record.get("bioavailability") or {}
        if ba.get("form") == "constant":
            bt = _num(ba.get("theta"))
            if bt is not None and bt < 0.999:
                viol.append(f"F={ba.get('theta')} with apparent parameterization")
        meta = record.get("metabolite") or {}
        fm = _num(meta.get("fraction_metabolized"))
        if fm is not None and fm < 0.999:
            viol.append(f"Fm={fm} with apparent parameterization")
        m = re.search(r"\bparameter\s+Real\s+F\s*=\s*([0-9.]+)", mo)
        if m and float(m.group(1)) < 0.999:
            viol.append(f"emitted F={m.group(1)}")
        checks.append(_chk("T3_apparent_invariant", "construction",
                           "fail" if viol else "pass",
                           obtained="; ".join(viol) or "F=Fm=1, no molar correction",
                           note="apparent params must not be double-corrected"))

    # (c) rate-constant vs clearance — a rate_constant edge must be converted CL = k·V
    for lk in record.get("links") or []:
        if lk.get("link_parameter_kind") == "rate_constant":
            lp = str(lk.get("link_parameter") or "")
            # engineer flags a mismatch it could not convert in defaulted[]
            mism = any("unit_class_mismatch" in str(x) or "rate→clearance" in str(x)
                       for x in defaulted)
            converted = bool(re.search(r"formation_rate\s*=.*\*|=\s*[A-Za-z_]+\s*\*\s*V", mo))
            status = "fail" if (mism and not converted) else "pass"
            checks.append(_chk("T3_rate_constant_conversion", "construction", status,
                               expected=f"{lp} (rate_constant) → CL = k·V",
                               obtained="converted (k·V found)" if converted else
                                        ("unit_class_mismatch flagged, not converted" if mism
                                         else "no explicit k·V edge found in model"),
                               note="rate constant must not be used raw as a clearance"))
            break

    # (d) shared parameters bound to one value across compounds
    shared = record.get("shared_parameters") or []
    three_m = bool(re.search(r"\bextends\s+[\w.]*PK_3M_", mo))
    if shared and three_m:
        # a parent–metabolite template has a slot per compound (Vd1m1, CLm2 …): the same
        # parameter NAME for parent and metabolite is two parameters, not one bound twice
        checks.append(_chk("T3_shared_parameters", "construction", "skipped",
                           note="parent–metabolite template: every compound has its own slot"))
    elif shared:
        ext = re.search(r"\bextends\s+[\w.]+\s*\((.*?)\);", mo, flags=re.S)
        mods = (ext.group(1) if ext else mo).lower()
        dup = []
        for sp in shared:
            nm = re.sub(r"[^a-z0-9]", "", str(sp.get("param") or "").lower())
            if nm and len(re.findall(rf"\b{re.escape(nm)}\b", mods)) > 2:
                dup.append(sp.get("param"))
        checks.append(_chk("T3_shared_parameters", "construction",
                           "fail" if dup else "pass",
                           expected=f"{len(shared)} shared param(s) bound once",
                           obtained=f"possibly duplicated: {dup}" if dup else "bound once",
                           note="shared params must bind one value to both compartments"))

    # (e) measured compound == simulated output variable (not the dosed compound)
    expected_var = result_var_for(record)
    sim_var = ((sim or {}).get("series") or {}).get("variable") or (sim or {}).get("variable")
    if sim_var:
        checks.append(_chk("T3_output_variable", "construction",
                           "pass" if _same_output_var(sim_var, expected_var) else "fail",
                           expected=f"{expected_var} (measured={record.get('measured_compound')})",
                           obtained=sim_var,
                           note="output must be the measured/analyte compartment"))

    # (f) topology template == engineer's emitted template (extends base class)
    tmpl = str(record.get("topology_template") or "")
    m = re.search(r"extends\s+[\w.]*\.((?:PK|TK)_[A-Za-z0-9_]+)", mo)
    emitted = m.group(1) if m else None
    if emitted and tmpl and tmpl not in ("route_to_review", "manual_model_class"):
        fam = {"1C": "PK_1C", "2C": "PK_2C", "3C": "PK_3C",
               "general_linear": "PK_General_Linear",
               # parent→metabolite records are built on PK_3M_9C (PK_Parent_Metabolite retired)
               "parent_metabolite": "PK_3M_9C",
               "retention": "TK_Retention"}.get(tmpl)
        # A record the engineer built on a parent–metabolite template (template_fit, see
        # engineer_agent.three_m_template) keeps its interpret topology_template; the template
        # it was BUILT with is the one to check.
        from pharmacolib.pk.engineer_agent import _3M_CLASS, three_m_template
        t3m = three_m_template(record)
        if t3m:
            tmpl, fam = t3m, _3M_CLASS[t3m]
        ok = bool(fam and emitted.startswith(fam))
        checks.append(_chk("T3_topology_template", "construction", "pass" if ok else "fail",
                           expected=f"{tmpl} → {fam}*", obtained=emitted,
                           note="engineer template must match the scholar topology"))
    return checks


# ── T3m — the metabolites of a parent–metabolite model (PK_3M_*) ─────────────────
#
# T1 compares the paper's numbers with ONE simulated curve, the measured molecule's. A PK_3M
# model simulates the parent and up to two metabolites, and a paper that reports "Cmax of
# H4" beside the parent's would have had that value compared with the PARENT's curve. Each
# metabolite is judged on its own: built from its own numbers, simulated, replicating its
# own reported values, and converted molecule-for-molecule (a missing molar mass is a caveat,
# not a fault — the model then forms 1 mg per mg).

def _molecule_of_target(tgt: dict, metabolites: list[str]) -> str | None:
    """The metabolite a reported value is about, from its label ('H4 Cmax'), or None."""
    label = str(tgt.get("label") or "")
    hits = [m for m in metabolites
            if re.search(rf"(?<![\w-]){re.escape(m)}(?![\w-])", label, re.I)]
    return hits[0] if len(hits) == 1 else None


def check_metabolites(record: dict, mo_text: str, sim: dict, targets: list[dict],
                      tolerance: float) -> list[dict]:
    from pharmacolib.pk.engineer_agent import three_m_template
    from pharmacolib.export.fmu import parameters_from_text
    if not mo_text or not three_m_template(record) or "PK_3M_" not in mo_text:
        return []
    p = parameters_from_text(mo_text)
    outs = (sim or {}).get("outputs") or {}
    metabs = [m.get("name") for m in (record.get("metabolites") or [])[:2] if m.get("name")]
    checks: list[dict] = []
    for i, name in enumerate(metabs, start=1):
        need = {"V": p.get(f"Vd1m{i}", 0), "CL": p.get(f"CLm{i}", 0),
                "formation": p.get(f"q1_m{i}1", 0)}
        missing = [k for k, v in need.items() if not v or v <= 0]
        checks.append(_chk(f"T3_metabolite_built[{name}]", "construction",
                           "fail" if missing else "pass",
                           expected="own V, CL and formation clearance > 0",
                           obtained={k: v for k, v in need.items()},
                           note=(f"{name}: {', '.join(missing)} not set — the metabolite's "
                                 f"compartment would be the template default") if missing
                           else f"{name} = compartment M{i} with its own numbers"))
        om = outs.get(f"C_M{i}") or {}
        if not outs:
            checks.append(_chk(f"T3_metabolite_output[{name}]", "construction", "skipped",
                               note="the simulation recorded no per-molecule outputs"))
        else:
            ok = isinstance(om.get("cmax"), (int, float)) and om["cmax"] > 0
            checks.append(_chk(f"T3_metabolite_output[{name}]", "construction",
                               "pass" if ok else "fail", obtained=om.get("cmax"),
                               note=f"C_M{i} ({name}) must rise above 0 when the parent is dosed"))
        mw_ok = p.get("MW", 0) > 0 and p.get(f"MW_m{i}", 0) > 0
        checks.append(_chk(f"T3_molar_mass[{name}]", "molar", "pass" if mw_ok else "fail",
                           obtained={"MW": p.get("MW", 0), f"MW_m{i}": p.get(f"MW_m{i}", 0)},
                           note="formation is molecule-for-molecule" if mw_ok else
                           "a molar mass is missing: the model forms 1 mg of metabolite per mg "
                           "of parent converted, not one molecule per molecule",
                           blocking_reason=None if mw_ok else f"molar_mass_missing:{name}"))
        # the paper's own numbers for this metabolite, against this metabolite's curve
        for tgt in targets:
            if tgt["scenario"] != _REFERENCE or tgt["quantity"] not in ("cmax", "tmax") \
                    or _molecule_of_target(tgt, metabs) != name \
                    or name.lower() == str(record.get("measured_compound") or "").lower():
                continue
            q = tgt["quantity"]
            val = om.get(q)
            if not isinstance(val, (int, float)):
                checks.append(_chk(f"T1_{q}[{name}]", "replication", "skipped",
                                   expected=tgt["value"], tolerance=tolerance,
                                   scenario=_REFERENCE, source=tgt["source"],
                                   note=f"no simulated {q} for {name}"))
                continue
            sm = {"value": float(val), "unit": "kg/m3"} if q == "cmax" \
                else {"value": float(val) / 3600.0, "unit": "h"}
            en, on, ok, note = _reconcile(q, tgt["value"], tgt["unit"], sm["value"], sm["unit"])
            if not ok:
                checks.append(_chk(f"T1_{q}[{name}]", "replication", "skipped",
                                   expected=tgt["value"], obtained=sm["value"],
                                   tolerance=tolerance, scenario=_REFERENCE,
                                   source=tgt["source"], note=note))
                continue
            ratio = on / en if en else None
            checks.append(_chk(f"T1_{q}[{name}]", "replication",
                               "pass" if ratio is not None and abs(ratio - 1) <= tolerance
                               else "fail", expected=en, obtained=on, ratio=ratio,
                               tolerance=tolerance, scenario=_REFERENCE, source=tgt["source"],
                               note=f"{name}: {tgt['unit']}→SI vs simulated C_M{i}"))
    return checks


# ── T6 — deviation adjudication (LLM allowed; cannot set status) ────────────────

_STRUCTURAL_DEV_KINDS = {"defaulted_parameters", "invented_absorption", "manual_model_class",
                         "unit_class_mismatch"}


def _deterministic_adjudicate(deviations: list[dict]) -> list[dict]:
    """LLM-free fallback: a deviation is 'quantified' if its detail carries numbers/bounds;
    defaults are acceptable only when explicitly classified as a model convention."""
    out = []
    for i, d in enumerate(deviations):
        kind = d.get("kind", "")
        detail = str(d.get("detail", ""))
        default_provenance = d.get("provenance") or {}
        if kind == "defaulted_parameters" and default_provenance:
            names = list(d.get("detail") or [])
            unsupported = [n for n in names
                           if (default_provenance.get(n) or {}).get("class") != "convention"]
            out.append({"deviation_id": kind, "acceptable": not unsupported,
                        "quantified": all(n in (d.get("values") or {}) for n in names),
                        "reason": ("source estimate missing for " + ", ".join(map(str, unsupported))
                                   if unsupported else "documented model convention")})
            continue
        # A defaulted-parameter deviation is quantified when the engineer says what value
        # each default took (`values`); 'Tlag' alone carries no digit and every enteral
        # record without a reported lag was failing T6 on that convention.
        quantified = (bool(re.search(r"\d", detail)) or bool(d.get("values"))) \
            and kind != "manual_model_class"
        acceptable = kind not in ("manual_model_class", "invented_absorption")
        out.append({"deviation_id": kind or f"dev{i}", "acceptable": acceptable,
                    "quantified": quantified, "reason": "deterministic fallback"})
    return out


def adjudicate_deviations(deviation: dict, record: dict, backend_fn) -> tuple[dict, list[dict]]:
    """T6. LLM judges each deviation documented+quantified vs unbounded/undocumented; the
    STATUS is set deterministically: any acceptable:no OR (quantified:no on a structural
    deviation) → fail. Returns (Check, adjudications)."""
    deviations = (deviation or {}).get("deviations", []) or []
    if not deviations:
        return (_chk("T6_deviations", "deviation", "pass", note="no engineer deviations to adjudicate"),
                [])

    adjuds: list[dict] = []
    if backend_fn is not None:
        listing = "\n".join(
            f"- {d.get('kind')} | {str(d.get('detail'))[:240]}"
            + (f" | values={d.get('values')} | provenance={d.get('provenance')}"
               if d.get("kind") == "defaulted_parameters" else "")
            for d in deviations)
        prompt = (
            "You audit an automated PK model builder's DEVIATIONS from a published model. "
            "For EACH deviation decide whether it is DOCUMENTED and QUANTIFIED (a concrete, "
            "bounded effect, e.g. 'Tmax +1 h, floor 5.4 h; AUC and t½ exact') or "
            "UNBOUNDED/UNDOCUMENTED. Do NOT decide acceptance of the whole model.\n\n"
            "Reply as flat lines, one per deviation, EXACTLY:\n"
            "deviation_id | acceptable(yes/no) | quantified(yes/no) | short reason\n\n"
            f"DEVIATIONS:\n{listing}")
        try:
            resp = backend_fn().complete(
                "You are a meticulous PK model reviewer. Output only the requested flat lines.",
                prompt) or ""
            for line in resp.splitlines():
                if "|" not in line:
                    continue
                parts = [p.strip() for p in line.split("|")]
                if len(parts) < 4:
                    continue
                adjuds.append({"deviation_id": parts[0].lstrip("- "),
                               "acceptable": parts[1].lower().startswith("y"),
                               "quantified": parts[2].lower().startswith("y"),
                               "reason": parts[3][:200]})
        except Exception as e:
            print(f"[reviewer_agent]   T6 LLM failed ({e}); using deterministic fallback")
    if not adjuds:
        adjuds = _deterministic_adjudicate(deviations)

    kind_by_id = {d.get("kind"): d for d in deviations}
    # The LLM can explain a default, but cannot reclassify a library stand-in as paper
    # evidence. Only a machine-stamped convention (currently Tlag=0) is automatically
    # acceptable; a missing estimate such as oral F or ka routes back to the scholar.
    default_dev = kind_by_id.get("defaulted_parameters") or {}
    default_provenance = default_dev.get("provenance") or {}
    if default_provenance:
        names = list(default_dev.get("detail") or [])
        unsupported = [n for n in names
                       if (default_provenance.get(n) or {}).get("class") != "convention"]
        accepted = not unsupported
        quantified = all(n in (default_dev.get("values") or {}) for n in names)
        existing = next((a for a in adjuds
                         if a.get("deviation_id") == "defaulted_parameters"), None)
        policy_result = {"deviation_id": "defaulted_parameters", "acceptable": accepted,
                         "quantified": quantified,
                         "reason": ("source estimate missing for " + ", ".join(map(str, unsupported))
                                    if unsupported else "documented model convention")}
        if existing is None:
            adjuds.append(policy_result)
        else:
            existing.update(policy_result)

    fail_reasons = []
    for a in adjuds:
        dev = kind_by_id.get(a["deviation_id"], {})
        structural = (dev.get("kind") in _STRUCTURAL_DEV_KINDS)
        if not a["acceptable"]:
            fail_reasons.append(f"{a['deviation_id']}: not acceptable")
        elif structural and not a["quantified"]:
            fail_reasons.append(f"{a['deviation_id']}: structural deviation not quantified")
    status = "fail" if fail_reasons else "pass"
    blocking_reason = None
    if default_provenance:
        unsupported = [n for n in (default_dev.get("detail") or [])
                       if (default_provenance.get(n) or {}).get("class") != "convention"]
        if unsupported:
            blocking_reason = ("unreported model parameter default(s): "
                               + ", ".join(map(str, unsupported)))
    return (_chk("T6_deviations", "deviation", status,
                 obtained="; ".join(fail_reasons) or "all deviations documented+quantified",
                 note="LLM adjudication → deterministic rule",
                 blocking_reason=blocking_reason), adjuds)


# ── T4 — score ─────────────────────────────────────────────────────────────────

def _fraction_pass(checks: list[dict], kinds: set[str]) -> float | None:
    applicable = [c for c in checks if c["kind"] in kinds and c["status"] in ("pass", "fail")]
    if not applicable:
        return None
    return sum(1 for c in applicable if c["status"] == "pass") / len(applicable)


def _load_crosscheck(scholar_dir: Path, interp: dict) -> dict:
    """{interpret key: {"extraction_agreement": rate}} for score().

    The scholar's two-model cross-check writes papers/_xcheckv2.yaml as
    {stem: {"cross_check": {"status_effect", "summary": {"agreement_rate"}, ...}}} and stamps
    the same verdict onto each interpret model as model["cross_check"]["agreement_rate"].
    This reader used to open "_crosscheckv2.yaml" — a file nothing writes — so
    extraction_agreement was always the 1.0 default (S5). The model stamp is preferred (it
    follows split keys), the cache is the fallback, and the legacy file name is still read
    last so an old KB keeps its numbers. A key absent from all three (no cross-check ran,
    --no-xcheck) stays absent, which score() treats as unchecked (1.0) as before.
    """
    out: dict = {}
    legacy = _load_yaml(scholar_dir / "_crosscheckv2.yaml")
    for k, v in (legacy or {}).items():
        if isinstance(v, dict) and v.get("extraction_agreement") is not None:
            out[k] = {"extraction_agreement": v["extraction_agreement"]}
    cache = _load_yaml(scholar_dir / "_xcheckv2.yaml")
    for k, v in (cache or {}).items():
        rate = (((v or {}).get("cross_check") or {}).get("summary") or {}).get("agreement_rate")
        if rate is not None:
            out[k] = {"extraction_agreement": rate}
    for k, m in (interp or {}).items():
        rate = ((m or {}).get("cross_check") or {}).get("agreement_rate")
        if rate is not None:
            out[k] = {"extraction_agreement": rate}
    return out


def unsourced_counts(record: dict, defaulted: list | None) -> tuple[int, int]:
    """(numerator, denominator) of the unsourced fraction, on the SAME parameters as
    T3_param_coverage: the record's structural disposition parameters (those with a Modelica
    token in `_MO_TOKENS`) plus every parameter the engineer had to default that the record
    has no row for. A structural parameter is unsourced when the engineer defaulted it or its
    `source` says it was assumed, generated or invented; a defaulted parameter with no record
    row is unsourced by definition."""
    params = [p for p in record.get("parameters", [])
              if p.get("value") is not None and p.get("parameter_id") in _MO_TOKENS]
    dflt = {str(d) for d in (defaulted or []) if str(d).strip()}
    squash = lambda t: re.sub(r"[^a-z0-9]", "", str(t or "").lower())
    matched: set[str] = set()
    n_unsourced = 0
    for p in params:
        tok = squash(p.get("name"))
        hit = {d for d in dflt if tok and tok in squash(d)}
        matched |= hit
        if hit or any(t in str(p.get("source", "")).lower() for t in _UNSOURCED):
            n_unsourced += 1
    extra = len(dflt - matched)
    return n_unsourced + extra, len(params) + extra


def score(record: dict, scholar_val: dict, crosscheck: dict, checks: list[dict],
          defaulted: list[str]) -> dict:
    """Five independent components. `replication_fidelity` is the share of passed T1/T2
    comparisons discounted by the unsourced fraction (so a tuned-to-match model scores worse
    than a fully sourced one that is merely close); it is None — not applicable — when no
    value of the paper could be compared. `unsourced_numerator` / `unsourced_denominator`
    give the fraction's counts (see `unsourced_counts`)."""
    sv_scores = (scholar_val or {}).get("scores") or {}
    prov = float(sv_scores.get("provenance_completeness", 0.0) or 0.0)
    internal = float(sv_scores.get("internal_consistency", 0.0) or 0.0)
    agree = crosscheck.get("extraction_agreement")
    agree = float(agree) if agree is not None else 1.0

    rep = _fraction_pass(checks, {"replication", "covariate"})
    constr = _fraction_pass(checks, {"construction"})

    num, den = unsourced_counts(record, defaulted)
    frac_unsourced = (num / den) if den else 0.0
    rep_fid = None if rep is None else rep * (1.0 - frac_unsourced)

    return {
        "provenance_completeness": round(prov, 3),
        "internal_consistency": round(internal, 3),
        "extraction_agreement": round(agree, 3),
        "replication_fidelity": None if rep_fid is None else round(rep_fid, 3),
        "construction_fidelity": round(constr if constr is not None else 0.0, 3),
        "_unsourced_fraction": round(frac_unsourced, 3),
        "unsourced_numerator": num,
        "unsourced_denominator": den,
    }


# ── T5 — decide ─────────────────────────────────────────────────────────────────

# Checks that are RECORDED and SCORED but never set a status. T2 asks whether the engineer
# exercised the record's covariate scenarios — a gap in what was BUILT, not evidence that the
# extraction is wrong. It was the only failure on 135 otherwise-perfect records, and it put
# every one of them in front of a human.
ADVISORY_CHECK_KINDS = {"covariate", "molar"}

# the reviewer's verdicts that say the model reproduces its paper — only with a passed check
# against a value the paper reported (replicated()); otherwise the verdict is 'simulated'
REPRODUCES = ("curated_candidate", "accepted_with_caveats")


def replicated(checks: list[dict]) -> bool:
    """True when at least one replication check (T1: the simulation against a value the paper
    reported) passed."""
    return any(c.get("kind") == "replication" and c.get("status") == "pass"
               for c in checks or [])


def param_derived(record: dict) -> str | None:
    """The blocking reason of a record built from reported values (not a fitted model), or None.

    review_params builds a 1C/2C model from a paper's reference values — NCA CL and t½, a
    review's typical CL/V, a PD paper's PK — when the paper fitted none (bupivacaine
    Venkatachalam_2022, defibrotide Tocchetti_2016, both screened is_poppk=no). It runs, but it
    is not the paper's model, so it never passes as Simulated: it is held at needs_review for a
    person to judge, and the reason says how it was made. A record built by an older scholar,
    before the field existed, is recognised by its review-secondary provenance."""
    der = record.get("derivation") or {}
    if der.get("kind") != "param_derived" and \
            (record.get("provenance") or {}).get("source") != "review-secondary":
        return None
    src = {"pk_descriptive": "a non-compartmental / descriptive PK analysis",
           "pd_descriptive": "a descriptive PD paper's PK values",
           "review": "a review's consolidated values"}.get(str(der.get("source") or ""),
                                                          "the paper's reported values")
    derived = any("derived from CL·t½/ln2" in str(f) for f in record.get("interpretation_flags") or []) \
        or der.get("volume") == "CL·t½/ln2"
    return (f"param_derived: model built from {src}, not a model the paper fitted"
            + ("; volume derived as CL·t½/ln2" if derived else ""))


def decide(checks: list[dict], scores: dict, record: dict, *,
           has_model: bool = True, has_sim: bool = True, quarantined: bool = False,
           defaulted: list | None = None, refusal: str = "") -> tuple[str, list[str], str, list[str]]:
    """-> (final_status, blocking_reasons, route_to, advisory_reasons).

    Two statuses here are about PIPELINE STATE, not quality: a record whose model was never
    built, or never simulated, carries no evidence either way. They used to return
    'needs_review', which is why 598 records with a completely clean scorecard sat in the
    human queue waiting on the engineer. They now say so in their own words and route to the
    engineer, leaving human review for records a human can actually judge.
    """
    tmpl = str(record.get("topology_template") or "")
    def _fail(kind, id_prefixes=None):
        return [c for c in checks if c["kind"] == kind and c["status"] == "fail"
                and (id_prefixes is None or any(c["id"].startswith(p) for p in id_prefixes))]

    xc_fail = _fail("cross_check")              # X1 — a second reader contradicts the values
    id_fail = _fail("identity")                 # T0 — V/CL are not the drug's at all
    rep_fail = _fail("replication")             # T1 — the paper's numbers don't reproduce
    cov_fail = _fail("covariate")               # T2 — engineer didn't exercise covariates
    t3_fail = _fail("construction")
    t3_hard = _fail("construction", ["T3_apparent_invariant", "T3_rate_constant_conversion",
                                     "T3_output_variable"])
    dev_fail = _fail("deviation")
    advisory = [c.get("blocking_reason") or c["id"] for c in checks
                if c["status"] == "fail" and c["kind"] in ADVISORY_CHECK_KINDS]
    advisory = list(dict.fromkeys(a for a in advisory if a))
    blocking = [c.get("blocking_reason") or c["id"] for c in
                (t3_hard + rep_fail + t3_fail + dev_fail)]
    blocking = list(dict.fromkeys(b for b in blocking if b))     # dedup, drop None
    nil = any(p.get("parameter_id") == "Q100" for p in record.get("parameters", []))

    # Not the drug's kinetics at all: nothing downstream can make this record about the
    # drug, however well it simulates. Judged before everything else, and routed to the
    # scholar (the record should never have been assembled).
    if id_fail:
        return "rejected", [c.get("blocking_reason") or c["id"] for c in id_fail], "scholar", advisory
    # cannot-replicate (structurally unrepresentable) is distinct from replicated-badly.
    if tmpl in ("manual_model_class", "route_to_review"):
        return ("manual_model_class", blocking or ["manual_model_class"], "manual_model_class",
                advisory)
    # Built but not shipped: the engineer rendered the .mo and quarantined it because a core
    # disposition parameter (CL/Vd/formation rate) had no value and fell to the base-class
    # default. That is a property of the RECORD — the number is missing from the extraction —
    # so it goes back to the scholar, not to an engineer re-run that would quarantine it again.
    # Checked before the construction faults: a quarantined .mo is not a result, so its
    # faults are not a verdict on the engineer.
    if quarantined:
        if refusal:
            return "model_quarantined", [f"model_quarantined: {refusal}"], "scholar", advisory
        why = ", ".join(str(d) for d in (defaulted or [])) or "core parameters"
        return ("model_quarantined",
                [f"model_quarantined: {why} left at base-class defaults"], "scholar", advisory)
    # hard construction faults (apparent double-correction / rate→CL / wrong output) — the
    # engineer built the wrong thing; reject.
    if t3_hard:
        return "rejected", blocking, "engineer", advisory
    # A quantified library default is still not a source estimate. Route that specific T6
    # failure to extraction/review rather than asking the engineer to rebuild the same guess.
    source_default_fail = any(
        c.get("id") == "T6_deviations" and c.get("status") == "fail"
        and str(c.get("blocking_reason") or "").startswith("unreported model parameter default")
        for c in checks)
    if source_default_fail:
        return "needs_review", blocking, "scholar", advisory
    # Never built / never simulated: pipeline state, not a judgment. Routed to the engineer and
    # kept OUT of the human queue — there is nothing for a person to decide until the evidence
    # exists. (cov_fail is deliberately absent from here on: see ADVISORY_CHECK_KINDS.)
    if not has_model:
        return "not_modelled", ["model_not_built"], "engineer", advisory
    if not has_sim:
        return "not_simulated", ["not_simulated"], "engineer", advisory
    # replication miss: faithful construction ⇒ the scholar's extracted values are suspect;
    # unfaithful construction ⇒ the engineer's build is wrong.
    if rep_fail and t3_fail:
        return "needs_review", blocking, "engineer", advisory
    if rep_fail:
        return "needs_review", blocking, "scholar", advisory
    if t3_fail or dev_fail:
        return "needs_review", blocking, "engineer", advisory
    if nil:
        return "needs_review", ["ontology_gap"], "ontology_gap", advisory
    # Everything that gates passed — but "reproduces the paper" needs a value from the paper
    # that the simulation reproduced. Without a passed replication check (no reference value
    # was extracted, or every one was skipped or reported ungated) the model runs and nothing
    # contradicts it, which is 'simulated', not a candidate: 1,774 of 1,909 curated_candidate
    # records carried no passed T1 check (2026-11-16).
    # A record a second reader disputes is capped at needs_review, whatever else passed: the
    # values the model was built from are in doubt, so neither 'reproduces' nor 'simulated'
    # is a fair word for it (release item 5b). The cross-check is the blocking reason.
    if xc_fail:
        return ("needs_review", [c.get("blocking_reason") or c["id"] for c in xc_fail],
                "scholar", advisory)
    # Built from reported values, not fitted: whatever else passed, the paper did not state
    # this model — neither 'reproduces the paper' nor 'simulated' is a fair word for it
    # (reproducing a t½ the volume was derived from would be circular). A person decides.
    pd_note = param_derived(record)
    if pd_note:
        return "needs_review", [pd_note], "scholar", advisory
    if not replicated(checks):
        return "simulated", [], "none", advisory
    # An advisory-only record is still a candidate: it says the model reproduces the paper and
    # the engineer did not exercise its covariates, which is a coverage note on the build, not
    # a doubt about the extraction.
    if advisory:
        return "accepted_with_caveats", [], "none", advisory
    return "curated_candidate", [], "none", advisory   # NEVER auto-'curated' — human only


# ── reviewer guidance — what is wrong, in plain words ─────────────────────────────
#
# A verdict of 'needs_review' with blocking_reasons=['C6_cl_magnitude failed (ratio None)']
# tells a reader nothing. The guidance says what is wrong in one sentence, then what the
# record shows (pk.review_text, deterministic — the corpus runs with --backend none). It used
# to add runbook steps ("Check _transcribev2.yaml … re-run interpret") and an owning agent;
# both named pipeline internals, misled domain experts and went stale with the code, so they
# are gone. An LLM, when available, only rephrases; it can never change a status.

# A verdict is not always a finding about the RECORD. Often the limitation is ours: a check
# that could not compute, a topology no template covers, a paper we only ever had the abstract
# of. Saying so is the difference between "a curator must inspect this" and "the pipeline
# cannot currently do this" — and the second is not work a curator can absorb.
#
# Every branch below fires on evidence already on the record, never on a guess.
def _detect_gap(record: dict, checks: list, blocking: list):
    """Name a pipeline/tooling limitation behind this verdict, or None if the record is at fault."""
    fails = [c for c in checks if c.get("status") == "fail"]
    tmpl = str(record.get("topology_template") or "")
    prov = record.get("provenance")
    prov = str(prov.get("source") if isinstance(prov, dict) else "").lower()

    # (1) the check itself was inconclusive — it says so in its own words. Only a check that
    # was SUPPOSED to compute a ratio counts: T2_covariates_not_exercised is binary and
    # legitimately has no ratio, and an earlier version flagged all 135 of them as tooling
    # failures on that basis alone.
    blind_keys = [str(b) for b in blocking if "ratio None" in str(b)]
    blind = [c for c in fails if c.get("ratio") is None and c.get("obtained") is None
             and "ratio" in str(c.get("note", "")).lower()]
    if blind or blind_keys:
        ids = blind_keys or [str(c.get("id")) for c in blind]
        return {"component": "reviewer_tooling",
                "statement": "the check reported a failure without computing a comparison, so "
                             "this is an inconclusive check rather than a demonstrated fault",
                "evidence": ids[:4]}

    # (2) the source material never carried the numbers — abstract-only extraction.
    if "abstract" in prov:
        return {"component": "fulltext",
                "statement": "the record was built from the abstract alone, so reported "
                             "summary statistics stood in for a fitted model",
                "evidence": ["provenance.source=" + prov]}

    # (3) no template represents this structure. parent_metabolite is the live case: the
    # composite builds and then dies in the simulate step, so none of these records ever
    # ships a model however good the extraction was.
    if tmpl in ("manual_model_class", "route_to_review"):
        return {"component": "engineer",
                "statement": "the topology is outside the template set the engineer can build",
                "evidence": ["topology_template=" + tmpl]}
    if tmpl == "parent_metabolite" and any("model_not_built" in str(b) for b in blocking):
        return {"component": "engineer",
                "statement": "parent/metabolite records are not currently produced as models — "
                             "the composite builds but does not survive simulation",
                "evidence": ["topology_template=parent_metabolite"]}

    # (4) a unit the conversion table does not know: the value survived, the SI value did not.
    unconv = [p.get("name") or p.get("parameter_id") for p in (record.get("parameters") or [])
              if p.get("value") is not None and p.get("value_si") is None
              and p.get("unit_verbatim")]
    if unconv:
        return {"component": "scholar",
                "statement": "a reported unit is missing from the conversion table, so the "
                             "parameter reached the engineer without an SI value",
                "evidence": [str(u) for u in unconv[:4]]}

    # (5) the ontology has no code for something the paper reports.
    if any(p.get("parameter_id") == "Q100" for p in (record.get("parameters") or [])):
        return {"component": "ontology",
                "statement": "a reported parameter has no Q-code, so it could not be linked",
                "evidence": ["Q100"]}
    return None


def _guidance(record, checks, scores, status, route_to, blocking, advisory,
              text_backend_fn, *, drug: str = "", names: set | None = None,
              deviation: dict | None = None, cross_check: dict | None = None,
              previous: dict | None = None, written_by: dict | None = None) -> dict:
    """{'summary', 'detail', 'generated_by', 'suspected_gap'} — advisory, never sets status.
    Frequent mechanical causes are templated; any other cause is put into words by the LLM
    (*text_backend_fn*), or left in the checker's words without one (pk.review_text)."""
    gap = _detect_gap(record, checks, blocking)
    devs = [{k: d.get(k) for k in ("kind", "detail", "impact", "reason") if d.get(k)}
            for d in (deviation or {}).get("deviations") or []][:8]
    pv = review_text.plain_verdict(
        record, drug=drug or str(record.get("drug") or ""), status=status,
        blocking=list(blocking or []), advisory=list(advisory or []), checks=list(checks or []),
        gap=gap, names=names, make_backend_fn=text_backend_fn, written_by=written_by,
        deviations=devs or None,
        cross_check=review_text.xc_disagreements(cross_check or {}) or None,
        previous=previous)
    return {**pv, "suspected_gap": gap}


def check_counts(checks: list[dict]) -> dict:
    """Counts of a review's checks that keep failures that can set a status apart from those
    that cannot: passed, blocking_fail, advisory_fail, skipped, not_run, reported_not_gated."""
    out = {"passed": 0, "blocking_fail": 0, "advisory_fail": 0, "skipped": 0, "not_run": 0,
           "reported_not_gated": 0}
    for c in checks or []:
        st = c.get("status")
        if st == "pass":
            out["passed"] += 1
        elif st == "fail":
            out["advisory_fail" if c.get("severity") == "advisory" else "blocking_fail"] += 1
        elif st == "advisory":                       # PD reviewer: a convention default
            out["advisory_fail"] += 1
        elif st in ("skipped", "not_run", "reported_not_gated"):
            out[st] += 1
    return out


def _narrative(record, checks, scores, status, route_to, backend_fn) -> str:
    """Advisory sentence(s) for the review. Written from the PUBLIC status
    (status_vocab.label), never the internal verdict name."""
    from pharmacolib import status_vocab
    label = status_vocab.label(status)
    n = check_counts(checks)
    counts = (f"{n['passed']} passed, {n['blocking_fail']} blocking failure(s), "
              f"{n['advisory_fail']} advisory failure(s), {n['skipped']} skipped, "
              f"{n['not_run']} not run")
    rf = scores.get("replication_fidelity")
    base = (f"{label} → {route_to}. Checks: {counts}; replication fidelity "
            f"{'not applicable (no comparable value in the paper)' if rf is None else rf}, "
            f"construction fidelity {scores.get('construction_fidelity')}.")
    if backend_fn is None:
        return base
    try:
        summary = "\n".join(f"{c['id']}: {c['status']} ({c.get('severity')}; {c.get('note','')})"
                            for c in checks)
        prompt = (f"Model {record.get('stem')} ({record.get('population')}). Public status: "
                  f"{label}. Checks ({counts}):\n{summary}\n\nWrite 2-3 sentences of advisory "
                  f"review narrative for a human curator. Use the public status exactly as "
                  f"given, name blocking and advisory failures separately, and do not call a "
                  f"record 'accepted'. Advisory only.")
        return (backend_fn().complete(
            "You write concise PK model-review notes.", prompt) or "").strip()[:1200]
    except Exception:
        return base


# ── main per-drug driver ────────────────────────────────────────────────────────

def reviewer_agent_review(drug: str, *, scholar_dir: Path | None = None,
                          engineer_dir: Path | None = None, backend: str = DEFAULT_BACKEND,
                          model: str | None = None,
                          ollama_url: str = os.environ.get(
                              "OLLAMA_HOST", ollama_host()),
                          tolerance: float = 0.25, force: bool = False,
                          text_backend: str | None = None, text_model: str | None = None,
                          text_url: str | None = None, papers: set | None = None,
                          write: bool = True) -> dict:
    """Review every (paper, population) record of *drug*. Returns {uid: review} and writes
    papers/_reviewv2.yaml (not with write=False: a dry run that only returns the reviews).
    Per-record failures are isolated. *papers* limits the run to those paper stems; every
    other record keeps its review unchanged."""
    drug_dir = paths.find_drug_dir(slugify(drug))
    scholar_dir = Path(scholar_dir) if scholar_dir else drug_dir / "papers"
    engineer_dir = Path(engineer_dir) if engineer_dir else drug_dir
    models_dir = engineer_dir / "models" / "modelica"
    sim_dir = engineer_dir / "sim"

    interp = _load_yaml(scholar_dir / "_interpretv2.yaml")
    validate = _load_yaml(scholar_dir / "_validatev2.yaml")
    crosscheck = _load_crosscheck(scholar_dir, interp)
    locate = _load_yaml(scholar_dir / "_locatev2.yaml")
    transcribe = _load_yaml(scholar_dir / "_transcribev2.yaml")
    # for a review written before input_hash: the old time rule (pk.review_freshness)
    screen = _load_yaml(scholar_dir / "_screenv2.yaml")
    relevance = _load_yaml(scholar_dir / "_pk_relevance.yaml")
    if not interp:
        print(f"[reviewer_agent] no _interpretv2.yaml for {drug!r} in {scholar_dir}")
        return {}

    out_path = scholar_dir / REVIEW_FILE
    results = _load_yaml(out_path) if out_path.is_file() else {}
    if not write:
        def _persist(*_a, **_k):          # noqa: F811 — a dry run writes nothing
            return None
    else:
        _persist = globals()["_persist"]

    backend_fn = None
    if backend:
        def _mk():
            return make_backend(backend, model or DEFAULT_MODELS.get(backend, ""), ollama_url)
        backend_fn = _mk

    # The verdict TEXT has its own backend: group runs keep --backend none (the adjudication
    # and narrative are slow and advisory) but still want a cause with no template put into
    # words (pk.review_text). None → templates, else the checker's own words.
    text_backend_fn = None
    if text_backend and text_backend != "none":
        def _mk_text():
            return make_backend(text_backend, text_model or DEFAULT_MODELS.get(text_backend, ""),
                                text_url or ollama_url)
        text_backend_fn = _mk_text
        text_who = review_text.written_by_label(
            text_backend, text_model or DEFAULT_MODELS.get(text_backend, ""),
            text_url or ollama_url)
        print(f"[reviewer_agent] verdict text by {text_who['model']} ({text_who['host']})")
    else:
        text_who = None
    xcheck = _load_yaml(scholar_dir / "_xcheckv2.yaml")

    drug_names = _drug_name_set(drug_dir, drug)
    interp_pd = _load_yaml(scholar_dir / "_interpretpd.yaml")

    reviewed: dict = {}
    backfilled = 0
    for ikey, record in sorted(interp.items()):
        if not isinstance(record, dict):
            continue
        # uid = "{paper}::{scenario}", the interpret key normalised so a bare key becomes
        # '{paper}::reference' — the SAME rule the engineer (check_pk_params) and the docs page
        # (_id_scenario) apply, and what pk_model_id turns into the .mo / sim filename. It used
        # to append the record's population TEXT ('Sy_2015::tuberculosis patients',
        # 'Admiraal_2023::review reference', and a THIRD segment on a split key), so the
        # reviewer looked for Dulaglutide_Admiraal2023_review_reference.mo while the engineer
        # had written Dulaglutide_Admiraal2023_reference.mo — and 627 shipped models were
        # judged 'not_modelled' with the docs page linking their bundles on the next tab.
        paper, _, scenario = str(ikey).partition("::")
        scenario = scenario or _REFERENCE
        uid = f"{paper}::{scenario}"
        if papers and paper not in papers:
            if uid in results:
                reviewed[uid] = results[uid]           # kept as it is, and not pruned below
            continue
        sv = (validate.get(ikey) or {}).get("scholar_validation") or {}
        # What this review judges: the record and the scholar's verdict on it. An existing
        # review is kept while they are unchanged; a scholar re-run that changed them gets a
        # new review without --force (pk.review_freshness).
        in_hash = review_freshness.input_hash(record, sv)
        if uid in results and not force:
            prev = (results[uid] or {}).get("review") or {}
            if not review_freshness.is_stale(
                    prev, in_hash, review_freshness.upstream_time(screen, relevance, paper)):
                if prev and not prev.get("input_hash"):
                    # current by the old time rule: record what it judged, so a later
                    # re-screen that leaves the record alone does not flag it
                    prev["input_hash"] = in_hash
                    backfilled += 1
                reviewed[uid] = results[uid]
                print(f"[reviewer_agent] skip {uid} — review is current (use --force)")
                continue
            print(f"[reviewer_agent] re-review {uid} — record or verdict changed since "
                  f"{prev.get('reviewed_at') or 'the last review'}")

        status, route = sv.get("provisional_status"), sv.get("route_to")

        # Gate: only extracted / engineer_replication records are reviewed. Everything else
        # passes through UNCHANGED with its route preserved.
        if not (status == "extracted" and route == "engineer_replication"):
            # A pass-through still reaches a curator, and the scholar's blocking reasons are
            # exactly what the playbook keys on (C5/C6/C8/C9), so it gets guidance too.
            sv_block = sv.get("blocking_reasons", []) or []
            from pharmacolib import status_vocab as _sv
            review = {"review": {"review_schema_version": REVIEW_SCHEMA_VERSION,
                                 "checks": [], "check_counts": check_counts([]), "scores": {},
                                 "final_status": status or "not_reviewed",
                                 "public_status": _sv.label(status or "not_reviewed"),
                                 "blocking_reasons": sv_block,
                                 "advisory_reasons": [], "reviewed_by": "scholar (pass-through)",
                                 "reviewer_guidance": _guidance(
                                     record, [], {}, status or "not_reviewed", route or "none",
                                     sv_block, [], text_backend_fn, drug=drug,
                                     names=drug_names,
                                     cross_check=_xc_of(xcheck, ikey, paper),
                                     previous=_prev_guidance(results, uid),
                                     written_by=text_who),
                                 "route_to": route or "none",
                                 "review_narrative": (f"{_sv.label(status or 'not_reviewed')}: the "
                                                      f"reviewer's checks did not run on this record; "
                                                      f"the status is the scholar's."),
                                 "reviewed_at": datetime.now(timezone.utc).isoformat(),
                                 "input_hash": in_hash}}
            results[uid] = review
            reviewed[uid] = review
            _persist(out_path, results)
            print(f"[reviewer_agent] {uid}: pass-through (scholar {status} / {route})")
            continue

        # locate/transcribe are per PAPER; validate/crosscheck follow the interpret key.
        try:
            pd_keys = [k for k in interp_pd if str(k).split("::", 1)[0] == paper]
            review = _review_one(drug, paper, scenario, record, sv,
                                 crosscheck.get(ikey) or crosscheck.get(paper) or {},
                                 locate.get(paper) or {},
                                 transcribe.get(paper) or {}, models_dir, sim_dir,
                                 tolerance, backend_fn, drug_names=drug_names,
                                 papers_dir=scholar_dir, pd_keys=pd_keys,
                                 text_backend_fn=text_backend_fn, text_who=text_who,
                                 cross_check=_xc_of(xcheck, ikey, paper),
                                 previous=_prev_guidance(results, uid))
        except Exception as e:
            review = {"review": {"review_schema_version": REVIEW_SCHEMA_VERSION, "checks": [],
                                 "check_counts": check_counts([]), "scores": {}, "advisory_reasons": [],
                                 "final_status": "needs_review", "public_status": "Needs review",
                                 "blocking_reasons": [f"reviewer_error: {e}"],
                                 "route_to": "human_review",
                                 "review_narrative": f"reviewer failed: {e}",
                                 "reviewed_at": datetime.now(timezone.utc).isoformat()}}
            print(f"[reviewer_agent]   {uid} FAILED: {type(e).__name__}: {e}")
        review["review"]["input_hash"] = in_hash
        results[uid] = review
        reviewed[uid] = review
        _persist(out_path, results)
        r = review["review"]
        print(f"[reviewer_agent] {uid}: {r['final_status']} → {r['route_to']} "
              f"({sum(1 for c in r['checks'] if c['status']=='pass')} pass / "
              f"{sum(1 for c in r['checks'] if c['status']=='fail')} fail)")
    # Keys the current interpret no longer derives — the population-text uids above, or a
    # paper the screen has since dropped — would otherwise sit beside the fresh verdicts and
    # render as a second, stale record page for the same paper.
    legacy = [k for k in results if k not in reviewed]
    if backfilled and not legacy:
        print(f"[reviewer_agent] {backfilled} current review(s) given their input_hash")
        _persist(out_path, results)
    if legacy:
        print(f"[reviewer_agent] prune {len(legacy)} review key(s) with no interpret record "
              f"(e.g. {legacy[0]!r})")
        _persist(out_path, {k: results[k] for k in reviewed})
    return reviewed


def _review_one(drug, stem, scenario, record, scholar_val, crosscheck, locate_manifest,
                transcribe_rec, models_dir, sim_dir, tolerance, backend_fn,
                drug_names: set | None = None, papers_dir: Path | None = None,
                pd_keys: list[str] | None = None, text_backend_fn=None, text_who=None,
                cross_check: dict | None = None, previous: dict | None = None) -> dict:
    mid = pk_model_id(drug, stem, scenario)
    mo_path = models_dir / f"{mid}.mo"
    # A model the engineer built but did not ship sits in _needs_review/ with its deviation
    # report. It is evidence — the reviewer reads it like a shipped one — but it is judged
    # 'model_quarantined', never 'not_modelled'.
    quarantined = False
    if not mo_path.is_file() and (models_dir / "_needs_review" / f"{mid}.mo").is_file():
        mo_path = models_dir / "_needs_review" / f"{mid}.mo"
        quarantined = True
    mo_text = mo_path.read_text(encoding="utf-8") if mo_path.is_file() else ""
    deviation = _load_json(mo_path.with_suffix(".deviation.json")) \
        or _load_json(models_dir / f"{mid}.deviation.json")
    sim = _load_json(models_dir / f"{mid}.json") or _load_json(sim_dir / f"{mid}.json")

    targets = _reported_targets(transcribe_rec, locate_manifest)
    metrics = _sim_metrics(sim)
    metrics_by_scenario = {_REFERENCE: metrics}   # engineer emits the reference scenario only
    # a PGx phenotype block in the model's payload: run each phenotype on the template FMU,
    # so the record's genotype covariates are exercised (T2) and checked to act (T2_pgx_*)
    pjson = models_dir.parent / "fmu_params" / f"{mid}_params.json"
    pheno, pheno_note = phenotype_runs(pjson) if metrics else ({}, "")
    pheno_ref = ""
    if pheno:
        try:
            pheno_ref = str((json.loads(pjson.read_text(encoding="utf-8")).get("pgx") or {})
                            .get("reference") or "")
        except (OSError, ValueError):
            pheno_ref = ""
        measured_obs = next(iter(next(iter(pheno.values())) or {}), None)
        for ph, by_obs in pheno.items():
            if ph != pheno_ref:
                metrics_by_scenario[f"pgx:{ph}"] = by_obs.get(measured_obs) or {}
        # a paper scenario named for a phenotype ('pm') is compared with that phenotype's run
        for tgt in targets:
            code = _pheno_code(tgt["scenario"]) if tgt["scenario"] != _REFERENCE else None
            for ph, by_obs in pheno.items():
                if code and ph != pheno_ref and _pheno_code(ph) == code:
                    metrics_by_scenario[tgt["scenario"]] = by_obs.get(measured_obs) or {}

    checks: list[dict] = []
    checks += check_analyte_identity(record, drug, drug_names or set(), papers_dir, pd_keys)
    # a PK_3M model: a value reported for a metabolite is checked against THAT metabolite's
    # curve (check_metabolites), not the measured molecule's
    from pharmacolib.pk.engineer_agent import three_m_template
    metabs = [m.get("name") for m in (record.get("metabolites") or [])[:2] if m.get("name")] \
        if three_m_template(record) else []
    measured = str(record.get("measured_compound") or "").lower()
    own = [t for t in targets if (_molecule_of_target(t, metabs) or measured).lower() == measured] \
        if metabs else targets
    checks += check_replication(record, own, metrics, tolerance)
    checks += check_covariate_scenarios(record, targets, metrics_by_scenario, tolerance)
    if pheno:
        checks += check_phenotype_scenarios(pheno, pheno_ref, pheno_note)
    checks += check_construction_consistency(record, mo_text, deviation, sim)
    checks += check_metabolites(record, mo_text, sim, targets, tolerance)
    dev_check, _adjuds = adjudicate_deviations(deviation, record, backend_fn)
    checks.append(dev_check)
    checks += check_cross_check(record)

    defaulted, refusal = [], ""
    for d in (deviation or {}).get("deviations", []):
        if d.get("kind") == "defaulted_parameters":
            defaulted = list(d.get("detail") or [])
        elif d.get("kind") == "not_a_result":          # the engineer's own reason for refusing
            refusal = str(d.get("detail") or "")
    scores = score(record, scholar_val, crosscheck, checks, defaulted)
    final_status, blocking, route_to, advisory = decide(
        checks, scores, record, has_model=bool(mo_text), has_sim=bool(metrics),
        quarantined=quarantined, defaulted=defaulted, refusal=refusal)
    narrative = _narrative(record, checks, scores, final_status, route_to, backend_fn)
    guidance = _guidance(record, checks, scores, final_status, route_to,
                         blocking, advisory, text_backend_fn, drug=drug, names=drug_names,
                         deviation=deviation, cross_check=cross_check, previous=previous,
                         written_by=text_who)

    from pharmacolib import status_vocab
    comparable = sum(1 for c in checks if c["kind"] in ("replication", "covariate")
                     and c["status"] in ("pass", "fail"))
    return {"review": {
        "review_schema_version": REVIEW_SCHEMA_VERSION,
        "checks": checks, "check_counts": check_counts(checks), "scores": scores,
        "final_status": final_status, "public_status": status_vocab.label(final_status),
        "blocking_reasons": blocking, "advisory_reasons": advisory, "route_to": route_to,
        "review_narrative": narrative, "reviewer_guidance": guidance,
        "reviewed_at": datetime.now(timezone.utc).isoformat(),
        "artifacts": {"model": (f"_needs_review/{mid}.mo" if quarantined else f"{mid}.mo")
                      if mo_text else None,
                      "deviation": (f"_needs_review/{mid}.deviation.json" if quarantined
                                    else f"{mid}.deviation.json") if deviation else None,
                      "sim": f"{mid}.json" if sim else None,
                      # only values of the paper that were actually compared (T1 / T2 pass or fail)
                      "targets": comparable, "targets_extracted": len(targets),
                      "sim_metrics": bool(metrics)},
    }}


def _xc_of(xcheck: dict, ikey: str, paper: str) -> dict:
    """The record's cross_check block from _xcheckv2.yaml (keyed by record, else by stem)."""
    hit = (xcheck or {}).get(ikey) or (xcheck or {}).get(paper) or {}
    return (hit or {}).get("cross_check") or {}


def _prev_guidance(results: dict, uid: str) -> dict:
    """The guidance a previous review wrote — its LLM text is reused when the facts match."""
    return (((results or {}).get(uid) or {}).get("review") or {}).get("reviewer_guidance") or {}


def _drug_name_set(drug_dir: Path, drug: str) -> set:
    """generic name + synonyms + brands from the manifest, lower-cased — what a label may call
    the drug. Mirrors review_params._drug_names without importing that module."""
    names = {str(drug).lower(), str(drug).lower().replace("_", " ")}
    try:
        m = yaml.safe_load((Path(drug_dir) / "manifest.yaml").read_text(encoding="utf-8")) or {}
        names.add(str(m.get("generic_name") or "").lower())
        for k in ("synonyms", "brands"):
            for n in (m.get(k) or []):
                names.add(str(n).lower())
    except Exception:
        pass
    from pharmacolib import drug_classes
    names.update(m.lower() for m in drug_classes.member_names(drug))     # a class: its members
    return {n for n in names if n}


def _persist(out_path: Path, results: dict) -> None:
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(yaml.safe_dump(results, allow_unicode=True, sort_keys=False,
                                       default_flow_style=False), encoding="utf-8")


# ── CLI ───────────────────────────────────────────────────────────────────────

def _text_args(ap) -> None:
    ap.add_argument("--text-backend", choices=["ollama", "openai", "einfracz", "anthropic", "claude", "none"],
                    default=os.environ.get("PK_REVIEW_TEXT_BACKEND", "none"),
                    help="LLM that puts a verdict with no template into words (default none: "
                         "templates, else the checker's own words); independent of --backend")
    ap.add_argument("--text-model", default=os.environ.get("PK_REVIEW_TEXT_MODEL"))
    ap.add_argument("--text-url", default=os.environ.get("PK_REVIEW_TEXT_URL"),
                    help="Ollama URL for the text backend (default: --ollama-url)")


def _text_kwargs(args) -> dict:
    return {"text_backend": None if args.text_backend == "none" else args.text_backend,
            "text_model": args.text_model, "text_url": args.text_url}


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("drug", help="drug generic name (resolved under knowledgebase/drugs/)")
    ap.add_argument("--backend", choices=["ollama", "openai", "einfracz", "anthropic", "claude", "none"],
                    default=DEFAULT_BACKEND, help="LLM backend for T6 adjudication + narrative "
                    "('none' → deterministic-only, no LLM)")
    ap.add_argument("--model", help="model id (backend default if omitted)")
    ap.add_argument("--ollama-url",
                    default=ollama_host())
    ap.add_argument("--tolerance", type=float, default=0.25,
                    help="|ratio-1| equivalence band (0.25 → 0.80–1.25; default 0.25)")
    ap.add_argument("--force", action="store_true", help="re-review records with an existing review")
    ap.add_argument("--paper", action="append", metavar="STEM",
                    help="review only this paper's records (repeatable); others keep their review")
    _text_args(ap)
    args = ap.parse_args()

    backend = None if args.backend == "none" else args.backend
    reviewed = reviewer_agent_review(
        args.drug, backend=backend, model=args.model, ollama_url=args.ollama_url,
        tolerance=args.tolerance, force=args.force, papers=set(args.paper or []) or None,
        **_text_kwargs(args))
    if not reviewed:
        print("No records reviewed.")
        sys.exit(1)
    curated = sum(1 for r in reviewed.values()
                  if r["review"]["final_status"] == "curated_candidate")
    print(f"\nReviewed {len(reviewed)} record(s): {curated} curated_candidate.")


if __name__ == "__main__":
    main()
