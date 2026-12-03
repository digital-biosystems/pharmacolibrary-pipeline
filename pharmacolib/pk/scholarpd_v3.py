#!/usr/bin/env python3
"""
pk/scholarpd_v3.py — PD v3: ONE reading call per paper, deterministic checks after it.

    python -m pharmacolib.pk.scholarpd_v3 --drug clopidogrel                  # canonical
    python -m pharmacolib.pk.scholarpd_v3 --source ddd --truth-only --overlay  # benchmark
    python -m pharmacolib.evaluation.score_benchmark --tag pdv3__ollama__qwen3_8_27b_mtp_q8_0 --domain pd
    PK_PD_VERSION=v3 …scholar_agent_set …     (or --pd-version v3) — the agent's PD step uses v3

WHY. The staged PD path (scholarpd, "v2": screen → locate → transcribe → interpret → validate)
splits a paper across five narrow calls. The screen decides the model family before any
parameter is read; locate picks a table by keywords; transcribe reads cells without the prose
that explains them; interpret links labels by rule and will not revisit an early 'unknown'.
On the curated ddd truth the one-call reading (evaluation.naive) beat it for every model —
pooled PD accuracy qwen3.8 0.229 → 0.724, gpt-oss-120b 0.263 → 0.655, gpt-5.6-luna 0.268 →
0.531; classification 1/30 → 21/30 for qwen. v3 makes that reading the PD producer:

  gate     the papers v2 would model (the pkpd_modeling set ∩ PD relevance), or --truth-only
  read     ONE schema-constrained call per paper on the whole serialised paper (scholar_naive's
           input: sections, every table as a pipe grid, formulas). The prompt DEFINES each
           family (indirect response I–IV by the rate the drug acts on), what effect_direction
           and effect_form mean, carries the PD Q-code catalog, and asks for a verbatim quote
           per parameter and the sentence that states the model.
  check    deterministic, no LLM: Q-code fallback by the v2 linker; PK rows (G1–G9) dropped
           unless the paper is a biomarker-turnover model; the driver resolved to the popPK
           record exactly as v2 does; each value must appear in the paper text (else flagged);
           the family cross-checked against the parameter signature (engineer_pd.infer_family);
           then scholarpd.validate_pd — the same closed-form checks as v2.

Output is v2's shapes (_interpretpd.yaml / _validatepd.yaml, {stem}::{response} keys) with
provenance.pd_version = 'v3', so the engineer, reviewer, docs and evaluation.score_pd consume it
unchanged and the two versions compare on the same scorer. The raw answer per paper is cached
in papers/_pdv3_raw.yaml (keyed by input hash + model). --overlay writes to
benchmark/pdv3__{backend}__{model}/kb/ and never touches the canonical store.
"""
from __future__ import annotations

from pharmacolib.llm_defaults import ollama_host

from pharmacolib.llm_defaults import DEFAULT_BACKEND
import argparse
import hashlib
import json
import os
import re
import sys
from datetime import datetime, timezone
from pathlib import Path

import yaml

from pharmacolib import paths
from pharmacolib.evaluation import naive as naive
from pharmacolib.pk import scholarpd as v2pd
from pharmacolib.pk import scholarv2 as v2
from pharmacolib.pk.agent import DEFAULT_MODELS, make_backend

VERSION = "v3"
TAG_PREFIX = "pdv3"
RAW_FILE = "_pdv3_raw.yaml"
PD_CATEGORIES = ("G11", "G12", "G13", "G14", "G15")
DEFAULT_MAX_CHARS = naive.DEFAULT_MAX_CHARS

SYSTEM_PROMPT = """You are a pharmacometric curator reading ONE scientific paper. Report every PHARMACODYNAMIC (exposure–response) MODEL the paper fits or reports for the drug named by the user, as one JSON object. One record per modelled response (biomarker / clinical endpoint).

For each record give:
- response: the response / biomarker as named in the paper; response_abbrev; response_unit (verbatim, "" if none); response_type: continuous | binary | count | categorical | time_to_event.
- model_family — read it from the paper's own description of the model (methods, results, abstract, equations):
    emax / sigmoid_emax   direct Emax model, without / with a Hill coefficient (gamma)
    linear / log_linear   direct linear / log-linear concentration–effect
    effect_compartment    a delayed direct effect through an effect compartment (ke0)
    indirect_response_i   the drug INHIBITS PRODUCTION (kin) of the response — it falls
    indirect_response_ii  the drug INHIBITS LOSS (kout) — it rises
    indirect_response_iii the drug STIMULATES PRODUCTION (kin) — it rises
    indirect_response_iv  the drug STIMULATES LOSS (kout) — it falls
                          ("stimulated the fractional turnover rate" = stimulates kout = IV)
    transduction | tolerance | disease_progression | tmdd | tte | categorical
    unknown               only when the paper does not say which model it fitted
- effect_direction: inhibition | stimulation | unknown — what the DRUG does to the process it acts on (production, loss, or the response itself), NOT whether the response rises or falls.
- effect_form: additive | proportional | unknown — from the model equation or its description (an effect that multiplies a rate or the baseline, e.g. kout·(1+Emax·C/(EC50+C)), is proportional).
- equation: the PD model equation verbatim if the paper prints one, else "".
- model_statement: the ONE sentence from the paper that states which PD model was used, verbatim.
- driver_compound: the compound whose concentration drives the effect (may be a METABOLITE, e.g. clopidogrel H4, oxypurinol); driver_unit: its concentration unit as printed; driver_kind: concentration | effect_compartment | dose | none.
- sequential_fit: yes | no | unknown — were PK parameters fixed first and the PD fitted afterwards?
- population_model: true for a population (NLME) fit, false for a descriptive / individual analysis.
- parameters: the PD model's FITTED estimates only — Emax/Imax, EC50/IC50, gamma (Hill), E0 / baseline, kin, kout, ke0, slope, KD, Bmax, tolerance and progression rates, hazard parameters, and the residual error / variability OF THE RESPONSE (e.g. "σ PRU"). The baseline (E0, R0, baseline response) is reported whenever the paper STATES its value, even when it is derived rather than estimated ("the typical baseline PRU was 212.67, calculated as Kin/Kout" → 212.67); copy the stated number, never compute it. Use Emax (Q320) for a drug that stimulates and Imax (Q323) for one that inhibits. For each: name (verbatim), symbol, value (the printed number), unit (verbatim, "" if none), parameter_id from the catalog ("" if none fits), quote (the table cell or the few words of text the value is printed in, verbatim).

Rules:
- NEVER report the PK model's parameters (clearances, volumes, ka, fm, metabolite V/CL) as PD parameters, even when they sit in the same table.
- Values come from the final model's estimate table when there is one; never initial estimates, bootstrap medians, or values only quoted from other papers.
- Copy numbers and units verbatim; never convert or invent. A value given only as a range or a sentence is omitted.
- A paper with no PD / exposure–response model for this drug yields an empty PD list.
- species: "human" for clinical / volunteer / patient data, otherwise the species or "in vitro".
- JSON only, no prose."""

_PARAM = {"type": "object", "properties": {
    "name": {"type": "string"}, "symbol": {"type": "string"}, "value": {"type": "string"},
    "unit": {"type": "string"}, "parameter_id": {"type": "string"}, "quote": {"type": "string"}},
    "required": ["name", "symbol", "value", "unit", "parameter_id", "quote"]}
SCHEMA = {"type": "object", "properties": {
    "paper_class": {"type": "string", "enum": ["drug_pk", "metabolite_pk", "biomarker_turnover",
                                               "exposure_response", "review", "other"]},
    "species": {"type": "string"},
    "PD": {"type": "array", "items": {"type": "object", "properties": {
        "response": {"type": "string"}, "response_abbrev": {"type": "string"},
        "response_unit": {"type": "string"},
        "response_type": {"type": "string", "enum": ["continuous", "binary", "count",
                                                     "categorical", "time_to_event"]},
        "model_family": {"type": "string", "enum": sorted(v2pd._MODEL_FAMILIES) + ["unknown"]},
        "effect_direction": {"type": "string", "enum": ["inhibition", "stimulation", "unknown"]},
        "effect_form": {"type": "string", "enum": ["additive", "proportional", "unknown"]},
        "equation": {"type": "string"}, "model_statement": {"type": "string"},
        "driver_compound": {"type": "string"}, "driver_unit": {"type": "string"},
        "driver_kind": {"type": "string", "enum": ["concentration", "effect_compartment",
                                                  "dose", "none"]},
        "sequential_fit": {"type": "string", "enum": ["yes", "no", "unknown"]},
        "population_model": {"type": "boolean"},
        "parameters": {"type": "array", "items": _PARAM}},
        "required": ["response", "response_abbrev", "response_unit", "response_type",
                     "model_family", "effect_direction", "effect_form", "equation",
                     "model_statement", "driver_compound", "driver_unit", "driver_kind",
                     "sequential_fit", "population_model", "parameters"]}}},
    "required": ["paper_class", "species", "PD"]}


def _ts() -> str:
    return datetime.now().strftime("%Y-%m-%d %H:%M:%S")


def _log(msg: str) -> None:
    print(f"[{_ts()}] [pdv3] {msg}", flush=True)


def pd_catalog() -> str:
    """The PD Q-codes (G11–G15) with synonyms and units, one per line, for the prompt."""
    o = v2._load_ontology()
    lines = []
    for pid, r in sorted(o["id_row"].items(), key=lambda kv: int(re.sub(r"\D", "", kv[0]) or 0)):
        if str(r.get("category_id")) not in PD_CATEGORIES:
            continue
        try:
            syn = json.loads(r.get("parameter_synonyms") or "[]")
        except json.JSONDecodeError:
            syn = []
        lines.append(f"{pid}: {r.get('parameter_name', '')}"
                     + (f" ({', '.join(str(s) for s in syn[:6])})" if syn else "")
                     + (f" [{r.get('units')}]" if r.get("units") else ""))
    # residual error / variability of the response (G10) — kept only when it names the response
    lines.append("Q315: sigma (residual error of the response, e.g. 'σ PRU')")
    lines.append("Q312: IIV (inter-individual variability on a PD parameter)")
    return "\n".join(lines)


def user_prompt(drug: str, manifest: dict, text: str) -> str:
    names = [drug] + [str(x) for k in ("synonyms", "brands") for x in (manifest.get(k) or [])][:12]
    return (f"DRUG: {drug}\nALSO KNOWN AS: {', '.join(dict.fromkeys(names[1:])) or '—'}\n\n"
            "Report every PD / exposure–response model this paper fits for the drug.\n"
            "Assign parameter_id from this catalog (\"\" if none fits):\n" + pd_catalog()
            + "\n\n===== PAPER =====\n" + text + "\n===== END =====\n")


# ── deterministic post-processing ────────────────────────────────────────────────────────

# Between-subject / occasion variability, covariances, residual error and shrinkage (G10) are
# not model parameters: the truth files, the PK side and the engineer leave them out, and as
# parameters they scored as false positives (Jung_2024: IIV Kin, IIV Emax, σ PRU). The reading
# still returns them; they are kept on the record as `variability`, shown, never simulated.
_VARIABILITY_IDS = {"Q312", "Q313", "Q314", "Q315", "Q316", "Q317", "Q318"}
# The maximum effect follows what the drug does: Emax (Q320) for stimulation, Imax (Q323) for
# inhibition — the truth convention (Jung_2024 IDR-IV stimulation: Emax; Wen_2023 inhibition:
# Imax). qwen3.8 printed Jung_2024's stimulating '57.84' as Imax.
_MAX_EFFECT_FOR = {"stimulation": "Q320", "inhibition": "Q323"}
# One code for the drug-free response: E0 (Q324). R0 (Q336, a turnover model's Kin/Kout) is the
# same quantity — Pharmacolibrary's sweep and turnover classes call it E0 and the curated truth
# codes Jung_2024's 'baseline PRU = Kin/Kout' as Q324 — and two readers picking one each was the
# only field the Jung_2024 cross-check disagreed on.
_BASELINE_FOLD = {"Q336": "Q324"}


def _drug_names(drug: str) -> set[str]:
    """The drug's own names — generic, synonyms, brands and its DrugBank metabolites —
    lower-cased."""
    d = paths.find_drug_dir(re.sub(r"[^a-z0-9]+", "_", drug.lower()).strip("_"))
    m = _load(d / "manifest.yaml") if d is not None else {}
    names = {drug} | {str(m[k]) for k in ("generic_name", "name") if m.get(k)}
    names |= {str(x) for k in ("synonyms", "brands") for x in (m.get(k) or [])}
    # data/derived/drugbank_metabolites.json (gitignored): build it with
    # `python -m pharmacolib.drugbank_metabolites --build`. Without it no DrugBank
    # metabolite counts as the drug's own driver (tamoxifen's afimoxifene was dropped).
    from pharmacolib import drugbank_metabolites
    names |= {str(x.get("name") or "") for x in drugbank_metabolites.metabolites(m.get("drugbank_id"))
              if isinstance(x, dict)}
    return {_dashes(n).strip().lower() for n in names if n and len(n.strip()) > 2}


# Every hyphen and dash a paper prints, read as '-': fluorouracil's '5‑FU' (U+2011, the
# non-breaking hyphen) did not match the manifest's '5-FU', so its records were dropped as
# another drug's.
_DASHES = str.maketrans({c: "-" for c in "\u2010\u2011\u2012\u2013\u2014\u2015\u2212\ufe63\uff0d"})


def _dashes(s: str) -> str:
    return str(s or "").translate(_DASHES)


def defined_aliases(text: str, names: set[str]) -> set[str]:
    """Abbreviations the paper itself defines for the drug or a metabolite, lower-cased:
    'bleomycin (BLM)', 'BLM (bleomycin)', '4-hydroxytamoxifen (4-OHT; ...)'. The manifest
    rarely lists them, and bleomycin's 'BLM' records were dropped as another drug's. An alias
    must hold a letter, so a compound number ('tamoxifen (7)') never becomes one."""
    t = _dashes(text).lower()
    out: set[str] = set()
    ab = r"([a-z0-9][a-z0-9\-]{0,9})"
    for n in names:
        if len(n) < 4 or n not in t:
            continue
        e = re.escape(n)
        for pat in (rf"(?<![a-z0-9]){e}\s*\(\s*{ab}\s*[),;]",
                    rf"(?<![a-z0-9\-]){ab}\s*\(\s*{e}\s*[),;]"):
            out |= {a for a in re.findall(pat, t) if re.search(r"[a-z]", a) and a != n}
    return out


# a metabolite named by its role or index: 'AM', 'Clop-AM', 'AM-H4', 'M1', 'H4'
_METAB_TOKEN_RE = re.compile(r"^(?:am|active|metabolites?|m\d+|h\d+)$")

# A driver printed as a chemical formula: ammonium chloride's Maddaiah_1994 records were
# driven by 'NH4Cl', which no name matches; the manifest's Hill formula ('ClH4N') does once
# both are read as element counts. Two elements at least, so 'Mn' or 'M1' is never one.
_FORMULA_RE = re.compile(r"^(?:[A-Z][a-z]?\d*){2,}$")
_ELEMENT_RE = re.compile(r"([A-Z][a-z]?)(\d*)")


def _element_counts(formula: str) -> dict[str, int] | None:
    f = re.sub(r"[\s·.]+", "", str(formula or ""))
    if not _FORMULA_RE.match(f):
        return None
    counts: dict[str, int] = {}
    for el, n in _ELEMENT_RE.findall(f):
        counts[el] = counts.get(el, 0) + int(n or 1)
    return counts


def _manifest(drug: str) -> dict:
    d = paths.find_drug_dir(re.sub(r"[^a-z0-9]+", "_", drug.lower()).strip("_"))
    return (_load(d / "manifest.yaml") or {}) if d is not None else {}


def _drug_formula(drug: str) -> dict[str, int] | None:
    return _element_counts(str(_manifest(drug).get("molecular_formula") or ""))


def _generic_words(drug: str) -> set[str]:
    """Words of the drug's own name (folder, generic_name, name) — never a synonym or brand:
    propanol's manifest lists the misprint 'proponol', one letter from propofol."""
    m = _manifest(drug)
    return {w for n in (drug, m.get("generic_name"), m.get("name")) if n
            for w in re.split(r"[^a-z0-9]+", _dashes(str(n)).lower()) if w}


def _one_edit(a: str, b: str) -> bool:
    """a and b differ by one inserted, deleted or substituted letter."""
    if abs(len(a) - len(b)) > 1 or a == b:
        return False
    if len(a) > len(b):
        a, b = b, a
    i = 0
    while i < len(a) and a[i] == b[i]:
        i += 1
    return a[i + (len(a) == len(b)):] == b[i + 1:]


def other_drug_driver(drug: str, driver: dict, names: set[str],
                      aliases: set[str] = frozenset()) -> str | None:
    """The driver's name when it is ANOTHER drug's exposure, else None.

    A paper in this drug's set can model a different drug's effect (clopidogrel's set held
    Qin_2025, ropeginterferon alfa-2b in polycythemia vera, and Tosca_2024, givinostat): those
    records are not this drug's PD. The driver is this drug's when it names the drug, a synonym,
    brand or DrugBank metabolite; abbreviates the drug (a word of 4+ letters that starts its
    name: 'Clop-AM'); names a metabolite by role or index ('AM-H4', 'M1'); resolved to this
    drug's popPK record; or is an unnamed dose. *aliases* are the paper's own abbreviations
    for the drug (`defined_aliases`), matched as whole words: 'BLM A2' is bleomycin's."""
    comp = str(driver.get("driver_compound") or "").strip()
    c = _dashes(comp).lower()
    if not c or c in ("unknown", "none", "dose"):
        return None
    if driver.get("kind") in ("pk_record", "cited_pk"):
        return None
    if any(n in c or c in n for n in names):
        return None
    toks = [t for t in re.split(r"[^a-z0-9]+", c) if t]
    if any(_METAB_TOKEN_RE.match(t) for t in toks):
        return None
    if aliases and (c in aliases or any(t in aliases for t in re.split(r"[^a-z0-9\-]+", c) if t)):
        return None
    if any(len(t) >= 4 and any(n.startswith(t) for n in names) for t in toks):
        return None
    # a misprint of the drug's name, one letter off: acepromazine's Sedrish_1999 printed
    # 'acpromazine', infliximab's 'inflximab'. Eight letters at least, so two short names
    # one letter apart stay two drugs; and only the drug's own name, not its synonyms.
    words = {w for w in _generic_words(drug) if len(w) >= 8}
    if any(len(t) >= 8 and any(_one_edit(t, w) for w in words) for t in toks):
        return None
    counts = _element_counts(comp)
    if counts and counts == _drug_formula(drug):
        return None
    return comp

def _num_in_text(value: str, text: str) -> bool:
    """Whether the printed number appears in the paper (thousands separators and the
    trailing zeros of a decimal tolerated)."""
    v = str(value or "").strip().replace(",", "").replace("−", "-")
    if not v:
        return False
    body = text.replace(",", "").replace("−", "-")
    if v in body:
        return True
    if "." in v:
        w = v.rstrip("0").rstrip(".")
        return bool(w) and re.search(rf"(?<![\d.]){re.escape(w)}(?:0*)(?![\d])", body) is not None
    return False


def _link(p: dict, ontology: dict) -> tuple[str, str]:
    pid = str(p.get("parameter_id") or "").strip()
    if pid in ontology["id_row"]:
        return pid, "llm"
    link = v2.link_parameter(str(p.get("name") or p.get("symbol") or ""), "pd",
                             str(p.get("unit") or ""))
    lid = link.get("parameter_id") or v2.NIL_ID
    if lid == v2.NIL_ID and p.get("symbol"):
        link = v2.link_parameter(str(p["symbol"]), "pd", str(p.get("unit") or ""))
        lid = link.get("parameter_id") or v2.NIL_ID
    return lid, str(link.get("link_method") or "deterministic")


def to_records(drug: str, stem: str, out: dict, text: str, meta: dict, *, model_label: str
               ) -> dict:
    """The model's answer → v2-shaped interpret records keyed {stem}::{response}."""
    from pharmacolib.pk import engineer_pd
    ontology = v2._load_ontology()
    paper_class = str(out.get("paper_class") or "")
    result: dict = {}
    seen: dict[str, int] = {}
    names = _drug_names(drug)
    aliases = defined_aliases(text, names)
    for r in out.get("PD") or []:
        if not isinstance(r, dict):
            continue
        name = str(r.get("response") or "").strip()
        abbrev = str(r.get("response_abbrev") or "").strip() or name
        if not (name or abbrev):
            continue
        slug = v2pd._abbrev_slug(abbrev)
        seen[slug] = seen.get(slug, 0) + 1
        key = f"{stem}::{slug}" + (f"::{seen[slug]}" if seen[slug] > 1 else "")
        fam = str(r.get("model_family") or "unknown").strip().lower()
        if fam not in v2pd._MODEL_FAMILIES:
            fam = "unknown"
        response = {"name": name, "abbrev": abbrev,
                    "unit_verbatim": str(r.get("response_unit") or ""),
                    "type": str(r.get("response_type") or "continuous")}
        bio = v2pd.link_biomarker(name, abbrev, response["unit_verbatim"])
        response.update({"biomarker_id": bio["biomarker_id"],
                         "biomarker_unit_template": bio["unit_template"],
                         "loinc": bio["loinc"], "link_method": bio["link_method"]})
        flags: list[str] = []
        dk = str(r.get("driver_kind") or "none")
        if dk == "dose":
            driver = {"kind": "dose_only", "driver_compound": str(r.get("driver_compound") or ""),
                      "driver_unit_verbatim": str(r.get("driver_unit") or ""),
                      "sequential_fit": r.get("sequential_fit") == "yes", "pk_stem": None}
        else:
            try:
                driver = v2pd.resolve_driver(drug, stem, str(r.get("driver_compound") or ""),
                                             str(r.get("driver_unit") or ""),
                                             str(r.get("sequential_fit") or "unknown"))
            except FileNotFoundError:            # no KB entry to resolve against
                driver = {"kind": "not_resolved",
                          "driver_compound": str(r.get("driver_compound") or ""),
                          "driver_unit_verbatim": str(r.get("driver_unit") or ""),
                          "sequential_fit": r.get("sequential_fit") == "yes", "pk_stem": None}
        foreign = other_drug_driver(drug, driver, names, aliases)
        if foreign:
            _log(f"{drug}/{stem}: '{abbrev}' dropped — driven by {foreign}, not {drug}")
            continue
        params, variability, dropped, unquoted = [], [], 0, []
        direction = str(r.get("effect_direction") or "unknown").lower()
        for p in r.get("parameters") or []:
            if not isinstance(p, dict) or str(p.get("value") or "").strip() == "":
                continue
            pid, how = _link(p, ontology)
            row = ontology["id_row"].get(pid) or {}
            cat = str(row.get("category_id") or "")
            label = str(p.get("name") or p.get("symbol") or "")
            entry = {"label_verbatim": label, "symbol": str(p.get("symbol") or "") or None,
                     "parameter_id": pid, "parameter_name": row.get("parameter_name", label),
                     "category_id": cat or None, "link_method": how,
                     "value": str(p.get("value")).strip(),
                     "unit_verbatim": str(p.get("unit") or ""),
                     "unit_system": v2pd._unit_system_for(pid),
                     "quote": str(p.get("quote") or "")[:200], "source": f"{stem}:pdv3"}
            if paper_class != "biomarker_turnover" and not v2pd._shared_table_pd_row(
                    entry, label, response):
                dropped += 1
                continue
            if pid in _VARIABILITY_IDS or cat == "G10":
                variability.append(entry)
                continue
            if pid in _BASELINE_FOLD:
                pid = _BASELINE_FOLD[pid]
                brow = ontology["id_row"].get(pid) or {}
                entry.update({"parameter_id": pid, "parameter_name": brow.get("parameter_name", label),
                              "unit_system": v2pd._unit_system_for(pid)})
            want = _MAX_EFFECT_FOR.get(direction)
            if want and pid in ("Q320", "Q323") and pid != want:
                wrow = ontology["id_row"].get(want) or {}
                flags.append(f"{label}: {pid}→{want} — the drug's effect is {direction}")
                entry.update({"parameter_id": want, "link_method": "direction",
                              "parameter_name": wrow.get("parameter_name", label)})
            if entry["unit_system"] in ("driver_concentration", "driver_dose"):
                entry["unit_verbatim"] = entry["unit_verbatim"] or driver.get("driver_unit_verbatim", "")
            if not _num_in_text(entry["value"], text):
                unquoted.append(label)
                entry["value_not_in_text"] = True
            params.append(entry)
        if dropped:
            flags.append(f"{dropped} PK row(s) the reading returned were dropped")
        if unquoted:
            flags.append(f"value not found in the paper text: {', '.join(unquoted[:6])}")
        rec = {"stem": stem, "response_abbrev": slug, "response": response,
               "model_family": fam, "template_id": v2pd._FAMILY_TEMPLATE.get(fam),
               "effect_direction": direction,
               "effect_form": str(r.get("effect_form") or "unknown").lower(),
               "equation": str(r.get("equation") or "") or None,
               "model_statement": str(r.get("model_statement") or "") or None,
               "paper_class": paper_class or None, "driver": driver, "parameters": params,
               "variability": variability,
               "covariate_definitions": {},
               "pd_tier": "population" if r.get("population_model") else "descriptive"}
        # the family against the parameter signature: a disagreement is visible, not silent
        guess, why = engineer_pd.infer_family({**rec, "status": "extracted"})
        cls = lambda f: ("turnover" if f.startswith("indirect_response") else    # noqa: E731
                         "emax" if f in ("emax", "sigmoid_emax") else f)
        # the parameters decide the CLASS (turnover / Emax / linear), not the subtype — III and
        # IV, or Emax with/without a Hill row the paper fixed, are the reading's to say
        if guess and fam != "unknown" and cls(guess) != cls(fam):
            flags.append(f"family {fam} but the parameters read as {guess} ({why})")
        if fam == "unknown" and guess:
            flags.append(f"family unknown; the parameters read as {guess} ({why})")
        rec["interpretation_flags"] = flags
        rec["status"] = "extracted" if params else "route_to_review"
        rec["provenance"] = {"pd_version": VERSION, "method": "one_call", "stem": stem,
                             "model": model_label, "source": meta.get("source"),
                             "species": out.get("species")}
        result[key] = rec
    return result


# ── per drug ─────────────────────────────────────────────────────────────────────────────

def _load(f: Path) -> dict:
    try:
        return (yaml.load(f.read_text(encoding="utf-8"), Loader=yaml.CSafeLoader) or {}) \
            if f.is_file() else {}
    except (OSError, yaml.YAMLError):
        return {}


def _dump(f: Path, data: dict) -> None:
    f.parent.mkdir(parents=True, exist_ok=True)
    f.write_text(yaml.safe_dump(data, sort_keys=True, allow_unicode=True, width=120),
                 encoding="utf-8")


def paper_set(drug_dir: Path, *, truth_only: bool = False, only_stems: set | None = None,
              truth_root: Path | None = None) -> list[str]:
    """The papers v3 reads: the caller's set (the agent's pkpd_modeling set), else the truth
    papers (--truth-only), else every paper PD relevance / screen / a v2 record points at."""
    if truth_only:
        root = truth_root or naive.DEFAULT_TRUTH_ROOT
        t = _load(root / "drugs" / drug_dir.name / "papers" / "_truth_pd.yaml")
        return sorted({str(k).split("::")[0] for k in t})
    stems: set[str] = set()
    pdir = drug_dir / "papers"
    for s, v in _load(pdir / "_pd_relevance.yaml").items():
        if isinstance(v, dict) and (v.get("relevant") or v.get("verdict") == "relevant"):
            stems.add(s)
    for s, v in _load(pdir / v2pd.SCREEN_FILE).items():
        if isinstance(v, dict) and (v.get("is_poppd") == "yes" or v.get("has_exposure_response") == "yes"):
            stems.add(s)
    stems |= {str(k).split("::")[0] for k in _load(pdir / v2pd.INTERPRET_FILE)}
    if only_stems is not None:
        stems = (stems & set(only_stems)) or set(only_stems)
    return sorted(stems)


def _empty_reading_hint(drug: str, stem: str) -> str:
    """The note added to the user message for a second reading, or '' when the PD relevance
    screen did not find the paper extractable (verdict relevant, extractability >= 5)."""
    try:
        rel = _load(paths.find_drug_dir(v2.slugify(drug)) / "papers" / "_pd_relevance.yaml")
    except Exception:
        return ""
    r = rel.get(stem) if isinstance(rel, dict) else None
    if not isinstance(r, dict) or r.get("verdict") != "relevant":
        return ""
    try:
        if int(r.get("extractability") or 0) < 5:
            return ""
    except (TypeError, ValueError):
        return ""
    reason = str(r.get("reason") or "").strip()
    return ("\n\nNOTE: a screen of this paper found: \"" + reason + "\" A concentration- or "
            "dose-response fit the paper reports (IC50/EC50/Emax from a fitted curve, in vitro "
            "included, with species \"in vitro\") IS a PD record: report it. Leave the list "
            "empty only if the paper truly states no fitted exposure-response value.")


def _read(drug, stem, text, meta, manifest, *, backend, model, url, slot, raw_cache,
          pdir_out, force, backends) -> dict | None:
    """One reading of one paper by one model, cached per (slot, input hash, model)."""
    label = f"{backend}:{model}"
    user = user_prompt(drug, manifest, text)
    h = hashlib.sha1((SYSTEM_PROMPT + user + label).encode("utf-8")).hexdigest()[:16]
    key = stem if slot == "primary" else f"{stem}::xcheck::{label}"
    prev = raw_cache.get(key) or {}
    cached = not force and prev.get("hash") == h and isinstance(prev.get("answer"), dict)
    if cached:
        out, tok = prev["answer"], prev.get("tokens")
        # A cached empty reading gets the second reading only on request: the KB holds ~5,300
        # empty readings of papers the screen found extractable (2026-11-04), ~5,000 calls of
        # ~14k input tokens if every one were re-asked on the drug's next PD run.
        retry_cached = os.environ.get("PK_PDV3_RETRY_EMPTY", "").strip().lower() in {
            "1", "true", "yes", "on"}
        if (not retry_cached or prev.get("second_tried") or slot != "primary"
                or out.get("PD")):
            return out
    else:
        if label not in backends:
            backends[label] = make_backend(backend, model, url)
        try:
            out, raw, tok = naive.call_model(backends[label], SYSTEM_PROMPT, user, SCHEMA)
        except Exception as e:
            _log(f"{drug}/{stem}: {slot} reading by {label} failed ({type(e).__name__}: {e})")
            return None
    second = False
    hint = _empty_reading_hint(drug, stem) if (
        slot == "primary" and isinstance(out, dict) and not out.get("PD")) else ""
    if hint:
        # An empty reading of a paper the PD relevance screen found extractable: ask once more
        # with the screen's own finding. qwen3.8-27b answered PD: [] in ~30 tokens for
        # dacarbazine's in-vitro IC50 papers (Tabandeh_2025, Filippi_2026, 2026-11-03), whose
        # screen reads 'reports dose-response curves and specific IC50 values'. A cached empty
        # reading gets the same one second reading; 'second_tried' stops any further one, and
        # the entry keeps the first prompt's hash so later runs reuse it.
        if label not in backends:
            backends[label] = make_backend(backend, model, url)
        try:
            out2, _raw2, tok2 = naive.call_model(backends[label], SYSTEM_PROMPT, user + hint,
                                                 SCHEMA)
        except Exception as e:
            _log(f"{drug}/{stem}: second reading by {label} failed ({type(e).__name__}: {e})")
            out2, tok2 = None, None
        if isinstance(out2, dict) and out2.get("PD"):
            _log(f"{drug}/{stem}: empty reading; second reading with the relevance screen's "
                 f"finding gave {len(out2['PD'])} PD record(s)")
            out, second = out2, True
        if isinstance(tok, dict) and isinstance(tok2, dict):
            tok = {k: (tok.get(k) or 0) + (tok2.get(k) or 0) for k in set(tok) | set(tok2)}
    elif cached:
        return out
    raw_cache[key] = {"hash": h, "model": label, "answer": out, "tokens": tok,
                      **({"second_tried": True} if hint else {}),
                      **({"second_reading": True} if second else {}),
                      "source": meta.get("source") if not cached else prev.get("source"),
                      "at": datetime.now(timezone.utc).isoformat(timespec="seconds")}
    _dump(pdir_out / RAW_FILE, raw_cache)
    return out


_SUPERSCRIPT = str.maketrans("⁰¹²³⁴⁵⁶⁷⁸⁹⁻⁺", "0123456789-+")
_LEAD_NUMBER = re.compile(
    r"^\s*([-+]?\d+(?:[.,]\d+)?(?:[eE][-+]?\d+)?)"
    r"(?:\s*[x×*·]\s*10\s*\^?\s*\(?\s*([-+−]?\d+)\s*\)?)?")


def _lead_number(value) -> str | None:
    """The number a printed value starts with, in a canonical spelling: '8 x 10^9/M/s',
    '8 × 10⁹' and '8e9' are one number; '5.9 pg/ml (1.47 x 10^-7 µM)' is 5.9."""
    s = str(value or "").translate(_SUPERSCRIPT).replace(" ", " ").replace("−", "-")
    m = _LEAD_NUMBER.match(s)
    if not m:
        return None
    try:
        x = float(m.group(1).replace(",", "."))
        if m.group(2):
            x *= 10.0 ** int(m.group(2).replace("−", "-"))
    except (ValueError, OverflowError):
        return None
    return f"{x:.6g}"


def _param_pairs(rec: dict) -> set:
    """(Q-code, value) of a record's parameters, values compared as numbers where they are."""
    out = set()
    for p in rec.get("parameters") or []:
        if not isinstance(p, dict) or not p.get("parameter_id"):
            continue
        v = str(p.get("value") or "").strip()
        out.add((p["parameter_id"], _lead_number(v) or v))
    return out


_NAME_STOP = {"the", "of", "in", "on", "and", "or", "by", "for", "to", "with", "at", "a", "an",
              "level", "levels", "concentration", "concentrations", "change", "effect", "response"}


def _name_tokens(rec: dict, key: str) -> set:
    """The words a record's response is called by: its name, abbreviation and key tail."""
    resp = rec.get("response") if isinstance(rec.get("response"), dict) else {}
    text = " ".join(str(x or "") for x in (resp.get("name"), resp.get("abbrev"),
                                           rec.get("response_abbrev"),
                                           key.split("::", 1)[1] if "::" in key else ""))
    toks = {t for t in re.split(r"[^a-z0-9]+", text.lower().replace("_", " ")) if t}
    return {t for t in toks if t not in _NAME_STOP and t not in v2pd._JUNK_TEXT
            and (len(t) >= 3 or any(c.isdigit() for c in t))}


def _same_named(a: dict, a_key: str, b: dict, b_key: str) -> float:
    """How well two records' response names cover each other (0..1): the shared words over the
    shorter name's words, so 'VEGF' and 'VEGF concentration in vitreous' are 1.0. Two linked
    biomarkers that differ are 0, whatever the words."""
    ba = ((a.get("response") or {}) if isinstance(a.get("response"), dict) else {}).get("biomarker_id")
    bb = ((b.get("response") or {}) if isinstance(b.get("response"), dict) else {}).get("biomarker_id")
    if ba and bb and ba != bb:
        return 0.0
    ta, tb = _name_tokens(a, a_key), _name_tokens(b, b_key)
    if not ta or not tb:
        return 0.0
    return len(ta & tb) / min(len(ta), len(tb))


def _pair_by_evidence(key: str, prim: dict, primary: dict, secondary: dict,
                      claimed: set) -> dict | None:
    """The secondary record of the same paper that describes this response when the two
    readers NAMED it differently ('inositol phosphate turnover' vs 'histamine-induced inositol
    phosphates generation / [Ca2+]i' — Sharif_1996, both IC50 = 8 nM, Q322). Pairing here only
    decides what is COMPARED, never what is kept, so it may be broader than same_response
    (which feeds a de-duplication that deletes): the unclaimed record sharing the most
    (Q-code, value) parameters, else — one record on each side of the paper — that one."""
    stem = key.split("::", 1)[0]
    cands = {k: r for k, r in secondary.items()
             if k.split("::", 1)[0] == stem and k not in claimed}
    if not cands:
        return None
    mine = _param_pairs(prim)
    best = max(cands, key=lambda k: len(mine & _param_pairs(cands[k])))
    if mine & _param_pairs(cands[best]):
        return cands[best]
    # the same response under another abbreviation: 'GP IIb/IIIa RO' and 'Occupancy' both name
    # 'GP IIb/IIIa receptor occupancy' (abciximab Abernethy_2002). A shared Q-code alone is
    # NOT enough: two responses of one paper each with an IC50 would be compared, and the
    # wrong pair reads as a dispute.
    score = {k: _same_named(prim, key, r, k) for k, r in cands.items()}
    named = max(score, key=lambda k: score[k])
    if score[named] >= NAME_PAIR_MIN:
        return cands[named]
    n_prim = sum(1 for k in primary if k.split("::", 1)[0] == stem)
    return next(iter(cands.values())) if n_prim == 1 and len(cands) == 1 else None


NAME_PAIR_MIN = 0.6


def _cross_check(primary: dict, secondary: dict, *, sec_label: str, pdir_out: Path) -> dict:
    """v2's reconciliation on v3 readings: pair each primary record with the secondary's
    record for the same response (key, else response identity), compare field by field
    (scholarpd.compare_pd), merge the reader into _crosscheckpd.yaml, and stamp the
    primary's cross_check / reliability (scholarpd._apply_pd_reliability)."""
    results = _load(pdir_out / v2pd.XCHECK_FILE)
    claimed: set = set()
    for key, prim in primary.items():
        stem = key.split("::", 1)[0]
        cp, by = secondary.get(key), "key"
        if cp is None:
            cp, by = next(((r for k, r in secondary.items() if k.split("::", 1)[0] == stem
                            and k not in claimed and v2pd.same_response(prim, key, r, k))),
                          None), "response"
        if cp is None:
            cp, by = _pair_by_evidence(key, prim, primary, secondary, claimed), "parameters"
        if cp is not None:
            claimed.add(next((k for k, r in secondary.items() if r is cp), None))
        out = v2pd.compare_pd(prim, cp or {})
        out["cross_check"]["models"] = {"primary": (prim.get("provenance") or {}).get("model"),
                                        "secondary": sec_label}
        if cp is not None:
            out["cross_check"]["paired_by"] = by
        # a reader's verdict is about the primary it compared against: one recorded against
        # another primary (the v2 record, an older v3 reading by another model) is not a vote
        # on this one — Jung_2024 kept gpt-oss:120b's empty 2026-09-30 reading of the v2
        # record and stayed 'unconfirmed' after gpt-6-luna agreed on every field
        prim_label = (prim.get("provenance") or {}).get("model")
        prior = {m: r for m, r in v2._readers_of((results.get(key) or {}).get("cross_check")
                                                 or {}).items()
                 if isinstance(r, dict) and r.get("primary") == prim_label}
        readers = v2._merge_readers(prior, out["cross_check"], sec_label)
        readers[v2.model_ids_canonical(sec_label)]["primary"] = prim_label
        out["cross_check"]["readers"] = readers
        results[key] = out
    _dump(pdir_out / v2pd.XCHECK_FILE, results)
    v2pd._apply_pd_reliability(primary, results)
    return results


def extract_drug(drug: str, *, backend: str = DEFAULT_BACKEND, model: str | None = None,
                 ollama_url: str | None = None, only_stems: set | None = None,
                 truth_only: bool = False, force: bool = False,
                 out_papers: Path | None = None, max_chars: int = DEFAULT_MAX_CHARS,
                 xcheck_backend: str | None = None, xcheck_model: str | None = None,
                 xcheck_url: str | None = None) -> dict:
    """Read every PD paper of *drug* with one call each; write v2-shaped caches to the drug's
    papers/ (or *out_papers*, a benchmark overlay). Returns the interpret records written."""
    d = paths.find_drug_dir(re.sub(r"[^a-z0-9]+", "_", drug.lower()).strip("_"))
    if d is None:
        return {}
    model = model or DEFAULT_MODELS.get(backend)
    pdir_out = out_papers or (d / "papers")
    stems = paper_set(d, truth_only=truth_only, only_stems=only_stems)
    manifest = _load(d / "manifest.yaml")
    raw_cache = _load(pdir_out / RAW_FILE)
    label = f"{backend}:{model}"
    xlabel = f"{xcheck_backend}:{xcheck_model}" if xcheck_backend and xcheck_model else None
    backends: dict = {}
    new: dict = {}
    sec_all: dict = {}
    _log(f"{drug}: {len(stems)} paper(s) to read with {label}"
         + (f", cross-checked by {xlabel}" if xlabel else ""))
    for stem in stems:
        text, meta = naive.build_input(d, stem, max_chars=max_chars)
        if not text.strip():
            continue
        out = _read(drug, stem, text, meta, manifest, backend=backend, model=model,
                    url=ollama_url, slot="primary", raw_cache=raw_cache, pdir_out=pdir_out,
                    force=force, backends=backends)
        if out is None:
            continue
        recs = to_records(drug, stem, out or {}, text, meta, model_label=label)
        if xlabel and recs:
            sec = _read(drug, stem, text, meta, manifest, backend=xcheck_backend,
                        model=xcheck_model, url=xcheck_url, slot="xcheck",
                        raw_cache=raw_cache, pdir_out=pdir_out, force=force, backends=backends)
            if sec is not None:
                sec_all.update(to_records(drug, stem, sec, text, meta, model_label=xlabel))
        for k, r in recs.items():
            _log(f"{drug}/{k}: {r['model_family']} / {r['effect_direction']} — "
                 f"{len(r['parameters'])} param(s), {r['status']}"
                 + (f" [{'; '.join(r['interpretation_flags'])}]" if r["interpretation_flags"] else ""))
        new.update(recs)
        new.setdefault(f"__read__{stem}", None)          # marks the stem as read (even if empty)
    read = {k[len("__read__"):] for k in new if k.startswith("__read__")}
    new = {k: v for k, v in new.items() if not k.startswith("__read__")}
    if xlabel and new:
        xres = _cross_check(new, sec_all, sec_label=xlabel, pdir_out=pdir_out)
        for k in new:
            cc = (xres.get(k) or {}).get("cross_check") or {}
            _log(f"{drug}/{k}: cross-check {new[k]['cross_check'].get('reliability')} "
                 f"(agreement {(cc.get('summary') or {}).get('agreement_rate')})")
    # replace — not merge — the records of every stem v3 read, so v2 leftovers do not mix in
    cur = _load(pdir_out / v2pd.INTERPRET_FILE)
    cur = {k: v for k, v in cur.items() if str(k).split("::")[0] not in read}
    cur.update(new)
    _dump(pdir_out / v2pd.INTERPRET_FILE, cur)
    if out_papers is None:
        val = v2pd.validate_pd(drug, new, force=True)
    else:
        # validate_pd writes to the drug's canonical papers/ — run it, then move its answer
        val = _validate_into(drug, new, pdir_out)
    _log(f"{drug}: {len(new)} PD record(s) from {len(read)} paper(s) — "
         f"{sum(1 for v in val.values() if (v.get('pd_validation') or {}).get('provisional_status') == 'extracted')} extracted")
    return new


def cross_check_drug(drug: str, *, xcheck_backend: str, xcheck_model: str,
                     xcheck_url: str | None = None, only_keys: set | None = None,
                     force: bool = False, max_chars: int = DEFAULT_MAX_CHARS) -> dict:
    """The second reading ALONE, for v3 records that already exist (pk.crosscheck — a run
    made with --no-xcheck has the records, not the verdicts). Per paper behind a v3 record:
    the same whole-paper input the primary read, read once by the second model (cached in
    _pdv3_raw.yaml under stem::xcheck::<label>, so a repeat costs nothing), then the
    in-run reconciliation (_cross_check → _crosscheckpd.yaml + each record's cross_check /
    reliability). No primary call, no re-validation (reliability never changes the validate
    status). Records not from v3 are left to v2's staged check. Returns {key: reliability}."""
    d = paths.find_drug_dir(re.sub(r"[^a-z0-9]+", "_", drug.lower()).strip("_"))
    if d is None:
        return {}
    pdir = d / "papers"
    cur = _load(pdir / v2pd.INTERPRET_FILE)
    primary = {k: v for k, v in cur.items() if isinstance(v, dict)
               and (v.get("provenance") or {}).get("pd_version") == "v3"
               and (only_keys is None or k in only_keys)}
    if not primary:
        return {}
    manifest = _load(d / "manifest.yaml")
    raw_cache = _load(pdir / RAW_FILE)
    xlabel = f"{xcheck_backend}:{xcheck_model}"
    backends: dict = {}
    sec_all: dict = {}
    stems = sorted({str(k).split("::", 1)[0] for k in primary})
    _log(f"{drug}: cross-checking {len(primary)} v3 record(s) from {len(stems)} paper(s) with {xlabel}")
    for stem in stems:
        text, meta = naive.build_input(d, stem, max_chars=max_chars)
        if not text.strip():
            continue
        sec = _read(drug, stem, text, meta, manifest, backend=xcheck_backend, model=xcheck_model,
                    url=xcheck_url, slot="xcheck", raw_cache=raw_cache, pdir_out=pdir,
                    force=force, backends=backends)
        if sec is not None:
            sec_all.update(to_records(drug, stem, sec, text, meta, model_label=xlabel))
    xres = _cross_check(primary, sec_all, sec_label=xlabel, pdir_out=pdir)
    # the reliability stamps live in the interpret cache, beside the records they judge
    cur = _load(pdir / v2pd.INTERPRET_FILE)
    cur.update(primary)
    _dump(pdir / v2pd.INTERPRET_FILE, cur)
    out = {}
    for k in primary:
        rel = (primary[k].get("cross_check") or {}).get("reliability")
        cc = (xres.get(k) or {}).get("cross_check") or {}
        _log(f"{drug}/{k}: cross-check {rel} (agreement {(cc.get('summary') or {}).get('agreement_rate')})")
        out[k] = rel
    return out


def replay_drug(drug: str, *, papers: Path | None = None) -> dict:
    """Rebuild a drug's v3 records from its FROZEN readings (papers/_pdv3_raw.yaml, primary
    slot) with no LLM: the deterministic checks (linking, PK-row filter, variability split,
    direction, driver, value-in-text, family signature) and validate_pd. The regression gate
    runs this, so a change to those checks is scored offline. Returns the records."""
    d = paths.find_drug_dir(re.sub(r"[^a-z0-9]+", "_", drug.lower()).strip("_"))
    if d is None:
        return {}
    pdir = papers or (d / "papers")
    raw = _load(pdir / RAW_FILE)
    new: dict = {}
    for key, v in sorted(raw.items()):
        if "::" in key or not isinstance(v, dict) or not isinstance(v.get("answer"), dict):
            continue
        text, meta = naive.build_input(d, key, max_chars=DEFAULT_MAX_CHARS)
        new.update(to_records(drug, key, v["answer"], text or "", meta or {},
                              model_label=str(v.get("model") or "")))
    read = {k for k in raw if "::" not in k}
    cur = _load(pdir / v2pd.INTERPRET_FILE)
    cur = {k: v for k, v in cur.items() if str(k).split("::")[0] not in read}
    cur.update(new)
    _dump(pdir / v2pd.INTERPRET_FILE, cur)
    v2pd.validate_pd(drug, new, force=True)
    return new


def _validate_into(drug: str, recs: dict, pdir_out: Path) -> dict:
    """validate_pd into an overlay: run it under a throwaway cache suffix, then move the
    entries into the overlay's _validatepd.yaml and remove the suffixed file."""
    sfx = "__pdv3tmp"
    out = v2pd.validate_pd(drug, recs, force=True, cache_suffix=sfx)
    d = paths.find_drug_dir(re.sub(r"[^a-z0-9]+", "_", drug.lower()).strip("_"))
    tmp = d / "papers" / v2pd._sfx(v2pd.VALIDATE_FILE, sfx)
    try:
        tmp.unlink()
    except OSError:
        pass
    cur = _load(pdir_out / v2pd.VALIDATE_FILE)
    read = {str(k).split("::")[0] for k in recs}
    cur = {k: v for k, v in cur.items() if str(k).split("::")[0] not in read}
    cur.update(out)
    _dump(pdir_out / v2pd.VALIDATE_FILE, cur)
    return out


def overlay_tag(backend: str, model: str | None) -> str:
    m = re.sub(r"[^A-Za-z0-9]+", "_", model or "default").strip("_")
    tag = f"{TAG_PREFIX}__{backend}__{m}"
    eff = (os.environ.get("OPENAI_REASONING_EFFORT") or "").strip()
    return tag + (f"__{eff}" if backend == "openai" and eff else "")


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--drug", action="append")
    g.add_argument("--source")
    ap.add_argument("--backend", default=DEFAULT_BACKEND)
    ap.add_argument("--model", default=None)
    ap.add_argument("--ollama-url", default=ollama_host())
    ap.add_argument("--truth-only", action="store_true",
                    help="read only the papers with curated PD truth (benchmark)")
    ap.add_argument("--overlay", action="store_true",
                    help="write to benchmark/pdv3__{backend}__{model}/kb/, not the canonical KB")
    ap.add_argument("--out", default=str(paths.benchmark_root()))
    ap.add_argument("--force", action="store_true", help="ignore cached answers")
    ap.add_argument("--max-chars", type=int, default=DEFAULT_MAX_CHARS)
    ap.add_argument("--xcheck-backend", default=None,
                    help="second reader's backend (ollama | openai | anthropic): every paper with "
                         "records is read again and compared field by field (_crosscheckpd.yaml)")
    ap.add_argument("--xcheck-model", default=None)
    ap.add_argument("--xcheck-url", default=None, help="second reader's Ollama host")
    a = ap.parse_args(argv)
    os.environ.setdefault("PK_OLLAMA_NUM_CTX", naive.DEFAULT_NUM_CTX)
    os.environ.setdefault("PK_OLLAMA_TIMEOUT", naive.DEFAULT_TIMEOUT_S)
    model = a.model or DEFAULT_MODELS.get(a.backend)
    dirs = ([paths.find_drug_dir(re.sub(r"[^a-z0-9]+", "_", x.lower()).strip("_")) for x in a.drug]
            if a.drug else paths.resolve_source_dirs(a.source))
    tag = overlay_tag(a.backend, model)
    n = 0
    for d in [x for x in dirs if x is not None]:
        drug = paths.entity_name(d)
        out_papers = None
        if a.overlay:
            ov = Path(a.out) / tag / "kb" / "drugs" / d.name
            naive._link_identity(d, ov)
            out_papers = ov / "papers"
        n += len(extract_drug(drug, backend=a.backend, model=model, ollama_url=a.ollama_url,
                              truth_only=a.truth_only, force=a.force, out_papers=out_papers,
                              max_chars=a.max_chars, xcheck_backend=a.xcheck_backend,
                              xcheck_model=a.xcheck_model, xcheck_url=a.xcheck_url))
    _log(f"DONE: {n} PD record(s)" + (f" → {a.out}/{tag}/kb" if a.overlay else ""))
    return 0


if __name__ == "__main__":
    sys.exit(main())
