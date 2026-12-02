#!/usr/bin/env python3
"""
pk/review_params.py — SECONDARY reference PK/PD/PGx parameters from REVIEW papers.

Primary extractors (scholarv2 / scholarpd / scholarpgx) target papers that FIT a model and
so screen reviews out (a review is not a population model). But a review consolidates the
primary literature's parameters in a more consumable form — typical CL/V/t½, Cmax/AUC, DDI
and genotype effects — usually in prose or summary tables. This module pulls those verbatim
{parameter, value, unit} from a review's parameter-bearing text, links each to the ontology,
and writes papers/_review_params.yaml tagged provenance='review-secondary'.

These are REFERENCE values (not a fitted model): usable to seed/cross-check the primary
extractors, or to fill gaps when no primary popPK/PD/PGx paper is available. consolidate_review_
models() feeds popPK; consolidate_review_pd() feeds PD, under stricter gates (see there — a
potency belongs to a response, not just to a drug). They are never
promoted to a curated model on their own — a review reports someone else's numbers.

Usage:
  python -m pharmacolib.pk.review_params tolvaptan [--backend ollama] [--force]
"""

from __future__ import annotations

from pharmacolib.llm_defaults import ollama_host

from pharmacolib.llm_defaults import DEFAULT_BACKEND
import argparse
import os
import re
import sys
from datetime import datetime, timezone
from pathlib import Path

import yaml

from pharmacolib import paths
from pharmacolib.pk import scholarv2 as v2
from pharmacolib.pk.agent import DEFAULT_MODELS, GROBID_DEFAULT_URL, make_backend, papers_dir, slugify
from pharmacolib.pk.analyte import (biomarker_paper_reason, label_names_biomarker,
                                             poppk_verdict)
from pharmacolib.pk.refine import group_papers

_log = v2._log
_norm = v2._norm
NIL_ID = v2.NIL_ID
OUTPUT_FILE = "_review_params.yaml"

# A review / secondary-source paper by title (screens as is_poppk=no but consolidates data).
_REVIEW_TITLE_RE = re.compile(
    r"\breview\b|\boverview\b|\bpharmacology of\b|pharmacokinetic (?:and pharmacodynamic )?"
    r"propert|\bproperties\b|\bupdate\b|\bmonograph\b|clinical pharmacology of|\ba new (?:therapeutic|"
    r"agent|drug)\b|systematic review|meta-analysis", re.IGNORECASE)

# A sentence worth transcribing: names a parameter AND carries a number (optionally a unit).
_PARAM_KW_RE = re.compile(
    r"clearance|\bCL/?F?\b|volume of distribution|\bV[dcz]?/?F?\b|half-?life|\bt ?1/2\b|"
    r"\bAUC\w*\b|\bC ?max\b|\bC ?min\b|\bT ?max\b|bioavailab|absorption rate|\bka\b|\bEC ?50\b|"
    r"\bE ?max\b|potency|\bkel\b|protein binding|\bfu\b|steady state|exposure|"
    r"CYP\d|genotype|polymorphism|\ballele\b|metaboli[sz]er", re.IGNORECASE)
_NUM_UNIT_RE = re.compile(
    r"\d[\d.,]*\s*(?:L/h(?:/kg)?|mL/min(?:/kg)?|L/kg|L\b|mL\b|ng/mL|µg/mL|mg/L|h\b|hours?|%|mg\b|"
    r"fold|-fold)", re.IGNORECASE)


def is_review(stem: str, title: str, screen_result: dict | None) -> bool:
    """A paper is treated as a secondary/review source when its title reads like a review AND
    the primary popPK screen did not find a fitted model (is_poppk != yes)."""
    if not _REVIEW_TITLE_RE.search(title or ""):
        return False
    if screen_result and str(screen_result.get("is_poppk")).lower() == "yes":
        return False                             # a real modelling paper — let the primary path have it
    return True


# S33 — how much of the paper the review reader actually gets.
#
# The selection below used to require a parameter keyword AND a digit IN THE SAME SENTENCE,
# and nothing else was ever shown. Measured over 95 review papers, that handed the reader a
# median of 2,653 characters of a 29,741-character body, and under 1,000 characters for 29 %
# of them. amoxicillin Albanell-Fernández_2025 — the paper the review cross-check was first
# reported on — got 202 characters of 59,954: one sentence, with no number in it. The second
# reader then answered honestly with nothing, and 413 of 413 records in the KB-wide backfill
# were stamped 'secondary_empty'. That verdict described the evidence, not the models.
_EVIDENCE_FLOOR = 1500          # below this, the reader has not been shown the paper
_SEND_WINDOW = 6000             # what actually reaches the extractor — the floor cannot exceed it


def _param_sentences(body: str, budget: int = 6000, kw_re=None) -> str:
    """Parameter-bearing prose from a review's body.

    A sentence qualifies when it names a parameter and carries a number, OR when it names one
    and its NEIGHBOUR carries the number — reviews routinely split the two ("Clearance was
    reduced in the elderly. Mean CL/F was 21 L/h.")."""
    sents = [s.strip() for s in re.split(r"(?<=[.])\s+", body or "") if s.strip()]
    keep = []
    for i, s in enumerate(sents):
        has_kw = bool((kw_re or _PARAM_KW_RE).search(s))
        has_num = bool(_NUM_UNIT_RE.search(s) or re.search(r"\d", s))
        if has_kw and has_num:
            keep.append(s)
            continue
        # keyword here, number next door (or the reverse) — keep the pair's numeric half too
        nb = [sents[j] for j in (i - 1, i + 1) if 0 <= j < len(sents)]
        if has_kw and any(re.search(r"\d", n) for n in nb):
            keep.append(s)
            keep += [n for n in nb if re.search(r"\d", n) and n not in keep]
    out, total = [], 0
    for s in keep:
        cost = len(s) + (1 if out else 0)          # the newline that will join it
        if total + cost > budget:
            break
        out.append(s)
        total += cost
    return "\n".join(out)


def _fallback_evidence(tei_root, budget: int) -> str:
    """What to show a reader the sentence filter left with almost nothing: the abstract, then
    the results/discussion prose. A review states its consolidated values there when it does
    not state them in a sentence the filter recognises."""
    if tei_root is None:
        return ""
    blocks: list[str] = []
    try:
        ab = tei_root.find(".//tei:profileDesc/tei:abstract", v2._TEI_NS)
        if ab is not None:
            t = v2._cell_text(ab).strip()
            if t:
                blocks.append("ABSTRACT: " + t)
        wanted = ("result", "discussion", "pharmacokinetic", "disposition", "conclusion")
        for div in tei_root.findall(".//tei:text/tei:body/tei:div", v2._TEI_NS):
            head = div.find("tei:head", v2._TEI_NS)
            htxt = (v2._cell_text(head) if head is not None else "").lower()
            if htxt and any(k in htxt for k in wanted):
                body = v2._cell_text(div).strip()
                if body:
                    blocks.append(f"{htxt.upper()}: {body}")
    except Exception:
        return ""
    return "\n\n".join(blocks)[:budget]


_REVIEW_SYSTEM = (
    "You extract REFERENCE pharmacokinetic / pharmacodynamic / pharmacogenomic parameter "
    "values that a REVIEW article states VERBATIM. Copy exactly what is printed — do not "
    "interpret, convert units, round, or compute. Output ONLY a JSON object {\"records\": [...]}. "
    "Each record: label_verbatim (e.g. 'CL/F', 't1/2', 'Cmax', 'EC50', 'CYP3A5 PM'), value "
    "(number as printed or null), value_expression (a formula/ratio string or null), "
    "unit_verbatim, is_covariate_term (true when it is a genotype/DDI effect on another "
    "parameter, e.g. a % change), parent_parameter_verbatim (the parameter it modifies, or "
    "null). Omit anything without a number.")


# How much evidence the last reading of each paper was given, so a verdict can say whether the
# two readers were shown the same paper at all (S33). Process-local and best-effort: it informs
# a note, never a decision about values.
_EVIDENCE_CHARS: dict = {}


def evidence_chars(stem: str) -> int:
    return int(_EVIDENCE_CHARS.get(stem) or 0)


def extract_review(drug: str, stem: str, tei_root, primary: str, make_backend_fn) -> list[dict]:
    """Verbatim reference records from one review paper's parameter-bearing prose, ontology-
    linked. Reuses the grammar-constrained transcribe LLM."""
    body = v2._body_text(tei_root) if tei_root is not None else ""
    text = _param_sentences(body)
    # Tables BEFORE the floor test, not after: a review whose values live in a summary table
    # has plenty of evidence, and counting only prose would send it to the fallback.
    for t in v2._tables(tei_root) if tei_root is not None else []:
        if _PARAM_KW_RE.search(f"{t.get('caption','')} {' '.join(t.get('header') or [])} {t.get('cells','')}"):
            text += "\n" + f"TABLE {t.get('caption','')}: {t.get('cells','')}"
    # S33 floor: one sentence is not a reading. Fall back to the abstract and the
    # results/discussion prose rather than asking a model to extract from nothing.
    if len(text.strip()) < _EVIDENCE_FLOOR:
        extra = _fallback_evidence(tei_root, 6000 - len(text))
        if extra:
            _log(f"[review_params] {stem}: sentence filter kept {len(text.strip())} char(s) — "
                 f"adding {len(extra)} char(s) of abstract/results (S33 floor)")
            text = (text + "\n\n" + extra).strip()
    if not text.strip():
        return []
    # What the reader is SHOWN, not what was assembled: extract_review sends a fixed window
    # below, and recording the assembled length overstated it (20,372 assembled vs 6,000 sent
    # for amoxicillin Albanell-Fernández_2025 — a number I reported before checking it).
    _EVIDENCE_CHARS[stem] = min(len(text), _SEND_WINDOW)
    recs, _notes = v2._llm_region_records(text[:_SEND_WINDOW], "reference", primary or "",
                                          f"{stem}:review", make_backend_fn)
    out = []
    for r in recs:
        label = r.get("label_verbatim", "")
        if not label or (r.get("value") is None and not r.get("value_expression")):
            continue
        lk = v2.link_parameter(label, "review", r.get("unit_verbatim", ""), make_backend_fn)
        out.append({
            "label_verbatim": label,
            "parameter_id": lk["parameter_id"], "parameter_name": lk["parameter_name"],
            "category_id": lk["category_id"], "link_method": lk["link_method"],
            "value": r.get("value"), "value_expression": r.get("value_expression"),
            "unit_verbatim": r.get("unit_verbatim", ""),
            "is_covariate_term": bool(r.get("is_covariate_term")),
            "parent_parameter_verbatim": r.get("parent_parameter_verbatim"),
            "compound": primary or "",
            "source": r.get("source"),
        })
    return out


def extract_review_params(drug: str, *, backend=DEFAULT_BACKEND, model=None,
                          ollama_url=ollama_host(),
                          grobid_url=GROBID_DEFAULT_URL, pdf_backend="grobid",
                          force=False, only_stems: set[str] | None = None) -> dict:
    """Extract secondary reference parameters from every review paper for *drug* →
    papers/_review_params.yaml keyed by stem. Returns {stem: {records, is_review, ...}}."""
    drug_dir = paths.find_drug_dir(slugify(drug))
    pdir = papers_dir(drug)
    screen_cache = {}
    sp = pdir / v2.SCREEN_FILE
    if sp.is_file():
        try:
            screen_cache = yaml.safe_load(sp.read_text(encoding="utf-8")) or {}
        except yaml.YAMLError:
            screen_cache = {}

    results: dict = {}
    out = pdir / OUTPUT_FILE
    if out.is_file():
        try:
            results = yaml.safe_load(out.read_text(encoding="utf-8")) or {}
        except yaml.YAMLError:
            results = {}

    def _mk():
        return make_backend(backend, model or DEFAULT_MODELS[backend], ollama_url)

    # Secondary-source set: review papers (title) PLUS descriptive/NCA PD papers — those in the
    # PD paper set that yielded NO fitted popPD model. Tolvaptan's PD is reported descriptively
    # (serum-sodium/urine response), so screen_pd rejects it; this recovers the concentration-
    # effect / response REFERENCE values it still contains, mirroring the PK review path.
    try:
        from pharmacolib.pk import scholar_agent as _sa
        pd_set = _sa._population_pd_stems(drug)
        pk_set = _sa._population_pk_stems(drug)
    except Exception:
        pd_set = set()
        pk_set = set()
    fitted_pd = set()
    pdd = pdir / "_interpretpd.yaml"
    if pdd.is_file():
        try:
            fitted_pd = {k.split("::", 1)[0] for k in (yaml.safe_load(pdd.read_text()) or {})}
        except yaml.YAMLError:
            fitted_pd = set()
    # item #3: mirror pd_descriptive for PK — a population_pk-typed paper (Aljaeid_2019-style:
    # real CL/AUC/Cmax tables) that never yielded a fitted popPK model (scholarv2 screen
    # rejected it, e.g. a formulation study) is not `review` and was silently skipped by the
    # original intake — its reference CL/V values were never harvested at all.
    fitted_pk = set()
    pkd = pdir / v2.INTERPRET_FILE
    if pkd.is_file():
        try:
            fitted_pk = {k.split("::", 1)[0] for k in (yaml.safe_load(pkd.read_text()) or {})}
        except yaml.YAMLError:
            fitted_pk = set()

    names = _drug_names(drug)
    n_sec = 0
    for paper in group_papers(pdir):
        stem = paper.stem
        if only_stems is not None and stem not in only_stems:
            continue
        if stem in results and not force:
            continue
        meta = {}
        mp = pdir / f"{stem}_metadata.yaml"
        if mp.is_file():
            try:
                meta = yaml.safe_load(mp.read_text(encoding="utf-8")) or {}
            except yaml.YAMLError:
                meta = {}
        review = is_review(stem, meta.get("title", ""), screen_cache.get(stem))
        pd_descriptive = (stem in pd_set) and (stem not in fitted_pd)
        pk_descriptive = (stem in pk_set) and (stem not in fitted_pk)
        if not (review or pd_descriptive or pk_descriptive):
            continue
        # substance gate (see paper_names_substance): refuse, before any LLM call, a paper
        # whose own title/abstract never names this substance — its values would otherwise
        # be relabelled as this substance's.
        if paper_names_substance(pdir, stem, names, meta) is False:
            _log(f"[review_params] {stem}: skipped — title/abstract never name {drug!r} "
                 f"(off-target secondary source)")
            continue
        why = off_target_reason(pdir, stem)
        if why:
            _log(f"[review_params] {stem}: skipped — {why} (off-target secondary source)")
            continue
        domain = "review" if review else ("pd_descriptive" if pd_descriptive else "pk_descriptive")
        n_sec += 1
        root = v2._load_tei_root(drug_dir, stem)
        primary = (screen_cache.get(stem, {}) or {}).get("primary_analyte") or drug
        # Persist a per-stem failure to disk instead of
        # letting it propagate past the loop (silently dropping every remaining stem's
        # contribution with no trace except a raw traceback in the run log — the
        # KeyboardInterrupt-during-a-network-call log anomaly this was written up from).
        # `except Exception` deliberately does NOT catch KeyboardInterrupt/BaseException — a
        # real interrupt still stops the run; only genuine extraction failures are recorded.
        try:
            recs = extract_review(drug, stem, root, primary, _mk)
        except Exception as e:
            results[stem] = {
                "is_review": review, "domain": domain, "title": meta.get("title", ""),
                "provenance": f"{domain}-secondary",
                "error": f"{type(e).__name__}: {e}",
                "error_at": datetime.now(timezone.utc).isoformat(),
            }
            pdir.mkdir(parents=True, exist_ok=True)
            out.write_text(yaml.safe_dump(results, allow_unicode=True, sort_keys=True,
                                          default_flow_style=False), encoding="utf-8")
            _log(f"[review_params] {stem} [{domain}]: FAILED ({type(e).__name__}: {e}) — "
                 f"recorded, continuing to next paper")
            continue
        results[stem] = {
            "is_review": review, "domain": domain, "title": meta.get("title", ""),
            "provenance": f"{domain}-secondary",
            "record_count": len(recs), "records": recs,
            # what this reading was shown, so a later second reading can be compared with it
            # rather than merely contrasted (S33)
            "evidence_chars": evidence_chars(stem),
            "extracted_at": datetime.now(timezone.utc).isoformat(),
        }
        pdir.mkdir(parents=True, exist_ok=True)
        out.write_text(yaml.safe_dump(results, allow_unicode=True, sort_keys=True,
                                      default_flow_style=False), encoding="utf-8")
        linked = sum(1 for r in recs if r["parameter_id"] != NIL_ID)
        _log(f"[review_params] {stem} [{domain}]: {len(recs)} reference value(s) "
             f"({linked} ontology-linked)")
    _log(f"[review_params] {drug}: {n_sec} secondary-source paper(s) processed "
         f"(reviews + descriptive PD)")
    return {s: results[s] for s in results
            if only_stems is None or s in only_stems}


# ── consolidation: build a model from review values + gap-fill primary records ──
import math
from pharmacolib.config_loader import modality

_CL_IDS = {"Q22", "Q27", "Q23", "Q24"}
_VC_IDS = {"Q61", "Q63", "Q76", "Q290"}
_VP_IDS = {"Q64", "Q82"}
_Q_IDS = {"Q30", "Q69"}
_KA_IDS = {"Q49"}
_TLAG_IDS = {"Q83"}
_THALF_IDS = {"Q57", "Q95"}
_APPARENT_IDS = {"Q27", "Q69", "Q76", "Q290", "Q82", "Q24", "Q80"}
_STRUCTURAL_IDS = _CL_IDS | _VC_IDS | _VP_IDS | _Q_IDS | _KA_IDS | _TLAG_IDS
# structural Q-code → dimension class, for validating a review value's unit (a 'CL' with a mg
# unit is a mis-link — 'dose for free-water clearance' — and must be rejected).
_CLASS_OF_ID = {**{i: "clearance" for i in _CL_IDS | _Q_IDS},
                **{i: "volume" for i in _VC_IDS | _VP_IDS},
                **{i: "rate" for i in _KA_IDS}, **{i: "time" for i in _TLAG_IDS | _THALF_IDS}}
# apparent/true parameter FAMILIES for family-aware gap-fill (don't add true CL when CL/F present).
# Component clearances count as the CL family: a model that reports CLNR + CLR (+ CL_HD)
# has its elimination fully specified, and a total CL/F imported from another paper's
# review on top of them double-counts it (Sinnappah_2020 received Chae_2012's 52.6 L/h
# beside its own CLNR/F 0.49 + CLR/F 0 + CLHD 11.4).
_FAMILY = {"Q22": "CL", "Q27": "CL", "Q23": "CL", "Q24": "CL",
           "Q79": "CL", "Q26": "CL", "Q356": "CL", "Q355": "CL",
           "Q61": "V", "Q63": "V", "Q76": "V", "Q290": "V", "Q353": "V",
           "Q64": "V2", "Q82": "V2", "Q30": "Q", "Q69": "Q", "Q49": "KA", "Q83": "TLAG"}
# A record whose ANALYTE is the metabolite reports the metabolite's own disposition under its
# own codes (CLm/F Q351, Vm/F Q367, Kfm Q305) and is never gap-filled from a review at all —
# see consolidate_review_models. When the record measures the PARENT, a metabolite volume
# says nothing about the parent's, and the parent's family is still genuinely missing.
_APPARENT_FAMILY_CODE = {"CL": "Q27", "V": "Q76", "V2": "Q82", "Q": "Q69"}
_TRUE_FAMILY_CODE = {"CL": "Q22", "V": "Q61", "V2": "Q64", "Q": "Q30"}

_UNIT_FIX = {"hours": "h", "hour": "h", "hrs": "h", "minutes": "min", "minute": "min",
             "mins": "min", "days": "day", "litres": "L", "liters": "L", "litre": "L", "liter": "L"}


def _norm_unit(u: str) -> str:
    """Normalise plural/spelled-out unit words download/GROBID leave in review prose (a
    review says 'hours', which the SI factor tables don't recognise as 'h')."""
    u = (u or "").strip()
    return _UNIT_FIX.get(u.lower(), u)


def _num(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return None


def _dim_valid(pid: str, value, unit: str) -> bool:
    """True when *unit* is a recognised unit for the structural class of *pid* — filters
    mis-linked review records (a clearance in mg, a volume in %). Non-structural pids pass."""
    cls = _CLASS_OF_ID.get(pid)
    if not cls or value is None:
        return cls is None
    _, vsi, ok = v2.canonicalize_unit(value, _norm_unit(unit), cls)
    return bool(ok)


def _mk_param_entry(pid: str, value, unit: str, compound: str, label: str, onto,
                    origin_stem: str | None = None,
                    value_si_override=None) -> dict:
    """Build an interpret-schema parameter entry (with value_si + dimension) from a review value."""
    name = (onto["id_row"].get(pid) or {}).get("parameter_name", "")
    cat = (onto["id_row"].get(pid) or {}).get("category_id", "")
    nunit = _norm_unit(unit)
    pclass = _CLASS_OF_ID.get(pid) or v2._class_from_dim(onto["dim"].get(pid, ""), name)
    unit_canon, value_si, ok = v2.canonicalize_unit(value, nunit, pclass)
    if value_si_override is not None:
        value_si, ok = value_si_override, True
    try:
        pdim = v2._unit_pint_dim(v2._prenormalize_unit(nunit)) if nunit else None
    except Exception:
        pdim = None
    return {
        "parameter_id": pid, "parameter_name": name, "name": name, "category_id": cat,
        "link_method": "review", "link_confidence": 0.7, "label_verbatim": label,
        "compound": compound, "value": (str(value) if value is not None else None),
        "value_expression": None, "rse_percent": None, "unit_verbatim": unit,
        "unit_canonical": unit_canon, "unit_dimension": str(pdim) if pdim is not None else "",
        "aggregation_key": unit_canon, "value_si": value_si, "dimension_ok": ok,
        "covariate_effects": [], "iiv": None,
        # Provenance names the PAPER the value was harvested from, not just the drug: the pool
        # is merged across every secondary paper of the drug, so '{compound}:review' left a
        # gap-filled parameter untraceable (metformin has 18 secondary papers holding a CL/F —
        # nothing said which one supplied the value). *origin_stem* is that paper.
        "source": [f"{origin_stem or compound}:review"],
    }


# Generic PK/PD nouns that follow "of"/"for" without naming an analyte — 'volume OF
# distribution', 'clearance IN patients'. Only a token that survives this filter is treated
# as an analyte qualifier.
_QUAL_STOP = {
    "distribution", "elimination", "absorption", "clearance", "excretion", "metabolism",
    "the", "a", "an", "plasma", "blood", "serum", "urine", "central", "peripheral",
    "compartment", "subjects", "subject", "patients", "patient", "healthy", "volunteers",
    "adults", "adult", "children", "neonates", "males", "male", "females", "female",
    "study", "studies", "literature", "mean", "median", "reference", "steady", "state",
    "each", "both", "all", "this", "that", "these", "those", "population", "individuals",
}
_ANALYTE_QUAL = re.compile(r"\b(?:of|for)\s+([A-Za-z][A-Za-z0-9\-]{1,30})", re.I)


def _drug_names(drug: str) -> set:
    """Normalised names this drug may be called by — generic_name + synonyms + brands + slug.
    Mirrors scholarv2._drug_name_set; kept local so review_params does not import the whole
    scholar module for one lookup.

    paths.load_manifest, not a raw yaml read: a T3DB toxin manifest names the entity
    `common_name`, so asking for `generic_name` alone returned the slug and nothing else —
    the same defect b7b2b9f7 fixed in scholarv2._drug_name_set. The substance gate below
    depends on this set, and a gate with no names cannot reject anything.
    """
    names = {str(drug).lower().replace("_", " "), str(drug).lower()}
    try:
        d = paths.find_drug_dir_fuzzy(drug) or paths.find_drug_dir(slugify(drug))
        m = paths.load_manifest(d) or {}
        names.add(str(m.get("generic_name") or "").lower())
        for key in ("synonyms", "brands"):
            for v in (m.get(key) or []):
                names.add(str(v).lower())
    except Exception:
        pass
    return {n.strip() for n in names if n and len(n.strip()) >= 3}


# ── substance-identity gate for the secondary intake ──────────────────────────────────────
#
# THE SECONDARY TIER HAD NO IDENTITY CHECK, and it is the one tier that cannot do without
# one. The primary extractors reach a paper only through the popPK screen, which answers
# `models_target_drug`; the secondary intake instead takes any paper from the drug's
# population_pk / PD query sets that produced no fitted model — i.e. precisely the papers
# the screen rejected or never saw. build_review_pk_model then stamps `compound = drug` on
# every value it reads, and extract_review is TOLD the primary analyte is the drug
# (`primary = screen_cache...primary_analyte or drug`), so a paper about another molecule is
# relabelled rather than refused.
#
# Measured on the ttd/tg toxin runs: toxin_cadmium's _interpretv2.yaml held six popPK
# records, of which five came from this tier and none were about cadmium — rivaroxaban
# (Jia_2026), bictegravir (Ekobena_2025) and three more drug popPK papers, each recorded as
# cadmium with a review-secondary provenance. Their values were then gap-filled INTO the one
# real paper (Zhong_2024, mussel cadmium toxicokinetics), so its record carried
# "gap-filled Q22 (CL) from Dai_2025's review values" — a clearance measured for a different
# molecule. toxin_nickel was the same shape: Zhao_2017 (the real nickel PBTK paper) received
# Kwack_2026's values, Kwack_2026 being a paper about an LLM agent for NONMEM modelling.
# The identical rivaroxaban record appears under both toxins, which is how a shared pool
# with no identity test looks from the outside.
#
# The test is deliberately the cheapest one that catches this: does the paper's own title or
# abstract mention the substance (or a synonym) at all? No LLM call, no network, and it runs
# before extraction so a rejected paper costs nothing. A paper whose text is unavailable is
# NOT rejected — "unverifiable" must not become "wrong", and the extractor still has its own
# evidence floor — so this can only ever remove a paper we have positive evidence against.
_MIN_GATE_CHARS = 80


def _identity_text(pdir: Path, stem: str, meta: dict | None = None) -> str:
    """Title + abstract for the substance gate, from the metadata record and abstract file."""
    if meta is None:
        meta = {}
        mp = pdir / f"{stem}_metadata.yaml"
        if mp.is_file():
            try:
                meta = yaml.safe_load(mp.read_text(encoding="utf-8")) or {}
            except yaml.YAMLError:
                meta = {}
    parts = [str(meta.get("title") or ""), str(meta.get("abstract") or ""),
             " ".join(str(k) for k in (meta.get("keywords") or []))]
    ap = pdir / f"{stem}_abstract.txt"
    if ap.is_file():
        try:
            parts.append(ap.read_text(encoding="utf-8", errors="replace"))
        except OSError:
            pass
    return " ".join(p for p in parts if p).lower()


def paper_names_substance(pdir: Path, stem: str, names: set[str],
                          meta: dict | None = None) -> bool | None:
    """Does this paper's title/abstract name the substance (or a synonym)?

    True = yes, False = text present and names it nowhere, None = too little text to judge
    (the caller must treat None as "do not reject").
    """
    text = _identity_text(pdir, stem, meta)
    if len(text.strip()) < _MIN_GATE_CHARS:
        return None
    for n in names:
        n = str(n).strip().lower()
        if len(n) < 4:
            continue        # 'ion', 'cd2+' and other short tokens match far too much prose
        # bounded by non-alphanumerics, not \b: names carry '(2+)', ',' and '-' at the edges
        if re.search(rf"(?<![a-z0-9]){re.escape(n)}(?![a-z0-9])", text):
            return True
    return False


def off_target_reason(pdir: Path, stem: str) -> str | None:
    """Why the paper's own PK relevance pre-screen says its kinetics are not this substance's,
    or None.

    `_pk_relevance.yaml` 'irrelevant' is the reader's verdict that the paper reports no PK of
    THIS substance — in the secondary tier almost always because the numbers belong to another
    one (paroxetine Zhang_2025 is olanzapine's popPK, azithromycin's donor Alshehri_2023 is
    ivermectin's, methanol Zhao_2019 is gardneramine's), otherwise because the paper reports
    none. Either way nothing in it can stand for this substance: no secondary model, no
    gap-fill donor. Checked 2026-12-02 over 1,434 secondary models: 262 of the 388 shown as
    Simulated came from such papers."""
    v = poppk_verdict(pdir, stem)
    if v.get("relevance") == "irrelevant":
        return "PK relevance pre-screen: " + (str(v.get("reason") or "irrelevant")[:160])
    return None


def measures_metabolite(record: dict, drug: str) -> bool:
    """True when the record's analyte is not the dosed drug — i.e. a metabolite was measured.

    Compared against the drug's own names/synonyms, so 'oxypurinol' for allopurinol is a
    metabolite while 'allopurinol' (or a salt spelling of it) is not.
    """
    analyte = str(record.get("measured_compound") or "").strip().lower()
    if not analyte:
        return False
    names = {str(n).strip().lower() for n in _drug_names(drug) if str(n).strip()}
    if analyte in names:
        return False

    # An explicit metabolite marker settles it even when the parent's name is present:
    # 'clopidogrel active metabolite' is not clopidogrel.
    if re.search(r"\bmetabolites?\b", analyte):
        return True

    # Otherwise the drug's own name appearing in the analyte string means the drug WAS
    # measured, and a parent value is a legitimate stand-in. This matters because the field
    # often lists several analytes ('5-fluorouracil, oxaliplatin, irinotecan') or a
    # stereochemical form ('R-salbutamol, S-salbutamol') — treating those as a foreign
    # analyte would strip gap-fill from records that measured the drug itself.
    return not any(n in analyte for n in names if len(n) > 3)


def _label_analyte_mismatch(label: str, names: set[str]) -> str | None:
    """The analyte a review label explicitly attributes its value to, when that analyte is
    NOT this drug — else None.

    The donor's own `compound` field cannot be trusted for this: the review extractor stamps
    the DRUG name onto every record it reads, so Koh_2025's 'CL/F of ASA' and 'central volume
    of distribution for ASA (V3/F)' are both recorded as compound='clopidogrel'. Those two
    values were then gap-filled into clopidogrel records — an acetylsalicylic-acid volume
    presented as clopidogrel's. The label is the only place the real analyte survives.
    """
    for m in _ANALYTE_QUAL.finditer(str(label or "")):
        tok = m.group(1).strip().lower()
        if tok in _QUAL_STOP or len(tok) < 3:
            continue
        if any(tok in n or n in tok for n in names):
            continue                                  # names this drug (or a synonym)
        return tok
    return None


def _review_pool(records: list[dict]) -> dict:
    """{parameter_id: record} — first numeric, non-covariate, DIMENSION-VALID value per Q-code.
    The dimension filter rejects mis-links (a 'clearance' with a mg unit, a volume in %)."""
    pool = {}
    for r in records:
        pid = r.get("parameter_id")
        v = _num(r.get("value"))
        if not pid or pid == NIL_ID or r.get("is_covariate_term") or v is None:
            continue
        if pid in _CLASS_OF_ID and not _dim_valid(pid, v, r.get("unit_verbatim", "")):
            continue                                 # unit doesn't match the parameter's class
        pool.setdefault(pid, r)
    return pool


def build_review_pk_model(drug: str, stem: str, records: list[dict], meta: dict, onto) -> dict | None:
    """Assemble a 1C/2C PK interpret-record from a review's reference values, deriving the
    central volume from clearance + terminal half-life when no volume is reported. Returns a
    model dict (same schema as scholarv2 interpret) or None when not buildable."""
    pool = _review_pool(records)
    compound = drug
    # deterministic, apparent-first preference (oral drugs dominate; a review's CL/F is the
    # more common headline value than a true CL from an IV sub-study).
    cl = next((pool[i] for i in ("Q27", "Q24", "Q22", "Q23") if i in pool), None)
    if not cl:
        return None                                  # no clearance → nothing to build
    # Every value here is attributed to `compound = drug` — the review extractor does not
    # tag analytes. So a review that reports a BIOMARKER's disposition ('V UA', 'CL I' of
    # uric acid under allopurinol, Aksenov_2018) would become the drug's PK_1C. The label is
    # the only evidence of whose number it is; if the clearance or volume label names an
    # endogenous analyte and not the drug, there is nothing here to build a drug model from.
    names = _drug_names(drug)
    vc_probe = next((pool[i] for i in ("Q76", "Q290", "Q63", "Q61") if i in pool), None)
    for rec in (cl, vc_probe):
        lab = str((rec or {}).get("label_verbatim") or "")
        if rec is not None and label_names_biomarker(lab, names):
            _log(f"[review_params] {stem}: refused — {lab!r} is a biomarker's disposition, "
                 f"not {drug}'s (pk.analyte)")
            return None
    cl_id = cl["parameter_id"]
    apparent = cl_id in _APPARENT_IDS
    params: list[dict] = []
    _, cl_si, _ = v2.canonicalize_unit(_num(cl["value"]), _norm_unit(cl.get("unit_verbatim", "")),
                                       "clearance")
    params.append(_mk_param_entry(cl_id, _num(cl["value"]), cl.get("unit_verbatim", ""),
                                  compound, cl.get("label_verbatim", ""), onto,
                                  origin_stem=stem))

    vc = next((pool[i] for i in ("Q76", "Q290", "Q63", "Q61") if i in pool), None)
    if vc:
        params.append(_mk_param_entry(vc["parameter_id"], _num(vc["value"]),
                                      vc.get("unit_verbatim", ""), compound,
                                      vc.get("label_verbatim", ""), onto, origin_stem=stem))
    else:
        # derive V (apparent V/F if the clearance was apparent) from CL + terminal t½ via SI
        th = next((pool[i] for i in _THALF_IDS if i in pool), None)
        _, th_si, _ = v2.canonicalize_unit(_num(th["value"]), _norm_unit(th.get("unit_verbatim", "")),
                                           "time") if th else ("", None, False)
        if not (cl_si and th_si):
            return None                              # cannot get a volume → not buildable
        v_si = cl_si * th_si / math.log(2)           # V = CL·t½/ln2  (m³)
        v_id = "Q76" if apparent else "Q61"
        params.append(_mk_param_entry(v_id, round(v_si * 1000, 4), "L", compound,
                                      f"V{'/F' if apparent else ''} (derived from CL·t½/ln2)",
                                      onto, origin_stem=stem, value_si_override=v_si))

    topology = "1C"
    for i in _VP_IDS:
        if i in pool:
            params.append(_mk_param_entry(i, _num(pool[i]["value"]), pool[i].get("unit_verbatim", ""),
                                          compound, pool[i].get("label_verbatim", ""), onto,
                                          origin_stem=stem))
            topology = "2C"
    for i in _Q_IDS:
        if i in pool:
            params.append(_mk_param_entry(i, _num(pool[i]["value"]), pool[i].get("unit_verbatim", ""),
                                          compound, pool[i].get("label_verbatim", ""), onto,
                                          origin_stem=stem))
            topology = "2C"
    for i in (_KA_IDS | _TLAG_IDS):
        if i in pool:
            params.append(_mk_param_entry(i, _num(pool[i]["value"]), pool[i].get("unit_verbatim", ""),
                                          compound, pool[i].get("label_verbatim", ""), onto,
                                          origin_stem=stem))

    return {
        "stem": stem, "measured_compound": compound, "population": "review reference",
        "study_population": {"label": "review reference", "age_class": None,
                             "n_subjects": None, "condition": None},
        "parameterization": "apparent" if apparent else "mechanistic",
        "parameters": params, "covariate_definitions": {}, "bioavailability": None,
        "iiv": [], "iov": [], "residual_error": [], "covariance": [],
        "metabolite": None, "links": [], "topology_template": topology,
        "invariants": (["F==1", "Fm==1", "no_molar_correction"] if apparent else []),
        "provenance": {"modality": modality(), "stem": stem, "source": "review-secondary"},
        # not a fitted model: a 1C/2C built from reported values (NCA, a review's summary, a
        # PD paper's PK). The reviewer holds it at needs_review whatever else passes
        # (reviewer_agent.param_derived); the volume says whether it was derived.
        "derivation": {"kind": "param_derived",
                       "source": str(meta.get("domain") or "review"),
                       "volume": "reported" if vc else "CL·t½/ln2"},
        "status": "extracted",
        "interpretation_flags": [
            f"built from REVIEW reference values ({stem}) — secondary source",
            "central volume derived from CL·t½/ln2" if not vc else "volume reported by review",
        ],
    }


def consolidate_review_models(drug: str, *, backend=DEFAULT_BACKEND, model=None,
                              ollama_url=ollama_host(),
                              force=False, only_stems: set[str] | None = None) -> dict:
    """Promote review reference values into first-class PK records and gap-fill primaries:
      1. build a PK model from each review's values (validate-gated — built ALWAYS when it
         passes) and write it into _interpretv2.yaml keyed by the review stem;
      2. gap-fill any parameter MISSING from a primary record with the review's value
         (primary always wins on conflict — only absent parameters are added).
    Then re-run validate() so review + gap-filled records get a status. Returns the review
    models built."""
    pdir = papers_dir(drug)
    review = {}
    rf = pdir / OUTPUT_FILE
    if rf.is_file():
        review = yaml.safe_load(rf.read_text(encoding="utf-8")) or {}
    if only_stems is not None:
        review = {stem: rec for stem, rec in review.items() if stem in only_stems}
    # Substance gate again, here: _review_params.yaml is a cache, and every entry written
    # before the intake gate existed (or by a run that skipped extraction) is still in it.
    # Filtering at this point removes an off-target paper from BOTH uses below — its own
    # review model and the gap-fill donor pool, which spans every secondary paper of the drug.
    _names = _drug_names(drug)
    _dropped = [s for s in review if paper_names_substance(pdir, s, _names) is False]
    for _stem in _dropped:
        _log(f"[review_params] {_stem}: not used — title/abstract never name {drug!r} "
             f"(no review model, no gap-fill donor)")
        review.pop(_stem)
    # ...and the relevance gate (off_target_reason): a paper that names the substance but
    # reports another one's kinetics passed the substance gate above
    for _stem in [s for s in review if off_target_reason(pdir, s)]:
        _log(f"[review_params] {_stem}: not used — {off_target_reason(pdir, _stem)} "
             f"(no review model, no gap-fill donor)")
        review.pop(_stem)
        _dropped.append(_stem)
    # Nothing left to consolidate is NOT a reason to return early when the gate removed
    # something: the cleanup below must still strip the review models and gap-fills those
    # papers left in _interpretv2.yaml on an earlier run, or they outlive the fix.
    if not review and not _dropped:
        return {}
    onto = v2._load_ontology()

    interp = {}
    ip = pdir / v2.INTERPRET_FILE
    if ip.is_file():
        interp = yaml.safe_load(ip.read_text(encoding="utf-8")) or {}

    # Idempotency: drop prior review-built models and gap-fills for the selected stems so a
    # single-paper run never rewrites unrelated papers. Full runs clean every stem.
    # The papers whose review models are stripped here are remembered for the final validate:
    # one that is not rebuilt below (the substance gate dropped it, or it lost its records)
    # would otherwise keep its verdict in _validatev2.yaml as an orphan — validate only prunes
    # orphans of papers it is told it touched, and the ledger and docs count that verdict as
    # a record. cadmium kept five 'extracted' drug-paper verdicts after their models went.
    stripped_review_papers = {
        s.split("::", 1)[0] for s, m in interp.items()
        if (m or {}).get("provenance", {}).get("source") == "review-secondary"
        and (only_stems is None or s in only_stems)}
    if only_stems is None:
        interp = {s: m for s, m in interp.items()
                  if (m or {}).get("provenance", {}).get("source") != "review-secondary"}
    else:
        interp = {s: m for s, m in interp.items()
                  if s not in only_stems
                  or (m or {}).get("provenance", {}).get("source") != "review-secondary"}
    for stem, m in interp.items():
        if only_stems is not None and stem not in only_stems:
            continue
        m["parameters"] = [p for p in (m.get("parameters") or [])
                           if p.get("link_method") != "review_gapfill"]
        m["interpretation_flags"] = [f for f in (m.get("interpretation_flags") or [])
                                     if "gap-fill" not in f]      # every gap-fill verdict, not only the fills

    # Clean baseline: validate the stripped primaries so 'primary wins' compares each primary
    # against its TRUE pre-review status (not one polluted by a prior consolidation run).
    v2.validate(drug, interp, force=True)
    before = _status_map(pdir)

    # 1. build a PK model from each review's values (validate gates whether it survives).
    built = {}
    for stem, r in review.items():
        if not r.get("records"):
            continue
        # A paper that already has a PRIMARY popPK record — bare or split into
        # {stem}::base/final — is never also given a review model under its bare stem. The
        # secondary intake takes any pd_descriptive paper, so Nikolaidis_2026 (a popPK paper
        # with no fitted PD) built a bare 'Nikolaidis_2026' review model beside its own
        # ::base/::final, and the scorer aligned the truth to the review's bootstrap medians.
        # `force` re-builds review models for review-only stems; it does not override this.
        own = [k for k in interp if k == stem or k.startswith(f"{stem}::")]
        primary = [k for k in own if (interp[k] or {}).get("provenance", {}).get("source")
                   != "review-secondary"]
        if primary:
            continue
        if own and not force:
            continue
        # The popPK screen may already have said what this paper is: a biomarker-turnover
        # model, or "not drug PK" with the biomarker named in the reason. A reference-value
        # record built from it would be the biomarker's numbers under the drug's name.
        why = biomarker_paper_reason(poppk_verdict(pdir, stem))
        if why:
            _log(f"[review_params] {stem}: no review model — {why}")
            continue
        m = build_review_pk_model(drug, stem, r["records"], r, onto)
        if m and m["parameters"]:
            interp[stem] = m
            built[stem] = m
            _log(f"[review_params] {stem}: built {m['topology_template']} "
                 f"{m['parameterization']} model from review ({len(m['parameters'])} params)")

    # 2. gap-fill primary records — family-aware, parameterization-matched, dimension-valid, and
    #    ONLY the parameter the model's parameterization expects (apparent → apparent code).
    # {pid: (origin_stem, record)} — the pool spans every secondary paper of the drug, so the
    # stem travels with the value and ends up in the gap-filled parameter's provenance.
    review_pool = {}
    for origin_stem, r in review.items():
        for pid, rec in _review_pool(r.get("records", [])).items():
            review_pool.setdefault(pid, (origin_stem, rec))
    filled_stems = {}
    for stem, m in interp.items():
        if only_stems is not None and stem not in only_stems:
            continue
        if m.get("provenance", {}).get("source") == "review-secondary":
            continue
        present_fams = {_FAMILY.get(p.get("parameter_id")) for p in m.get("parameters", [])}
        if measures_metabolite(m, drug):
            # A metabolite record describes the METABOLITE's kinetics, and every value in the
            # review pool is the PARENT's (the review extractor attributes to the drug name).
            # Nothing in the pool can stand in for a family missing here: the first version
            # refused only CL/V, and only when the record reported no CLm/Vm, so allopurinol
            # Wen_2023 (CLm/F, Vm/F, Kfm for oxypurinol) still received Day_2007's allopurinol
            # CL/F and V/F and Ekobena_2025's ka and tlag — a model whose card says oxypurinol
            # running the parent's curve. Gap-fill nothing: unbuilt is a truthful outcome, a
            # mislabelled curve is not.
            m.setdefault("interpretation_flags", []).append(
                f"review gap-fill skipped: this record measures {m.get('measured_compound')!r}, "
                f"not {drug} — the review values are the parent's")
            continue
        # OWN-VALUE GATE. Gap-fill completes a paper's model; it cannot BE the model. A record
        # whose extraction produced no value of its own is not a model that is missing a
        # parameter — it is a model that was never read, and filling it from other papers
        # produces a record presented as this paper's while containing none of its numbers.
        # allopurinol Chu_2022 is the case that surfaced it: its own CL lost its value to a
        # unit-parse failure, and the page then showed V from Aksenov_2018 and ka/tlag from
        # Ekobena_2025 — three papers' numbers under Chu_2022's name. 88 records KB-wide.
        #
        # Values harvested from THIS paper's own prose are not borrowing (6 records): the
        # review extractor read the same paper a different way, so they still describe it.
        # An own value is a NUMBER this paper reported. A covariate map (Q900) is a
        # relationship, not an estimate — counting it is how Chu_2022 escaped the first
        # version of this gate.
        def _own(p):
            return (_num(p.get("value")) is not None
                    and p.get("parameter_id") != "Q900"
                    and (p.get("link_method") != "review_gapfill"
                         or p.get("origin_stem") in (None, stem)))
        if not any(_own(p) for p in m.get("parameters", [])):
            m.setdefault("interpretation_flags", []).append(
                "review gap-fill skipped: this record carries no value of its own, and a model "
                "assembled entirely from other papers is not this paper's model")
            continue

        apparent = str(m.get("parameterization", "")).startswith("apparent")
        # Topology gate: never gap-fill a peripheral family the primary's compartment count does
        # not admit — a 1-compartment paper must not receive V2/Q (2C) or V3/Q3 (3C) from a
        # review model (the Keij_2023 1C amoxicillin bug: V2/Q injected from a 2C review).
        topo = str(m.get("topology_template", "")).upper()
        ncomp = 3 if "3" in topo else 2 if "2" in topo else 1
        _peripheral_needs = {"V2": 2, "Q": 2, "V3": 3, "Q3": 3}
        # Parameterization gate: a RATE-CONSTANT-parameterized model expresses elimination via ke
        # (Q47) and distribution via k12/k21 (Q301-Q304) — its CL/Q are those rate constants, so a
        # clearance-family gap-fill (CL, Q) from a clearance-parameterized review is redundant/
        # mismatched (Baklouti amoxicillin: CL/F 97.5 injected into a ke-based model). And a plain
        # first-order absorption (ka present, no lag) must not acquire an imported absorption lag.
        pres_ids = {p.get("parameter_id") for p in m.get("parameters", [])}
        _param_skip = set()
        if "Q47" in pres_ids or (pres_ids & {"Q301", "Q302", "Q303", "Q304", "Q346"}):
            _param_skip |= {"CL", "Q"}               # rate-constant model → CL/Q are ke/k-transfer
        if (pres_ids & {"Q49", "Q305"}) and "Q83" not in pres_ids:
            _param_skip.add("TLAG")                  # ka-only absorption (ka or Kfm) → no imported lag
        added = []
        for fam in ("CL", "V", "V2", "Q", "KA", "TLAG"):
            if fam in present_fams:
                continue                             # family already present → primary wins
            if fam in _param_skip:                   # parameterization/structure forbids this family
                m.setdefault("interpretation_flags", []).append(
                    f"skipped review gap-fill of {fam}: primary's parameterization "
                    f"(rate-constant / ka-only) does not use it")
                continue
            need = _peripheral_needs.get(fam)
            if need and ncomp < need:                # topology forbids this peripheral family
                m.setdefault("interpretation_flags", []).append(
                    f"skipped review gap-fill of {fam}: primary is {topo or '1C'} "
                    f"(peripheral family needs ≥{need}C)")
                continue
            code = (_APPARENT_FAMILY_CODE.get(fam) if apparent else _TRUE_FAMILY_CODE.get(fam)) or \
                   ({"KA": "Q49", "TLAG": "Q83"}.get(fam))
            hit = review_pool.get(code)
            if not hit:
                continue
            origin_stem, rec = hit
            # Analyte gate: a review label that attributes its value to a DIFFERENT compound
            # must never be gap-filled into this drug's record. Checked on the label, not the
            # record's `compound` field, which the review extractor fills with the drug name
            # regardless of what the label says.
            other = _label_analyte_mismatch(rec.get("label_verbatim", ""), _drug_names(drug))
            if other:
                m.setdefault("interpretation_flags", []).append(
                    f"skipped review gap-fill of {fam} from {origin_stem}: its label names "
                    f"a different analyte ({other!r}) — {rec.get('label_verbatim')!r}")
                continue
            e = _mk_param_entry(code, _num(rec["value"]), rec.get("unit_verbatim", ""),
                                m.get("measured_compound", drug), rec.get("label_verbatim", ""),
                                onto, origin_stem=origin_stem)
            if not e.get("dimension_ok"):
                continue
            e["link_method"] = "review_gapfill"
            e["origin_stem"] = origin_stem
            m.setdefault("parameters", []).append(e)
            m.setdefault("interpretation_flags", []).append(
                f"gap-filled {code} ({e['parameter_name']}) from {origin_stem}'s review values "
                f"(primary lacked it)")
            added.append(code)
        if added:
            filled_stems[stem] = added

    pdir.mkdir(parents=True, exist_ok=True)
    ip.write_text(yaml.safe_dump(interp, allow_unicode=True, sort_keys=True,
                                 default_flow_style=False), encoding="utf-8")
    # 3. validate; then REVERT gap-fills on any primary that degraded from 'extracted' — primary
    #    must never be worsened by review data ("primary wins").
    validated = v2.validate(drug, interp, force=True, touched_papers=stripped_review_papers)
    reverted = 0
    for stem, codes in filled_stems.items():
        new_status = (validated.get(stem, {}).get("scholar_validation", {}) or {}).get("provisional_status")
        if before.get(stem) == "extracted" and new_status != "extracted":
            m = interp[stem]
            m["parameters"] = [p for p in m["parameters"] if p.get("link_method") != "review_gapfill"]
            m["interpretation_flags"] = [f for f in m.get("interpretation_flags", [])
                                         if "gap-filled" not in f]
            reverted += 1
    if reverted:
        ip.write_text(yaml.safe_dump(interp, allow_unicode=True, sort_keys=True,
                                     default_flow_style=False), encoding="utf-8")
        v2.validate(drug, interp, force=True)        # re-validate the reverted primaries
    applied = sum(len(c) for c in filled_stems.values())
    _log(f"[review_params] {drug}: {len(built)} review model(s) built, {applied} gap-fill(s) "
         f"applied, {reverted} primary record(s) reverted (would have degraded — primary wins)")
    return built


# ── cross-check of the review tier ────────────────────────────────────────────────
# A review-built record never reached the two-model cross-check. The ordering is why: the
# scholarv2 pipeline runs screen → … → interpret → second_cross_check and only THEN does
# scholar_agent consolidate the review tier into _interpretv2.yaml, so these records appear
# after the check has already written its cache. Amoxicillin's Albanell-Fernández_2025 sat in
# the docs as "reviewed — candidate" with no second reading, in a group that was run with the
# cross-check on.
#
# The primary check cannot simply be pointed at them either: it re-runs screen/locate/
# transcribe on the paper, and a review screens as is_poppk=no, so the secondary would report
# "no model" and every review record would be flagged for a disagreement that is really the
# wrong reader. The second reading has to be the SAME reader that produced the record — the
# review extractor — run with the other model, which is what this does. Verdicts land in the
# same _xcheckv2.yaml under the same schema, so the reviewer, the docs and combine_readers()
# consume them unchanged; cross_check.tier says which reader produced them.
def _si_value(pid: str, rec: dict):
    """A reference value in SI when its class is known, so two readers can be compared across
    units (one says 21 L/h, the other 350 mL/min)."""
    val = _num(rec.get("value"))
    if val is None:
        return None
    cls = _CLASS_OF_ID.get(pid)
    if not cls:
        return None
    try:
        _, si, _ = v2.canonicalize_unit(val, _norm_unit(rec.get("unit_verbatim", "")), cls)
        return si
    except Exception:
        return None


def _values_agree(pid: str, pr: dict, sr: dict, tol: float) -> str:
    psi, ssi = _si_value(pid, pr), _si_value(pid, sr)
    if psi is not None and ssi is not None:
        if psi == ssi:
            return "exact"
        denom = max(abs(psi), abs(ssi)) or 1.0
        return "within_tolerance" if abs(psi - ssi) / denom <= tol else "mismatch"
    # No SI for this code: compare the printed numbers, and only when the units match — two
    # numbers in units nothing could convert are not evidence of agreement.
    pv, sv = _num(pr.get("value")), _num(sr.get("value"))
    if pv is None or sv is None:
        return "only_one_extracted"
    if not _units_compatible(pr.get("unit_verbatim", ""), sr.get("unit_verbatim", "")):
        return "mismatch"
    return v2._numeric_agreement(pv, sv, tol)


_BLANK_UNITS = {"", "-", "–", "—", "−", "n/a", "na", "none", "null", "nil", "unknown",
                "unitless", "dimensionless", "1"}


def unit_is_blank(u) -> bool:
    """A printed 'unit' that says there is none: '', '–', 'n/a', 'unitless'."""
    return str(u or "").strip().lower() in _BLANK_UNITS


def _units_compatible(a, b) -> bool:
    """Two readers' units agree when they are the same unit after normalisation, or when one
    of them printed none. A variance or an error term reads '–' in one table and '' in the
    next: equal values with a blank unit on one side were 'mismatch' (metformin Zheng_2024,
    Q315 0.312 vs 0.312, release item 5c)."""
    if unit_is_blank(a) or unit_is_blank(b):
        return True
    na, nb = _norm(_norm_unit(a)), _norm(_norm_unit(b))
    if na == nb:
        return True
    try:
        return _norm(_norm_unit(v2._prenormalize_unit(a))) == _norm(_norm_unit(v2._prenormalize_unit(b)))
    except Exception:
        return False


def _pool_of_record(rec: dict) -> dict:
    """The primary reader's values when _review_params.yaml no longer holds them (an older
    run): the interpret record's own parameters, in the same {Q-code: {value, unit}} shape."""
    pool = {}
    for p in (rec or {}).get("parameters") or []:
        pid = p.get("parameter_id")
        if pid and pid != NIL_ID and _num(p.get("value")) is not None:
            pool.setdefault(pid, {"value": p.get("value"),
                                  "unit_verbatim": p.get("unit_verbatim") or p.get("unit_canonical") or "",
                                  "label_verbatim": p.get("name") or ""})
    return pool


def compare_review(primary_pool: dict, secondary_pool: dict, *, tol: float = 0.02,
                   extra_fields: list | None = None,
                   evidence: tuple | None = None) -> dict:
    """Reconcile two readings of ONE review, per ontology code.

    The first version of this compared the two REBUILT MODELS, and build_review_pk_model needs
    a clearance plus a volume or a terminal half-life: a second reader that read the same prose
    slightly differently failed that gate, and the verdict described the builder rather than
    the numbers. All four verdicts of the first production run were that flag. What the tier
    actually produces is ontology-linked reference values, so that is what is compared; the
    rebuilt model contributes only the structural fields, and only when both readers built one."""
    fields: list[dict] = []

    def _f(path, pv, sv, agree, structural=False, note=""):
        return {"path": path, "primary": pv, "secondary": sv, "agreement": agree,
                "_structural": structural, "note": note}

    if not secondary_pool:
        # No second reading of this review at all. Listing the primary's values as fields the
        # secondary 'missed' would report an agreement rate for a comparison that never
        # happened; silence is recorded as silence.
        #
        # S33 — and silence has two causes. If the two readings were shown materially
        # different amounts of the paper, the second reader's emptiness says nothing about the
        # values: it says it was not shown them. That is 'evidence_mismatch', not a verdict
        # about the extraction, and it reads differently to anyone triaging the record.
        effect, note = "secondary_empty", ""
        summary = {"n_compared": 0, "n_agree": 0, "n_mismatch": 0, "agreement_rate": 0.0,
                   "secondary_empty": True}
        if evidence:
            p_chars, s_chars = (int(evidence[0] or 0), int(evidence[1] or 0))
            summary["evidence_chars"] = {"primary": p_chars, "secondary": s_chars}
            if p_chars and s_chars and max(p_chars, s_chars) > 2 * min(p_chars, s_chars):
                effect = "evidence_mismatch"
                note = (f"the two readings were not shown the same paper "
                        f"({p_chars} vs {s_chars} characters) — nothing about the values "
                        f"follows from this")
        out = {"cross_check": {"fields": [], "status_effect": effect, "routes": [],
                               "summary": summary}}
        if note:
            out["cross_check"]["note"] = note
        return out

    for pid in sorted(set(primary_pool) | set(secondary_pool)):
        pr, sr = primary_pool.get(pid), secondary_pool.get(pid)
        if pr is None or sr is None:
            # One reader found a value the other did not. Not a contradiction about a number,
            # so it flags rather than blocks.
            fields.append(_f(f"values[{pid}]", pr and pr.get("value"), sr and sr.get("value"),
                             "only_one_extracted", structural=False,
                             note=(pr or sr or {}).get("label_verbatim", "")))
            continue
        fields.append(_f(f"values[{pid}]", pr.get("value"), sr.get("value"),
                         _values_agree(pid, pr, sr, tol), structural=True,
                         note=f"{pr.get('unit_verbatim', '')} vs {sr.get('unit_verbatim', '')}"))
    fields.extend(extra_fields or [])

    compared = [f for f in fields if f["agreement"] != "skipped"]
    n_agree = sum(1 for f in compared if f["agreement"] in ("exact", "within_tolerance"))
    conflict = ("mismatch", "only_one_extracted")
    routes = [f["path"] for f in compared if f["agreement"] in conflict]
    if not secondary_pool:
        effect = "secondary_empty"       # silence is not disagreement (cf. compare_pgx)
        routes = []
    elif any(f["agreement"] == "mismatch" and f["_structural"] for f in compared):
        effect = "block"
    elif any(f["agreement"] in conflict for f in compared):
        effect = "flag"
    else:
        effect = "elevate"
    for f in fields:
        f.pop("_structural", None)
    return {"cross_check": {"fields": fields, "status_effect": effect, "routes": routes,
                            "summary": {"n_compared": len(compared), "n_agree": n_agree,
                                        "n_mismatch": sum(1 for f in compared
                                                          if f["agreement"] == "mismatch"),
                                        "agreement_rate": round(n_agree / max(1, len(compared)), 3),
                                        "secondary_empty": not secondary_pool}}}


def second_cross_check_review(drug: str, primary_interpreted: dict, *,
                              primary_model: str = v2.DEFAULT_PRIMARY_MODEL,
                              secondary_model: str | None = None,
                              backend: str = DEFAULT_BACKEND,
                              ollama_url=ollama_host(),
                              grobid_url=GROBID_DEFAULT_URL,
                              tolerance: float = 0.01,
                              secondary_records: dict | None = None, **_) -> dict:
    """Re-read each review-secondary record with *secondary_model* and reconcile.

    *primary_interpreted* is the whole interpret map; only its review-secondary records are
    touched. *secondary_records* ({stem: [record]}) may be injected to skip the live LLM run.
    Returns {stem: cross_check} for the records checked."""
    stems = [k for k, rec in (primary_interpreted or {}).items()
             if ((rec or {}).get("provenance") or {}).get("source") == "review-secondary"]
    if not stems:
        return {}
    secondary_model = secondary_model or v2.secondary_for(primary_model, backend=backend)
    drug_dir = paths.find_drug_dir(slugify(drug))
    pdir = papers_dir(drug)
    onto = v2._load_ontology()

    screen_cache = {}
    sp = pdir / v2.SCREEN_FILE
    if sp.is_file():
        try:
            screen_cache = yaml.safe_load(sp.read_text(encoding="utf-8")) or {}
        except yaml.YAMLError:
            screen_cache = {}

    cache_path = pdir / "_xcheckv2.yaml"
    results: dict = {}
    if cache_path.is_file():
        try:
            results = yaml.safe_load(cache_path.read_text(encoding="utf-8")) or {}
        except yaml.YAMLError:
            results = {}

    def _mk():
        return make_backend(backend, secondary_model, ollama_url)

    prim_records: dict = {}
    prim_evidence: dict = {}
    rf = pdir / OUTPUT_FILE
    if rf.is_file():
        try:
            _harvest = yaml.safe_load(rf.read_text(encoding="utf-8")) or {}
            prim_records = {k: (v or {}).get("records") or [] for k, v in _harvest.items()}
            prim_evidence = {k: (v or {}).get("evidence_chars") or 0 for k, v in _harvest.items()}
        except yaml.YAMLError:
            prim_records, prim_evidence = {}, {}

    checked: dict = {}
    for key in stems:
        stem = key.split("::", 1)[0]
        prim_model = primary_interpreted[key]
        meta = {}
        mp = pdir / f"{stem}_metadata.yaml"
        if mp.is_file():
            try:
                meta = yaml.safe_load(mp.read_text(encoding="utf-8")) or {}
            except yaml.YAMLError:
                meta = {}
        try:
            if secondary_records is not None:
                recs = secondary_records.get(stem) or []
            else:
                root = v2._load_tei_root(drug_dir, stem)
                primary_analyte = (screen_cache.get(stem, {}) or {}).get("primary_analyte") or drug
                recs = extract_review(drug, stem, root, primary_analyte, _mk)
            sec_model = build_review_pk_model(drug, stem, recs, meta, onto) if recs else None
        except Exception as e:                       # a failed second reading is not a verdict
            _log(f"[review xcheck] {key}: secondary reading FAILED ({type(e).__name__}: {e})")
            continue

        # The comparison is between the two readers' ONTOLOGY-LINKED VALUES. The primary's
        # are the ones this record was built from (_review_params.yaml), falling back to the
        # record's own parameters when an older run no longer has the harvest.
        # Like for like. Normally both sides are RAW harvests (_review_params.yaml holds the
        # primary's). When it does not — an older run — the primary's values can only come
        # from its built model, whose parameters are not the harvest: the builder derives a
        # volume from CL·t½ and drops the half-life, so a raw secondary would show a missing
        # Q76 and an extra Q57 that no reader disagreed about. Compare the secondary's model
        # in that case, and only fall back to its harvest when it built none.
        prim_harvest = prim_records.get(stem) or []
        if prim_harvest:
            prim_pool, sec_pool = _review_pool(prim_harvest), _review_pool(recs)
        else:
            prim_pool = _pool_of_record(prim_model)
            sec_pool = _pool_of_record(sec_model) if sec_model else _review_pool(recs)
        extra: list = []
        if sec_model is not None:
            # Both readers built a model: their structure is worth comparing too, and a
            # difference in it is structural.
            for f in ("topology_template", "parameterization"):
                pv, sv = prim_model.get(f), sec_model.get(f)
                extra.append({"path": f"model.{f}", "primary": pv, "secondary": sv,
                              "agreement": "exact" if _norm(str(pv or "")) == _norm(str(sv or ""))
                                           else "mismatch", "_structural": True, "note": ""})
        sec_chars = evidence_chars(stem)
        prim_chars = int((prim_evidence.get(stem) or 0))
        out = compare_review(prim_pool, sec_pool, tol=tolerance, extra_fields=extra,
                             evidence=(prim_chars, sec_chars))
        if sec_pool and sec_model is None:
            out["cross_check"]["note"] = ("secondary read reference values but no model could "
                                          "be built from them — values compared, structure not")
        cc = out["cross_check"]
        cc["models"] = {"primary": primary_model, "secondary": secondary_model}
        cc["tier"] = "review-secondary"
        prior = v2._readers_of((results.get(key) or {}).get("cross_check") or {})
        cc["readers"] = v2._merge_readers(prior, cc, secondary_model)
        results[key] = out
        checked[key] = out
        _log(f"[review xcheck] {key}: {cc['status_effect']} "
             f"(agreement={cc['summary']['agreement_rate']}, "
             f"{cc['summary']['n_mismatch']} mismatch)")

    if checked:
        pdir.mkdir(parents=True, exist_ok=True)
        cache_path.write_text(yaml.safe_dump(results, allow_unicode=True, sort_keys=False,
                                             default_flow_style=False), encoding="utf-8")
    return checked


# ── PD review tier ────────────────────────────────────────────────────────────────
# The secondary pool holds plenty of PD material (G11/G12/G13 values restated by review and
# descriptive papers), but until now nothing consumed it: scholarpd only ever read table cells,
# so a PD record whose numbers live in prose stayed empty.
#
# PD gap-fill is NOT the PK one with different codes. A clearance is a property of the DRUG, so
# a review's CL can complete any model of that drug; a potency is a property of the DRUG *and*
# THE RESPONSE — an EC50 for glucose lowering says nothing about an EC50 for autophagy. Two
# gates keep that from being violated:
#   SAME STEM   a record is only ever filled from values harvested from its OWN paper, never
#               from another paper's review of the drug.
#   ONE RESPONSE the paper must model exactly one response. When a paper reports several
#               (Evans_1991 splits into COX_inhibition / TXA2 / unknown), a bare 'EC50' in its
#               prose cannot be assigned to one of them, so nothing is filled.
_PD_CATS = {"G11", "G12", "G13"}

_PD_FAMILY = {
    "Q321": "POTENCY", "Q322": "POTENCY",       # EC50 / IC50
    "Q320": "MAX", "Q323": "MAX",               # Emax / Imax
    "Q324": "BASELINE", "Q336": "BASELINE",     # E0 / R0
    "Q325": "HILL", "Q326": "KE0",
    "Q327": "KIN", "Q328": "KOUT", "Q335": "SLOPE",
}
# Families that only make sense inside particular structural models. A Hill coefficient in a
# plain Emax model would mean it is not a plain Emax model; kin/kout belong to turnover; a
# concentration-effect slope belongs to the linear families; ke0 to an effect compartment.
_PD_FAMILY_MODELS = {
    "HILL": {"sigmoid_emax"},
    "KE0": {"effect_compartment"},
    "SLOPE": {"linear", "log_linear"},
    "KIN": {"indirect_response_i", "indirect_response_ii", "indirect_response_iii",
            "indirect_response_iv"},
    "KOUT": {"indirect_response_i", "indirect_response_ii", "indirect_response_iii",
             "indirect_response_iv"},
}
# Which polarity each code implies, to flag (never silently rewrite) a mismatch with the
# record's own effect_direction.
_PD_CODE_POLARITY = {"Q321": "stimulation", "Q320": "stimulation",
                     "Q322": "inhibition", "Q323": "inhibition"}


def _pd_secondary_pool(entry: dict) -> dict:
    """{parameter_id: record} of PD-class reference values from ONE paper's secondary entry.
    First numeric, non-covariate, non-NIL value per code wins."""
    pool = {}
    for r in (entry or {}).get("records") or []:
        pid = r.get("parameter_id")
        if (not pid or pid == NIL_ID or r.get("category_id") not in _PD_CATS
                or r.get("is_covariate_term") or _num(r.get("value")) is None):
            continue
        pool.setdefault(pid, r)
    return pool


def _mk_pd_param_entry(pid: str, rec: dict, stem: str, onto) -> dict:
    """A parameter entry in scholarpd's OWN schema, built from a secondary reference value.

    interpret_pd writes {label_verbatim, parameter_id, …, unit_verbatim, unit_system, fixed,
    source} and no value_si — PD parameters are not SI-normalised, so the PK entry shape would
    add half-populated keys (value_si=None, aggregation_key, iiv) that no PD consumer reads.
    The PK builder still runs, but only to validate the unit against the code's dimension;
    `dimension_ok` rides along for the caller's gate and is dropped from the stored entry."""
    from pharmacolib.pk import scholarpd as spd

    probe = _mk_param_entry(pid, _num(rec.get("value")), rec.get("unit_verbatim", ""),
                            stem, rec.get("label_verbatim", ""), onto)
    return {
        "label_verbatim": rec.get("label_verbatim", ""),
        "parameter_id": pid,
        "parameter_name": probe.get("parameter_name", ""),
        "category_id": probe.get("category_id", ""),
        "link_method": "review_gapfill",
        "value": (str(rec.get("value")) if rec.get("value") is not None else None),
        "value_expression": rec.get("value_expression"),
        "unit_verbatim": rec.get("unit_verbatim", ""),
        "rse_percent": None,
        "fixed": False,
        "unit_system": spd._unit_system_for(pid),
        "source": f"{stem}:review",
        "dimension_ok": probe.get("dimension_ok", False),
    }


def consolidate_review_pd(drug: str, *, force: bool = False,
                          only_stems: set[str] | None = None) -> dict:
    """Gap-fill PD records from the same paper's secondary reference values.

    Mirrors the popPK tier's contract: only parameters the record LACKS are added, each marked
    link_method='review_gapfill'; validate runs before and after, and any record that degrades
    from 'extracted' has its fills reverted — the primary extraction always wins.

    Returns {record_key: [codes added]}.
    """
    from pharmacolib.pk import scholarpd as spd

    pdir = papers_dir(drug)
    review = yaml.safe_load((pdir / OUTPUT_FILE).read_text(encoding="utf-8")) \
        if (pdir / OUTPUT_FILE).is_file() else {}
    ip = pdir / spd.INTERPRET_FILE
    if not review or not ip.is_file():
        return {}
    interp = yaml.safe_load(ip.read_text(encoding="utf-8")) or {}
    if not interp:
        return {}
    onto = v2._load_ontology()

    # Idempotency: strip previous fills so a re-run never stacks them.
    for key, m in interp.items():
        if only_stems is not None and key.split("::")[0] not in only_stems:
            continue
        m["parameters"] = [p for p in (m.get("parameters") or [])
                           if p.get("link_method") != "review_gapfill"]
        m["interpretation_flags"] = [f for f in (m.get("interpretation_flags") or [])
                                     if "gap-filled" not in f and "skipped review gap-fill" not in f]
    spd.validate_pd(drug, interp, force=True)
    before = _pd_status_map(pdir)

    responses_per_stem = {}
    for key in interp:
        stem = key.split("::")[0]
        responses_per_stem[stem] = responses_per_stem.get(stem, 0) + 1

    filled = {}
    for key, m in interp.items():
        stem = key.split("::")[0]
        if only_stems is not None and stem not in only_stems:
            continue
        pool = _pd_secondary_pool(review.get(stem) or {})
        if not pool:
            continue
        if responses_per_stem.get(stem, 0) != 1:
            m.setdefault("interpretation_flags", []).append(
                "skipped review gap-fill: the paper models several responses, so a bare "
                "reference value cannot be assigned to one of them")
            continue
        present_fams = {_PD_FAMILY.get(p.get("parameter_id"))
                        for p in (m.get("parameters") or [])}
        family = str(m.get("model_family") or "").lower()
        direction = str(m.get("effect_direction") or "").lower()
        added = []
        for pid, rec in sorted(pool.items()):
            fam = _PD_FAMILY.get(pid)
            if not fam or fam in present_fams:
                continue                              # unmapped code, or the family is present
            allowed = _PD_FAMILY_MODELS.get(fam)
            if allowed is not None and family not in allowed:
                m.setdefault("interpretation_flags", []).append(
                    f"skipped review gap-fill of {pid}: {fam} belongs to "
                    f"{'/'.join(sorted(allowed))}, this record is {family or 'unknown'}")
                continue
            e = _mk_pd_param_entry(pid, rec, stem, onto)
            if not e.pop("dimension_ok"):
                m.setdefault("interpretation_flags", []).append(
                    f"skipped review gap-fill of {pid}: unit {rec.get('unit_verbatim')!r} does "
                    f"not match the parameter's dimension")
                continue
            m.setdefault("parameters", []).append(e)
            present_fams.add(fam)
            added.append(pid)
            flag = (f"gap-filled {pid} ({e['parameter_name']}) from this paper's review-tier "
                    f"values (primary lacked it)")
            pol = _PD_CODE_POLARITY.get(pid)
            if pol and direction in ("stimulation", "inhibition") and pol != direction:
                flag += (f" — NOTE the code implies {pol} while the record's effect_direction "
                         f"is {direction}; the paper's own wording was kept")
            m.setdefault("interpretation_flags", []).append(flag)
        if added:
            filled[key] = added

    ip.write_text(yaml.safe_dump(interp, allow_unicode=True, sort_keys=True,
                                 default_flow_style=False), encoding="utf-8")
    validated = spd.validate_pd(drug, interp, force=True)
    reverted = 0
    for key in list(filled):
        new = ((validated.get(key) or {}).get("pd_validation") or {}).get("provisional_status")
        if before.get(key) == "extracted" and new != "extracted":
            m = interp[key]
            m["parameters"] = [p for p in m["parameters"] if p.get("link_method") != "review_gapfill"]
            m["interpretation_flags"] = [f for f in m.get("interpretation_flags", [])
                                         if "gap-filled" not in f]
            del filled[key]
            reverted += 1
    if reverted:
        ip.write_text(yaml.safe_dump(interp, allow_unicode=True, sort_keys=True,
                                     default_flow_style=False), encoding="utf-8")
        spd.validate_pd(drug, interp, force=True)
    applied = sum(len(v) for v in filled.values())
    _log(f"[review_params] {drug}: PD gap-fill — {applied} value(s) into {len(filled)} record(s), "
         f"{reverted} reverted (would have degraded — primary wins)")
    return filled


def _pd_status_map(pdir: Path) -> dict:
    """{record_key: provisional_status} from the current _validatepd.yaml."""
    from pharmacolib.pk import scholarpd as spd
    vp = pdir / spd.VALIDATE_FILE
    if not vp.is_file():
        return {}
    try:
        d = yaml.safe_load(vp.read_text(encoding="utf-8")) or {}
    except yaml.YAMLError:
        return {}
    return {k: (r.get("pd_validation", {}) or {}).get("provisional_status") for k, r in d.items()}


def _status_map(pdir: Path) -> dict:
    """{stem: provisional_status} from the current _validatev2.yaml (pre-consolidation snapshot)."""
    vp = pdir / "_validatev2.yaml"
    if not vp.is_file():
        return {}
    try:
        d = yaml.safe_load(vp.read_text(encoding="utf-8")) or {}
    except yaml.YAMLError:
        return {}
    return {s: (r.get("scholar_validation", {}) or {}).get("provisional_status")
            for s, r in d.items()}


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("drug")
    ap.add_argument("--backend", default=DEFAULT_BACKEND,
                    choices=["ollama", "local", "openai", "einfracz", "anthropic", "claudecli"])
    ap.add_argument("--model", default=None)
    ap.add_argument("--ollama-url",
                    default=ollama_host())
    ap.add_argument("--grobid-url", default=GROBID_DEFAULT_URL)
    ap.add_argument("--force", action="store_true")
    ap.add_argument("--no-pd", action="store_true",
                    help="skip the PD gap-fill pass (_interpretpd.yaml is left untouched)")
    args = ap.parse_args()
    res = extract_review_params(args.drug, backend=args.backend, model=args.model,
                                ollama_url=args.ollama_url, grobid_url=args.grobid_url,
                                force=args.force)
    total = sum(r.get("record_count", 0) for r in res.values())
    print(f"Extracted: {len(res)} review(s), {total} reference value(s) → papers/{OUTPUT_FILE}")
    built = consolidate_review_models(args.drug, backend=args.backend, model=args.model,
                                      ollama_url=args.ollama_url, force=args.force)
    print(f"Consolidated: {len(built)} review model(s) built into _interpretv2.yaml "
          f"(validate-gated; primaries protected).")
    if not args.no_pd:
        filled = consolidate_review_pd(args.drug, force=args.force)
        print(f"PD gap-fill: {sum(len(v) for v in filled.values())} value(s) into "
              f"{len(filled)} PD record(s) in _interpretpd.yaml.")
    sys.exit(0 if res else 1)


if __name__ == "__main__":
    main()
