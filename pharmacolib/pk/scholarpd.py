#!/usr/bin/env python3
"""
pk/scholarpd.py — population-PHARMACODYNAMIC extraction, sibling to scholarv2.py.

scholarv2 extracts population PK (screen → locate → transcribe → interpret → validate →
second_cross_check). scholarpd extracts population PD from the SAME corpus with the SAME
skeleton and guardrails, but with four PD-specific complications the PK path does not have:

  1. a mandatory PK-driver dependency — interpret_pd() resolves the concentration that
     drives the effect out of scholarv2's _interpretv2.yaml (the driver may be a METABOLITE,
     not the dosed drug: allopurinol dosed → oxypurinol drives);
  2. an open-ended response variable (a biomarker, not a drug) — linked via a separate
     biomarker vocabulary, never forced into a parameter Q-code;
  3. an unstandardised model-family set (Emax / sigmoid / indirect-response / …);
  4. two coexisting unit systems — EC50 is in the DRIVER's concentration units, E0/baseline
     is in the RESPONSE's units; they must never be merged.

Hard DAG dependency: scholarv2 must have run for the drug first (interpret_pd needs
_interpretv2.yaml to resolve the driver).

Per-stage artifacts under {kb}/drugs/drug_{slug}/papers/ (skip-if-exists unless force):
  _pd_relevance.yaml, _screenpd.yaml, _locatepd.yaml, _transcribepd.yaml,
  _interpretpd.yaml, _validatepd.yaml, _crosscheckpd.yaml.
_interpretpd/_validatepd/_crosscheckpd are keyed by {stem}::{response_abbrev} — one paper
can model several biomarkers off one driver.

Usage:
  python -m pharmacolib.pk.scholarpd tolvaptan [--stages screen,locate] [--force]
  from pharmacolib.pk.scholarpd import scholarpd_agent_extract
  scholarpd_agent_extract("tolvaptan")
"""

from __future__ import annotations

from pharmacolib.llm_defaults import ollama_host

from pharmacolib.llm_defaults import DEFAULT_BACKEND
from pharmacolib.literature.fetch_pubmed import DEFAULT_MAX_RESULTS
import argparse
import csv
import json as _json
import os
import re
import sys
from datetime import datetime, timezone
from pathlib import Path

import yaml

from pharmacolib import paths
from pharmacolib.pk import scholarv2 as v2
from pharmacolib.pk import biomarker_turnover
from pharmacolib.pk import analyte
from pharmacolib.pk import screen_schema as _schema
from pharmacolib.pk.agent import (
    DEFAULT_MODELS, GROBID_DEFAULT_URL, make_backend, papers_dir, slugify,
)
from pharmacolib.pk.refine import group_papers, metadata_abstract, scored_before_pdf
from pharmacolib.config_loader import modality, prompt

# Reuse scholarv2 internals verbatim (import, don't fork).
_log = v2._log
_ts = v2._ts
_num = v2._num
_norm = v2._norm
_sfx = v2._sfx
_yn = v2._yn
_parse_pipe = v2._parse_pipe
NIL_ID = v2.NIL_ID

DEFAULT_PRIMARY_MODEL = v2.DEFAULT_PRIMARY_MODEL
DEFAULT_SECONDARY_MODEL = v2.DEFAULT_SECONDARY_MODEL

RELEVANCE_FILE = "_pd_relevance.yaml"
SCREEN_FILE = "_screenpd.yaml"
LOCATE_FILE = "_locatepd.yaml"
TRANSCRIBE_FILE = "_transcribepd.yaml"
INTERPRET_FILE = "_interpretpd.yaml"
VALIDATE_FILE = "_validatepd.yaml"
XCHECK_FILE = "_crosscheckpd.yaml"

# scholarv2's PK interpret output — the driver source. The whole PD DAG depends on it.
PK_INTERPRET_FILE = v2.INTERPRET_FILE                      # _interpretv2.yaml
PK_SCREEN_FILE = v2.SCREEN_FILE                            # _screenv2.yaml

BIOMARKER_CSV = paths.REPO_ROOT / "data" / "inputs" / "pk_ontology" / "pd_endpoints.csv"

# Concentration-valued PD parameters live in the DRIVER's units; everything else that carries
# a response magnitude (baseline, max effect on an additive scale) lives in the RESPONSE's.
_DRIVER_CONC_IDS = {"Q321", "Q322", "Q331"}       # EC50/C50, IC50, KD
_RESPONSE_VALUE_IDS = {"Q324", "Q336"}            # E0/baseline, R0
# item E1/#18: a dose-response paper (Emax vs administered DOSE, no PK model at all — e.g.
# Sambol_1991/betaxolol) reports a "D50" (dose at half-max), not an EC50. No dedicated D50
# ontology parameter id exists (adding one means touching the shared cross-PK/PD/PGx ontology
# file, out of scope here); instead the SAME Q321-family id stores the number, distinguished
# by unit_system=='driver_dose' (set below, driver.kind=='dose_only') instead of
# 'driver_concentration' — the engineer's PartialDoseEffect emission path (engineer_agent.py)
# reads this tag to know the stored value is D50 in dose units, not EC50 in concentration units.
_DOSE_UNIT_RE = re.compile(r"^\s*(?:mg|g|mcg|µg|ug|iu)\s*(?:/\s*(?:kg|m2|m\^2))?\s*$",
                           re.IGNORECASE)
# A driver reported in a CONCENTRATION unit (mg/L, ng/mL, µM, ...) with no PK record anywhere
# is a genuine concentration-response paper that never fitted a compartmental PK model — the
# effect was fit directly against a reported/measured (e.g. NCA-derived) Cp. See
# PartialConcEffect.mo / resolve_driver's 'conc_no_pk' kind below. Unlike the dose_only case,
# this reuses the existing driver_concentration Q321-family id/unit_system as-is (EC50 really
# is EC50 here — no ontology-slot repurposing needed).
_CONC_UNIT_RE = re.compile(
    r"^\s*(?:[nµumpk]?g\s*/\s*(?:m?l|dl)|[nµump]?mol\s*/\s*l|[nµump]m)\s*$", re.IGNORECASE)
# Rate-constant / dimensionless / capacity params belong to neither concentration axis.
_MODEL_FAMILIES = {
    "emax", "sigmoid_emax", "linear", "log_linear", "effect_compartment",
    "indirect_response_i", "indirect_response_ii", "indirect_response_iii",
    "indirect_response_iv", "transduction", "tolerance", "disease_progression",
    "tmdd", "tte", "categorical",
}
_MANUAL_FAMILIES = {"tte", "categorical"}

# Driver kinds that P11 accepts, split by what can be built from them.
#
# PK_DRIVEN: the driver's concentration comes from a fitted PK model (same paper, or one cited
# and present in the KB), so the PD model can be simulated as a time course and replicated.
#
# NO_PK_DRIVEN: the driver is KNOWN but has no PK model behind it — a concentration the paper
# reported and fitted effect against, or the administered dose. P11 asks whether the driver is
# RESOLVABLE, and these are: what is missing is the kinetics, not the driver. They were failing
# P11 and being rejected outright, which is why PD yield across the B02B groups was 146 records
# rejected against 4 extracted. They are buildable — engineer_agent._NO_PK_BUILDERS already maps
# them to ConcEffect/DoseEffect, and Pharmacolibrary carries SigmoidEmaxSweep and
# IndirectTurnoverSweep for the standalone exposure-response curve — so they are promoted, but
# on their own route so nothing mistakes them for a replicable time course.
_PK_DRIVEN = ("pk_record", "cited_pk")
_NO_PK_DRIVEN = ("conc_no_pk", "dose_only")
_FAMILY_TEMPLATE = {
    "emax": "PD_Emax", "sigmoid_emax": "PD_SigmoidEmax", "linear": "PD_Linear",
    "log_linear": "PD_LogLinear", "effect_compartment": "PD_EffectCompartment",
    "indirect_response_i": "PD_IDR_I", "indirect_response_ii": "PD_IDR_II",
    "indirect_response_iii": "PD_IDR_III", "indirect_response_iv": "PD_IDR_IV",
    "transduction": "PD_Transduction", "tolerance": "PD_Tolerance",
    "disease_progression": "PD_DiseaseProgression", "tmdd": "PD_TMDD",
    "tte": "PD_TimeToEvent", "categorical": "PD_Categorical",
}


# ── biomarker vocabulary (a different axis from parameters — never a Q-code) ─────
_BIOMARKER_CACHE: dict | None = None


def _load_biomarkers() -> dict:
    """Load PD endpoints into by_name/by_syn/id_row. Entries are keyed B*, carry a
    unit_template (dimension the response magnitude must match), and an optional LOINC."""
    global _BIOMARKER_CACHE
    if _BIOMARKER_CACHE is not None:
        return _BIOMARKER_CACHE
    by_name: dict[str, str] = {}
    by_syn: dict[str, str] = {}
    id_row: dict[str, dict] = {}
    if BIOMARKER_CSV.is_file():
        with open(BIOMARKER_CSV, encoding="utf-8-sig") as f:
            for r in csv.DictReader(f):
                bid = (r.get("biomarker_id") or "").strip()
                if not bid:
                    continue
                id_row[bid] = r
                by_name.setdefault(_norm(r.get("name")), bid)
                try:
                    syns = _json.loads(r.get("synonyms") or "[]")
                except _json.JSONDecodeError:
                    syns = []
                for s in syns:
                    by_syn.setdefault(_norm(s), bid)
    _BIOMARKER_CACHE = {"by_name": by_name, "by_syn": by_syn, "id_row": id_row}
    return _BIOMARKER_CACHE


# Measurement-CONTEXT qualifiers (matrix / setting / posture / timing / assay / stat) that do NOT
# change the biomarker's identity — stripped before matching so 'office SBP', 'sitting systolic
# blood pressure', 'plasma urate concentration', 'ex vivo platelet aggregation', '24-h ambulatory
# SBP', 'mean arterial pressure change' all reach the same biomarker. Biomarker-DEFINING words
# (fasting, glycated, free, total, HDL/LDL, unbound, systolic/diastolic, …) are deliberately NOT
# here — they distinguish B7 vs B8, B9 vs B40, B2 vs B3, so removing them would mis-link.
_BIO_QUALIFIER_RE = re.compile(
    r"\b(plasma|serum|blood|whole\s*blood|urinary|urine|salivary|csf|"
    r"office|home|clinic|ambulatory|resting|seated|sitting|standing|supine|"
    r"24\s*-?\s*h(?:our)?|daytime|night(?:time)?|trough|peak|nadir|"
    r"ex\s*vivo|in\s*vitro|in\s*vivo|absolute|relative|percent|percentage|"
    r"change\s+in|change\s+from\s+baseline|baseline|reduction\s+in|decrease\s+in|increase\s+in|"
    r"mean|median|average|maximum|minimum|estimated|observed|predicted|"
    r"concentration|level|levels|value|values|measurement|response|status|score\s+of)\b",
    re.IGNORECASE)


def _strip_bio_qualifiers(s: str) -> str:
    s = _BIO_QUALIFIER_RE.sub(" ", str(s or ""))
    s = re.sub(r"\([^)]*\)", " ", s)                       # drop unit/parenthetical
    return re.sub(r"\s+", " ", s).strip()


def _bio_unit_class(u: str) -> str:
    """Coarse dimension class of a response unit — for the unit-guarded fuzzy tier."""
    t = re.sub(r"\s+", "", str(u or "").lower())
    if not t:
        return ""
    if t in ("%", "percent", "fraction"):
        return "%"
    if "mmhg" in t or "kpa" in t or "cmh2o" in t:
        return "pressure"
    if t in ("bpm", "1/min", "/min", "beats/min"):
        return "1/time"
    if re.search(r"(mg|g|ng|µg|ug|mmol|umol|µmol|mol|iu|meq)/(l|dl|ml|dl?)", t):
        return "mass/volume"
    return ""


def link_biomarker(name: str, abbrev: str = "", unit: str = "") -> dict:
    """Resolve a response variable to the biomarker vocabulary. NIL when unknown (flagged, never
    invented). Robust to measurement-context qualifiers (matrix/setting/posture/timing) and, on
    the fuzzy tier, guarded by the response unit's dimension. Returns
    {biomarker_id, name, unit_template, loinc, link_method}."""
    o = _load_biomarkers()

    def _hit(bid: str, method: str) -> dict:
        r = o["id_row"][bid]
        return {"biomarker_id": bid, "name": r.get("name", ""),
                "unit_template": r.get("unit_template", ""), "loinc": r.get("loinc", ""),
                "link_method": method}

    # tier 1 — exact on the raw abbrev / name.
    for cand in (abbrev, name):
        tok = _norm(cand)
        if tok and (o["by_name"].get(tok) or o["by_syn"].get(tok)):
            return _hit(o["by_name"].get(tok) or o["by_syn"].get(tok), "exact")

    # tier 2 — exact after stripping measurement-context qualifiers ('office SBP' → 'sbp').
    for cand in (abbrev, name):
        tok = _norm(_strip_bio_qualifiers(cand))
        if tok and (o["by_name"].get(tok) or o["by_syn"].get(tok)):
            return _hit(o["by_name"].get(tok) or o["by_syn"].get(tok), "qualifier_stripped")

    # tier 3 — token-subset: every significant word of a biomarker name/synonym appears in the
    # (qualifier-stripped) label. Prefer the longest (most specific) matching key.
    label_toks = set(_norm(_strip_bio_qualifiers(name)).split())
    if label_toks:
        best = None
        for key, bid in list(o["by_name"].items()) + list(o["by_syn"].items()):
            kt = set(key.split())
            if len(kt) >= 2 and kt <= label_toks:
                if best is None or len(kt) > best[0]:
                    best = (len(kt), bid)
        if best:
            return _hit(best[1], "token_subset")

    # tier 4 — fuzzy on the stripped name, GUARDED by unit dimension (reject a close string match
    # whose biomarker unit_template contradicts the response's actual unit — e.g. a pressure
    # biomarker for a %-valued response).
    import difflib
    keys = list(o["by_name"]) + list(o["by_syn"])
    stripped = _norm(_strip_bio_qualifiers(name)) or _norm(name)
    m = difflib.get_close_matches(stripped, keys, n=1, cutoff=0.85)
    if m:
        bid = o["by_name"].get(m[0]) or o["by_syn"].get(m[0])
        tmpl = _norm(o["id_row"][bid].get("unit_template", "")).replace(" ", "")
        ucls = _bio_unit_class(unit)
        if not (ucls and tmpl and ucls != tmpl):          # accept unless dimensions conflict
            return _hit(bid, "fuzzy")

    return {"biomarker_id": "B0", "name": name, "unit_template": "", "loinc": "",
            "link_method": "nil"}


# ── small shared IO helpers (mirror scholarv2's cache pattern) ──────────────────
def _load_cache(pdir: Path, fname: str) -> dict:
    p = pdir / fname
    if p.is_file():
        try:
            return yaml.safe_load(p.read_text(encoding="utf-8")) or {}
        except yaml.YAMLError:
            return {}
    return {}


def _scope_cache(data: dict, only_stems: set[str] | None) -> dict:
    """Keep cache entries belonging to *only_stems*, including stem::subkey records."""
    if only_stems is None:
        return data
    return {key: value for key, value in data.items()
            if any(key == stem or key.startswith(f"{stem}::") for stem in only_stems)}


def _persist(pdir: Path, fname: str, data: dict) -> None:
    pdir.mkdir(parents=True, exist_ok=True)
    (pdir / fname).write_text(
        yaml.safe_dump(data, allow_unicode=True, sort_keys=True, default_flow_style=False),
        encoding="utf-8")


def _now() -> str:
    return datetime.now(timezone.utc).isoformat()


def _abbrev_slug(s: str) -> str:
    """Filesystem/key-safe response abbreviation for the {stem}::{abbrev} key."""
    return re.sub(r"[^A-Za-z0-9]+", "_", str(s or "resp")).strip("_") or "resp"


# ── 0. retrieve — ensure the PD paper set exists ───────────────────────────────
def retrieve_pd(drug: str, *, ncbi_key: str | None = None, max_results: int = DEFAULT_MAX_RESULTS) -> None:
    """Ensure the PD paper set is present. fetch_pubmed's NATIVE 'pkpd_modeling' query (Emax/
    EC50/exposure-response vocabulary) is the PD corpus — driven by scholar_agent normally,
    so this is a no-op when that query already ran. Standalone, it runs fetch_pubmed (which
    adds pkpd_modeling alongside population_pk) + download, WITHOUT force so the existing PK
    query results are never clobbered."""
    pdir = papers_dir(drug)
    rec = _load_cache(pdir, "pubmed_results.yaml")
    if any(q.get("type") == "pkpd_modeling" for q in (rec.get("queries") or [])):
        return                                   # PD query already present — reuse
    try:
        from pharmacolib.literature.fetch_pubmed import fetch_pubmed
        from pharmacolib.literature.download import download
        fetch_pubmed(drug=drug, ncbi_key=ncbi_key, max_results=max_results)
        download(drug=drug)
    except Exception as e:
        _log(f"[scholarpd retrieve] {drug}: PD fetch skipped ({type(e).__name__}: {e})")


# ── 1. score_pd_relevance (mirrors _pk_relevance) ──────────────────────────────
_REL_SYSTEM = ("You score whether a paper reports an extractable PHARMACODYNAMIC (exposure- or "
               "dose-response) relationship for a drug. A formal POPULATION (NLME) PD model is "
               "the strongest case, but an INDIVIDUAL-subject or small-n concentration-effect / "
               "dose-effect analysis, or a simultaneous PK/PD fit, that reports or lets you "
               "derive numeric PD parameters (Emax, EC50/IC50, slope, E0/baseline, max effect, "
               "or an effect-vs-concentration curve) is ALSO relevant PD. Judge on extractable "
               "PD merit, not on whether the fit was population-level. Output ONLY flat YAML "
               "with keys relevance, extractability, verdict, reason.")
_REL_SYSTEM = prompt("pd", "relevance_system", _REL_SYSTEM)
_REL_PROMPT = ("Does this paper report a PD / exposure-response (or dose-response) relationship "
               "for {drug} with numeric PD parameters that are stated or derivable? This "
               "INCLUDES an individual-subject or small-n concentration-effect analysis and a "
               "simultaneous PK/PD fit — not only a formal population (Emax/sigmoid/indirect-"
               "response/effect-compartment) NLME model.\n\nTEXT:\n{sections}\n\n"
               "relevance:      # 0-10. 8-10 = formal population PD model; 4-7 = individual/"
               "small-n concentration- or dose-effect analysis or explicit PK/PD fit with "
               "reachable PD numbers; 1-3 = only a qualitative mention / review; 0 = no PD\n"
               "extractability: # 0-10, are numeric PD parameters (or an effect-vs-conc curve) "
               "actually reachable in THIS full text\n"
               "verdict:        # relevant | not_relevant\n"
               "reason:         # one line\nOutput ONLY the YAML.")
_REL_PROMPT = prompt("pd", "relevance_prompt", _REL_PROMPT)


# Descriptive-PD tier: a paper below the population-PD relevance bar but whose PD numbers are
# clearly reachable (high extractability) — typically an older individual-subject or small-n
# concentration-effect / dose-effect analysis (e.g. doxazosin Meredith_1988 relevance=2 but
# extractability=8). These are admitted as a DESCRIPTIVE tier and routed downstream to the
# conc_no_pk / dose_only drivers (PartialConcEffect / PartialDoseEffect) rather than a full
# population PD model. A modest relevance floor keeps pure reviews (extractability 0-1) out.
_PD_DESCRIPTIVE_EXTRACTABILITY = 5     # extractability at/above which a sub-threshold paper is descriptive-tier
_PD_DESCRIPTIVE_RELEVANCE_FLOOR = 2    # but only if relevance also clears this (drops noise)


def score_pd_relevance(drug: str, *, backend=DEFAULT_BACKEND, model=None,
                       ollama_url=ollama_host(),
                       grobid_url=GROBID_DEFAULT_URL, pdf_backend="grobid",
                       threshold: int = 5, force: bool = False,
                       descriptive_extractability: int = _PD_DESCRIPTIVE_EXTRACTABILITY,
                       only_stems: set[str] | None = None, **_k) -> set[str]:
    """One cheap LLM call per paper → _pd_relevance.yaml. Returns stems scored relevant.

    Two tiers are kept: POPULATION (relevance >= *threshold* — a formal population PD model)
    and DESCRIPTIVE (relevance below threshold but extractability >= *descriptive_extractability*
    and relevance >= floor — an individual/small-n concentration- or dose-effect analysis whose
    PD numbers are reachable). Each kept entry is tagged `pd_tier` so downstream steps can
    treat a descriptive paper as a conc/dose-driven effect (PartialConcEffect/PartialDoseEffect)
    rather than a full population PD model."""
    drug_dir = paths.find_drug_dir(slugify(drug))
    pdir = papers_dir(drug)
    results = _load_cache(pdir, RELEVANCE_FILE)
    backend_obj = None
    # include_metadata_only + the abstract fallback: see scholarv2.screen_relevance — a paper
    # with no full text still has a title+abstract worth judging, and without this the
    # majority of a drug's papers were never scored at all.
    for paper in group_papers(pdir, include_metadata_only=True):
        if only_stems is not None and paper.stem not in only_stems:
            continue
        if paper.stem in results and not force:
            if not scored_before_pdf(results[paper.stem], paper):
                continue
            _log(f"[scholarpd relevance] {paper.stem}: scored before its PDF was on disk "
                 "— re-scoring from the PDF")
        if paper.is_metadata:
            sections, abstract_only = metadata_abstract(pdir, paper.stem), True
        else:
            sections = v2._grobid_sections(drug_dir, paper, pdf_backend, grobid_url)
            abstract_only = False
            if not sections:                       # a PDF that yielded no usable text
                sections = metadata_abstract(pdir, paper.stem)
                abstract_only = bool(sections)
        if not sections:
            results[paper.stem] = {"relevance": 0, "extractability": 0, "verdict": "not_relevant",
                                   "reason": "no extractable full text and no abstract",
                                   "scored_at": _now()}
            _persist(pdir, RELEVANCE_FILE, results)
            continue
        if backend_obj is None:
            backend_obj = make_backend(backend, model or DEFAULT_MODELS[backend], ollama_url)
        try:
            resp = backend_obj.complete(_REL_SYSTEM,
                                        _REL_PROMPT.format(drug=v2.display_name(drug),
                                                          sections=sections))
            parsed = _flat_yaml(resp)
        except Exception as e:
            _log(f"[scholarpd relevance] WARNING {paper.stem}: {e}")
            continue
        results[paper.stem] = {
            "relevance": _int(parsed.get("relevance")),
            "extractability": _int(parsed.get("extractability")),
            "verdict": (parsed.get("verdict") or "").strip().lower() or "not_relevant",
            "reason": (parsed.get("reason") or "").strip(),
            "scored_at": _now(),
            # judged from the abstract alone, not full text
            **({"text_source": v2.ABSTRACT_ONLY} if abstract_only else {}),
        }
        _persist(pdir, RELEVANCE_FILE, results)
    scoped = _scope_cache(results, only_stems)
    population, descriptive = set(), set()
    for s, r in scoped.items():
        if not isinstance(r, dict):
            continue
        rel, ext = _int(r.get("relevance")), _int(r.get("extractability"))
        if rel >= threshold:
            population.add(s)
            r["pd_tier"] = "population"
        elif ext >= descriptive_extractability and rel >= _PD_DESCRIPTIVE_RELEVANCE_FLOOR:
            descriptive.add(s)
            r["pd_tier"] = "descriptive"
        elif r.get("pd_tier"):
            r.pop("pd_tier", None)          # demoted on a re-score
    if descriptive:
        _persist(pdir, RELEVANCE_FILE, results)
    keep = population | descriptive
    _log(f"[scholarpd relevance] {drug}: {len(population)} population + {len(descriptive)} "
         f"descriptive = {len(keep)}/{len(scoped)} PD-relevant "
         f"(threshold {threshold}, descriptive extractability >= {descriptive_extractability})")
    return keep


# ── 2. screen_pd ───────────────────────────────────────────────────────────────
_SCREEN_PD_PROMPT = """\
You are screening a paper for a POPULATION PHARMACODYNAMIC (exposure-response) model.
The DRIVER of the effect is the concentration that enters the PD model — it MAY be a
METABOLITE, not the dosed drug (allopurinol is dosed but oxypurinol drives the effect,
just as PK dose_compound may differ from primary_analyte). Never assume the driver is
the dosed compound.

TEXT (title, abstract, methods, captions):
{sections}

Write flat YAML with EXACTLY these keys, one per line, no nesting, no commentary.
Unknown → write: unknown

is_poppd:          # yes/no - is a FORMAL POPULATION (NLME) PD / exposure-response model estimated?
paper_class:       # drug_pk | metabolite_pk | biomarker_turnover | exposure_response | other
has_exposure_response:  # yes/no - does the paper report a concentration- or dose->effect
                   #   relationship with reachable PD numbers (Emax/EC50/slope/E0/max effect
                   #   or an effect-vs-concentration curve), EVEN IF it is an individual/small-n
                   #   or descriptive analysis rather than a formal population model?
model_family:      # emax | sigmoid_emax | linear | log_linear | effect_compartment |
                   #   indirect_response_I | indirect_response_II | indirect_response_III |
                   #   indirect_response_IV | transduction | tolerance |
                   #   disease_progression | tmdd | tte | categorical
                   #   indirect_response_I   drug INHIBITS PRODUCTION (kin)  — response falls
                   #   indirect_response_II  drug INHIBITS LOSS (kout)       — response rises
                   #   indirect_response_III drug STIMULATES PRODUCTION (kin) — response rises
                   #   indirect_response_IV  drug STIMULATES LOSS (kout)     — response falls
                   #   ('stimulated the fractional turnover rate' = stimulates kout = IV)
effect_direction:  # inhibition | stimulation | unknown — what the DRUG does to the process it
                   #   acts on (production kin, loss kout, or the response itself), NOT whether
                   #   the response rises or falls: a drug that speeds the loss of a biomarker is
                   #   'stimulation' although the biomarker falls
effect_form:       # additive | proportional | unknown  (do NOT guess from a table alone)
sequential_fit:    # yes/no/unknown - was PK fixed first then PD fit (sequential)?
driver_compound:   # the compound whose CONCENTRATION drives the effect (may be a metabolite)
driver_unit_verbatim:  # the driver concentration unit as printed, e.g. ng/ml

# One response (biomarker) per line under 'responses', as:
#   - <full name> | <abbreviation> | <unit> | <type>
# where type = continuous | binary | count | categorical | time_to_event
# Write the VALUES only — do not repeat the words name/abbrev/unit/type — and give each
# response ONCE: 'MAP' and 'mean arterial pressure' are the same response, not two.
# e.g.  - mean arterial pressure | MAP | mmHg | continuous
responses:
  -

RULES:
- Use biomarker_turnover when the fitted kinetics describe an endogenous response analyte
  (e.g. uric acid) and the drug is only a perturbing driver; it is not drug PK.
- driver_compound may differ from the dosed drug. State the actual driver.
- effect_form: additive and proportional look identical in a parameter table; only the
  structural equation distinguishes them. If the equation is not shown, write unknown.
- List EVERY modelled response/biomarker on its own line.
- Use '|' to separate fields. Output ONLY the YAML."""
_SCREEN_PD_PROMPT = prompt("pd", "screen_prompt", _SCREEN_PD_PROMPT)

_SCREEN_PD_SYSTEM = ("You are a meticulous pharmacodynamics screening assistant. The paper "
                     "may be in a language other than English (German, French, Japanese, "
                     "etc.) — read it in that language; do not treat non-English text as "
                     "unreadable or irrelevant. Output ONLY flat YAML — no prose, no code "
                     "fences.")
_SCREEN_PD_SYSTEM = prompt("pd", "screen_system", _SCREEN_PD_SYSTEM)


def _flat_yaml(text: str) -> dict:
    raw = (text or "").strip()
    if raw.startswith("```"):
        raw = raw.strip("`")
        raw = raw.split("\n", 1)[1] if "\n" in raw else raw
    try:
        d = yaml.safe_load(raw)
    except yaml.YAMLError:
        return {}
    return d if isinstance(d, dict) else {}


def _int(v, default=0) -> int:
    try:
        return int(float(v))
    except (TypeError, ValueError):
        return default


# The response line is 'name | abbrev | unit | type', read POSITIONALLY — which is only
# correct while the model writes exactly four fields in that order. It often does not: it
# prefixes the line with the field name ('- name | mean arterial pressure | MAP | mmHg'),
# or omits the abbreviation, and every field then lands one slot late. The damage is not
# cosmetic: the key is built from `abbrev`, so amlodipine's Snelder_2014 was interpreted
# once as ::MAP and once as ::mean_arterial_pressure — two records for one response, and
# the cross-check scored the twin 0.0 because nothing lined up with it (27 such pairs in
# one evening's runs). So the fields are identified by WHAT THEY ARE, not by position.
_BIO_NIL_ID = "B0"                 # link_biomarker's 'no match' id, not an identity
_RESP_TYPES = ("continuous", "binary", "count", "categorical", "time_to_event",
               "ordinal", "dichotomous")
# Tokens that are a field NAME rather than a value — the model echoing the template.
_RESP_FIELD_WORDS = {"name", "names", "response", "responses", "biomarker", "abbrev",
                     "abbreviation", "unit", "units", "type", "response name"}
_UNIT_LIKE_RE = re.compile(
    r"^(unknown|n/?a|none|arbitrary units?|a\.?u\.?)$|[/%°]|\d|^(mm ?hg|bpm|kpa|ms|sec|min|hours?|"
    r"days?|weeks?|beats|score|points?|counts?|cells|copies|fold|log|ratio|index|percent)$",
    re.IGNORECASE)


def _unit_like(tok: str) -> bool:
    t = (tok or "").strip()
    return bool(t) and bool(_UNIT_LIKE_RE.search(t))


def _parse_response_line(line) -> dict | None:
    """One response from a screen line, whatever order the model wrote its fields in.

    A dict answer is taken as written. A pipe line is cleaned (field-name echoes and
    'key: value' prefixes dropped), then read by identity: the TYPE is whichever token is a
    known response type, the UNIT is a token that looks like a unit, and what remains is the
    name and — when it is short and unspaced — the abbreviation."""
    if isinstance(line, dict):
        out = {"name": str(line.get("name") or "").strip(),
               "abbrev": str(line.get("abbrev") or line.get("abbreviation") or "").strip(),
               "unit": str(line.get("unit") or line.get("units") or "").strip(),
               "type": str(line.get("type") or "continuous").strip().lower() or "continuous"}
        return out if (out["name"] or out["abbrev"]) else None
    if not line or str(line).strip().lower() in ("none", "unknown", "n/a"):
        return None
    parts = []
    for raw in _parse_pipe(line):
        tok = raw.strip()
        # 'name: mean arterial pressure' → 'mean arterial pressure' (but keep 'mg/dL:1' style
        # values and ratios intact: only a leading KNOWN field word is stripped).
        head, sep, tail = tok.partition(":")
        if sep and _norm(head) in _RESP_FIELD_WORDS:
            tok = tail.strip()
        if _norm(tok) in _RESP_FIELD_WORDS:
            continue                       # a bare field-name echo carries no value
        if tok:
            parts.append(tok)
    if not parts:
        return None
    rtype = ""
    for i, tok in enumerate(parts):
        if _norm(tok).replace(" ", "_") in _RESP_TYPES:
            rtype = _norm(tok).replace(" ", "_")
            parts.pop(i)
            break
    unit = ""
    for i in range(len(parts) - 1, -1, -1):
        if _unit_like(parts[i]):
            unit = parts.pop(i)
            break
    name = parts[0] if parts else ""
    abbrev = ""
    if len(parts) > 1:
        abbrev = parts[1]
    elif name and len(name) <= 10 and " " not in name:
        abbrev = name                      # a single short token IS the abbreviation
    if not name and not abbrev and unit:
        # The whole line was one unit-shaped token ('CFU/mL'): it is what the paper calls
        # the response, so it names it rather than being discarded.
        name = abbrev = unit
    if not name and not abbrev:
        return None
    return {"name": name or abbrev, "abbrev": abbrev, "unit": unit,
            "type": rtype or "continuous"}


def _response_identity(resp: dict) -> str:
    """What makes two response entries the SAME response, for dedup and for pairing two
    readers' records. The biomarker vocabulary first (MAP and 'mean arterial pressure' link to
    one id), the normalised name/abbreviation otherwise."""
    resp = resp or {}
    name = str(resp.get("name") or "")
    abbrev = str(resp.get("abbrev") or "")
    try:
        bio = link_biomarker(name, abbrev, unit=str(resp.get("unit")
                                                    or resp.get("unit_verbatim") or ""))
        bid = str(bio.get("biomarker_id") or "")
        # B0 is the biomarker vocabulary's NIL — 'AT1 binding', 'Urea' and 'unknown' all land
        # there. Treating it as an identity would make every unlinked response in a paper the
        # same response: Kutumova_2022's nine QSP variables merged into one.
        if bid and bid != _BIO_NIL_ID and str(bio.get("link_method") or "") != "nil":
            return f"B:{bid}"
    except Exception:
        pass
    return "T:" + (_norm(abbrev) or _norm(name)).replace(" ", "_")


def _dedupe_responses(responses: list) -> list:
    """One entry per response identity, keeping the richest (an entry with an abbreviation and
    a unit beats a bare name). Used on screens cached before the parser could do it."""
    out: dict = {}
    for r in responses or []:
        if not isinstance(r, dict):
            r = _parse_response_line(r) or {}
        if not (r.get("name") or r.get("abbrev")):
            continue
        ident = _response_identity(r)
        prev = out.get(ident)
        if prev is None:
            out[ident] = dict(r)
            continue
        score = lambda x: bool(x.get("abbrev")) + bool(x.get("unit"))   # noqa: E731
        if score(r) > score(prev):
            out[ident] = dict(r)
    return list(out.values())


def _acronym(text: str) -> str:
    """'high sensitivity C reactive protein' → 'hscrp'. Initials of the words, letters only."""
    words = [w for w in re.split(r"[^A-Za-z0-9]+", str(text or "")) if w]
    return "".join(w[0] for w in words).lower()


def compatible_identities(a: str, b: str) -> bool:
    """Are two response identities the same response written differently?

    A linked biomarker id is authoritative — equal or not. Unlinked text identities also match
    when one is the ACRONYM of the other ('hs_CRP' / 'high sensitivity C reactive protein',
    which scored 0.92 and 0.00 on the same paper). Nothing looser: 'CFU/mL' and 'bacterial
    count' are the same quantity to a pharmacologist and nothing in the text says so, and
    merging on a guess would silently delete a real record."""
    if a == b:
        return True
    if not a or not b or a.startswith("B:") or b.startswith("B:"):
        return False                       # one side is a linked biomarker: ids decide
    ta, tb = a[2:].replace("_", " ").strip(), b[2:].replace("_", " ").strip()
    if not ta or not tb:
        return False
    na, nb = _norm(ta).replace(" ", ""), _norm(tb).replace(" ", "")
    if na == nb:
        return True
    return (len(na) > 1 and na == _acronym(tb)) or (len(nb) > 1 and nb == _acronym(ta))


# A response block's words that carry no identity — a record keyed ::unknown still names its
# response inside the block, and the placeholder must not match another placeholder.
_JUNK_TEXT = {"", "unknown", "none", "name", "resp", "n/a", "na", "other"}


def same_response(a: dict, a_key: str, b: dict, b_key: str) -> bool:
    """Do two interpreted records describe ONE response?

    Deliberately narrow, because the caller DELETES one of the pair. What the defect actually
    produces is one response under two spellings of the same phrase — 'MAP' and
    'mean_arterial_pressure' — so that is what this matches: the two keys' own tails, equal or
    one the acronym of the other, with no contradiction between their linked biomarkers.

    The biomarker id alone would be far too coarse (LDL-C and HDL-C link to one id; so do nine
    of Kutumova_2022's QSP variables). Sharing a response NAME is too coarse as well: two
    records of one paper often name the same quantity and differ by assay or cell line
    (Susanto_2026's MTT and MCF_7). A name is consulted only when a key tail is a placeholder
    ('unknown', 'none'), which carries no identity of its own."""
    ida, idb = _record_identity(a, a_key), _record_identity(b, b_key)
    if ida.startswith("B:") and idb.startswith("B:") and ida != idb:
        return False                                      # two different linked biomarkers
    tail_a = (a_key.split("::", 1)[1] if "::" in a_key else "").replace("_", " ").strip()
    tail_b = (b_key.split("::", 1)[1] if "::" in b_key else "").replace("_", " ").strip()
    junk_a, junk_b = _norm(tail_a) in _JUNK_TEXT, _norm(tail_b) in _JUNK_TEXT
    if not junk_a and not junk_b:
        return compatible_identities(f"T:{tail_a}", f"T:{tail_b}")
    # A placeholder tail: fall back to what the response block calls it, which is the only
    # identity such a record has.
    names_a = {str((a.get("response") or {}).get("name") or "")} if isinstance(a.get("response"), dict) else set()
    names_b = {str((b.get("response") or {}).get("name") or "")} if isinstance(b.get("response"), dict) else set()
    names_a = {n for n in names_a if n and _norm(n) not in _JUNK_TEXT}
    names_b = {n for n in names_b if n and _norm(n) not in _JUNK_TEXT}
    if not names_a or not names_b:
        return False
    pool_a = names_a | ({tail_a} if not junk_a else set())
    pool_b = names_b | ({tail_b} if not junk_b else set())
    return any(compatible_identities(f"T:{x}", f"T:{y}") for x in pool_a for y in pool_b)


def _parse_pd_screen(text: str) -> dict:
    """Parse the flat-YAML PD screen answer; split the pipe-delimited responses list."""
    d = _flat_yaml(text)
    responses = []
    seen: dict = {}
    for line in (d.get("responses") or []):
        r = _parse_response_line(line)
        if not r:
            continue
        # One entry per response. A model that lists 'MAP' and 'mean arterial pressure' as
        # two lines is describing one biomarker twice; keeping both is how a paper ended up
        # with two records for one response.
        ident = _response_identity(r)
        if ident in seen:
            prev = seen[ident]
            if not prev.get("unit") and r.get("unit"):
                prev["unit"] = r["unit"]
            if not prev.get("abbrev") and r.get("abbrev"):
                prev["abbrev"] = r["abbrev"]
            continue
        seen[ident] = r
        responses.append(r)
    fam = _norm(d.get("model_family")).replace(" ", "_").replace("-", "_")
    # Keep the family inside what the code can build. Nothing validated this before, so
    # whatever the screen said flowed into the record. It matters now the toxin screen prompt
    # names probit/Weibull/multistage/BMD while explaining how to MAP a quantal dose-response
    # onto a supported shape: a model that copies one through as a VALUE would produce a
    # record that looks extracted and that no _FAMILY_TEMPLATE entry can engineer. An honest
    # 'unknown' routes to review; a fabricated family does not.
    # _MODEL_FAMILIES was already the intended whitelist, but the line below only ever
    # substituted for an EMPTY value — any other string passed through untouched. That matters
    # now the toxin screen prompt names probit/Weibull/multistage/BMD while explaining how to
    # MAP a quantal dose-response onto a supported shape: a model copying one through as a
    # VALUE would yield a record that looks extracted and that no _FAMILY_TEMPLATE entry can
    # engineer. An honest 'unknown' routes to review; a fabricated family does not.
    if fam and fam not in _MODEL_FAMILIES:
        _log(f"[scholarpd screen] unsupported model_family {fam!r} — recorded as unknown")
        fam = "unknown"
    fam = fam or "unknown"
    return v2._guard_screen({
        "is_poppd": _yn(d.get("is_poppd")),
        "paper_class": v2._paper_class(d.get("paper_class")),
        "has_exposure_response": _yn(d.get("has_exposure_response")),
        "model_family": fam,
        "effect_direction": (str(d.get("effect_direction") or "unknown").strip().lower()),
        "effect_form": (str(d.get("effect_form") or "unknown").strip().lower()),
        "sequential_fit": _yn(d.get("sequential_fit")),
        "driver_compound": str(d.get("driver_compound", "unknown")).strip(),
        "driver_unit_verbatim": str(d.get("driver_unit_verbatim", "") or "").strip(),
        "responses": responses,
    })


def screen_pd(drug: str, *, backend=DEFAULT_BACKEND, model=None,
              ollama_url=ollama_host(),
              grobid_url=GROBID_DEFAULT_URL, pdf_backend="grobid", force=False,
              only_stems: set[str] | None = None, cache_suffix: str = "", **_k) -> set[str]:
    """Screen each PD-relevant paper for model family, driver, and responses → _screenpd.yaml.
    Returns stems with is_poppd=yes."""
    drug_dir = paths.find_drug_dir(slugify(drug))
    pdir = papers_dir(drug)
    fname = _sfx(SCREEN_FILE, cache_suffix)
    results = _load_cache(pdir, fname)
    backend_obj = None
    for paper in group_papers(pdir):
        if only_stems is not None and paper.stem not in only_stems:
            continue
        if paper.stem in results and not force:
            continue
        sections = v2._grobid_sections(drug_dir, paper, pdf_backend, grobid_url)
        if not sections:
            results[paper.stem] = {"is_poppd": "unknown", "reason": "no extractable full text",
                                   "screened_at": _now()}
            _persist(pdir, fname, results)
            continue
        if backend_obj is None:
            backend_obj = make_backend(backend, model or DEFAULT_MODELS[backend], ollama_url)
        user = _SCREEN_PD_PROMPT.format(sections=sections)
        try:
            # Schema first: a named field cannot be read into the wrong slot (screen_schema).
            resp = _schema.ask(backend_obj, _SCREEN_PD_SYSTEM, user, _schema.PDScreen,
                               label=f"pd/{paper.stem}", log=_log)
            if resp is None:
                resp = backend_obj.complete(_SCREEN_PD_SYSTEM, user)
        except Exception as e:
            _log(f"[scholarpd screen] WARNING {paper.stem}: {e}")
            continue
        parsed = _parse_pd_screen(resp)
        parsed["screened_at"] = _now()
        results[paper.stem] = parsed
        _persist(pdir, fname, results)
        _log(f"[scholarpd screen] {paper.stem}: is_poppd={parsed.get('is_poppd')} "
             f"family={parsed.get('model_family')} driver={parsed.get('driver_compound')} "
             f"responses={len(parsed.get('responses') or [])}")
    # Keep a paper with a formal population PD model, OR (descriptive tier) one that reports a
    # concentration-/dose->effect relationship with reachable numbers even without a population
    # fit. Both still require at least one modelled response. screen_pd only runs on the
    # relevance-kept set (population ∪ descriptive), so this admits no off-target papers.
    scoped = _scope_cache(results, only_stems)
    keep = {s for s, r in scoped.items()
            if isinstance(r, dict)
            and (r.get("is_poppd") == "yes" or r.get("has_exposure_response") == "yes")
            and (r.get("responses") or [])}
    n_desc = sum(1 for s in keep
                 if (scoped.get(s) or {}).get("is_poppd") != "yes")
    _log(f"[scholarpd screen] {drug}: {len(keep)}/{len(scoped)} paper(s) with a PD model "
         f"({n_desc} descriptive exposure-response)")
    return keep


# ── 3. locate_pd (reuse locate() scoring; add pd_block / equation / driver source) ─
_PD_TABLE_KW = ("emax", "ec50", "ic50", "imax", "e0", "baseline", "hill", "ke0", "keo",
                "kin", "kout", "slope", "pd model", "pk/pd", "pkpd", "pharmacodynamic",
                "effect", "turnover", "indirect response", "potency", "c50")
_PD_EQ_RE = re.compile(
    r"e\s*max|ec\s*50|ic\s*50|1\s*[-+]\s*(?:imax|emax)|\bemax\b|"
    r"emax\s*\*|/\s*\(\s*ec50|indirect response|k_?in|k_?out|effect\s*=", re.IGNORECASE)


def _table_has_pd(tbl: dict) -> bool:
    blob = _norm(f"{tbl.get('caption','')} {' '.join(tbl.get('header') or [])} "
                 f"{tbl.get('cells','')} {tbl.get('note','')}")
    return any(k in blob for k in _PD_TABLE_KW)


def locate_pd(drug: str, screened: set[str], *, backend=DEFAULT_BACKEND, model=None,
              ollama_url=ollama_host(),
              grobid_url=GROBID_DEFAULT_URL, force=False, cache_suffix: str = "", **_k) -> dict:
    """Locate the PD parameter block (a sub-table or whole table), the PD structural-equation
    source (prose/footnote), and the driver's PK-parameter source. Pointers only. → _locatepd.yaml"""
    drug_dir = paths.find_drug_dir(slugify(drug))
    pdir = papers_dir(drug)
    fname = _sfx(LOCATE_FILE, cache_suffix)
    results = _load_cache(pdir, fname)
    screen_cache = _load_cache(pdir, _sfx(SCREEN_FILE, cache_suffix))

    for stem in sorted(screened):
        if stem in results and not force:
            continue
        root = v2._load_tei_root(drug_dir, stem)
        manifest = {
            "pd_block": {"table_id": None, "row_range": None, "confidence": "low", "reason": ""},
            "pd_equation_source": {"kind": "none", "id": None},
            "driver_source": {"kind": "none", "id": None},
            "ambiguous": False,
        }
        if root is None:
            manifest["ambiguous"] = True
            manifest["pd_block"]["reason"] = "no GROBID TEI"
            results[stem] = manifest
            _persist(pdir, fname, results)
            continue
        tables = v2._tables(root)
        body = v2._body_text(root) if hasattr(v2, "_body_text") else ""
        # Candidate PD tables: parameter-bearing AND carrying a PD signal (sub-header/keyword).
        cands = [t for t in tables if _table_has_pd(t)]
        if cands:
            # score with the PK locate scorer where available; else prefer an uncertainty col.
            def _score(t):
                blob = _norm(f"{t.get('caption','')} {' '.join(t.get('header') or [])}")
                s = sum(1 for k in ("emax", "ec50", "ic50", "e0", "hill", "kin", "kout") if k in blob)
                s += 1 if any(u in blob for u in ("rse", "cv", "ci", "%")) else 0
                s += 2 if ("pd" in blob or "pk/pd" in blob or "pharmacodynamic" in blob) else 0
                return s
            cands.sort(key=_score, reverse=True)
            win = cands[0]
            conf = "high" if (len(cands) == 1 or _score(win) - _score(cands[1]) >= 2) else "medium"
            manifest["pd_block"] = {"table_id": win["id"],
                                    "row_range": None,   # sub-header row_range filled by transcribe
                                    "confidence": conf,
                                    "reason": "PD parameter signal in caption/header"}
        # PD equation source (prose/footnote) — decides effect_form; without it it's undecidable.
        if body and _PD_EQ_RE.search(body):
            manifest["pd_equation_source"] = {"kind": "text", "id": None}
        else:
            for t in tables:
                if _PD_EQ_RE.search(_norm(t.get("note", "")) + " " + _norm(t.get("caption", ""))):
                    manifest["pd_equation_source"] = {"kind": "table_footnote", "id": t["id"]}
                    break
        # Driver source: same table (PK block) if present, else the PK interpret record (cited).
        sc = screen_cache.get(stem, {})
        driver = _norm(sc.get("driver_compound"))
        if manifest["pd_block"]["table_id"]:
            manifest["driver_source"] = {"kind": "same_table",
                                         "id": manifest["pd_block"]["table_id"]}
        elif driver:
            manifest["driver_source"] = {"kind": "pk_interpret", "id": stem}
        results[stem] = manifest
        _persist(pdir, fname, results)
        _log(f"[scholarpd locate] {stem}: pd_block={manifest['pd_block']['table_id']} "
             f"conf={manifest['pd_block']['confidence']} "
             f"eq={manifest['pd_equation_source']['kind']}")
    return {s: results[s] for s in screened if s in results}


# ── 4. transcribe_pd (reuse transcribe contract; add fixed:true) ───────────────
_FIXED_RE = re.compile(r"\bfix(?:ed)?\b", re.IGNORECASE)
_STATED_BASELINE_PRU_RE = re.compile(
    r"typical\s+baseline\s+PRU\s+level\s+was\s+estimated\s+as\s+"
    r"([0-9]+(?:\.[0-9]+)?)\s*\(\s*calculated\s+as\s+Kin\s*/\s*Kout\s*\)",
    re.IGNORECASE,
)


def _prose_pd_records(stem: str, body: str) -> list[dict]:
    """Return explicit, numeric PD values stated in prose but absent from the parameter table.

    Jung_2024 reports the typical baseline PRU as a result (Kin/Kout) but does not give it a
    row in Table 2. Preserve that statement as a sourced baseline parameter so the interpreter
    and sweep builder can bind Q324 instead of silently defaulting E0 to zero.
    """
    match = _STATED_BASELINE_PRU_RE.search(str(body or ""))
    if not match:
        return []
    value = match.group(1)
    return [{
        "compound": "",
        "fixed": False,
        "is_covariate_term": False,
        "label_verbatim": "Baseline PRU — Population mean",
        "parent_parameter_verbatim": None,
        "role_hint": "structural",
        "source": f"{stem}:results_baseline_pru",
        "uncertainty_label_verbatim": "",
        "uncertainty_value": None,
        "unit_verbatim": "PRU",
        "value": value,
        "value_expression": None,
    }]


def _baseline_link(label: str, response: dict) -> dict | None:
    """Recognize an explicit response baseline, including compact labels like ``BLurate``.

    Q324 is the shared PD baseline slot. The BL-prefix form is accepted only when the suffix
    names the record's response, preventing a baseline for another endpoint being attached.
    """
    raw = str(label or "").strip()
    resp_name = _norm(response.get("name"))
    resp_abbrev = _norm(response.get("abbrev"))
    row_label = raw.split(" — ", 1)[0]
    row_label = re.sub(r"\([^)]*\)", " ", row_label)
    norm_row = _norm(row_label)
    suffix = re.sub(r"^bl\s*", "", norm_row)
    compact_suffix = re.sub(r"[^a-z0-9]", "", suffix)
    compact_names = [re.sub(r"[^a-z0-9]", "", n) for n in (resp_name, resp_abbrev) if n]
    compact_suffix_hit = bool(compact_suffix and any(
        compact_suffix in n or n in compact_suffix for n in compact_names
    ))
    named_baseline = bool(re.match(r"^(?:baseline|e\s*0|r\s*0)\b", norm_row)
                          and compact_suffix_hit)
    if named_baseline or (norm_row.startswith("bl") and compact_suffix_hit):
        return {"parameter_id": "Q324", "parameter_name": "E0", "category_id": "G11",
                "link_method": "baseline_identity"}
    return None


def transcribe_pd(drug: str, located: dict, *, backend=DEFAULT_BACKEND, model=None,
                  ollama_url=ollama_host(),
                  grobid_url=GROBID_DEFAULT_URL, force=False, cache_suffix: str = "", **_k) -> dict:
    """Verbatim transcription of the PD block (deterministic grid parse) plus an LLM read of
    the PD-equation prose. Adds fixed:true when a value is stated as fixed (Emax=1, no RSE) so
    downstream never flags a missing uncertainty that does not exist. → _transcribepd.yaml"""
    drug_dir = paths.find_drug_dir(slugify(drug))
    pdir = papers_dir(drug)
    fname = _sfx(TRANSCRIBE_FILE, cache_suffix)
    results = _load_cache(pdir, fname)

    def _mk():
        if not backend:
            return None
        return make_backend(backend, model or DEFAULT_MODELS[backend], ollama_url)

    for stem, man in located.items():
        if stem in results and not force:
            continue
        root = v2._load_tei_root(drug_dir, stem)
        records: list = []
        notes: list = []
        table_evidence = []
        tid = (man.get("pd_block") or {}).get("table_id")
        if root is not None and tid:
            recs, ns, decision = v2._read_table_records(
                root, tid, [], "structural", extracted_dir=drug_dir / "extracted", stem=stem)
            table_evidence.append(decision)
            # Fixed qualifiers are local to the source cell, never table-wide defaults.
            for r in recs:
                lab = _norm(r.get("label_verbatim", ""))
                r["fixed"] = bool(r.get("fixed") or _FIXED_RE.search(lab))
            records += recs
            notes += ns
        # PD-equation prose → LLM region records (effect_form evidence, tagged role validation)
        if root is not None and (man.get("pd_equation_source") or {}).get("kind") == "text":
            body = v2._body_text(root) if hasattr(v2, "_body_text") else ""
            m = _PD_EQ_RE.search(body or "")
            if m:
                seg = body[max(0, m.start() - 200): m.start() + 400]
                erecs, ens = v2._llm_region_records(seg, "validation", "", f"{stem}:pd_equation", _mk)
                records += erecs
                notes += ens
        # Some response baselines are stated in Results rather than the model table. Keep only
        # explicit numeric declarations with a recognizable parameter relationship.
        if root is not None:
            body = v2._body_text(root) if hasattr(v2, "_body_text") else ""
            prose_records = _prose_pd_records(stem, body)
            for prose_record in prose_records:
                label = str(prose_record.get("label_verbatim") or "")
                if not any(_norm(label.split(" — ", 1)[0]) in
                           _norm(r.get("label_verbatim", "")) for r in records):
                    records.append(prose_record)
        from .table_semantics import PARSER_VERSION
        results[stem] = {"records": records, "extraction_notes": notes,
                         "table_parser_version": PARSER_VERSION, "table_evidence": table_evidence}
        _persist(pdir, fname, results)
        _log(f"[scholarpd transcribe] {stem}: {len(records)} record(s), {len(notes)} note(s)")
    return {s: results[s] for s in located if s in results}


# ── 5. interpret_pd (linking + resolve_driver + unit_system) ───────────────────
def _pk_interpret(drug: str) -> dict:
    return _load_cache(papers_dir(drug), PK_INTERPRET_FILE)


def resolve_driver(drug: str, stem: str, driver_compound: str, driver_unit: str,
                   sequential_fit: str) -> dict:
    """Resolve the PD driver's PK source (the hard-DAG dependency). Order:
      1. same-paper PK (_interpretv2.yaml[stem]): driver == parent → parameters[];
         driver == a metabolite name → the metabolite block (Vora: oxypurinol).
      2. a cited PK paper present in the KB → kind: cited_pk.
      3. otherwise kind: not_resolved (blocks promotion in validate_pd)."""
    d = _norm(driver_compound)
    base = {"kind": "not_resolved", "driver_compound": driver_compound,
            "driver_unit_verbatim": driver_unit,
            "sequential_fit": (sequential_fit == "yes"), "pk_stem": None,
            "resolved_via": None}
    if not d or d == "unknown":
        return base
    _pki = _pk_interpret(drug)
    # a popPK record split by population / stage is keyed {stem}::{label} — any of them names
    # the same molecules
    pk = _pki.get(stem) or next((v for k, v in _pki.items()
                                 if str(k).split("::")[0] == stem and isinstance(v, dict)), None)
    if isinstance(pk, dict):
        measured = _norm(pk.get("measured_compound"))
        metab = _norm((pk.get("metabolite") or {}).get("name"))
        link_names = {_norm(l.get("to")) for l in (pk.get("links") or [])} | \
                     {_norm(l.get("from")) for l in (pk.get("links") or [])}
        # a parent–metabolite (PK_3M) record names its metabolites in `metabolites`, and the
        # links can be absent when interpret ran without an LLM (Jung_2024: clopidogrel H4)
        link_names |= {_norm(m.get("name")) for m in (pk.get("metabolites") or [])
                       if isinstance(m, dict)}
        # metabolite driver first (allopurinol→oxypurinol: driver is the metabolite)
        if d and (d == metab or d in (link_names - {_norm(pk.get("stem"))})) and d != measured:
            return {**base, "kind": "pk_record", "pk_stem": stem,
                    "resolved_via": "metabolite_block"}
        if d == metab:
            return {**base, "kind": "pk_record", "pk_stem": stem,
                    "resolved_via": "metabolite_block"}
        if d == measured or d in link_names:
            return {**base, "kind": "pk_record", "pk_stem": stem,
                    "resolved_via": "parameters"}
    # cited PK paper in the KB (other stems modelling this driver)
    for s, m in _pk_interpret(drug).items():
        if s == stem or not isinstance(m, dict):
            continue
        if d == _norm(m.get("measured_compound")):
            return {**base, "kind": "cited_pk", "pk_stem": s, "resolved_via": "cited_pk_record"}
    # item E1/#18: no PK record anywhere (same-paper or cited) for this driver, but the
    # driver's own reported unit is a DOSE unit (mg, mg/kg, ...), not a concentration unit —
    # a genuine dose-response paper (effect vs administered dose), not a failed PK lookup.
    # Distinct from 'not_resolved' so it isn't force-routed to route_to_review (a real,
    # PK-independent effect curve, not an extraction failure).
    if _DOSE_UNIT_RE.match(str(driver_unit or "").strip()):
        return {**base, "kind": "dose_only", "resolved_via": "dose_unit_no_pk_record"}
    # A concentration-response paper that never fitted a PK model at all: the driver's unit is
    # a concentration (not a dose), but no same-paper or cited PK record resolves it — the
    # effect was fit directly against a reported/measured concentration. Also PK-independent
    # (PartialConcEffect), so likewise not force-routed to route_to_review.
    if _CONC_UNIT_RE.match(str(driver_unit or "").strip()):
        return {**base, "kind": "conc_no_pk", "resolved_via": "conc_unit_no_pk_record"}
    return base


def _unit_system_for(pid: str) -> str | None:
    if pid in _DRIVER_CONC_IDS:
        return "driver_concentration"
    if pid in _RESPONSE_VALUE_IDS:
        return "response"
    return None


# A PK/PD paper often reports both models in ONE table (clopidogrel Jung_2024: Vc, Vp, CLc, Q,
# ka, fm, the metabolites' V and CL, then Kin, Kout, Emax, EC50, Hill, baseline PRU). locate
# then marks the PD block as that whole table (driver_source same_table, no row range) and the
# PD record inherited 33 PK rows — several linked to PD-sounding codes ('Q c' → CL_PD,
# 'V m1' → Vmax) — which showed on the PD page and scored as false positives. The PK rows
# belong to the popPK record (the PD driver resolves to it); in a shared table the PD record
# keeps only PD categories: G11 potency/turnover, G12 binding/TMDD, G13 progression/transduction,
# G14 hazard, G15 equation variables, a NIL row with a PD signal, and variability (G10) only
# when the row names the response or a PD parameter ('σ PRU', 'IIV on EC50').
_PK_CATEGORIES = {"G1", "G2", "G3", "G4", "G5", "G6", "G7", "G8", "G9", "G16", "G17"}
_PD_VAR_ROW_RE = re.compile(r"e\s*max|[ei]c\s*50|i\s*max|hill|gamma|baseline|\be0\b|k\s*in\b|"
                            r"k\s*out|ke0|slope|response|effect", re.I)


def _shared_table_pd_row(entry: dict, label: str, response: dict) -> bool:
    """Whether a row of a shared PK/PD table belongs to the PD record (see above)."""
    cat = str(entry.get("category_id") or "")
    if cat in _PK_CATEGORIES:
        return False
    if cat == "G10":
        names = [str(response.get(k) or "") for k in ("abbrev", "name")]
        low = label.lower()
        return bool(_PD_VAR_ROW_RE.search(label)) or any(
            n and len(n) >= 2 and n.lower() in low for n in names)
    return True


def interpret_pd(drug: str, transcribed: dict, *, backend=DEFAULT_BACKEND, model=None,
                 ollama_url=ollama_host(),
                 force=False, cache_suffix: str = "", **_k) -> dict:
    """Assemble one structured PD model PER RESPONSE (biomarker) — keyed {stem}::{abbrev}.
    Links labels via G11-G14; resolves the driver; tags each parameter's unit_system
    (EC50 → driver_concentration, E0 → response); classifies covariate effects with the PK
    vocabulary. → _interpretpd.yaml"""
    pdir = papers_dir(drug)
    fname = _sfx(INTERPRET_FILE, cache_suffix)
    results = _load_cache(pdir, fname)
    screen_cache = _load_cache(pdir, _sfx(SCREEN_FILE, cache_suffix))
    pk_screen_cache = _load_cache(pdir, _sfx(PK_SCREEN_FILE, cache_suffix))
    locate_cache = _load_cache(pdir, _sfx(LOCATE_FILE, cache_suffix))

    # backend falsy (None/"") → NO LLM: interpret runs deterministically (regex ontology tiers
    # only; link_parameter's verifier tail is gated on make_backend_fn). Mirrors scholarv2
    # .interpret() so the regression harness's deterministic mode can replay this stage.
    _mk = (lambda: make_backend(backend, model or DEFAULT_MODELS[backend], ollama_url)) if backend \
        else None

    for stem, tr in transcribed.items():
        sc = screen_cache.get(stem, {})
        paper_class = str(sc.get("paper_class") or
                          (pk_screen_cache.get(stem) or {}).get("paper_class") or "")
        if paper_class.strip().lower() in ("unknown", "none"):
            paper_class = ""
        if not paper_class:
            verdict = analyte.poppk_verdict(pdir, stem)
            if analyte.biomarker_paper_reason(verdict):
                paper_class = "biomarker_turnover"
        responses = sc.get("responses") or []
        if not responses:
            continue
        # A screen cached before _parse_response_line existed can still hold one response
        # twice (as 'MAP' and as 'mean arterial pressure'). Deduplicating here means a
        # re-interpret of an old cache does not rebuild the twin.
        responses = _dedupe_responses(responses)
        # any already-done key for this stem?
        existing = [k for k in results if k.startswith(f"{stem}::")]
        if existing and not force:
            continue
        written_keys: set = set()
        records = (tr or {}).get("records", [])
        driver = resolve_driver(drug, stem, sc.get("driver_compound", ""),
                                sc.get("driver_unit_verbatim", ""), sc.get("sequential_fit", ""))

        # SUBSTANCE IDENTITY. The screen records the compound that actually drives the effect,
        # and it is sometimes not this substance at all: tg-AIR-1 extracted 55 EC50 values for
        # "IDB-001" and "BDM91531" — a cancer translation inhibitor and an efflux-pump
        # inhibitor — into 1,2,6,7-tetrachlorodibenzo-p-dioxin, because relevance scored those
        # papers 6/8 on the quality of their dose-response data without checking what the data
        # was ABOUT. Nothing downstream re-checked, so the pipeline knew the driver was a
        # different molecule and stored the records anyway.
        #
        # A metabolite driver is legitimate and common (allopurinol dosed, oxypurinol drives),
        # so an unrecognised name is not proof of contamination — it is routed to review
        # rather than discarded, and only when the paper names a driver at all.
        drv_name = _norm(sc.get("driver_compound", ""))
        off_target = False
        if drv_name and drv_name not in ("unknown", "none") and paper_class != "biomarker_turnover":
            known = v2._drug_name_set(pdir.parent, drug)
            if not any(k and (k in drv_name or drv_name in k) for k in known):
                off_target = True
                _log(f"[scholarpd interpret] {stem}: driver {sc.get('driver_compound')!r} is not "
                     f"{drug!r} nor a known synonym — routing to review, not extracting")
        fam = sc.get("model_family", "unknown")

        # link_parameter maps a verbatim label to a Q-code from (label, role, unit) alone —
        # nothing it reads varies with the RESPONSE. Calling it inside the response loop
        # therefore re-links every record once per response, and its brittle tail hands each
        # call to an LLM verifier. On coagulation_factor_x/Choi_2016 that was 9 responses x
        # 276 records = 2484 verifier calls over 276 distinct labels: 89% duplicated work,
        # and the single largest cost in dg-B02B-1 (2453 of the run's 2779 LLM calls, three
        # hours, for zero extracted records). Memoise per stem — same inputs, same answer.
        link_cache: dict = {}

        def _link(label: str, unit: str) -> dict:
            key = (label, unit)
            if key not in link_cache:
                link_cache[key] = _baseline_link(label, resp) or \
                    v2.link_parameter(label, "pd", unit, _mk)
            return link_cache[key]
        for resp in responses:
            abbrev = resp.get("abbrev") or resp.get("name") or "resp"
            key = f"{stem}::{_abbrev_slug(abbrev)}"
            written_keys.add(key)
            bio = link_biomarker(resp.get("name", ""), abbrev,
                                 unit=resp.get("unit") or resp.get("unit_verbatim") or "")
            flags: list[str] = []
            params: list[dict] = []
            shared_table = (((locate_cache.get(stem) or {}).get("driver_source") or {})
                            .get("kind") == "same_table"
                            and paper_class != "biomarker_turnover")
            pk_rows_dropped = 0
            for r in records:
                if r.get("role_hint") not in ("structural", None):
                    continue
                label = r.get("label_verbatim", "")
                if not label:
                    continue
                lk = _link(label, r.get("unit_verbatim", ""))
                pid = lk["parameter_id"]
                if pid == NIL_ID:
                    # keep only genuine PD-looking rows as NIL; skip obvious non-PD noise
                    pd_signal = re.search(
                        r"e\s*max|ec\s*50|ic\s*50|hill|baseline|e0|k[ie]n|kout|slope|ke0",
                        _norm(label))
                    biomarker_kinetics_signal = paper_class == "biomarker_turnover" and re.search(
                        r"\bv\s*[_ ]?(?:ua|urate)\b|\bk\s*p\s*,?\s*0\b|\bf\s*e\s*,?\s*0\b|"
                        r"\bcl\s*[_ ]?i\b|\bfraction\s+(?:excreted|eliminated)\b|"
                        r"\b(?:production|loss)\s+rate\b", label, re.IGNORECASE)
                    if not pd_signal and not biomarker_kinetics_signal:
                        continue
                    flags.append(f"NIL link for {label!r}")
                usys = _unit_system_for(pid)
                if usys == "driver_concentration" and driver.get("kind") == "dose_only":
                    usys = "driver_dose"          # D50, not EC50 — see _DOSE_UNIT_RE comment
                entry = {
                    "label_verbatim": label,
                    "parameter_id": pid, "parameter_name": lk["parameter_name"],
                    "category_id": lk["category_id"], "link_method": lk["link_method"],
                    "value": r.get("value"), "value_expression": r.get("value_expression"),
                    "unit_verbatim": r.get("unit_verbatim", ""),
                    "rse_percent": (r.get("uncertainty_value") if not r.get("table_parser_version") else
                                    next((u.get("value") for u in [r.get("uncertainty") or {}]
                                          + r.get("uncertainties", []) if u.get("kind") == "RSE"), None)),
                    "uncertainty": r.get("uncertainty"),
                    "uncertainties": r.get("uncertainties", []),
                    "interval": r.get("interval"),
                    "interval_kind": r.get("interval_kind"),
                    "table_context": {k: r.get(k) for k in (
                        "header_path", "unit_source", "unit_candidates", "label_source",
                        "section_source", "interval_source", "table_issues", "conditions")}
                        if r.get("table_parser_version") else {},
                    "fixed": bool(r.get("fixed")),
                    "compound": r.get("compound") or "",
                    "unit_system": usys,
                    "source": r.get("source"),
                }
                if r.get("table_issues"):
                    flags.append(f"table evidence unresolved for {label!r}: {r['table_issues']}")
                if usys in ("driver_concentration", "driver_dose"):
                    entry["unit_verbatim"] = entry["unit_verbatim"] or driver.get("driver_unit_verbatim", "")
                if shared_table and not _shared_table_pd_row(entry, label, resp):
                    pk_rows_dropped += 1
                    continue
                params.append(entry)
            if pk_rows_dropped:
                flags.append(f"shared PK/PD table: {pk_rows_dropped} PK row(s) left to the "
                             f"popPK record")
            model_rec = {
                "stem": stem, "response_abbrev": _abbrev_slug(abbrev),
                "response": {"name": resp.get("name"), "abbrev": abbrev,
                             "unit_verbatim": resp.get("unit"), "type": resp.get("type"),
                             "biomarker_id": bio["biomarker_id"],
                             "biomarker_unit_template": bio["unit_template"],
                             "loinc": bio["loinc"], "link_method": bio["link_method"]},
                "model_family": fam, "template_id": _FAMILY_TEMPLATE.get(fam),
                "effect_direction": sc.get("effect_direction", "unknown"),
                "effect_form": sc.get("effect_form", "unknown"),
                "driver": driver,
                "parameters": params,
                "covariate_definitions": {},
                "provenance": {"modality": modality(), "stem": stem, "screen_family": fam},
                # PD tier: a formal population (NLME) fit vs a descriptive individual/small-n
                # concentration- or dose-effect analysis admitted via has_exposure_response.
                # A descriptive record is still a valid PartialConcEffect/PartialDoseEffect
                # extraction — the tag marks its provenance, it does not downgrade the status.
                "pd_tier": ("population" if sc.get("is_poppd") == "yes" else "descriptive"),
                # An off-target driver never counts as extracted: the numbers may be perfectly
                # good, they are simply not this substance's. route_to_review keeps them
                # visible for a human without letting them into the yield.
                "status": "route_to_review" if off_target else "extracted",
                "interpretation_flags": (flags + [
                    f"driver {sc.get('driver_compound')!r} does not match {drug!r} or any known "
                    f"synonym — possible off-target paper"] if off_target else flags),
            }
            biomarker_turnover.annotate_record(model_rec, paper_class=paper_class)
            if model_rec["pd_tier"] == "descriptive":
                flags.append("descriptive PD tier: individual/small-n exposure-response, not a "
                             "population NLME fit — driver is conc_no_pk/dose_only "
                             f"({driver['kind']})")
            # effect_form must come from the equation, never a table alone.
            if model_rec["effect_form"] == "unknown":
                flags.append("effect_form unknown — PD equation not located; do not infer from table")
            # a not-resolved driver can never be 'extracted'
            if driver["kind"] == "not_resolved":
                model_rec["status"] = "route_to_review"
                flags.append("driver not resolved — cannot bind exposure to effect")
            if fam in _MANUAL_FAMILIES:
                model_rec["status"] = "route_to_review"
                flags.append(f"model_family {fam} → manual_model_class")
            results[key] = model_rec
            _log(f"[scholarpd interpret] {key}: family={fam} driver={driver['kind']} "
                 f"params={len(params)} status={model_rec['status']}")
        # Prune this paper's records that THIS pass did not write. interpret only ever added
        # keys, so a re-run whose screen named a response differently ('MAP' where the last
        # run said 'mean arterial pressure') left the old record in place for ever: amlodipine
        # carried ten records for Snelder_2014's five responses, and every stale twin was
        # cross-checked, scored and published as if it were a separate model.
        stale = [k for k in results
                 if k.startswith(f"{stem}::") and k not in written_keys]
        for k in stale:
            results.pop(k, None)
        if stale:
            _log(f"[scholarpd interpret] {stem}: dropped {len(stale)} record(s) this pass did "
                 f"not produce ({', '.join(sorted(k.split('::', 1)[1] for k in stale))})")
        _persist(pdir, fname, results)
    return {k: v for k, v in results.items()
            if any(k.startswith(f"{s}::") for s in transcribed)}


# ── 6. validate_pd (closed-form; P1-P12) ───────────────────────────────────────
def _chk(cid, status, **kw):
    d = {"id": cid, "status": status}
    d.update(kw)
    return d


def _param_by_ids(params: list[dict], ids: set[str]) -> dict | None:
    for p in params:
        if p.get("parameter_id") in ids and _num(p.get("value")) is not None:
            return p
    return None


def _dim_of_unit(unit: str):
    try:
        return v2._unit_pint_dim(v2._prenormalize_unit(unit)) if unit else None
    except Exception:
        return None


def validate_pd(drug: str, interpreted: dict, *, force=False, cache_suffix: str = "", **_k) -> dict:
    """Closed-form PD validation (no simulation). P6 (EC50 dimension == driver concentration)
    and P11 (driver resolvable) are STRUCTURAL → rejected on failure; tte/categorical →
    manual_model_class. → _validatepd.yaml keyed {stem}::{abbrev}."""
    pdir = papers_dir(drug)
    fname = _sfx(VALIDATE_FILE, cache_suffix)
    results = _load_cache(pdir, fname)

    for key, m in interpreted.items():
        if key in results and not force:
            continue
        params = m.get("parameters") or []
        driver = m.get("driver") or {}
        direction = m.get("effect_direction", "unknown")
        checks: list[dict] = []

        emax = _param_by_ids(params, {"Q320", "Q323"})           # Emax / Imax
        ec50 = _param_by_ids(params, _DRIVER_CONC_IDS)           # EC50/IC50/KD
        e0 = _param_by_ids(params, _RESPONSE_VALUE_IDS)          # E0 / R0 (baseline)
        hill = _param_by_ids(params, {"Q325"})
        kin = _param_by_ids(params, {"Q327"})
        kout = _param_by_ids(params, {"Q328"})
        ke0 = _param_by_ids(params, {"Q326"})
        r0 = _param_by_ids(params, {"Q336"})

        # P1 — E(C=0) == E0 (definitional in Emax/IDR; skip if no baseline)
        checks.append(_chk("P1_baseline_at_zero", "pass" if e0 else "skipped",
                           note="E(0)=E0 by construction" if e0 else "no baseline reported"))
        # P2/P3 — need a reported mid/plateau value; advisory skip otherwise
        checks.append(_chk("P2_ec50_midpoint", "skipped", note="no reported E(EC50) to compare"))
        checks.append(_chk("P3_plateau", "skipped", note="no reported E(∞) to compare"))
        # P4 — R0 == kin/kout (turnover baseline identity; the PD analogue with real teeth)
        if r0 and kin and kout and _num(kout.get("value")):
            expect = _num(kin["value"]) / _num(kout["value"])
            got = _num(r0["value"])
            ok = abs(got - expect) <= 0.1 * max(abs(expect), 1e-9)
            checks.append(_chk("P4_turnover_baseline", "pass" if ok else "fail",
                               expected=round(expect, 4), obtained=got))
        else:
            checks.append(_chk("P4_turnover_baseline", "skipped", note="not a resolvable turnover model"))
        # P5 — t½,eq = ln2/ke0 (skip unless a reported equilibration time exists)
        checks.append(_chk("P5_equilibration", "skipped",
                           note="ke0 present" if ke0 else "no effect-compartment ke0"))
        # P6 (STRUCTURAL) — EC50 must carry the DRIVER's concentration units, never the
        # response's. Two independent teeth: (a) a direct unit-string check (EC50's unit ==
        # the response's unit but ≠ the driver's ⇒ it was linked to the response's units — the
        # exact contract failure), which needs no dimensioning; (b) a dimension check when both
        # units parse. Either fires ⇒ fail.
        if ec50:
            ec_u = _norm(ec50.get("unit_verbatim"))
            drv_u = _norm(driver.get("driver_unit_verbatim"))
            resp_u = _norm((m.get("response") or {}).get("unit_verbatim"))
            ec_dim = _dim_of_unit(ec50.get("unit_verbatim"))
            drv_dim = _dim_of_unit(driver.get("driver_unit_verbatim"))
            wrong_string = bool(ec_u and resp_u and ec_u == resp_u and ec_u != drv_u)
            wrong_dim = (ec_dim is not None and drv_dim is not None and str(ec_dim) != str(drv_dim))
            if wrong_string or wrong_dim:
                checks.append(_chk("P6_ec50_driver_dimension", "fail",
                                   expected=(drv_u or str(drv_dim)),
                                   obtained=(ec_u or str(ec_dim)),
                                   note=("EC50 carries the response's units, not the driver's"
                                         if wrong_string else
                                         "EC50 dimension ≠ the driver's concentration dimension")))
            elif ec_dim is not None and drv_dim is not None:
                checks.append(_chk("P6_ec50_driver_dimension", "pass",
                                   expected=str(drv_dim), obtained=str(ec_dim),
                                   note="EC50 carries the driver's concentration dimension"))
            else:
                checks.append(_chk("P6_ec50_driver_dimension", "skipped",
                                   note="EC50/driver unit undimensioned and units differ from response"))
        else:
            checks.append(_chk("P6_ec50_driver_dimension", "skipped", note="no EC50/IC50 parameter"))
        # P7 — baseline covariate round-trip (skip unless covariate effects present)
        checks.append(_chk("P7_baseline_covariate_roundtrip", "skipped",
                           note="no baseline covariate effects to reconstruct"))
        # P8 — direction coherence (Emax sign vs stated direction)
        if emax and direction in ("inhibition", "stimulation"):
            val = _num(emax.get("value"))
            # inhibition with a proportional/fractional Emax in [0,1] is coherent; a negative
            # stimulation Emax (or the reverse) is not.
            coherent = True
            if val is not None and val < 0 and direction == "stimulation":
                coherent = False
            checks.append(_chk("P8_direction_coherence", "pass" if coherent else "fail",
                               note=f"{direction}, Emax={val}"))
        else:
            checks.append(_chk("P8_direction_coherence", "skipped", note="no Emax or direction"))
        # P9 — positivity (EC50>0, Hill>0, kout>0; Emax sign matches direction)
        p9 = []
        for p, name in ((ec50, "EC50"), (hill, "Hill"), (kout, "kout")):
            if p and _num(p.get("value")) is not None and _num(p["value"]) <= 0:
                p9.append(f"{name}<=0")
        checks.append(_chk("P9_positivity", "fail" if p9 else "pass",
                           note="; ".join(p9) or "positive where required"))
        # P10 — EC50 within observed driver range (advisory; skip w/o range)
        checks.append(_chk("P10_ec50_in_range", "skipped", note="driver concentration range not captured"))
        # P11 (STRUCTURAL) — driver resolvable. 'not_resolved' means we do not know what
        # drives the effect and nothing can be built; every other kind names a driver.
        driver_kind = driver.get("kind")
        checks.append(_chk("P11_driver_resolvable",
                           "pass" if driver_kind in _PK_DRIVEN + _NO_PK_DRIVEN else "fail",
                           note=f"driver kind={driver_kind}"))
        # P12 — response unit dimension matches the biomarker vocabulary template
        tmpl = (m.get("response") or {}).get("biomarker_unit_template") or ""
        run = (m.get("response") or {}).get("unit_verbatim") or ""
        rdim = _dim_of_unit(run)
        if tmpl and rdim is not None:
            tdim = _dim_of_unit_template(tmpl)
            ok = tdim is None or str(rdim) == str(tdim)
            checks.append(_chk("P12_response_dimension", "pass" if ok else "fail",
                               expected=tmpl, obtained=str(rdim)))
        else:
            checks.append(_chk("P12_response_dimension", "skipped",
                               note="no biomarker template or response unit"))

        # ── status + routing (mirror validate()) ──────────────────────────────
        def _has(cid, st):
            return any(c["id"] == cid and c["status"] == st for c in checks)

        blocking: list[str] = []
        if _has("P6_ec50_driver_dimension", "fail"):
            blocking.append("P6 EC50 not in the driver's concentration dimension")
        if _has("P11_driver_resolvable", "fail"):
            blocking.append("P11 driver not resolvable")
        route = "none"
        if m.get("model_family") in _MANUAL_FAMILIES:
            status, route = "needs_review", "manual_model_class"
            blocking.append(f"{m.get('model_family')} outside the template set")
        elif blocking:
            status, route = "rejected", "human_review"
        elif any(_has(c, "fail") for c in ("P4_turnover_baseline", "P8_direction_coherence",
                                           "P9_positivity", "P12_response_dimension")):
            status, route = "needs_review", "human_review"
        else:
            # Both are 'extracted'; the route says what can be built. A no-PK record yields an
            # exposure-response CURVE (effect against concentration or dose), never a time
            # course — reporting it as engineer_replication would promise a simulation that
            # cannot be produced without kinetics.
            status = "extracted"
            route = ("engineer_replication" if driver_kind in _PK_DRIVEN
                     else "engineer_exposure_response")

        applicable = [c for c in checks if c["status"] in ("pass", "fail")]
        passed = sum(1 for c in applicable if c["status"] == "pass")
        results[key] = {"pd_validation": {
            "checks": checks,
            "scores": {"internal_consistency": round(passed / max(1, len(applicable)), 3)},
            "provisional_status": status, "blocking_reasons": blocking, "route_to": route}}
        _persist(pdir, fname, results)
        _log(f"[scholarpd validate] {key}: {status} (route={route}, {len(blocking)} blocker(s))")
    return {k: results[k] for k in interpreted if k in results}


def _dim_of_unit_template(tmpl: str):
    """Map an ontology-style dimension template (mass/volume, 1/time, pressure, %) to a pint
    dimensionality for comparison. Returns None when not mappable (skip the check)."""
    t = _norm(tmpl).replace(" ", "")
    probe = {"mass/volume": "mg/l", "volume/time": "l/h", "1/time": "1/h", "time": "h",
             "volume": "l", "mass": "mg", "1/volume": "1/l", "pressure": "mmHg"}.get(t)
    if probe is None:
        return None
    return _dim_of_unit(probe)


# ── 7. second_cross_check_pd (reuse mechanism; PD blocking set) ────────────────
XCHECK_SUFFIX = "__xpd"
_PD_BLOCKING_FIELDS = ("driver_compound", "effect_form", "effect_direction",
                       "model_family", "ec50_unit_system")


def _pd_params_by_key(model: dict, *, abbrev: bool = True) -> dict:
    """Parameters keyed (response abbrev, Q-code, source). *abbrev*=False drops the abbrev:
    two records already paired as ONE response may abbreviate it differently ('[3H]IPs /
    [Ca2+]i' vs 'PI turnover', Sharif_1996), which split every parameter into two
    only_one_extracted halves although both readers had IC50 = 8 nM."""
    out = {}
    for p in model.get("parameters", []):
        out[(model.get("response_abbrev", "") if abbrev else "", p.get("parameter_id"),
             str(p.get("source")))] = p
    return out


def _record_identity(rec: dict, key: str = "") -> str:
    """The response identity of an interpreted PD record, for pairing two readers' records."""
    rec = rec or {}
    resp = rec.get("response") if isinstance(rec.get("response"), dict) else None
    if resp:
        ident = _response_identity({"name": resp.get("name"), "abbrev": resp.get("abbrev"),
                                    "unit": resp.get("unit_verbatim") or resp.get("unit")})
        if ident and not ident.endswith(":"):
            return ident
    bio = rec.get("biomarker")
    if isinstance(bio, dict) and bio.get("biomarker_id") and bio["biomarker_id"] != NIL_ID:
        return f"B:{bio['biomarker_id']}"
    if isinstance(bio, str) and bio:
        return _response_identity({"name": bio, "abbrev": ""})
    tail = key.split("::", 1)[1] if "::" in key else ""
    return _response_identity({"name": tail.replace("_", " "), "abbrev": tail})


def compare_pd(primary: dict, secondary: dict, tol: float = 0.01) -> dict:
    """Field-by-field reconciliation of two interpret_pd() models for one {stem}::{abbrev}."""
    fields = []

    def _f(path, pv, sv, agree, structural=False, note=""):
        return {"path": path, "primary": pv, "secondary": sv, "agreement": agree,
                "_structural": structural, "note": note}

    for k in ("driver", "effect_form", "effect_direction", "model_family"):
        if k == "driver":
            pv = (primary.get("driver") or {}).get("driver_compound")
            sv = (secondary.get("driver") or {}).get("driver_compound")
            path, struct = "driver_compound", True
        else:
            pv, sv, path, struct = primary.get(k), secondary.get(k), k, True
        fields.append(_f(path, pv, sv, "exact" if _norm(pv or "") == _norm(sv or "") else "mismatch",
                         structural=struct))
    same_abbrev = (primary or {}).get("response_abbrev", "") == (secondary or {}).get("response_abbrev", "")
    pmap = _pd_params_by_key(primary, abbrev=same_abbrev)
    smap = _pd_params_by_key(secondary, abbrev=same_abbrev)
    for key in sorted(set(pmap) | set(smap)):
        pp, sp = pmap.get(key), smap.get(key)
        label = key[1]
        if pp is None or sp is None:
            fields.append(_f(f"parameters[{label}]", pp and pp.get("value"),
                             sp and sp.get("value"), "only_one_extracted", structural=True))
            continue
        if pp.get("parameter_id") != sp.get("parameter_id"):
            fields.append(_f(f"parameters[{label}].parameter_id", pp.get("parameter_id"),
                             sp.get("parameter_id"), "mismatch", structural=True))
        fields.append(_f(f"parameters[{label}].value", pp.get("value"), sp.get("value"),
                         v2._numeric_agreement(pp.get("value"), sp.get("value"), tol),
                         structural=True))
        if pp.get("unit_system") != sp.get("unit_system"):
            fields.append(_f(f"parameters[{label}].ec50_unit_system", pp.get("unit_system"),
                             sp.get("unit_system"), "mismatch", structural=True))

    compared = [f for f in fields if f["agreement"] != "skipped"]
    n_agree = sum(1 for f in compared if f["agreement"] in ("exact", "within_tolerance"))
    routes = [f["path"] for f in compared if f["agreement"] in ("mismatch", "only_one_extracted")]
    conflict = ("mismatch", "only_one_extracted")
    # A secondary that produced NO record for this response has no opinion about it, and
    # scoring its silence as total disagreement is how PD came to block 94 % of everything it
    # checked — 997 verdicts at agreement 0.0, against none in PK or PGx. PGx already makes
    # this distinction (compare_pgx's secondary_empty); PD now does too, so 'block' again
    # means two readers that disagree.
    _SEC_CONTENT_KEYS = ("model_family", "effect_form", "effect_direction", "driver",
                         "parameters", "biomarker")
    secondary_empty = not any(secondary.get(k) for k in _SEC_CONTENT_KEYS)
    if secondary_empty:
        effect = "secondary_empty"
        routes = []
    elif any(f["agreement"] in conflict and f["_structural"] for f in compared):
        effect = "block"
    elif any(f["agreement"] in conflict for f in compared):
        effect = "flag"
    else:
        effect = "elevate"
    for f in fields:
        f.pop("_structural", None)
    return {"cross_check": {"fields": fields,
                            "summary": {"n_compared": len(compared), "n_agree": n_agree,
                                        "agreement_rate": round(n_agree / max(1, len(compared)), 3),
                                        "secondary_empty": secondary_empty},
                            "status_effect": effect, "routes": routes}}


def second_cross_check_pd(drug: str, primary_interpreted: dict, *,
                          secondary_model: str | None = None,
                          backend=DEFAULT_BACKEND,
                          ollama_url=ollama_host(),
                          grobid_url=GROBID_DEFAULT_URL, force=False, **_k) -> dict:
    """Re-run the LLM-dependent PD sub-steps with a second model and reconcile per
    {stem}::{abbrev}. Never auto-resolves; the PD blocking set adds driver_compound,
    effect_form/direction, model_family and EC50's unit_system. → _crosscheckpd.yaml."""
    pdir = papers_dir(drug)
    # The secondary is a different open-weight model (Ollama); don't inherit a hosted-API
    # primary backend that can't serve it — see v2._xcheck_backend.
    backend = v2._xcheck_backend(backend, secondary_model)
    ollama_url = v2._xcheck_ollama_url(ollama_url)
    # If the cross-check model is unset or unreachable, do NOT cross-check: accept the primary
    # extractions and flag them not-cross-checked ('unchecked') rather than 404-ing per step.
    avail, why = v2._secondary_available(backend, secondary_model, ollama_url)
    if not avail:
        _log(f"[scholarpd xcheck] {drug}: cross-check model unavailable ({why}) — "
             f"skipping cross-check; PD models accepted and flagged not-cross-checked")
        _apply_pd_reliability(primary_interpreted, {})
        _persist(pdir, INTERPRET_FILE, {**_load_cache(pdir, INTERPRET_FILE), **primary_interpreted})
        return {}
    stems = sorted({k.split("::", 1)[0] for k in primary_interpreted})
    # secondary extraction into suffixed caches (screen→transcribe→interpret reuse locate)
    sc_screen = screen_pd(drug, backend=backend, model=secondary_model, ollama_url=ollama_url,
                          grobid_url=grobid_url, force=True, only_stems=set(stems),
                          cache_suffix=XCHECK_SUFFIX)
    located = _load_cache(pdir, LOCATE_FILE)
    located = {s: located[s] for s in stems if s in located}
    tr = transcribe_pd(drug, located, backend=backend, model=secondary_model,
                       ollama_url=ollama_url, grobid_url=grobid_url, force=True,
                       cache_suffix=XCHECK_SUFFIX)
    sec = interpret_pd(drug, tr, backend=backend, model=secondary_model, ollama_url=ollama_url,
                       force=True, cache_suffix=XCHECK_SUFFIX)

    results = _load_cache(pdir, XCHECK_FILE)
    # The two readers name the same response differently ('hs_CRP' / 'high sensitivity C
    # reactive protein'), and the record key is built from that name — so pairing by key
    # compared a real record with nothing at all whenever the names diverged. Pair on the
    # response's IDENTITY (biomarker id, else the normalised name), per paper.
    for key, prim in primary_interpreted.items():
        stem = key.split("::", 1)[0]
        counterpart = sec.get(key)
        if counterpart is None:
            counterpart = next((rec for skey, rec in (sec or {}).items()
                                if skey.split("::", 1)[0] == stem
                                and same_response(prim, key, rec, skey)), None)
        out = compare_pd(prim, counterpart or {})
        out["cross_check"]["models"] = {"primary": DEFAULT_PRIMARY_MODEL, "secondary": secondary_model}
        # one slot per reader, so a second cross-check with another model adds a verdict
        # instead of erasing the first (see scholarv2._merge_readers)
        prior = v2._readers_of((results.get(key) or {}).get("cross_check") or {})
        out["cross_check"]["readers"] = v2._merge_readers(prior, out["cross_check"], secondary_model)
        results[key] = out
        cc = out["cross_check"]
        _log(f"[scholarpd xcheck] {key}: {cc['status_effect']} "
             f"(agreement={cc['summary']['agreement_rate']}, {len(cc['routes'])} routed)")
    _persist(pdir, XCHECK_FILE, results)
    _apply_pd_reliability(primary_interpreted, results)
    _persist(pdir, INTERPRET_FILE, {**_load_cache(pdir, INTERPRET_FILE), **primary_interpreted})
    return {k: results[k] for k in primary_interpreted if k in results}


def _apply_pd_reliability(interpreted: dict, xres: dict) -> None:
    """Same operator policy as scholarv2: agree → 'confirmed'; disagree → keep the FIRST
    extraction authoritative, mark 'unconfirmed' with disagreeing fields for a downstream
    agent; missing secondary → 'unchecked'. Never changes the validate status."""
    for key, model in interpreted.items():
        cc = (xres.get(key) or {}).get("cross_check") or {}
        if not cc:
            model["cross_check"] = {"reliability": "unchecked",
                                    "note": "not cross-checked (secondary model unavailable or not set)"}
            continue
        # Silence is not disagreement — the same rule PGx applies (scholarpgx
        # _apply_pgx_reliability): a secondary that extracted nothing for this response leaves
        # the record unchecked, not unconfirmed.
        if v2.reader_is_empty(cc) or (cc.get("readers") and v2.combine_readers(cc["readers"])["verdict"] == "unchecked"):
            model["cross_check"] = {
                "reliability": "unchecked",
                "authoritative": "primary",
                "secondary_extraction": "empty",
                "note": ("secondary model produced no record for this response — "
                         "not evidence against primary"),
                "secondary_model": (cc.get("models") or {}).get("secondary"),
                "disagreements": [],
                "readers": cc.get("readers") or {}}
            continue
        dis = [{"path": f.get("path"), "primary": f.get("primary"), "secondary": f.get("secondary"),
                "agreement": f.get("agreement")}
               for f in cc.get("fields", []) if f.get("agreement") in ("mismatch", "only_one_extracted")]
        primary_model = (cc.get("models") or {}).get("primary")
        readers = v2.canonical_readers(cc.get("readers") or {})
        combined = v2.combine_readers(readers, primary_model)
        model["cross_check"] = {
            "reliability": ("confirmed" if combined["verdict"] in v2.CONFIRMING_VERDICTS
                            else "unconfirmed" if combined["verdict"] in ("partial", "disputed")
                            else "confirmed" if cc.get("status_effect") == "elevate"
                            else "unconfirmed"),
            "authoritative": "primary",
            "primary_model": v2.model_ids_canonical(primary_model) if primary_model else None,
            "secondary_model": (v2.model_ids_canonical((cc.get("models") or {}).get("secondary"))
                                if (cc.get("models") or {}).get("secondary") else None),
            "agreement_rate": (cc.get("summary") or {}).get("agreement_rate"),
            "disagreements": dis,
            "readers": readers,
            "combined": combined}


# ── orchestration ──────────────────────────────────────────────────────────────
_STAGES = ["retrieve", "relevance", "screen", "locate", "transcribe", "interpret",
           "validate", "crosscheck"]


def scholarpd_agent_extract(
    drug: str, *,
    kb_dir: Path = Path("./knowledgebase"),
    backend: str = DEFAULT_BACKEND,
    model: str = DEFAULT_PRIMARY_MODEL,
    secondary_model: str | None = None,
    ollama_url: str = ollama_host(),
    grobid_url: str = GROBID_DEFAULT_URL,
    stages: list[str] | None = None,
    screen_threshold: int = 5,
    cross_check: bool | None = None,
    only_stems: set[str] | None = None,
    force: bool = False,
) -> dict:
    """Full PD pipeline for one drug. Requires scholarv2 to have run (interpret_pd resolves the
    driver from _interpretv2.yaml). *only_stems* restricts the run to the PD paper set (the
    pkpd_modeling PubMed query); None = every downloaded paper. Returns the interpret_pd models
    keyed {stem}::{abbrev}."""
    stages = stages or _STAGES
    pdir = papers_dir(drug)
    # item #18: previously a hard DAG abort when _interpretv2.yaml is missing — but a real
    # dose-response PD paper (Emax/D50 vs DOSE, not concentration; see
    # engineer E1 / resolve_driver's dose_only kind) needs no PK record at
    # all, and relevance/screen don't either. Warn and continue; resolve_driver() already
    # degrades a missing/absent PK record to dose_only/not_resolved per-paper without crashing.
    if not (pdir / PK_INTERPRET_FILE).is_file():
        _log(f"[scholarpd] {drug}: {PK_INTERPRET_FILE} missing — proceeding anyway (only "
             f"concentration-driven PD needs it; dose-driven PD / relevance / screen do not)")
    if only_stems is not None:
        _log(f"[scholarpd] {drug}: {len(only_stems)} PD paper(s) to model (pkpd_modeling set)")
        if not only_stems:
            return {}

    kw = dict(backend=backend, model=model, ollama_url=ollama_url, grobid_url=grobid_url,
              force=force)

    if "retrieve" in stages:
        retrieve_pd(drug)
    relevant = only_stems
    if "relevance" in stages:
        relevant = score_pd_relevance(drug, threshold=screen_threshold, only_stems=only_stems, **kw)
    screened: set[str] = set()
    if "screen" in stages:
        screened = screen_pd(drug, only_stems=relevant, **kw)
    else:
        screened = {s for s, r in _load_cache(pdir, SCREEN_FILE).items()
                    if isinstance(r, dict)
                    and (r.get("is_poppd") == "yes" or r.get("has_exposure_response") == "yes")}
        if only_stems is not None:
            screened &= only_stems
    located = interpreted = validated = {}
    if "locate" in stages:
        located = locate_pd(drug, screened, **kw)
    else:
        located = _scope_cache(_load_cache(pdir, LOCATE_FILE), only_stems)
    transcribed = {}
    if "transcribe" in stages:
        transcribed = transcribe_pd(drug, located, **kw)
    else:
        transcribed = _scope_cache(_load_cache(pdir, TRANSCRIBE_FILE), only_stems)
    if "interpret" in stages:
        interpreted = interpret_pd(drug, transcribed, **kw)
    else:
        interpreted = _scope_cache(_load_cache(pdir, INTERPRET_FILE), only_stems)
    if only_stems is not None:
        # locate/transcribe/interpret implementations already return their input key set;
        # enforce scope again for cache-backed or future implementations before validation.
        interpreted = _scope_cache(interpreted, only_stems)
        transcribed = _scope_cache(transcribed, only_stems)
        located = _scope_cache(located, only_stems)
    if "validate" in stages:
        validated = validate_pd(drug, interpreted, force=force)

    # Mandatory cross-check (same policy as scholarv2), PK_SCHOLAR_XCHECK=0 to disable.
    xon = os.environ.get("PK_SCHOLAR_XCHECK", "1").strip().lower() not in {"0", "false", "no", "off"}
    if "crosscheck" in stages and interpreted and (cross_check or (cross_check is None and xon)):
        try:
            # a different model FAMILY reads it back (v2.secondary_for): qwen is checked
            # by gpt-oss:120b, gpt-oss by qwen3.8:27b-mtp-q8_0
            secondary_model = secondary_model or v2.secondary_for(model, backend=backend)
            second_cross_check_pd(drug, interpreted, secondary_model=secondary_model,
                                  backend=backend, ollama_url=ollama_url, grobid_url=grobid_url)
        except Exception as e:
            _log(f"[scholarpd] {drug}: cross-check failed ({type(e).__name__}: {e}) — "
                 f"models marked 'unchecked'")
            _apply_pd_reliability(interpreted, {})

    n_ok = sum(1 for k in interpreted
               if (validated.get(k, {}).get("pd_validation", {}) or {})
               .get("provisional_status") == "extracted")
    _log(f"[scholarpd] {drug}: {len(interpreted)} PD model(s) across "
         f"{len({k.split('::',1)[0] for k in interpreted})} paper(s) "
         f"({n_ok} extracted)")
    return interpreted


def main():
    ap = argparse.ArgumentParser(description="Population-PD extraction (sibling of scholarv2).")
    ap.add_argument("drug")
    ap.add_argument("--kb-dir", default=Path("./knowledgebase"), type=Path)
    ap.add_argument("--backend", default=DEFAULT_BACKEND,
                    choices=["ollama", "local", "openai", "einfracz", "anthropic", "claudecli"])
    ap.add_argument("--model", default=DEFAULT_PRIMARY_MODEL)
    ap.add_argument("--secondary-model", default=None,
                    help="cross-check model (default: the other family — see scholarv2.secondary_for)")
    ap.add_argument("--ollama-url",
                    default=ollama_host())
    ap.add_argument("--grobid-url", default=GROBID_DEFAULT_URL)
    ap.add_argument("--stages", default=None,
                    help="comma-separated subset of: " + ",".join(_STAGES))
    ap.add_argument("--screen-threshold", type=int, default=5)
    ap.add_argument("--force", action="store_true")
    args = ap.parse_args()

    stages = [s.strip() for s in args.stages.split(",")] if args.stages else None
    res = scholarpd_agent_extract(
        args.drug, kb_dir=args.kb_dir, backend=args.backend, model=args.model,
        secondary_model=args.secondary_model, ollama_url=args.ollama_url,
        grobid_url=args.grobid_url, stages=stages, screen_threshold=args.screen_threshold,
        force=args.force)
    if not res:
        print("No PD models were produced.")
        sys.exit(1)
    print(f"Done: {len(res)} PD model(s) → papers/{INTERPRET_FILE}")


if __name__ == "__main__":
    main()
